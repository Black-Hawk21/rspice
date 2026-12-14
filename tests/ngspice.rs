//! Cross-check every deck in `examples/` against ngspice.
//!
//! Each deck is run through rspice and through `ngspice -b`. For `.tran`
//! decks every signal rspice produces is compared at ngspice's time points;
//! for `.dc` and `.op` decks the points must match one to one, including the
//! swept values. The test is skipped
//! when ngspice is not installed, unless `RSPICE_REQUIRE_NGSPICE=1` is set
//! (CI sets it).

use rspice::analysis::{run, Waveforms};
use std::path::{Path, PathBuf};
use std::process::Command;

/// Allowed error, as a fraction of each signal's peak-to-peak range.
const REL_TOL: f64 = 0.005;

fn ngspice_available() -> bool {
    Command::new("ngspice")
        .arg("-v")
        .output()
        .map(|o| o.status.success())
        .unwrap_or(false)
}

/// Run `deck` through ngspice, saving `signals`. Returns (time, columns).
fn run_ngspice(deck: &str, signals: &[String], work: &Path) -> (Vec<f64>, Vec<Vec<f64>>) {
    let out = work.join("ngspice.txt");
    let mut text: String = deck
        .lines()
        .filter(|l| !l.trim().eq_ignore_ascii_case(".end"))
        .map(|l| format!("{}\n", l))
        .collect();
    text.push_str(&format!(
        ".control\nset wr_singlescale\nset wr_vecnames\nset numdgt=12\nrun\nwrdata {} {}\nquit\n.endc\n.end\n",
        out.display(),
        signals.join(" ")
    ));
    let deck_path = work.join("deck.cir");
    std::fs::write(&deck_path, text).unwrap();
    let res = Command::new("ngspice")
        .arg("-b")
        .arg(&deck_path)
        .output()
        .expect("failed to run ngspice");
    assert!(
        res.status.success() && out.exists(),
        "ngspice failed:\n{}{}",
        String::from_utf8_lossy(&res.stdout),
        String::from_utf8_lossy(&res.stderr)
    );
    let data = std::fs::read_to_string(&out).unwrap();
    let mut lines = data.lines();
    let header: Vec<&str> = lines.next().unwrap().split_whitespace().collect();
    assert_eq!(header.len(), signals.len() + 1, "unexpected ngspice header");
    let mut time = Vec::new();
    let mut cols = vec![Vec::new(); signals.len()];
    for l in lines {
        let vals: Vec<f64> = l.split_whitespace().map(|v| v.parse().unwrap()).collect();
        if vals.is_empty() {
            continue;
        }
        time.push(vals[0]);
        for (c, v) in cols.iter_mut().zip(&vals[1..]) {
            c.push(*v);
        }
    }
    (time, cols)
}

/// Node voltages and branch currents (not the outer sweep column of a nested
/// `.dc`, which ngspice does not have).
fn signals(w: &Waveforms) -> Vec<String> {
    w.names
        .iter()
        .filter(|n| n.starts_with("v(") || n.starts_with("i("))
        .cloned()
        .collect()
}

/// Value of `sig` at point `j` of ngspice's output, whose scale is `x`.
fn ours_at(w: &Waveforms, sig: &str, j: usize, x: f64) -> f64 {
    if w.scale == "time" {
        w.at(sig, x).unwrap()
    } else {
        w.signal(sig).unwrap()[j]
    }
}

fn compare(name: &str, ours: &Waveforms, time: &[f64], theirs: &[Vec<f64>]) -> Vec<String> {
    let mut failures = Vec::new();
    if ours.scale != "time" {
        // DC sweep or operating point: same points, in the same order.
        if time.len() != ours.time.len() {
            return vec![format!(
                "{name}: {} points, ngspice has {}",
                ours.time.len(),
                time.len()
            )];
        }
        if !ours.scale.is_empty() {
            let span = ours.time.iter().fold(1e-30, |m: f64, v| m.max(v.abs()));
            let worst = ours
                .time
                .iter()
                .zip(time)
                .map(|(a, b)| (a - b).abs() / span)
                .fold(0.0, f64::max);
            if worst > 1e-9 {
                failures.push(format!("{name}: swept values differ from ngspice"));
            }
        }
    }
    for (sig, reference) in signals(ours).iter().zip(theirs) {
        let (lo, hi) = reference
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &v| {
                (a.min(v), b.max(v))
            });
        // A single operating point has no range: compare to its magnitude.
        let range = if reference.len() == 1 {
            hi.abs().max(1e-9)
        } else {
            (hi - lo).max(1e-9)
        };
        let mut worst = (0.0, 0.0);
        for (j, (t, r)) in time.iter().zip(reference).enumerate() {
            let err = (ours_at(ours, sig, j, *t) - r).abs();
            if err > worst.0 {
                worst = (err, *t);
            }
        }
        let rel = worst.0 / range;
        println!(
            "{name}: {sig:<10} max error {:.3e} ({:.3}% of range) at {} = {:.4e}",
            worst.0,
            rel * 100.0,
            ours.scale,
            worst.1
        );
        if rel > REL_TOL {
            failures.push(format!(
                "{name}: {sig} differs from ngspice by {:.2}% of its range at {} = {:e}",
                rel * 100.0,
                ours.scale,
                worst.1
            ));
        }
    }
    failures
}

#[test]
fn examples_match_ngspice() {
    if !ngspice_available() {
        if std::env::var("RSPICE_REQUIRE_NGSPICE").as_deref() == Ok("1") {
            panic!("ngspice not found but RSPICE_REQUIRE_NGSPICE=1");
        }
        eprintln!("ngspice not installed; skipping comparison");
        return;
    }
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("examples");
    let mut decks: Vec<PathBuf> = std::fs::read_dir(&dir)
        .unwrap()
        .map(|e| e.unwrap().path())
        .filter(|p| p.extension().is_some_and(|e| e == "cir"))
        .collect();
    decks.sort();
    assert!(!decks.is_empty());

    let mut failures = Vec::new();
    for path in decks {
        let name = path.file_stem().unwrap().to_string_lossy().to_string();
        let deck = std::fs::read_to_string(&path).unwrap();
        let circuit = rspice::netlist::parse(&deck).unwrap();
        let ours = run(&circuit).unwrap();

        let work =
            std::env::temp_dir().join(format!("rspice-ngspice-{}-{}", std::process::id(), name));
        std::fs::create_dir_all(&work).unwrap();
        let (time, theirs) = run_ngspice(&deck, &signals(&ours), &work);
        failures.extend(compare(&name, &ours, &time, &theirs));
        let _ = std::fs::remove_dir_all(&work);
    }
    assert!(failures.is_empty(), "\n{}", failures.join("\n"));
}
