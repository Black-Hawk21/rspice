//! Cross-check `.noise`, `.tf` and `.four` against ngspice.
//!
//! Every deck in `examples/` with one of these analyses is run through
//! rspice and through `ngspice -b`:
//! - `.noise`: every spectrum column (`onoise_spectrum`, `inoise_spectrum`
//!   and the per-element `onoise_<elem>[_<source>]`) at every frequency, and
//!   every integrated total, to a relative error of 1e-6 for linear circuits
//!   and 2e-3 with semiconductors (whose operating point both simulators only
//!   find to Newton tolerance);
//! - `.tf`: the three results to the same tolerances, except the output
//!   impedance of a current output `i(vsrc)`, which ngspice always reports as
//!   1e20 (see `rspice::analysis::tf`);
//! - `.four`: the magnitude of every harmonic to 0.5% of the fundamental's,
//!   the phase of harmonics above 1% of the fundamental to 1 degree, and the
//!   THD to 2% of its value or 0.05 points. The transient waveforms
//!   themselves differ slightly (different time steps), hence the looser
//!   tolerance.
//!
//! Skipped when ngspice is not installed, unless `RSPICE_REQUIRE_NGSPICE=1`.

use rspice::analysis::four::{fourier, FourierResult};
use rspice::analysis::noise::noise;
use rspice::analysis::tf::tf;
use rspice::analysis::tran::transient;
use rspice::circuit::{Circuit, OutputVar};
use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::process::Command;

const REL_TOL: f64 = 1e-6;
const REL_TOL_NONLINEAR: f64 = 2e-3;

fn ngspice_available() -> bool {
    Command::new("ngspice")
        .arg("-v")
        .output()
        .map(|o| o.status.success())
        .unwrap_or(false)
}

/// Run `deck` with `control` lines in a `.control` block (after `run`), or
/// in plain batch mode when `control` is empty (ngspice only prints `.four`
/// tables then); returns ngspice's stdout.
fn run_ngspice(deck: &str, control: &str, work: &Path) -> String {
    let mut text: String = deck
        .lines()
        .filter(|l| control.is_empty() || !l.trim().eq_ignore_ascii_case(".end"))
        .map(|l| format!("{}\n", l))
        .collect();
    if !control.is_empty() {
        text.push_str(&format!(
            ".control\nset wr_singlescale\nset wr_vecnames\nset numdgt=12\nrun\n{}\nquit\n.endc\n.end\n",
            control
        ));
    }
    // Decks include files from examples/lib by relative path.
    let lib = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("examples/lib");
    if lib.is_dir() {
        std::fs::create_dir_all(work.join("lib")).unwrap();
        for f in std::fs::read_dir(&lib).unwrap() {
            let f = f.unwrap().path();
            std::fs::copy(&f, work.join("lib").join(f.file_name().unwrap())).unwrap();
        }
    }
    let deck_path = work.join("deck.cir");
    std::fs::write(&deck_path, text).unwrap();
    let res = Command::new("ngspice")
        .arg("-b")
        .arg(&deck_path)
        .current_dir(work)
        .output()
        .expect("failed to run ngspice");
    let out = String::from_utf8_lossy(&res.stdout).into_owned();
    assert!(
        res.status.success(),
        "ngspice failed:\n{}{}",
        out,
        String::from_utf8_lossy(&res.stderr)
    );
    out
}

/// `name = value` lines of a `print` command.
fn printed_values(stdout: &str) -> HashMap<String, f64> {
    stdout
        .lines()
        .filter_map(|l| {
            let (k, v) = l.split_once(" = ")?;
            Some((k.trim().to_string(), v.trim().parse().ok()?))
        })
        .collect()
}

/// Columns of a `wrdata` file with `wr_vecnames`: (header, columns).
fn read_wrdata(path: &Path) -> (Vec<String>, Vec<Vec<f64>>) {
    let data = std::fs::read_to_string(path).unwrap();
    let mut lines = data.lines();
    let header: Vec<String> = lines
        .next()
        .unwrap()
        .split_whitespace()
        .map(str::to_string)
        .collect();
    let mut cols = vec![Vec::new(); header.len()];
    for l in lines {
        let vals: Vec<f64> = l.split_whitespace().map(|v| v.parse().unwrap()).collect();
        for (c, v) in cols.iter_mut().zip(vals) {
            c.push(v);
        }
    }
    (header, cols)
}

fn rel_err(a: f64, b: f64, floor: f64) -> f64 {
    (a - b).abs() / b.abs().max(floor)
}

fn check_noise(name: &str, c: &Circuit, deck: &str, work: &Path, tol: f64) -> Vec<String> {
    let ours = noise(c).unwrap();
    let spectra = ours.to_waveforms();
    let totals = ours.totals();
    let file = work.join("noise.txt");
    let stdout = run_ngspice(
        deck,
        &format!(
            "setplot noise1\nwrdata {} {}\nsetplot noise2\nprint all",
            file.display(),
            spectra.names.join(" ")
        ),
        work,
    );
    let mut failures = Vec::new();
    let (header, cols) = read_wrdata(&file);
    let freq = &cols[0];
    if freq.len() != spectra.time.len()
        || freq
            .iter()
            .zip(&spectra.time)
            .any(|(a, b)| rel_err(*b, *a, 1e-30) > 1e-9)
    {
        return vec![format!("{name}: noise frequencies differ from ngspice")];
    }
    for (sig, ours_col) in spectra.names.iter().zip(&spectra.data) {
        let Some(k) = header.iter().position(|h| h == sig) else {
            failures.push(format!("{name}: ngspice has no {sig}"));
            continue;
        };
        let theirs = &cols[k];
        let peak = theirs.iter().fold(0.0, |m: f64, v| m.max(v.abs()));
        let floor = (1e-6 * peak).max(1e-30);
        let worst = ours_col
            .iter()
            .zip(theirs)
            .zip(freq)
            .map(|((a, b), f)| (rel_err(*a, *b, floor), *f))
            .fold((0.0, 0.0), |w, e| if e.0 > w.0 { e } else { w });
        println!(
            "{name}: {sig:<28} max relative error {:.3e} at f = {:.4e}",
            worst.0, worst.1
        );
        if worst.0 > tol {
            failures.push(format!(
                "{name}: {sig} differs from ngspice by {:.2e} (relative) at f = {:e}",
                worst.0, worst.1
            ));
        }
    }
    let theirs = printed_values(&stdout);
    let peak = totals.data[0][0];
    for (sig, col) in totals.names.iter().zip(&totals.data) {
        let Some(&t) = theirs.get(sig) else {
            failures.push(format!("{name}: ngspice printed no {sig}"));
            continue;
        };
        // Totals are printed to about 7 digits.
        let err = rel_err(col[0], t, 1e-6 * peak.max(totals.data[1][0]).max(1e-30));
        println!("{name}: {sig:<28} relative error {:.3e}", err);
        if err > tol.max(2e-6) {
            failures.push(format!("{name}: {sig} = {:e}, ngspice {:e}", col[0], t));
        }
    }
    failures
}

fn check_tf(name: &str, c: &Circuit, deck: &str, work: &Path, tol: f64) -> Vec<String> {
    let ours = tf(c).unwrap();
    let theirs = printed_values(&run_ngspice(deck, "print all", work));
    let current_out = matches!(c.tf.as_ref().unwrap().output, OutputVar::Current { .. });
    let mut failures = Vec::new();
    for (sig, col) in ours.names.iter().zip(&ours.data) {
        if current_out && sig.ends_with("#output_impedance") {
            continue;
        }
        let Some(&t) = theirs.get(sig) else {
            failures.push(format!("{name}: ngspice printed no {sig}"));
            continue;
        };
        let err = rel_err(col[0], t, 1e-30);
        println!(
            "{name}: {sig:<28} ours {:e}, ngspice {:e}, relative error {:.3e}",
            col[0], t, err
        );
        // ngspice prints 7 significant digits.
        if err > tol.max(2e-6) {
            failures.push(format!("{name}: {sig} = {:e}, ngspice {:e}", col[0], t));
        }
    }
    failures
}

/// ngspice's printed Fourier tables: signal -> (THD %, rows of
/// [harmonic, freq, mag, phase, norm mag, norm phase]).
fn parse_fourier(stdout: &str) -> HashMap<String, (f64, Vec<[f64; 6]>)> {
    let mut out = HashMap::new();
    let mut current: Option<String> = None;
    for line in stdout.lines() {
        if let Some(rest) = line.strip_prefix("Fourier analysis for ") {
            let sig = rest.trim_end_matches(':').to_string();
            out.insert(sig.clone(), (f64::NAN, Vec::new()));
            current = Some(sig);
        } else if let Some(sig) = &current {
            let entry = out.get_mut(sig).unwrap();
            if let Some(i) = line.find("THD:") {
                let v = line[i + 4..].split_whitespace().next().unwrap();
                entry.0 = v.parse().unwrap();
            } else {
                let vals: Vec<f64> = line
                    .split_whitespace()
                    .filter_map(|v| v.parse().ok())
                    .collect();
                if vals.len() == 6 {
                    entry.1.push(vals.try_into().unwrap());
                }
            }
        }
    }
    out
}

fn check_four(name: &str, c: &Circuit, deck: &str, work: &Path) -> Vec<String> {
    let ours: Vec<FourierResult> = fourier(&transient(c).unwrap(), &c.four).unwrap();
    let theirs = parse_fourier(&run_ngspice(deck, "", work));
    let mut failures = Vec::new();
    for r in &ours {
        let Some((thd, rows)) = theirs.get(&r.signal) else {
            failures.push(format!(
                "{name}: ngspice printed no Fourier table for {}",
                r.signal
            ));
            continue;
        };
        if rows.len() != r.mag.len() {
            failures.push(format!("{name}: {}: harmonic count differs", r.signal));
            continue;
        }
        let fund = rows[1][2];
        let mut worst_mag: f64 = 0.0;
        let mut worst_phase: f64 = 0.0;
        for (h, row) in rows.iter().enumerate() {
            if (row[1] - r.freq[h]).abs() > 1e-9 * row[1].abs() {
                failures.push(format!(
                    "{name}: {} harmonic {h} frequency differs",
                    r.signal
                ));
            }
            worst_mag = worst_mag.max((r.mag[h] - row[2]).abs() / fund);
            if h >= 1 && row[2] > 0.01 * fund {
                let d = (r.phase[h] - row[3]).rem_euclid(360.0);
                worst_phase = worst_phase.max(d.min(360.0 - d));
            }
        }
        let thd_err = (r.thd - thd).abs();
        println!(
            "{name}: {:<10} magnitude error {:.2e} of fundamental, phase error {:.3} deg, THD {:.4}% vs {:.4}%",
            r.signal, worst_mag, worst_phase, r.thd, thd
        );
        if worst_mag > 5e-3 {
            failures.push(format!(
                "{name}: {} harmonic magnitudes differ by {:.2e} of the fundamental",
                r.signal, worst_mag
            ));
        }
        if worst_phase > 1.0 {
            failures.push(format!(
                "{name}: {} harmonic phases differ by {:.3} degrees",
                r.signal, worst_phase
            ));
        }
        if thd_err > (0.02 * thd).max(0.05) {
            failures.push(format!(
                "{name}: {} THD {}% vs ngspice {}%",
                r.signal, r.thd, thd
            ));
        }
    }
    failures
}

#[test]
fn analyses_match_ngspice() {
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

    let mut failures = Vec::new();
    let mut checked = 0;
    for path in decks {
        let name = path.file_stem().unwrap().to_string_lossy().to_string();
        let deck = std::fs::read_to_string(&path).unwrap();
        let circuit = rspice::netlist::parse_file(&path).unwrap();
        if circuit.noise.is_none() && circuit.tf.is_none() && circuit.four.is_empty() {
            continue;
        }
        let work =
            std::env::temp_dir().join(format!("rspice-ngspice-an-{}-{}", std::process::id(), name));
        std::fs::create_dir_all(&work).unwrap();
        let tol = if circuit.devices.is_empty() {
            REL_TOL
        } else {
            REL_TOL_NONLINEAR
        };
        if circuit.noise.is_some() {
            failures.extend(check_noise(&name, &circuit, &deck, &work, tol));
        }
        if circuit.tf.is_some() {
            failures.extend(check_tf(&name, &circuit, &deck, &work, tol));
        }
        if !circuit.four.is_empty() {
            failures.extend(check_four(&name, &circuit, &deck, &work));
        }
        checked += 1;
        let _ = std::fs::remove_dir_all(&work);
    }
    assert!(checked >= 3, "expected .noise, .tf and .four example decks");
    assert!(failures.is_empty(), "\n{}", failures.join("\n"));
}
