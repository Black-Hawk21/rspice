//! Cross-check every deck in `examples/` against ngspice.
//!
//! Each deck is run through rspice and through `ngspice -b`. For `.tran`
//! decks every signal rspice produces is compared at ngspice's time points;
//! for `.dc` and `.op` decks the points must match one to one, including the
//! swept values. `.ac` decks must have the same frequencies, and every
//! complex signal must agree to a relative error of 1e-6 at every point (both
//! solve the same linear equations). `.noise` and `.tf` decks are compared
//! in `ngspice_analyses.rs`, as are the `.four` results of `.tran` decks.
//! The test is skipped
//! when ngspice is not installed, unless `RSPICE_REQUIRE_NGSPICE=1` is set
//! (CI sets it).

use rspice::analysis::{ac::ac, run, AcResult, Waveforms};
use rspice::complex::Complex;
use std::path::{Path, PathBuf};
use std::process::Command;

/// Allowed error, as a fraction of each signal's peak-to-peak range.
const REL_TOL: f64 = 0.005;

/// Allowed `.ac` error, relative to the signal's magnitude at that point
/// (or to 1e-6 of its peak, for points near a null).
const AC_REL_TOL: f64 = 1e-6;

/// `.tran` decks must take about as many time steps as ngspice: both use
/// the same truncation-error step control, and differ only in details such
/// as extra source breakpoints (rspice also breaks at EXP delays).
const STEP_COUNT_TOL: f64 = 0.05;

/// With nonlinear devices the small-signal model is evaluated at an
/// operating point that both simulators only find to Newton-Raphson
/// tolerance (and ngspice reports the device's conductances from its
/// second-to-last iterate), so the comparison is looser.
const AC_REL_TOL_NONLINEAR: f64 = 2e-3;

fn ngspice_available() -> bool {
    Command::new("ngspice")
        .arg("-v")
        .output()
        .map(|o| o.status.success())
        .unwrap_or(false)
}

/// Major version of the installed ngspice, from `ngspice -v`
/// (`** ngspice-42 : ...`).
fn ngspice_version() -> Option<u32> {
    let out = Command::new("ngspice").arg("-v").output().ok()?;
    let text = String::from_utf8_lossy(&out.stdout);
    let rest = &text[text.find("ngspice-")? + "ngspice-".len()..];
    let digits: String = rest.chars().take_while(char::is_ascii_digit).collect();
    digits.parse().ok()
}

/// Run `deck` through ngspice, saving `signals`. Returns (scale, columns);
/// complex (`.ac`) signals give two columns each, real then imaginary.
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
    // Run in the work directory: ngspice's BSIM3 parameter check writes a
    // log file into the current directory.
    let res = Command::new("ngspice")
        .arg("-b")
        .arg(&deck_path)
        .current_dir(work)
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
    let ncols = header.len() - 1;
    assert!(
        ncols == signals.len() || ncols == 2 * signals.len(),
        "unexpected ngspice header"
    );
    let mut time = Vec::new();
    let mut cols = vec![Vec::new(); ncols];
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

/// The signals to ask ngspice for: ours, without the branch currents of
/// `POLY` controlled sources (ngspice turns those into XSPICE `poly`
/// devices, which have no branch vector).
fn ngspice_signals(ours: &Waveforms, deck: &str) -> Vec<String> {
    let poly: Vec<String> = deck
        .lines()
        .map(str::to_ascii_lowercase)
        .filter(|l| {
            matches!(l.as_bytes().first(), Some(b'e' | b'f' | b'g' | b'h')) && l.contains("poly")
        })
        .filter_map(|l| l.split_whitespace().next().map(|n| format!("i({})", n)))
        .collect();
    signals(ours)
        .into_iter()
        .filter(|s| !poly.contains(s))
        .collect()
}

fn compare(
    name: &str,
    ours: &Waveforms,
    sigs: &[String],
    time: &[f64],
    theirs: &[Vec<f64>],
) -> Vec<String> {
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
    for (sig, reference) in sigs.iter().zip(theirs) {
        let (lo, hi) = reference
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &v| {
                (a.min(v), b.max(v))
            });
        // A single operating point has no range: compare to its magnitude.
        // Currents that stay below 10 nA (e.g. a MOSFET gate, where only the
        // GMIN leakage flows) are judged against 10 nA.
        let floor = if sig.starts_with("i(") { 1e-8 } else { 1e-9 };
        // A signal that barely moves (e.g. a node held by a device at its
        // own fixed temperature in a TEMP sweep) is judged against a
        // thousandth of its magnitude.
        let range = if reference.len() == 1 {
            hi.abs().max(floor)
        } else {
            (hi - lo).max(floor).max(1e-3 * hi.abs().max(lo.abs()))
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

fn compare_step_count(name: &str, ours: usize, theirs: usize, tol: f64) -> Option<String> {
    let rel = (ours as f64 - theirs as f64).abs() / theirs as f64;
    println!("{name}: {ours} time points, ngspice {theirs}");
    (rel > tol).then(|| {
        format!(
            "{name}: {ours} time points, ngspice has {theirs} ({:.1}% apart)",
            rel * 100.0
        )
    })
}

fn compare_ac(
    name: &str,
    ours: &AcResult,
    freq: &[f64],
    theirs: &[Vec<f64>],
    tol: f64,
) -> Vec<String> {
    if freq.len() != ours.freq.len() {
        return vec![format!(
            "{name}: {} frequencies, ngspice has {}",
            ours.freq.len(),
            freq.len()
        )];
    }
    let mut failures = Vec::new();
    if ours
        .freq
        .iter()
        .zip(freq)
        .any(|(a, b)| (a - b).abs() > 1e-9 * b.abs().max(1e-30))
    {
        failures.push(format!("{name}: frequencies differ from ngspice"));
    }
    for (k, sig) in ours.names.iter().enumerate() {
        let (re, im) = (&theirs[2 * k], &theirs[2 * k + 1]);
        let reference: Vec<Complex> = re
            .iter()
            .zip(im)
            .map(|(&a, &b)| Complex::new(a, b))
            .collect();
        let peak = reference.iter().fold(0.0, |m: f64, z| m.max(z.abs()));
        let mut worst = (0.0, 0.0);
        for ((f, z), r) in freq.iter().zip(&ours.data[k]).zip(&reference) {
            let floor = (1e-6 * peak).max(1e-15);
            let rel = (*z - *r).abs() / r.abs().max(floor);
            if rel > worst.0 {
                worst = (rel, *f);
            }
        }
        println!(
            "{name}: {sig:<10} max relative error {:.3e} at f = {:.4e}",
            worst.0, worst.1
        );
        if worst.0 > tol {
            failures.push(format!(
                "{name}: {sig} differs from ngspice by {:.2e} (relative) at f = {:e}",
                worst.0, worst.1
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
    // RSPICE_EXAMPLE=part restricts the run to matching decks.
    if let Ok(part) = std::env::var("RSPICE_EXAMPLE") {
        decks.retain(|p| p.to_string_lossy().contains(&part));
    }

    let mut failures = Vec::new();
    for path in decks {
        let name = path.file_stem().unwrap().to_string_lossy().to_string();
        let deck = std::fs::read_to_string(&path).unwrap();
        let circuit = rspice::netlist::parse_file(&path).unwrap();
        let main =
            circuit.tran.is_some() || circuit.dc.is_some() || circuit.ac.is_some() || circuit.op;
        if circuit.noise.is_some() || circuit.tf.is_some() || !main {
            // Compared by tests/ngspice_analyses.rs (also `.sens` and `.pz`).
            continue;
        }
        let work =
            std::env::temp_dir().join(format!("rspice-ngspice-{}-{}", std::process::id(), name));
        std::fs::create_dir_all(&work).unwrap();
        if circuit.ac.is_some() {
            assert!(
                circuit.tran.is_none() && circuit.dc.is_none() && !circuit.op,
                "{name}: .ac example decks must have no other analysis"
            );
            let ours = ac(&circuit).unwrap();
            let (freq, theirs) = run_ngspice(&deck, &ours.names, &work);
            let tol = if circuit.devices.is_empty() {
                AC_REL_TOL
            } else {
                AC_REL_TOL_NONLINEAR
            };
            failures.extend(compare_ac(&name, &ours, &freq, &theirs, tol));
        } else {
            let ours = run(&circuit).unwrap();
            let sigs = ngspice_signals(&ours, &deck);
            let (time, theirs) = run_ngspice(&deck, &sigs, &work);
            failures.extend(compare(&name, &ours, &sigs, &time, &theirs));
            if ours.scale == "time" {
                failures.extend(compare_step_count(
                    &name,
                    ours.time.len(),
                    time.len(),
                    STEP_COUNT_TOL,
                ));
            }
        }
        let _ = std::fs::remove_dir_all(&work);
    }
    assert!(failures.is_empty(), "\n{}", failures.join("\n"));
}

/// The `.ac` frequency grid must match ngspice's point for point, including
/// sweeps whose span is not a whole number of decades or octaves.
#[test]
fn ac_frequencies_match_ngspice() {
    if !ngspice_available() {
        if std::env::var("RSPICE_REQUIRE_NGSPICE").as_deref() == Ok("1") {
            panic!("ngspice not found but RSPICE_REQUIRE_NGSPICE=1");
        }
        eprintln!("ngspice not installed; skipping comparison");
        return;
    }
    // `lin 2` is left out on purpose: ngspice gives only FSTART there.
    // DEC sweeps spanning less than a decade changed in ngspice 43 (plain
    // 10^(1/N) ratio, which rspice follows); ngspice 42 stretches the ratio
    // to land on FSTOP, so those are only compared with ngspice 43 or later.
    let new_dec = ngspice_version().is_some_and(|v| v >= 43);
    let sweeps = [
        "dec 10 1 1k",
        "dec 3 1 500",
        "dec 7 3 4.7k",
        "dec 10 1 5",
        "dec 1 20 20meg",
        "dec 13 0.37 1.234g",
        "oct 2 1 10",
        "oct 5 33 1.1meg",
        "lin 5 0 100",
        "lin 1 10 10",
        "lin 7 1k 2k",
        "lin 1000 1 1meg",
    ];
    let mut failures = Vec::new();
    for (n, sweep) in sweeps.iter().enumerate() {
        if *sweep == "dec 10 1 5" && !new_dec {
            println!("skipping '{sweep}': needs ngspice 43 or later");
            continue;
        }
        let deck = format!("ac grid\nV1 a 0 AC 1\nR1 a b 1k\nC1 b 0 1u\n.ac {sweep}\n.end\n");
        let circuit = rspice::netlist::parse(&deck).unwrap();
        let ours = ac(&circuit).unwrap();
        let work =
            std::env::temp_dir().join(format!("rspice-ngspice-{}-acgrid{}", std::process::id(), n));
        std::fs::create_dir_all(&work).unwrap();
        let (freq, theirs) = run_ngspice(&deck, &ours.names, &work);
        failures.extend(compare_ac(sweep, &ours, &freq, &theirs, AC_REL_TOL));
        let _ = std::fs::remove_dir_all(&work);
    }
    assert!(failures.is_empty(), "\n{}", failures.join("\n"));
}

/// With TMAX = TSTOP only the truncation error of the device charges limits
/// the step. Over whole pulses the counts are compared loosely: the last bit
/// of the time of a pulse corner can decide ngspice's next step. The
/// `coarse_..._match_ngspice` tests below compare single edges exactly.
#[test]
fn coarse_nonlinear_step_counts_match_ngspice() {
    if !ngspice_available() {
        if std::env::var("RSPICE_REQUIRE_NGSPICE").as_deref() == Ok("1") {
            panic!("ngspice not found but RSPICE_REQUIRE_NGSPICE=1");
        }
        eprintln!("ngspice not installed; skipping comparison");
        return;
    }
    let decks = [
        (
            "cmos",
            "CMOS inverter, TMAX = TSTOP\n\
             VDD vdd 0 5\n\
             VIN in 0 PULSE(0 5 1n 0.5n 0.5n 4n 10n)\n\
             MP out in vdd vdd pm L=1u W=20u AD=40p AS=40p PD=24u PS=24u\n\
             MN out in 0 0 nm L=1u W=10u AD=20p AS=20p PD=14u PS=14u\n\
             CL out 0 50f\n\
             .model nm NMOS(VTO=0.7 KP=110u GAMMA=0.4 LAMBDA=0.04 PHI=0.7 TOX=20n CGSO=0.3n CGDO=0.3n CJ=0.2m CJSW=1n MJ=0.5 PB=0.8)\n\
             .model pm PMOS(VTO=-0.8 KP=50u GAMMA=0.5 LAMBDA=0.05 PHI=0.7 TOX=20n CGSO=0.3n CGDO=0.3n CJ=0.3m CJSW=1n MJ=0.5 PB=0.8)\n\
             .tran 1n 30n 0 30n\n.end\n",
        ),
        (
            "bjt",
            "NPN switch, TMAX = TSTOP\n\
             VCC vcc 0 DC 5\n\
             V1 in 0 PULSE(0 5 100n 5n 5n 1u 2u)\n\
             RB in b 4.7k\n\
             RC vcc c 1k\n\
             Q1 c b 0 qn\n\
             .model qn NPN(IS=1e-15 BF=100 BR=2 VAF=80 CJE=2p CJC=1.5p TF=0.3n TR=20n)\n\
             .tran 0.1u 6u 0 6u\n.end\n",
        ),
    ];
    let mut failures = Vec::new();
    for (name, deck) in decks {
        let circuit = rspice::netlist::parse(deck).unwrap();
        let ours = run(&circuit).unwrap();
        let work =
            std::env::temp_dir().join(format!("rspice-ngspice-{}-{}", std::process::id(), name));
        std::fs::create_dir_all(&work).unwrap();
        let (time, _) = run_ngspice(deck, &["v(in)".to_string()], &work);
        failures.extend(compare_step_count(name, ours.time.len(), time.len(), 0.1));
        let _ = std::fs::remove_dir_all(&work);
    }
    assert!(failures.is_empty(), "\n{}", failures.join("\n"));
}

/// Every `.tran` example again with `.options method=gear` (Gear-2, the
/// default MAXORD) and with `.options xmu=0.3` (trapezoidal blended with
/// backward Euler): same waveforms and step counts as ngspice.
///
/// `tran_rectifier_coarse` is left out here: at its coarse steps the diode
/// turn-on makes the step sequence sensitive to round-off (the solutions
/// differ by 1e-8 relative at 8 us, the truncation-error estimate's divided
/// differences amplify that, and from then on the two simulators pick
/// different steps: 195 and 154 for Gear), although both are equally far
/// (5.2% of range for Gear, 5.4% for xmu=0.3) from a fine-step reference.
/// With the default options the two match step for step (checked above).
#[test]
fn tran_examples_match_ngspice_with_options() {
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
    for opts in ["method=gear", "xmu=0.3"] {
        for path in &decks {
            let stem = path.file_stem().unwrap().to_string_lossy().to_string();
            let text = std::fs::read_to_string(path).unwrap();
            if !text
                .lines()
                .any(|l| l.to_ascii_lowercase().starts_with(".tran"))
                || stem == "tran_rectifier_coarse"
            {
                continue;
            }
            let name = format!("{stem} ({opts})");
            let deck: String = text
                .lines()
                .map(|l| {
                    if l.to_ascii_lowercase().starts_with(".tran") {
                        format!(".options {opts}\n{l}\n")
                    } else {
                        format!("{l}\n")
                    }
                })
                .collect();
            let circuit = rspice::netlist::parse_in(&deck, Some(&dir)).unwrap();
            let ours = run(&circuit).unwrap();
            let work = std::env::temp_dir()
                .join(format!("rspice-ngspice-{}-opts-{stem}", std::process::id()));
            std::fs::create_dir_all(&work).unwrap();
            let sigs = ngspice_signals(&ours, &deck);
            let (time, theirs) = run_ngspice(&deck, &sigs, &work);
            failures.extend(compare(&name, &ours, &sigs, &time, &theirs));
            failures.extend(compare_step_count(
                &name,
                ours.time.len(),
                time.len(),
                STEP_COUNT_TOL,
            ));
            let _ = std::fs::remove_dir_all(&work);
        }
    }
    assert!(failures.is_empty(), "\n{}", failures.join("\n"));
}

/// The `.tran` examples with Gear up to order 6 must still match ngspice's
/// Gear-2 waveforms (ngspice never goes above order 2). The `tran_*_coarse`
/// decks are left out: at their coarse steps neither simulator is within
/// 0.5% of the true waveform, so they cannot agree to that either;
/// `tests/adaptive.rs` checks high orders against exact solutions instead.
#[test]
fn tran_examples_with_high_order_gear_match_ngspice() {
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
    for path in decks {
        let stem = path.file_stem().unwrap().to_string_lossy().to_string();
        let text = std::fs::read_to_string(&path).unwrap();
        if !text
            .lines()
            .any(|l| l.to_ascii_lowercase().starts_with(".tran"))
            || stem.ends_with("_coarse")
            // Switch decks flip at whichever time point first crosses a
            // threshold, so a different integration order moves every later
            // event (a relaxation oscillator's period differs by ~1% between
            // Gear 2 and Gear 6, on either side of the exact one). Their
            // Gear 2 runs are compared in the options test.
            || (stem.starts_with("tran_") && stem.contains("switch"))
        {
            continue;
        }
        let with = |opts: &str| -> String {
            text.lines()
                .map(|l| {
                    if l.to_ascii_lowercase().starts_with(".tran") {
                        format!(".options {opts}\n{l}\n")
                    } else {
                        format!("{l}\n")
                    }
                })
                .collect()
        };
        let circuit = rspice::netlist::parse_in(&with("method=gear maxord=6"), Some(&dir)).unwrap();
        let (ours, stats) = rspice::analysis::tran::transient_with_stats(&circuit).unwrap();
        let work = std::env::temp_dir().join(format!(
            "rspice-ngspice-{}-gear6-{stem}",
            std::process::id()
        ));
        std::fs::create_dir_all(&work).unwrap();
        let sigs = ngspice_signals(&ours, &text);
        let (time, theirs) = run_ngspice(&with("method=gear"), &sigs, &work);
        let name = format!("{stem} (gear 6, max order {})", stats.max_order);
        println!(
            "{name}: {} time points, ngspice (gear 2) {}",
            ours.time.len(),
            time.len()
        );
        failures.extend(compare(&name, &ours, &sigs, &time, &theirs));
        let _ = std::fs::remove_dir_all(&work);
    }
    assert!(failures.is_empty(), "\n{}", failures.join("\n"));
}

/// What is left between switching decks with BJTs and diodes and ngspice is
/// that ngspice prints its second-to-last Newton iterate. With tight Newton
/// tolerances (and TRTOL raised to keep the same steps) the two must agree
/// closely.
#[test]
fn converged_switching_decks_match_ngspice_closely() {
    if !ngspice_available() {
        if std::env::var("RSPICE_REQUIRE_NGSPICE").as_deref() == Ok("1") {
            panic!("ngspice not found but RSPICE_REQUIRE_NGSPICE=1");
        }
        eprintln!("ngspice not installed; skipping comparison");
        return;
    }
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("examples");
    for name in [
        "tran_bjt_mult",
        "tran_bjt_substrate",
        "tran_diode_mult",
        "tran_urc_line",
    ] {
        let text = std::fs::read_to_string(dir.join(format!("{name}.cir"))).unwrap();
        let deck = text.replacen(
            ".tran",
            ".options reltol=1e-6 abstol=1e-15 vntol=1e-9 trtol=7000\n.tran",
            1,
        );
        let ours = run(&rspice::netlist::parse(&deck).unwrap()).unwrap();
        let work = std::env::temp_dir().join(format!(
            "rspice-ngspice-{}-tight-{name}",
            std::process::id()
        ));
        std::fs::create_dir_all(&work).unwrap();
        let sigs = signals(&ours);
        let (time, theirs) = run_ngspice(&deck, &sigs, &work);
        let _ = std::fs::remove_dir_all(&work);
        assert_eq!(ours.time.len(), time.len(), "{name}");
        for (sig, r) in sigs.iter().zip(&theirs) {
            let peak = r.iter().fold(0.0, |m: f64, v| m.max(v.abs())).max(1e-9);
            let worst = time
                .iter()
                .zip(r)
                .map(|(&t, v)| (ours.at(sig, t).unwrap() - v).abs())
                .fold(0.0, f64::max);
            println!("{name}: {sig:<10} {:.1e} of peak", worst / peak);
            assert!(
                worst < 1e-5 * peak,
                "{name}: {sig}: {:e} of peak",
                worst / peak
            );
        }
    }
}

/// Several MOSFETs on nodes without any capacitance but their own Meyer
/// capacitances. Those jump at the edges of the operating regions, so a time
/// point can have more than one solution, and which one Newton finds depends
/// on every detail of the iteration and of the state carried over from the
/// point before: rspice must take ngspice's steps and stay within its Newton
/// tolerance. (Complementary pairs without any load capacitance are not
/// tested: ngspice 42 gives up on most of them, "Timestep too small".)
#[test]
fn shared_meyer_drains_match_ngspice() {
    if !ngspice_available() {
        if std::env::var("RSPICE_REQUIRE_NGSPICE").as_deref() == Ok("1") {
            panic!("ngspice not found but RSPICE_REQUIRE_NGSPICE=1");
        }
        eprintln!("ngspice not installed; skipping comparison");
        return;
    }
    let circuits = [
        (
            "parallel",
            "RD vdd out 20k\nM1 out in 0 0 n W=5u L=2u\nM2 out in 0 0 n W=5u L=2u\n",
        ),
        (
            "nor",
            "RD vdd out 20k\nM1 out in 0 0 n W=5u L=2u\nM2 out in2 0 0 n W=10u L=2u\n",
        ),
        (
            "diode-load",
            "M1 out in 0 0 n W=5u L=2u\nM2 out out vdd vdd p W=3u L=2u\n",
        ),
        (
            "follower-load",
            "M1 out in 0 0 n W=5u L=2u\nM2 vdd vdd out 0 n W=3u L=2u\n",
        ),
        (
            "cascode",
            "RD vdd out 20k\nVC c 0 2\nM1 out c x 0 n W=5u L=2u\nM2 x in 0 0 n W=5u L=2u\n",
        ),
        (
            "pair",
            "RD1 vdd out 20k\nRD2 vdd o2 20k\nVC c 0 1.65\nM1 out in s 0 n W=5u L=2u\n\
             M2 o2 c s 0 n W=5u L=2u\nI1 s 0 100u\n",
        ),
    ];
    let mut failures = Vec::new();
    for level in [1, 2, 3, 6, 9] {
        for (name, circuit) in circuits {
            for options in ["", ".options method=gear\n", ".options xmu=0.3\n"] {
                let what = format!("{name} level {level} {}", options.trim());
                let deck = format!(
                    "{what}\n\
                     .model n nmos(level={level} vto=0.7 kp=50u gamma=0.5 nsub=2e16 tox=20n)\n\
                     .model p pmos(level={level} vto=-0.8 kp=20u gamma=0.5 nsub=2e16 tox=20n)\n\
                     VDD vdd 0 3.3\n\
                     VIN in 0 PULSE(0 3.3 1n 0.5n 0.5n 5n 12n)\n\
                     VB in2 0 PULSE(0 1.8 1.3n 0.5n 0.5n 4n 12n)\n\
                     {circuit}{options}.tran 0.02n 12n 0 0.02n\n.end\n"
                );
                let ours = run(&rspice::netlist::parse(&deck).unwrap())
                    .unwrap_or_else(|e| panic!("{what}: {e}"));
                let work = std::env::temp_dir().join(format!(
                    "rspice-ngspice-{}-shared-drain",
                    std::process::id()
                ));
                std::fs::create_dir_all(&work).unwrap();
                let (time, theirs) = run_ngspice(&deck, &["v(out)".to_string()], &work);
                let _ = std::fs::remove_dir_all(&work);
                let worst = time
                    .iter()
                    .zip(&theirs[0])
                    .map(|(&t, v)| (ours.at("v(out)", t).unwrap() - v).abs())
                    .fold(0.0, f64::max);
                if ours.time.len() != time.len() || worst > 5e-3 {
                    failures.push(format!(
                        "{what}: {} points, ngspice {}, up to {worst:.2e} V off",
                        ours.time.len(),
                        time.len()
                    ));
                }
            }
        }
    }
    assert!(failures.is_empty(), "\n{}", failures.join("\n"));
}

/// MOSFETs with Meyer and junction capacitances where the truncation error
/// sets the step (TMAX at or far above the edges, also TMAX = TSTOP), over two
/// periods: rspice must take ngspice's time points exactly. The second edge
/// also checks the breakpoints of a periodic pulse, and `maxord=4` that the
/// order stays at ngspice's 2.
#[test]
fn coarse_meyer_steps_match_ngspice() {
    if !ngspice_available() {
        if std::env::var("RSPICE_REQUIRE_NGSPICE").as_deref() == Ok("1") {
            panic!("ngspice not found but RSPICE_REQUIRE_NGSPICE=1");
        }
        eprintln!("ngspice not installed; skipping comparison");
        return;
    }
    const D: &str = "AD=20p AS=20p PD=14u PS=14u";
    let circuits = [
        (
            "switch",
            format!("RD vdd out 10k\nRG in g 5k\nM1 out g 0 0 n W=10u L=2u {D}\nCL out 0 20f\n"),
        ),
        (
            "buffer",
            format!(
                "M1 a in 0 0 n W=5u L=2u {D}\nM2 a in vdd vdd p W=10u L=2u {D}\nCA a 0 10f\n\
                 M3 out a 0 0 n W=5u L=2u {D}\nM4 out a vdd vdd p W=10u L=2u {D}\nCL out 0 50f\n"
            ),
        ),
        (
            "cascode",
            format!(
                "RD vdd out 5k\nVC c 0 3\nM1 out c x 0 n W=10u L=2u {D}\n\
                 M2 x in 0 0 n W=10u L=2u {D}\nCL out 0 20f\n"
            ),
        ),
    ];
    let model =
        "vto=0.7 kp=50u gamma=0.5 nsub=2e16 tox=20n cgso=2e-10 cgdo=2e-10 cj=2e-4 cjsw=1e-9";
    let mut failures = Vec::new();
    for level in [1, 2, 3, 6, 9] {
        for (name, circuit) in &circuits {
            for options in ["", "method=gear", "method=gear maxord=4"] {
                for tmax in ["0.5n", "24n"] {
                    let what = format!("{name} level {level} {options} tmax={tmax}");
                    let deck = format!(
                        "{what}\n\
                         .model n nmos(level={level} {model})\n\
                         .model p pmos(level={level} {})\n\
                         VDD vdd 0 5\n\
                         VIN in 0 PULSE(0 5 1n 0.3n 0.3n 5n 12n)\n\
                         {circuit}.options reltol=1e-3 {options}\n\
                         .tran 0.1n 24n 0 {tmax}\n.end\n",
                        model.replace("vto=", "vto=-")
                    );
                    let ours = run(&rspice::netlist::parse(&deck).unwrap())
                        .unwrap_or_else(|e| panic!("{what}: {e}"));
                    let work = std::env::temp_dir()
                        .join(format!("rspice-ngspice-{}-coarse-mos", std::process::id()));
                    std::fs::create_dir_all(&work).unwrap();
                    let (time, theirs) = run_ngspice(&deck, &["v(out)".to_string()], &work);
                    let _ = std::fs::remove_dir_all(&work);
                    let worst = time
                        .iter()
                        .zip(&theirs[0])
                        .map(|(&t, v)| (ours.at("v(out)", t).unwrap() - v).abs())
                        .fold(0.0, f64::max);
                    if ours.time.len() != time.len() || worst > 0.01 {
                        failures.push(format!(
                            "{what}: {} points, ngspice {}, up to {worst:.2e} V off",
                            ours.time.len(),
                            time.len()
                        ));
                    }
                }
            }
        }
    }
    assert!(failures.is_empty(), "\n{}", failures.join("\n"));
}

/// The same for the other devices: each keeps its charges and voltages from
/// its last evaluation, which with coarse steps decides the time points.
#[test]
fn coarse_steps_of_other_devices_match_ngspice() {
    if !ngspice_available() {
        if std::env::var("RSPICE_REQUIRE_NGSPICE").as_deref() == Ok("1") {
            panic!("ngspice not found but RSPICE_REQUIRE_NGSPICE=1");
        }
        eprintln!("ngspice not installed; skipping comparison");
        return;
    }
    let decks = [
        (
            "diode",
            (-3.0, 5.0),
            ".model d d(is=1e-14 rs=5 cjo=4p tt=10n)\n\
             RS in a 500\nD1 a out d\nRL out 0 1k\nCL out 0 5p\n",
        ),
        (
            "zener",
            (-5.0, 10.0),
            ".model d d(is=1e-13 rs=5 cjo=20p tt=10n bv=4 ibv=1m nbv=2)\n\
             RS in out 500\nD1 0 out d\nCL out 0 10p\n",
        ),
        (
            "reverse recovery",
            (-5.0, 10.0),
            ".model d d(is=1e-12 rs=0.1 cjo=5p tt=50n)\n\
             RS in a 20\nL1 a b 100n\nD1 b out d\nRL out 0 50\n",
        ),
        (
            "bjt",
            (0.0, 5.0),
            ".model q npn(is=1e-16 bf=120 br=3 vaf=60 ikf=10m ise=1e-15 tf=0.3n tr=5n \
             cje=0.6p cjc=0.8p xcjc=0.5 cjs=1.2p rb=200 rbm=20 rc=15 re=2 xtf=2 vtf=3 \
             itf=10m ptf=25)\n\
             VCC vcc 0 5\nRB in b 2k\nRC vcc out 1k\nQ1 out b 0 q\nCL out 0 2p\n",
        ),
        (
            "vbic",
            (0.0, 5.0),
            ".model q npn(level=4 is=1e-16 ibei=1e-18 iben=5e-15 ibci=2e-17 ibcn=5e-15 \
             cje=1p cjc=0.5p tf=20p tr=5n rcx=10 rci=0 rbx=10 rbi=40 re=2 rs=20 rbp=40 \
             vef=10 ver=4 ikf=20m isp=1e-15 cjep=0.1p cjcp=0.4p)\n\
             VCC vcc 0 5\nRB in b 1k\nQ1 vcc b out q\nRE out 0 1k\nCL out 0 5p\n",
        ),
        (
            "jfet",
            (-4.0, 0.0),
            ".model j njf(vto=-2 beta=1m lambda=0.02 rd=20 rs=20 cgs=2p cgd=1p is=1e-14)\n\
             VDD vdd 0 10\nRG in g 1k\nRD vdd out 2k\nJ1 out g 0 j\nCL out 0 1p\n",
        ),
        (
            "vdmos",
            (0.0, 10.0),
            ".model m vdmos(vto=3 kp=10 rg=2 rd=30m rs=10m rq=0.2 vq=3 cgdmax=1.5n \
             cgdmin=50p a=0.6 cgs=1.2n cjo=0.8n is=2e-12 rb=20m lambda=0.01)\n\
             VDD vdd 0 24\nRG in g 47\nM1 out g 0 m\nRD vdd out 4\nCL out 0 200p\n",
        ),
        (
            "bsim3",
            (0.0, 5.0),
            ".model n nmos(level=8 version=3.3.0 tox=7e-9 vth0=0.5 u0=400 cgso=2e-10 \
             cgdo=2e-10 cj=1e-3 cjsw=2e-10)\n\
             VDD vdd 0 3.3\nVC c 0 2\nRG in g 5k\nRD vdd out 5k\n\
             M1 out c x 0 n W=4u L=0.5u AD=2p AS=2p PD=6u PS=6u\n\
             M2 x g 0 0 n W=4u L=0.5u AD=2p AS=2p PD=6u PS=6u\n",
        ),
        (
            "behavioural source",
            (0.0, 5.0),
            ".model d d(is=1e-13 cjo=5p tt=5n)\n\
             RS in a 1k\nCA a 0 10p\nB1 b 0 V=2*tanh(3*(v(a)-1.5))+v(a)*v(a)/5\n\
             RB b out 100\nD1 out 0 d\nCL out 0 5p\n",
        ),
        (
            "current switch",
            (0.0, 5.0),
            ".model cs csw(it=1m ih=0.3m ron=10 roff=1meg)\n\
             VDD vdd 0 3\nR1 in a 1.5k\nCA a 0 5p\nVS a s 0\nRS s 0 500\n\
             W1 vdd out VS cs ON\nRL out 0 1k\nCL out 0 10p\n",
        ),
    ];
    let mut failures = Vec::new();
    for (name, (low, high), circuit) in decks {
        // One edge each way. After a whole pulse the comparison would be a
        // matter of luck: whether the time of its last corner comes out one
        // unit in the last place early or late decides ngspice's next step.
        for (edge, from, to) in [("rising", low, high), ("falling", high, low)] {
            for options in ["", "method=gear"] {
                for tmax in ["2n", "20n", "1u"] {
                    let what = format!("{name} {edge} {options} tmax={tmax}");
                    let deck = format!(
                        "{what}\n{circuit}VIN in 0 PULSE({from} {to} 50n 5n 5n 1u 2u)\n\
                         .options reltol=1e-3 {options}\n.tran 2n 400n 0 {tmax}\n.end\n"
                    );
                    let ours = run(&rspice::netlist::parse(&deck).unwrap())
                        .unwrap_or_else(|e| panic!("{what}: {e}"));
                    let work = std::env::temp_dir()
                        .join(format!("rspice-ngspice-{}-coarse-dev", std::process::id()));
                    std::fs::create_dir_all(&work).unwrap();
                    let (time, theirs) = run_ngspice(&deck, &["v(out)".to_string()], &work);
                    let _ = std::fs::remove_dir_all(&work);
                    let (lo, hi) = theirs[0]
                        .iter()
                        .fold((f64::MAX, f64::MIN), |(l, h), &v| (l.min(v), h.max(v)));
                    let worst = time
                        .iter()
                        .zip(&theirs[0])
                        .map(|(&t, v)| (ours.at("v(out)", t).unwrap() - v).abs())
                        .fold(0.0, f64::max)
                        / (hi - lo);
                    println!("{what}: {} points, {worst:.1e} of the swing", time.len());
                    if ours.time.len() != time.len() || worst > 0.002 {
                        failures.push(format!(
                            "{what}: {} points, ngspice {}, up to {worst:.2e} of the swing off",
                            ours.time.len(),
                            time.len()
                        ));
                    }
                }
            }
        }
    }
    assert!(failures.is_empty(), "\n{}", failures.join("\n"));
}

/// Transmission lines into nonlinear loads: ngspice's lines take their waves
/// from the last evaluated iterate, and whether a wave bends there decides
/// the breakpoints.
#[test]
fn lines_with_nonlinear_loads_match_ngspice() {
    if !ngspice_available() {
        if std::env::var("RSPICE_REQUIRE_NGSPICE").as_deref() == Ok("1") {
            panic!("ngspice not found but RSPICE_REQUIRE_NGSPICE=1");
        }
        eprintln!("ngspice not installed; skipping comparison");
        return;
    }
    let circuits = [
        (
            "clamp",
            "T1 a 0 b 0 Z0=50 TD=10n\nD1 b vdd d\nD2 0 b d\nCB b 0 3p\n\
             RO b out 10\nCO out 0 1p\n",
        ),
        (
            "lossless O line",
            "O1 a 0 b 0 ll\n.model ll ltra r=0 l=250n c=100p len=1\n\
             D1 b vdd d\nD2 0 b d\nRO b out 10\nCO out 0 1p\n",
        ),
        (
            "mosfet",
            "T1 a 0 b 0 Z0=50 TD=3n\nM1 out b 0 0 m W=50u L=2u\n\
             RL vdd out 200\nCL out 0 2p\nCB b 0 1p\n",
        ),
        (
            "bjt",
            "T1 a 0 b 0 Z0=75 TD=10n\nRB b bb 200\nQ1 out bb 0 q\n\
             RL vdd out 500\nCL out 0 2p\nCB b 0 0.5p\n",
        ),
    ];
    let mut failures = Vec::new();
    for (name, circuit) in circuits {
        for (edge, levels) in [("rising", "0.5 5"), ("falling", "5 0.5")] {
            for options in ["", "method=gear"] {
                for (tmax, tstop) in [("0.5n", "120n"), ("2n", "200n")] {
                    let what = format!("{name} {edge} {options} tmax={tmax}");
                    let deck = format!(
                        "{what}\n\
                         .model d d(is=1e-13 rs=5 cjo=2p tt=2n)\n\
                         .model m nmos(level=1 vto=1 kp=5m tox=20n cgso=3e-10 cgdo=3e-10 \
                         cbd=1p cbs=1p)\n\
                         .model q npn(is=1e-16 bf=100 cje=1p cjc=0.5p tf=0.2n tr=3n rb=50)\n\
                         VDD vdd 0 5\nVIN in 0 PULSE({levels} 20n 2n 2n 1u 2u)\n\
                         RS in a 25\n{circuit}.options reltol=1e-3 {options}\n\
                         .tran 1n {tstop} 0 {tmax}\n.end\n"
                    );
                    let ours = run(&rspice::netlist::parse(&deck).unwrap())
                        .unwrap_or_else(|e| panic!("{what}: {e}"));
                    let work = std::env::temp_dir()
                        .join(format!("rspice-ngspice-{}-lines", std::process::id()));
                    std::fs::create_dir_all(&work).unwrap();
                    let (time, theirs) = run_ngspice(&deck, &["v(out)".to_string()], &work);
                    let _ = std::fs::remove_dir_all(&work);
                    let worst = time
                        .iter()
                        .zip(&theirs[0])
                        .map(|(&t, v)| (ours.at("v(out)", t).unwrap() - v).abs())
                        .fold(0.0, f64::max);
                    println!("{what}: {} points, {worst:.1e} V", time.len());
                    if ours.time.len() != time.len() || worst > 0.005 {
                        failures.push(format!(
                            "{what}: {} points, ngspice {}, up to {worst:.2e} V off",
                            ours.time.len(),
                            time.len()
                        ));
                    }
                }
            }
        }
    }
    assert!(failures.is_empty(), "\n{}", failures.join("\n"));
}
