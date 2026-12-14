//! Cross-check `.noise`, `.tf`, `.four` and `.meas` against ngspice.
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
//! - `.meas`: every result ngspice prints, to a relative error of 1e-5
//!   (ngspice prints six digits) for linear circuits and 1e-3 with
//!   semiconductors; a measurement that fails in ngspice must fail here.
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

/// `.meas` results as ngspice prints them in batch mode
/// (`name = value ...`). ngspice reports failures on stderr, so a
/// measurement missing here failed.
fn parse_meas(stdout: &str) -> HashMap<String, f64> {
    let mut values = HashMap::new();
    for l in stdout.lines() {
        let Some((k, rest)) = l.split_once('=') else {
            continue;
        };
        let k = k.trim();
        if k.is_empty() || k.contains(' ') || l.starts_with(' ') {
            continue;
        }
        if let Some(v) = rest.split_whitespace().next().and_then(|v| v.parse().ok()) {
            values.insert(k.to_string(), v);
        }
    }
    values
}

fn check_meas(name: &str, c: &Circuit, deck: &str, work: &Path, tol: f64) -> Vec<String> {
    let stdout = run_ngspice(deck, "", work);
    let theirs = parse_meas(&stdout);
    let (_, ours) = rspice::analysis::run_all_meas(c, rspice::analysis::AcFormat::MagPhase)
        .unwrap_or_else(|e| panic!("{}: {}", name, e));
    let mut failures = Vec::new();
    for m in &ours {
        match theirs.get(&m.name) {
            Some(&t) => {
                let err = (m.value - t).abs() / t.abs().max(1e-30);
                if !(err <= tol || (m.value - t).abs() < 1e-15) {
                    failures.push(format!(
                        "{}: .meas {} = {:e}, ngspice {:e}",
                        name, m.name, m.value, t
                    ));
                }
            }
            None if !m.value.is_nan() => failures.push(format!(
                "{}: .meas {} = {:e}, but fails in ngspice",
                name, m.name, m.value
            )),
            None => {}
        }
    }
    failures
}

/// DC `.sens`: every sensitivity rspice computes must match ngspice's,
/// element values and semiconductor parameters alike. AC
/// sensitivities are not compared: ngspice 42 reports wrong values (see
/// `tests/analyses.rs` for the finite-difference check).
fn check_sens(name: &str, c: &Circuit, deck: &str, work: &Path, tol: f64) -> Vec<String> {
    let mut failures = Vec::new();
    if c.sens.as_ref().is_some_and(|s| s.ac.is_some()) {
        return failures;
    }
    let theirs = printed_values(&run_ngspice(deck, "print all", work));
    let ours = rspice::analysis::sens::sens_dc(c).unwrap();
    // Where ngspice 42 is wrong, as finite differences of the operating
    // point show: a diode's RS (ngspice does not update the series
    // conductance, so it reports 0) and a MOSFET's IS (ngspice reports
    // -21192 where re-solving gives -3909 V/A in `sens_dc_mos_jfet`).
    // MOSFET levels 2, 3, 6 and 9: ngspice's results are off by up to
    // orders of magnitude (TOX, U0, DELTA, IS, L, W) from re-solving its
    // own operating point; the unit tests in `sens.rs` check these against
    // finite differences instead.
    let higher_level = |dev: &str| {
        c.devices.iter().any(|d| {
            d.name == dev
                && d.source.as_ref().is_some_and(|s| {
                    s.letter == b'm' && s.card.params.iter().any(|(k, v)| k == "level" && *v != 1.0)
                })
        })
    };
    let ngspice_wrong = |n: &str| {
        let dev = n.split([':', '_']).next().unwrap_or(n);
        higher_level(dev)
            || n.split_once(':').is_some_and(|(dev, p)| {
                (dev.starts_with('d') && p == "rs") || (dev.starts_with('m') && p == "is")
            })
    };
    for (n, col) in ours.names.iter().zip(&ours.data) {
        if ngspice_wrong(n) {
            continue;
        }
        match theirs.get(n) {
            Some(&t) => {
                // ngspice reports parameters without effect as ~1e-10
                // (round-off of its reload), not 0.
                if rel_err(col[0], t, 1e-12) > tol && (col[0] - t).abs() > 1e-9 {
                    failures.push(format!(
                        "{}: sens {} = {:e}, ngspice {:e}",
                        name, n, col[0], t
                    ));
                }
            }
            None => failures.push(format!("{}: ngspice has no sensitivity {}", name, n)),
        }
    }
    failures
}

/// `.pz`: the same poles and zeros, in the same order (ngspice prints six
/// digits; with semiconductors the operating points differ slightly).
fn check_pz(name: &str, c: &Circuit, deck: &str, work: &Path, tol: f64) -> Vec<String> {
    let stdout = run_ngspice(deck, "print all", work);
    let mut theirs: HashMap<String, (f64, f64)> = HashMap::new();
    for l in stdout.lines() {
        let Some((k, v)) = l.split_once(" = ") else {
            continue;
        };
        let k = k.trim();
        if !(k.starts_with("pole(") || k.starts_with("zero(")) {
            continue;
        }
        if let Some((re, im)) = v.trim().split_once(',') {
            if let (Ok(re), Ok(im)) = (re.trim().parse(), im.trim().parse()) {
                theirs.insert(k.to_string(), (re, im));
            }
        }
    }
    let r = rspice::analysis::pz::pz(c).unwrap();
    let mut failures = Vec::new();
    let mut count = 0;
    for (kind, roots) in [("pole", &r.poles), ("zero", &r.zeros)] {
        let scale = roots.iter().fold(0.0f64, |m, z| m.max(z.abs()));
        for (k, z) in roots.iter().enumerate() {
            let key = format!("{}({})", kind, k + 1);
            count += 1;
            match theirs.get(&key) {
                Some(&(re, im)) => {
                    let d = ((z.re - re).powi(2) + (z.im - im).powi(2)).sqrt();
                    if d > tol * z.abs() + 1e-9 * scale {
                        failures.push(format!(
                            "{}: {} = {:e}{:+e}j, ngspice {:e}{:+e}j",
                            name, key, z.re, z.im, re, im
                        ));
                    }
                }
                None => failures.push(format!("{}: ngspice has no {}", name, key)),
            }
        }
    }
    if count != theirs.len() {
        failures.push(format!(
            "{}: {} roots, ngspice {}",
            name,
            count,
            theirs.len()
        ));
    }
    failures
}

/// `.disto` against ngspice: every node voltage of every result plot
/// (harmonics, or intermodulation products), relative to the largest
/// value of that signal over the sweep.
fn check_disto(name: &str, c: &Circuit, deck: &str, work: &Path, tol: f64) -> Vec<String> {
    use rspice::analysis::disto::{disto, DistoResult};
    let plots = match disto(c).unwrap() {
        DistoResult::Harmonics { second, third } => vec![("2f1", second), ("3f1", third)],
        DistoResult::Intermod { sum, diff, third } => {
            vec![("f1+f2", sum), ("f1-f2", diff), ("2f1-f2", third)]
        }
    };
    let volts: Vec<String> = plots[0]
        .1
        .names
        .iter()
        .filter(|n| n.starts_with("v("))
        .cloned()
        .collect();
    let mut control = String::new();
    for k in 0..plots.len() {
        control.push_str(&format!(
            "setplot disto{}\nwrdata disto_{}.txt {}\n",
            k + 1,
            k,
            volts.join(" ")
        ));
    }
    run_ngspice(deck, control.trim_end(), work);
    // ngspice 42's level 1 to 3 MOSFETs take the first-order kernel where
    // the 2 f1 one belongs in their 2 f1 - f2 product (mos1dist.c,
    // mos2dist.c, mos3dist.c), so that product is not comparable there.
    let mos_bug = c.devices.iter().any(|d| {
        matches!(d.kind, rspice::devices::DeviceKind::Mosfet(ref m) if m.model.level <= 3 || m.model.level == 9)
    });
    let mut failures = Vec::new();
    for (k, (label, ours)) in plots.iter().enumerate() {
        if *label == "2f1-f2" && mos_bug {
            continue;
        }
        let text = std::fs::read_to_string(work.join(format!("disto_{}.txt", k))).unwrap();
        let rows: Vec<Vec<f64>> = text
            .lines()
            .skip(1)
            .map(|l| l.split_whitespace().map(|x| x.parse().unwrap()).collect())
            .collect();
        if rows.len() != ours.freq.len() {
            failures.push(format!(
                "{}: disto {}: {} points, ngspice {}",
                name,
                label,
                ours.freq.len(),
                rows.len()
            ));
            continue;
        }
        let plot_peak = rows
            .iter()
            .flat_map(|r| r[1..].chunks(2).map(|z| z[0].hypot(z[1])))
            .fold(0.0f64, f64::max);
        for (j, v) in volts.iter().enumerate() {
            let col = ours.signal(v).unwrap();
            let theirs: Vec<rspice::complex::Complex> = rows
                .iter()
                .map(|r| rspice::complex::Complex::new(r[1 + 2 * j], r[2 + 2 * j]))
                .collect();
            let peak = theirs.iter().fold(0.0f64, |m, z| m.max(z.abs()));
            for (i, (a, b)) in col.iter().zip(&theirs).enumerate() {
                if (*a - *b).abs() > tol * peak + 1e-12 * plot_peak {
                    failures.push(format!(
                        "{}: disto {} {} at f = {:e}: {}, ngspice {}",
                        name, label, v, ours.freq[i], a, b
                    ));
                    break;
                }
            }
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
    // RSPICE_EXAMPLE=part restricts the run to matching decks.
    if let Ok(part) = std::env::var("RSPICE_EXAMPLE") {
        decks.retain(|p| p.to_string_lossy().contains(&part));
    }

    let mut failures = Vec::new();
    let mut checked = 0;
    let mut meas_checked = 0;
    for path in decks {
        let name = path.file_stem().unwrap().to_string_lossy().to_string();
        let deck = std::fs::read_to_string(&path).unwrap();
        let circuit = rspice::netlist::parse_file(&path).unwrap();
        if circuit.noise.is_none()
            && circuit.sens.is_none()
            && circuit.pz.is_none()
            && circuit.disto.is_none()
            && circuit.tf.is_none()
            && circuit.four.is_empty()
            && circuit.meas.is_empty()
        {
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
        if circuit.pz.is_some() {
            failures.extend(check_pz(&name, &circuit, &deck, &work, tol.max(1e-5)));
        }
        if circuit.disto.is_some() {
            failures.extend(check_disto(&name, &circuit, &deck, &work, 1e-3));
        }
        if circuit.sens.is_some() {
            // ngspice prints five digits.
            failures.extend(check_sens(&name, &circuit, &deck, &work, tol.max(2e-5)));
        }
        if !circuit.meas.is_empty() {
            let tol = if circuit.devices.is_empty() {
                1e-5
            } else {
                1e-3
            };
            failures.extend(check_meas(&name, &circuit, &deck, &work, tol));
            meas_checked += 1;
        }
        checked += 1;
        let _ = std::fs::remove_dir_all(&work);
    }
    if std::env::var("RSPICE_EXAMPLE").is_err() {
        assert!(checked >= 3, "expected .noise, .tf and .four example decks");
        assert!(meas_checked >= 3, "expected .meas example decks");
    }
    assert!(failures.is_empty(), "\n{}", failures.join("\n"));
}
