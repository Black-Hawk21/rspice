//! The sparse solver against the dense one.
//!
//! Every deck in `examples/`, and generated circuits large enough to need
//! real fill-reducing ordering, is simulated twice: with the default sparse
//! LU and with `.options dense`. Both solve the same equations, so every
//! analysis must give the same points and the same values to rounding
//! error (well inside every Newton and truncation-error tolerance).

use rspice::analysis::{run_all_with, AcFormat, AnalysisKind, Waveforms};
use rspice::circuit::Circuit;
use rspice::generate::{inverter_chain, rc_grid, rc_ladder};
use rspice::linalg::Solver;
use rspice::netlist::parse;

/// Allowed difference, relative to the largest magnitude of the signal.
const REL_TOL: f64 = 1e-7;

fn run(c: &Circuit, solver: Solver) -> Vec<(AnalysisKind, Waveforms)> {
    let mut c = c.clone();
    c.options.solver = solver;
    run_all_with(&c, AcFormat::ReIm).unwrap_or_else(|e| panic!("{solver:?}: {e}"))
}

/// Compare the sparse and dense results of `c`; returns the failures.
fn compare(name: &str, c: &Circuit) -> Vec<String> {
    let sparse = run(c, Solver::Sparse);
    let dense = run(c, Solver::Dense);
    let mut fails = Vec::new();
    assert_eq!(sparse.len(), dense.len(), "{name}");
    for ((ks, s), (kd, d)) in sparse.iter().zip(&dense) {
        assert_eq!(ks, kd, "{name}");
        let what = format!("{name} {}", ks.name());
        if s.names != d.names || s.time.len() != d.time.len() {
            fails.push(format!(
                "{what}: {} points of {:?}, dense has {} of {:?}",
                s.time.len(),
                s.names,
                d.time.len(),
                d.names
            ));
            continue;
        }
        let cols = std::iter::once((&s.time, &d.time)).chain(s.data.iter().zip(&d.data));
        let labels = std::iter::once(&s.scale).chain(&s.names);
        for (label, (a, b)) in labels.zip(cols) {
            let peak = b.iter().fold(0.0f64, |m, v| m.max(v.abs()));
            let worst = a
                .iter()
                .zip(b.iter())
                .fold(0.0f64, |m, (x, y)| m.max((x - y).abs()));
            // A sensitivity is a finite difference over a 1e-6 relative
            // step, and `.disto` takes second differences of device
            // Jacobians over 2e-5 V: both magnify the solvers' round-off in
            // the operating point (1e-13 V is 0.7% of the sensitivity to
            // RD in `sens_dc_mos_levels`).
            let tol = if ks.name() == "sens" || ks.name().starts_with("disto") {
                2e-2
            } else {
                REL_TOL
            };
            if worst > tol * peak + 1e-15 {
                fails.push(format!(
                    "{what} {label}: differs by {worst:e} (peak {peak:e})"
                ));
            }
        }
    }
    fails
}

#[test]
fn every_example_deck_matches_dense() {
    let mut decks: Vec<_> = std::fs::read_dir(concat!(env!("CARGO_MANIFEST_DIR"), "/examples"))
        .unwrap()
        .map(|e| e.unwrap().path())
        .filter(|p| p.extension().is_some_and(|x| x == "cir"))
        .collect();
    decks.sort();
    assert!(decks.len() >= 30);
    let mut fails = Vec::new();
    for p in &decks {
        let name = p.file_name().unwrap().to_string_lossy().to_string();
        let c = rspice::netlist::parse_file(p).unwrap();
        fails.extend(compare(&name, &c));
    }
    assert!(fails.is_empty(), "\n{}", fails.join("\n"));
}

#[test]
fn generated_circuits_match_dense() {
    let decks = [
        (
            "rc ladder",
            rc_ladder(150)
                + ".op\n.ac dec 5 1k 100meg\n.tran 20n 4u\n.noise v(n150) V1 dec 3 1k 10meg\n",
        ),
        (
            "rc grid",
            rc_grid(12, 12) + ".op\n.ac dec 4 1k 1g\n.tran 0.1n 3u\n.tf v(g11_11) V1\n",
        ),
        (
            "inverter chain",
            inverter_chain(12) + ".op\n.ac dec 4 1k 1g\n.tran 0.05n 20n\n",
        ),
    ];
    let mut fails = Vec::new();
    for (name, deck) in &decks {
        fails.extend(compare(name, &parse(deck).unwrap()));
    }
    assert!(fails.is_empty(), "\n{}", fails.join("\n"));
}

#[test]
fn options_select_the_solver() {
    let c = parse("t\nR1 a 0 1\n.options dense\n.op\n").unwrap();
    assert_eq!(c.options.solver, Solver::Dense);
    let c = parse("t\nR1 a 0 1\n.options dense reltol=1e-4 sparse\n.op\n").unwrap();
    assert_eq!(c.options.solver, Solver::Sparse);
    assert_eq!(c.options.reltol, 1e-4);
    assert_eq!(
        parse("t\nR1 a 0 1\n.op\n").unwrap().options.solver,
        Solver::Sparse
    );
}

#[test]
fn singular_circuits_are_reported_by_both_solvers() {
    for solver in [Solver::Sparse, Solver::Dense] {
        // A floating node only reachable through a capacitor, at DC.
        let mut c = parse("cap\nI1 0 a AC 1\nC1 a 0 1n\n.ac lin 2 0 1k\n").unwrap();
        c.options.solver = solver;
        let e = rspice::analysis::ac::ac(&c).unwrap_err().to_string();
        assert!(e.contains("v(a)"), "{solver:?}: {e}");
        // A loop of voltage sources.
        let mut c = parse("loop\nV1 a 0 1\nV2 a 0 2\nR1 a 0 1\n.op\n").unwrap();
        c.options.solver = solver;
        assert!(rspice::analysis::dc::op(&c).is_err(), "{solver:?}");
    }
}
