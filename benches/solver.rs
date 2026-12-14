//! Sparse against dense LU on large generated circuits.
//!
//! `cargo bench --bench solver` prints two markdown tables:
//!
//! 1. The linear solver alone, on the transient MNA matrix of RC ladders and
//!    RC grids: one dense factorisation, the sparse solver's first
//!    factorisation (ordering and pivoting), and a sparse refactorisation of
//!    the same pattern with new values (what every later Newton iteration,
//!    time step and frequency costs), each followed by one solve.
//! 2. Whole simulations (`.tran`, `.ac`) with `.options sparse` and
//!    `.options dense`.
//!
//! Dense runs are skipped above a size where they would take minutes.
//! `cargo bench --bench solver -- --quick` runs smaller sizes.

use rspice::analysis::mna::{Formula, Layout, Step};
use rspice::analysis::{run_all, AnalysisKind};
use rspice::circuit::Circuit;
use rspice::generate::{inverter_chain, rc_grid, rc_ladder};
use rspice::linalg::{dense, sparse::SparseLu, Matrix, Solver};
use rspice::netlist::parse;
use std::time::{Duration, Instant};

/// Median wall time of `f` over enough runs to fill about `budget`.
fn time<R>(budget: Duration, mut f: impl FnMut() -> R) -> Duration {
    let t0 = Instant::now();
    std::hint::black_box(f());
    let once = t0.elapsed();
    let runs = ((budget.as_secs_f64() / once.as_secs_f64().max(1e-9)) as usize).clamp(1, 200);
    let mut ts: Vec<Duration> = (0..runs)
        .map(|_| {
            let t = Instant::now();
            std::hint::black_box(f());
            t.elapsed()
        })
        .chain(std::iter::once(once))
        .collect();
    ts.sort();
    ts[ts.len() / 2]
}

fn fmt(d: Duration) -> String {
    let s = d.as_secs_f64();
    if s >= 1.0 {
        format!("{s:.2} s")
    } else if s >= 1e-3 {
        format!("{:.2} ms", s * 1e3)
    } else {
        format!("{:.1} µs", s * 1e6)
    }
}

/// Copy of `m` (on the same pattern) with every value scaled by a factor
/// between 0.99 and 1.01, as the next time step's values.
fn perturbed(m: &Matrix) -> Matrix {
    let mut out = Matrix::with_pattern(m.pattern().clone());
    for (r, c, v) in m.entries() {
        let f = 1.0 + 0.01 * (((r * 31 + c * 17) % 200) as f64 / 100.0 - 1.0);
        out.add(r, c, v * f);
    }
    out
}

fn solver_table(quick: bool) {
    let budget = Duration::from_millis(if quick { 200 } else { 1000 });
    let mut cases: Vec<(String, String)> = Vec::new();
    let ladders: &[usize] = if quick {
        &[100, 1000]
    } else {
        &[100, 1000, 3000, 10000, 100000]
    };
    let grids: &[usize] = if quick {
        &[10, 30]
    } else {
        &[10, 30, 50, 100, 200]
    };
    for &n in ladders {
        cases.push((format!("RC ladder, {n} stages"), rc_ladder(n)));
    }
    for &g in grids {
        cases.push((format!("RC grid, {g} x {g}"), rc_grid(g, g)));
    }
    println!("### Linear solver, transient MNA matrix\n");
    println!("| Circuit | Unknowns | nnz(A) | nnz(L+U) | Dense factor+solve | Sparse first factor+solve | Sparse refactor+solve | Speedup (dense / refactor) |");
    println!("| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |");
    for (name, deck) in &cases {
        let c: Circuit = parse(deck).unwrap();
        let layout = Layout::new(&c, &[]);
        let step = Step::new(Formula::Trapezoidal, 2, &[1e-9; 7], 0.5);
        let m = layout.matrix(&c, Some(step));
        let b: Vec<f64> = (0..m.n).map(|i| ((i % 7) as f64) - 3.0).collect();
        let n = m.n;

        let mut inner = Vec::new();
        for _ in 0..(if n > 50000 { 3 } else { 7 }) {
            // A fresh copy of the pattern, so nothing is cached on it.
            let mut fresh = Matrix::zeros(n);
            for (r, c2, v) in m.entries() {
                fresh.add(r, c2, v);
            }
            fresh.compress();
            let t = Instant::now();
            let lu = SparseLu::factor(&fresh).unwrap();
            std::hint::black_box(lu.solve(&b));
            inner.push(t.elapsed());
        }
        inner.sort();
        let first = inner[inner.len() / 2];

        let lu0 = SparseLu::factor(&m).unwrap();
        let (nl, nu) = lu0.nnz();
        let m2 = perturbed(&m);
        let refactor = time(budget, || {
            let lu = SparseLu::factor(&m2).unwrap();
            lu.solve(&b)
        });
        // Check the refactorisation against the dense solve where we can.
        let dense_cell = if n <= 3500 {
            let d = m2.to_dense();
            let dt = time(budget, || dense::Lu::factor(&d).unwrap().solve(&b));
            let xs = SparseLu::factor(&m2).unwrap().solve(&b);
            let xd = dense::Lu::factor(&d).unwrap().solve(&b);
            let peak = xd.iter().fold(0.0f64, |a, v| a.max(v.abs()));
            let err = xs
                .iter()
                .zip(&xd)
                .fold(0.0f64, |a, (p, q)| a.max((p - q).abs()));
            assert!(
                err <= 1e-9 * peak,
                "{name}: sparse and dense differ by {err:e}"
            );
            Some(dt)
        } else {
            None
        };
        let st = m.pattern().stats();
        assert!(
            st.refactors > 0,
            "{name}: refactorisation never used: {st:?}"
        );
        println!(
            "| {name} | {n} | {} | {} | {} | {} | {} | {} |",
            m.nnz(),
            nl + nu,
            dense_cell.map_or("(skipped)".into(), fmt),
            fmt(first),
            fmt(refactor),
            dense_cell.map_or("".into(), |d| format!(
                "{:.0}x",
                d.as_secs_f64() / refactor.as_secs_f64()
            )),
        );
    }
    println!();
}

fn simulate(
    c: &Circuit,
    solver: Solver,
) -> (Duration, Vec<(AnalysisKind, rspice::analysis::Waveforms)>) {
    let mut c = c.clone();
    c.options.solver = solver;
    let t = Instant::now();
    let w = run_all(&c).unwrap();
    (t.elapsed(), w)
}

fn simulation_table(quick: bool) {
    let mut cases: Vec<(String, String)> = vec![
        (
            "RC ladder, 200 stages, .tran".into(),
            rc_ladder(200) + ".tran 20n 4u\n",
        ),
        (
            "RC grid, 20 x 20, .tran".into(),
            rc_grid(20, 20) + ".tran 0.1n 300n\n",
        ),
        (
            "RC grid, 20 x 20, .ac".into(),
            rc_grid(20, 20) + ".ac dec 5 1k 10g\n",
        ),
        (
            "Inverter chain, 50 stages, .tran".into(),
            inverter_chain(50) + ".tran 0.05n 20n\n",
        ),
    ];
    if !quick {
        cases.push((
            "RC ladder, 1000 stages, .tran".into(),
            rc_ladder(1000) + ".tran 20n 4u\n",
        ));
        cases.push((
            "RC grid, 40 x 40, .tran".into(),
            rc_grid(40, 40) + ".tran 0.1n 300n\n",
        ));
        cases.push((
            "Inverter chain, 100 stages, .tran".into(),
            inverter_chain(100) + ".tran 0.05n 20n\n",
        ));
    }
    println!("### Whole simulations\n");
    println!("| Circuit | Unknowns | Points | Dense | Sparse | Speedup |");
    println!("| --- | ---: | ---: | ---: | ---: | ---: |");
    for (name, deck) in &cases {
        let c = parse(deck).unwrap();
        let n = Layout::new(&c, &[]).size;
        let (ts, ws) = simulate(&c, Solver::Sparse);
        let (td, wd) = simulate(&c, Solver::Dense);
        let points = ws.last().unwrap().1.time.len();
        assert_eq!(points, wd.last().unwrap().1.time.len(), "{name}");
        println!(
            "| {name} | {n} | {points} | {} | {} | {:.0}x |",
            fmt(td),
            fmt(ts),
            td.as_secs_f64() / ts.as_secs_f64()
        );
    }
    println!();
}

fn main() {
    let quick = std::env::args().any(|a| a == "--quick");
    solver_table(quick);
    simulation_table(quick);
}
