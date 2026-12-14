//! Behavioural sources (`B`, and `E`/`G`/`F`/`H` with `VALUE=`, `TABLE` or
//! `POLY`): an expression of node voltages, branch currents and time,
//! linearised for Newton-Raphson and AC analysis with exact derivatives
//! from [`Grad`], as ngspice's ASRC device does with its derivative trees.

use crate::analysis::mna::Layout;
use crate::circuit::{BInput, Circuit, ElementKind};
use crate::complex::Complex;
use crate::expr::{Expr, Funcs, Grad};
use crate::linalg::Matrix;

/// Value and partial derivatives of a behavioural expression at solution
/// `x`: `(f, [(unknown, df/dx[unknown])])`. Inputs on ground, time or the
/// temperature have no unknown. `temp` is the circuit temperature in
/// kelvin (`temper` reads it in Celsius).
pub fn evaluate(
    expr: &Expr,
    inputs: &[BInput],
    branch: &[Option<usize>],
    x: &[f64],
    time: f64,
    temp: f64,
) -> Result<(f64, Vec<(usize, f64)>), String> {
    let n = inputs.len();
    let mut unknowns = Vec::with_capacity(n);
    let vals: Vec<Grad> = inputs
        .iter()
        .enumerate()
        .map(|(k, inp)| {
            let (u, v) = match *inp {
                BInput::Node(node) => (Layout::row(node), Layout::voltage(x, node)),
                BInput::Branch(e) => {
                    let b = branch[e].expect("controlling element has a branch");
                    (Some(b), x[b])
                }
                BInput::Time => (None, time),
                BInput::Temper => (None, temp - crate::devices::temp::CELSIUS0),
            };
            unknowns.push(u);
            match u {
                Some(_) => Grad::var(k, n, v),
                None => Grad { v, d: Vec::new() },
            }
        })
        .collect();
    let g = expr.eval_with(&|_| None, &Funcs::new(), &vals)?;
    let mut d = Vec::new();
    for (k, dk) in g.d.iter().enumerate() {
        if let Some(u) = unknowns[k] {
            if *dk != 0.0 {
                d.push((u, *dk));
            }
        }
    }
    if !g.v.is_finite() {
        return Err("behavioural source evaluated to a non-finite value".into());
    }
    Ok((g.v, d))
}

/// Stamp every behavioural source, linearised at `x`, into the Newton
/// system `m`, `rhs`.
pub fn stamp_newton(
    c: &Circuit,
    branch: &[Option<usize>],
    x: &[f64],
    time: f64,
    m: &mut Matrix,
    rhs: &mut [f64],
) -> Result<(), String> {
    for (idx, e) in c.elements.iter().enumerate() {
        let ElementKind::Behavioral {
            voltage,
            ref expr,
            ref inputs,
        } = e.kind
        else {
            continue;
        };
        let (f, d) = evaluate(expr, inputs, branch, x, time, c.options.temp)?;
        // f(x) ~ f0 + sum d_j (x_j - x0_j) = const + sum d_j x_j.
        let constant = f - d.iter().map(|&(u, g)| g * x[u]).sum::<f64>();
        if voltage {
            // v(pos) - v(neg) - f(x) = 0 on the branch row.
            let k = branch[idx].unwrap();
            for &(u, g) in &d {
                m.add(k, u, -g);
            }
            rhs[k] += constant;
        } else {
            // Current f leaves `pos` and enters `neg`.
            for (node, s) in [(e.pos, 1.0), (e.neg, -1.0)] {
                if let Some(r) = Layout::row(node) {
                    for &(u, g) in &d {
                        m.add(r, u, s * g);
                    }
                    rhs[r] -= s * constant;
                }
            }
        }
    }
    Ok(())
}

/// Small-signal stamp of a behavioural source at operating point `op`:
/// its derivatives, written through `entry(row, col, value)`.
pub fn ac_entries(
    c: &Circuit,
    layout: &Layout,
    idx: usize,
    op: &[f64],
    mut entry: impl FnMut(usize, usize, Complex),
) {
    let e = &c.elements[idx];
    let ElementKind::Behavioral {
        voltage,
        ref expr,
        ref inputs,
    } = e.kind
    else {
        return;
    };
    let Ok((_, d)) = evaluate(expr, inputs, &layout.branch, op, 0.0, c.options.temp) else {
        return;
    };
    if voltage {
        let k = layout.branch[idx].unwrap();
        for &(u, g) in &d {
            entry(k, u, Complex::from(-g));
        }
    } else {
        for (node, s) in [(e.pos, 1.0), (e.neg, -1.0)] {
            if let Some(r) = Layout::row(node) {
                for &(u, g) in &d {
                    entry(r, u, Complex::from(s * g));
                }
            }
        }
    }
}

/// Matrix positions a behavioural source can stamp (for the shared
/// sparsity pattern).
pub fn pattern(c: &Circuit, layout: &Layout, idx: usize) -> Vec<(usize, usize)> {
    let e = &c.elements[idx];
    let ElementKind::Behavioral {
        voltage,
        ref inputs,
        ..
    } = e.kind
    else {
        return Vec::new();
    };
    let cols: Vec<usize> = inputs
        .iter()
        .filter_map(|i| match *i {
            BInput::Node(n) => Layout::row(n),
            BInput::Branch(b) => layout.branch[b],
            BInput::Time | BInput::Temper => None,
        })
        .collect();
    let rows: Vec<usize> = if voltage {
        vec![layout.branch[idx].unwrap()]
    } else {
        [e.pos, e.neg]
            .iter()
            .filter_map(|&n| Layout::row(n))
            .collect()
    };
    rows.iter()
        .flat_map(|&r| cols.iter().map(move |&k| (r, k)))
        .collect()
}
