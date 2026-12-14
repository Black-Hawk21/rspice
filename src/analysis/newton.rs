//! Newton-Raphson for circuits with nonlinear devices.
//!
//! The linear part of the circuit is assembled by [`super::mna::Layout`] as
//! usual; each iteration adds every device linearised at the present
//! solution (its Jacobian into the matrix, the rest of its current into the
//! right-hand side) and solves again, until the solution stops moving.
//! Junction voltages are limited between iterations as in SPICE.
//!
//! For DC, if plain Newton fails, ngspice's fallbacks from `cktop.c` follow:
//! dynamic GMIN stepping (a shunt conductance on every node, reduced by an
//! adaptive factor) and then Gillespie source stepping (all sources ramped
//! up from zero). The last resort, ngspice's transient operating point, is
//! in [`super::tran`].

use super::mna::{Layout, Step};
use crate::circuit::Circuit;
use crate::devices::switch::{FirstMode, SwitchStates};
use crate::devices::{terminal_voltages, Eval, Mat, MAX_TERMINALS};
use crate::linalg::{Lu, Matrix};

pub const DC_MAX_ITER: usize = 150;

/// Charge-storage state of one device at the last accepted time point.
#[derive(Debug, Clone, Copy, Default)]
pub struct ChargeHistory {
    pub v: [f64; MAX_TERMINALS],
    pub q: [f64; MAX_TERMINALS],
    /// Capacitive current into each terminal (charge and Meyer parts).
    pub i: [f64; MAX_TERMINALS],
    /// Charge moved through the Meyer capacitances since the start of the
    /// transient, per terminal: the Meyer capacitances are integrated as
    /// this charge, as in ngspice.
    pub qm: [f64; MAX_TERMINALS],
    /// Meyer capacitances; a step uses the average of its two ends, as
    /// SPICE does.
    pub meyer: Mat,
}

/// Meyer capacitances averaged over a step.
fn avg_meyer(e: &Eval, h: &ChargeHistory) -> Mat {
    let mut m = e.meyer;
    for (row, old) in m.iter_mut().zip(h.meyer) {
        for (a, b) in row.iter_mut().zip(old) {
            *a = 0.5 * (*a + b);
        }
    }
    m
}

/// How charges are treated: ignored (DC) or integrated over a step.
#[derive(Clone, Copy)]
pub enum Integration<'a> {
    Dc,
    /// `hist` is each device's state at the last accepted point and
    /// `ih[k][t]` the history term ([`Step::history`]) of the total charge
    /// at terminal `t` of device `k`. `prev` is the solution at the last
    /// accepted point: Newton starts from a prediction but limits the first
    /// junction-voltage step relative to `prev`, as SPICE devices do.
    Tran {
        step: Step,
        hist: &'a [ChargeHistory],
        ih: &'a [[f64; MAX_TERMINALS]],
        prev: &'a [f64],
        /// Time at the end of the step (read by behavioural sources).
        time: f64,
    },
}

impl Integration<'_> {
    fn time(&self) -> f64 {
        match self {
            Integration::Dc => 0.0,
            Integration::Tran { time, .. } => *time,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NrFailure {
    /// Singular matrix at this unknown.
    Singular(usize),
    NoConvergence,
}

/// Total charge at each terminal (device charge plus the charge moved
/// through the Meyer capacitances) for a step ending at voltages `v` with
/// device state `e`.
fn total_charge(e: &Eval, v: &[f64; MAX_TERMINALS], h: &ChargeHistory) -> [f64; MAX_TERMINALS] {
    let meyer = avg_meyer(e, h);
    let mut q = [0.0; MAX_TERMINALS];
    for t in 0..MAX_TERMINALS {
        q[t] = e.q[t] + h.qm[t];
        for u in 0..MAX_TERMINALS {
            q[t] += meyer[t][u] * (v[u] - h.v[u]);
        }
    }
    q
}

/// Capacitive terminal currents, `ag[0] * Q + history`.
fn cap_currents(
    q: &[f64; MAX_TERMINALS],
    step: Step,
    ih: &[f64; MAX_TERMINALS],
) -> [f64; MAX_TERMINALS] {
    let mut i = [0.0; MAX_TERMINALS];
    for t in 0..MAX_TERMINALS {
        i[t] = step.ag[0] * q[t] + ih[t];
    }
    i
}

/// Device charge state at solution `x`: the starting point of a transient
/// (`Integration::Dc`, no current) or the state after an accepted step.
pub fn charge_history(c: &Circuit, x: &[f64], integ: Integration) -> Vec<ChargeHistory> {
    c.devices
        .iter()
        .enumerate()
        .map(|(k, d)| {
            let v = terminal_voltages(d, x);
            let e = d.eval(&v);
            let (i, qm) = match integ {
                Integration::Tran { step, hist, ih, .. } => {
                    let q = total_charge(&e, &v, &hist[k]);
                    let mut qm = q;
                    for (m, dq) in qm.iter_mut().zip(e.q) {
                        *m -= dq;
                    }
                    (cap_currents(&q, step, &ih[k]), qm)
                }
                Integration::Dc => ([0.0; MAX_TERMINALS], [0.0; MAX_TERMINALS]),
            };
            ChargeHistory {
                v,
                q: e.q,
                i,
                qm,
                meyer: e.meyer,
            }
        })
        .collect()
}

/// Newton-Raphson from `x`, on the linear system `a`, `b` plus the devices.
/// `gshunt` is added from every node to ground (GMIN stepping).
#[allow(clippy::too_many_arguments)]
pub fn newton(
    c: &Circuit,
    a: &Matrix,
    b: &[f64],
    x: Vec<f64>,
    integ: Integration,
    gshunt: f64,
    max_iter: usize,
    sw: &mut SwitchStates,
) -> Result<Vec<f64>, NrFailure> {
    let mut iters = 0;
    let mut x = x;
    newton_counted(c, a, b, &mut x, integ, gshunt, max_iter, sw, &mut iters)?;
    Ok(x)
}

/// [`newton`] in place on `x`, adding the number of iterations taken to
/// `iters`. On failure `x` holds the last iterate.
#[allow(clippy::too_many_arguments)]
fn newton_counted(
    c: &Circuit,
    a: &Matrix,
    b: &[f64],
    x: &mut Vec<f64>,
    integ: Integration,
    gshunt: f64,
    max_iter: usize,
    sw: &mut SwitchStates,
    iters: &mut usize,
) -> Result<(), NrFailure> {
    let first_mode = std::mem::replace(&mut sw.first, FirstMode::Float);
    let nodes = c.num_nodes() - 1;
    let mut last: Vec<Option<[f64; MAX_TERMINALS]>> = vec![None; c.devices.len()];
    // Starting from a real previous solution there is nothing to initialise.
    let reference = match integ {
        Integration::Tran { prev, .. } => Some(prev),
        Integration::Dc => x.iter().any(|&v| v != 0.0).then_some(x.as_slice()),
    };
    if let Some(r) = reference {
        for (l, d) in last.iter_mut().zip(&c.devices) {
            *l = Some(terminal_voltages(d, r));
        }
    }
    let branch = Layout::new(c, &[]).branch;
    for iter in 0..max_iter {
        *iters += 1;
        let mut m = a.clone();
        let mut rhs = b.to_vec();
        let mut limited_any = false;
        crate::devices::behavioral::stamp_newton(c, &branch, x, integ.time(), &mut m, &mut rhs)
            .map_err(|_| NrFailure::NoConvergence)?;
        let mode = if iter == 0 {
            first_mode
        } else {
            FirstMode::Float
        };
        // Switches read the control at ngspice's `CKTrhsOld`: on the first
        // iteration of a time point that is the last accepted solution, not
        // the extrapolated starting guess.
        let x_sw = match (iter, integ) {
            (0, Integration::Tran { prev, .. }) => prev,
            _ => x,
        };
        limited_any |= crate::devices::switch::stamp_newton(c, &branch, x_sw, sw, mode, &mut m);
        for (k, d) in c.devices.iter().enumerate() {
            let (vl, limited) = d.limit(terminal_voltages(d, x), last[k]);
            last[k] = Some(vl);
            limited_any |= limited;
            let e = d.eval(&vl);
            let mut i = e.i;
            let mut g = e.g;
            if let Integration::Tran { step, hist, ih, .. } = integ {
                let alpha = step.ag[0];
                let q = total_charge(&e, &vl, &hist[k]);
                let ic = cap_currents(&q, step, &ih[k]);
                let meyer = avg_meyer(&e, &hist[k]);
                for t in 0..MAX_TERMINALS {
                    i[t] += ic[t];
                    for u in 0..MAX_TERMINALS {
                        g[t][u] += alpha * (e.c[t][u] + meyer[t][u]);
                    }
                }
            }
            for (t, &nt) in d.nodes.iter().enumerate() {
                let Some(r) = Layout::row(nt) else { continue };
                let mut constant = i[t];
                for (u, &nu) in d.nodes.iter().enumerate() {
                    constant -= g[t][u] * vl[u];
                    if let Some(col) = Layout::row(nu) {
                        m.add(r, col, g[t][u]);
                    }
                }
                rhs[r] -= constant;
            }
        }
        if gshunt > 0.0 {
            for r in 0..nodes {
                m.add(r, r, gshunt);
            }
        }
        let lu = Lu::factor(&m).map_err(|e| NrFailure::Singular(e.column))?;
        let x_new = lu.solve(&rhs);
        if x_new.iter().any(|v| !v.is_finite()) {
            return Err(NrFailure::NoConvergence);
        }
        let opt = &c.options;
        let converged = x_new.iter().zip(x.iter()).enumerate().all(|(k, (&n, &o))| {
            let tol = if k < nodes { opt.vntol } else { opt.abstol };
            (n - o).abs() <= opt.reltol * n.abs().max(o.abs()) + tol
        });
        *x = x_new;
        if converged && !limited_any && iter > 0 {
            return Ok(());
        }
    }
    Err(NrFailure::NoConvergence)
}

/// ngspice's iteration limits: ITL1 for an operating point, ITL2 for each
/// step of GMIN or source stepping.
pub const ITL1: usize = 100;
pub const ITL2: usize = 50;

/// DC solution with ngspice's fallbacks (`cktop.c`): plain Newton from
/// `x0`; then dynamic GMIN stepping (a conductance on every node, reduced
/// from 1e-3 by an adaptive factor, backing off when a step fails); then
/// Gillespie source stepping (all sources ramped up from zero with an
/// adaptive increment, after a GMIN ladder for the zero-source solution).
/// `sw` holds the switch states; its `first` mode says how the first
/// iteration decides them (`Init` for a fresh operating point).
pub fn solve_dc(
    c: &Circuit,
    a: &Matrix,
    b: &[f64],
    x0: Vec<f64>,
    sw: &mut SwitchStates,
) -> Result<Vec<f64>, NrFailure> {
    solve_dc_last(c, a, b, x0, sw).map_err(|(e, _)| e)
}

/// [`solve_dc`], returning on failure also the last iterate of source
/// stepping (with `sw` in its switch states), from which ngspice starts
/// its transient operating point.
pub fn solve_dc_last(
    c: &Circuit,
    a: &Matrix,
    b: &[f64],
    x0: Vec<f64>,
    sw: &mut SwitchStates,
) -> Result<Vec<f64>, (NrFailure, Vec<f64>)> {
    let first_mode = sw.first;
    let first = match newton(c, a, b, x0, Integration::Dc, 0.0, DC_MAX_ITER, sw) {
        Ok(x) => return Ok(x),
        Err(e) => e,
    };
    let start = sw.clone();
    if let Some(x) = dynamic_gmin(c, a, b, sw, first_mode) {
        return Ok(x);
    }
    *sw = start;
    gillespie_src(c, a, b, sw, first_mode).map_err(|x| (first, x))
}

/// `dynamic_gmin` of ngspice's `cktop.c` (Berkeley SPICE3 / ngspice, BSD
/// licence; Thomas L. Quarles, Paolo Nenzi).
fn dynamic_gmin(
    c: &Circuit,
    a: &Matrix,
    b: &[f64],
    sw: &mut SwitchStates,
    first_mode: FirstMode,
) -> Option<Vec<f64>> {
    const GMIN_FACTOR: f64 = 10.0;
    let gtarget = crate::analysis::mna::GMIN;
    let mut x = vec![0.0; b.len()];
    let mut old_x = x.clone();
    let mut old_sw = sw.clone();
    let mut factor = GMIN_FACTOR;
    let mut old_gmin = 1e-2;
    let mut diag = old_gmin / factor;
    sw.first = first_mode;
    loop {
        let mut iters = 0;
        let mut xt = x.clone();
        match newton_counted(
            c,
            a,
            b,
            &mut xt,
            Integration::Dc,
            diag,
            ITL2,
            sw,
            &mut iters,
        ) {
            Ok(()) => {
                x = xt;
                sw.first = FirstMode::Float;
                if diag <= gtarget {
                    break;
                }
                old_x.clone_from(&x);
                old_sw = sw.clone();
                if iters <= ITL2 / 4 {
                    factor = (factor * factor.sqrt()).min(GMIN_FACTOR);
                }
                if iters > 3 * ITL2 / 4 {
                    factor = factor.sqrt().max(1.00005);
                }
                old_gmin = diag;
                if diag < factor * gtarget {
                    factor = diag / gtarget;
                    diag = gtarget;
                } else {
                    diag /= factor;
                }
            }
            Err(_) => {
                if factor < 1.00005 {
                    break;
                }
                factor = factor.sqrt().sqrt();
                diag = old_gmin / factor;
                x.clone_from(&old_x);
                *sw = old_sw.clone();
            }
        }
    }
    newton(c, a, b, x, Integration::Dc, 0.0, ITL1, sw).ok()
}

/// `gillespie_src` of ngspice's `cktop.c`.
fn gillespie_src(
    c: &Circuit,
    a: &Matrix,
    b: &[f64],
    sw: &mut SwitchStates,
    first_mode: FirstMode,
) -> Result<Vec<f64>, Vec<f64>> {
    let scaled = |f: f64| -> Vec<f64> { b.iter().map(|v| v * f).collect() };
    let mut x = vec![0.0; b.len()];
    sw.first = first_mode;
    // All sources at zero, with a GMIN ladder if that alone fails.
    let zero = scaled(0.0);
    let mut ok = match newton(c, a, &zero, x.clone(), Integration::Dc, 0.0, ITL2, sw) {
        Ok(xn) => {
            x = xn;
            true
        }
        Err(_) => false,
    };
    if !ok {
        let mut diag = crate::analysis::mna::GMIN * 1e10;
        for _ in 0..=10 {
            match newton(c, a, &zero, x.clone(), Integration::Dc, diag, ITL2, sw) {
                Ok(xn) => {
                    x = xn;
                    ok = true;
                }
                Err(_) => {
                    ok = false;
                    break;
                }
            }
            diag /= 10.0;
            sw.first = FirstMode::Float;
        }
    }
    if !ok {
        return Err(x);
    }
    let mut conv_fact = 0.0;
    let mut raise = 0.001;
    let mut old_x = x.clone();
    let mut old_sw = sw.clone();
    let mut src_fact: f64 = conv_fact + raise;
    loop {
        let mut iters = 0;
        let res = newton_counted(
            c,
            a,
            &scaled(src_fact),
            &mut x,
            Integration::Dc,
            0.0,
            ITL2,
            sw,
            &mut iters,
        );
        sw.first = FirstMode::Float;
        match res {
            Ok(()) => {
                conv_fact = src_fact;
                old_x.clone_from(&x);
                old_sw = sw.clone();
                src_fact = conv_fact + raise;
                if iters <= ITL2 / 4 {
                    raise *= 1.5;
                }
                if iters > 3 * ITL2 / 4 {
                    raise *= 0.5;
                }
            }
            Err(_) => {
                if src_fact - conv_fact < 1e-8 {
                    break;
                }
                raise = (raise / 10.0).min(0.01);
                src_fact = conv_fact;
                x.clone_from(&old_x);
                *sw = old_sw.clone();
            }
        }
        if src_fact > 1.0 {
            src_fact = 1.0;
        }
        if raise < 1e-7 || conv_fact >= 1.0 {
            break;
        }
    }
    // As in ngspice, a failure leaves the last iterate (not the last
    // converged point) for the transient operating point.
    if conv_fact == 1.0 {
        Ok(x)
    } else {
        Err(x)
    }
}
