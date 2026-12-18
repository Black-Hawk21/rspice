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
use crate::circuit::{Circuit, ElementKind};
use crate::devices::bjt::ExcessStep;
use crate::devices::switch::{FirstMode, SwitchStates};
use crate::devices::{
    cap_between, terminal_voltages, Device, DeviceKind, Eval, Mat, MAX_TERMINALS,
};
use crate::linalg::{Lu, Matrix};

pub const DC_MAX_ITER: usize = 150;

/// Where the circuit was last evaluated, that is, what the last linear system
/// of a Newton iteration was set up from: the iterate before the solution.
/// [`newton`] updates it, also when it fails: like ngspice's MOSFETs, whose
/// turn-on voltage in the limiting is that of the last evaluation, whatever
/// became of the step.
#[derive(Debug, Clone, Default)]
pub struct Loads {
    /// The terminal voltages of every device (after limiting).
    pub devices: Vec<[f64; MAX_TERMINALS]>,
    /// The unknowns, from which linear elements take their voltages and
    /// currents (ngspice's `CKTrhsOld`).
    pub x: Vec<f64>,
}

/// Charge-storage state of one device at the last accepted time point.
#[derive(Debug, Clone, Copy, Default)]
pub struct ChargeHistory {
    /// Terminal voltages the state below was evaluated at.
    pub v: [f64; MAX_TERMINALS],
    /// `v` at the accepted point before this one (for the predictor).
    pub v_prev: [f64; MAX_TERMINALS],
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
    /// The device's truncation-error charges ([`Device::lte_slots`]):
    /// `qlte[k]` is the charge of slot `k`, with the Meyer part integrated
    /// as ngspice integrates its `qgs`, `qgd`, `qgb`.
    pub qlte: [f64; MAX_TERMINALS],
    /// The Meyer part of `qlte`.
    pub qlte_meyer: [f64; MAX_TERMINALS],
    /// `qlte` at the accepted point before this one (for the predictor).
    pub qlte_prev: [f64; MAX_TERMINALS],
    /// Delayed forward transport current of a BJT with excess phase (PTF)
    /// at this accepted point and the one before it (ngspice's `cexbc`).
    pub excess: [f64; 2],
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

/// Whether two sets of node voltages differ by no more than the round-off of
/// solving for them, judged by the largest voltage.
fn same_to_round_off(a: &[f64], b: &[f64]) -> bool {
    let scale = a.iter().fold(0.0f64, |m, v| m.max(v.abs()));
    a.iter().zip(b).all(|(a, b)| (a - b).abs() <= 1e-12 * scale)
}

/// How far round-off alone can move each branch current of the solution `x`
/// of the linear system `m`, whose first `nodes` rows are Kirchhoff's current
/// law: a small multiple of the last digit of the currents it balances.
fn current_round_off(m: &Matrix, x: &[f64], nodes: usize) -> Vec<f64> {
    const DIGITS: f64 = 1e-14;
    let mut sums = vec![0.0; nodes];
    for (r, k, v) in m.entries() {
        if r < nodes {
            sums[r] += (v * x[k]).abs();
        }
    }
    let mut noise = vec![0.0f64; x.len() - nodes];
    for (r, k, v) in m.entries() {
        if r < nodes && k >= nodes && v != 0.0 {
            noise[k - nodes] = noise[k - nodes].max(DIGITS * sums[r] / v.abs());
        }
    }
    noise
}

/// Currents and conductances of one device at its last evaluation.
#[derive(Clone, Copy, Default)]
struct Evaluated {
    v: [f64; MAX_TERMINALS],
    i: [f64; MAX_TERMINALS],
    g: Mat,
}

/// The convergence test JFETs make on their own in ngspice (`jfetload.c`):
/// the currents into the given terminals, now `i` (with the capacitive part),
/// must be what the last linearisation predicted for the new voltages `v`
/// (before limiting). The same test of the other devices has no effect in
/// ngspice 42, where `NIiter` ignores its result or `NEWCONV` leaves it out.
fn currents_settled(
    c: &Circuit,
    terminals: [usize; 2],
    last: &Evaluated,
    v: &[f64; MAX_TERMINALS],
    i: &[f64; MAX_TERMINALS],
) -> bool {
    let opt = &c.options;
    terminals.iter().all(|&t| {
        let change: f64 = (0..MAX_TERMINALS)
            .map(|u| last.g[t][u] * (v[u] - last.v[u]))
            .sum();
        let predicted = last.i[t] + change;
        let tol = opt.reltol * predicted.abs().max(i[t].abs()) + opt.abstol;
        (predicted - i[t]).abs() < tol
    })
}

/// Whether `d` has gate capacitances of the Meyer kind, whose charge
/// depends on the path taken and not only on the present voltages.
fn has_meyer(d: &Device) -> bool {
    matches!(d.kind, DeviceKind::Mosfet(_) | DeviceKind::Vdmos(_))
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
        /// History term of each device's truncation-error charges
        /// ([`ChargeHistory::qlte`]).
        slot_ih: &'a [[f64; MAX_TERMINALS]],
        /// The first step after t = 0 (ngspice's `MODEINITTRAN`).
        first: bool,
        /// `delta / delta_old`: on the first iteration the Meyer charges
        /// are extrapolated from the last two points by this factor, as
        /// ngspice's MOSFETs do in `MODEINITPRED`.
        xfact: f64,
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

/// A device's truncation-error charges for a step ending at voltages `v`
/// with device state `e`: the total and its Meyer part. The Meyer part is
/// integrated over the step with the average of the capacitances at its two
/// ends, as in ngspice; without a history (the transient's starting point)
/// it is `C v`.
fn slot_charges(
    d: &Device,
    e: &Eval,
    v: &[f64; MAX_TERMINALS],
    hist: Option<&ChargeHistory>,
) -> ([f64; MAX_TERMINALS], [f64; MAX_TERMINALS]) {
    let mut total = e.qlte;
    let mut part = [0.0; MAX_TERMINALS];
    for (s, slot) in d.lte_slots().iter().enumerate() {
        let Some((a, b)) = *slot else { continue };
        let vab = v[a] - v[b];
        part[s] = match hist {
            None => -e.meyer[a][b] * vab,
            Some(h) => {
                let cavg = -0.5 * (e.meyer[a][b] + h.meyer[a][b]);
                h.qlte_meyer[s] + cavg * (vab - (h.v[a] - h.v[b]))
            }
        };
        total[s] += part[s];
    }
    (total, part)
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
///
/// `loads` are the voltages each device was last evaluated at
/// ([`newton`]). The devices keep their state from
/// there, as ngspice does, and not from `x`, the solution of that last
/// linear system: where Meyer capacitances are all a node has, the two can
/// lie on different sides of a jump of the capacitance, and the next time
/// points then follow another solution than ngspice's.
pub fn charge_history(
    c: &Circuit,
    x: &[f64],
    loads: Option<&Loads>,
    integ: Integration,
) -> Vec<ChargeHistory> {
    c.devices
        .iter()
        .enumerate()
        .map(|(k, d)| {
            let v = match loads {
                Some(l) => l.devices[k],
                None => terminal_voltages(d, x),
            };
            let e = d.eval(&v);
            let excess = match (d.excess_phase(), integ) {
                (None, _) => [0.0; 2],
                (Some(q), Integration::Dc) => [q.excess_start(&v); 2],
                (
                    Some(q),
                    Integration::Tran {
                        step, hist, xfact, ..
                    },
                ) => {
                    let past = hist[k].excess;
                    let filter = ExcessStep {
                        h: step.h,
                        ratio: xfact,
                        past,
                    };
                    [q.excess_filter(&v, &filter).v, past[0]]
                }
            };
            let v_prev = match integ {
                Integration::Tran { hist, .. } => hist[k].v,
                Integration::Dc => v,
            };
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
            let (qlte, qlte_meyer) = match integ {
                Integration::Dc => slot_charges(d, &e, &v, None),
                Integration::Tran { hist, .. } => slot_charges(d, &e, &v, Some(&hist[k])),
            };
            let qlte_prev = match integ {
                Integration::Dc => qlte,
                Integration::Tran { hist, .. } => hist[k].qlte,
            };
            ChargeHistory {
                v,
                v_prev,
                q: e.q,
                i,
                qm,
                meyer: e.meyer,
                qlte,
                qlte_meyer,
                qlte_prev,
                excess,
            }
        })
        .collect()
}

/// Newton-Raphson from `x`, on the linear system `a`, `b` plus the devices.
/// `gshunt` is added from every node to ground (GMIN stepping). `loads`
/// (empty at first) is where the circuit was last evaluated.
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
    loads: &mut Loads,
) -> Result<Vec<f64>, NrFailure> {
    newton_scaled(c, a, b, x, integ, gshunt, max_iter, sw, loads, 1.0)
}

/// [`newton`] with the `.nodeset` values scaled by `src_fact`, as the
/// sources are during source stepping.
#[allow(clippy::too_many_arguments)]
fn newton_scaled(
    c: &Circuit,
    a: &Matrix,
    b: &[f64],
    x: Vec<f64>,
    integ: Integration,
    gshunt: f64,
    max_iter: usize,
    sw: &mut SwitchStates,
    loads: &mut Loads,
    src_fact: f64,
) -> Result<Vec<f64>, NrFailure> {
    let mut iters = 0;
    let mut x = x;
    newton_counted(
        c, a, b, &mut x, integ, gshunt, max_iter, sw, loads, &mut iters, src_fact,
    )?;
    Ok(x)
}

/// ngspice's `INITF` phases of an operating point (`niiter.c`): the first
/// iteration (`MODEINITJCT`) and those after it until they converge
/// (`MODEINITFIX`) hold `.nodeset` nodes at their values and
/// `OFF` devices at zero bias; after that (`MODEINITFLOAT`) everything is
/// free.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Phase {
    Jct,
    Fix,
    Float,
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
    loads: &mut Loads,
    iters: &mut usize,
    src_fact: f64,
) -> Result<(), NrFailure> {
    // ngspice 42's NIiter never gives up before 100 iterations, whatever
    // ITL1, ITL2 or ITL4 say (those still steer GMIN and source stepping).
    let max_iter = max_iter.max(100);
    let first_mode = std::mem::replace(&mut sw.first, FirstMode::Float);
    let has_nodeset = !c.nodesets.is_empty();
    let initf = matches!(integ, Integration::Dc) && first_mode == FirstMode::Init;
    let mut phase = if initf { Phase::Jct } else { Phase::Float };
    // One more iteration after leaving MODEINITFIX when there are
    // nodesets (ngspice's `ipass`).
    let mut ipass = false;
    if initf {
        // ngspice also starts the iteration from the nodeset values.
        for &(n, v) in &c.nodesets {
            if let Some(r) = Layout::row(n) {
                x[r] = v * src_fact;
            }
        }
    }
    let nodes = c.num_nodes() - 1;
    let mut last: Vec<Option<[f64; MAX_TERMINALS]>> = vec![None; c.devices.len()];
    let fresh = loads.devices.len() != c.devices.len();
    if fresh {
        loads.devices = vec![[0.0; MAX_TERMINALS]; c.devices.len()];
    }
    // Starting from a real previous solution there is nothing to initialise.
    let reference = match integ {
        Integration::Tran { prev, .. } => Some(prev),
        Integration::Dc if initf => None,
        Integration::Dc => x.iter().any(|&v| v != 0.0).then_some(x.as_slice()),
    };
    if let Some(r) = reference {
        for (l, d) in last.iter_mut().zip(&c.devices) {
            *l = Some(terminal_voltages(d, r));
        }
    }
    if let Integration::Tran { hist, .. } = integ {
        for (l, h) in last.iter_mut().zip(hist) {
            *l = Some(h.v);
        }
    }
    let branch = Layout::new(c, &[]).branch;
    // Absolute tolerance of every unknown. The port currents of transmission
    // lines are tested like voltages, as ngspice creates them (`CKTmkVolt` in
    // `trasetup.c`, `ltraset.c`).
    let mut tols = vec![c.options.vntol; x.len()];
    for (e, row) in c.elements.iter().zip(&branch) {
        let line = matches!(e.kind, ElementKind::TLine { .. } | ElementKind::Ltra { .. });
        if let (Some(row), false) = (row, line) {
            tols[*row] = c.options.abstol;
        }
    }
    let mut two_back: Option<Vec<f64>> = None;
    let mut evaluated = vec![Evaluated::default(); c.devices.len()];
    for iter in 0..=max_iter {
        *iters += 1;
        loads.x.clone_from(x);
        let mut m = a.clone();
        let mut rhs = b.to_vec();
        let mut limited_any = false;
        crate::devices::behavioral::stamp_newton(c, &branch, x, integ.time(), &mut m, &mut rhs)
            .map_err(|_| NrFailure::NoConvergence)?;
        let mode = if iter == 0 || phase != Phase::Float {
            first_mode
        } else {
            FirstMode::Float
        };
        limited_any |= crate::devices::switch::stamp_newton(c, &branch, x, sw, mode, &mut m);
        for (k, d) in c.devices.iter().enumerate() {
            // ngspice's MODEINITPRED: devices extrapolate their own last two
            // voltages, which are not exactly those of the solution.
            let mut v = terminal_voltages(d, x);
            if let (0, Integration::Tran { hist, xfact, .. }) = (iter, integ) {
                v = d.predict(&hist[k].v, &hist[k].v_prev, xfact, &v);
            }
            let (vl, limited) = if d.off && phase != Phase::Float {
                ([0.0; MAX_TERMINALS], false)
            } else {
                let at = (!fresh || iter > 0).then_some(loads.devices[k]);
                d.limit(v, last[k], at)
            };
            last[k] = Some(vl);
            loads.devices[k] = vl;
            limited_any |= limited;
            let mut e = d.eval_newton(&vl, if limited { &v } else { &vl });
            if let (
                Some(q),
                Integration::Tran {
                    step, hist, xfact, ..
                },
            ) = (d.excess_phase(), integ)
            {
                let filter = ExcessStep {
                    h: step.h,
                    ratio: xfact,
                    past: hist[k].excess,
                };
                q.delay_transport(&mut e, &vl, &filter);
            }
            let mut i = e.i;
            let mut g = e.g;
            if let Integration::Tran {
                step,
                hist,
                ih,
                slot_ih,
                first,
                xfact,
                ..
            } = integ
            {
                let alpha = step.ag[0];
                let h = &hist[k];
                let mut q = total_charge(&e, &vl, h);
                let mut cap = avg_meyer(&e, h);
                for (row, dev) in cap.iter_mut().zip(e.c) {
                    for (a, b) in row.iter_mut().zip(dev) {
                        *a += b;
                    }
                }
                if iter == 0 && has_meyer(d) {
                    let (now, _) = slot_charges(d, &e, &vl, Some(h));
                    for (s, slot) in d.lte_slots().iter().enumerate() {
                        let Some((a, b)) = *slot else { continue };
                        // MODEINITPRED: the gate charges are extrapolated,
                        // not integrated from the capacitances.
                        let pred = (1.0 + xfact) * h.qlte[s] - xfact * h.qlte_prev[s];
                        q[a] += pred - now[s];
                        q[b] -= pred - now[s];
                        if first {
                            // MODEINITTRAN: no gate capacitances yet.
                            let current = alpha * pred + slot_ih[k][s];
                            i[a] -= current;
                            i[b] += current;
                            let c_ab = cap[a][b];
                            cap_between(&mut cap, a, b, c_ab);
                        }
                    }
                }
                let ic = cap_currents(&q, step, &ih[k]);
                for t in 0..MAX_TERMINALS {
                    i[t] += ic[t];
                    for u in 0..MAX_TERMINALS {
                        g[t][u] += alpha * cap[t][u];
                    }
                }
            }
            if let DeviceKind::Jfet(_) = d.kind {
                // Drain and gate.
                limited_any |= !currents_settled(c, [0, 1], &evaluated[k], &v, &i);
                evaluated[k] = Evaluated { v: vl, i, g };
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
        if iter == max_iter {
            // ngspice gives up only after evaluating the circuit once more,
            // which is where the next attempt starts from.
            return Err(NrFailure::NoConvergence);
        }
        if gshunt > 0.0 {
            for r in 0..nodes {
                m.add(r, r, gshunt);
            }
        }
        if phase != Phase::Float {
            // ngspice pins a nodeset node (with 1e10 on the diagonal when
            // branch currents also enter its row).
            const PIN: f64 = 1e10;
            for &(n, v) in &c.nodesets {
                if let Some(r) = Layout::row(n) {
                    m.add(r, r, PIN);
                    rhs[r] += PIN * v * src_fact;
                }
            }
        }
        let lu = Lu::factor(&m).map_err(|e| NrFailure::Singular(e.column))?;
        let x_new = lu.solve(&rhs);
        if x_new.iter().any(|v| !v.is_finite()) {
            return Err(NrFailure::NoConvergence);
        }
        let close = |a: &[f64], b: &[f64]| {
            let mut pairs = a.iter().zip(b).zip(&tols);
            pairs.all(|((&a, &b), tol)| {
                (a - b).abs() <= c.options.reltol * a.abs().max(b.abs()) + tol
            })
        };
        let converged = close(&x_new, x);
        // With tight tolerances the round-off of the node voltages alone can
        // make a branch current alternate between two values for ever: take
        // the midpoint. Cycles in which a voltage moves are left to fail, as
        // in ngspice: at a jump of the Meyer capacitances the midpoint is
        // not a solution, and the shorter step ngspice goes on with decides
        // which solution the circuit follows.
        let mut x_new = x_new;
        let mut converged = converged;
        if iter >= 20 && !converged && same_to_round_off(&x_new[..nodes], &x[..nodes]) {
            // At very short steps the capacitor currents at a node are large
            // and cancel to far fewer digits than ABSTOL asks for.
            let noise = current_round_off(&m, &x_new, nodes);
            converged = (nodes..x_new.len()).all(|k| {
                let tol = c.options.reltol * x_new[k].abs().max(x[k].abs()) + tols[k];
                (x_new[k] - x[k]).abs() <= tol.max(noise[k - nodes])
            });
        }
        if iter >= 20 && !converged && same_to_round_off(&x_new[..nodes], &x[..nodes]) {
            if let Some(older) = &two_back {
                if close(&x_new, older) {
                    for (n, o) in x_new.iter_mut().zip(x.iter()) {
                        *n = 0.5 * (*n + o);
                    }
                }
            }
        }
        two_back = Some(x.clone());
        *x = x_new;
        match phase {
            Phase::Jct => phase = Phase::Fix,
            Phase::Fix => {
                if converged && !limited_any {
                    phase = Phase::Float;
                }
                ipass = has_nodeset;
            }
            Phase::Float => {
                if converged && !limited_any && iter > 0 {
                    if ipass {
                        ipass = false;
                        continue;
                    }
                    return Ok(());
                }
                ipass = false;
            }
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
    solve_dc_last(c, a, b, x0, sw, &mut Loads::default()).map_err(|(e, _)| e)
}

/// [`solve_dc`], also leaving in `loads` where the circuit was last evaluated,
/// from which a transient starts, and returning on failure the last iterate of
/// source stepping (with `sw` in its switch states), from which ngspice starts
/// its transient operating point.
pub fn solve_dc_last(
    c: &Circuit,
    a: &Matrix,
    b: &[f64],
    x0: Vec<f64>,
    sw: &mut SwitchStates,
    loads: &mut Loads,
) -> Result<Vec<f64>, (NrFailure, Vec<f64>)> {
    let first_mode = sw.first;
    let first = match newton(
        c,
        a,
        b,
        x0,
        Integration::Dc,
        0.0,
        c.options.itl1.unwrap_or(DC_MAX_ITER),
        sw,
        loads,
    ) {
        Ok(x) => return Ok(x),
        Err(e) => e,
    };
    let start = sw.clone();
    if let Some(x) = dynamic_gmin(c, a, b, sw, loads, first_mode) {
        return Ok(x);
    }
    *sw = start;
    gillespie_src(c, a, b, sw, loads, first_mode).map_err(|x| (first, x))
}

/// `dynamic_gmin` of ngspice's `cktop.c` (Berkeley SPICE3 / ngspice, BSD
/// licence; Thomas L. Quarles, Paolo Nenzi).
fn dynamic_gmin(
    c: &Circuit,
    a: &Matrix,
    b: &[f64],
    sw: &mut SwitchStates,
    loads: &mut Loads,
    first_mode: FirstMode,
) -> Option<Vec<f64>> {
    const GMIN_FACTOR: f64 = 10.0;
    let gtarget = c.options.gmin;
    let itl2 = c.options.itl2;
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
            itl2,
            sw,
            loads,
            &mut iters,
            1.0,
        ) {
            Ok(()) => {
                x = xt;
                sw.first = FirstMode::Float;
                if diag <= gtarget {
                    break;
                }
                old_x.clone_from(&x);
                old_sw = sw.clone();
                if iters <= itl2 / 4 {
                    factor = (factor * factor.sqrt()).min(GMIN_FACTOR);
                }
                if iters > 3 * itl2 / 4 {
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
    newton(
        c,
        a,
        b,
        x,
        Integration::Dc,
        0.0,
        c.options.itl1.unwrap_or(ITL1),
        sw,
        loads,
    )
    .ok()
}

/// `gillespie_src` of ngspice's `cktop.c`.
fn gillespie_src(
    c: &Circuit,
    a: &Matrix,
    b: &[f64],
    sw: &mut SwitchStates,
    loads: &mut Loads,
    first_mode: FirstMode,
) -> Result<Vec<f64>, Vec<f64>> {
    let itl2 = c.options.itl2;
    let scaled = |f: f64| -> Vec<f64> { b.iter().map(|v| v * f).collect() };
    let mut x = vec![0.0; b.len()];
    sw.first = first_mode;
    // All sources at zero, with a GMIN ladder if that alone fails.
    let zero = scaled(0.0);
    let mut ok = match newton_scaled(
        c,
        a,
        &zero,
        x.clone(),
        Integration::Dc,
        0.0,
        itl2,
        sw,
        loads,
        0.0,
    ) {
        Ok(xn) => {
            x = xn;
            true
        }
        Err(_) => false,
    };
    if !ok {
        let mut diag = c.options.gmin * 1e10;
        for _ in 0..=10 {
            match newton_scaled(
                c,
                a,
                &zero,
                x.clone(),
                Integration::Dc,
                diag,
                itl2,
                sw,
                loads,
                0.0,
            ) {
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
            itl2,
            sw,
            loads,
            &mut iters,
            src_fact,
        );
        sw.first = FirstMode::Float;
        match res {
            Ok(()) => {
                conv_fact = src_fact;
                old_x.clone_from(&x);
                old_sw = sw.clone();
                src_fact = conv_fact + raise;
                if iters <= itl2 / 4 {
                    raise *= 1.5;
                }
                if iters > 3 * itl2 / 4 {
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
