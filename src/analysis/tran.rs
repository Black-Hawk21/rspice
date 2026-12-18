//! Transient analysis with adaptive time steps and trapezoidal /
//! backward-Euler integration.
//!
//! Each capacitor and inductor is replaced by its companion model for the
//! step, which turns the circuit into a resistive network solved with MNA
//! (plus Newton-Raphson when there are nonlinear devices). For a linear
//! circuit the MNA matrix only depends on the step size and method, so LU
//! factors are cached for steps that repeat (such as steps at TMAX).
//!
//! The step size follows ngspice: it is set from the local truncation error
//! of every charge and flux (tolerances RELTOL, ABSTOL, CHGTOL, TRTOL from
//! `.options`), cut by 8 when Newton-Raphson fails within ITL4 iterations,
//! capped at TMAX, and lands exactly on source breakpoints (pulse corners,
//! PWL points). After t = 0 and each breakpoint the order drops to one
//! (backward Euler) to damp the trapezoidal rule's ringing, and goes back
//! to two once the error estimate allows a longer step that way.
//!
//! Output is every accepted time point, as ngspice writes by default, or the
//! TSTEP grid with `.options interp`.

use super::mna::{Formula, History, Layout, Step, MAX_ORDER};
use super::newton::{self, ChargeHistory, Integration, Loads};
use super::tline;
use super::{SimError, Waveforms};
use crate::circuit::{Circuit, ElementKind, Method, SimOptions, TimeScale, TranSpec, Waveform};
use crate::devices::switch::{FirstMode, SwitchStates};
use crate::devices::{DeviceKind, MAX_TERMINALS};
use crate::linalg::{Lu, Matrix};
use std::collections::HashMap;

/// DC operating point at time `t` (sources evaluated at `t`), with optional
/// node voltages pinned as for `.ic`. Returns the full MNA solution vector.
pub fn operating_point(
    c: &Circuit,
    t: f64,
    ts: TimeScale,
    pins: &[(usize, f64)],
) -> Result<(Layout, Vec<f64>), SimError> {
    full_operating_point(c, t, ts, pins).map(|op| (op.layout, op.x))
}

/// An operating point with what a transient starting from it needs.
struct OpPoint {
    layout: Layout,
    x: Vec<f64>,
    /// The switch states it settled in.
    sw: SwitchStates,
    /// Where the circuit was last evaluated (`None` for a linear circuit).
    loads: Option<Loads>,
}

/// [`operating_point`] with the device and switch states.
fn full_operating_point(
    c: &Circuit,
    t: f64,
    ts: TimeScale,
    pins: &[(usize, f64)],
) -> Result<OpPoint, SimError> {
    let layout = Layout::new(c, pins);
    let m = layout.matrix(c, None);
    let b = layout.rhs(c, t, ts, None, &[]);
    let mut sw = SwitchStates::new(c);
    if c.is_nonlinear() {
        let mut loads = Loads::default();
        let start = vec![0.0; layout.size];
        let x = match newton::solve_dc_last(c, &m, &b, start, &mut sw, &mut loads) {
            Ok(x) => x,
            Err((e, last)) if pins.is_empty() => {
                sw.commit();
                let (x, sw, loads) = transient_op(c, &layout, t, last, sw)
                    .map_err(|_| nr_error(&layout, c, e, t, None))?;
                return Ok(OpPoint {
                    layout,
                    x,
                    sw,
                    loads: Some(loads),
                });
            }
            Err((e, _)) => return Err(nr_error(&layout, c, e, t, None)),
        };
        sw.commit();
        return Ok(OpPoint {
            layout,
            x,
            sw,
            loads: Some(loads),
        });
    }
    match factor(&layout, c, &m, t) {
        Ok(lu) => Ok(OpPoint {
            x: lu.solve(&b),
            layout,
            sw,
            loads: None,
        }),
        // A node with no DC path (only capacitors, current sources):
        // ngspice still finds an operating point with its transient op.
        Err(e) if pins.is_empty() => {
            let zero = vec![0.0; layout.size];
            let (x, sw, _) = transient_op(c, &layout, t, zero, sw).map_err(|_| e)?;
            Ok(OpPoint {
                layout,
                x,
                sw,
                loads: None,
            })
        }
        Err(e) => Err(e),
    }
}

/// ngspice's transient operating point (`optran.c`, Holger Vogt, BSD
/// licence), its last resort when GMIN and source stepping fail: starting
/// from the last iterate, integrate for 10 us with steps of at most 100 ns
/// and the sources held at their values at `t`, and take the end point.
pub(super) fn transient_op(
    c: &Circuit,
    layout: &Layout,
    t: f64,
    x: Vec<f64>,
    sw: SwitchStates,
) -> Result<(Vec<f64>, SwitchStates, Loads), SimError> {
    const OP_STEP: f64 = 100e-9;
    const OP_FINAL: f64 = 10e-6;
    let hist = element_history(c, layout, &x);
    let run = March {
        tstep: OP_STEP,
        tstop: OP_FINAL,
        max_step: OP_STEP,
        bps: vec![OP_FINAL],
        record_from: f64::INFINITY,
        source_time: Some(t),
        uic: false,
    };
    march(c, layout, &run, (x, None), &hist, sw, None).map(|(x, sw, _, dev)| {
        let devices = dev.iter().map(|h| h.v).collect();
        (x.clone(), sw, Loads { devices, x })
    })
}

/// Capacitor voltages and inductor currents read from a solution.
fn element_history(c: &Circuit, layout: &Layout, x: &[f64]) -> Vec<History> {
    let mut hist = vec![History::default(); c.elements.len()];
    for (idx, e) in c.elements.iter().enumerate() {
        let v = Layout::voltage(x, e.pos) - Layout::voltage(x, e.neg);
        match e.kind {
            ElementKind::Capacitor { .. } => hist[idx] = History { v, i: 0.0 },
            ElementKind::Inductor { .. } => {
                hist[idx] = History {
                    v,
                    i: x[layout.branch[idx].unwrap()],
                }
            }
            _ => {}
        }
    }
    hist
}

/// Convert a Newton failure to a [`SimError`]. `t` is the time point
/// (`step` = `Some` during a transient step, `None` for an operating point).
pub(super) fn nr_error(
    layout: &Layout,
    c: &Circuit,
    e: newton::NrFailure,
    t: f64,
    step: Option<f64>,
) -> SimError {
    match e {
        newton::NrFailure::Singular(col) => SimError::Singular {
            unknown: layout.unknown_name(c, col),
            time: t,
        },
        newton::NrFailure::NoConvergence => SimError::NoConvergence {
            at: match step {
                Some(h) => format!("t = {:e} s (step {:e} s)", t, h),
                None => "the operating point".to_string(),
            },
        },
    }
}

fn factor(layout: &Layout, c: &Circuit, m: &Matrix, t: f64) -> Result<Lu, SimError> {
    Lu::factor(m).map_err(|e| SimError::Singular {
        unknown: layout.unknown_name(c, e.column),
        time: t,
    })
}

/// Step-control counters from a transient run.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct TranStats {
    /// Accepted time points, not counting t = 0.
    pub accepted: usize,
    /// Steps rejected because the truncation error was too large.
    pub rejected_lte: usize,
    /// Steps rejected because Newton-Raphson did not converge.
    pub rejected_newton: usize,
    /// Highest integration order any accepted step used.
    pub max_order: usize,
}

pub fn transient(c: &Circuit) -> Result<Waveforms, SimError> {
    transient_with_stats(c).map(|(w, _)| w)
}

/// One integrated quantity at a time point: a charge (capacitor, device
/// terminal) or flux (inductor) `q`, and the current (or, for an inductor,
/// voltage) `i` it produces.
#[derive(Debug, Clone, Copy, Default)]
struct State {
    q: f64,
    i: f64,
}

/// Where each element's and device's integrated quantities sit in the
/// state list: capacitors and inductors in element order, then every
/// device terminal.
struct StateMap {
    elem: Vec<Option<usize>>,
    dev: Vec<usize>,
    len: usize,
    /// Number of element states (the first ones).
    n_elem: usize,
    /// Where each device's truncation-error charges start in the LTE
    /// state list, which is the element states followed by every
    /// device's [`Device::lte_slots`](crate::devices::Device::lte_slots).
    lte_dev: Vec<usize>,
    lte_len: usize,
    /// Which LTE states belong to device types whose truncation error
    /// ngspice checks before that of the lossy lines (`C`, `L`, `Q`, `D`,
    /// `J` and BSIM3; its device table is mostly alphabetical).
    lte_before_ltra: Vec<bool>,
}

impl StateMap {
    fn new(c: &Circuit) -> StateMap {
        let mut len = 0;
        let elem = c
            .elements
            .iter()
            .map(|e| match e.kind {
                ElementKind::Capacitor { .. } | ElementKind::Inductor { .. } => {
                    len += 1;
                    Some(len - 1)
                }
                _ => None,
            })
            .collect();
        let n_elem = len;
        let dev = c
            .devices
            .iter()
            .map(|d| {
                len += d.terminals();
                len - d.terminals()
            })
            .collect();
        let mut lte_len = n_elem;
        let lte_dev = c
            .devices
            .iter()
            .map(|d| {
                lte_len += d.lte_slots().len();
                lte_len - d.lte_slots().len()
            })
            .collect();
        let mut lte_before_ltra = vec![true; n_elem];
        for d in &c.devices {
            let before = matches!(
                d.kind,
                DeviceKind::Bjt(_)
                    | DeviceKind::Bsim3(_)
                    | DeviceKind::Diode(_)
                    | DeviceKind::Jfet(_)
            );
            lte_before_ltra.extend(d.lte_slots().iter().map(|_| before));
        }
        StateMap {
            elem,
            dev,
            len,
            n_elem,
            lte_dev,
            lte_len,
            lte_before_ltra,
        }
    }

    /// The states whose truncation error sets the step, as ngspice checks
    /// them: every capacitor and inductor, and each device's own charges
    /// (per junction or capacitance, not per terminal). `states` are the
    /// integration states at the same point, `dev` the device state and
    /// `lte_ih` the history terms of the LTE states (`None` at t = 0, where
    /// the device currents are zero).
    fn lte_states(
        &self,
        c: &Circuit,
        states: &[State],
        dev: &[ChargeHistory],
        step: Option<(Step, &[f64])>,
    ) -> Vec<State> {
        let mut out = vec![State::default(); self.lte_len];
        out[..self.n_elem].copy_from_slice(&states[..self.n_elem]);
        for ((d, h), &base) in c.devices.iter().zip(dev).zip(&self.lte_dev) {
            for k in 0..d.lte_slots().len() {
                let q = h.qlte[k];
                let i = match step {
                    Some((st, ih)) => st.ag[0] * q + ih[base + k],
                    None => 0.0,
                };
                out[base + k] = State { q, i };
            }
        }
        out
    }

    /// States at the start of the transient.
    fn initial(&self, c: &Circuit, hist: &[History], dev: &[ChargeHistory]) -> Vec<State> {
        let mut out = vec![State::default(); self.len];
        let coupled = c.couplings();
        for (idx, ((e, h), k)) in c.elements.iter().zip(hist).zip(&self.elem).enumerate() {
            match (e.kind.clone(), k) {
                (ElementKind::Capacitor { c: cap, .. }, Some(k)) => {
                    out[*k] = State {
                        q: cap * h.v,
                        i: h.i,
                    }
                }
                (ElementKind::Inductor { l, .. }, Some(k)) => {
                    // Flux, including the mutual part from coupled inductors.
                    let q = l * h.i
                        + coupled[idx]
                            .iter()
                            .map(|&(j, m)| m * hist[j].i)
                            .sum::<f64>();
                    out[*k] = State { q, i: h.v }
                }
                _ => {}
            }
        }
        self.fill_devices(c, dev, &mut out);
        out
    }

    /// States at the end of a step, history terms `ih` (indexed like the
    /// states) and device state `dev`. `x` is the solution, or in a circuit
    /// with devices the last iterate that was evaluated: ngspice's
    /// capacitors and inductors take charge and flux from there
    /// (`capload.c`, `indload.c`).
    fn after_step(
        &self,
        c: &Circuit,
        layout: &Layout,
        x: &[f64],
        step: Step,
        ih: &[f64],
        dev: &[ChargeHistory],
    ) -> Vec<State> {
        let mut out = vec![State::default(); self.len];
        let coupled = c.couplings();
        for (idx, (e, k)) in c.elements.iter().zip(&self.elem).enumerate() {
            let Some(k) = *k else { continue };
            let q = match e.kind {
                ElementKind::Capacitor { c: cap, .. } => {
                    cap * (Layout::voltage(x, e.pos) - Layout::voltage(x, e.neg))
                }
                ElementKind::Inductor { l, .. } => {
                    l * x[layout.branch[idx].unwrap()]
                        + coupled[idx]
                            .iter()
                            .map(|&(j, m)| m * x[layout.branch[j].unwrap()])
                            .sum::<f64>()
                }
                _ => unreachable!(),
            };
            out[k] = State {
                q,
                i: step.ag[0] * q + ih[k],
            };
        }
        self.fill_devices(c, dev, &mut out);
        out
    }

    fn fill_devices(&self, c: &Circuit, dev: &[ChargeHistory], out: &mut [State]) {
        for ((d, h), &base) in c.devices.iter().zip(dev).zip(&self.dev) {
            for t in 0..d.terminals() {
                out[base + t] = State {
                    q: h.q[t] + h.qm[t],
                    i: h.i[t],
                };
            }
        }
    }

    /// History term of every element (zero for those without one).
    fn element_terms(&self, ih: &[f64]) -> Vec<f64> {
        self.elem.iter().map(|k| k.map_or(0.0, |k| ih[k])).collect()
    }

    /// History terms of every device's truncation-error charges.
    fn slot_terms(&self, c: &Circuit, lte_ih: &[f64]) -> Vec<[f64; MAX_TERMINALS]> {
        c.devices
            .iter()
            .zip(&self.lte_dev)
            .map(|(d, &base)| {
                let n = d.lte_slots().len();
                let mut a = [0.0; MAX_TERMINALS];
                a[..n].copy_from_slice(&lte_ih[base..base + n]);
                a
            })
            .collect()
    }

    /// History terms of every device terminal.
    fn device_terms(&self, c: &Circuit, ih: &[f64]) -> Vec<[f64; MAX_TERMINALS]> {
        c.devices
            .iter()
            .zip(&self.dev)
            .map(|(d, &base)| {
                let mut a = [0.0; MAX_TERMINALS];
                a[..d.terminals()].copy_from_slice(&ih[base..base + d.terminals()]);
                a
            })
            .collect()
    }
}

/// Accepted history of one state: `past[j]` is its charge `j + 1` points
/// back (`past[0]` the last accepted point) and `last_i` its current there.
#[derive(Debug, Clone, Copy)]
struct Past {
    q: [f64; MAX_ORDER + 1],
    last_i: f64,
}

/// Largest factor a step may grow by at Gear orders above 2: variable-step
/// BDF of order 3 and up loses accuracy (and stability) when the step
/// changes quickly.
const HIGH_ORDER_GROWTH: f64 = 1.25;

/// Whether any state oscillates over its last five points. For a mode
/// `exp(lambda t)` the ratios q3/q1 and q4/q2 of its derivatives are
/// `lambda^2`, negative when the mode is more oscillatory than damped
/// (|Im lambda| > |Re lambda|). Gear of order 3 and up is not A-stable and
/// amplifies such modes, so the order is held at 2 while any is visible.
/// Oscillations resolved by more than about 25 points per period (where
/// the growth per step is negligible) and round-off are ignored.
fn oscillating(new: &[State], past: &[Past], deltas: &[f64; MAX_ORDER + 1]) -> bool {
    // Times of the five points relative to the newest, newest first.
    let mut t = [0.0; 5];
    for k in 1..5 {
        t[k] = t[k - 1] - deltas[k - 1];
    }
    let span = -t[4];
    new.iter().zip(past).any(|(n, p)| {
        let mut d = [n.q, p.q[0], p.q[1], p.q[2], p.q[3]];
        let mut dd = [0.0; 5];
        dd[0] = d[0];
        for order in 1..5 {
            for i in 0..5 - order {
                d[i] = (d[i] - d[i + 1]) / (t[i] - t[i + order]);
            }
            dd[order] = d[0];
        }
        // dd[j] is about q_j / j! (q_j the j-th derivative), so
        // q3 / q1 = 6 dd[3] / dd[1] and q4 / q2 = 12 dd[4] / dd[2].
        // An oscillation counts once |lambda| * span > 1, i.e. fewer than
        // about 25 points per period.
        let test =
            |lo: f64, hi: f64, f: f64| lo * hi < 0.0 && (f * hi).abs() * span * span > lo.abs();
        test(dd[1], dd[3], 6.0) || test(dd[2], dd[4], 12.0)
    })
}

/// Largest step the local truncation error allows, as ngspice's `CKTterr`
/// computes it for each state and takes the minimum. `new` holds the states
/// at the end of the trial step, `past` their accepted history and `deltas`
/// the trial step followed by the accepted steps before it.
fn truncation_limit(
    opt: &SimOptions,
    formula: Formula,
    new: &[State],
    past: &[Past],
    deltas: &[f64; MAX_ORDER + 1],
    order: usize,
) -> f64 {
    // Error constants (order 1 is backward Euler for both).
    const TRAP: [f64; 2] = [0.5, 0.083_333_333_33];
    const GEAR: [f64; MAX_ORDER] = [
        0.5,
        0.222_222_222_2,
        0.136_363_636_4,
        0.096,
        0.072_992_700_73,
        0.058_309_037_90,
    ];
    let factor = match formula {
        Formula::Trapezoidal => TRAP[order - 1],
        Formula::Gear => GEAR[order - 1],
    };
    let h = deltas[0];
    let mut limit = f64::INFINITY;
    for (n, p) in new.iter().zip(past) {
        let current_tol = opt.abstol + opt.reltol * n.i.abs().max(p.last_i.abs());
        let charge_tol = opt.reltol * n.q.abs().max(p.q[0].abs()).max(opt.chgtol) / h;
        let tol = current_tol.max(charge_tol);
        // Divided differences of q over the last order + 2 points.
        let mut diff = [0.0; MAX_ORDER + 2];
        diff[0] = n.q;
        diff[1..].copy_from_slice(&p.q);
        let mut span = *deltas;
        let mut j = order;
        loop {
            for i in 0..=j {
                diff[i] = (diff[i] - diff[i + 1]) / span[i];
            }
            if j == 0 {
                break;
            }
            j -= 1;
            for i in 0..=j {
                span[i] = span[i + 1] + deltas[i];
            }
        }
        let mut del = opt.trtol * tol / opt.abstol.max(factor * diff[0].abs());
        if order == 2 {
            del = del.sqrt();
        } else if order > 2 {
            del = (del.ln() / order as f64).exp();
        }
        limit = limit.min(del);
    }
    limit
}

/// Transient analysis with ngspice's time-step control.
///
/// Each step is solved and then checked against the local truncation error
/// of every capacitor charge, inductor flux and device charge. A step whose
/// error is too large is rejected and retried shorter; otherwise the next
/// step is sized from the error estimate (at most doubling). A step where
/// Newton-Raphson fails is retried at an eighth of its length. Integration
/// starts with backward Euler after t = 0 and every source breakpoint and
/// moves to trapezoidal (second order) once the error estimate allows it.
/// Steps never exceed TMAX (default: the smaller of TSTEP and a fiftieth of
/// the simulated interval) and land exactly on every breakpoint.
pub fn transient_with_stats(c: &Circuit) -> Result<(Waveforms, TranStats), SimError> {
    let spec = c.tran.as_ref().ok_or(SimError::NoAnalysis)?;
    let opt = c.options;
    let ts = TimeScale {
        tstep: spec.tstep,
        tstop: spec.tstop,
    };

    let max_step = match spec.tmax {
        Some(tmax) if tmax > 0.0 => tmax,
        _ => spec.tstep.min((spec.tstop - spec.tstart) / 50.0),
    };
    let delmin = 1e-11 * max_step;
    // Breakpoints closer than this are merged (ngspice with XSPICE).
    let min_break = 10.0 * delmin;

    // Breakpoints from all sources, plus TSTOP (and TSTEP with UIC, to
    // damp the ringing that follows an inconsistent initial state).
    let mut bps: Vec<f64> =
        c.elements
            .iter()
            .flat_map(|e| match &e.kind {
                // Set as the simulation goes on, see `PulseBreaks`.
                ElementKind::VoltageSource {
                    wave: Waveform::Pulse { .. },
                    ..
                } => Vec::new(),
                ElementKind::VoltageSource { wave, .. }
                | ElementKind::CurrentSource { wave, .. } => wave.breakpoints(ts),
                _ => Vec::new(),
            })
            .collect();
    if spec.uic && spec.tstep < spec.tstop {
        bps.push(spec.tstep);
    }
    bps.retain(|&b| b > min_break);
    bps.push(spec.tstop);
    bps.sort_by(f64::total_cmp);
    bps.dedup_by(|a, b| (*a - *b).abs() <= min_break);
    *bps.last_mut().unwrap() = spec.tstop;

    // Initial state.
    let layout = Layout::new(c, &[]);
    let mut hist = vec![History::default(); c.elements.len()];
    let mut sw = SwitchStates::new(c);
    let mut loads = None;
    let x = if spec.uic {
        let mut x = vec![0.0; layout.size];
        for &(node, v) in &c.initial_conditions {
            if let Some(r) = Layout::row(node) {
                x[r] = v;
            }
        }
        for (idx, e) in c.elements.iter().enumerate() {
            match e.kind {
                ElementKind::Capacitor { ic, .. } => {
                    hist[idx].v = ic
                        .unwrap_or_else(|| Layout::voltage(&x, e.pos) - Layout::voltage(&x, e.neg));
                }
                ElementKind::Inductor { ic, .. } => {
                    let i = ic.unwrap_or(0.0);
                    hist[idx].i = i;
                    x[layout.branch[idx].unwrap()] = i;
                }
                _ => {}
            }
        }
        // Report node voltages consistent with the initial capacitor
        // voltages and inductor currents when that is solvable.
        consistent_uic_point(c, &layout, &hist, ts).unwrap_or(x)
    } else {
        let op = full_operating_point(c, 0.0, ts, &c.initial_conditions)?;
        sw = op.sw;
        loads = op.loads;
        // Drop the extra .ic pin unknowns; the rest share the same layout.
        let x: Vec<f64> = op.x[..layout.size].to_vec();
        debug_assert_eq!(op.layout.size, layout.size + c.initial_conditions.len());
        // Like the devices, capacitors and inductors start from the last
        // iterate that was evaluated.
        hist = element_history(c, &layout, loads.as_ref().map_or(&x, |l| &l.x));
        x
    };

    let mut out = Output::new(c, &layout);
    let keep_all = opt.interp;
    if spec.tstart <= 0.0 || keep_all {
        out.record(0.0, &x);
    }
    let run = March {
        tstep: spec.tstep,
        tstop: spec.tstop,
        max_step,
        bps,
        record_from: if keep_all { 0.0 } else { spec.tstart },
        source_time: None,
        uic: spec.uic,
    };
    let (_, _, stats, _) = march(c, &layout, &run, (x, loads), &hist, sw, Some(&mut out))?;
    let w = out.finish();
    let w = if keep_all { interpolate(&w, spec) } else { w };
    Ok((w, stats))
}

/// The breakpoints of a pulse voltage source, set as ngspice does
/// (`vsrcacct.c`): whenever a point is accepted at or after the last corner
/// asked for, the source asks for its next one. That matters for the step
/// after a corner, which is limited to a tenth of the gap to the next
/// breakpoint: where round-off puts the corner's time just before the start
/// of a period, the source asks for the present time, which is ignored, and
/// the end of the edge is only known one point later.
struct PulseBreaks<'a> {
    wave: &'a Waveform,
    /// Ask for the next corner from this time on.
    from: f64,
}

impl<'a> PulseBreaks<'a> {
    fn all(c: &'a Circuit) -> Vec<PulseBreaks<'a>> {
        c.elements
            .iter()
            .filter_map(|e| match &e.kind {
                ElementKind::VoltageSource {
                    wave: wave @ Waveform::Pulse { .. },
                    ..
                } => Some(PulseBreaks { wave, from: -1.0 }),
                _ => None,
            })
            .collect()
    }

    /// Point `t` was accepted.
    fn accept(&mut self, t: f64, ts: TimeScale, min_break: f64, bps: &mut Vec<f64>) {
        if t >= self.from {
            if let Some(wait) = self.wave.pulse_wait(t, ts) {
                tline::set_break(bps, t + wait, t, min_break, ts.tstop);
                self.from = t + wait - min_break;
            }
        }
    }
}

/// Time-stepping parameters for [`march`].
struct March {
    tstep: f64,
    tstop: f64,
    max_step: f64,
    /// Breakpoints, sorted, ending with `tstop`.
    bps: Vec<f64>,
    /// Points are recorded from this time on.
    record_from: f64,
    /// Transmission lines start from their `IC=` values instead of the
    /// starting solution.
    uic: bool,
    /// Sources (and behavioural `time`) held at this time instead of
    /// following the step: ngspice's transient operating point.
    source_time: Option<f64>,
}

/// Integrate from t = 0 (solution `x` and where the circuit was last
/// evaluated for it, if known, capacitor/inductor states `hist`,
/// switch states `sw`) to `run.tstop`, recording accepted points into
/// `out`. Returns the final solution, switch states, step statistics and
/// device states.
fn march(
    c: &Circuit,
    layout: &Layout,
    run: &March,
    (mut x, start): (Vec<f64>, Option<Loads>),
    hist: &[History],
    mut sw: SwitchStates,
    mut out: Option<&mut Output>,
) -> Result<(Vec<f64>, SwitchStates, TranStats, Vec<ChargeHistory>), SimError> {
    let opt = c.options;
    let ts = TimeScale {
        tstep: run.tstep,
        tstop: run.tstop,
    };
    let max_step = run.max_step;
    let delmin = 1e-11 * max_step;
    let min_break = 10.0 * delmin;
    // Transmission lines add breakpoints as their waves bend.
    let mut bps = run.bps.clone();
    let mut pulses = match run.source_time {
        Some(_) => Vec::new(),
        None => PulseBreaks::all(c),
    };
    for p in &mut pulses {
        p.accept(0.0, ts, min_break, &mut bps);
    }
    // Lines take their waves from where the circuit was last evaluated, like
    // everything else that looks back (ngspice's `CKTrhsOld`).
    let seen = match &start {
        Some(l) if !l.x.is_empty() => &l.x,
        _ => &x,
    };
    let mut lines = tline::start(c, layout, seen, run.uic);
    // Lossy lines keep every accepted point for their convolutions.
    let mut ltra = super::ltra::Lines::start(c, layout, seen, run.uic);
    let ltra_control = ltra.lte_control(c);
    let mut guard = tline::Guard::new(&lines, bps.len(), run.tstop);
    let (formula, max_order) = match c.method {
        Method::Trapezoidal => (Formula::Trapezoidal, opt.maxord.clamp(1, 2)),
        // With devices, orders above ngspice's second gain no accuracy
        // (Meyer capacitances jump, and charges are those of the last
        // evaluation, only as exact as RELTOL) and only lead to other time
        // points than ngspice's.
        Method::Gear if !c.devices.is_empty() => (Formula::Gear, opt.maxord.clamp(1, 2)),
        Method::Gear => (Formula::Gear, opt.maxord.clamp(1, MAX_ORDER)),
        Method::BackwardEuler => (Formula::Gear, 1),
    };
    let nonlinear = c.is_nonlinear();
    let mut dev_hist: Vec<ChargeHistory> =
        newton::charge_history(c, &x, start.as_ref(), Integration::Dc);
    // Where the circuit was last evaluated, in an accepted step or not.
    let mut loads = start.unwrap_or_default();
    let mut matrices: HashMap<u64, Matrix> = HashMap::new();
    let mut cache: HashMap<u64, Lu> = HashMap::new();

    // Accepted history of every integrated quantity (padded with copies of
    // the initial point, as ngspice does).
    let map = StateMap::new(c);
    let initial = map.initial(c, hist, &dev_hist);
    let to_past = |s: &State| Past {
        q: [s.q; MAX_ORDER + 1],
        last_i: s.i,
    };
    let mut past: Vec<Past> = initial.iter().map(to_past).collect();
    let mut lte_past: Vec<Past> = map
        .lte_states(c, &initial, &dev_hist, None)
        .iter()
        .map(to_past)
        .collect();
    // deltas[0] is the step being tried, deltas[1..] the accepted ones.
    let mut deltas = [max_step; MAX_ORDER + 1];

    let mut stats = TranStats::default();
    let mut t = 0.0;
    let mut bp = 0;
    let mut order = 1;
    let mut first = true;
    // Accepted steps since t = 0 or the last breakpoint: Gear above second
    // order only uses history from after the last discontinuity.
    let mut since_bp = 0usize;
    // t = 0 counts as a breakpoint: start at a tenth of a tenth of the
    // smaller of the gap to the first breakpoint and the default step.
    let mut save_delta = run.tstop / 50.0;
    let mut delta = (run.tstop / 100.0).min(run.tstep) / 10.0;
    delta = delta.min(0.1 * save_delta.min(bps[0])) / 10.0;

    while bp < bps.len() {
        delta = delta.min(max_step);
        let next_bp = bps[bp];
        let mut hits = false;
        if t + delta >= next_bp - delmin {
            // ngspice (with XSPICE) remembers the step only when it
            // overshoots the breakpoint; landing on it keeps the old one.
            if t + delta > next_bp {
                save_delta = delta;
            }
            delta = next_bp - t;
            hits = true;
        }
        let t_new = if hits { next_bp } else { t + delta };
        let t_src = run.source_time.unwrap_or(t_new);
        deltas[0] = delta;

        let step = Step::new(formula, order, &deltas, opt.xmu);
        let ih: Vec<f64> = past.iter().map(|p| step.history(&p.q, p.last_i)).collect();
        let dev_ih = map.device_terms(c, &ih);
        let lte_ih: Vec<f64> = lte_past
            .iter()
            .map(|p| step.history(&p.q, p.last_i))
            .collect();
        let slot_ih = map.slot_terms(c, &lte_ih);
        let key = step.ag[0].to_bits();
        let mut terms = map.element_terms(&ih);
        tline::inputs(&lines, t_new, &mut terms);
        let mut ltra_inputs = Vec::new();
        let ltra_entries = if ltra.is_empty() {
            None
        } else {
            let st = ltra.step(c, layout, t_new);
            for &(i, v) in &st.inputs {
                terms[i] = v;
            }
            ltra_inputs = st.inputs;
            Some(st.entries)
        };
        let with_ltra = |m: &Matrix| {
            let mut m = m.clone();
            for &(r, k, v) in ltra_entries.iter().flatten() {
                m.add(r, k, v);
            }
            m
        };
        let b = layout.rhs(c, t_src, ts, Some(step), &terms);

        let x_new = if nonlinear {
            if matrices.len() > 32 {
                matrices.clear();
            }
            let base = matrices
                .entry(key)
                .or_insert_with(|| layout.matrix(c, Some(step)));
            let owned;
            let m: &Matrix = if ltra_entries.is_some() {
                owned = with_ltra(base);
                &owned
            } else {
                base
            };
            let integ = Integration::Tran {
                step,
                hist: &dev_hist,
                ih: &dev_ih,
                slot_ih: &slot_ih,
                first,
                prev: &x,
                time: t_src,
                xfact: delta / deltas[1],
            };
            // Switches and behavioural sources start from where the circuit
            // was last evaluated (`CKTrhsOld`), also when that step was
            // rejected; the devices extrapolate their own voltages.
            let guess = if loads.x.is_empty() {
                x.clone()
            } else {
                loads.x.clone()
            };
            sw.first = FirstMode::Pred;
            match newton::newton(c, m, &b, guess, integ, 0.0, opt.itl4, &mut sw, &mut loads) {
                Ok(xn) => xn,
                // Also when the matrix became singular: with the devices at
                // some stray iterate that says nothing about the circuit,
                // and ngspice retries with a shorter step too.
                Err(e) => {
                    stats.rejected_newton += 1;
                    order = 1;
                    delta = shrink(delta / 8.0, delta, delmin)
                        .ok_or_else(|| nr_error(layout, c, e, t_new, Some(delta)))?;
                    continue;
                }
            }
        } else if ltra_entries.is_some() {
            // The convolution weights change every step.
            factor(layout, c, &with_ltra(&layout.matrix(c, Some(step))), t_new)?.solve(&b)
        } else {
            if !cache.contains_key(&key) {
                if cache.len() > 32 {
                    cache.clear();
                }
                let m = layout.matrix(c, Some(step));
                cache.insert(key, factor(layout, c, &m, t_new)?);
            }
            cache[&key].solve(&b)
        };

        let new_dev = if nonlinear {
            newton::charge_history(
                c,
                &x_new,
                Some(&loads),
                Integration::Tran {
                    step,
                    hist: &dev_hist,
                    ih: &dev_ih,
                    slot_ih: &slot_ih,
                    first,
                    prev: &x,
                    time: t_src,
                    xfact: delta / deltas[1],
                },
            )
        } else {
            Vec::new()
        };
        let seen = if nonlinear { &loads.x } else { &x_new };
        let new_states = map.after_step(c, layout, seen, step, &ih, &new_dev);
        let lte_new = map.lte_states(c, &new_states, &new_dev, Some((step, &lte_ih)));

        // Truncation error check (skipped for the very first step, whose
        // history is only the padded initial point).
        let step_order = order;
        let mut next_delta = delta;
        if !first {
            let sw_limit = crate::devices::switch::step_limit(c, &sw, delta)
                .min(tline::step_limit(c, layout, &lines, seen, t_new, &deltas));
            // Lossy lines that check their convolution error start from the
            // limits of the devices ngspice asks before them.
            let line_limit = |ord: usize| {
                let before = if ltra_control {
                    let pick = |v: &[State]| -> Vec<State> {
                        let it = v.iter().zip(&map.lte_before_ltra);
                        it.filter(|(_, &b)| b).map(|(s, _)| *s).collect()
                    };
                    let past: Vec<Past> = lte_past
                        .iter()
                        .zip(&map.lte_before_ltra)
                        .filter(|(_, &b)| b)
                        .map(|(p, _)| *p)
                        .collect();
                    truncation_limit(&opt, formula, &pick(&lte_new), &past, &deltas, ord)
                } else {
                    f64::INFINITY
                };
                ltra.step_limit(c, layout, seen, t_new, &ltra_inputs, before)
            };
            let lte = |ord: usize| {
                let growth = if ord > 2 { HIGH_ORDER_GROWTH } else { 2.0 };
                let mut limit =
                    (growth * delta)
                        .min(sw_limit)
                        .min(line_limit(ord))
                        .min(truncation_limit(
                            &opt, formula, &lte_new, &lte_past, &deltas, ord,
                        ));
                if ord > 2 {
                    // Beyond ngspice's orders, also every terminal charge
                    // (junctions included), for safety.
                    limit = limit.min(truncation_limit(
                        &opt,
                        formula,
                        &new_states,
                        &past,
                        &deltas,
                        ord,
                    ));
                }
                limit
            };
            let mut new_delta = lte(order);
            if new_delta <= 0.9 * delta {
                stats.rejected_lte += 1;
                delta = shrink(new_delta, delta, delmin).ok_or(SimError::TimestepTooSmall {
                    time: t_new,
                    step: new_delta,
                })?;
                continue;
            }
            if order == 1 && max_order > 1 {
                // ngspice: try second order, and keep it if it allows a 5%
                // longer step (the next step comes from that estimate
                // either way).
                new_delta = lte(2);
                if new_delta > 1.05 * delta {
                    order = 2;
                }
            } else if order >= 2 && max_order > 2 {
                // Gear beyond second order (ngspice stops at 2): move up
                // when that allows a 5% longer step, and back down from
                // order 3 or more when the lower order allows at least as
                // long a step.
                let calm = !oscillating(&lte_new, &lte_past, &deltas)
                    && !oscillating(&new_states, &past, &deltas);
                let up = if calm && order < max_order && order < since_bp {
                    lte(order + 1)
                } else {
                    0.0
                };
                let down = if order > 2 { lte(order - 1) } else { 0.0 };
                if order > 2 && !calm {
                    order = 2;
                    new_delta = lte(2);
                } else if up > 1.05 * new_delta && up >= down {
                    order += 1;
                    new_delta = up;
                } else if down >= new_delta {
                    order -= 1;
                    new_delta = down;
                }
            }
            next_delta = new_delta;
        }

        // Accept the step.
        for (p, n) in past
            .iter_mut()
            .zip(&new_states)
            .chain(lte_past.iter_mut().zip(&lte_new))
        {
            p.q.copy_within(0..MAX_ORDER, 1);
            p.q[0] = n.q;
            p.last_i = n.i;
        }
        let mut bends = tline::accept(c, layout, &mut lines, seen, t_new, &deltas, min_break);
        bends.extend(ltra.accept(c, layout, seen, t_new));
        for time in bends {
            if guard.allows(&bps, bps.len() - bp, time) {
                tline::set_break(&mut bps, time, t_new, min_break, run.tstop);
            }
        }
        for p in &mut pulses {
            p.accept(t_new, ts, min_break, &mut bps);
        }
        deltas.copy_within(0..MAX_ORDER, 1);
        x = x_new;
        dev_hist = new_dev;
        sw.commit();
        t = t_new;
        first = false;
        since_bp += 1;
        stats.accepted += 1;
        stats.max_order = stats.max_order.max(step_order);
        if let Some(o) = out.as_mut() {
            if t >= run.record_from * (1.0 - 1e-12) {
                o.record(t, &x);
            }
        }

        delta = next_delta;
        if hits {
            bp += 1;
            // After a breakpoint: first order, and at most a tenth of the
            // step before it or of the gap to the next breakpoint.
            order = 1;
            since_bp = 0;
            if let Some(&nb) = bps.get(bp) {
                delta = delta.min(0.1 * save_delta.min(nb - t));
            }
        }
    }
    Ok((x, sw, stats, dev_hist))
}

/// Step to retry with after a rejection: `proposed`, or the minimum step
/// once if it falls below that; `None` when the step that failed was
/// already the minimum.
fn shrink(proposed: f64, failed: f64, delmin: f64) -> Option<f64> {
    if proposed > delmin {
        Some(proposed)
    } else if failed > delmin {
        Some(delmin)
    } else {
        None
    }
}

/// Resample accepted time points onto TSTART, TSTART + TSTEP, ... TSTOP
/// (ngspice's `interp` option), linearly.
fn interpolate(w: &Waveforms, spec: &TranSpec) -> Waveforms {
    let n = ((spec.tstop - spec.tstart) / spec.tstep * (1.0 + 1e-9)).floor() as usize;
    let time: Vec<f64> = (0..=n)
        .map(|k| (spec.tstart + k as f64 * spec.tstep).min(spec.tstop))
        .collect();
    let data = w
        .names
        .iter()
        .map(|name| time.iter().map(|&t| w.at(name, t).unwrap()).collect())
        .collect();
    Waveforms {
        scale: w.scale.clone(),
        time,
        names: w.names.clone(),
        data,
    }
}

/// With UIC there is no operating point, so the t = 0 node voltages are found
/// by solving the circuit with every capacitor replaced by a voltage source
/// at its initial voltage and every inductor by a current source at its
/// initial current. Returns `None` if that circuit is singular (for example a
/// loop of capacitors), in which case the caller falls back to the raw
/// initial guesses. Only affects the reported t = 0 point: the integration
/// itself starts from `hist`.
fn consistent_uic_point(
    c: &Circuit,
    layout: &Layout,
    hist: &[History],
    ts: TimeScale,
) -> Option<Vec<f64>> {
    let mut sub = c.clone();
    sub.initial_conditions.clear();
    for (e, h) in sub.elements.iter_mut().zip(hist) {
        e.kind = match e.kind {
            ElementKind::Capacitor { .. } => ElementKind::VoltageSource {
                wave: Waveform::Dc(h.v),
                ac: None,
                dc: None,
            },
            ElementKind::Inductor { .. } => ElementKind::CurrentSource {
                wave: Waveform::Dc(h.i),
                ac: None,
                dc: None,
            },
            ref k => k.clone(),
        };
    }
    let (sub_layout, xs) = operating_point(&sub, 0.0, ts, &[]).ok()?;
    let mut x = vec![0.0; layout.size];
    x[..layout.nodes].copy_from_slice(&xs[..layout.nodes]);
    for (idx, e) in c.elements.iter().enumerate() {
        if let Some(k) = layout.branch[idx] {
            x[k] = match e.kind {
                ElementKind::Inductor { .. } => hist[idx].i,
                _ => xs[sub_layout.branch[idx].unwrap()],
            };
        }
    }
    Some(x)
}

/// Collects node voltages and branch currents at each time (or sweep) point.
pub(super) struct Output {
    cols: Vec<usize>,
    w: Waveforms,
}

impl Output {
    pub(super) fn new(c: &Circuit, layout: &Layout) -> Output {
        let mut names = Vec::new();
        let mut cols = Vec::new();
        for n in (1..c.num_nodes()).filter(|&n| !c.is_internal(n)) {
            names.push(format!("v({})", c.node_names[n]));
            cols.push(n - 1);
        }
        for (e, br) in c.elements.iter().zip(&layout.branch) {
            // Internal branches (named with '#', like a line's ports) are
            // not printed, as in ngspice.
            if let (Some(k), false) = (br, e.name.contains('#')) {
                names.push(format!("i({})", e.name));
                cols.push(*k);
            }
        }
        let data = vec![Vec::new(); names.len()];
        Output {
            cols,
            w: Waveforms {
                scale: "time".to_string(),
                time: Vec::new(),
                names,
                data,
            },
        }
    }

    pub(super) fn record(&mut self, t: f64, x: &[f64]) {
        self.w.time.push(t);
        for (col, &k) in self.w.data.iter_mut().zip(&self.cols) {
            col.push(x[k]);
        }
    }

    pub(super) fn finish(self) -> Waveforms {
        self.w
    }
}
