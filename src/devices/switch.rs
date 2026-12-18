//! Voltage- and current-controlled switches (`S` with a `SW` model, `W`
//! with a `CSW` model), ported from ngspice's `sw` / `csw` devices
//! (`swload.c`, `swtrunc.c`; Berkeley SPICE3, BSD licence, copyright 1990
//! Regents of the University of California, authors Gordon Jacobs and
//! Thomas L. Quarles, modified by Jon Engelbert).
//!
//! A switch is a conductance `GON` or `GOFF` between its terminals. Its state
//! is one of four: really off/on (control outside the hysteresis band) or
//! off/on inside the band, where it keeps its previous state. The state of
//! the last accepted time point decides the band cases, and a state change
//! during Newton-Raphson forces another iteration. The time step is
//! limited so the control approaches the threshold gradually.

use crate::analysis::mna::Layout;
use crate::circuit::{Circuit, ElementKind, NodeId};
use crate::linalg::Matrix;

pub const REALLY_OFF: u8 = 0;
pub const REALLY_ON: u8 = 1;
pub const HYST_OFF: u8 = 2;
pub const HYST_ON: u8 = 3;

/// `SW` (`VT`, `VH`) or `CSW` (`IT`, `IH`) model card values.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SwitchModel {
    /// Threshold (V or A).
    pub threshold: f64,
    /// Hysteresis (V or A), may be negative.
    pub hysteresis: f64,
    pub gon: f64,
    pub goff: f64,
}

/// What controls a switch.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum SwitchCtrl {
    /// `v(cp) - v(cn)` (`S`).
    Voltage { cp: NodeId, cn: NodeId },
    /// Branch current of the element at this index (`W`).
    Current(usize),
}

/// How the first Newton iteration decides the state (ngspice's mode).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FirstMode {
    /// Start of an operating point (`MODEINITJCT`): from the `ON`/`OFF`
    /// instance flag.
    Init,
    /// First iteration of a time point or sweep point (`MODEINITPRED`):
    /// from the last accepted state.
    Pred,
    /// Every other iteration (`MODEINITFLOAT`).
    Float,
}

/// Switch states, indexed by element: `s0`/`c0` at the point being solved,
/// `s1`/`c1` at the last accepted point.
#[derive(Debug, Clone)]
pub struct SwitchStates {
    pub s0: Vec<u8>,
    pub s1: Vec<u8>,
    pub c0: Vec<f64>,
    pub c1: Vec<f64>,
    pub first: FirstMode,
}

impl SwitchStates {
    pub fn new(c: &Circuit) -> SwitchStates {
        let n = c.elements.len();
        SwitchStates {
            s0: vec![REALLY_OFF; n],
            s1: vec![REALLY_OFF; n],
            c0: vec![0.0; n],
            c1: vec![0.0; n],
            first: FirstMode::Init,
        }
    }

    /// Accept the point just solved.
    pub fn commit(&mut self) {
        self.s1.clone_from(&self.s0);
        self.c1.clone_from(&self.c0);
    }
}

fn control(ctrl: SwitchCtrl, branch: &[Option<usize>], x: &[f64]) -> f64 {
    match ctrl {
        SwitchCtrl::Voltage { cp, cn } => Layout::voltage(x, cp) - Layout::voltage(x, cn),
        SwitchCtrl::Current(e) => x[branch[e].expect("controlling element has a branch")],
    }
}

/// The state decision of `swload.c`, and with `current` that of `cswload.c`,
/// which differs inside the hysteresis band. `old` is the state at the last
/// iteration and `prev` the one at the last accepted point.
fn next_state(
    mode: FirstMode,
    m: &SwitchModel,
    on: bool,
    current: bool,
    v: f64,
    old: u8,
    prev: u8,
) -> u8 {
    let (vt, vh) = (m.threshold, m.hysteresis);
    match mode {
        FirstMode::Init => {
            if on {
                if (vh >= 0.0 && v > vt + vh) || (vh < 0.0 && v > vt - vh) {
                    REALLY_ON
                } else {
                    HYST_ON
                }
            } else if (vh >= 0.0 && v < vt - vh) || (vh < 0.0 && v < vt + vh) {
                REALLY_OFF
            } else {
                HYST_OFF
            }
        }
        FirstMode::Float | FirstMode::Pred => {
            let keep = if mode == FirstMode::Float && !current {
                old
            } else {
                prev
            };
            if vh > 0.0 {
                if v > vt + vh {
                    REALLY_ON
                } else if v < vt - vh {
                    REALLY_OFF
                } else {
                    keep
                }
            } else if v > vt - vh {
                REALLY_ON
            } else if v < vt + vh {
                REALLY_OFF
            } else if prev == HYST_ON || prev == HYST_OFF {
                prev
            } else if mode == FirstMode::Float || current {
                if prev == REALLY_ON {
                    HYST_OFF
                } else {
                    HYST_ON
                }
            } else if prev == REALLY_ON {
                REALLY_OFF
            } else {
                REALLY_ON
            }
        }
    }
}

fn is_on(s: u8) -> bool {
    s == REALLY_ON || s == HYST_ON
}

/// Decide every switch's state at `x` and stamp its conductance into `m`.
/// Returns whether a state changed during a later iteration (`Float`),
/// which means Newton has not converged yet.
pub fn stamp_newton(
    c: &Circuit,
    branch: &[Option<usize>],
    x: &[f64],
    sw: &mut SwitchStates,
    mode: FirstMode,
    m: &mut Matrix,
) -> bool {
    let mut changed = false;
    for (idx, e) in c.elements.iter().enumerate() {
        let ElementKind::Switch { ctrl, model, on } = e.kind else {
            continue;
        };
        let v = control(ctrl, branch, x);
        let current = matches!(ctrl, SwitchCtrl::Current(_));
        let s = next_state(mode, &model, on, current, v, sw.s0[idx], sw.s1[idx]);
        if mode == FirstMode::Float && s != sw.s0[idx] {
            changed = true;
        }
        sw.s0[idx] = s;
        sw.c0[idx] = v;
        let g = if is_on(s) { model.gon } else { model.goff };
        stamp_g(m, e.pos, e.neg, g);
    }
    changed
}

fn stamp_g(m: &mut Matrix, a: NodeId, b: NodeId, g: f64) {
    let (ra, rb) = (Layout::row(a), Layout::row(b));
    if let Some(i) = ra {
        m.add(i, i, g);
    }
    if let Some(j) = rb {
        m.add(j, j, g);
    }
    if let (Some(i), Some(j)) = (ra, rb) {
        m.add(i, j, -g);
        m.add(j, i, -g);
    }
}

/// Conductance of switch `idx` for a small-signal analysis at operating
/// point `op`: the state the operating point would settle in (in the
/// hysteresis band, the `ON`/`OFF` flag).
pub fn small_signal_conductance(
    c: &Circuit,
    branch: &[Option<usize>],
    idx: usize,
    op: &[f64],
) -> f64 {
    let ElementKind::Switch { ctrl, model, on } = c.elements[idx].kind else {
        return 0.0;
    };
    let v = control(ctrl, branch, op);
    let s = next_state(FirstMode::Init, &model, on, false, v, 0, 0);
    if is_on(s) {
        model.gon
    } else {
        model.goff
    }
}

/// `swtrunc.c`: the longest next step that keeps each control voltage from
/// crossing into its threshold too quickly. `delta` is the step just taken.
/// Current-controlled switches never limit the step: ngspice's `cswload.c`
/// does not store the control value its `CSWtrunc` reads, so the change it
/// sees is always zero.
pub fn step_limit(c: &Circuit, sw: &SwitchStates, delta: f64) -> f64 {
    let mut limit = f64::INFINITY;
    for (idx, e) in c.elements.iter().enumerate() {
        let ElementKind::Switch { ctrl, model, .. } = e.kind else {
            continue;
        };
        let margin = match ctrl {
            SwitchCtrl::Voltage { .. } => 0.05,
            SwitchCtrl::Current(_) => continue,
        };
        let now = sw.c0[idx];
        let change = now - sw.c1[idx];
        if sw.s0[idx] == REALLY_OFF {
            let r = model.threshold + model.hysteresis;
            if now < r && change > 0.0 {
                let max_change = (r - now) * 0.75 + margin;
                limit = limit.min(max_change / change * delta);
            }
        } else {
            let r = model.threshold - model.hysteresis;
            if now > r && change < 0.0 {
                let max_change = (r - now) * 0.75 - margin;
                limit = limit.min(max_change / change * delta);
            }
        }
    }
    limit
}
