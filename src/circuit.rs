//! In-memory circuit representation produced by the netlist parser.

use std::collections::HashMap;
use std::f64::consts::PI;

/// Index of a circuit node. Node 0 is always ground.
pub type NodeId = usize;

/// Time-dependent value of an independent source.
#[derive(Debug, Clone, PartialEq)]
pub enum Waveform {
    /// Constant value.
    Dc(f64),
    /// `PULSE(V1 V2 TD TR TF PW PER)`; missing parameters are `None` and
    /// take their SPICE defaults from the `.tran` settings.
    Pulse {
        v1: f64,
        v2: f64,
        td: f64,
        tr: Option<f64>,
        tf: Option<f64>,
        pw: Option<f64>,
        per: Option<f64>,
    },
    /// `SIN(VO VA FREQ TD THETA PHASE)`, phase in degrees.
    Sin {
        vo: f64,
        va: f64,
        freq: Option<f64>,
        td: f64,
        theta: f64,
        phase: f64,
    },
    /// `EXP(V1 V2 TD1 TAU1 TD2 TAU2)`.
    Exp {
        v1: f64,
        v2: f64,
        td1: f64,
        tau1: Option<f64>,
        td2: Option<f64>,
        tau2: Option<f64>,
    },
    /// `PWL(T1 V1 T2 V2 ...)`, held constant outside the given range.
    Pwl(Vec<(f64, f64)>),
}

/// Transient settings that source defaults depend on.
#[derive(Debug, Clone, Copy)]
pub struct TimeScale {
    pub tstep: f64,
    pub tstop: f64,
}

impl Waveform {
    /// Value of the waveform at time `t`.
    pub fn eval(&self, t: f64, ts: TimeScale) -> f64 {
        match *self {
            Waveform::Dc(v) => v,
            Waveform::Pulse {
                v1,
                v2,
                td,
                tr,
                tf,
                pw,
                per,
            } => {
                let (tr, tf, pw, per) = pulse_params(tr, tf, pw, per, ts);
                if t <= td {
                    return v1;
                }
                let mut tt = t - td;
                if per > 0.0 && tt > per {
                    tt -= (tt / per).floor() * per;
                }
                if tt < tr {
                    v1 + (v2 - v1) * tt / tr
                } else if tt <= tr + pw {
                    v2
                } else if tt < tr + pw + tf {
                    v2 + (v1 - v2) * (tt - tr - pw) / tf
                } else {
                    v1
                }
            }
            Waveform::Sin {
                vo,
                va,
                freq,
                td,
                theta,
                phase,
            } => {
                let freq = freq.unwrap_or(1.0 / ts.tstop);
                let ph = phase * PI / 180.0;
                if t <= td {
                    vo + va * ph.sin()
                } else {
                    let tt = t - td;
                    vo + va * (-tt * theta).exp() * (2.0 * PI * freq * tt + ph).sin()
                }
            }
            Waveform::Exp {
                v1,
                v2,
                td1,
                tau1,
                td2,
                tau2,
            } => {
                let tau1 = tau1.unwrap_or(ts.tstep);
                let td2 = td2.unwrap_or(td1 + ts.tstep);
                let tau2 = tau2.unwrap_or(ts.tstep);
                let mut v = v1;
                if t > td1 {
                    v += (v2 - v1) * (1.0 - (-(t - td1) / tau1).exp());
                }
                if t > td2 {
                    v += (v1 - v2) * (1.0 - (-(t - td2) / tau2).exp());
                }
                v
            }
            Waveform::Pwl(ref pts) => {
                let (first, last) = (pts[0], pts[pts.len() - 1]);
                if t <= first.0 {
                    return first.1;
                }
                if t >= last.0 {
                    return last.1;
                }
                let k = pts.partition_point(|p| p.0 <= t);
                let (t0, v0) = pts[k - 1];
                let (t1, v1) = pts[k];
                if t1 == t0 {
                    v1
                } else {
                    v0 + (v1 - v0) * (t - t0) / (t1 - t0)
                }
            }
        }
    }

    /// Times in `(0, tstop]` where the waveform has a corner. The transient
    /// solver lands a time point exactly on each of them.
    pub fn breakpoints(&self, ts: TimeScale) -> Vec<f64> {
        let mut bps = Vec::new();
        match *self {
            Waveform::Dc(_) => {}
            Waveform::Pulse {
                td,
                tr,
                tf,
                pw,
                per,
                ..
            } => {
                let (tr, tf, pw, per) = pulse_params(tr, tf, pw, per, ts);
                let mut start = td;
                loop {
                    for off in [0.0, tr, tr + pw, tr + pw + tf] {
                        bps.push(start + off);
                    }
                    if per <= 0.0 || start + per > ts.tstop {
                        break;
                    }
                    start += per;
                }
            }
            Waveform::Sin { td, .. } => bps.push(td),
            Waveform::Exp { td1, td2, .. } => {
                bps.push(td1);
                bps.push(td2.unwrap_or(td1 + ts.tstep));
            }
            Waveform::Pwl(ref pts) => bps.extend(pts.iter().map(|p| p.0)),
        }
        bps.retain(|&t| t > 0.0 && t <= ts.tstop);
        bps
    }
}

fn pulse_params(
    tr: Option<f64>,
    tf: Option<f64>,
    pw: Option<f64>,
    per: Option<f64>,
    ts: TimeScale,
) -> (f64, f64, f64, f64) {
    // ngspice replaces zero rise/fall times by TSTEP.
    let nz = |x: Option<f64>| match x {
        Some(v) if v > 0.0 => v,
        _ => ts.tstep,
    };
    (
        nz(tr),
        nz(tf),
        pw.unwrap_or(ts.tstop),
        per.unwrap_or(ts.tstop),
    )
}

#[derive(Debug, Clone, PartialEq)]
pub enum ElementKind {
    Resistor { r: f64 },
    Capacitor { c: f64, ic: Option<f64> },
    Inductor { l: f64, ic: Option<f64> },
    VoltageSource { wave: Waveform },
    CurrentSource { wave: Waveform },
}

/// A two-terminal element. For sources, `pos`/`neg` follow SPICE: a current
/// source drives current from `pos` through itself into `neg`.
#[derive(Debug, Clone, PartialEq)]
pub struct Element {
    pub name: String,
    pub pos: NodeId,
    pub neg: NodeId,
    pub kind: ElementKind,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Method {
    Trapezoidal,
    /// Backward Euler (Gear order 1).
    BackwardEuler,
}

#[derive(Debug, Clone, PartialEq)]
pub struct TranSpec {
    pub tstep: f64,
    pub tstop: f64,
    pub tstart: f64,
    pub tmax: Option<f64>,
    pub uic: bool,
}

/// One swept variable of a `.dc` analysis: `SRCNAM VSTART VSTOP VINCR`.
#[derive(Debug, Clone, PartialEq)]
pub struct DcSweep {
    /// Name of the swept element (lowercase): an independent voltage or
    /// current source, or a resistor.
    pub source: String,
    pub start: f64,
    pub stop: f64,
    pub step: f64,
}

impl DcSweep {
    /// The swept values, `start, start + step, ...` up to and including
    /// `stop`. As in ngspice, a step whose sign points away from `stop` is
    /// flipped, and `start == stop` gives a single point.
    pub fn values(&self) -> Vec<f64> {
        let span = self.stop - self.start;
        if span == 0.0 || self.step == 0.0 {
            return vec![self.start];
        }
        let step = self.step.abs().copysign(span);
        // Tolerance so that e.g. 0..1 by 0.1 includes 1 despite rounding.
        let n = (span / step + 1e-9).floor() as usize + 1;
        (0..n).map(|k| self.start + k as f64 * step).collect()
    }
}

/// `.dc` analysis: `inner` is swept fastest, once for each value of the
/// optional `outer` sweep (ngspice's nested-sweep order).
#[derive(Debug, Clone, PartialEq)]
pub struct DcSpec {
    pub inner: DcSweep,
    pub outer: Option<DcSweep>,
}

#[derive(Debug, Clone)]
pub struct Circuit {
    pub title: String,
    /// Node names, indexed by `NodeId`. Entry 0 is `"0"` (ground).
    pub node_names: Vec<String>,
    pub node_index: HashMap<String, NodeId>,
    pub elements: Vec<Element>,
    pub tran: Option<TranSpec>,
    /// `.dc` sweep, if requested.
    pub dc: Option<DcSpec>,
    /// `.op` was requested.
    pub op: bool,
    /// Initial node voltages from `.ic V(node)=value`.
    pub initial_conditions: Vec<(NodeId, f64)>,
    pub method: Method,
    /// Non-fatal parser diagnostics (ignored directives and so on).
    pub warnings: Vec<String>,
}

impl Default for Circuit {
    fn default() -> Self {
        let mut node_index = HashMap::new();
        node_index.insert("0".to_string(), 0);
        Circuit {
            title: String::new(),
            node_names: vec!["0".to_string()],
            node_index,
            elements: Vec::new(),
            tran: None,
            dc: None,
            op: false,
            initial_conditions: Vec::new(),
            method: Method::Trapezoidal,
            warnings: Vec::new(),
        }
    }
}

impl Circuit {
    /// Look up a node by name, creating it if needed. `0` and `gnd` are ground.
    pub fn node(&mut self, name: &str) -> NodeId {
        let name = if name == "gnd" { "0" } else { name };
        if let Some(&id) = self.node_index.get(name) {
            return id;
        }
        let id = self.node_names.len();
        self.node_names.push(name.to_string());
        self.node_index.insert(name.to_string(), id);
        id
    }

    pub fn num_nodes(&self) -> usize {
        self.node_names.len()
    }

    /// Index of the element called `name` (case-insensitive).
    pub fn element_index(&self, name: &str) -> Option<usize> {
        self.elements
            .iter()
            .position(|e| e.name.eq_ignore_ascii_case(name))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const TS: TimeScale = TimeScale {
        tstep: 1e-3,
        tstop: 1.0,
    };

    fn sweep(start: f64, stop: f64, step: f64) -> Vec<f64> {
        DcSweep {
            source: "v1".into(),
            start,
            stop,
            step,
        }
        .values()
    }

    #[test]
    fn dc_sweep_values() {
        let v = sweep(0.0, 1.0, 0.1);
        assert_eq!(v.len(), 11);
        assert!((v[10] - 1.0).abs() < 1e-12);
        assert_eq!(sweep(0.0, 1.0, 0.3).len(), 4); // stops at 0.9, not past 1
                                                   // Downward sweeps, with either sign of step.
        assert_eq!(sweep(2.0, 0.0, -1.0), vec![2.0, 1.0, 0.0]);
        assert_eq!(sweep(2.0, 0.0, 1.0), vec![2.0, 1.0, 0.0]);
        assert_eq!(sweep(5.0, 5.0, 1.0), vec![5.0]);
    }

    #[test]
    fn pulse_shape() {
        let w = Waveform::Pulse {
            v1: 0.0,
            v2: 1.0,
            td: 0.1,
            tr: Some(0.1),
            tf: Some(0.1),
            pw: Some(0.2),
            per: Some(1.0),
        };
        assert_eq!(w.eval(0.05, TS), 0.0);
        assert!((w.eval(0.15, TS) - 0.5).abs() < 1e-12);
        assert_eq!(w.eval(0.3, TS), 1.0);
        assert!((w.eval(0.45, TS) - 0.5).abs() < 1e-12);
        assert_eq!(w.eval(0.6, TS), 0.0);
        let bps = w.breakpoints(TS);
        assert_eq!(bps.len(), 4);
    }

    #[test]
    fn pulse_periodic() {
        let w = Waveform::Pulse {
            v1: 0.0,
            v2: 1.0,
            td: 0.0,
            tr: Some(0.01),
            tf: Some(0.01),
            pw: Some(0.1),
            per: Some(0.25),
        };
        assert_eq!(w.eval(0.05, TS), 1.0);
        assert_eq!(w.eval(0.30, TS), 1.0);
        assert_eq!(w.eval(0.20, TS), 0.0);
    }

    #[test]
    fn pwl_interpolates() {
        let w = Waveform::Pwl(vec![(0.0, 0.0), (1.0, 2.0), (2.0, 2.0)]);
        assert_eq!(w.eval(0.5, TS), 1.0);
        assert_eq!(w.eval(5.0, TS), 2.0);
    }

    #[test]
    fn sin_value() {
        let w = Waveform::Sin {
            vo: 1.0,
            va: 2.0,
            freq: Some(1.0),
            td: 0.0,
            theta: 0.0,
            phase: 0.0,
        };
        assert!((w.eval(0.25, TS) - 3.0).abs() < 1e-12);
    }
}
