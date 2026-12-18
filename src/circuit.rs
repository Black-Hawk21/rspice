//! In-memory circuit representation produced by the netlist parser.

use crate::complex::Complex;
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

    /// Time from `t` to the next corner of a pulse (`None` for other
    /// waveforms), with the arithmetic of ngspice's `vsrcacct.c`.
    pub fn pulse_wait(&self, t: f64, ts: TimeScale) -> Option<f64> {
        let Waveform::Pulse {
            td,
            tr,
            tf,
            pw,
            per,
            ..
        } = *self
        else {
            return None;
        };
        let (tr, tf, pw, per) = pulse_params(tr, tf, pw, per, ts);
        let mut time = t - td;
        if time >= per && per > 0.0 {
            time -= per * (time / per).floor();
        }
        Some(if time < 0.0 {
            -time
        } else if time < tr {
            tr - time
        } else if time < tr + pw {
            tr + pw - time
        } else if time < tr + pw + tf {
            tr + pw + tf - time
        } else if per > 0.0 {
            per - time
        } else {
            f64::INFINITY
        })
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
    Resistor {
        r: f64,
    },
    Capacitor {
        c: f64,
        ic: Option<f64>,
    },
    Inductor {
        l: f64,
        ic: Option<f64>,
    },
    VoltageSource {
        wave: Waveform,
        /// Small-signal stimulus for `.ac` (`AC mag [phase]`), if any.
        ac: Option<AcPhasor>,
        /// The `DC` value of a source that also has a waveform: ngspice
        /// uses it for `.op`, `.dc` and the operating point of `.ac`,
        /// `.noise` and `.tf`, and the waveform for `.tran`.
        dc: Option<f64>,
    },
    CurrentSource {
        wave: Waveform,
        ac: Option<AcPhasor>,
        dc: Option<f64>,
    },
    /// `E`: voltage-controlled voltage source, `v(pos,neg) = gain v(cp,cn)`.
    Vcvs {
        cp: NodeId,
        cn: NodeId,
        gain: f64,
    },
    /// `G`: voltage-controlled current source; `gm v(cp,cn)` flows from
    /// `pos` through the source into `neg`.
    Vccs {
        cp: NodeId,
        cn: NodeId,
        gm: f64,
    },
    /// `F`: current-controlled current source; `gain i(ctrl)` flows from
    /// `pos` through the source into `neg`. `ctrl` is the index of the
    /// element whose branch current controls it.
    Cccs {
        ctrl: usize,
        gain: f64,
    },
    /// `H`: current-controlled voltage source, `v(pos,neg) = r i(ctrl)`.
    Ccvs {
        ctrl: usize,
        r: f64,
    },
    /// `K`: coupling `k` between the inductors at element indices `l1` and
    /// `l2` (mutual inductance `k sqrt(L1 L2)`). Its nodes are unused.
    Mutual {
        l1: usize,
        l2: usize,
        k: f64,
    },
    /// `B` arbitrary source (also `E`/`G` with `VALUE=`, `TABLE` or
    /// `POLY`, `F`/`H` with `POLY`): `v(pos,neg) = expr` (`voltage`) or a
    /// current `expr` from `pos` through the source into `neg`. The
    /// expression reads `Expr::Input(k)`, which is `inputs[k]`.
    /// `S` / `W` switch: conductance `GON` or `GOFF` between `pos` and
    /// `neg`, depending on its control and its state.
    Switch {
        ctrl: crate::devices::switch::SwitchCtrl,
        model: crate::devices::switch::SwitchModel,
        /// `ON` given on the instance line (initial state for the
        /// operating point).
        on: bool,
    },
    Behavioral {
        voltage: bool,
        expr: crate::expr::Expr,
        inputs: Vec<BInput>,
    },
    /// One port of a lossless transmission line `T` (ngspice's `tra`):
    /// a voltage source from the port's internal node `pos` to its `neg`
    /// node, whose value is the wave arriving from the other port,
    /// `v(cp, cn) + z0 i(partner)` delayed by `td`. `cp`/`cn` are the other
    /// port's terminals and `partner` the element of the other port. The
    /// line's `z0` resistors from each terminal to its internal node are
    /// separate elements.
    TLine {
        cp: NodeId,
        cn: NodeId,
        partner: usize,
        z0: f64,
        td: f64,
        /// With UIC: the incoming wave at t = 0, from the line's `IC=`.
        uic: f64,
        /// Breakpoint tolerances (`RELTOL=`, `ABSTOL=`, default 1 each).
        reltol: f64,
        abstol: f64,
    },
    /// One port of a lossy transmission line `O` (two elements per line,
    /// each with its branch current): `pos`/`neg` this port, `cp`/`cn`
    /// the other, `partner` the other port's element.
    Ltra {
        cp: NodeId,
        cn: NodeId,
        partner: usize,
        /// Port 1 (the element that carries the line's history).
        first: bool,
        line: Box<crate::analysis::ltra::LtraLine>,
    },
}

/// A quantity a behavioural source's expression reads.
#[derive(Debug, Clone, PartialEq)]
pub enum BInput {
    /// Voltage of a node (0 for ground).
    Node(NodeId),
    /// Branch current of the element at this index.
    Branch(usize),
    /// Simulation time (0 outside `.tran`).
    Time,
    /// Circuit temperature in Celsius (`temper`).
    Temper,
}

impl ElementKind {
    /// Whether the element adds a branch-current unknown to the MNA system.
    pub fn has_branch(&self) -> bool {
        matches!(
            self,
            ElementKind::VoltageSource { .. }
                | ElementKind::Inductor { .. }
                | ElementKind::Vcvs { .. }
                | ElementKind::Ccvs { .. }
                | ElementKind::Behavioral { voltage: true, .. }
                | ElementKind::TLine { .. }
                | ElementKind::Ltra { .. }
        )
    }
}

/// The `AC MAG [PHASE]` part of a source: the phasor applied in `.ac`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AcPhasor {
    pub mag: f64,
    /// Phase in degrees.
    pub phase: f64,
}

impl AcPhasor {
    pub fn value(self) -> Complex {
        Complex::from_polar_deg(self.mag, self.phase)
    }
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
    /// Trapezoidal rule (`method=trap`, the default), order 1 or 2.
    Trapezoidal,
    /// Gear / backward differentiation formulas (`method=gear`), order 1 up
    /// to `maxord` (at most 6, and 2 with MOSFETs that have Meyer
    /// capacitances).
    Gear,
    /// Backward Euler only (`method=euler`), i.e. Gear of order 1.
    BackwardEuler,
}

/// Simulator settings from `.options`, with ngspice's defaults.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SimOptions {
    /// Relative tolerance for Newton convergence and truncation error.
    pub reltol: f64,
    /// Absolute current tolerance (A).
    pub abstol: f64,
    /// Absolute voltage tolerance (V).
    pub vntol: f64,
    /// Absolute charge tolerance (C) for truncation error.
    pub chgtol: f64,
    /// How far the truncation error estimate is trusted (ngspice's TRTOL):
    /// larger values allow larger steps.
    pub trtol: f64,
    /// Newton iterations per transient time point (ITL4) before the step is
    /// cut by 8.
    pub itl4: usize,
    /// Highest integration order: 1 keeps backward Euler, 2 (the default)
    /// allows trapezoidal or Gear-2, and Gear goes up to 6.
    pub maxord: usize,
    /// Trapezoidal blend factor (ngspice's XMU): 0.5 is the plain
    /// trapezoidal rule, smaller values add backward-Euler damping.
    pub xmu: f64,
    /// Interpolate `.tran` output onto the TSTEP grid instead of reporting
    /// every accepted time point.
    pub interp: bool,
    /// Merge time points of the lossy lines' history whose waveforms lie on
    /// a straight line (ngspice's `trytocompact`).
    pub try_to_compact: bool,
    /// Linear solver for the MNA equations: sparse LU (the default) or the
    /// original dense LU (`.options dense`).
    pub solver: crate::linalg::Solver,
    /// Circuit temperature (`.temp`, `.options temp=`) and the nominal
    /// temperature model cards are measured at (`.options tnom=`), both in
    /// kelvin.
    pub temp: f64,
    pub tnom: f64,
    /// Junction conductance of the devices and the end point of GMIN
    /// stepping (`.options gmin=`).
    pub gmin: f64,
    /// Newton iteration limit of an operating point (`ITL1`), if given, and
    /// of each GMIN or source step (`ITL2`).
    pub itl1: Option<usize>,
    pub itl2: usize,
    /// Default MOSFET (levels 1-3) channel length and width and drain and
    /// source areas (`DEFL`, `DEFW`, `DEFAD`, `DEFAS`).
    pub defl: f64,
    pub defw: f64,
    pub defad: f64,
    pub defas: f64,
}

impl Default for SimOptions {
    fn default() -> Self {
        SimOptions {
            reltol: 1e-3,
            abstol: 1e-12,
            vntol: 1e-6,
            chgtol: 1e-14,
            trtol: 7.0,
            itl4: 10,
            maxord: 2,
            xmu: 0.5,
            interp: false,
            try_to_compact: false,
            solver: crate::linalg::Solver::Sparse,
            temp: crate::devices::TNOM,
            tnom: crate::devices::TNOM,
            gmin: crate::devices::GMIN,
            itl1: None,
            itl2: 50,
            defl: 100e-6,
            defw: 100e-6,
            defad: 0.0,
            defas: 0.0,
        }
    }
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
    /// flipped, and `start == stop` gives a single point. The values
    /// accumulate the step as ngspice's `dctrcurv.c` does (so 0 to 3 by
    /// 0.05 reaches 1.5000000000000004, not 1.5), and the sweep ends once
    /// past `stop` by more than 1e3 machine epsilons. A `TEMP` sweep
    /// accumulates in kelvin.
    pub fn values(&self) -> Vec<f64> {
        let span = self.stop - self.start;
        if span == 0.0 || self.step == 0.0 {
            return vec![self.start];
        }
        let step = self.step.abs().copysign(span);
        let offset = if self.source == "temp" {
            crate::devices::temp::CELSIUS0
        } else {
            0.0
        };
        let mut out = Vec::new();
        let mut v = self.start + offset;
        while step.signum() * ((v - offset) - self.stop) <= f64::EPSILON * 1e3 {
            out.push(v - offset);
            v += step;
        }
        out
    }
}

/// `.dc` analysis: `inner` is swept fastest, once for each value of the
/// optional `outer` sweep (ngspice's nested-sweep order).
#[derive(Debug, Clone, PartialEq)]
pub struct DcSpec {
    pub inner: DcSweep,
    pub outer: Option<DcSweep>,
}

/// Frequency spacing of an `.ac` sweep.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AcVariation {
    /// `DEC`: points per decade.
    Dec,
    /// `OCT`: points per octave.
    Oct,
    /// `LIN`: total number of points.
    Lin,
}

/// `.ac DEC|OCT|LIN N FSTART FSTOP`.
#[derive(Debug, Clone, PartialEq)]
pub struct AcSpec {
    pub variation: AcVariation,
    pub points: usize,
    pub fstart: f64,
    pub fstop: f64,
}

impl AcSpec {
    /// The analysis frequencies, computed the way ngspice does so that the
    /// points agree to rounding: a geometric (or arithmetic) progression from
    /// FSTART that stops once past FSTOP, with a tolerance of RELTOL times one
    /// step. For `DEC` sweeps of at least a decade the ratio is adjusted so
    /// that the last point lands on FSTOP; `OCT` sweeps keep the exact
    /// `2^(1/N)` ratio and may end short of FSTOP. This follows ngspice 43
    /// and later; ngspice 42 also stretches `DEC` sweeps shorter than a
    /// decade. One deliberate difference: ngspice gives a single point for
    /// `LIN 2`, here it gives FSTART and FSTOP.
    pub fn frequencies(&self) -> Vec<f64> {
        const RELTOL: f64 = 1e-3;
        let n = self.points as f64;
        let (start, stop) = (self.fstart, self.fstop);
        let mut out = Vec::new();
        match self.variation {
            AcVariation::Dec | AcVariation::Oct => {
                let delta = if start == stop {
                    1.0
                } else if self.variation == AcVariation::Oct {
                    (2f64.ln() / n).exp()
                } else if stop / 10.0 < start {
                    (10f64.ln() / n).exp()
                } else {
                    let steps = ((stop / start).log10().abs() * n).floor();
                    ((stop / start).ln() / steps).exp()
                };
                let tol = delta * stop * RELTOL;
                let mut f = start;
                while f <= stop + tol {
                    out.push(f);
                    if delta == 1.0 {
                        break;
                    }
                    f *= delta;
                }
            }
            AcVariation::Lin => {
                let delta = if self.points > 1 {
                    (stop - start) / (n - 1.0)
                } else {
                    0.0
                };
                let tol = delta * RELTOL;
                let mut f = start;
                while f <= stop + tol {
                    out.push(f);
                    if delta == 0.0 {
                        break;
                    }
                    f += delta;
                }
            }
        }
        out
    }
}

/// A circuit quantity named in `.noise`, `.tf` or `.four`: a node voltage
/// `v(a)` / `v(a,b)` or the current `i(vx)` through a voltage source.
#[derive(Debug, Clone, PartialEq)]
pub enum OutputVar {
    Voltage { pos: String, neg: Option<String> },
    Current { source: String },
}

impl OutputVar {
    /// Name as SPICE writes it, e.g. `v(out)`, `v(out,ref)` or `i(vx)`.
    pub fn name(&self) -> String {
        match self {
            OutputVar::Voltage { pos, neg: None } => format!("v({})", pos),
            OutputVar::Voltage { pos, neg: Some(n) } => format!("v({},{})", pos, n),
            OutputVar::Current { source } => format!("i({})", source),
        }
    }
}

/// `.noise v(out[,ref]) src DEC|OCT|LIN N FSTART FSTOP [PTS_PER_SUMMARY]`.
#[derive(Debug, Clone, PartialEq)]
pub struct NoiseSpec {
    /// Output node and optional reference node.
    pub output: String,
    pub reference: Option<String>,
    /// Independent V or I source the noise is referred to.
    pub input: String,
    pub sweep: AcSpec,
    /// When given, the per-element contributions are reported too.
    pub points_per_summary: Option<usize>,
}

/// `.tf OUTVAR INSRC`: DC small-signal gain and input / output resistance.
#[derive(Debug, Clone, PartialEq)]
pub struct TfSpec {
    pub output: OutputVar,
    pub input: String,
}

/// `.sens OUTVAR [AC DEC|OCT|LIN N FSTART FSTOP]`: sensitivity of one
/// output to the element values, at DC or over a frequency sweep.
#[derive(Debug, Clone, PartialEq)]
pub struct SensSpec {
    pub output: OutputVar,
    pub ac: Option<AcSpec>,
}

/// Input of a `.pz` transfer function: a voltage or a current.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PzInput {
    Voltage,
    Current,
}

/// `.pz IN+ IN- OUT+ OUT- VOL|CUR POL|ZER|PZ`.
#[derive(Debug, Clone, PartialEq)]
pub struct PzSpec {
    pub in_pos: String,
    pub in_neg: String,
    pub out_pos: String,
    pub out_neg: String,
    pub input: PzInput,
    pub poles: bool,
    pub zeros: bool,
}

/// `.four FREQ OV1 [OV2 ...]`: Fourier analysis of `.tran` outputs over
/// the last period of the fundamental `freq`.
#[derive(Debug, Clone, PartialEq)]
pub struct FourSpec {
    pub freq: f64,
    pub outputs: Vec<OutputVar>,
}

#[derive(Debug, Clone)]
pub struct Circuit {
    pub title: String,
    /// Node names, indexed by `NodeId`. Entry 0 is `"0"` (ground).
    pub node_names: Vec<String>,
    pub node_index: HashMap<String, NodeId>,
    pub elements: Vec<Element>,
    /// Nonlinear devices (`D`, `Q`, `M`), solved with Newton-Raphson.
    pub devices: Vec<crate::devices::Device>,
    pub tran: Option<TranSpec>,
    /// `.dc` sweep, if requested.
    pub dc: Option<DcSpec>,
    /// `.ac` sweep, if requested.
    pub ac: Option<AcSpec>,
    /// `.op` was requested.
    pub op: bool,
    /// `.noise` analysis, if requested.
    pub noise: Option<NoiseSpec>,
    /// `.tf` analysis, if requested.
    pub tf: Option<TfSpec>,
    /// `.sens` analysis, if requested.
    pub sens: Option<SensSpec>,
    /// `.pz` analysis, if requested.
    pub pz: Option<PzSpec>,
    /// `.disto` analysis, if requested, and the sources' `DISTOF1` /
    /// `DISTOF2` inputs.
    pub disto: Option<crate::analysis::disto::DistoSpec>,
    pub disto_sources: Vec<crate::analysis::disto::DistoSource>,
    /// `.four` lines, applied to the `.tran` result.
    pub four: Vec<FourSpec>,
    /// `.meas` lines, applied to the `.tran`, `.dc` and `.ac` results.
    pub meas: Vec<crate::analysis::meas::MeasSpec>,
    /// Initial node voltages from `.ic V(node)=value`.
    pub initial_conditions: Vec<(NodeId, f64)>,
    /// Operating-point guesses from `.nodeset V(node)=value`.
    pub nodesets: Vec<(NodeId, f64)>,
    pub method: Method,
    /// Tolerances and limits from `.options`.
    pub options: SimOptions,
    /// Non-fatal parser diagnostics (ignored directives and so on).
    pub warnings: Vec<String>,
    /// Resistors whose value depends on temperature.
    pub resistor_temps: Vec<ResistorTemp>,
    /// `R`, `C` and `L` values given by expressions of `temper`.
    pub temper_values: Vec<TemperValue>,
}

/// An `R`, `C` or `L` whose value is an expression of `temper` (Celsius),
/// re-evaluated whenever the circuit temperature changes, as ngspice does.
#[derive(Debug, Clone, PartialEq)]
pub struct TemperValue {
    /// Index into [`Circuit::elements`].
    pub element: usize,
    pub expr: crate::expr::Expr,
    /// Multiplier applied to the expression (`M=`, `SCALE=`).
    pub factor: f64,
}

/// Temperature dependence of one resistor (`TC1=`, `TC2=`, `TCE=`,
/// `TEMP=`, `DTEMP=`, or a device's series resistance with its model's
/// coefficients): `R(T) = R * (1 + TC1 dT + TC2 dT^2)`, or
/// `R * 1.01^(TCE dT)`, with `dT = T - TNOM` (ngspice's `restemp.c`).
#[derive(Debug, Clone, PartialEq)]
pub struct ResistorTemp {
    /// Index into [`Circuit::elements`].
    pub element: usize,
    /// Resistance at the nominal temperature.
    pub r: f64,
    pub tc1: f64,
    pub tc2: f64,
    pub tce: Option<f64>,
    /// Power law `(T / TNOM)^x` instead (VBIC's resistors).
    pub xpow: Option<f64>,
    /// Instance `TEMP=` (Celsius) and `DTEMP=`.
    pub temp: Option<f64>,
    pub dtemp: f64,
    /// Nominal temperature (K) of a device model's card, if it has one.
    pub tnom: Option<f64>,
}

impl ResistorTemp {
    /// Temperature (K) of the resistor in a circuit at `circuit` K.
    pub fn temperature(&self, circuit: f64) -> f64 {
        crate::devices::temp::instance_temp(circuit, self.temp, self.dtemp)
    }

    /// Resistance at circuit temperature `temp` and nominal `tnom` (K).
    pub fn at(&self, temp: f64, tnom: f64) -> f64 {
        let t0 = self.tnom.unwrap_or(tnom);
        let dt = self.temperature(temp) - t0;
        let factor = match (self.xpow, self.tce) {
            (Some(x), _) => (self.temperature(temp) / t0).powf(x),
            (None, Some(tce)) => 1.01f64.powf(tce * dt),
            (None, None) => (self.tc2 * dt + self.tc1) * dt + 1.0,
        };
        self.r * factor
    }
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
            devices: Vec::new(),
            tran: None,
            dc: None,
            ac: None,
            op: false,
            noise: None,
            tf: None,
            sens: None,
            pz: None,
            disto: None,
            disto_sources: Vec::new(),
            four: Vec::new(),
            meas: Vec::new(),
            initial_conditions: Vec::new(),
            nodesets: Vec::new(),
            method: Method::Trapezoidal,
            options: SimOptions::default(),
            warnings: Vec::new(),
            resistor_temps: Vec::new(),
            temper_values: Vec::new(),
        }
    }
}

impl Circuit {
    /// Set the circuit temperature (K) and re-derive every device and
    /// temperature-dependent resistor for it (and `options.tnom`).
    pub fn set_temperature(&mut self, temp: f64) -> Result<(), String> {
        self.options.temp = temp;
        let tnom = self.options.tnom;
        for d in &mut self.devices {
            d.set_temperature(temp, tnom)?;
        }
        for tv in &self.temper_values {
            let v = crate::netlist::eval_temper(&tv.expr, temp)? * tv.factor;
            let name = &self.elements[tv.element].name;
            if v == 0.0
                && !matches!(
                    self.elements[tv.element].kind,
                    ElementKind::Capacitor { .. }
                )
            {
                return Err(format!("'{}' is zero at {} K", name, temp));
            }
            if let Some(rt) = self
                .resistor_temps
                .iter_mut()
                .find(|rt| rt.element == tv.element)
            {
                rt.r = v;
            }
            match &mut self.elements[tv.element].kind {
                ElementKind::Resistor { r } => *r = v,
                ElementKind::Capacitor { c, .. } => *c = v,
                ElementKind::Inductor { l, .. } => *l = v,
                _ => {}
            }
        }
        for rt in &self.resistor_temps {
            let r = rt.at(temp, tnom);
            if let ElementKind::Resistor { r: v } = &mut self.elements[rt.element].kind {
                *v = r;
            }
        }
        Ok(())
    }

    /// Temperature (K) of element `idx` (a resistor's own `TEMP`/`DTEMP`,
    /// else the circuit's), as its thermal noise sees it.
    pub fn element_temperature(&self, idx: usize) -> f64 {
        self.resistor_temps
            .iter()
            .find(|rt| rt.element == idx)
            .map_or(self.options.temp, |rt| rt.temperature(self.options.temp))
    }

    /// The circuit as the DC analyses see it: a source with both a `DC`
    /// value and a waveform takes its `DC` value (ngspice's `MODEDCOP`).
    pub fn dc_view(&self) -> std::borrow::Cow<'_, Circuit> {
        let has = self.elements.iter().any(|e| {
            matches!(
                e.kind,
                ElementKind::VoltageSource { dc: Some(_), .. }
                    | ElementKind::CurrentSource { dc: Some(_), .. }
            )
        });
        if !has {
            return std::borrow::Cow::Borrowed(self);
        }
        let mut c = self.clone();
        for e in &mut c.elements {
            if let ElementKind::VoltageSource { wave, dc, .. }
            | ElementKind::CurrentSource { wave, dc, .. } = &mut e.kind
            {
                if let Some(v) = dc.take() {
                    *wave = Waveform::Dc(v);
                }
            }
        }
        std::borrow::Cow::Owned(c)
    }

    /// Whether solving needs Newton-Raphson (semiconductor devices or
    /// behavioural sources).
    pub fn is_nonlinear(&self) -> bool {
        !self.devices.is_empty()
            || self.elements.iter().any(|e| {
                matches!(
                    e.kind,
                    ElementKind::Behavioral { .. } | ElementKind::Switch { .. }
                )
            })
    }

    /// Mutual inductances coupling each element: for inductor `i`,
    /// `(j, M)` for every inductor `j` coupled to it.
    pub fn couplings(&self) -> Vec<Vec<(usize, f64)>> {
        let mut out = vec![Vec::new(); self.elements.len()];
        for e in &self.elements {
            if let ElementKind::Mutual { l1, l2, k } = e.kind {
                let l = |i: usize| match self.elements[i].kind {
                    ElementKind::Inductor { l, .. } => l,
                    _ => 0.0,
                };
                let m = k * (l(l1) * l(l2)).sqrt();
                out[l1].push((l2, m));
                out[l2].push((l1, m));
            }
        }
        out
    }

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

    /// Whether node `n` is internal to a device (series-resistance nodes,
    /// named `device#role` as in ngspice). Like ngspice, analyses do not
    /// output internal nodes.
    pub fn is_internal(&self, n: NodeId) -> bool {
        self.node_names[n].contains('#')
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

    fn ac(variation: AcVariation, points: usize, fstart: f64, fstop: f64) -> Vec<f64> {
        AcSpec {
            variation,
            points,
            fstart,
            fstop,
        }
        .frequencies()
    }

    #[test]
    fn ac_frequencies() {
        let f = ac(AcVariation::Dec, 10, 1.0, 1e3);
        assert_eq!(f.len(), 31);
        assert!((f[10] - 10.0).abs() < 1e-12 && (f[30] - 1e3).abs() < 1e-9);
        // Ratio stretched so the last point is FSTOP (as ngspice 42).
        let f = ac(AcVariation::Dec, 3, 1.0, 500.0);
        assert_eq!(f.len(), 9);
        assert!((f[8] - 500.0).abs() < 1e-9);
        // Less than a decade: plain 10^(1/N) ratio.
        assert_eq!(ac(AcVariation::Dec, 10, 1.0, 5.0).len(), 7);
        let f = ac(AcVariation::Oct, 2, 1.0, 10.0);
        assert_eq!(f.len(), 7);
        assert!((f[6] - 8.0).abs() < 1e-12);
        assert_eq!(
            ac(AcVariation::Lin, 5, 0.0, 100.0),
            [0.0, 25.0, 50.0, 75.0, 100.0]
        );
        assert_eq!(ac(AcVariation::Lin, 2, 1.0, 2.0), [1.0, 2.0]);
        assert_eq!(ac(AcVariation::Lin, 1, 10.0, 10.0), [10.0]);
        assert_eq!(ac(AcVariation::Dec, 5, 7.0, 7.0), [7.0]);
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
