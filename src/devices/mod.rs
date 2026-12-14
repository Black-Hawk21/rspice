//! Nonlinear semiconductor devices: diode (`D`), bipolar transistor (`Q`,
//! Gummel-Poon), junction FET (`J`) and MOSFET (`M`: Shichman-Hodges level
//! 1, or BSIM3v3.3 for LEVEL=8 / 49), with parameters from `.model` cards as in SPICE3 /
//! ngspice.
//!
//! Every device is described the same way, by its terminals:
//! - `i[t]`, the current flowing *into* terminal `t`, and its Jacobian
//!   `g[t][u] = d i[t] / d v[u]` with respect to the terminal voltages;
//! - `q[t]`, the charge stored at terminal `t` (junction depletion and
//!   diffusion charge, overlap capacitance), and `c[t][u] = d q[t] / d v[u]`;
//! - `meyer[t][u]`, intrinsic MOSFET gate capacitances (Meyer model), which
//!   are not derived from a charge and are integrated as capacitances.
//!
//! Newton-Raphson stamps `g` and the companion of `q`; the small-signal
//! (AC) model at an operating point is simply `g + jw (c + meyer)`, see
//! [`small_signal`].

pub mod behavioral;
pub mod bjt;
pub mod bsim3;
pub mod diode;
pub mod dual;
pub mod jfet;
pub mod mosfet;
pub mod switch;
pub mod temp;

use crate::circuit::{Circuit, NodeId};
use std::collections::HashMap;

/// Most terminals any device has (MOSFET: d g s b).
pub const MAX_TERMINALS: usize = 4;

/// Boltzmann's constant and the electron charge as in ngspice.
pub const BOLTZ: f64 = 1.380_648_52e-23;
pub const CHARGE: f64 = 1.602_176_620_8e-19;
/// Default nominal (and simulation) temperature, 27 C, in kelvin.
pub const TNOM: f64 = 300.15;
/// Thermal voltage kT/q at [`TNOM`].
pub const VT: f64 = BOLTZ * TNOM / CHARGE;
/// Conductance added across every junction, as SPICE's GMIN.
pub const GMIN: f64 = 1e-12;

pub type Mat = [[f64; MAX_TERMINALS]; MAX_TERMINALS];

/// Device behaviour at one set of terminal voltages.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Eval {
    pub i: [f64; MAX_TERMINALS],
    pub g: Mat,
    pub q: [f64; MAX_TERMINALS],
    pub c: Mat,
    pub meyer: Mat,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ModelType {
    D,
    Npn,
    Pnp,
    Nmos,
    Pmos,
    /// Junction FETs (`J`).
    Njf,
    Pjf,
    /// Voltage-controlled switch (`S`).
    Sw,
    /// Current-controlled switch (`W`).
    Csw,
}

impl ModelType {
    pub fn from_name(s: &str) -> Option<ModelType> {
        Some(match s {
            "d" => ModelType::D,
            "npn" => ModelType::Npn,
            "pnp" => ModelType::Pnp,
            "nmos" => ModelType::Nmos,
            "pmos" => ModelType::Pmos,
            "njf" => ModelType::Njf,
            "pjf" => ModelType::Pjf,
            "sw" => ModelType::Sw,
            "csw" => ModelType::Csw,
            _ => return None,
        })
    }
}

/// A `.model NAME TYPE(PARAM=VALUE ...)` card, parameters lowercased.
#[derive(Debug, Clone, PartialEq)]
pub struct ModelCard {
    pub name: String,
    pub kind: ModelType,
    pub params: Vec<(String, f64)>,
}

impl ModelCard {
    /// MOSFET card selecting BSIM3 (LEVEL=8 or 49).
    pub fn is_bsim3(&self) -> bool {
        self.params
            .iter()
            .any(|(k, v)| k == "level" && (*v == 8.0 || *v == 49.0))
    }
}

/// Build a typed parameter set: `defaults` are overridden by the card;
/// `ignored` names are accepted without effect, anything else is reported.
pub(crate) fn read_params(
    card: &ModelCard,
    defaults: &[(&str, f64)],
    ignored: &[&str],
    warnings: &mut Vec<String>,
) -> HashMap<String, f64> {
    let mut p: HashMap<String, f64> = defaults.iter().map(|&(k, v)| (k.to_string(), v)).collect();
    for (k, v) in &card.params {
        if p.contains_key(k) {
            p.insert(k.clone(), *v);
        } else if !ignored.contains(&k.as_str()) {
            warnings.push(format!(
                "model '{}': parameter '{}' is not supported and was ignored",
                card.name, k
            ));
        }
    }
    p
}

/// Model-card names accepted without effect. (`KF` and `AF` are read by
/// each model for `.noise`; the models that use `EG`, `XTI`, `XTB` or
/// `TNOM` read them before this list applies.)
pub(crate) const TEMPERATURE_AND_NOISE: &[&str] = &[
    "eg",
    "xti",
    "xtb",
    "tnom",
    "level",
    "t_measured",
    "t_abs",
    "fnc",
    "fne",
];

#[derive(Debug, Clone, PartialEq)]
pub enum DeviceKind {
    Diode(diode::Diode),
    Bjt(bjt::Bjt),
    Mosfet(mosfet::Mosfet),
    Bsim3(Box<bsim3::Bsim3>),
    Jfet(jfet::Jfet),
}

impl DeviceKind {
    /// This device, built from its nominal card, at `temp` kelvin. `tnom`
    /// (K) is the circuit's nominal temperature, for cards without TNOM.
    pub fn at_temp(&self, temp: f64, tnom: f64) -> Result<DeviceKind, String> {
        Ok(match self {
            DeviceKind::Diode(d) => DeviceKind::Diode(d.at_temp(temp, tnom)),
            DeviceKind::Bjt(b) => DeviceKind::Bjt(b.at_temp(temp, tnom)),
            DeviceKind::Mosfet(m) => DeviceKind::Mosfet(m.at_temp(temp, tnom)),
            DeviceKind::Bsim3(m) => DeviceKind::Bsim3(Box::new(m.at_temp(temp, tnom)?)),
            DeviceKind::Jfet(j) => DeviceKind::Jfet(j.at_temp(temp, tnom)),
        })
    }
}

/// A placed nonlinear device.
#[derive(Debug, Clone, PartialEq)]
pub struct Device {
    pub name: String,
    /// Terminal nodes: `a k` (diode), `c b e` (BJT), `d g s b` (MOSFET).
    pub nodes: Vec<NodeId>,
    /// The device at its present temperature.
    pub kind: DeviceKind,
    /// The device as built from its card (27 C), from which `kind` is
    /// derived for other temperatures.
    pub nominal: DeviceKind,
    /// Instance `TEMP=` (Celsius) and `DTEMP=` (K above the circuit).
    pub temp: Option<f64>,
    pub dtemp: f64,
}

impl Device {
    /// A device from its `nominal` form (as its card gives it, see
    /// `Diode::nominal` and so on), at 27 C until
    /// [`Device::set_temperature`].
    pub fn new(name: String, nodes: Vec<NodeId>, nominal: DeviceKind) -> Result<Device, String> {
        Ok(Device {
            name,
            nodes,
            kind: nominal.at_temp(TNOM, TNOM)?,
            nominal,
            temp: None,
            dtemp: 0.0,
        })
    }

    /// Re-derive [`Device::kind`] for circuit temperature `temp` and
    /// nominal temperature `tnom` (both K).
    pub fn set_temperature(&mut self, temp: f64, tnom: f64) -> Result<(), String> {
        let t = temp::instance_temp(temp, self.temp, self.dtemp);
        self.kind = self
            .nominal
            .at_temp(t, tnom)
            .map_err(|e| format!("'{}': {}", self.name, e))?;
        Ok(())
    }

    pub fn terminals(&self) -> usize {
        self.nodes.len()
    }

    /// Currents, charges and their derivatives at terminal voltages `v`.
    pub fn eval(&self, v: &[f64; MAX_TERMINALS]) -> Eval {
        match &self.kind {
            DeviceKind::Diode(d) => d.eval(v),
            DeviceKind::Bjt(b) => b.eval(v),
            DeviceKind::Mosfet(m) => m.eval(v),
            DeviceKind::Bsim3(m) => m.eval(v),
            DeviceKind::Jfet(j) => j.eval(v),
        }
    }

    /// Limit a Newton step on the junction voltages (SPICE `pnjlim` /
    /// `fetlim`) so the exponentials cannot overflow. `old` is the previous
    /// iterate, `None` on the first iteration, which instead starts the
    /// junctions near conduction. Returns the voltages to linearise at and
    /// whether they were changed.
    pub fn limit(
        &self,
        new: [f64; MAX_TERMINALS],
        old: Option<[f64; MAX_TERMINALS]>,
    ) -> ([f64; MAX_TERMINALS], bool) {
        match &self.kind {
            DeviceKind::Diode(d) => d.limit(new, old),
            DeviceKind::Bjt(b) => b.limit(new, old),
            DeviceKind::Mosfet(m) => m.limit(new, old),
            DeviceKind::Bsim3(m) => m.limit(new, old),
            DeviceKind::Jfet(j) => j.limit(new, old),
        }
    }
}

/// One noise current generator of a device at its operating point, between
/// terminals `a` and `b` (indices into [`Device::nodes`]). Its power
/// spectral density is `white + flicker / f^ef` in A^2/Hz.
#[derive(Debug, Clone, PartialEq)]
pub struct NoiseSource {
    /// Generator name as ngspice reports it: `id`, `ic`, `ib`, `1overf`.
    pub name: &'static str,
    pub a: usize,
    pub b: usize,
    pub white: f64,
    pub flicker: f64,
    /// Frequency exponent `ef` of the flicker term (1 except for BSIM3's EF).
    pub ef: f64,
}

impl NoiseSource {
    /// Shot noise `2 q |i|` of a junction current `i`.
    pub(crate) fn shot(name: &'static str, a: usize, b: usize, i: f64) -> NoiseSource {
        NoiseSource {
            name,
            a,
            b,
            white: 2.0 * CHARGE * i.abs(),
            flicker: 0.0,
            ef: 1.0,
        }
    }

    /// Flicker noise `kf |i|^af / f` (ngspice clamps `|i|` at 1e-38 before
    /// the power).
    pub(crate) fn flicker(a: usize, b: usize, kf: f64, af: f64, i: f64, scale: f64) -> NoiseSource {
        NoiseSource {
            name: "1overf",
            a,
            b,
            white: 0.0,
            flicker: kf * (af * i.abs().max(1e-38).ln()).exp() / scale,
            ef: 1.0,
        }
    }

    /// Power spectral density at frequency `f` (Hz).
    pub fn density(&self, f: f64) -> f64 {
        self.white
            + if self.flicker == 0.0 {
                0.0
            } else {
                self.flicker / f.powf(self.ef)
            }
    }
}

impl Device {
    /// Noise generators at terminal voltages `v` (the operating point), in
    /// the order ngspice lists them.
    pub fn noise(&self, v: &[f64; MAX_TERMINALS]) -> Vec<NoiseSource> {
        match &self.kind {
            DeviceKind::Diode(d) => d.noise(v),
            DeviceKind::Bjt(b) => b.noise(v),
            DeviceKind::Mosfet(m) => m.noise(v),
            DeviceKind::Bsim3(m) => m.noise(v),
            DeviceKind::Jfet(j) => j.noise(v),
        }
    }
}

/// Small-signal model of one device at an operating point, for AC analysis:
/// the admittance between its terminals is `g + jw c` (entries indexed by
/// terminal, `nodes[t]` gives the circuit node).
#[derive(Debug, Clone, PartialEq)]
pub struct SmallSignal {
    pub nodes: Vec<NodeId>,
    pub g: Mat,
    pub c: Mat,
}

/// Linearise every device at the solution `x` (as returned by the DC
/// operating point; node `n` is `x[n - 1]`).
pub fn small_signal(c: &Circuit, x: &[f64]) -> Vec<SmallSignal> {
    c.devices
        .iter()
        .map(|d| {
            let v = terminal_voltages(d, x);
            let e = d.eval(&v);
            let mut cap = e.c;
            for (row, m) in cap.iter_mut().zip(e.meyer) {
                for (a, b) in row.iter_mut().zip(m) {
                    *a += b;
                }
            }
            SmallSignal {
                nodes: d.nodes.clone(),
                g: e.g,
                c: cap,
            }
        })
        .collect()
}

/// Terminal voltages of `d` in solution `x`.
pub fn terminal_voltages(d: &Device, x: &[f64]) -> [f64; MAX_TERMINALS] {
    let mut v = [0.0; MAX_TERMINALS];
    for (k, &n) in d.nodes.iter().enumerate() {
        v[k] = if n == 0 { 0.0 } else { x[n - 1] };
    }
    v
}

/// SPICE junction voltage limiting.
pub(crate) fn pnjlim(vnew: f64, vold: f64, vt: f64, vcrit: f64) -> (f64, bool) {
    if vnew > vcrit && (vnew - vold).abs() > 2.0 * vt {
        if vold > 0.0 {
            let arg = 1.0 + (vnew - vold) / vt;
            if arg > 0.0 {
                (vold + vt * arg.ln(), true)
            } else {
                (vcrit, true)
            }
        } else {
            (vt * (vnew / vt).ln(), true)
        }
    } else {
        (vnew, false)
    }
}

/// Critical voltage of a junction: where its current starts to matter.
pub(crate) fn vcrit(vt: f64, is: f64) -> f64 {
    vt * (vt / (std::f64::consts::SQRT_2 * is)).ln()
}

/// Depletion charge of a junction (zero-bias capacitance `cj0`, built-in
/// potential `vj`, grading `m`, forward-bias linearisation from `fc * vj`).
pub(crate) fn depletion_charge<const N: usize>(
    v: dual::Dual<N>,
    cj0: f64,
    vj: f64,
    m: f64,
    fc: f64,
) -> dual::Dual<N> {
    use dual::Dual;
    if cj0 == 0.0 {
        return Dual::cst(0.0);
    }
    let vfc = fc * vj;
    if v.v < vfc {
        let arg = 1.0 - v / vj;
        if (m - 1.0).abs() < 1e-12 {
            -cj0 * vj * arg.ln()
        } else {
            cj0 * vj * (1.0 - arg.powf(1.0 - m)) / (1.0 - m)
        }
    } else {
        let f1 = vj * (1.0 - (1.0 - fc).powf(1.0 - m)) / (1.0 - m);
        let f2 = (1.0 - fc).powf(1.0 + m);
        let f3 = 1.0 - fc * (1.0 + m);
        cj0 * (f1 + (1.0 / f2) * (f3 * (v - vfc) + (m / (2.0 * vj)) * (v * v - vfc * vfc)))
    }
}

/// Add `sign * f` to `out[t]` and its derivatives to row `t` of `jac`,
/// where `f` depends on the internal voltages `sign * (v[a] - v[b])` for
/// each `(a, b)` in `pairs` (`sign` is the device polarity, -1 for PNP /
/// PMOS; it cancels in the derivatives).
pub(crate) fn scatter<const N: usize>(
    f: dual::Dual<N>,
    t: usize,
    pairs: [(usize, usize); N],
    sign: f64,
    out: &mut [f64; MAX_TERMINALS],
    jac: &mut Mat,
) {
    out[t] += sign * f.v;
    for (k, (a, b)) in pairs.into_iter().enumerate() {
        jac[t][a] += f.d[k];
        jac[t][b] -= f.d[k];
    }
}

/// Add a linear capacitance `cap` between terminals `a` and `b` to `m`.
pub(crate) fn cap_between(m: &mut Mat, a: usize, b: usize, cap: f64) {
    m[a][a] += cap;
    m[b][b] += cap;
    m[a][b] -= cap;
    m[b][a] -= cap;
}
