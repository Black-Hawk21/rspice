//! Junction diode (SPICE level 1): `Dname anode cathode model [area] [m=]`.
//! The series resistance RS is a linear resistor from the anode to an
//! internal node, added by the netlist parser.

use super::dual::Dual;
use super::temp::{self, CELSIUS0};
use super::{
    depletion_charge, pnjlim, read_params, vcrit, Eval, ModelCard, NoiseSource, GMIN,
    MAX_TERMINALS, TEMPERATURE_AND_NOISE,
};

#[derive(Debug, Clone, PartialEq)]
pub struct DiodeModel {
    pub is: f64,
    pub n: f64,
    pub tt: f64,
    pub cjo: f64,
    pub vj: f64,
    pub m: f64,
    pub fc: f64,
    /// Reverse breakdown voltage (positive), if any.
    pub bv: Option<f64>,
    pub ibv: f64,
    /// Flicker-noise coefficient and exponent (`.noise` only).
    pub kf: f64,
    pub af: f64,
    /// Series resistance (per unit area).
    pub rs: f64,
    /// Temperature dependence: activation energy, IS exponent, the
    /// temperature the card was measured at (K, the circuit's TNOM if not
    /// given), BV, TT and M coefficients, breakdown emission coefficient,
    /// and RS coefficients (applied to the series resistor).
    pub eg: f64,
    pub xti: f64,
    pub tnom: Option<f64>,
    pub tcv: f64,
    pub nbv: f64,
    pub ttt1: f64,
    pub ttt2: f64,
    pub tm1: f64,
    pub tm2: f64,
    pub trs1: f64,
    pub trs2: f64,
}

impl DiodeModel {
    pub fn from_card(card: &ModelCard, warnings: &mut Vec<String>) -> DiodeModel {
        let p = read_params(
            card,
            &[
                ("is", 1e-14),
                ("n", 1.0),
                ("tt", 0.0),
                ("cjo", 0.0),
                ("cj0", f64::NAN),
                ("vj", 1.0),
                ("m", 0.5),
                ("fc", 0.5),
                ("bv", f64::NAN),
                ("ibv", 1e-3),
                ("rs", 0.0),
                ("kf", 0.0),
                ("af", 1.0),
                ("eg", 1.11),
                ("xti", 3.0),
                ("tnom", f64::NAN),
                ("tref", f64::NAN),
                ("tcv", 0.0),
                ("nbv", f64::NAN),
                ("ttt1", 0.0),
                ("ttt2", 0.0),
                ("tm1", 0.0),
                ("tm2", 0.0),
                ("trs", 0.0),
                ("trs1", f64::NAN),
                ("trs2", 0.0),
                ("ib", f64::NAN),
            ],
            TEMPERATURE_AND_NOISE,
            warnings,
        );
        let some = |v: f64| Some(v).filter(|v| !v.is_nan());
        DiodeModel {
            is: p["is"],
            n: p["n"],
            tt: p["tt"],
            cjo: if p["cj0"].is_nan() {
                p["cjo"]
            } else {
                p["cj0"]
            },
            vj: p["vj"],
            m: p["m"],
            fc: p["fc"],
            bv: Some(p["bv"]).filter(|b| !b.is_nan()).map(f64::abs),
            ibv: some(p["ib"]).unwrap_or(p["ibv"]),
            kf: p["kf"],
            af: p["af"],
            rs: p["rs"],
            eg: p["eg"],
            xti: p["xti"],
            tnom: some(p["tnom"]).or(some(p["tref"])).map(|t| t + CELSIUS0),
            tcv: p["tcv"],
            nbv: some(p["nbv"]).unwrap_or(p["n"]),
            ttt1: p["ttt1"],
            ttt2: p["ttt2"],
            tm1: p["tm1"],
            tm2: p["tm2"],
            trs1: some(p["trs1"]).unwrap_or(p["trs"]),
            trs2: p["trs2"],
        }
    }
}

/// A diode instance. `model` holds the parameters at the device
/// temperature (see [`Diode::at_temp`]).
#[derive(Debug, Clone, PartialEq)]
pub struct Diode {
    pub model: DiodeModel,
    /// Area factor, including the multiplier: AREA times M, as ngspice
    /// multiplies them at setup.
    pub area: f64,
    /// Parallel multiplier `M=`. Only the breakdown current IBV (per
    /// diode, not per area) and the flicker noise need it on its own.
    pub m: f64,
    /// Thermal voltage at the device temperature.
    pub vt: f64,
    /// Voltage where the breakdown exponential is anchored (ngspice's
    /// `DIOtBrkdwnV`), if BV is given.
    pub xbv: Option<f64>,
    /// No noise (a VDMOS body diode: ngspice gives it none).
    pub quiet: bool,
}

impl Diode {
    /// A diode at 27 C with its card measured at 27 C (unless TNOM says
    /// otherwise).
    pub fn new(model: DiodeModel, area: f64) -> Diode {
        Diode::nominal(model, area).at_temp(temp::REFTEMP, temp::REFTEMP)
    }

    /// The diode as its card gives it, before any temperature adjustment:
    /// the input of [`Diode::at_temp`], not for evaluation.
    pub fn nominal(model: DiodeModel, area: f64) -> Diode {
        Diode {
            model,
            area,
            m: 1.0,
            vt: 0.0,
            xbv: None,
            quiet: false,
        }
    }

    /// This diode (built from its nominal card) at `t` kelvin; `tnom` is
    /// the circuit's nominal temperature, used when the card has no TNOM.
    /// Port of ngspice's `DIOtempUpdate` (TLEV=0, TLEVC=0).
    pub fn at_temp(&self, t: f64, tnom: f64) -> Diode {
        let nom = &self.model;
        let tnom = nom.tnom.unwrap_or(tnom);
        let mut m = nom.clone();
        let vt = temp::vt(t);
        let vte = nom.n * vt;
        let dt = t - tnom;
        m.m = (nom.m * (1.0 + nom.tm1 * dt + nom.tm2 * dt * dt)).min(0.9);
        let (vj, cjo) = temp::junction(nom.vj, nom.cjo, m.m, t, tnom);
        m.vj = vj;
        m.cjo = cjo;
        let arg1 = (t / tnom - 1.0) * nom.eg / vte;
        let arg2 = nom.xti / nom.n * (t / tnom).ln();
        m.is = nom.is * (arg1 + arg2).exp();
        if m.fc * m.vj > 1.0 {
            m.vj = 1.0 / m.fc;
        }
        m.tt = nom.tt * (1.0 + nom.ttt1 * dt + nom.ttt2 * dt * dt);
        let is = m.is * self.area;
        let xbv = nom.bv.map(|bv| {
            let tbv = bv - nom.tcv * dt;
            let cbv = nom.ibv * self.m;
            let nvt = nom.nbv * vt;
            if cbv < is * tbv / vt {
                return tbv;
            }
            let tol = 1e-3 * cbv;
            let mut xbv = tbv - nvt * (1.0 + cbv / is).ln();
            for _ in 0..25 {
                xbv = tbv - nvt * (cbv / is + 1.0 - xbv / vt).ln();
                let xcbv = is * (((tbv - xbv) / nvt).exp() - 1.0 + xbv / vt);
                if (xcbv - cbv).abs() <= tol {
                    break;
                }
            }
            xbv
        });
        Diode {
            model: m,
            area: self.area,
            m: self.m,
            vt,
            xbv,
            quiet: self.quiet,
        }
    }

    fn vte(&self) -> f64 {
        self.model.n * self.vt
    }

    fn is(&self) -> f64 {
        self.model.is * self.area
    }

    /// Current from anode to cathode as a function of the diode voltage.
    pub fn current(&self, vd: Dual<1>) -> Dual<1> {
        let (is, vte) = (self.is(), self.vte());
        let id = if vd.v >= -3.0 * vte {
            is * ((vd / vte).exp() - 1.0)
        } else {
            // Breakdown, with the knee placed so the current is IBV at -BV.
            match self.xbv {
                Some(xbv) if vd.v < -xbv => -is * (-(vd + xbv) / (self.model.nbv * self.vt)).exp(),
                _ => {
                    let arg = 3.0 * vte / (vd * std::f64::consts::E);
                    -is * (1.0 + arg * arg * arg)
                }
            }
        };
        id + GMIN * vd
    }

    pub fn eval(&self, v: &[f64; MAX_TERMINALS]) -> Eval {
        let vd = Dual::<1>::var(0, v[0] - v[1]);
        let id = self.current(vd);
        let m = &self.model;
        let q = m.tt * id + depletion_charge(vd, m.cjo * self.area, m.vj, m.m, m.fc);
        let mut e = Eval::default();
        e.i[0] = id.v;
        e.i[1] = -id.v;
        e.q[0] = q.v;
        e.q[1] = -q.v;
        e.qlte[0] = q.v;
        for (t, s) in [(0, 1.0), (1, -1.0)] {
            e.g[t][0] = s * id.d[0];
            e.g[t][1] = -s * id.d[0];
            e.c[t][0] = s * q.d[0];
            e.c[t][1] = -s * q.d[0];
        }
        e
    }

    /// Shot noise of the junction current and its flicker noise, both
    /// between anode and cathode.
    pub fn noise(&self, v: &[f64; MAX_TERMINALS]) -> Vec<NoiseSource> {
        if self.quiet {
            return Vec::new();
        }
        let id = self.current(Dual::cst(v[0] - v[1])).v;
        let m = &self.model;
        vec![
            NoiseSource::shot("id", 0, 1, id),
            NoiseSource::flicker(0, 1, m.kf, m.af, id / self.m, 1.0 / self.m),
        ]
    }

    pub fn limit(
        &self,
        new: [f64; MAX_TERMINALS],
        old: Option<[f64; MAX_TERMINALS]>,
    ) -> ([f64; MAX_TERMINALS], bool) {
        let vc = vcrit(self.vte(), self.is());
        let vnew = new[0] - new[1];
        let (vd, limited) = match old {
            None => (if vnew == 0.0 { vc } else { vnew }, vnew == 0.0),
            Some(o) => {
                let vold = o[0] - o[1];
                let nbv = self.model.nbv * self.vt;
                match self.xbv {
                    // In breakdown, the voltage beyond it.
                    Some(bv) if vnew < (10.0 * nbv - bv).min(0.0) => {
                        let (v, l) = pnjlim(-(vnew + bv), -(vold + bv), nbv, vc);
                        (-(v + bv), l)
                    }
                    _ => pnjlim(vnew, vold, self.vte(), vc),
                }
            }
        };
        let mut out = new;
        out[0] = new[1] + vd;
        (out, limited)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::devices::ModelType;

    fn diode(params: &[(&str, f64)]) -> Diode {
        let card = ModelCard {
            name: "d".into(),
            kind: ModelType::D,
            params: params.iter().map(|&(k, v)| (k.to_string(), v)).collect(),
        };
        let mut w = Vec::new();
        Diode::new(DiodeModel::from_card(&card, &mut w), 1.0)
    }

    #[test]
    fn shockley_and_breakdown() {
        let d = diode(&[("is", 1e-14), ("bv", 5.0), ("ibv", 1e-3)]);
        let i = d.current(Dual::var(0, 0.6)).v;
        assert!((i - 1e-14 * ((0.6 / d.vt).exp() - 1.0) - GMIN * 0.6).abs() < 1e-12 * i);
        let ib = d.current(Dual::var(0, -5.0)).v;
        assert!((ib + 1e-3).abs() < 1e-6, "{}", ib);
        assert!(d.current(Dual::var(0, -5.2)).v < -1e-3);
    }
}
