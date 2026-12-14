//! Junction FET (SPICE level 1, Shichman-Hodges with the Sydney University
//! doping-tail parameter `B`): `Jname drain gate source model [area]`.
//! Port of ngspice's `jfetload.c`, `jfettemp.c` and `jfetnoi.c`
//! (Berkeley SPICE3 / ngspice, BSD licence; Thomas L. Quarles, Mathew Lew,
//! and the Sydney University modification by A. Purcell and others).
//! RD and RS are linear resistors to internal nodes, added by the parser.

use super::dual::Dual;
use super::temp::{self, CELSIUS0};
use super::{
    depletion_charge, pnjlim, read_params, scatter, Eval, ModelCard, ModelType, NoiseSource, BOLTZ,
    GMIN, MAX_TERMINALS,
};

#[derive(Debug, Clone, PartialEq)]
pub struct JfetModel {
    /// +1 for NJF, -1 for PJF.
    pub polarity: f64,
    pub vto: f64,
    pub beta: f64,
    pub lambda: f64,
    pub rd: f64,
    pub rs: f64,
    pub cgs: f64,
    pub cgd: f64,
    pub pb: f64,
    pub is: f64,
    pub fc: f64,
    /// Doping-tail parameter (1 gives the square law).
    pub b: f64,
    pub tnom: Option<f64>,
    pub tcv: f64,
    pub vtotc: Option<f64>,
    pub bex: f64,
    pub betatce: Option<f64>,
    pub xti: Option<f64>,
    pub eg: f64,
    pub kf: f64,
    pub af: f64,
    pub nlev: u8,
    pub gdsnoi: f64,
}

impl JfetModel {
    pub fn from_card(card: &ModelCard, warnings: &mut Vec<String>) -> JfetModel {
        let p = read_params(
            card,
            &[
                ("vto", -2.0),
                ("vt0", f64::NAN),
                ("beta", 1e-4),
                ("lambda", 0.0),
                ("rd", 0.0),
                ("rs", 0.0),
                ("cgs", 0.0),
                ("cgd", 0.0),
                ("pb", 1.0),
                ("is", 1e-14),
                ("fc", 0.5),
                ("b", 1.0),
                ("tnom", f64::NAN),
                ("tcv", 0.0),
                ("vtotc", f64::NAN),
                ("bex", 0.0),
                ("betatce", f64::NAN),
                ("xti", f64::NAN),
                ("eg", 1.11),
                ("kf", 0.0),
                ("af", 1.0),
                ("nlev", 2.0),
                ("gdsnoi", 1.0),
            ],
            &["level"],
            warnings,
        );
        let some = |v: f64| Some(v).filter(|v| !v.is_nan());
        JfetModel {
            polarity: if card.kind == ModelType::Pjf {
                -1.0
            } else {
                1.0
            },
            vto: some(p["vt0"]).unwrap_or(p["vto"]),
            beta: p["beta"],
            lambda: p["lambda"],
            rd: p["rd"],
            rs: p["rs"],
            cgs: p["cgs"],
            cgd: p["cgd"],
            pb: p["pb"],
            is: p["is"],
            fc: p["fc"].min(0.95),
            b: p["b"],
            tnom: some(p["tnom"]).map(|t| t + CELSIUS0),
            tcv: p["tcv"],
            vtotc: some(p["vtotc"]),
            bex: p["bex"],
            betatce: some(p["betatce"]),
            xti: some(p["xti"]),
            eg: p["eg"],
            kf: p["kf"],
            af: p["af"],
            nlev: p["nlev"] as u8,
            gdsnoi: p["gdsnoi"],
        }
    }
}

/// Temperature-dependent values (`JFETt*` in ngspice).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct JfetTemp {
    pub temp: f64,
    pub vt: f64,
    pub is: f64,
    pub cgs: f64,
    pub cgd: f64,
    pub pb: f64,
    pub vto: f64,
    pub beta: f64,
    pub vcrit: f64,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Jfet {
    pub model: JfetModel,
    pub area: f64,
    /// Parallel multiplier `M=`.
    pub m: f64,
    pub t: JfetTemp,
}

/// Terminals: internal drain, gate, internal source.
const D: usize = 0;
const G: usize = 1;
const S: usize = 2;

/// Gate junction current with GMIN, ngspice's form (the reverse region
/// below -3 Vt saturates as a cubic).
fn gate_junction(v: Dual<2>, csat: f64, vt: f64) -> Dual<2> {
    if v.v < -3.0 * vt {
        let arg = 3.0 * vt / (v * std::f64::consts::E);
        -csat * (1.0 + arg * arg * arg) + GMIN * v
    } else {
        csat * ((v / vt).exp() - 1.0) + GMIN * v
    }
}

impl Jfet {
    /// The JFET as its card gives it: the input of [`Jfet::at_temp`].
    pub fn nominal(model: JfetModel, area: f64, m: f64) -> Jfet {
        Jfet {
            model,
            area,
            m,
            t: JfetTemp::default(),
        }
    }

    /// This JFET at `t` kelvin (`tnom`: the circuit's nominal temperature,
    /// for a card without TNOM). Port of ngspice's `JFETtemp`.
    pub fn at_temp(&self, t: f64, tnom: f64) -> Jfet {
        let m = &self.model;
        let tnom = m.tnom.unwrap_or(tnom);
        let vt = temp::vt(t);
        let ratio1 = t / tnom - 1.0;
        let mut is = m.is * (ratio1 * m.eg / vt).exp();
        if let Some(xti) = m.xti {
            is *= (ratio1 + 1.0).powf(xti);
        }
        let (pb, f) = temp::junction(m.pb, 1.0, 0.5, t, tnom);
        let vto = match m.vtotc {
            Some(tc) => m.vto + tc * (t - tnom),
            None => m.vto - m.tcv * (t - tnom),
        };
        let beta = match m.betatce {
            Some(tce) => m.beta * 1.01f64.powf(tce * (t - tnom)),
            None => m.beta * (t / tnom).powf(m.bex),
        };
        Jfet {
            t: JfetTemp {
                temp: t,
                vt,
                is,
                cgs: m.cgs * f,
                cgd: m.cgd * f,
                pb,
                vto,
                beta,
                vcrit: vt * (vt / (std::f64::consts::SQRT_2 * is)).ln(),
            },
            ..self.clone()
        }
    }

    /// Drain current (internal frame, drain to source) as a function of
    /// `(vgs, vgd)`.
    fn drain_current(&self, vgs: Dual<2>, vgd: Dual<2>) -> Dual<2> {
        let m = &self.model;
        let beta = self.t.beta * self.area;
        let vto = self.t.vto;
        let b = m.b;
        let bfac = (1.0 - b) / (m.pb - m.vto);
        let vds = vgs - vgd;
        if vds.v >= 0.0 {
            let vgst = vgs - vto;
            if vgst.v <= 0.0 {
                return Dual::cst(0.0);
            }
            let betap = beta * (1.0 + m.lambda * vds);
            let cpart = if vgst.v >= vds.v {
                let apart = 2.0 * b + 3.0 * bfac * (vgst - vds);
                vds * (vds * (bfac * vds - b) + vgst * apart)
            } else {
                vgst * vgst * (b + vgst * bfac)
            };
            betap * cpart
        } else {
            let vgdt = vgd - vto;
            if vgdt.v <= 0.0 {
                return Dual::cst(0.0);
            }
            let betap = beta * (1.0 - m.lambda * vds);
            if (vgdt + vds).v >= 0.0 {
                let apart = 2.0 * b + 3.0 * bfac * (vgdt + vds);
                betap * (vds * (vds * (bfac * vds + b) + vgdt * apart))
            } else {
                -betap * (vgdt * vgdt * (b + vgdt * bfac))
            }
        }
    }

    pub fn eval(&self, v: &[f64; MAX_TERMINALS]) -> Eval {
        let p = self.model.polarity;
        let vgs = Dual::<2>::var(0, p * (v[G] - v[S]));
        let vgd = Dual::<2>::var(1, p * (v[G] - v[D]));
        let csat = self.t.is * self.area;
        let cgs = gate_junction(vgs, csat, self.t.vt);
        let cgd = gate_junction(vgd, csat, self.t.vt);
        let cdrain = self.drain_current(vgs, vgd);

        let mut e = Eval::default();
        let pairs = [(G, S), (G, D)];
        scatter(cgs + cgd, G, pairs, p, &mut e.i, &mut e.g);
        scatter(cdrain - cgd, D, pairs, p, &mut e.i, &mut e.g);
        scatter(-cdrain - cgs, S, pairs, p, &mut e.i, &mut e.g);

        let fc = self.model.fc;
        let qgs = depletion_charge(vgs, self.t.cgs * self.area, self.t.pb, 0.5, fc);
        let qgd = depletion_charge(vgd, self.t.cgd * self.area, self.t.pb, 0.5, fc);
        scatter(qgs + qgd, G, pairs, p, &mut e.q, &mut e.c);
        scatter(-qgd, D, pairs, p, &mut e.q, &mut e.c);
        scatter(-qgs, S, pairs, p, &mut e.q, &mut e.c);
        e.qlte[0] = p * qgs.v * self.m;
        e.qlte[1] = p * qgd.v * self.m;
        if self.m != 1.0 {
            for t in 0..MAX_TERMINALS {
                e.i[t] *= self.m;
                e.q[t] *= self.m;
                for u in 0..MAX_TERMINALS {
                    e.g[t][u] *= self.m;
                    e.c[t][u] *= self.m;
                }
            }
        }
        e
    }

    /// Channel thermal noise and flicker noise between drain and source,
    /// as ngspice's `jfetnoi.c` (NLEV 2 by default, or 3).
    pub fn noise(&self, v: &[f64; MAX_TERMINALS]) -> Vec<NoiseSource> {
        let m = &self.model;
        let p = m.polarity;
        let vgs = Dual::<2>::var(0, p * (v[G] - v[S]));
        let vgd = Dual::<2>::var(1, p * (v[G] - v[D]));
        let cdrain = self.drain_current(vgs, vgd);
        let gm = cdrain.d[0] + cdrain.d[1];
        let thermal = if m.nlev < 3 {
            2.0 / 3.0 * self.m * gm.abs()
        } else {
            let vds = vgs.v - vgd.v;
            let vgst = vgs.v - self.t.vto;
            let alpha = if vgst >= vds { 1.0 - vds / vgst } else { 0.0 };
            let beta = self.t.beta * self.area * self.m;
            2.0 / 3.0 * beta * vgst * (1.0 + alpha + alpha * alpha) / (1.0 + alpha) * m.gdsnoi
        };
        // ngspice's `cd`: drain current less the gate-drain junction.
        let cgd = gate_junction(vgd, self.t.is * self.area, self.t.vt);
        let cd = (cdrain - cgd).v;
        let mut flicker = NoiseSource::flicker(D, S, m.kf, m.af, cd, 1.0);
        flicker.flicker *= self.m;
        vec![
            NoiseSource {
                name: "id",
                a: D,
                b: S,
                white: 4.0 * BOLTZ * self.t.temp * thermal,
                flicker: 0.0,
                ef: 1.0,
            },
            flicker,
        ]
    }

    pub fn limit(
        &self,
        new: [f64; MAX_TERMINALS],
        old: Option<[f64; MAX_TERMINALS]>,
    ) -> ([f64; MAX_TERMINALS], bool) {
        let p = self.model.polarity;
        let internal = |v: [f64; MAX_TERMINALS]| (p * (v[G] - v[S]), p * (v[G] - v[D]));
        let (n_gs, n_gd) = internal(new);
        let (vgs, vgd, limited) = match old {
            None => {
                if new[D] == 0.0 && new[G] == 0.0 && new[S] == 0.0 {
                    (-1.0, -1.0, true)
                } else {
                    return (new, false);
                }
            }
            Some(o) => {
                let (o_gs, o_gd) = internal(o);
                let (vt, vcrit, vto) = (self.t.vt, self.t.vcrit, self.t.vto);
                let (vgs, l1) = pnjlim(n_gs, o_gs, vt, vcrit);
                let (vgd, l2) = pnjlim(n_gd, o_gd, vt, vcrit);
                let vgs = super::mosfet::fetlim(vgs, o_gs, vto);
                let vgd = super::mosfet::fetlim(vgd, o_gd, vto);
                let moved = |a: f64, b: f64| (a - b).abs() > 1e-12 * (1.0 + a.abs());
                // Only pnjlim counts against convergence (ngspice's ichk1).
                if !(l1 || l2 || moved(vgs, n_gs) || moved(vgd, n_gd)) {
                    return (new, false);
                }
                (vgs, vgd, l1 || l2)
            }
        };
        let mut out = new;
        out[G] = new[S] + p * vgs;
        out[D] = out[G] - p * vgd;
        (out, limited)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn njf(params: &[(&str, f64)]) -> Jfet {
        let card = ModelCard {
            name: "j".into(),
            kind: ModelType::Njf,
            params: params.iter().map(|&(k, v)| (k.to_string(), v)).collect(),
        };
        Jfet::nominal(JfetModel::from_card(&card, &mut Vec::new()), 1.0, 1.0)
            .at_temp(temp::REFTEMP, temp::REFTEMP)
    }

    #[test]
    fn square_law_saturation() {
        let j = njf(&[("vto", -2.0), ("beta", 1e-3), ("lambda", 0.0)]);
        // vgs = 0, vds = 5: Id = beta (vgs - vto)^2 = 4 mA.
        let e = j.eval(&[5.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]);
        assert!((e.i[D] - 4e-3).abs() < 1e-9, "{}", e.i[D]);
        // gm = 2 beta (vgs - vto) = 4 mS.
        assert!((e.g[D][G] - 4e-3).abs() < 1e-8);
    }

    #[test]
    fn pjf_mirrors_njf() {
        let n = njf(&[("vto", -2.0), ("beta", 1e-3), ("lambda", 0.01)]);
        let mut pc = n.clone();
        pc.model.polarity = -1.0;
        let a = n.eval(&[3.0, -0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]);
        let b = pc.eval(&[-3.0, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]);
        for t in 0..3 {
            assert!((a.i[t] + b.i[t]).abs() < 1e-15);
        }
    }
}
