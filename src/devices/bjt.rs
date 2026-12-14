//! Bipolar junction transistor, Gummel-Poon model as in SPICE3 (without
//! excess phase and the substrate junction):
//! `Qname collector base emitter [substrate] model [area]`.
//!
//! The collector and emitter resistances RC and RE are linear resistors to
//! internal nodes, added by the netlist parser. The base resistance depends
//! on the bias (RBM, IRB), so it is part of the device: with RB > 0 the
//! device has a fourth terminal, the external base, and its base terminal is
//! the internal base node.

use super::dual::Dual;
use super::temp;
use super::{
    depletion_charge, pnjlim, read_params, scatter, vcrit, Eval, ModelCard, ModelType, NoiseSource,
    BOLTZ, GMIN, MAX_TERMINALS, TEMPERATURE_AND_NOISE,
};

#[derive(Debug, Clone, PartialEq)]
pub struct BjtModel {
    /// +1 for NPN, -1 for PNP.
    pub polarity: f64,
    pub is: f64,
    pub bf: f64,
    pub nf: f64,
    pub br: f64,
    pub nr: f64,
    /// Forward / reverse Early voltages (infinite when not given).
    pub vaf: f64,
    pub var: f64,
    /// Forward / reverse high-injection knee currents.
    pub ikf: f64,
    pub ikr: f64,
    pub ise: f64,
    pub ne: f64,
    pub isc: f64,
    pub nc: f64,
    pub tf: f64,
    pub tr: f64,
    pub cje: f64,
    pub vje: f64,
    pub mje: f64,
    pub cjc: f64,
    pub vjc: f64,
    pub mjc: f64,
    pub fc: f64,
    /// Flicker-noise coefficient and exponent (`.noise` only).
    pub kf: f64,
    pub af: f64,
    /// Zero-bias base resistance, minimum base resistance at high current
    /// and the current where it is halfway between them (infinite if not
    /// given). Values per unit area.
    pub rb: f64,
    pub rbm: f64,
    pub irb: f64,
    pub rc: f64,
    pub re: f64,
    /// Fraction of the B-C depletion capacitance at the internal base.
    pub xcjc: f64,
    /// Transit-time bias dependence.
    pub xtf: f64,
    pub vtf: f64,
    pub itf: f64,
    /// Temperature dependence: band gap, IS and beta exponents, the
    /// temperature the card was measured at (K; the circuit's TNOM if not
    /// given), and RC / RE coefficients (applied to the series resistors).
    pub eg: f64,
    pub xti: f64,
    pub xtb: f64,
    pub tnom: Option<f64>,
    pub trc1: f64,
    pub trc2: f64,
    pub tre1: f64,
    pub tre2: f64,
}

impl BjtModel {
    pub fn from_card(card: &ModelCard, warnings: &mut Vec<String>) -> BjtModel {
        let inf = f64::INFINITY;
        let p = read_params(
            card,
            &[
                ("is", 1e-16),
                ("bf", 100.0),
                ("nf", 1.0),
                ("br", 1.0),
                ("nr", 1.0),
                ("vaf", inf),
                ("va", inf),
                ("var", inf),
                ("vb", inf),
                ("ikf", inf),
                ("ik", inf),
                ("ikr", inf),
                ("ise", 0.0),
                ("ne", 1.5),
                ("isc", 0.0),
                ("nc", 2.0),
                ("tf", 0.0),
                ("tr", 0.0),
                ("cje", 0.0),
                ("vje", 0.75),
                ("pe", inf),
                ("mje", 0.33),
                ("me", inf),
                ("cjc", 0.0),
                ("vjc", 0.75),
                ("pc", inf),
                ("mjc", 0.33),
                ("mc", inf),
                ("fc", 0.5),
                ("rb", 0.0),
                ("rbm", f64::NAN),
                ("irb", 0.0),
                ("rc", 0.0),
                ("re", 0.0),
                ("kf", 0.0),
                ("af", 1.0),
                ("xcjc", 1.0),
                ("xtf", 0.0),
                ("vtf", 0.0),
                ("itf", 0.0),
                ("cjs", 0.0),
                ("ccs", 0.0),
                ("ptf", 0.0),
                ("eg", 1.11),
                ("xti", 3.0),
                ("xtb", 0.0),
                ("tnom", f64::NAN),
                ("trc1", 0.0),
                ("trc2", 0.0),
                ("tre1", 0.0),
                ("tre2", 0.0),
            ],
            &[TEMPERATURE_AND_NOISE, &["vjs", "mjs", "pjs", "subs"]].concat(),
            warnings,
        );
        for (k, what) in [
            ("cjs", "substrate capacitance CJS"),
            ("ccs", "substrate capacitance CCS"),
            ("ptf", "excess phase PTF"),
        ] {
            if p[k] != 0.0 {
                warnings.push(format!(
                    "model '{}': {} is not modelled yet and was ignored",
                    card.name, what
                ));
            }
        }
        // SPICE2 aliases.
        let pick = |a: &str, b: &str| if p[b].is_finite() { p[b] } else { p[a] };
        let zero_is_inf = |v: f64| if v == 0.0 { inf } else { v };
        BjtModel {
            polarity: if card.kind == ModelType::Pnp {
                -1.0
            } else {
                1.0
            },
            is: p["is"],
            bf: p["bf"],
            nf: p["nf"],
            br: p["br"],
            nr: p["nr"],
            vaf: zero_is_inf(pick("vaf", "va")),
            var: zero_is_inf(pick("var", "vb")),
            ikf: zero_is_inf(pick("ikf", "ik")),
            ikr: zero_is_inf(p["ikr"]),
            ise: p["ise"],
            ne: p["ne"],
            isc: p["isc"],
            nc: p["nc"],
            tf: p["tf"],
            tr: p["tr"],
            cje: p["cje"],
            vje: pick("vje", "pe"),
            mje: pick("mje", "me"),
            cjc: p["cjc"],
            vjc: pick("vjc", "pc"),
            mjc: pick("mjc", "mc"),
            fc: p["fc"],

            kf: p["kf"],
            af: p["af"],
            rb: p["rb"],
            rbm: if p["rbm"].is_nan() { p["rb"] } else { p["rbm"] },
            irb: zero_is_inf(p["irb"]),
            rc: p["rc"],
            re: p["re"],
            xcjc: p["xcjc"].clamp(0.0, 1.0),
            xtf: p["xtf"],
            vtf: p["vtf"],
            itf: p["itf"],
            eg: p["eg"],
            xti: p["xti"],
            xtb: p["xtb"],
            tnom: Some(p["tnom"])
                .filter(|t| !t.is_nan())
                .map(|t| t + temp::CELSIUS0),
            trc1: p["trc1"],
            trc2: p["trc2"],
            tre1: p["tre1"],
            tre2: p["tre2"],
        }
    }
}

/// A BJT instance. `model` holds the parameters at the device temperature
/// (see [`Bjt::at_temp`]).
#[derive(Debug, Clone, PartialEq)]
pub struct Bjt {
    pub model: BjtModel,
    pub area: f64,
    /// Device temperature (K) and its thermal voltage.
    pub temp: f64,
    pub vt: f64,
}

/// Terminal order: internal collector, base and emitter, then the external
/// base when the model has a base resistance.
const C: usize = 0;
const B: usize = 1;
const E: usize = 2;
const BX: usize = 3;

impl Bjt {
    /// A BJT at 27 C with its card measured at 27 C (unless TNOM says
    /// otherwise).
    pub fn new(model: BjtModel, area: f64) -> Bjt {
        Bjt::nominal(model, area).at_temp(temp::REFTEMP, temp::REFTEMP)
    }

    /// The BJT as its card gives it, before any temperature adjustment:
    /// the input of [`Bjt::at_temp`], not for evaluation.
    pub fn nominal(model: BjtModel, area: f64) -> Bjt {
        Bjt {
            model,
            area,
            temp: temp::REFTEMP,
            vt: temp::vt(temp::REFTEMP),
        }
    }

    /// This BJT (built from its nominal card) at `t` kelvin; `tnom` is the
    /// circuit's nominal temperature, used when the card has no TNOM. Port
    /// of ngspice's `BJTtemp` (TLEV=0, TLEVC=0).
    pub fn at_temp(&self, t: f64, tnom: f64) -> Bjt {
        let nom = &self.model;
        let tnom = nom.tnom.unwrap_or(tnom);
        let mut m = nom.clone();
        let vt = temp::vt(t);
        let ratlog = (t / tnom).ln();
        let factlog = (t / tnom - 1.0) * nom.eg / vt + nom.xti * ratlog;
        m.is = nom.is * factlog.exp();
        let bfactor = (ratlog * nom.xtb).exp();
        m.bf = nom.bf * bfactor;
        m.br = nom.br * bfactor;
        m.ise = nom.ise * (factlog / nom.ne).exp() / bfactor;
        m.isc = nom.isc * (factlog / nom.nc).exp() / bfactor;
        let mje = nom.mje.min(0.999);
        let mjc = nom.mjc.min(0.999);
        (m.vje, m.cje) = temp::junction(nom.vje, nom.cje, mje, t, tnom);
        (m.vjc, m.cjc) = temp::junction(nom.vjc, nom.cjc, mjc, t, tnom);
        Bjt {
            model: m,
            area: self.area,
            temp: t,
            vt,
        }
    }

    /// Collector and base currents (into the device, NPN sense) and the
    /// base-emitter and base-collector charges, as functions of
    /// `(vbe, vbc)`.
    pub fn core(&self, vbe: f64, vbc: f64) -> [Dual<2>; 5] {
        let m = &self.model;
        let a = self.area;
        let vbe = Dual::<2>::var(0, vbe);
        let vbc = Dual::<2>::var(1, vbc);
        let is = m.is * a;
        let cbe = is * ((vbe / (m.nf * self.vt)).exp() - 1.0) + GMIN * vbe;
        let cbc = is * ((vbc / (m.nr * self.vt)).exp() - 1.0) + GMIN * vbc;
        let cben = if m.ise > 0.0 {
            m.ise * a * ((vbe / (m.ne * self.vt)).exp() - 1.0)
        } else {
            Dual::cst(0.0)
        };
        let cbcn = if m.isc > 0.0 {
            m.isc * a * ((vbc / (m.nc * self.vt)).exp() - 1.0)
        } else {
            Dual::cst(0.0)
        };
        let q1 = 1.0 / (1.0 - vbc / m.vaf - vbe / m.var);
        let q2 = cbe / (m.ikf * a) + cbc / (m.ikr * a);
        let qb = if q2.v == 0.0 && q2.d == [0.0; 2] {
            q1
        } else {
            let arg = (1.0 + 4.0 * q2).max(Dual::cst(0.0));
            let sq = if arg.v > 0.0 {
                arg.sqrt()
            } else {
                Dual::cst(1.0)
            };
            q1 * (1.0 + sq) / 2.0
        };
        let ic = (cbe - cbc) / qb - cbc / m.br - cbcn;
        let ib = cbe / m.bf + cben + cbc / m.br + cbcn;
        // Diffusion charge: transit time times the transport current, with
        // the XTF / VTF / ITF bias dependence of the transit time.
        let cbe_t = if m.tf != 0.0 && vbe.v > 0.0 {
            let mut argtf = Dual::cst(0.0);
            if m.xtf != 0.0 {
                argtf = Dual::cst(m.xtf);
                if m.vtf != 0.0 {
                    argtf = argtf * (vbc / (1.44 * m.vtf)).exp();
                }
                if m.itf != 0.0 {
                    let t = cbe / (cbe + m.itf * a);
                    argtf = argtf * t * t;
                }
            }
            cbe * (1.0 + argtf) / qb
        } else {
            cbe
        };
        let qbe = m.tf * cbe_t + depletion_charge(vbe, m.cje * a, m.vje, m.mje, m.fc);
        // Without a base resistance both parts of the B-C depletion
        // capacitance sit between the same nodes.
        let xcjc = if self.has_base_resistance() {
            m.xcjc
        } else {
            1.0
        };
        let qbc = m.tr * cbc + depletion_charge(vbc, xcjc * m.cjc * a, m.vjc, m.mjc, m.fc);
        [ic, ib, qbe, qbc, qb]
    }

    /// Whether the device has the external base terminal [`BX`].
    pub fn has_base_resistance(&self) -> bool {
        self.model.rb > 0.0
    }

    /// Base resistance at normalised base charge `qb` and base current `ib`,
    /// as ngspice computes it (RBM + (RB - RBM) / qb, or the IRB form).
    fn base_resistance(&self, qb: f64, ib: f64) -> f64 {
        let m = &self.model;
        let (rb, rbm) = (m.rb / self.area, m.rbm / self.area);
        let rbpi = rb - rbm;
        if m.irb.is_finite() {
            let arg1 = (ib / (m.irb * self.area)).max(1e-9);
            let arg2 = (-1.0 + (1.0 + 14.59025 * arg1).sqrt()) / 2.4317 / arg1.sqrt();
            let arg1 = arg2.tan();
            rbm + 3.0 * rbpi * (arg1 - arg2) / arg2 / arg1 / arg1
        } else {
            rbm + rbpi / qb
        }
    }

    pub fn eval(&self, v: &[f64; MAX_TERMINALS]) -> Eval {
        let p = self.model.polarity;
        let vbe = p * (v[B] - v[E]);
        let vbc = p * (v[B] - v[C]);
        let [ic, ib, qbe, qbc, qb] = self.core(vbe, vbc);
        let mut e = Eval::default();
        let pairs = [(B, E), (B, C)];
        scatter(ic, C, pairs, p, &mut e.i, &mut e.g);
        scatter(ib, B, pairs, p, &mut e.i, &mut e.g);
        scatter(-(ic + ib), E, pairs, p, &mut e.i, &mut e.g);
        // Charges: qbe sits between base and emitter, qbc between base and
        // collector.
        scatter(qbe + qbc, B, pairs, p, &mut e.q, &mut e.c);
        scatter(-qbe, E, pairs, p, &mut e.q, &mut e.c);
        scatter(-qbc, C, pairs, p, &mut e.q, &mut e.c);
        if self.has_base_resistance() {
            let m = &self.model;
            // The base resistance is linearised at the present bias without
            // the derivatives of its bias dependence, as in ngspice (this
            // only changes the Newton path and the AC model when RBM < RB).
            let gx = 1.0 / self.base_resistance(qb.v, ib.v);
            let i = gx * (v[BX] - v[B]);
            e.i[BX] += i;
            e.i[B] -= i;
            for (t, s) in [(BX, 1.0), (B, -1.0)] {
                e.g[t][BX] += s * gx;
                e.g[t][B] -= s * gx;
            }
            // The rest of the B-C depletion capacitance, (1 - XCJC) * CJC,
            // sits between the external base and the collector.
            let czbx = (1.0 - m.xcjc) * m.cjc * self.area;
            if czbx > 0.0 {
                let vbx = Dual::<1>::var(0, p * (v[BX] - v[C]));
                let q = depletion_charge(vbx, czbx, m.vjc, m.mjc, m.fc);
                for (t, s) in [(BX, 1.0), (C, -1.0)] {
                    e.q[t] += s * p * q.v;
                    e.c[t][BX] += s * q.d[0];
                    e.c[t][C] -= s * q.d[0];
                }
            }
        }
        e
    }

    /// Base-resistance thermal noise, collector and base shot noise and
    /// base flicker noise, as ngspice (RC and RE are separate resistors,
    /// whose thermal noise the analysis adds).
    pub fn noise(&self, v: &[f64; MAX_TERMINALS]) -> Vec<NoiseSource> {
        let p = self.model.polarity;
        let [ic, ib, _, _, qb] = self.core(p * (v[B] - v[E]), p * (v[B] - v[C]));
        let m = &self.model;
        let mut out = Vec::with_capacity(4);
        if self.has_base_resistance() {
            out.push(NoiseSource {
                name: "rb",
                a: BX,
                b: B,
                white: 4.0 * BOLTZ * self.temp / self.base_resistance(qb.v, ib.v),
                flicker: 0.0,
                ef: 1.0,
            });
        }
        out.extend([
            NoiseSource::shot("ic", C, E, ic.v),
            NoiseSource::shot("ib", B, E, ib.v),
            NoiseSource::flicker(B, E, m.kf, m.af, ib.v, 1.0),
        ]);
        out
    }

    pub fn limit(
        &self,
        new: [f64; MAX_TERMINALS],
        old: Option<[f64; MAX_TERMINALS]>,
    ) -> ([f64; MAX_TERMINALS], bool) {
        let m = &self.model;
        let p = m.polarity;
        let is = m.is * self.area;
        let vbe_n = p * (new[B] - new[E]);
        let vbc_n = p * (new[B] - new[C]);
        let (vbe, vbc, limited) = match old {
            None if vbe_n == 0.0 && vbc_n == 0.0 => (vcrit(m.nf * self.vt, is), 0.0, true),
            None => (vbe_n, vbc_n, false),
            Some(o) => {
                let (vbe, l1) = pnjlim(
                    vbe_n,
                    p * (o[B] - o[E]),
                    m.nf * self.vt,
                    vcrit(m.nf * self.vt, is),
                );
                let (vbc, l2) = pnjlim(
                    vbc_n,
                    p * (o[B] - o[C]),
                    m.nr * self.vt,
                    vcrit(m.nr * self.vt, is),
                );
                (vbe, vbc, l1 || l2)
            }
        };
        let mut out = new;
        out[B] = new[E] + p * vbe;
        out[C] = out[B] - p * vbc;
        (out, limited)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn npn(params: &[(&str, f64)]) -> Bjt {
        let card = ModelCard {
            name: "q".into(),
            kind: ModelType::Npn,
            params: params.iter().map(|&(k, v)| (k.to_string(), v)).collect(),
        };
        Bjt::new(BjtModel::from_card(&card, &mut Vec::new()), 1.0)
    }

    #[test]
    fn forward_active_ebers_moll() {
        let q = npn(&[("is", 1e-15), ("bf", 50.0)]);
        let v = [5.0, 0.7, 0.0, 0.0];
        let e = q.eval(&v);
        let vt = crate::devices::VT;
        let ic = 1e-15 * ((0.7 / vt).exp() - 1.0);
        assert!((e.i[C] - ic).abs() < 1e-6 * ic);
        assert!((e.i[B] - ic / 50.0).abs() < 1e-6 * ic);
        assert!((e.i[0] + e.i[1] + e.i[2]).abs() < 1e-15);
        // gm = Ic / VT
        assert!((e.g[C][B] - ic / vt).abs() < 1e-4 * ic / vt);
    }

    #[test]
    fn pnp_mirrors_npn() {
        let n = npn(&[("vaf", 50.0), ("cje", 1e-12), ("tf", 1e-10)]);
        let mut p = n.clone();
        p.model.polarity = -1.0;
        let vn = [3.0, 0.65, 0.0, 0.0];
        let vp = vn.map(|x| -x);
        let (en, ep) = (n.eval(&vn), p.eval(&vp));
        for t in 0..3 {
            assert!((en.i[t] + ep.i[t]).abs() < 1e-18);
            assert!((en.q[t] + ep.q[t]).abs() < 1e-24);
            for u in 0..3 {
                assert!((en.g[t][u] - ep.g[t][u]).abs() < 1e-12);
                assert!((en.c[t][u] - ep.c[t][u]).abs() < 1e-24);
            }
        }
    }
}
