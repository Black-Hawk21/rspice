//! Vertical power MOSFET (ngspice's VDMOS, without self-heating):
//! `Mname drain gate source model [M=] [TEMP=] [DTEMP=] [OFF]` with
//! `.model name VDMOS([PCHAN] ...)`. Port of ngspice 42's `vdmos*.c`
//! (Holger Vogt, Dietmar Warning; BSD licence).
//!
//! The channel is a Shichman-Hodges square law with mobility reduction
//! THETA, a logarithmic weak-inversion knee (KSUBTHRES, SUBSHIFT), triode
//! conductance multiplier MTRIODE, the gate-drain capacitance that falls
//! from CGDMAX to CGDMIN with gate-drain voltage, a constant CGS, and a
//! drain resistance RD that rises with drain voltage when RQ and VQ are
//! given (quasi saturation). The parser adds RG, RS, RDS and the body
//! diode (a [`Diode`](super::diode::Diode) with RB) around it.
//!
//! Terminals: 0 internal drain, 1 internal gate, 2 internal source,
//! 3 drain, 4 source.

use super::dual::Dual;
use super::mosfet::{fetlim, limvds};
use super::temp;
use super::{
    cap_between, read_params, scatter, Eval, Mat, ModelCard, ModelType, NoiseSource, BOLTZ, GMIN,
    MAX_TERMINALS, TEMPERATURE_AND_NOISE,
};

const D: usize = 0;
const G: usize = 1;
const S: usize = 2;
const DX: usize = 3;
const SX: usize = 4;

/// Oxide capacitance per area ngspice assumes for the flicker noise
/// (TOX = 100 nm).
const COX: f64 = 3.9 * 8.854_214_871e-12 / 1e-7;

#[derive(Debug, Clone, PartialEq)]
pub struct VdmosModel {
    /// +1 for n-channel, -1 for p-channel (`PCHAN`).
    pub polarity: f64,
    pub vto: f64,
    pub kp: f64,
    pub phi: f64,
    pub lambda: f64,
    pub theta: f64,
    pub rd: f64,
    pub rs: f64,
    pub rg: f64,
    /// Drain-source shunt resistance, if given (else 1e-15 S).
    pub rds: Option<f64>,
    /// Quasi saturation: RQ and VQ (both needed).
    pub rq: f64,
    pub vq: f64,
    pub qs: bool,
    pub mtriode: f64,
    pub subshift: f64,
    pub ksubthres: f64,
    /// Temperature: VTO coefficient, KP exponent, RD exponents (TEXP0 if
    /// given, else TRD1 / TRD2), RQ exponent, KSUBTHRES coefficients, RG,
    /// RS and RB coefficients.
    pub tcvth: f64,
    pub mu: f64,
    pub texp0: Option<f64>,
    pub texp1: f64,
    pub trd1: f64,
    pub trd2: f64,
    pub trg1: f64,
    pub trg2: f64,
    pub trs1: f64,
    pub trs2: f64,
    pub trb1: f64,
    pub trb2: f64,
    pub tksubthres1: f64,
    pub tksubthres2: f64,
    /// Gate capacitances.
    pub cgdmin: f64,
    pub cgdmax: f64,
    pub a: f64,
    pub cgs: f64,
    /// Body diode.
    pub is: f64,
    pub n: f64,
    pub rb: f64,
    pub tt: f64,
    pub cjo: f64,
    pub vj: f64,
    pub mj: f64,
    pub fc: f64,
    pub bv: Option<f64>,
    pub ibv: f64,
    pub nbv: f64,
    pub eg: f64,
    pub xti: f64,
    pub kf: f64,
    pub af: f64,
    pub tnom: Option<f64>,
}

impl VdmosModel {
    pub fn from_card(card: &ModelCard, warnings: &mut Vec<String>) -> VdmosModel {
        let pchan = card.params.iter().any(|(k, v)| k == "pchan" && *v != 0.0);
        let ty = if pchan { -1.0 } else { 1.0 };
        let p = read_params(
            card,
            &[
                ("pchan", 0.0),
                ("nchan", 0.0),
                // Data-sheet entries ngspice ignores.
                ("ron", 0.0),
                ("vds", 0.0),
                ("qg", 0.0),
                ("vto", 3.0 * ty),
                ("vth0", f64::NAN),
                ("kp", 25.0 + 10.0 * ty),
                ("phi", 0.6),
                ("lambda", 0.0),
                ("theta", 0.0),
                ("rd", 0.0),
                ("rs", 0.0),
                ("rg", 0.0),
                ("rds", f64::NAN),
                ("rq", f64::NAN),
                ("vq", f64::NAN),
                ("mtriode", 1.0),
                ("subshift", 0.0),
                ("ksubthres", 0.1),
                ("tcvth", 0.0),
                ("vtotc", f64::NAN),
                ("mu", -1.5),
                ("bex", f64::NAN),
                ("texp0", f64::NAN),
                ("texp1", 0.3),
                ("trd1", 0.0),
                ("trd2", 0.0),
                ("trg1", 0.0),
                ("trg2", 0.0),
                ("trs1", 0.0),
                ("trs2", 0.0),
                ("trb1", 0.0),
                ("trb2", 0.0),
                ("tksubthres1", 0.0),
                ("tksubthres2", 0.0),
                ("cgdmin", 2e-11),
                ("cgdmax", 2e-9),
                ("a", 1.0),
                ("cgs", 1.4e-9),
                ("is", 1e-14),
                ("n", 1.0),
                ("rb", 0.0),
                ("tt", 0.0),
                ("cjo", 5e-10),
                ("vj", 0.8),
                ("m", 0.5),
                ("fc", 0.5),
                ("bv", f64::NAN),
                ("ibv", 1e-10),
                ("nbv", 1.0),
                ("eg", 1.11),
                ("xti", 3.0),
                ("kf", 0.0),
                ("af", 1.0),
                ("tnom", f64::NAN),
                // Safe operating area limits (warnings only in ngspice).
                ("vgs_max", 0.0),
                ("vgd_max", 0.0),
                ("vds_max", 0.0),
                ("vgsr_max", 0.0),
                ("vgdr_max", 0.0),
                ("pd_max", 0.0),
                ("id_max", 0.0),
                ("idr_max", 0.0),
                ("te_max", 0.0),
                ("rth_ext", 0.0),
                ("derating", 0.0),
            ],
            TEMPERATURE_AND_NOISE,
            warnings,
        );
        let some = |v: f64| Some(v).filter(|v| !v.is_nan());
        for k in ["rthjc", "rthca", "cthj"] {
            if card.params.iter().any(|(n, _)| n == k) {
                let w = format!(
                    "model '{}': VDMOS self-heating ({}) is not supported; ignored",
                    card.name, k
                );
                if !warnings.contains(&w) {
                    warnings.push(w);
                }
            }
        }
        let (rq, vq) = (some(p["rq"]), some(p["vq"]));
        VdmosModel {
            polarity: ty,
            vto: some(p["vth0"]).unwrap_or(p["vto"]),
            kp: p["kp"],
            phi: p["phi"],
            lambda: p["lambda"],
            theta: p["theta"],
            rd: p["rd"],
            rs: p["rs"],
            rg: p["rg"],
            rds: some(p["rds"]),
            rq: rq.unwrap_or(0.0),
            vq: vq.unwrap_or(0.0),
            qs: rq.is_some() && vq.is_some(),
            mtriode: p["mtriode"],
            subshift: p["subshift"],
            ksubthres: p["ksubthres"],
            tcvth: some(p["vtotc"]).unwrap_or(p["tcvth"]),
            mu: some(p["bex"]).unwrap_or(p["mu"]),
            texp0: some(p["texp0"]),
            texp1: p["texp1"],
            trd1: p["trd1"],
            trd2: p["trd2"],
            trg1: p["trg1"],
            trg2: p["trg2"],
            trs1: p["trs1"],
            trs2: p["trs2"],
            trb1: p["trb1"],
            trb2: p["trb2"],
            tksubthres1: p["tksubthres1"],
            tksubthres2: p["tksubthres2"],
            cgdmin: p["cgdmin"],
            cgdmax: p["cgdmax"],
            a: p["a"],
            cgs: p["cgs"],
            is: p["is"].max(1e-28),
            n: p["n"],
            rb: p["rb"],
            tt: p["tt"],
            cjo: p["cjo"],
            vj: p["vj"],
            mj: p["m"],
            fc: p["fc"].min(0.95),
            bv: some(p["bv"]).map(f64::abs),
            ibv: p["ibv"],
            nbv: p["nbv"],
            eg: p["eg"].max(0.1),
            xti: p["xti"],
            kf: p["kf"],
            af: p["af"],
            tnom: some(p["tnom"]).map(|t| t + temp::CELSIUS0),
        }
    }

    /// Every parameter with its value, TNOM (K) and those that only count
    /// when given left out if they are not.
    pub fn values(&self) -> Vec<(&'static str, f64)> {
        let mut v = vec![
            ("vto", self.vto),
            ("kp", self.kp),
            ("phi", self.phi),
            ("lambda", self.lambda),
            ("theta", self.theta),
            ("rd", self.rd),
            ("rs", self.rs),
            ("rg", self.rg),
            ("mtriode", self.mtriode),
            ("subshift", self.subshift),
            ("ksubthres", self.ksubthres),
            ("tcvth", self.tcvth),
            ("mu", self.mu),
            ("texp1", self.texp1),
            ("trd1", self.trd1),
            ("trd2", self.trd2),
            ("trg1", self.trg1),
            ("trg2", self.trg2),
            ("trs1", self.trs1),
            ("trs2", self.trs2),
            ("trb1", self.trb1),
            ("trb2", self.trb2),
            ("tksubthres1", self.tksubthres1),
            ("tksubthres2", self.tksubthres2),
            ("cgdmin", self.cgdmin),
            ("cgdmax", self.cgdmax),
            ("a", self.a),
            ("cgs", self.cgs),
            ("is", self.is),
            ("n", self.n),
            ("rb", self.rb),
            ("tt", self.tt),
            ("cjo", self.cjo),
            ("vj", self.vj),
            ("m", self.mj),
            ("fc", self.fc),
            ("ibv", self.ibv),
            ("nbv", self.nbv),
            ("eg", self.eg),
            ("xti", self.xti),
            ("kf", self.kf),
            ("af", self.af),
        ];
        // RQ and VQ only act together.
        if self.qs {
            v.extend([("rq", self.rq), ("vq", self.vq)]);
        }
        let given = [
            ("rds", self.rds),
            ("texp0", self.texp0),
            ("bv", self.bv),
            ("tnom", self.tnom),
        ];
        v.extend(given.into_iter().filter_map(|(k, x)| Some((k, x?))));
        v
    }

    /// The body diode's card: a diode from source (anode, through RB) to
    /// drain with the VDMOS junction parameters.
    pub fn body_diode_card(&self, name: &str) -> ModelCard {
        let mut params = vec![
            ("is".to_string(), self.is),
            ("n".to_string(), self.n),
            ("tt".to_string(), self.tt),
            ("cjo".to_string(), self.cjo),
            ("vj".to_string(), self.vj),
            ("m".to_string(), self.mj),
            ("fc".to_string(), self.fc),
            ("ibv".to_string(), self.ibv),
            ("nbv".to_string(), self.nbv),
            ("eg".to_string(), self.eg),
            ("xti".to_string(), self.xti),
        ];
        if let Some(bv) = self.bv {
            params.push(("bv".to_string(), bv));
        }
        if let Some(t) = self.tnom {
            params.push(("tnom".to_string(), t - temp::CELSIUS0));
        }
        ModelCard {
            name: format!("{}#body", name),
            kind: ModelType::D,
            params,
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct Vdmos {
    pub model: VdmosModel,
    /// Parallel multiplier `M=`.
    pub m: f64,
    /// Device temperature (K) and the values at it: transconductance
    /// (times M), threshold, weak-inversion slope, drain resistance and
    /// quasi-saturation resistance (divided by M).
    pub temp: f64,
    pub beta: f64,
    pub vth: f64,
    pub ksub: f64,
    pub rd: f64,
    pub rq: f64,
}

/// Put back the external drain and source, whose voltage the resistance of
/// the quasi-saturation model follows: ngspice does not extrapolate it.
pub fn keep_unpredicted(v: &mut [f64; MAX_TERMINALS], present: &[f64; MAX_TERMINALS]) {
    v[DX] = present[DX];
    v[SX] = present[SX];
}

impl Vdmos {
    /// The device as its card gives it: the input of [`Vdmos::at_temp`].
    pub fn nominal(model: VdmosModel, m: f64) -> Vdmos {
        Vdmos {
            model,
            m,
            temp: temp::REFTEMP,
            beta: 0.0,
            vth: 0.0,
            ksub: 0.0,
            rd: 0.0,
            rq: 0.0,
        }
    }

    /// Port of `VDMOStempUpdate` (the MOSFET part).
    pub fn at_temp(&self, t: f64, tnom: f64) -> Vdmos {
        let md = &self.model;
        let tnom = md.tnom.unwrap_or(tnom);
        let dt = t - tnom;
        let ratio = t / tnom;
        let rd = match md.texp0 {
            Some(e) => md.rd / self.m * ratio.powf(e),
            None => md.rd / self.m * (1.0 + md.trd1 * dt + md.trd2 * dt * dt),
        };
        Vdmos {
            temp: t,
            beta: md.kp * self.m * ratio.powf(md.mu),
            vth: md.vto - md.polarity * md.tcvth * dt,
            ksub: md.ksubthres * (1.0 + md.tksubthres1 * dt + md.tksubthres2 * dt * dt),
            rd,
            rq: if md.qs {
                md.rq / self.m * ratio.powf(md.texp1)
            } else {
                0.0
            },
            ..self.clone()
        }
    }

    /// Threshold in the internal (n-channel) frame.
    fn von(&self) -> f64 {
        self.vth * self.model.polarity
    }

    /// Channel current from internal drain to internal source in the
    /// internal frame, as `VDMOSload` computes it (THETA and LAMBDA see
    /// the raw `vgs` and `vds` also in reverse mode). Variables (vgs, vds).
    pub fn channel(&self, vgs: Dual<2>, vds: Dual<2>) -> Dual<2> {
        let md = &self.model;
        let normal = vds.v >= 0.0;
        let mode = if normal { 1.0 } else { -1.0 };
        let vg = if normal { vgs } else { vgs - vds };
        let slope = self.ksub;
        let x = (vg - self.von() - md.subshift) / slope;
        // slope * ln(1 + exp(x)), without overflow.
        let soft = if x.v > 30.0 {
            x + (1.0 + (-x).exp()).ln()
        } else {
            (1.0 + x.exp()).ln()
        };
        let vgst = slope * soft;
        let vdss = vds * (md.mtriode * mode);
        let betap = self.beta * (1.0 + md.lambda * vds) / (1.0 + md.theta * vgs);
        let cd = if vgst.v <= vdss.v {
            0.5 * betap * vgst * vgst
        } else {
            betap * vdss * (vgst - 0.5 * vdss)
        };
        if normal {
            return cd;
        }
        // In reverse mode ngspice's gm and gds leave out that LAMBDA and THETA
        // see the raw voltages: `cd` is taken to depend on `vgd` through gm
        // and on `-vds` through gds. That is slightly inexact, but it decides
        // the path of the Newton iteration.
        let (t0, t1) = (1.0 + md.lambda * vds.v, 1.0 + md.theta * vgs.v);
        let beta = self.beta * t0 / t1;
        let dbeta_g = -self.beta * md.theta * t0 / (t1 * t1);
        let dbeta_d = self.beta * md.lambda / t1;
        let (v, s) = (vgst.v, vdss.v);
        let dv = 1.0 / (1.0 + (-x.v).exp());
        let (gm, gds) = if v <= s {
            (beta * v * dv + 0.5 * dbeta_g * v * v, 0.5 * dbeta_d * v * v)
        } else {
            let a = v - 0.5 * s;
            (
                beta * s * dv + s * dbeta_g * a,
                s * dbeta_d * a + beta * md.mtriode * a - 0.5 * s * beta * md.mtriode,
            )
        };
        Dual {
            v: -cd.v,
            d: [-gm, gds + gm],
        }
    }

    /// Drain conductance at the external drain-source voltage `vdsn`
    /// (internal frame) in mode `normal`.
    fn drain_conductance(&self, vdsn: f64, normal: bool) -> f64 {
        let md = &self.model;
        if md.qs && normal {
            let rd = self.rd + self.rq * (vdsn / (vdsn + md.vq.abs()));
            if rd > 0.0 {
                return 1.0 / rd + GMIN;
            }
            return 1.0 / self.rd;
        }
        if self.rd > 0.0 {
            1.0 / self.rd
        } else {
            0.0
        }
    }

    /// The part of the conductance matrix that [`Vdmos::eval`] leaves out,
    /// as ngspice: how the quasi-saturation drain resistance changes with
    /// the external drain-source voltage. `.sens` adds it, since its
    /// results are only as exact as the Jacobian.
    pub fn quasi_saturation_slope(&self, v: &[f64; MAX_TERMINALS]) -> Mat {
        let mut g = Mat::default();
        let md = &self.model;
        let p = md.polarity;
        let vdsn = p * (v[DX] - v[SX]);
        if !md.qs || p * (v[D] - v[S]) < 0.0 {
            return g;
        }
        let vq = md.vq.abs();
        let rd = self.rd + self.rq * (vdsn / (vdsn + vq));
        if rd > 0.0 {
            let drd = self.rq * vq / ((vdsn + vq) * (vdsn + vq));
            let slope = -drd / (rd * rd) * p * (v[DX] - v[D]);
            for (t, s) in [(DX, slope), (D, -slope)] {
                g[t][DX] += s;
                g[t][SX] -= s;
            }
        }
        g
    }

    /// Gate-drain capacitance at `vgd` (`DevCapVDMOS`, full value).
    fn cgd(&self, vgd: f64) -> f64 {
        let md = &self.model;
        let s = (md.cgdmax - md.cgdmin) / (1.0 + std::f64::consts::FRAC_PI_2);
        let y = md.cgdmax - s;
        if vgd > 0.0 {
            s * (md.a * vgd).tanh() + y
        } else {
            s * (md.a * vgd).atan() + y
        }
    }

    pub fn eval(&self, v: &[f64; MAX_TERMINALS]) -> Eval {
        let md = &self.model;
        let p = md.polarity;
        let vgs = Dual::<2>::var(0, p * (v[G] - v[S]));
        let vds = Dual::<2>::var(1, p * (v[D] - v[S]));
        let id = self.channel(vgs, vds);
        let mut e = Eval::default();
        let pairs = [(G, S), (D, S)];
        scatter(id, D, pairs, p, &mut e.i, &mut e.g);
        scatter(-id, S, pairs, p, &mut e.i, &mut e.g);
        // Drain resistance; with quasi saturation its value follows the
        // external drain-source voltage, which ngspice does not
        // differentiate (nor does this).
        let gd = self.drain_conductance(p * (v[DX] - v[SX]), vds.v >= 0.0);
        if gd != 0.0 {
            let i = gd * (v[DX] - v[D]);
            e.i[DX] += i;
            e.i[D] -= i;
            cap_between(&mut e.g, DX, D, gd);
        }
        // Gate capacitances, integrated as ngspice's Meyer-style ones.
        cap_between(&mut e.meyer, G, S, md.cgs);
        cap_between(&mut e.meyer, G, D, self.cgd(vgs.v - vds.v));
        e
    }

    /// Thermal noise of RD and of the channel (`4kT 2/3 |gm|`), and
    /// flicker noise `KF |Id|^AF / (f M Cox^2)` with Cox for TOX = 100 nm.
    pub fn noise(&self, v: &[f64; MAX_TERMINALS]) -> Vec<NoiseSource> {
        let md = &self.model;
        let p = md.polarity;
        let vgs = Dual::<2>::var(0, p * (v[G] - v[S]));
        let vds = Dual::<2>::var(1, p * (v[D] - v[S]));
        let id = self.channel(vgs, vds);
        // ngspice's gm is the derivative along the gate voltage of the
        // present mode.
        let gm = if vds.v >= 0.0 { id.d[0] } else { -(id.d[0]) };
        let kt4 = 4.0 * BOLTZ * self.temp;
        let gd = self.drain_conductance(p * (v[DX] - v[SX]), vds.v >= 0.0);
        vec![
            NoiseSource {
                name: "rd",
                a: D,
                b: DX,
                white: kt4 * gd,
                flicker: 0.0,
                ef: 1.0,
            },
            NoiseSource {
                name: "id",
                a: D,
                b: S,
                white: kt4 * 2.0 / 3.0 * gm.abs(),
                flicker: 0.0,
                ef: 1.0,
            },
            NoiseSource::flicker(D, S, md.kf, md.af, id.v, self.m * COX * COX),
        ]
    }

    pub fn limit(
        &self,
        new: [f64; MAX_TERMINALS],
        old: Option<[f64; MAX_TERMINALS]>,
    ) -> ([f64; MAX_TERMINALS], bool) {
        let p = self.model.polarity;
        let internal = |v: [f64; MAX_TERMINALS]| (p * (v[G] - v[S]), p * (v[D] - v[S]));
        let (mut vgs, mut vds) = internal(new);
        let mut limited = false;
        match old {
            None => {
                if vgs == 0.0 && vds == 0.0 {
                    // ngspice starts at type * VTO + 0.1 (the card's VTO).
                    vgs = p * self.model.vto + 0.1;
                    limited = true;
                }
            }
            Some(o) => {
                let (gs_o, ds_o) = internal(o);
                let von = self.von();
                if ds_o >= 0.0 {
                    let vgd = vgs - vds;
                    vgs = fetlim(vgs, gs_o, von);
                    vds = limvds(vgs - vgd, ds_o);
                } else {
                    let vgd = fetlim(vgs - vds, gs_o - ds_o, von);
                    vds = -limvds(-(vgs - vgd), -ds_o);
                    vgs = vgd + vds;
                }
                let (n_gs, n_ds) = internal(new);
                if vgs == n_gs && vds == n_ds {
                    return (new, false);
                }
            }
        }
        let mut out = new;
        out[G] = new[S] + p * vgs;
        out[D] = new[S] + p * vds;
        (out, limited)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn card(params: &[(&str, f64)]) -> ModelCard {
        ModelCard {
            name: "v".into(),
            kind: ModelType::Vdmos,
            params: params.iter().map(|&(k, v)| (k.to_string(), v)).collect(),
        }
    }

    #[test]
    fn square_law_above_threshold() {
        let mut w = Vec::new();
        let m = VdmosModel::from_card(&card(&[("vto", 2.0), ("kp", 10.0)]), &mut w);
        let d = Vdmos::nominal(m, 1.0).at_temp(temp::REFTEMP, temp::REFTEMP);
        // Saturation at vgs = 4: 0.5 kp (2)^2 (the weak-inversion knee is
        // negligible 20 slopes above threshold).
        let i = d.channel(Dual::var(0, 4.0), Dual::var(1, 10.0)).v;
        assert!((i - 20.0).abs() < 1e-6, "{i}");
        // Reverse mode mirrors (no LAMBDA, THETA).
        let r = d.channel(Dual::var(0, 4.0 - 10.0), Dual::var(1, -10.0)).v;
        assert!((r + 20.0).abs() < 1e-6, "{r}");
    }
}
