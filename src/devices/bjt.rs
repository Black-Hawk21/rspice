//! Bipolar junction transistor, Gummel-Poon model as in ngspice 42 (with
//! the substrate junction and excess phase PTF):
//! `Qname collector base emitter [substrate] model [area] [areab=] [areac=]
//! [m=]`.
//! The substrate junction sits between the substrate (ground when not
//! given) and the internal collector (`SUBS=1`, vertical, the NPN default)
//! or the internal base (`SUBS=-1`, lateral, the PNP default).
//!
//! The collector and emitter resistances RC and RE are linear resistors to
//! internal nodes, added by the netlist parser. The base resistance depends
//! on the bias (RBM, IRB), so it is part of the device: with RB > 0 the
//! device has a fourth terminal, the external base, and its base terminal is
//! the internal base node.
//!
//! With PTF the forward transport current lags the base-emitter voltage by
//! `PTF (in radians) * TF` (see [`Bjt::excess_delay`]): in transients it
//! passes through Weil's second-order filter, in the small-signal analyses
//! its transconductance is multiplied by `exp(-jw delay)`.

use super::dual::Dual;
use super::temp;
use super::{
    depletion_charge, pnjlim, read_params, scatter, vcrit, DelayedGm, Eval, ModelCard, ModelType,
    NoiseSource, BOLTZ, GMIN, MAX_TERMINALS, TEMPERATURE_AND_NOISE,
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
    /// Excess phase at `f = 1 / (2 pi TF)`, in degrees.
    pub ptf: f64,
    /// Substrate junction: saturation current ISS, emission coefficient
    /// NS, capacitance CJS, potential VJS, grading MJS and geometry SUBS
    /// (+1 vertical, -1 lateral).
    pub iss: f64,
    pub ns: f64,
    pub cjs: f64,
    pub vjs: f64,
    pub mjs: f64,
    pub subs: f64,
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
                ("cjs", f64::NAN),
                ("ccs", 0.0),
                ("csub", f64::NAN),
                ("iss", 0.0),
                ("ns", 1.0),
                ("vjs", f64::NAN),
                ("pjs", f64::NAN),
                ("ps", 0.75),
                ("mjs", f64::NAN),
                ("ms", 0.0),
                ("subs", 0.0),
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
            TEMPERATURE_AND_NOISE,
            warnings,
        );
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
            ptf: p["ptf"],
            eg: p["eg"],
            xti: p["xti"],
            xtb: p["xtb"],
            tnom: Some(p["tnom"])
                .filter(|t| !t.is_nan())
                .map(|t| t + temp::CELSIUS0),
            iss: p["iss"],
            ns: p["ns"],
            cjs: [p["cjs"], p["csub"]]
                .into_iter()
                .find(|v| !v.is_nan())
                .unwrap_or(p["ccs"]),
            vjs: [p["vjs"], p["pjs"]]
                .into_iter()
                .find(|v| !v.is_nan())
                .unwrap_or(p["ps"]),
            mjs: if p["mjs"].is_nan() { p["ms"] } else { p["mjs"] },
            subs: match p["subs"] {
                s if s == 1.0 || s == -1.0 => s,
                // ngspice: vertical for NPN, lateral for PNP.
                _ if card.kind == ModelType::Pnp => -1.0,
                _ => 1.0,
            },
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
    /// Base and collector area factors (`AREAB=`, `AREAC=`; default AREA).
    pub areab: f64,
    pub areac: f64,
    /// Parallel multiplier `M=`: `m` identical devices side by side, which
    /// scales every current, charge and conductance.
    pub m: f64,
    /// Device temperature (K) and its thermal voltage.
    pub temp: f64,
    pub vt: f64,
    /// Junction GMIN (`.options gmin=`), across the base-emitter and
    /// base-collector junctions as part of ngspice's non-ideal base
    /// currents, and across the substrate junction.
    pub gmin: f64,
}

/// Terminal order: internal collector, base and emitter, the external base
/// (the same node as the base without a base resistance) and the
/// substrate.
const C: usize = 0;
const B: usize = 1;
const E: usize = 2;
const BX: usize = 3;
const SUB: usize = 4;
/// Extra unknown of [`Bjt::delayed_conductances`].
pub const VBE_DELAYED: usize = 5;

/// One transient step as the excess-phase filter sees it.
#[derive(Debug, Clone, Copy)]
pub struct ExcessStep {
    /// Step length, and its ratio to the last accepted step.
    pub h: f64,
    pub ratio: f64,
    /// The delayed current at the last two accepted points, newest first.
    pub past: [f64; 2],
}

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
            areab: area,
            areac: area,
            m: 1.0,
            temp: temp::REFTEMP,
            vt: temp::vt(temp::REFTEMP),
            gmin: GMIN,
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
        (m.vjs, m.cjs) = temp::junction(nom.vjs, nom.cjs, nom.mjs.min(0.999), t, tnom);
        m.iss = nom.iss * factlog.exp();
        Bjt {
            model: m,
            area: self.area,
            areab: self.areab,
            areac: self.areac,
            m: self.m,
            temp: t,
            vt,
            gmin: self.gmin,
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
        let cbe = is * ((vbe / (m.nf * self.vt)).exp() - 1.0);
        // ngspice 42 scales the B-C saturation current by AREA and then
        // again by AREAB (vertical) or AREAC (lateral).
        let cbc = is * self.bc_area() * ((vbc / (m.nr * self.vt)).exp() - 1.0);
        // As in ngspice, GMIN sits on the non-ideal base currents.
        let cben = if m.ise > 0.0 {
            m.ise * a * ((vbe / (m.ne * self.vt)).exp() - 1.0)
        } else {
            Dual::cst(0.0)
        } + self.gmin * vbe;
        let cbcn = if m.isc > 0.0 {
            m.isc * self.bc_area() * ((vbc / (m.nc * self.vt)).exp() - 1.0)
        } else {
            Dual::cst(0.0)
        } + self.gmin * vbc;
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
        let qbc =
            m.tr * cbc + depletion_charge(vbc, xcjc * m.cjc * self.bc_area(), m.vjc, m.mjc, m.fc);
        [ic, ib, qbe, qbc, qb]
    }

    /// Delay of the forward transport current, PTF (in radians) times TF;
    /// zero without excess phase.
    pub fn excess_delay(&self) -> f64 {
        self.model.ptf.to_radians() * self.model.tf
    }

    /// Forward transport current `Icf / qb` of one device (NPN sense), the
    /// part of the collector current that excess phase delays, as a
    /// function of `(vbe, vbc)`. `vbe_d` is the base-emitter voltage that
    /// drives `Icf`; its derivative is returned separately (`vbe_d` is
    /// `vbe` itself except in `.disto`, where it lags).
    fn forward_transport(&self, vbe: f64, vbc: f64, vbe_d: f64) -> (Dual<2>, f64) {
        let m = &self.model;
        let nvt = m.nf * self.vt;
        let cbe = Dual::<1>::var(0, vbe_d);
        let cbe = m.is * self.area * ((cbe / nvt).exp() - 1.0);
        let [.., qb] = self.core(vbe, vbc);
        (cbe.v / qb, cbe.d[0] / qb.v)
    }

    /// [`Bjt::forward_transport`] at terminal voltages `v`, with its full
    /// derivatives.
    fn forward_transport_at(&self, v: &[f64; MAX_TERMINALS]) -> Dual<2> {
        let p = self.model.polarity;
        let vbe = p * (v[B] - v[E]);
        let (mut f, gbe) = self.forward_transport(vbe, p * (v[B] - v[C]), vbe);
        f.d[0] += gbe;
        f
    }

    /// The state of the excess-phase filter at the start of a transient:
    /// the forward transport current at terminal voltages `v`.
    pub fn excess_start(&self, v: &[f64; MAX_TERMINALS]) -> f64 {
        self.forward_transport_at(v).v
    }

    /// The delayed forward transport current at the end of a step:
    /// Weil's approximation of the excess phase, a second-order Bessel
    /// filter integrated with backward Euler whatever the step's own
    /// formula, as `bjtload.c` does.
    pub fn excess_filter(&self, v: &[f64; MAX_TERMINALS], step: &ExcessStep) -> Dual<2> {
        let r = step.h / self.excess_delay();
        let (a1, a2) = (3.0 * r * r, 3.0 * r);
        let denom = 1.0 + a1 + a2;
        let [last, before] = step.past;
        let history = (last * (1.0 + step.ratio + a2) - before * step.ratio) / denom;
        self.forward_transport_at(v) * (a1 / denom) + history
    }

    /// Replace the forward transport current in `e` (this device evaluated
    /// at `v`) by the delayed one.
    pub fn delay_transport(&self, e: &mut Eval, v: &[f64; MAX_TERMINALS], step: &ExcessStep) {
        let change = (self.excess_filter(v, step) - self.forward_transport_at(v)) * self.m;
        let (p, pairs) = (self.model.polarity, [(B, E), (B, C)]);
        scatter(change, C, pairs, p, &mut e.i, &mut e.g);
        scatter(-change, E, pairs, p, &mut e.i, &mut e.g);
    }

    /// The transconductance excess phase delays in the small-signal model
    /// at `v`: that of the whole transport current, as in `bjtacld.c`.
    pub fn delayed_gm(&self, v: &[f64; MAX_TERMINALS]) -> Option<DelayedGm> {
        let delay = self.excess_delay();
        if delay == 0.0 {
            return None;
        }
        let p = self.model.polarity;
        let [ic, ..] = self.core(p * (v[B] - v[E]), p * (v[B] - v[C]));
        Some(DelayedGm {
            out: (C, E),
            ctl: (B, E),
            // The rest of the collector current does not depend on VBE.
            gm: ic.d[0] * self.m,
            delay,
        })
    }

    /// Conductance matrix for `.disto` with excess phase: terminal
    /// [`VBE_DELAYED`] holds the delayed base-emitter voltage (external
    /// polarity), which drives the forward transport current.
    pub fn delayed_conductances(&self, e: &mut Eval, v: &[f64; MAX_TERMINALS]) {
        let p = self.model.polarity;
        let (vbe, vbc) = (p * (v[B] - v[E]), p * (v[B] - v[C]));
        let (f, gbe_d) = self.forward_transport(vbe, vbc, p * v[VBE_DELAYED]);
        let change = (f - self.forward_transport_at(v)) * self.m;
        for (t, s) in [(C, 1.0), (E, -1.0)] {
            scatter(s * change, t, [(B, E), (B, C)], p, &mut e.i, &mut e.g);
            e.g[t][VBE_DELAYED] += s * gbe_d * self.m;
        }
    }

    /// Area factor of the base-collector junction: AREAB for a vertical
    /// device, AREAC for a lateral one.
    fn bc_area(&self) -> f64 {
        if self.model.subs > 0.0 {
            self.areab
        } else {
            self.areac
        }
    }

    /// The terminal the substrate junction connects to (internal collector
    /// or base) and its area factor.
    fn substrate_side(&self) -> (usize, f64) {
        if self.model.subs > 0.0 {
            (C, self.areac)
        } else {
            (B, self.areab)
        }
    }

    /// Substrate diode current and charge as functions of
    /// `vsub = type * subs * (v(substrate) - v(con))` (`bjtload.c`).
    fn substrate(&self, vsub: Dual<1>) -> (Dual<1>, Dual<1>) {
        let m = &self.model;
        let (_, area) = self.substrate_side();
        let vts = self.vt * m.ns;
        let isub = m.iss * self.area;
        let mut i = self.gmin * vsub;
        if isub > 0.0 {
            i = i + if vsub.v <= -3.0 * vts {
                let arg = 3.0 * vts / (vsub * std::f64::consts::E);
                -isub * (1.0 + arg * arg * arg)
            } else {
                isub * ((vsub / vts).exp() - 1.0)
            };
        }
        let czsub = m.cjs * area;
        let (ps, xms) = (m.vjs, m.mjs);
        let q = if czsub == 0.0 {
            Dual::cst(0.0)
        } else if vsub.v < 0.0 {
            let arg = 1.0 - vsub / ps;
            ps * czsub * (1.0 - arg * arg.powf(-xms)) / (1.0 - xms)
        } else {
            vsub * czsub * (1.0 + xms * vsub / (2.0 * ps))
        };
        (i, q)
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
        e.qlte[0] = p * qbe.v;
        e.qlte[1] = p * qbc.v;
        // Substrate junction, from the substrate to the collector or base.
        let (con, _) = self.substrate_side();
        let ts = p * self.model.subs;
        let vsub = Dual::<1>::var(0, ts * (v[SUB] - v[con]));
        let (isub, qsub) = self.substrate(vsub);
        for (t, s) in [(SUB, 1.0), (con, -1.0)] {
            e.i[t] += s * ts * isub.v;
            e.g[t][SUB] += s * isub.d[0];
            e.g[t][con] -= s * isub.d[0];
            e.q[t] += s * ts * qsub.v;
            e.c[t][SUB] += s * qsub.d[0];
            e.c[t][con] -= s * qsub.d[0];
        }
        e.qlte[2] = ts * qsub.v;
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
        // ngspice applies M where the device is loaded into the matrix, so
        // the junction charges it checks for truncation error (`qlte`) are
        // those of one device.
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
        // M devices in parallel: uncorrelated sources, so powers add.
        for s in &mut out {
            s.white *= self.m;
            s.flicker *= self.m;
        }
        out
    }

    /// ngspice's junction limiting (`bjtload.c`): `pnjlim` on VBE and VBC
    /// with the thermal voltage and `vcrit` of the saturation current, and
    /// on the substrate junction.
    pub fn limit(
        &self,
        new: [f64; MAX_TERMINALS],
        old: Option<[f64; MAX_TERMINALS]>,
    ) -> ([f64; MAX_TERMINALS], bool) {
        let m = &self.model;
        let p = m.polarity;
        let vt = self.vt;
        let vcrit_be = vcrit(vt, m.is * self.area);
        let (con, _) = self.substrate_side();
        let ts = p * m.subs;
        let vsub_of = |v: &[f64; MAX_TERMINALS]| ts * (v[SUB] - v[con]);
        let vbe_n = p * (new[B] - new[E]);
        let vbc_n = p * (new[B] - new[C]);
        let vsub_n = vsub_of(&new);
        let (vbe, vbc, vsub, limited) = match old {
            None if vbe_n == 0.0 && vbc_n == 0.0 => (vcrit_be, 0.0, 0.0, true),
            None => (vbe_n, vbc_n, vsub_n, false),
            Some(o) => {
                let (vbe, l1) = pnjlim(vbe_n, p * (o[B] - o[E]), vt, vcrit_be);
                let (vbc, l2) = pnjlim(vbc_n, p * (o[B] - o[C]), vt, vcrit_be);
                let sub_crit = if m.iss > 0.0 {
                    vcrit(vt, m.iss * self.area)
                } else {
                    50.0
                };
                let (vsub, l3) = pnjlim(vsub_n, vsub_of(&o), vt, sub_crit);
                (vbe, vbc, vsub, l1 || l2 || l3)
            }
        };
        let mut out = new;
        out[B] = new[E] + p * vbe;
        out[C] = out[B] - p * vbc;
        out[SUB] = out[con] + ts * vsub;
        // ngspice does not limit the voltage between base and internal
        // collector (VBX).
        out[BX] = out[C] + (new[BX] - new[C]);
        (out, limited)
    }

    /// ngspice extrapolates VBE and VBC on the first iteration of a time
    /// step, but takes VBX and the substrate junction's voltage from the last
    /// iterate, `present`.
    pub fn keep_unpredicted(&self, v: &mut [f64; MAX_TERMINALS], present: &[f64; MAX_TERMINALS]) {
        let (con, _) = self.substrate_side();
        v[BX] = v[C] + (present[BX] - present[C]);
        v[SUB] = v[con] + (present[SUB] - present[con]);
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
        let v = [5.0, 0.7, 0.0, 0.7, 0.0, 0.0, 0.0, 0.0];
        let e = q.eval(&v);
        let vt = crate::devices::VT;
        let ic = 1e-15 * ((0.7 / vt).exp() - 1.0);
        assert!((e.i[C] - ic).abs() < 1e-6 * ic);
        assert!((e.i[B] - ic / 50.0).abs() < 1e-6 * ic);
        assert!(e.i.iter().sum::<f64>().abs() < 1e-15);
        // gm = Ic / VT
        assert!((e.g[C][B] - ic / vt).abs() < 1e-4 * ic / vt);
    }

    #[test]
    fn pnp_mirrors_npn() {
        let n = npn(&[("vaf", 50.0), ("cje", 1e-12), ("tf", 1e-10)]);
        let mut p = n.clone();
        p.model.polarity = -1.0;
        let vn = [3.0, 0.65, 0.0, 0.65, 0.0, 0.0, 0.0, 0.0];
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
