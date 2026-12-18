//! VBIC bipolar transistor (version 1.2, isothermal), as ngspice 42's
//! `vbic*.c` (Colin McAndrew; SPICE3 implementation Dietmar Warning; BSD
//! licence): `Qname c b e [s] model [area] [M=]` with
//! `.model name NPN|PNP(LEVEL=4 ...)`.
//!
//! The device holds the intrinsic transistor and its parasitic substrate
//! PNP between seven terminals: 0 BI (intrinsic base), 1 CI (intrinsic
//! collector), 2 EI (emitter after RE), 3 BX (base after RBX), 4 CX
//! (collector after RCX), 5 BP (parasitic base), 6 SI (substrate after RS);
//! terminal 7 is the external emitter (only for ngspice's RBP noise, which
//! it places across RE). RCX, RBX, RE, RS and the overlap capacitances
//! CBEO, CBCO are elements the parser adds. The electrothermal variant
//! (RTH > 0) is not supported: those cards run isothermally, with a warning.

use super::dual::Dual;
use super::{pnjlim, read_params, Eval, ModelCard, ModelType, NoiseSource, BOLTZ, GMIN};
use super::{MAX_TERMINALS, TEMPERATURE_AND_NOISE};

const BI: usize = 0;
const CI: usize = 1;
const EI: usize = 2;
const BX: usize = 3;
const CX: usize = 4;
const BP: usize = 5;
const SI: usize = 6;
const EX: usize = 7;

type D = Dual<7>;

/// The terminals of RCI, RBI and RBP.
const RESISTORS: [(usize, usize); 3] = [(CX, CI), (BX, BI), (BP, CX)];

/// The voltages across them.
fn resistors<const N: usize>(v: &[Dual<N>; 7]) -> [Dual<N>; 3] {
    RESISTORS.map(|(a, b)| v[a] - v[b])
}

/// The constants of ngspice's generated VBIC code.
const KB: f64 = 1.380662e-23;
const QE: f64 = 1.602189e-19;
/// Smallest resistance a model card can set, ohm.
const R_MIN: f64 = 0.01;

/// Model parameter names in ngspice's `p[]` order (index 0 is TNOM in
/// Celsius), with their defaults and aliases.
const PARAMS: [(&str, f64); 108] = [
    ("tnom", 27.0),
    ("rcx", 0.0),
    ("rci", 0.1),
    ("vo", 0.0),
    ("gamm", 0.0),
    ("hrcf", 1.0),
    ("rbx", 0.0),
    ("rbi", 0.1),
    ("re", 0.0),
    ("rs", 0.0),
    ("rbp", 0.1),
    ("is", 1e-16),
    ("nf", 1.0),
    ("nr", 1.0),
    ("fc", 0.9),
    ("cbeo", 0.0),
    ("cje", 0.0),
    ("pe", 0.75),
    ("me", 0.33),
    ("aje", -0.5),
    ("cbco", 0.0),
    ("cjc", 0.0),
    ("qco", 0.0),
    ("cjep", 0.0),
    ("pc", 0.75),
    ("mc", 0.33),
    ("ajc", -0.5),
    ("cjcp", 0.0),
    ("ps", 0.75),
    ("ms", 0.33),
    ("ajs", -0.5),
    ("ibei", 1e-18),
    ("wbe", 1.0),
    ("nei", 1.0),
    ("iben", 0.0),
    ("nen", 2.0),
    ("ibci", 1e-16),
    ("nci", 1.0),
    ("ibcn", 0.0),
    ("ncn", 2.0),
    ("avc1", 0.0),
    ("avc2", 0.0),
    ("isp", 0.0),
    ("wsp", 1.0),
    ("nfp", 1.0),
    ("ibeip", 0.0),
    ("ibenp", 0.0),
    ("ibcip", 0.0),
    ("ncip", 1.0),
    ("ibcnp", 0.0),
    ("ncnp", 2.0),
    ("vef", 0.0),
    ("ver", 0.0),
    ("ikf", 0.0),
    ("ikr", 0.0),
    ("ikp", 0.0),
    ("tf", 0.0),
    ("qtf", 0.0),
    ("xtf", 0.0),
    ("vtf", 0.0),
    ("itf", 0.0),
    ("tr", 0.0),
    ("td", 0.0),
    ("kfn", 0.0),
    ("afn", 1.0),
    ("bfn", 1.0),
    ("xre", 0.0),
    ("xrbi", 0.0),
    ("xrci", 0.0),
    ("xrs", 0.0),
    ("xvo", 0.0),
    ("ea", 1.12),
    ("eaie", 1.12),
    ("eaic", 1.12),
    ("eais", 1.12),
    ("eane", 1.12),
    ("eanc", 1.12),
    ("eans", 1.12),
    ("xis", 3.0),
    ("xii", 3.0),
    ("xin", 3.0),
    ("tnf", 0.0),
    ("tavc", 0.0),
    ("rth", 0.0),
    ("cth", 0.0),
    ("vrt", 0.0),
    ("art", 0.1),
    ("ccso", 0.0),
    ("qbm", 0.0),
    ("nkf", 0.5),
    ("xikf", 0.0),
    ("xrcx", 0.0),
    ("xrbx", 0.0),
    ("xrbp", 0.0),
    ("isrr", 1.0),
    ("xisr", 0.0),
    ("dear", 0.0),
    ("eap", 1.12),
    ("vbbe", 0.0),
    ("nbbe", 1.0),
    ("ibbe", 1e-6),
    ("tvbbe1", 0.0),
    ("tvbbe2", 0.0),
    ("tnbbe", 0.0),
    ("ebbe", 0.0),
    ("dtemp", 0.0),
    ("vers", 1.2),
    ("vref", 0.0),
];

/// Other names ngspice accepts for some parameters.
const ALIASES: &[(&str, &str)] = &[
    ("tref", "tnom"),
    ("v0", "vo"),
    ("cbe0", "cbeo"),
    ("cbc0", "cbco"),
    ("qc0", "qco"),
    ("xv0", "xvo"),
    ("xrc", "xrcx"),
    ("xrb", "xrbx"),
];

/// Accepted without effect: self-heating switch, safe-operating-area
/// limits.
const IGNORED: &[&str] = &[
    "selft", "vbe_max", "bvbe", "vbc_max", "bvbc", "vce_max", "bvce", "vsub_max", "bvsub",
    "vbefwd", "vbcfwd", "vsubfwd",
];

#[derive(Debug, Clone, PartialEq)]
pub struct VbicModel {
    /// +1 NPN, -1 PNP.
    pub polarity: f64,
    /// ngspice's parameter vector, as given (index 0: TNOM in Celsius).
    pub p: Vec<f64>,
}

impl VbicModel {
    pub fn from_card(card: &ModelCard, warnings: &mut Vec<String>) -> VbicModel {
        let mut defaults: Vec<(&str, f64)> = PARAMS.to_vec();
        defaults.extend(ALIASES.iter().map(|&(a, _)| (a, f64::NAN)));
        defaults.extend(IGNORED.iter().map(|&n| (n, 0.0)));
        let got = read_params(card, &defaults, TEMPERATURE_AND_NOISE, warnings);
        let mut p: Vec<f64> = PARAMS.iter().map(|&(k, _)| got[k]).collect();
        for &(alias, name) in ALIASES {
            let v = got[alias];
            let given = card.params.iter().any(|(k, _)| k == name);
            if !v.is_nan() && !given {
                p[PARAMS.iter().position(|&(k, _)| k == name).unwrap()] = v;
            }
        }
        // ngspice raises resistances given on the card to at least R_MIN
        // (`vbicmpar.c`). A zero one would leave its branch open.
        for name in ["rcx", "rci", "rbx", "rbi", "re", "rs", "rbp"] {
            let k = PARAMS.iter().position(|&(n, _)| n == name).unwrap();
            if card.params.iter().any(|(n, _)| n == name) {
                p[k] = p[k].max(R_MIN);
            }
        }
        if p[83] > 0.0 {
            let w = format!(
                "model '{}': VBIC self-heating (RTH) is not supported; simulated isothermally",
                card.name
            );
            if !warnings.contains(&w) {
                warnings.push(w);
            }
        }
        VbicModel {
            polarity: if card.kind == ModelType::Pnp {
                -1.0
            } else {
                1.0
            },
            p,
        }
    }

    /// Every parameter that has an effect (not self-heating or version
    /// numbers), with its value.
    pub fn values(&self) -> impl Iterator<Item = (&'static str, f64)> + '_ {
        PARAMS
            .iter()
            .zip(&self.p)
            .map(|(&(k, _), &v)| (k, v))
            .filter(|(k, _)| !["rth", "cth", "vers", "vref"].contains(k))
    }

    /// Value of the parameter called `name`.
    pub fn get(&self, name: &str) -> f64 {
        self.p[PARAMS
            .iter()
            .position(|&(k, _)| k == name)
            .expect("VBIC parameter")]
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct Vbic {
    pub model: VbicModel,
    pub area: f64,
    pub m: f64,
    /// Device temperature (K) and the parameter vector at it (index 0:
    /// device temperature in Celsius).
    pub temp: f64,
    pub p: Vec<f64>,
    /// ngspice's `VBICtVcrit` and thermal voltage.
    pub vcrit: f64,
    pub vt: f64,
}

/// Depletion charge of a VBIC junction (normalised), with the optional
/// reach-through limit `vrt`, `art` of the base-collector junctions.
#[allow(clippy::too_many_arguments)]
fn qj<const N: usize>(v: Dual<N>, p: f64, m: f64, aj: f64, fc: f64, vrt: f64, art: f64) -> Dual<N> {
    let c = Dual::<N>::cst;
    let dv0 = -p * fc;
    if aj <= 0.0 {
        let dvh = v + dv0;
        if dvh.v > 0.0 {
            let pwq = (1.0 - fc).powf(-1.0 - m);
            let qlo = p * (1.0 - pwq * (1.0 - fc) * (1.0 - fc)) / (1.0 - m);
            let qhi = dvh * (1.0 - fc + 0.5 * m * dvh / p) * pwq;
            qlo + qhi
        } else if vrt > 0.0 && v.v < -vrt {
            let x3 = (1.0 + vrt / p).powf(1.0 - m);
            p * (1.0 - x3 * (1.0 - ((1.0 - m) * (v + vrt)) / (p + vrt))) / (1.0 - m)
        } else {
            p * (1.0 - (1.0 - v / p).powf(1.0 - m)) / (1.0 - m)
        }
    } else if vrt > 0.0 && art > 0.0 {
        let vn0 = (vrt + dv0) / (vrt - dv0);
        let vnl0 = 2.0 * vn0
            / (((vn0 - 1.0) * (vn0 - 1.0) + 4.0 * aj * aj).sqrt()
                + ((vn0 + 1.0) * (vn0 + 1.0) + 4.0 * art * art).sqrt());
        let vl0 = 0.5 * (vnl0 * (vrt - dv0) - vrt - dv0);
        let qlo0 = p * (1.0 - (1.0 - vl0 / p).powf(1.0 - m)) / (1.0 - m);
        let vn = (2.0 * v + vrt + dv0) / (vrt - dv0);
        let vnl = 2.0 * vn
            / (((vn - 1.0) * (vn - 1.0) + 4.0 * aj * aj).sqrt()
                + ((vn + 1.0) * (vn + 1.0) + 4.0 * art * art).sqrt());
        let vl = 0.5 * (vnl * (vrt - dv0) - vrt - dv0);
        let qlo = p * (1.0 - (1.0 - vl / p).powf(1.0 - m)) / (1.0 - m);
        let sel = 0.5 * (vnl + 1.0);
        let crt = (1.0 + vrt / p).powf(-m);
        let cmx = (1.0 + dv0 / p).powf(-m);
        let cl = (1.0 - sel) * crt + sel * cmx;
        (v - vl + vl0) * cl + qlo - qlo0
    } else {
        let mv0 = (dv0 * dv0 + 4.0 * aj * aj).sqrt();
        let vl0 = -0.5 * (dv0 + mv0);
        let q0 = -p * (1.0 - vl0 / p).powf(1.0 - m) / (1.0 - m);
        let dv = v + dv0;
        let mv = (dv * dv + 4.0 * aj * aj).sqrt();
        let vl = 0.5 * (dv - mv) - dv0;
        let qlo = -p * (1.0 - vl / p).powf(1.0 - m) / (1.0 - m);
        qlo + (1.0 - fc).powf(-m) * (v - vl + c(vl0)) - q0
    }
}

/// Currents and charges of `vbic_4T_it_cf_fj` (before SCALE).
struct Branches<const N: usize> {
    ibe: Dual<N>,
    ibex: Dual<N>,
    itzf: Dual<N>,
    itzr: Dual<N>,
    ibc: Dual<N>,
    ibep: Dual<N>,
    irci: Dual<N>,
    irbi: Dual<N>,
    irbp: Dual<N>,
    ibcp: Dual<N>,
    iccp: Dual<N>,
    qbe: Dual<N>,
    qbex: Dual<N>,
    qbc: Dual<N>,
    qbcx: Dual<N>,
    qbep: Dual<N>,
    qbcp: Dual<N>,
}

impl Vbic {
    pub fn nominal(model: VbicModel, area: f64, m: f64) -> Vbic {
        Vbic {
            p: model.p.clone(),
            model,
            area,
            m,
            temp: super::temp::REFTEMP,
            vcrit: 0.0,
            vt: 0.0,
        }
    }

    /// The parameters at device temperature `t` (K): `vbic_4T_et_cf_t`.
    /// VBIC's TNOM is its own (27 C unless given), not the circuit's.
    pub fn at_temp(&self, t: f64, _tnom: f64) -> Vbic {
        let pn = &self.model.p;
        let mut p = pn.clone();
        let tamb = t - super::temp::CELSIUS0;
        let tini = 273.15 + pn[0];
        let tdev = 273.15 + tamb + pn[105];
        let vtv = KB * tdev / QE;
        let rt = tdev / tini;
        let dt = tdev - tini;
        p[53] = pn[53] * rt.powf(pn[90]);
        p[1] = pn[1] * rt.powf(pn[91]);
        p[2] = pn[2] * rt.powf(pn[68]);
        p[6] = pn[6] * rt.powf(pn[92]);
        p[7] = pn[7] * rt.powf(pn[67]);
        p[8] = pn[8] * rt.powf(pn[66]);
        p[9] = pn[9] * rt.powf(pn[69]);
        p[10] = pn[10] * rt.powf(pn[93]);
        // Saturation currents: rT^x exp(-E (1 - rT) / Vt), to 1 / n.
        let sat =
            |x: f64, ea: f64, n: f64| (rt.powf(x) * (-ea * (1.0 - rt) / vtv).exp()).powf(1.0 / n);
        p[11] = pn[11] * sat(pn[78], pn[71], pn[12]);
        p[94] = pn[94] * sat(pn[95], pn[96], pn[13]);
        p[42] = pn[42] * sat(pn[78], pn[97], pn[44]);
        p[31] = pn[31] * sat(pn[79], pn[72], pn[33]);
        p[34] = pn[34] * sat(pn[80], pn[75], pn[35]);
        p[36] = pn[36] * sat(pn[79], pn[73], pn[37]);
        p[38] = pn[38] * sat(pn[80], pn[76], pn[39]);
        p[45] = pn[45] * sat(pn[79], pn[73], pn[37]);
        p[46] = pn[46] * sat(pn[80], pn[76], pn[39]);
        p[47] = pn[47] * sat(pn[79], pn[74], pn[48]);
        p[49] = pn[49] * sat(pn[80], pn[77], pn[50]);
        p[12] = pn[12] * (1.0 + dt * pn[81]);
        p[13] = pn[13] * (1.0 + dt * pn[81]);
        p[41] = pn[41] * (1.0 + dt * pn[82]);
        p[98] = pn[98] * (1.0 + dt * (pn[101] + dt * pn[102]));
        p[99] = pn[99] * (1.0 + dt * pn[103]);
        // Built-in potentials.
        let potential = |pnom: f64, ea: f64| {
            let psiio = 2.0
                * (vtv / rt)
                * ((0.5 * pnom * rt / vtv).exp() - (-0.5 * pnom * rt / vtv).exp()).ln();
            let psiin = psiio * rt - 3.0 * vtv * rt.ln() - ea * (rt - 1.0);
            psiin + 2.0 * vtv * (0.5 * (1.0 + (1.0 + 4.0 * (-psiin / vtv).exp()).sqrt())).ln()
        };
        p[17] = potential(pn[17], pn[72]);
        p[24] = potential(pn[24], pn[73]);
        p[28] = potential(pn[28], pn[74]);
        p[16] = pn[16] * (pn[17] / p[17]).powf(pn[18]);
        p[21] = pn[21] * (pn[24] / p[24]).powf(pn[25]);
        p[23] = pn[23] * (pn[24] / p[24]).powf(pn[25]);
        p[27] = pn[27] * (pn[28] / p[28]).powf(pn[29]);
        p[4] = pn[4] * rt.powf(pn[78]) * (-pn[71] * (1.0 - rt) / vtv).exp();
        p[3] = pn[3] * rt.powf(pn[70]);
        // EBBE: ngspice's load takes the card's value (default 0), not
        // the one computed here.
        p[104] = pn[104];
        p[0] = tamb + pn[105];
        let vt = t * super::temp::KOVERQ;
        Vbic {
            p,
            temp: t,
            vt,
            vcrit: vt * (vt / (std::f64::consts::SQRT_2 * pn[11] * self.area * self.m)).ln(),
            ..self.clone()
        }
    }

    fn scale(&self) -> f64 {
        self.area * self.m
    }

    /// `vbic_4T_it_cf_fj` on internal-frame terminal voltages.
    /// `[vrci, vrbi, vrbp]` are the voltages across the internal resistors.
    fn branches<const N: usize>(
        &self,
        v: &[Dual<N>; 7],
        [vrci, vrbi, vrbp]: [Dual<N>; 3],
    ) -> Branches<N> {
        let p = &self.p;
        let c = Dual::<N>::cst;
        let vbei = v[BI] - v[EI];
        let vbex = v[BX] - v[EI];
        let vbci = v[BI] - v[CI];
        let vbcx = v[BI] - v[CX];
        let vbep = v[BX] - v[BP];
        let vbcp = v[SI] - v[BP];
        let vtv = KB * (273.15 + p[0]) / QE;
        let inv = |x: f64| if x > 0.0 { 1.0 / x } else { 0.0 };
        let (ivef, iver, iikf, iikr, iikp) =
            (inv(p[51]), inv(p[52]), inv(p[53]), inv(p[54]), inv(p[55]));
        let (ivo, ihrcf, ivtf, iitf) = (inv(p[3]), inv(p[5]), inv(p[59]), inv(p[60]));
        let sltf = if p[60] > 0.0 { 0.0 } else { 1.0 };
        let qdbe = qj(vbei, p[17], p[18], p[19], p[14], 0.0, 0.0);
        let qdbex = qj(vbex, p[17], p[18], p[19], p[14], 0.0, 0.0);
        let qdbc = qj(vbci, p[24], p[25], p[26], p[14], p[85], p[86]);
        let qdbep = qj(vbep, p[24], p[25], p[26], p[14], p[85], p[86]);
        let qdbcp = if p[27] > 0.0 {
            qj(vbcp, p[28], p[29], p[30], p[14], 0.0, 0.0)
        } else {
            c(0.0)
        };
        let ex = |x: Dual<N>, n: f64| (x / (n * vtv)).exp();
        let ifi = p[11] * (ex(vbei, p[12]) - 1.0);
        let iri = p[11] * p[94] * (ex(vbci, p[13]) - 1.0);
        let q1z = 1.0 + qdbe * iver + qdbc * ivef;
        let q1 = 0.5 * (((q1z - 1.0e-4) * (q1z - 1.0e-4) + 1.0e-8).sqrt() + q1z - 1.0e-4) + 1.0e-4;
        let q2 = ifi * iikf + iri * iikr;
        let qb = if p[88] < 0.5 {
            0.5 * (q1 + (q1.powf(1.0 / p[89]) + 4.0 * q2).powf(p[89]))
        } else {
            0.5 * q1 * (1.0 + (1.0 + 4.0 * q2).powf(p[89]))
        };
        let itzr = iri / qb;
        let itzf = ifi / qb;
        let (ifp, qbp, iccp) = if p[42] > 0.0 {
            let ifp = p[42] * (p[43] * ex(vbep, p[44]) + (1.0 - p[43]) * ex(vbci, p[44]) - 1.0);
            let qbp = 0.5 * (1.0 + (1.0 + 4.0 * ifp * iikp).sqrt());
            let irp = p[42] * (ex(vbcp, p[44]) - 1.0);
            (ifp, qbp, (ifp - irp) / qbp)
        } else {
            (c(0.0), c(1.0), c(0.0))
        };
        // Base-emitter currents, split between BI and BX by WBE, with the
        // breakdown of VBBE.
        let ibe_of = |vj: Dual<N>| {
            let base = p[31] * (ex(vj, p[33]) - 1.0) + p[34] * (ex(vj, p[35]) - 1.0);
            if p[98] > 0.0 {
                base - p[100] * (((-p[98] - vj) / (p[99] * vtv)).exp() - p[104])
            } else {
                base
            }
        };
        let (ibe, ibex) = if p[32] == 1.0 {
            (ibe_of(vbei), c(0.0))
        } else if p[32] == 0.0 {
            (c(0.0), ibe_of(vbex))
        } else {
            (p[32] * ibe_of(vbei), (1.0 - p[32]) * ibe_of(vbex))
        };
        let ibcj = p[36] * (ex(vbci, p[37]) - 1.0) + p[38] * (ex(vbci, p[39]) - 1.0);
        let ibep = if p[45] > 0.0 || p[46] > 0.0 {
            p[45] * (ex(vbep, p[37]) - 1.0) + p[46] * (ex(vbep, p[39]) - 1.0)
        } else {
            c(0.0)
        };
        let igc = if p[40] > 0.0 {
            let d = p[24] - vbci;
            let vl = 0.5 * ((d * d + 0.01).sqrt() + d);
            let avalf = p[40] * vl * (-p[41] * vl.powf(p[25] - 1.0)).exp();
            (itzf - itzr - ibcj) * avalf
        } else {
            c(0.0)
        };
        let ibc = ibcj - igc;
        let kbci = (1.0 + p[4] * (vbci / vtv).exp()).sqrt();
        let kbcx = (1.0 + p[4] * (vbcx / vtv).exp()).sqrt();
        let irci = if p[2] > 0.0 {
            let rkp1 = (kbci + 1.0) / (kbcx + 1.0);
            let iohm = (vrci + vtv * (kbci - kbcx - rkp1.ln())) / p[2];
            let derf = ivo * p[2] * iohm / (1.0 + 0.5 * ivo * ihrcf * (vrci * vrci + 0.01).sqrt());
            iohm / (1.0 + derf * derf).sqrt()
        } else {
            c(0.0)
        };
        let irbi = if p[7] > 0.0 { vrbi * qb / p[7] } else { c(0.0) };
        let irbp = if p[10] > 0.0 {
            vrbp * qbp / p[10]
        } else {
            c(0.0)
        };
        let ibcp = if p[47] > 0.0 || p[49] > 0.0 {
            p[47] * (ex(vbcp, p[48]) - 1.0) + p[49] * (ex(vbcp, p[50]) - 1.0)
        } else {
            c(0.0)
        };
        let sgif = if ifi.v > 0.0 { 1.0 } else { 0.0 };
        let rif = ifi * sgif * iitf;
        let mif = rif / (rif + 1.0);
        let tff = p[56]
            * (1.0 + p[57] * q1)
            * (1.0 + p[58] * (vbci * ivtf / 1.44).exp() * (sltf + mif * mif) * sgif);
        Branches {
            ibe,
            ibex,
            itzf,
            itzr,
            ibc,
            ibep,
            irci,
            irbi,
            irbp,
            ibcp,
            iccp,
            qbe: p[16] * qdbe * p[32] + tff * ifi / qb,
            qbex: p[16] * qdbex * (1.0 - p[32]),
            qbc: p[21] * qdbc + p[61] * iri + p[22] * kbci,
            qbcx: p[22] * kbcx,
            qbep: p[23] * qdbep + p[61] * ifp,
            qbcp: p[27] * qdbcp + p[87] * vbcp,
        }
    }

    fn internal(&self, v: &[f64; MAX_TERMINALS]) -> [D; 7] {
        let ty = self.model.polarity;
        std::array::from_fn(|k| D::var(k, ty * v[k]))
    }

    pub fn eval(&self, v: &[f64; MAX_TERMINALS]) -> Eval {
        let x = self.internal(v);
        self.eval_at(&x, resistors(&x), [0.0; 3], false)
    }

    /// [`Vbic::eval`] for a Newton iteration as ngspice makes it.
    ///
    /// The junctions are at the limited voltages `v` but the internal
    /// resistors at those of the solution, `unlimited`: ngspice limits the
    /// junction voltages one by one, so that they need not add up to those of
    /// the resistors. The currents are such that linearised around `v` they
    /// are those of ngspice's separate branches.
    ///
    /// The capacitances leave out those of Qbe and Qbep to Vbci, which
    /// ngspice has in AC only. The solution does not depend on them, but the
    /// iterates do.
    pub fn eval_newton(&self, v: &[f64; MAX_TERMINALS], unlimited: &[f64; MAX_TERMINALS]) -> Eval {
        if v == unlimited {
            let x = self.internal(v);
            return self.eval_at(&x, resistors(&x), [0.0; 3], true);
        }
        let ty = self.model.polarity;
        // Beyond the terminals, one variable for each resistor.
        let x: [Dual<10>; 7] = std::array::from_fn(|k| Dual::var(k, ty * v[k]));
        let mut r = resistors(&x);
        let mut apart = [0.0; 3];
        for (k, (r, a)) in r.iter_mut().zip(RESISTORS).enumerate() {
            apart[k] = ty * (unlimited[a.0] - unlimited[a.1]) - r.v;
            r.v += apart[k];
            r.d[7 + k] = 1.0;
        }
        self.eval_at(&x, r, apart, true)
    }

    /// Currents and charges at terminal voltages `x` and resistor voltages
    /// `r`, which are `apart` from those between their terminals; `newton`
    /// as in [`Vbic::eval_newton`].
    fn eval_at<const N: usize>(
        &self,
        x: &[Dual<N>; 7],
        r: [Dual<N>; 3],
        apart: [f64; 3],
        newton: bool,
    ) -> Eval {
        let ty = self.model.polarity;
        let mut b = self.branches(x, r);
        if newton {
            b.qbe.d[CI] = 0.0;
            b.qbe.d[BI] = -b.qbe.d[EI];
            b.qbep.d[CI] = 0.0;
            b.qbep.d[BI] = 0.0;
        }
        let s = self.scale();
        let mut e = Eval::default();
        // A branch quantity `f` flowing from terminal `a` to `b`.
        let mut put = |f: Dual<N>, a: usize, bb: usize, charge: bool| {
            let (out, jac) = if charge {
                (&mut e.q, &mut e.c)
            } else {
                (&mut e.i, &mut e.g)
            };
            let (terminals, own) = f.d.split_at(7);
            let mut value = f.v;
            for (d, a) in own.iter().zip(apart) {
                value -= d * a;
            }
            out[a] += ty * value;
            out[bb] -= ty * value;
            for (k, d) in terminals.iter().enumerate() {
                jac[a][k] += d;
                jac[bb][k] -= d;
            }
        };
        let g = GMIN;
        let vbei = x[BI] - x[EI];
        let vbex = x[BX] - x[EI];
        let vbci = x[BI] - x[CI];
        let vbcx = x[BI] - x[CX];
        let vbep = x[BX] - x[BP];
        let vrci = r[0];
        let vbcp = x[SI] - x[BP];
        put(s * b.ibe + g * vbei, BI, EI, false);
        put(s * b.ibex + g * vbex, BX, EI, false);
        put(s * b.itzf, CI, EI, false);
        put(s * b.itzr, EI, CI, false);
        put(s * b.ibc + g * vbci, BI, CI, false);
        put(s * b.ibep + g * vbep, BX, BP, false);
        // ngspice adds GMIN for each of Vrci, Vbci and Vbcx to Irci.
        put(s * b.irci + g * (vrci + vbci + vbcx), CX, CI, false);
        put(s * b.irbi, BX, BI, false);
        put(s * b.irbp, BP, CX, false);
        put(s * b.ibcp + g * vbcp, SI, BP, false);
        put(s * b.iccp, BX, SI, false);
        put(s * b.qbe, BI, EI, true);
        put(s * b.qbex, BX, EI, true);
        put(s * b.qbc, BI, CI, true);
        put(s * b.qbcx, BI, CX, true);
        put(s * b.qbep, BX, BP, true);
        put(s * b.qbcp, SI, BP, true);
        // Charges ngspice checks for truncation error.
        e.qlte = [0.0; MAX_TERMINALS];
        for (k, q) in [b.qbe, b.qbex, b.qbc, b.qbcx, b.qbep, b.qbcp]
            .into_iter()
            .enumerate()
        {
            e.qlte[k] = ty * s * q.v;
        }
        e
    }

    /// ngspice's VBIC noise: thermal noise of RCI and RBI (their
    /// small-signal conductances) and of RBP (placed across RE, as
    /// ngspice does), shot noise of Itzf, Ibe, Ibep and Iccp, and flicker
    /// noise of Ibe and Ibep (`M KFN (|I| / M)^AFN / f^BFN`).
    pub fn noise(&self, v: &[f64; MAX_TERMINALS]) -> Vec<NoiseSource> {
        let x = self.internal(v);
        let b = self.branches(&x, resistors(&x));
        let s = self.scale();
        let kt4 = 4.0 * BOLTZ * self.temp;
        let gmin = GMIN;
        // Conductances along each resistor's own voltage.
        let irci_vrci = s * b.irci.d[CX] + gmin;
        let irbi_vrbi = s * b.irbi.d[BX];
        let irbp_vrbp = s * b.irbp.d[BP];
        let vbei = x[BI].v - x[EI].v;
        let vbep = x[BX].v - x[BP].v;
        let ibe = s * b.ibe.v + gmin * vbei;
        let ibep = s * b.ibep.v + gmin * vbep;
        let p = &self.p;
        let m = self.m;
        let flick = |i: f64| m * p[63] * (p[64] * (i / m).abs().max(1e-38).ln()).exp();
        let thermal = |name, a, b, g: f64| NoiseSource {
            name,
            a,
            b,
            white: kt4 * g,
            flicker: 0.0,
            ef: 1.0,
        };
        vec![
            thermal("rci", CX, CI, irci_vrci),
            thermal("rbi", BX, BI, irbi_vrbi),
            thermal("rbp", EI, EX, irbp_vrbp),
            NoiseSource::shot("ic", CI, EI, s * b.itzf.v),
            NoiseSource::shot("ib", BI, EI, ibe),
            NoiseSource::shot("ibep", BX, BP, ibep),
            NoiseSource::shot("iccp", BX, SI, s * b.iccp.v),
            NoiseSource {
                name: "1overfbe",
                a: BI,
                b: EI,
                white: 0.0,
                flicker: flick(ibe),
                ef: p[65],
            },
            NoiseSource {
                name: "1overfbep",
                a: BX,
                b: BP,
                white: 0.0,
                flicker: flick(ibep),
                ef: p[65],
            },
        ]
    }

    /// `pnjlim` on the six junction voltages (ngspice limits each with the
    /// same critical voltage); the terminal voltages are rebuilt along the
    /// junctions from EI.
    pub fn limit(
        &self,
        new: [f64; MAX_TERMINALS],
        old: Option<[f64; MAX_TERMINALS]>,
    ) -> ([f64; MAX_TERMINALS], bool) {
        let ty = self.model.polarity;
        let junctions = |v: &[f64; MAX_TERMINALS]| {
            [
                ty * (v[BI] - v[EI]),
                ty * (v[BX] - v[EI]),
                ty * (v[BI] - v[CI]),
                ty * (v[BI] - v[CX]),
                ty * (v[BX] - v[BP]),
                ty * (v[SI] - v[BP]),
            ]
        };
        let j = junctions(&new);
        let (lim, limited) = match old {
            None => {
                if j.iter().all(|&x| x == 0.0) {
                    // MODEINITJCT, as ngspice: Vbei = Vbex = type * Vcrit,
                    // Vbci = -type * Vcrit, Vbcp = -Vbe.
                    let vc = ty * self.vcrit;
                    ([vc, vc, -vc, 0.0, 0.0, -vc], true)
                } else {
                    return (new, false);
                }
            }
            Some(o) => {
                let jo = junctions(&o);
                let mut any = false;
                let mut out = j;
                for k in 0..6 {
                    let (v, l) = pnjlim(j[k], jo[k], self.vt, self.vcrit);
                    out[k] = v;
                    any |= l;
                }
                if !any {
                    return (new, false);
                }
                (out, true)
            }
        };
        let mut out = new;
        let e = new[EI];
        out[BI] = e + ty * lim[0];
        out[BX] = e + ty * lim[1];
        out[CI] = out[BI] - ty * lim[2];
        out[CX] = out[BI] - ty * lim[3];
        out[BP] = out[BX] - ty * lim[4];
        out[SI] = out[BP] + ty * lim[5];
        (out, limited)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn device(params: &[(&str, f64)]) -> Vbic {
        let card = ModelCard {
            name: "q".into(),
            kind: ModelType::Npn,
            params: params.iter().map(|&(k, v)| (k.to_string(), v)).collect(),
        };
        let mut w = Vec::new();
        Vbic::nominal(VbicModel::from_card(&card, &mut w), 1.0, 1.0)
            .at_temp(super::super::temp::REFTEMP, super::super::temp::REFTEMP)
    }

    #[test]
    fn forward_active_collector_current() {
        // Ideal transport current IS exp(Vbe / Vt) without Early or
        // high-injection effects.
        let d = device(&[("is", 1e-16), ("rci", 0.0), ("rbi", 0.0), ("rbp", 0.0)]);
        let mut v = [0.0; MAX_TERMINALS];
        v[BI] = 0.7;
        v[BX] = 0.7;
        v[CI] = 2.0;
        v[CX] = 2.0;
        let e = d.eval(&v);
        let vt = KB * (273.15 + 27.0) / QE;
        let ic = 1e-16 * ((0.7 / vt).exp() - (-2.0 / vt).exp());
        assert!((e.i[CI] - ic).abs() < 1e-6 * ic, "{} {}", e.i[CI], ic);
        // Currents sum to zero.
        let sum: f64 = e.i.iter().sum();
        assert!(sum.abs() < 1e-15, "{sum}");
    }

    #[test]
    fn newton_evaluation_keeps_the_resistors_unlimited() {
        let d = device(&[
            ("rci", 60.0),
            ("rbi", 40.0),
            ("rbp", 40.0),
            ("tf", 1e-10),
            ("vef", 10.0),
        ]);
        let mut v = [0.0; MAX_TERMINALS];
        (v[BI], v[BX], v[CI], v[CX], v[BP]) = (0.7, 0.71, 0.3, 0.4, 0.5);
        let (plain, newton) = (d.eval(&v), d.eval_newton(&v, &v));
        assert_eq!((plain.i, plain.g, plain.q), (newton.i, newton.g, newton.q));
        // Qbe with TF depends on Vbci, but not for ngspice's Newton.
        assert!(plain.c[EI][CI] != 0.0 && newton.c[EI][CI] == 0.0);

        // RBP carries Vrbp qbp / RBP: with 0.2 V more across it than `v`
        // says, its linearised current is taken from there.
        let mut u = v;
        u[BP] += 0.2;
        let limited = d.eval_newton(&v, &u);
        let into_cx = |e: &Eval| -> f64 {
            let slope: f64 = (0..7).map(|k| e.g[CX][k] * (u[k] - v[k])).sum();
            e.i[CX] + slope
        };
        assert_eq!(limited.q, plain.q);
        let (a, b) = (into_cx(&plain), into_cx(&limited));
        assert!((a - b).abs() < 1e-12 * a.abs().max(1e-3), "{a} {b}");
    }
}
