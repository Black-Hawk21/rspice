//! BSIM3v3.3 MOSFET (`.model NAME NMOS|PMOS (LEVEL=8 ...)`, also LEVEL=49),
//! ported from the Berkeley BSIM3v3.3.0 equations as implemented in ngspice
//! (`b3set.c`, `b3temp.c`, `b3ld.c`).
//!
//! Only the values of currents and charges are taken from the reference;
//! all derivatives come from forward-mode automatic differentiation, so the
//! Jacobian and the small-signal model are exact. Where ngspice changes a
//! value but deliberately keeps the old derivative (two clamps, for
//! continuity of the Newton iteration), the same is done here so that the
//! AC models agree.
//!
//! Supported: all DC effects (short and narrow channel, DIBL, velocity
//! saturation, mobility models 1-3, CLM, DIBL and SCBE output resistance,
//! source/drain resistance RDSW, poly depletion, substrate current),
//! binning (L*, W*, P* parameters), temperature scaling from TNOM to 27 C,
//! the charge models CAPMOD 0-3 with XPART 0, 0.5 and 1, overlap
//! capacitances, bulk junctions, and the sheet resistance RSH with NRD and
//! NRS (linear resistors added by the netlist parser). Not supported: the
//! non-quasi-static model (NQSMOD=1) and the ACM junction models (ACM > 0).

use super::dual::Dual;
use super::{
    pnjlim, Eval, ModelCard, ModelType, NoiseSource, BOLTZ, CHARGE, MAX_TERMINALS, TNOM, VT,
};
use std::collections::{HashMap, HashSet};

type D = Dual<3>;

const MAX_EXP: f64 = 5.834617425e14;
const MIN_EXP: f64 = 1.713908431e-15;
const EXP_THRESHOLD: f64 = 34.0;
const EPSOX: f64 = 3.453133e-11;
const EPSSI: f64 = 1.03594e-10;
const CHARGE_Q: f64 = 1.60219e-19;
const KBOQ: f64 = 8.617087e-5;
/// The value of pi used by the reference implementation (it sets CF).
#[allow(clippy::approx_constant)]
const PI: f64 = 3.141592654;
const DELTA_1: f64 = 0.02;
const DELTA_3: f64 = 0.02;
const DELTA_4: f64 = 0.02;
/// ngspice's GMIN across the bulk junctions.
const GMIN: f64 = 1e-12;

/// Parameters that are binned: `P = P0 + LP / Leff + WP / Weff + PP / (Leff Weff)`.
const BINNED: &[&str] = &[
    "cdsc", "cdscb", "cdscd", "cit", "nfactor", "xj", "vsat", "at", "a0", "ags", "a1", "a2",
    "keta", "nsub", "nch", "ngate", "gamma1", "gamma2", "vbx", "vbm", "xt", "vfb", "k1", "kt1",
    "kt1l", "k2", "kt2", "k3", "k3b", "w0", "nlx", "dvt0", "dvt1", "dvt2", "dvt0w", "dvt1w",
    "dvt2w", "drout", "dsub", "vth0", "ua", "ua1", "ub", "ub1", "uc", "uc1", "u0", "ute", "voff",
    "delta", "rdsw", "prwg", "prwb", "prt", "eta0", "etab", "pclm", "pdiblc1", "pdiblc2",
    "pdiblcb", "pscbe1", "pscbe2", "pvag", "wr", "dwg", "dwb", "b0", "b1", "alpha0", "alpha1",
    "beta0", "elm", "cgsl", "cgdl", "ckappa", "cf", "clc", "cle", "vfbcv", "acde", "moin", "noff",
    "voffcv",
];

/// Model parameters that are not binned, with defaults where they do not
/// depend on other parameters.
const MODEL_DEFAULTS: &[(&str, f64)] = &[
    ("mobmod", 1.0),
    ("binunit", 1.0),
    ("capmod", 3.0),
    ("nqsmod", 0.0),
    ("acm", 0.0),
    ("xpart", 0.0),
    ("tox", 150e-10),
    ("ijth", 0.1),
    ("tnom", f64::NAN),
    ("lint", 0.0),
    ("ll", 0.0),
    ("lln", 1.0),
    ("lw", 0.0),
    ("lwn", 1.0),
    ("lwl", 0.0),
    ("wint", 0.0),
    ("wl", 0.0),
    ("wln", 1.0),
    ("ww", 0.0),
    ("wwn", 1.0),
    ("wwl", 0.0),
    ("xl", 0.0),
    ("xw", 0.0),
    ("rsh", 0.0),
    ("cj", 5e-4),
    ("cjsw", 5e-10),
    ("js", 1e-4),
    ("jsw", 0.0),
    ("pb", 1.0),
    ("pbsw", 1.0),
    ("mj", 0.5),
    ("mjsw", 0.33),
    ("nj", 1.0),
    ("xti", 3.0),
    ("tcj", 0.0),
    ("tpb", 0.0),
    ("tcjsw", 0.0),
    ("tpbsw", 0.0),
    ("tcjswg", 0.0),
    ("tpbswg", 0.0),
];

/// Defaults of the binned base parameters (zero for those that are
/// computed when not given, or only used when given).
fn binned_default(name: &str, nmos: bool, mobmod: f64) -> f64 {
    match name {
        "cdsc" => 2.4e-4,
        "nfactor" => 1.0,
        "xj" => 0.15e-6,
        "vsat" => 8.0e4,
        "at" => 3.3e4,
        "a0" => 1.0,
        "a2" => 1.0,
        "keta" => -0.047,
        "nsub" => 6.0e16,
        "nch" => 1.7e17,
        "vbm" => -3.0,
        "xt" => 1.55e-7,
        "kt1" => -0.11,
        "kt2" => 0.022,
        "k3" => 80.0,
        "w0" => 2.5e-6,
        "nlx" => 1.74e-7,
        "dvt0" => 2.2,
        "dvt1" => 0.53,
        "dvt2" => -0.032,
        "dvt1w" => 5.3e6,
        "dvt2w" => -0.032,
        "drout" => 0.56,
        "vth0" => {
            if nmos {
                0.7
            } else {
                -0.7
            }
        }
        "ua" => 2.25e-9,
        "ua1" => 4.31e-9,
        "ub" => 5.87e-19,
        "ub1" => -7.61e-18,
        "uc" => {
            if mobmod == 3.0 {
                -0.0465
            } else {
                -0.0465e-9
            }
        }
        "uc1" => {
            if mobmod == 3.0 {
                -0.056
            } else {
                -0.056e-9
            }
        }
        "u0" => {
            if nmos {
                0.067
            } else {
                0.025
            }
        }
        "ute" => -1.5,
        "voff" => -0.08,
        "delta" => 0.01,
        "eta0" => 0.08,
        "etab" => -0.07,
        "pclm" => 1.3,
        "pdiblc1" => 0.39,
        "pdiblc2" => 0.0086,
        "pscbe1" => 4.24e8,
        "pscbe2" => 1.0e-5,
        "wr" => 1.0,
        "beta0" => 30.0,
        "elm" => 5.0,
        "ckappa" => 0.6,
        "clc" => 0.1e-6,
        "cle" => 0.6,
        "vfbcv" => -1.0,
        "acde" => 1.0,
        "moin" => 15.0,
        "noff" => 1.0,
        _ => 0.0,
    }
}

/// Noise parameters (b3noi.c); NOIA/B/C default by polarity.
const NOISE_PARAMS: &[&str] = &[
    "noimod", "kf", "af", "ef", "em", "noia", "noib", "noic", "lintnoi",
];

/// Accepted parameters without effect here (warnings, binning ranges,
/// ACM-only geometry, safe operating area).
const IGNORED: &[&str] = &[
    "level", "version", "acnqsmod", "paramchk", "calcacm", "lmin", "lmax", "wmin", "wmax", "hdif",
    "ldif", "ld", "rd", "rs", "rdc", "rsc", "wmlt", "vgs_max", "vgd_max", "vgb_max", "vds_max",
    "vbs_max", "vbd_max", "vgsr_max", "vgdr_max", "vgbr_max", "vbsr_max", "vbdr_max",
];

/// A BSIM3 `.model` card with defaults applied.
#[derive(Debug, Clone, PartialEq)]
pub struct Bsim3Model {
    pub name: String,
    /// +1 for NMOS, -1 for PMOS.
    pub polarity: f64,
    p: HashMap<String, f64>,
    given: HashSet<String>,
}

/// Defaults that depend on other parameters (b3set.c), for those not
/// `given`, except `keep`.
fn derive_defaults(p: &mut HashMap<String, f64>, given: &HashSet<String>, keep: Option<&str>) {
    let free = |k: &str| !given.contains(k) && keep != Some(k);
    let derived = [
        ("toxm", "tox"),
        ("dsub", "drout"),
        ("llc", "ll"),
        ("lwc", "lw"),
        ("lwlc", "lwl"),
        ("wlc", "wl"),
        ("wwc", "ww"),
        ("wwlc", "wwl"),
        ("dwc", "wint"),
        ("dlc", "lint"),
        ("cjswg", "cjsw"),
        ("pbswg", "pbsw"),
        ("mjswg", "mjsw"),
    ];
    for (k, from) in derived {
        if free(k) {
            let v = p[from];
            p.insert(k.to_string(), v);
        }
    }
    let tox = p["tox"];
    let cox = EPSOX / tox;
    if free("cf") {
        p.insert("cf".into(), 2.0 * EPSOX / PI * (1.0 + 0.4e-6 / tox).ln());
    }
    for (ov, side) in [("cgdo", "cgdl"), ("cgso", "cgsl")] {
        if free(ov) {
            let v = if given.contains("dlc") && p["dlc"] > 0.0 {
                p["dlc"] * cox - p[side]
            } else {
                0.6 * p["xj"] * cox
            };
            p.insert(ov.into(), v);
        }
    }
    if free("cgbo") {
        let v = 2.0 * p["dwc"] * cox;
        p.insert("cgbo".into(), v);
    }
}

impl Bsim3Model {
    pub fn from_card(card: &ModelCard, warnings: &mut Vec<String>) -> Result<Bsim3Model, String> {
        let nmos = card.kind != ModelType::Pmos;
        let mut p: HashMap<String, f64> = HashMap::new();
        let mut given = HashSet::new();
        let alias = |k: &str| -> String {
            // vtho = vth0, also for the L/W/P forms.
            if let Some(stem) = k.strip_suffix("vtho") {
                if stem.is_empty() || ["l", "w", "p"].contains(&stem) {
                    return format!("{}vth0", stem);
                }
            }
            k.to_string()
        };
        let is_binned = |k: &str| {
            BINNED.contains(&k)
                || (k.len() > 1
                    && matches!(k.as_bytes()[0], b'l' | b'w' | b'p')
                    && BINNED.contains(&&k[1..]))
        };
        let known_model = |k: &str| {
            MODEL_DEFAULTS.iter().any(|(n, _)| *n == k)
                || NOISE_PARAMS.contains(&k)
                || [
                    "toxm", "dlc", "dwc", "llc", "lwc", "lwlc", "wlc", "wwc", "wwlc", "cgso",
                    "cgdo", "cgbo", "cjswg", "pbswg", "mjswg",
                ]
                .contains(&k)
        };
        for (k, v) in &card.params {
            let k = alias(k);
            if is_binned(&k) || known_model(&k) {
                let mut v = *v;
                // Doping given in 1/m^3 is converted to 1/cm^3 (b3mpar.c).
                let base = if BINNED.contains(&k.as_str()) {
                    k.as_str()
                } else {
                    &k[1..]
                };
                let bare = base == k.as_str();
                if base == "nch" && v > 1.0e20 {
                    v *= 1e-6;
                }
                if base == "ngate" && v > if bare { 1.000001e24 } else { 1.0e23 } {
                    v *= 1e-6;
                }
                p.insert(k.clone(), v);
                given.insert(k);
            } else if !IGNORED.contains(&k.as_str()) {
                warnings.push(format!(
                    "model '{}': parameter '{}' is not supported and was ignored",
                    card.name, k
                ));
            }
        }
        for &(k, v) in MODEL_DEFAULTS {
            p.entry(k.to_string()).or_insert(v);
        }
        let (noia, noib, noic) = if nmos {
            (1e20, 5e4, -1.4e-12)
        } else {
            (9.9e18, 2.4e3, 1.4e-12)
        };
        for (k, v) in [
            ("noimod", 1.0),
            ("kf", 0.0),
            ("af", 1.0),
            ("ef", 1.0),
            ("em", 4.1e7),
            ("noia", noia),
            ("noib", noib),
            ("noic", noic),
            ("lintnoi", 0.0),
        ] {
            p.entry(k.to_string()).or_insert(v);
        }
        if !(1.0..=6.0).contains(&p["noimod"]) || p["noimod"].fract() != 0.0 {
            return Err(format!(
                "model '{}': NOIMOD={} is not valid",
                card.name, p["noimod"]
            ));
        }
        let mobmod = p["mobmod"];
        for k in BINNED {
            p.entry(k.to_string())
                .or_insert_with(|| binned_default(k, nmos, mobmod));
        }
        derive_defaults(&mut p, &given, None);
        // TNOM in kelvin; NaN (not given) takes the circuit's TNOM.
        let tnom = p["tnom"] + 273.15;
        p.insert("tnom".into(), tnom);

        if p["nqsmod"] != 0.0 {
            return Err(format!(
                "model '{}': NQSMOD={} (non-quasi-static model) is not supported",
                card.name, p["nqsmod"]
            ));
        }
        if p["acm"] != 0.0 {
            return Err(format!(
                "model '{}': ACM={} junction models are not supported",
                card.name, p["acm"]
            ));
        }
        let capmod = p["capmod"];
        if ![0.0, 1.0, 2.0, 3.0].contains(&capmod) {
            return Err(format!(
                "model '{}': CAPMOD={} is not valid",
                card.name, capmod
            ));
        }
        if ![1.0, 2.0, 3.0].contains(&mobmod) {
            return Err(format!(
                "model '{}': MOBMOD={} is not valid",
                card.name, mobmod
            ));
        }
        if let Some(&(_, version)) = card.params.iter().find(|(k, _)| k == "version") {
            if (version - 3.3).abs() > 1e-9 {
                warnings.push(format!(
                    "model '{}': VERSION={} requested; the BSIM3v3.3.0 equations are used",
                    card.name, version
                ));
            }
        }
        Ok(Bsim3Model {
            name: card.name.clone(),
            polarity: if nmos { 1.0 } else { -1.0 },
            p,
            given,
        })
    }

    /// Every numeric parameter with the value the model uses it at (TNOM
    /// in kelvin, NaN when not given). Left out are model selectors, and
    /// the defaults of VTH0 and NCH where the model derives them from other
    /// parameters instead.
    pub fn values(&self) -> impl Iterator<Item = (&str, f64)> {
        const SELECTORS: &[&str] = &[
            "mobmod", "binunit", "capmod", "nqsmod", "acm", "xpart", "noimod",
        ];
        self.p
            .iter()
            .map(|(k, v)| (k.as_str(), *v))
            .filter(|(k, _)| {
                let derived = match *k {
                    "vth0" => !self.g("vth0"),
                    "nch" => !self.g("nch") && self.g("gamma1"),
                    _ => false,
                };
                !derived && !SELECTORS.contains(k)
            })
    }

    /// Whether the card gives parameter `k`.
    pub fn is_given(&self, k: &str) -> bool {
        self.g(k)
    }

    /// Change the value of a parameter the card does not give, without
    /// making it a given one: that would change how other parameters are
    /// derived (a given K1 turns off the doping-based K1 and K2, a given
    /// DLC changes the default of CGDO, ...). Defaults that follow `k`
    /// (DSUB follows DROUT) do change. The device must then be rebuilt with
    /// [`Bsim3::at_temp`].
    pub fn set_default(&mut self, k: &str, v: f64) {
        self.p.insert(k.to_string(), v);
        derive_defaults(&mut self.p, &self.given, Some(k));
    }

    fn g(&self, k: &str) -> bool {
        self.given.contains(k)
    }

    fn v(&self, k: &str) -> f64 {
        self.p.get(k).copied().unwrap_or(0.0)
    }
}

/// Instance parameters of a BSIM3 MOSFET line.
#[derive(Debug, Clone, PartialEq)]
pub struct Bsim3Instance {
    pub l: f64,
    pub w: f64,
    pub ad: f64,
    pub as_: f64,
    pub pd: f64,
    pub ps: f64,
    pub nrd: f64,
    pub nrs: f64,
    pub m: f64,
    pub delvto: f64,
    pub mulu0: f64,
}

impl Default for Bsim3Instance {
    fn default() -> Self {
        Bsim3Instance {
            l: 5e-6,
            w: 5e-6,
            ad: 0.0,
            as_: 0.0,
            pd: 0.0,
            ps: 0.0,
            nrd: 1.0,
            nrs: 1.0,
            m: 1.0,
            delvto: 0.0,
            mulu0: 1.0,
        }
    }
}

/// Everything the load equations need, after binning and temperature
/// scaling (ngspice's `bsim3SizeDependParam` plus model and instance
/// temperature values).
#[derive(Debug, Clone, PartialEq)]
struct Params {
    capmod: u8,
    mobmod: u8,
    xpart: f64,
    tox: f64,
    cox: f64,
    vtm: f64,
    factor1: f64,
    temp_ratio_m1: f64,
    /// Device temperature (K), for thermal noise.
    temp: f64,
    leff: f64,
    weff: f64,
    leff_cv: f64,
    weff_cv: f64,
    // Binned, temperature-adjusted parameters.
    cdsc: f64,
    cdscb: f64,
    cdscd: f64,
    cit: f64,
    nfactor: f64,
    xj: f64,
    vsattemp: f64,
    a0: f64,
    ags: f64,
    a1: f64,
    a2: f64,
    keta: f64,
    ngate: f64,
    k1: f64,
    k2: f64,
    k1ox: f64,
    k2ox: f64,
    k3: f64,
    k3b: f64,
    kt1: f64,
    kt1l: f64,
    kt2: f64,
    w0: f64,
    nlx: f64,
    dvt0: f64,
    dvt1: f64,
    dvt2: f64,
    dvt0w: f64,
    dvt1w: f64,
    dvt2w: f64,
    ua: f64,
    ub: f64,
    uc: f64,
    u0temp: f64,
    voff: f64,
    delta: f64,
    rds0: f64,
    prwg: f64,
    prwb: f64,
    eta0: f64,
    etab: f64,
    pclm: f64,
    pdiblb: f64,
    pscbe1: f64,
    pscbe2: f64,
    pvag: f64,
    dwg: f64,
    dwb: f64,
    b0: f64,
    b1: f64,
    alpha0: f64,
    alpha1: f64,
    beta0: f64,
    cgsl: f64,
    cgdl: f64,
    ckappa: f64,
    acde: f64,
    moin: f64,
    noff: f64,
    voffcv: f64,
    vfbcv: f64,
    abulk_cv_factor: f64,
    cgso: f64,
    cgdo: f64,
    cgbo: f64,
    phi: f64,
    sqrt_phi: f64,
    phis3: f64,
    xdep0: f64,
    litl: f64,
    vbi: f64,
    cdep0: f64,
    ldeb: f64,
    vbsc: f64,
    theta0vb0: f64,
    theta_rout: f64,
    // Instance values.
    vth0: f64,
    vfb: f64,
    vfbzb: f64,
    // Junctions.
    nvtm: f64,
    is_s: f64,
    is_d: f64,
    ijth: f64,
    vjsm: f64,
    is_evjsm: f64,
    vjdm: f64,
    is_evjdm: f64,
    czbd: f64,
    czbdsw: f64,
    czbdswg: f64,
    czbs: f64,
    czbssw: f64,
    czbsswg: f64,
    mj: f64,
    mjsw: f64,
    mjswg: f64,
    phib: f64,
    phibsw: f64,
    phibswg: f64,
    m: f64,
    polarity: f64,
}

/// A BSIM3 MOSFET instance: `Mname d g s b model [L=] [W=] [AD=] [AS=]
/// [PD=] [PS=] [NRD=] [NRS=] [M=] [DELVTO=] [MULU0=]`.
#[derive(Debug, Clone, PartialEq)]
pub struct Bsim3 {
    pub model: Bsim3Model,
    pub inst: Bsim3Instance,
    p: Params,
}

const DT: usize = 0;
const GT: usize = 1;
const ST: usize = 2;
const BT: usize = 3;

/// Value of `x` replaced by `v`, keeping the derivatives (ngspice clamps
/// some quantities without changing their derivatives).
fn with_value(x: D, v: f64) -> D {
    Dual { v, d: x.d }
}

fn c(v: f64) -> D {
    D::cst(v)
}

impl Bsim3 {
    /// Size- and temperature-dependent parameters (b3temp.c) for `inst`.
    pub fn new(model: Bsim3Model, inst: Bsim3Instance) -> Result<Bsim3, String> {
        Bsim3::new_at(model, inst, TNOM, TNOM)
    }

    /// This device (built from its nominal card) at `temp` kelvin; `tnom`
    /// is the circuit's nominal temperature, used when the card has no
    /// TNOM.
    pub fn at_temp(&self, temp: f64, tnom: f64) -> Result<Bsim3, String> {
        Bsim3::new_at(self.model.clone(), self.inst.clone(), temp, tnom)
    }

    /// [`Bsim3::new`] at device temperature `temp` (K), with `tnom_default`
    /// for a card without TNOM.
    pub fn new_at(
        model: Bsim3Model,
        inst: Bsim3Instance,
        temp: f64,
        tnom_default: f64,
    ) -> Result<Bsim3, String> {
        let m = &model;
        let tnom = if m.v("tnom").is_nan() {
            tnom_default
        } else {
            m.v("tnom")
        };
        let t_ratio = temp / tnom;
        let tox = m.v("tox");
        let cox = EPSOX / tox;
        let toxm = m.v("toxm");
        let factor1 = (EPSSI / EPSOX * tox).sqrt();
        let vtm0 = KBOQ * tnom;
        let eg0 = 1.16 - 7.02e-4 * tnom * tnom / (tnom + 1108.0);
        let ni = 1.45e10
            * (tnom / 300.15)
            * (tnom / 300.15).sqrt()
            * (21.5565981 - eg0 / (2.0 * vtm0)).exp();
        let vtm = KBOQ * temp;
        let eg = 1.16 - 7.02e-4 * temp * temp / (temp + 1108.0);
        let nj = m.v("nj");
        let (mut js_t, mut jsw_t) = (m.v("js"), m.v("jsw"));
        if temp != tnom {
            let t0 = eg0 / vtm0 - eg / vtm + m.v("xti") * (temp / tnom).ln();
            let t1 = (t0 / nj).exp();
            js_t *= t1;
            jsw_t *= t1;
        }
        js_t = js_t.max(0.0);
        jsw_t = jsw_t.max(0.0);
        let del_temp = temp - tnom;
        let scale_cap = |cj: f64, tc: f64| {
            let t0 = tc * del_temp;
            if t0 >= -1.0 {
                cj * (1.0 + t0)
            } else {
                0.0
            }
        };
        let cj_t = scale_cap(m.v("cj"), m.v("tcj"));
        let cjsw_t = scale_cap(m.v("cjsw"), m.v("tcjsw"));
        let cjswg_t = scale_cap(m.v("cjswg"), m.v("tcjswg"));
        let phib = (m.v("pb").max(0.1) - m.v("tpb") * del_temp).max(0.01);
        let phibsw = (m.v("pbsw").max(0.1) - m.v("tpbsw") * del_temp).max(0.01);
        let phibswg = (m.v("pbswg").max(0.1) - m.v("tpbswg") * del_temp).max(0.01);

        // Effective geometry.
        let (l, w) = (inst.l, inst.w);
        let t0 = l.powf(m.v("lln"));
        let t1 = w.powf(m.v("lwn"));
        let dl = m.v("lint") + m.v("ll") / t0 + m.v("lw") / t1 + m.v("lwl") / (t0 * t1);
        let dlc = m.v("dlc") + m.v("llc") / t0 + m.v("lwc") / t1 + m.v("lwlc") / (t0 * t1);
        let t2 = l.powf(m.v("wln"));
        let t3 = w.powf(m.v("wwn"));
        let dw = m.v("wint") + m.v("wl") / t2 + m.v("ww") / t3 + m.v("wwl") / (t2 * t3);
        let dwc = m.v("dwc") + m.v("wlc") / t2 + m.v("wwc") / t3 + m.v("wwlc") / (t2 * t3);
        let leff = l + m.v("xl") - 2.0 * dl;
        let weff = w + m.v("xw") - 2.0 * dw;
        let leff_cv = l + m.v("xl") - 2.0 * dlc;
        let weff_cv = w + m.v("xw") - 2.0 * dwc;
        for (v, what) in [
            (leff, "channel length"),
            (weff, "channel width"),
            (leff_cv, "channel length for C-V"),
            (weff_cv, "channel width for C-V"),
        ] {
            if v <= 0.0 {
                return Err(format!("effective {} <= 0 (model '{}')", what, m.name));
            }
        }
        let (inv_l, inv_w, inv_lw) = if m.v("binunit") == 1.0 {
            (1e-6 / leff, 1e-6 / weff, 1e-12 / (leff * weff))
        } else {
            (1.0 / leff, 1.0 / weff, 1.0 / (leff * weff))
        };
        let b = |k: &str| {
            m.v(k)
                + m.v(&format!("l{}", k)) * inv_l
                + m.v(&format!("w{}", k)) * inv_w
                + m.v(&format!("p{}", k)) * inv_lw
        };

        let abulk_cv_factor = 1.0 + (b("clc") / leff_cv).powf(b("cle"));
        let t0 = t_ratio - 1.0;
        let ua = b("ua") + b("ua1") * t0;
        let ub = b("ub") + b("ub1") * t0;
        let uc = b("uc") + b("uc1") * t0;
        let mut u0 = b("u0");
        if u0 > 1.0 {
            u0 /= 1.0e4;
        }
        let u0temp = u0 * t_ratio.powf(b("ute"));
        let vsattemp = b("vsat") - b("at") * t0;
        let rds0 = (b("rdsw") + b("prt") * t0) / (weff * 1e6).powf(b("wr"));
        let cf = b("cf");
        let cgdo = (m.v("cgdo") + cf) * weff_cv;
        let cgso = (m.v("cgso") + cf) * weff_cv;
        let cgbo = m.v("cgbo") * leff_cv;

        let mut npeak = b("nch");
        if !m.g("nch") && m.g("gamma1") {
            let t0 = b("gamma1") * cox;
            npeak = 3.021e22 * t0 * t0;
        }
        let phi = 2.0 * vtm0 * (npeak / ni).ln();
        let sqrt_phi = phi.sqrt();
        let phis3 = sqrt_phi * phi;
        let xdep0 = (2.0 * EPSSI / (CHARGE_Q * npeak * 1.0e6)).sqrt() * sqrt_phi;
        let litl = (3.0 * b("xj") * tox).sqrt();
        let vbi = vtm0 * (1.0e20 * npeak / (ni * ni)).ln();
        let cdep0 = (CHARGE_Q * EPSSI * npeak * 1.0e6 / 2.0 / phi).sqrt();
        let ldeb = (EPSSI * vtm0 / (CHARGE_Q * npeak * 1.0e6)).sqrt() / 3.0;
        let acde = b("acde") * (npeak / 2.0e16).powf(-0.25);

        let (mut k1, mut k2) = (b("k1"), b("k2"));
        let mut vbm = b("vbm");
        if m.g("k1") || m.g("k2") {
            if !m.g("k1") {
                k1 = 0.53;
            }
            if !m.g("k2") {
                k2 = -0.0186;
            }
        } else {
            let mut vbx = b("vbx");
            if !m.g("vbx") {
                vbx = phi - 7.7348e-4 * npeak * b("xt") * b("xt");
            }
            if vbx > 0.0 {
                vbx = -vbx;
            }
            if vbm > 0.0 {
                vbm = -vbm;
            }
            let gamma1 = if m.g("gamma1") {
                b("gamma1")
            } else {
                5.753e-12 * npeak.sqrt() / cox
            };
            let gamma2 = if m.g("gamma2") {
                b("gamma2")
            } else {
                5.753e-12 * b("nsub").sqrt() / cox
            };
            let t0 = gamma1 - gamma2;
            let t1 = (phi - vbx).sqrt() - sqrt_phi;
            let t2 = (phi * (phi - vbm)).sqrt() - phi;
            k2 = t0 * t1 / (2.0 * t2 + vbm);
            k1 = gamma2 - 2.0 * k2 * (phi - vbm).sqrt();
        }
        let mut vbsc = if k2 < 0.0 {
            let t0 = 0.5 * k1 / k2;
            (0.9 * (phi - t0 * t0)).clamp(-30.0, -3.0)
        } else {
            -30.0
        };
        if vbsc > vbm {
            vbsc = vbm;
        }
        let pol = m.polarity;
        let mut vfb = b("vfb");
        let mut vth0 = b("vth0");
        if !m.g("vfb") {
            vfb = if m.g("vth0") {
                pol * vth0 - phi - k1 * sqrt_phi
            } else {
                -1.0
            };
        }
        if !m.g("vth0") {
            vth0 = pol * (vfb + phi + k1 * sqrt_phi);
        }
        let k1ox = k1 * tox / toxm;
        let k2ox = k2 * tox / toxm;
        let t1 = (EPSSI / EPSOX * tox * xdep0).sqrt();
        let t0 = (-0.5 * b("dsub") * leff / t1).exp();
        let theta0vb0 = t0 + 2.0 * t0 * t0;
        let t0 = (-0.5 * b("drout") * leff / t1).exp();
        let t2 = t0 + 2.0 * t0 * t0;
        let theta_rout = b("pdiblc1") * t2 + b("pdiblc2");

        // vfbzb: flat band voltage at zero bias for the C-V models.
        let tmp = xdep0.sqrt();
        let tmp1 = vbi - phi;
        let tmp2 = factor1 * tmp;
        let exp_term = |t0: f64| {
            let t1 = if t0 > -EXP_THRESHOLD {
                t0.exp()
            } else {
                MIN_EXP
            };
            t1 * (1.0 + 2.0 * t1)
        };
        let t2 = b("dvt0w") * exp_term(-0.5 * b("dvt1w") * weff * leff / tmp2) * tmp1;
        let t3 = b("dvt0") * exp_term(-0.5 * b("dvt1") * leff / tmp2) * tmp1;
        let t4 = tox * phi / (weff + b("w0"));
        let t0 = (1.0 + b("nlx") / leff).sqrt();
        let t5 = k1ox * (t0 - 1.0) * sqrt_phi + (b("kt1") + b("kt1l") / leff) * (t_ratio - 1.0);
        let tmp3 = pol * vth0 - t2 - t3 + b("k3") * t4 + t5;
        let vfbzb = tmp3 - phi - k1 * sqrt_phi;

        // Bulk junctions.
        let nvtm = vtm * nj;
        let sat = |area: f64, perim: f64| {
            if area <= 0.0 && perim <= 0.0 {
                1.0e-14
            } else {
                area * js_t + perim * jsw_t
            }
        };
        let is_s = sat(inst.as_, inst.ps);
        let is_d = sat(inst.ad, inst.pd);
        let ijth = m.v("ijth");
        let lim = |is: f64| {
            if is > 0.0 && ijth > 0.0 {
                let vj = nvtm * (ijth / is + 1.0).ln();
                (vj, is * (vj / nvtm).exp())
            } else {
                (0.0, 0.0)
            }
        };
        let (vjsm, is_evjsm) = lim(is_s);
        let (vjdm, is_evjdm) = lim(is_d);
        let side = |perim: f64| {
            if perim < weff {
                (0.0, cjswg_t * perim)
            } else {
                (cjsw_t * (perim - weff), cjswg_t * weff)
            }
        };
        let (czbdsw, czbdswg) = side(inst.pd);
        let (czbssw, czbsswg) = side(inst.ps);

        let p = Params {
            capmod: m.v("capmod") as u8,
            mobmod: m.v("mobmod") as u8,
            xpart: m.v("xpart"),
            tox,
            cox,
            vtm,
            factor1,
            temp_ratio_m1: temp / tnom - 1.0,
            temp,
            leff,
            weff,
            leff_cv,
            weff_cv,
            cdsc: b("cdsc"),
            cdscb: b("cdscb"),
            cdscd: b("cdscd"),
            cit: b("cit"),
            nfactor: b("nfactor"),
            xj: b("xj"),
            vsattemp,
            a0: b("a0"),
            ags: b("ags"),
            a1: b("a1"),
            a2: b("a2"),
            keta: b("keta"),
            ngate: b("ngate"),
            k1,
            k2,
            k1ox,
            k2ox,
            k3: b("k3"),
            k3b: b("k3b"),
            kt1: b("kt1"),
            kt1l: b("kt1l"),
            kt2: b("kt2"),
            w0: b("w0"),
            nlx: b("nlx"),
            dvt0: b("dvt0"),
            dvt1: b("dvt1"),
            dvt2: b("dvt2"),
            dvt0w: b("dvt0w"),
            dvt1w: b("dvt1w"),
            dvt2w: b("dvt2w"),
            ua,
            ub,
            uc,
            u0temp: u0temp * inst.mulu0,
            voff: b("voff"),
            delta: b("delta"),
            rds0,
            prwg: b("prwg"),
            prwb: b("prwb"),
            eta0: b("eta0"),
            etab: b("etab"),
            pclm: b("pclm"),
            pdiblb: b("pdiblcb"),
            pscbe1: b("pscbe1"),
            pscbe2: b("pscbe2"),
            pvag: b("pvag"),
            dwg: b("dwg"),
            dwb: b("dwb"),
            b0: b("b0"),
            b1: b("b1"),
            alpha0: b("alpha0"),
            alpha1: b("alpha1"),
            beta0: b("beta0"),
            cgsl: b("cgsl"),
            cgdl: b("cgdl"),
            ckappa: b("ckappa"),
            acde,
            moin: b("moin"),
            noff: b("noff"),
            voffcv: b("voffcv"),
            vfbcv: b("vfbcv"),
            abulk_cv_factor,
            cgso,
            cgdo,
            cgbo,
            phi,
            sqrt_phi,
            phis3,
            xdep0,
            litl,
            vbi,
            cdep0,
            ldeb,
            vbsc,
            theta0vb0,
            theta_rout,
            vth0: vth0 + inst.delvto,
            vfb: vfb + pol * inst.delvto,
            vfbzb: vfbzb + pol * inst.delvto,
            nvtm,
            is_s,
            is_d,
            ijth,
            vjsm,
            is_evjsm,
            vjdm,
            is_evjdm,
            czbd: cj_t * inst.ad,
            czbdsw,
            czbdswg,
            czbs: cj_t * inst.as_,
            czbssw,
            czbsswg,
            mj: m.v("mj"),
            mjsw: m.v("mjsw"),
            mjswg: m.v("mjswg"),
            phib,
            phibsw,
            phibswg,
            m: inst.m,
            polarity: pol,
        };
        Ok(Bsim3 { model, inst, p })
    }

    /// Drain and source series resistances (RSH times NRD / NRS, shared by
    /// the M parallel devices).
    pub fn series_resistances(&self) -> (f64, f64) {
        let rsh = self.model.v("rsh");
        (
            rsh * self.inst.nrd / self.inst.m,
            rsh * self.inst.nrs / self.inst.m,
        )
    }

    /// Bulk junction current for the junction voltage `v` (b3ld.c).
    fn junction(&self, v: D, is: f64, vjm: f64, is_evjm: f64) -> D {
        let p = &self.p;
        if is <= 0.0 {
            GMIN * v
        } else if p.ijth == 0.0 || v.v < vjm {
            is * ((v / p.nvtm).exp() - 1.0) + GMIN * v
        } else {
            let t0 = is_evjm / p.nvtm;
            is_evjm - is + t0 * (v - vjm) + GMIN * v
        }
    }

    /// Junction depletion charge (bottom, sidewall and gate-edge sidewall).
    fn junction_charge(&self, v: D, czb: f64, czsw: f64, czswg: f64) -> D {
        let p = &self.p;
        let parts = [
            (czb, p.phib, p.mj),
            (czsw, p.phibsw, p.mjsw),
            (czswg, p.phibswg, p.mjswg),
        ];
        if v.v < 0.0 {
            let mut q = c(0.0);
            for (cz, pb, mj) in parts {
                if cz > 0.0 {
                    let arg = 1.0 - v / pb;
                    let sarg = if mj == 0.5 {
                        1.0 / arg.sqrt()
                    } else {
                        (-mj * arg.ln()).exp()
                    };
                    q = q + pb * cz * (1.0 - arg * sarg) / (1.0 - mj);
                }
            }
            q
        } else {
            // Forward bias: linear capacitance continued with its slope.
            let t0 = czb + czsw + czswg;
            let t1 =
                v * (czb * p.mj / p.phib + czsw * p.mjsw / p.phibsw + czswg * p.mjswg / p.phibswg);
            v * (t0 + 0.5 * t1)
        }
    }

    /// Threshold voltage (the `von` used for limiting) at internal-frame
    /// terminal voltages.
    pub fn threshold(&self, vgs: f64, vds: f64, vbs: f64) -> f64 {
        let (vgs, vds, vbs) = (c(vgs), c(vds), c(vbs));
        let (_, vds_m, vbs_m) = if vds.v >= 0.0 {
            (vgs, vds, vbs)
        } else {
            (vgs - vds, -vds, vbs - vds)
        };
        self.core(c(0.0), vds_m, vbs_m, false).vth.v
    }

    /// The channel model in the device's current orientation (`vds >= 0`):
    /// drain current, substrate current and, with `charges`, the intrinsic
    /// gate, bulk and drain charges.
    fn core(&self, vgs: D, vds: D, vbs: D, charges: bool) -> Core {
        let p = &self.p;
        let pol = p.polarity;
        let leff = p.leff;
        let vtm = p.vtm;

        let t0 = vbs - p.vbsc - 0.001;
        let t1 = (t0 * t0 - 0.004 * p.vbsc).sqrt();
        let mut vbseff = p.vbsc + 0.5 * (t0 + t1);
        if vbseff.v < vbs.v {
            vbseff = with_value(vbseff, vbs.v);
        }
        let (phis, sqrt_phis) = if vbseff.v > 0.0 {
            let t0 = p.phi / (p.phi + vbseff);
            (p.phi * t0, p.phis3 / (p.phi + 0.5 * vbseff))
        } else {
            let phis = p.phi - vbseff;
            (phis, phis.sqrt())
        };
        let xdep = p.xdep0 * sqrt_phis / p.sqrt_phi;

        // Threshold voltage.
        let t3 = xdep.sqrt();
        let v0 = p.vbi - p.phi;
        let smooth = |t0: D| {
            if t0.v >= -0.5 {
                1.0 + t0
            } else {
                let t4 = 1.0 / (3.0 + 8.0 * t0);
                (1.0 + 3.0 * t0) * t4
            }
        };
        let lt1 = p.factor1 * t3 * smooth(p.dvt2 * vbseff);
        let ltw = p.factor1 * t3 * smooth(p.dvt2w * vbseff);
        let exp_term = |t0: D| {
            if t0.v > -EXP_THRESHOLD {
                let t1 = t0.exp();
                t1 * (1.0 + 2.0 * t1)
            } else {
                c(MIN_EXP * (1.0 + 2.0 * MIN_EXP))
            }
        };
        let theta0 = exp_term(-0.5 * p.dvt1 * leff / lt1);
        let delt_vth = p.dvt0 * theta0 * v0;
        let t2 = p.dvt0w * exp_term(-0.5 * p.dvt1w * p.weff * leff / ltw) * v0;
        let temp_ratio = p.temp_ratio_m1;
        let t0 = (1.0 + p.nlx / leff).sqrt();
        let t1 = p.k1ox * (t0 - 1.0) * p.sqrt_phi
            + (p.kt1 + p.kt1l / leff + p.kt2 * vbseff) * temp_ratio;
        let tmp2 = p.tox * p.phi / (p.weff + p.w0);
        let mut t3 = p.eta0 + p.etab * vbseff;
        if t3.v < 1.0e-4 {
            let t9 = 1.0 / (3.0 - 2.0e4 * t3);
            t3 = (2.0e-4 - t3) * t9;
        }
        let dibl_sft = t3 * p.theta0vb0 * vds;
        let vth =
            pol * p.vth0 - p.k1 * p.sqrt_phi + p.k1ox * sqrt_phis - p.k2ox * vbseff - delt_vth - t2
                + (p.k3 + p.k3b * vbseff) * tmp2
                + t1
                - dibl_sft;

        // Subthreshold swing factor n.
        let tmp2 = p.nfactor * EPSSI / xdep;
        let tmp3 = p.cdsc + p.cdscb * vbseff + p.cdscd * vds;
        let tmp4 = (tmp2 + tmp3 * theta0 + p.cit) / p.cox;
        let n = if tmp4.v >= -0.5 {
            1.0 + tmp4
        } else {
            let t0 = 1.0 / (3.0 + 8.0 * tmp4);
            (1.0 + 3.0 * tmp4) * t0
        };

        // Poly gate depletion.
        let t0 = p.vfb + p.phi;
        let vgs_eff = if p.ngate > 1.0e18 && p.ngate < 1.0e25 && vgs.v > t0 {
            let t1 = 1.0e6 * CHARGE_Q * EPSSI * p.ngate / (p.cox * p.cox);
            let t4 = (1.0 + 2.0 * (vgs - t0) / t1).sqrt();
            let t2 = t1 * (t4 - 1.0);
            let t3 = 0.5 * t2 * t2 / t1;
            let t7 = 1.12 - t3 - 0.05;
            let t6 = (t7 * t7 + 0.224).sqrt();
            let t5 = 1.12 - 0.5 * (t7 + t6);
            vgs - t5
        } else {
            vgs
        };

        // Effective Vgst.
        let vgst = vgs_eff - vth;
        let t10 = 2.0 * n * vtm;
        let vgst_nvt = vgst / t10;
        let exp_arg = (2.0 * p.voff - vgst) / t10;
        let vgsteff = if vgst_nvt.v > EXP_THRESHOLD {
            vgst
        } else if exp_arg.v > EXP_THRESHOLD {
            let t0 = (vgst - p.voff) / (n * vtm);
            vtm * p.cdep0 / p.cox * t0.exp()
        } else {
            let exp_vgst = vgst_nvt.exp();
            let t1 = t10 * (1.0 + exp_vgst).ln();
            let t2 = 1.0 + t10 * (p.cox / (vtm * p.cdep0)) * exp_arg.exp();
            t1 / t2
        };

        // Effective channel geometry and source/drain resistance.
        let t9 = sqrt_phis - p.sqrt_phi;
        let mut weff = p.weff - 2.0 * (p.dwg * vgsteff + p.dwb * t9);
        if weff.v < 2.0e-8 {
            let t0 = 1.0 / (6.0e-8 - 2.0 * weff);
            weff = 2.0e-8 * (4.0e-8 - weff) * t0;
        }
        let t0 = p.prwg * vgsteff + p.prwb * t9;
        let rds = if t0.v >= -0.9 {
            p.rds0 * (1.0 + t0)
        } else {
            let t1 = 1.0 / (17.0 + 20.0 * t0);
            p.rds0 * (0.8 + t0) * t1
        };

        // Abulk.
        let t1 = 0.5 * p.k1ox / sqrt_phis;
        let t9 = (p.xj * xdep).sqrt();
        let tmp1 = leff + 2.0 * t9;
        let t5 = leff / tmp1;
        let tmp2 = p.a0 * t5;
        let tmp4 = p.b0 / (p.weff + p.b1);
        let t2 = tmp2 + tmp4;
        let t7 = t5 * t5 * t5;
        let mut abulk0 = 1.0 + t1 * t2;
        let t8 = p.ags * p.a0 * t7;
        let mut abulk = abulk0 - t1 * t8 * vgsteff;
        if abulk0.v < 0.1 {
            let t9 = 1.0 / (3.0 - 20.0 * abulk0);
            abulk0 = (0.2 - abulk0) * t9;
        }
        if abulk.v < 0.1 {
            let t9 = 1.0 / (3.0 - 20.0 * abulk);
            abulk = (0.2 - abulk) * t9;
        }
        let t2 = p.keta * vbseff;
        let t0 = if t2.v >= -0.9 {
            1.0 / (1.0 + t2)
        } else {
            let t1 = 1.0 / (0.8 + t2);
            (17.0 + 20.0 * t2) * t1
        };
        let abulk = abulk * t0;
        let abulk0 = abulk0 * t0;

        // Mobility.
        let t5 = match p.mobmod {
            1 => {
                let t0 = vgsteff + vth + vth;
                let t2 = p.ua + p.uc * vbseff;
                let t3 = t0 / p.tox;
                t3 * (t2 + p.ub * t3)
            }
            2 => vgsteff / p.tox * (p.ua + p.uc * vbseff + p.ub * vgsteff / p.tox),
            _ => {
                let t0 = vgsteff + vth + vth;
                let t2 = 1.0 + p.uc * vbseff;
                let t3 = t0 / p.tox;
                let t4 = t3 * (p.ua + p.ub * t3);
                t4 * t2
            }
        };
        let denomi = if t5.v >= -0.8 {
            1.0 + t5
        } else {
            let t9 = 1.0 / (7.0 + 10.0 * t5);
            (0.6 + t5) * t9
        };
        let ueff = p.u0temp / denomi;

        // Saturation voltage.
        let wv_cox = weff * p.vsattemp * p.cox;
        let wv_cox_rds = wv_cox * rds;
        let esat = 2.0 * p.vsattemp / ueff;
        let esat_l = esat * leff;
        let lambda = if p.a1 == 0.0 {
            c(p.a2)
        } else if p.a1 > 0.0 {
            let t0 = 1.0 - p.a2;
            let t1 = t0 - p.a1 * vgsteff - 0.0001;
            let t2 = (t1 * t1 + 0.0004 * t0).sqrt();
            p.a2 + t0 - 0.5 * (t1 + t2)
        } else {
            let t1 = p.a2 + p.a1 * vgsteff - 0.0001;
            let t2 = (t1 * t1 + 0.0004 * p.a2).sqrt();
            0.5 * (t1 + t2)
        };
        let vgst2vtm = vgsteff + 2.0 * vtm;
        let vdsat = if rds.v == 0.0 && lambda.v == 1.0 {
            let t0 = 1.0 / (abulk * esat_l + vgst2vtm);
            esat_l * vgst2vtm * t0
        } else {
            let t9 = abulk * wv_cox_rds;
            let t7 = vgst2vtm * t9;
            let t6 = vgst2vtm * wv_cox_rds;
            let t0 = 2.0 * abulk * (t9 - 1.0 + 1.0 / lambda);
            let t1 = vgst2vtm * (2.0 / lambda - 1.0) + abulk * esat_l + 3.0 * t7;
            let t2 = vgst2vtm * (esat_l + 2.0 * t6);
            let t3 = (t1 * t1 - 2.0 * t0 * t2).sqrt();
            (t1 - t3) / t0
        };

        // Effective Vds.
        let t1 = vdsat - vds - p.delta;
        let t2 = (t1 * t1 + 4.0 * p.delta * vdsat).sqrt();
        let mut vdseff = vdsat - 0.5 * (t1 + t2);
        if vds.v == 0.0 {
            // ngspice zeroes Vdseff and its gate and bulk derivatives.
            vdseff = Dual {
                v: 0.0,
                d: [0.0, vdseff.d[1], 0.0],
            };
        }

        // Vasat.
        let tmp4 = 1.0 - 0.5 * abulk * vdsat / vgst2vtm;
        let t9 = wv_cox_rds * vgsteff;
        let t0 = esat_l + vdsat + 2.0 * t9 * tmp4;
        let t9 = wv_cox_rds * abulk;
        let t1 = 2.0 / lambda - 1.0 + t9;
        let vasat = t0 / t1;
        if vdseff.v > vds.v {
            vdseff = with_value(vdseff, vds.v);
        }
        let diff_vds = vds - vdseff;

        // Output resistance: channel length modulation, DIBL, SCBE.
        let vaclm = if p.pclm > 0.0 && diff_vds.v > 1.0e-10 {
            let t0 = 1.0 / (p.pclm * abulk * p.litl);
            let t2 = vgsteff / esat_l;
            let t1 = leff * (abulk + t2);
            t0 * t1 * diff_vds
        } else {
            c(MAX_EXP)
        };
        let vadibl = if p.theta_rout > 0.0 {
            let t8 = abulk * vdsat;
            let t0 = vgst2vtm * t8;
            let t1 = vgst2vtm + t8;
            let v = (vgst2vtm - t0 / t1) / p.theta_rout;
            let t7 = p.pdiblb * vbseff;
            if t7.v >= -0.9 {
                v / (1.0 + t7)
            } else {
                let t4 = 1.0 / (0.8 + t7);
                v * ((17.0 + 20.0 * t7) * t4)
            }
        } else {
            c(MAX_EXP)
        };
        let t8 = p.pvag / esat_l;
        let t9 = t8 * vgsteff;
        let t0 = if t9.v > -0.9 {
            1.0 + t9
        } else {
            let t1 = 1.0 / (17.0 + 20.0 * t9);
            (0.8 + t9) * t1
        };
        let t1 = vaclm * vadibl / (vaclm + vadibl);
        let va = vasat + t0 * t1;
        let vascbe = if p.pscbe2 > 0.0 {
            if diff_vds.v > p.pscbe1 * p.litl / EXP_THRESHOLD {
                let t0 = p.pscbe1 * p.litl / diff_vds;
                leff * t0.exp() / p.pscbe2
            } else {
                c(MAX_EXP * leff / p.pscbe2)
            }
        } else {
            c(MAX_EXP)
        };

        // Drain current.
        let cox_wov_l = p.cox * weff / leff;
        let beta = ueff * cox_wov_l;
        let t0 = 1.0 - 0.5 * abulk * vdseff / vgst2vtm;
        let fgche1 = vgsteff * t0;
        let t9 = vdseff / esat_l;
        let fgche2 = 1.0 + t9;
        let gche = beta * fgche1 / fgche2;
        let t0 = 1.0 + gche * rds;
        let idl = gche * vdseff / t0;
        let idsa = idl * (1.0 + diff_vds / va);
        let ids = idsa * (1.0 + diff_vds / vascbe);

        // Substrate current.
        let tmp = p.alpha0 + p.alpha1 * leff;
        let isub = if tmp <= 0.0 || p.beta0 <= 0.0 {
            c(0.0)
        } else {
            let t2 = tmp / leff;
            let t1 = if diff_vds.v > p.beta0 / EXP_THRESHOLD {
                let t0 = -p.beta0 / diff_vds;
                t2 * diff_vds * t0.exp()
            } else {
                t2 * MIN_EXP * diff_vds
            };
            t1 * idsa
        };

        let mut out = Core {
            ids,
            isub,
            vth,
            qgate: c(0.0),
            qbulk: c(0.0),
            qdrn: c(0.0),
            noise: NoiseVars {
                vgsteff: vgsteff.v,
                vdseff: vdseff.v,
                vdsat: vdsat.v,
                abulk: abulk.v,
                abov_vgst2vtm: (abulk / vgst2vtm).v,
                ueff: ueff.v,
                rds: rds.v,
                qinv: 0.0,
            },
        };
        if !charges {
            return out;
        }

        // Intrinsic charges.
        let xpart = p.xpart;
        let cox_wl = p.cox * p.weff_cv * p.leff_cv;
        if p.capmod == 0 {
            let vbseff = if vbseff.v < 0.0 { vbs } else { p.phi - phis };
            let vfb = p.vfbcv;
            let vth = vfb + p.phi + p.k1ox * sqrt_phis;
            let vgst = vgs_eff - vth;
            let arg1 = vgs_eff - vbseff - vfb;
            let (qgate, qbulk, qdrn);
            if arg1.v <= 0.0 {
                qgate = cox_wl * arg1;
                qbulk = -qgate;
                qdrn = c(0.0);
            } else if vgst.v <= 0.0 {
                let t1 = 0.5 * p.k1ox;
                let t2 = (t1 * t1 + arg1).sqrt();
                qgate = cox_wl * p.k1ox * (t2 - t1);
                qbulk = -qgate;
                qdrn = c(0.0);
            } else {
                let one_third = cox_wl / 3.0;
                let two_third = 2.0 * one_third;
                let abulk_cv = abulk0 * p.abulk_cv_factor;
                let vdsat = vgst / abulk_cv;
                let sat = vds.v >= vdsat.v;
                if sat {
                    let t1 = vdsat / 3.0;
                    qgate = cox_wl * (vgs_eff - vfb - p.phi - t1);
                    let t2 = -two_third * vgst;
                    qbulk = -(qgate + t2);
                    qdrn = if xpart > 0.5 {
                        c(0.0)
                    } else if xpart < 0.5 {
                        0.4 * t2
                    } else {
                        0.5 * t2
                    };
                } else {
                    let alphaz = vgst / vdsat;
                    let t1 = 2.0 * vdsat - vds;
                    let t2 = vds / (3.0 * t1);
                    let t3 = t2 * vds;
                    let t9 = 0.25 * cox_wl;
                    let t4 = t9 * alphaz;
                    qgate = cox_wl * (vgs_eff - vfb - p.phi - 0.5 * (vds - t3));
                    if xpart > 0.5 {
                        let t7 = 2.0 * vds - t1 - 3.0 * t3;
                        let t8 = t3 - t1 - 2.0 * vds;
                        let t10 = t4 * t8;
                        qdrn = t4 * t7;
                        qbulk = -(qgate + qdrn + t10);
                    } else if xpart < 0.5 {
                        let t6 = 8.0 * vdsat * vdsat - 6.0 * vdsat * vds + 1.2 * vds * vds;
                        let t8 = t2 / t1;
                        let t7 = vds - t1 - t8 * t6;
                        qdrn = t4 * t7;
                        let t7 = 2.0 * (t1 + t3);
                        qbulk = -(qgate - t4 * t7);
                    } else {
                        let t7 = t1 + t3;
                        qdrn = -t4 * t7;
                        qbulk = -(qgate + qdrn + qdrn);
                    }
                }
            }
            out.qgate = qgate;
            out.qbulk = qbulk;
            out.qdrn = qdrn;
            if arg1.v > 0.0 && vgst.v > 0.0 {
                out.noise.qinv = -(qgate + qbulk).v;
            }
            return out;
        }

        let vbseff_cv = if vbseff.v < 0.0 { vbseff } else { p.phi - phis };
        let noff = n * p.noff;
        let t0 = vtm * noff;
        let voffcv = p.voffcv;
        let vgst_nvt = (vgst - voffcv) / t0;
        let vgsteff = if vgst_nvt.v > EXP_THRESHOLD {
            vgst - voffcv
        } else if vgst_nvt.v < -EXP_THRESHOLD {
            t0 * (1.0 + MIN_EXP).ln()
        } else {
            t0 * (1.0 + vgst_nvt.exp()).ln()
        };
        let abulk_cv = abulk0 * p.abulk_cv_factor;
        let (qgate, qbulk, qsrc, qinv);
        match p.capmod {
            1 => {
                let vfb = c(p.vfbzb);
                let arg1 = vgs_eff - vbseff_cv - vfb - vgsteff;
                let mut qg = if arg1.v <= 0.0 {
                    cox_wl * arg1
                } else {
                    let t0 = 0.5 * p.k1ox;
                    let t1 = (t0 * t0 + arg1).sqrt();
                    cox_wl * p.k1ox * (t1 - t0)
                };
                let mut qb = -qg;
                let one_third = cox_wl / 3.0;
                let two_third = 2.0 * one_third;
                let vdsat_cv = vgsteff / abulk_cv;
                if vdsat_cv.v < vds.v {
                    let t0 = vgsteff - vdsat_cv / 3.0;
                    qg = qg + cox_wl * t0;
                    let t0 = vdsat_cv - vgsteff;
                    qb = qb + one_third * t0;
                    let t0 = if xpart > 0.5 {
                        -two_third
                    } else if xpart < 0.5 {
                        -0.4 * cox_wl
                    } else {
                        -one_third
                    };
                    qsrc = t0 * vgsteff;
                } else {
                    let t0 = abulk_cv * vds;
                    let t1 = 12.0 * (vgsteff - 0.5 * t0 + 1.0e-20);
                    let t2 = vds / t1;
                    let t3 = t0 * t2;
                    qg = qg + cox_wl * (vgsteff - 0.5 * vds + t3);
                    qb = qb + cox_wl * (1.0 - abulk_cv) * (0.5 * vds - t3);
                    qsrc = if xpart > 0.5 {
                        let t1 = t1 + t1;
                        -cox_wl * (0.5 * vgsteff + 0.25 * t0 - t0 * t0 / t1)
                    } else if xpart < 0.5 {
                        let t1 = t1 / 12.0;
                        let t2 = 0.5 * cox_wl / (t1 * t1);
                        let t3 = vgsteff
                            * (2.0 * t0 * t0 / 3.0 + vgsteff * (vgsteff - 4.0 * t0 / 3.0))
                            - 2.0 * t0 * t0 * t0 / 15.0;
                        -t2 * t3
                    } else {
                        -0.5 * (qg + qb)
                    };
                }
                qgate = qg;
                qbulk = qb;
                qinv = -(qg + qb);
            }
            2 => {
                let vfb = p.vfbzb;
                let v3 = vfb - vgs_eff + vbseff_cv - DELTA_3;
                let t0 = if vfb <= 0.0 {
                    (v3 * v3 - 4.0 * DELTA_3 * vfb).sqrt()
                } else {
                    (v3 * v3 + 4.0 * DELTA_3 * vfb).sqrt()
                };
                let vfbeff = vfb - 0.5 * (v3 + t0);
                let qac0 = cox_wl * (vfbeff - vfb);
                let t0 = 0.5 * p.k1ox;
                let t3 = vgs_eff - vfbeff - vbseff_cv - vgsteff;
                let t1 = if p.k1ox == 0.0 {
                    c(0.0)
                } else if t3.v < 0.0 {
                    t0 + t3 / p.k1ox
                } else {
                    (t0 * t0 + t3).sqrt()
                };
                let qsub0 = if p.k1ox == 0.0 {
                    c(0.0)
                } else {
                    cox_wl * p.k1ox * (t1 - t0)
                };
                let vdsat_cv = vgsteff / abulk_cv;
                let v4 = vdsat_cv - vds - DELTA_4;
                let t0 = (v4 * v4 + 4.0 * DELTA_4 * vdsat_cv).sqrt();
                let mut vdseff_cv = vdsat_cv - 0.5 * (v4 + t0);
                if vds.v == 0.0 {
                    vdseff_cv = Dual {
                        v: 0.0,
                        d: [0.0, vdseff_cv.d[1], 0.0],
                    };
                }
                let t0 = abulk_cv * vdseff_cv;
                let t1 = 12.0 * (vgsteff - 0.5 * t0 + 1e-20);
                let t2 = vdseff_cv / t1;
                let t3 = t0 * t2;
                let qg = cox_wl * (vgsteff - 0.5 * vdseff_cv + t3);
                qinv = -cox_wl * (vgsteff - 0.5 * t0 + abulk_cv * t3);
                let t7 = 1.0 - abulk_cv;
                let qb = cox_wl * t7 * (0.5 * vdseff_cv - t3);
                qsrc = if xpart > 0.5 {
                    let t1 = t1 + t1;
                    -cox_wl * (0.5 * vgsteff + 0.25 * t0 - t0 * t0 / t1)
                } else if xpart < 0.5 {
                    let t1 = t1 / 12.0;
                    let t2 = 0.5 * cox_wl / (t1 * t1);
                    let t3 = vgsteff * (2.0 * t0 * t0 / 3.0 + vgsteff * (vgsteff - 4.0 * t0 / 3.0))
                        - 2.0 * t0 * t0 * t0 / 15.0;
                    -t2 * t3
                } else {
                    -0.5 * (qg + qb)
                };
                qgate = qg + qac0 + qsub0;
                qbulk = qb - (qac0 + qsub0);
            }
            _ => {
                // Charge-thickness model (CAPMOD 3).
                let vfbzb = p.vfbzb;
                let v3 = vfbzb - vgs_eff + vbseff_cv - DELTA_3;
                let t0 = if vfbzb <= 0.0 {
                    (v3 * v3 - 4.0 * DELTA_3 * vfbzb).sqrt()
                } else {
                    (v3 * v3 + 4.0 * DELTA_3 * vfbzb).sqrt()
                };
                let vfbeff = vfbzb - 0.5 * (v3 + t0);
                let cox = p.cox;
                let mut tox = 1.0e8 * p.tox;
                let t0 = (vgs_eff - vbseff_cv - vfbzb) / tox;
                let tmp = t0 * p.acde;
                let tcen = if -EXP_THRESHOLD < tmp.v && tmp.v < EXP_THRESHOLD {
                    p.ldeb * tmp.exp()
                } else if tmp.v <= -EXP_THRESHOLD {
                    c(p.ldeb * MIN_EXP)
                } else {
                    c(p.ldeb * MAX_EXP)
                };
                let link = 1.0e-3 * p.tox;
                let v3 = p.ldeb - tcen - link;
                let v4 = (v3 * v3 + 4.0 * link * p.ldeb).sqrt();
                let tcen = p.ldeb - 0.5 * (v3 + v4);
                let ccen = EPSSI / tcen;
                let t2 = cox / (cox + ccen);
                let coxeff = t2 * ccen;
                let cox_wl_cen = cox_wl * coxeff / cox;
                let qac0 = cox_wl_cen * (vfbeff - vfbzb);
                let t0 = 0.5 * p.k1ox;
                let t3 = vgs_eff - vfbeff - vbseff_cv - vgsteff;
                let t1 = if p.k1ox == 0.0 {
                    c(0.0)
                } else if t3.v < 0.0 {
                    t0 + t3 / p.k1ox
                } else {
                    (t0 * t0 + t3).sqrt()
                };
                let qsub0 = if p.k1ox == 0.0 {
                    c(0.0)
                } else {
                    cox_wl_cen * p.k1ox * (t1 - t0)
                };

                // Gate-bias dependent delta Phis.
                let (denomi, t0) = if p.k1ox <= 0.0 {
                    (0.25 * p.moin * vtm, 0.5 * p.sqrt_phi)
                } else {
                    (p.moin * vtm * p.k1ox * p.k1ox, p.k1ox * p.sqrt_phi)
                };
                let t1 = 2.0 * t0 + vgsteff;
                let delta_phi = vtm * (1.0 + t1 * vgsteff / denomi).ln();
                let t0 = vgsteff - delta_phi - 0.001;
                let t1 = (t0 * t0 + vgsteff * 0.004).sqrt();
                let vgdp = 0.5 * (t0 + t1);

                let t3 = 4.0 * (vth - vfbzb - p.phi);
                tox += tox;
                let t0 = if t3.v >= 0.0 {
                    (vgsteff + t3) / tox
                } else {
                    (vgsteff + 1.0e-20) / tox
                };
                let tmp = (0.7 * t0.ln()).exp();
                let t1 = 1.0 + tmp;
                let tcen = 1.9e-9 / t1;
                let ccen = EPSSI / tcen;
                let t0 = cox / (cox + ccen);
                let coxeff = t0 * ccen;
                let cox_wl_cen = cox_wl * coxeff / cox;

                let vdsat_cv = vgdp / abulk_cv;
                let t0 = vdsat_cv - vds - DELTA_4;
                let t1 = (t0 * t0 + 4.0 * DELTA_4 * vdsat_cv).sqrt();
                let mut vdseff_cv = if t0.v >= 0.0 {
                    vdsat_cv - 0.5 * (t0 + t1)
                } else {
                    let t3 = (DELTA_4 + DELTA_4) / (t1 - t0);
                    vdsat_cv * (1.0 - t3)
                };
                if vds.v == 0.0 {
                    vdseff_cv = Dual {
                        v: 0.0,
                        d: [0.0, vdseff_cv.d[1], 0.0],
                    };
                }
                let t0 = abulk_cv * vdseff_cv;
                let t1 = vgdp;
                let t2 = 12.0 * (t1 - 0.5 * t0 + 1.0e-20);
                let t3 = t0 / t2;
                let qg = cox_wl_cen * (t1 - t0 * (0.5 - t3));
                qinv = -qg;
                let t7 = 1.0 - abulk_cv;
                let qb = cox_wl_cen * t7 * (0.5 * vdseff_cv - t0 * vdseff_cv / t2);
                qsrc = if xpart > 0.5 {
                    -cox_wl_cen * (t1 / 2.0 + t0 / 4.0 - 0.5 * t0 * t0 / t2)
                } else if xpart < 0.5 {
                    let t2 = t2 / 12.0;
                    let t3 = 0.5 * cox_wl_cen / (t2 * t2);
                    let t4 = t1 * (2.0 * t0 * t0 / 3.0 + t1 * (t1 - 4.0 * t0 / 3.0))
                        - 2.0 * t0 * t0 * t0 / 15.0;
                    -t3 * t4
                } else {
                    -0.5 * qg
                };
                qgate = qg + qac0 + qsub0 - qb;
                qbulk = qb - (qac0 + qsub0);
            }
        }
        out.qgate = qgate;
        out.qbulk = qbulk;
        out.qdrn = -(qgate + qbulk + qsrc);
        out.noise.qinv = qinv.v;
        out
    }

    pub fn eval(&self, v: &[f64; MAX_TERMINALS]) -> Eval {
        let p = &self.p;
        let pol = p.polarity;
        // Internal-frame (NMOS) terminal voltages as the independent
        // variables (vgs, vds, vbs).
        let vgs = D::var(0, pol * (v[GT] - v[ST]));
        let vds = D::var(1, pol * (v[DT] - v[ST]));
        let vbs = D::var(2, pol * (v[BT] - v[ST]));
        let vbd = vbs - vds;
        let vgd = vgs - vds;
        let vgb = vgs - vbs;

        let cbs = self.junction(vbs, p.is_s, p.vjsm, p.is_evjsm);
        let cbd = self.junction(vbd, p.is_d, p.vjdm, p.is_evjdm);

        let normal = vds.v >= 0.0;
        let core = if normal {
            self.core(vgs, vds, vbs, true)
        } else {
            self.core(vgd, -vds, vbd, true)
        };
        // Currents into each terminal (internal frame).
        let (i_d, i_s, i_b);
        if normal {
            i_d = core.ids + core.isub - cbd;
            i_s = -core.ids - cbs;
        } else {
            i_d = -core.ids - cbd;
            i_s = core.ids + core.isub - cbs;
        }
        i_b = cbd + cbs - core.isub;

        // Overlap charges (gate-drain, gate-source), in the terminal frame.
        let overlap = |vg: D, cgo: f64, cgl: f64| -> D {
            match p.capmod {
                0 => cgo * vg,
                1 => {
                    if vg.v < 0.0 {
                        let t1 = (1.0 - 4.0 * vg / p.ckappa).sqrt();
                        cgo * vg - p.weff_cv * 0.5 * cgl * p.ckappa * (t1 - 1.0)
                    } else {
                        (p.weff_cv * cgl + cgo) * vg
                    }
                }
                _ => {
                    let t0 = vg + DELTA_1;
                    let t1 = (t0 * t0 + 4.0 * DELTA_1).sqrt();
                    let t2 = 0.5 * (t0 - t1);
                    let t3 = p.weff_cv * cgl;
                    let t4 = (1.0 - 4.0 * t2 / p.ckappa).sqrt();
                    (cgo + t3) * vg - t3 * (t2 + 0.5 * p.ckappa * (t4 - 1.0))
                }
            }
        };
        let qgdo = overlap(vgd, p.cgdo, p.cgdl);
        let qgso = overlap(vgs, p.cgso, p.cgsl);
        let qgb = p.cgbo * vgb;
        let qgate = core.qgate + qgdo + qgso + qgb;
        let mut qbulk = core.qbulk - qgb;
        let qdrn = if normal {
            core.qdrn - qgdo
        } else {
            // The intrinsic "drain" charge belongs to the physical source.
            let qsrc = core.qdrn - qgso;
            -(qgate + qbulk + qsrc)
        };
        let qbs = self.junction_charge(vbs, p.czbs, p.czbssw, p.czbsswg);
        let qbd = self.junction_charge(vbd, p.czbd, p.czbdsw, p.czbdswg);
        let q_d = qdrn - qbd;
        qbulk = qbulk + qbd + qbs;
        let q_s = -(qgate + q_d + qbulk);

        let mut e = Eval::default();
        let mult = p.m;
        let pairs = [(GT, ST), (DT, ST), (BT, ST)];
        let put = |f: D, t: usize, out: &mut [f64; MAX_TERMINALS], jac: &mut super::Mat| {
            super::scatter(mult * f, t, pairs, pol, out, jac);
        };
        put(i_d, DT, &mut e.i, &mut e.g);
        put(i_s, ST, &mut e.i, &mut e.g);
        put(i_b, BT, &mut e.i, &mut e.g);
        put(qgate, GT, &mut e.q, &mut e.c);
        put(q_d, DT, &mut e.q, &mut e.c);
        put(qbulk, BT, &mut e.q, &mut e.c);
        put(q_s, ST, &mut e.q, &mut e.c);
        e
    }

    /// Channel thermal noise `id` and flicker noise `1overf` between the
    /// internal drain and source, by NOIMOD (b3noi.c). The drain and source
    /// series resistors add their own thermal noise.
    pub fn noise(&self, v: &[f64; MAX_TERMINALS]) -> Vec<NoiseSource> {
        let p = &self.p;
        let m = &self.model;
        let pol = p.polarity;
        let vgs = pol * (v[GT] - v[ST]);
        let vds = pol * (v[DT] - v[ST]);
        let vbs = pol * (v[BT] - v[ST]);
        // The channel model in its own (vds >= 0) frame, so that gm, gds
        // and gmbs are ngspice's.
        let (vgs, vdsi, vbs) = if vds >= 0.0 {
            (vgs, vds, vbs)
        } else {
            (vgs - vds, -vds, vbs - vds)
        };
        let core = self.core(D::var(0, vgs), D::var(1, vdsi), D::var(2, vbs), true);
        let nv = core.noise;
        let ids = core.ids;
        let cd = ids.v;
        let mult = p.m;
        let kt4 = 4.0 * BOLTZ * p.temp;
        let noimod = m.v("noimod") as u8;
        let gsum = (ids.d[0] + ids.d[1] + ids.d[2]).abs();
        let thermal = match noimod {
            1 | 3 => 2.0 * gsum / 3.0,
            5 | 6 => (3.0 - vds.min(nv.vdsat) / nv.vdsat) * gsum / 3.0,
            _ => {
                let q = nv.ueff * nv.qinv.abs();
                q / (p.leff * p.leff + q * nv.rds)
            }
        };
        let ef = m.v("ef");
        let flicker = match noimod {
            1 | 4 | 5 => {
                m.v("kf") * (m.v("af") * cd.abs().max(1e-38).ln()).exp() / (p.leff * p.leff * p.cox)
            }
            _ => {
                // Both terms scale as 1 / f^ef: evaluate at 1 Hz.
                let ssi = self.strong_inversion_noise(vds.abs(), cd, &nv, p.temp);
                let swi = m.v("noia") * 8.62e-5 * p.temp / (p.weff * p.leff * 4.0e36) * cd * cd;
                if ssi + swi > 0.0 {
                    ssi * swi / (ssi + swi)
                } else {
                    0.0
                }
            }
        };
        vec![
            NoiseSource {
                name: "id",
                a: DT,
                b: ST,
                white: kt4 * thermal * mult,
                flicker: 0.0,
                ef: 1.0,
            },
            NoiseSource {
                name: "1overf",
                a: DT,
                b: ST,
                white: 0.0,
                flicker: flicker * mult,
                ef,
            },
        ]
    }

    /// The strong-inversion flicker noise density at 1 Hz (ngspice's
    /// `StrongInversionNoiseEval`).
    fn strong_inversion_noise(&self, vds: f64, cd: f64, nv: &NoiseVars, temp: f64) -> f64 {
        let p = &self.p;
        let m = &self.model;
        let (noia, noib, noic, em) = (m.v("noia"), m.v("noib"), m.v("noic"), m.v("em"));
        let cd = cd.abs();
        let leff = p.leff - 2.0 * m.v("lintnoi");
        let leffsq = leff * leff;
        let esat = 2.0 * p.vsattemp / nv.ueff;
        let del_clm = if em <= 0.0 {
            0.0
        } else {
            let t0 = ((vds - nv.vdseff) / p.litl + em) / esat;
            (p.litl * t0.max(1e-38).ln()).max(0.0)
        };
        let t1 = CHARGE * CHARGE * 8.62e-5 * cd * temp * nv.ueff;
        let t2 = 1.0e8 * nv.abulk * p.cox * leffsq;
        let n0 = p.cox * nv.vgsteff / CHARGE;
        let nl = p.cox * nv.vgsteff * (1.0 - nv.abov_vgst2vtm * nv.vdseff) / CHARGE;
        let t3 = noia * ((n0 + 2.0e14) / (nl + 2.0e14)).max(1e-38).ln();
        let t4 = noib * (n0 - nl);
        let t5 = noic * 0.5 * (n0 * n0 - nl * nl);
        let t6 = 8.62e-5 * temp * cd * cd;
        let t7 = 1.0e8 * leffsq * p.weff;
        let t8 = noia + noib * nl + noic * nl * nl;
        let t9 = (nl + 2.0e14) * (nl + 2.0e14);
        t1 / t2 * (t3 + t4 + t5) + t6 / t7 * del_clm * t8 / t9
    }

    /// ngspice's limiting for BSIM3: `fetlim` on the gate voltage around the
    /// threshold of the previous iterate, `limvds`, and `pnjlim` on the bulk
    /// junction; the first iteration starts just above threshold.
    pub fn limit(
        &self,
        new: [f64; MAX_TERMINALS],
        old: Option<[f64; MAX_TERMINALS]>,
    ) -> ([f64; MAX_TERMINALS], bool) {
        let pol = self.p.polarity;
        let internal = |v: [f64; MAX_TERMINALS]| {
            (
                pol * (v[GT] - v[ST]),
                pol * (v[DT] - v[ST]),
                pol * (v[BT] - v[ST]),
            )
        };
        let (mut vgs, mut vds, mut vbs) = internal(new);
        let limited;
        match old {
            None => {
                if vgs == 0.0 && vds == 0.0 && vbs == 0.0 {
                    vbs = 0.0;
                    vgs = pol * self.p.vth0 + 0.1;
                    vds = 0.1;
                    limited = true;
                } else {
                    return (new, false);
                }
            }
            Some(o) => {
                let (gs_o, ds_o, bs_o) = internal(o);
                let von = self.threshold(gs_o, ds_o, bs_o);
                let vgd = vgs - vds;
                if ds_o >= 0.0 {
                    vgs = super::mosfet::fetlim(vgs, gs_o, von);
                    vds = super::mosfet::limvds(vgs - vgd, ds_o);
                } else {
                    let vgd = super::mosfet::fetlim(vgd, gs_o - ds_o, von);
                    vds = -super::mosfet::limvds(-(vgs - vgd), -ds_o);
                    vgs = vgd + vds;
                }
                let vcrit = VT * (VT / (std::f64::consts::SQRT_2 * 1.0e-14)).ln();
                let l;
                if vds >= 0.0 {
                    let (vb, lj) = pnjlim(vbs, bs_o, VT, vcrit);
                    vbs = vb;
                    l = lj;
                } else {
                    let vbd = internal(new).2 - internal(new).1;
                    let (vbd, lj) = pnjlim(vbd, bs_o - ds_o, VT, vcrit);
                    vbs = vbd + vds;
                    l = lj;
                }
                let (n_gs, n_ds, n_bs) = internal(new);
                let moved = |a: f64, b: f64| (a - b).abs() > 1e-12 * (1.0 + a.abs());
                // Only pnjlim counts against convergence (ngspice's Check).
                if !(l || moved(vgs, n_gs) || moved(vds, n_ds) || moved(vbs, n_bs)) {
                    return (new, false);
                }
                limited = l;
            }
        }
        let mut out = new;
        out[GT] = new[ST] + pol * vgs;
        out[DT] = new[ST] + pol * vds;
        out[BT] = new[ST] + pol * vbs;
        (out, limited)
    }
}

/// Results of the channel model in the device's current orientation.
struct Core {
    ids: D,
    isub: D,
    vth: D,
    qgate: D,
    qbulk: D,
    qdrn: D,
    noise: NoiseVars,
}

/// Operating-point quantities the noise model needs (b3noi.c).
#[derive(Debug, Clone, Copy, Default)]
struct NoiseVars {
    vgsteff: f64,
    vdseff: f64,
    vdsat: f64,
    abulk: f64,
    abov_vgst2vtm: f64,
    ueff: f64,
    rds: f64,
    /// Inversion charge (with `charges`).
    qinv: f64,
}

#[cfg(test)]
mod tests {
    use super::*;

    fn card(kind: ModelType, params: &[(&str, f64)]) -> ModelCard {
        ModelCard {
            name: "b".into(),
            kind,
            params: params.iter().map(|&(k, v)| (k.to_string(), v)).collect(),
        }
    }

    fn device(kind: ModelType, params: &[(&str, f64)], inst: Bsim3Instance) -> Bsim3 {
        let mut w = Vec::new();
        let m = Bsim3Model::from_card(&card(kind, params), &mut w).unwrap();
        assert!(w.is_empty(), "{:?}", w);
        Bsim3::new(m, inst).unwrap()
    }

    const RICH: &[(&str, f64)] = &[
        ("level", 49.0),
        ("tox", 7.6e-9),
        ("nch", 2.3e17),
        ("vth0", 0.52),
        ("k1", 0.58),
        ("k2", -0.023),
        ("u0", 420.0),
        ("ua", -6.5e-10),
        ("ub", 1.7e-18),
        ("vsat", 1.2e5),
        ("a1", 0.02),
        ("a2", 0.6),
        ("rdsw", 650.0),
        ("prwg", 0.05),
        ("prwb", -0.08),
        ("ngate", 5e20),
        ("alpha0", 1e-6),
        ("beta0", 22.0),
        ("pvag", 0.3),
        ("lvth0", -0.01),
        ("wk1", 0.01),
        ("cgsl", 1e-10),
        ("cgdl", 1e-10),
    ];

    fn inst() -> Bsim3Instance {
        Bsim3Instance {
            l: 0.35e-6,
            w: 5e-6,
            ad: 5e-12,
            as_: 5e-12,
            pd: 12e-6,
            ps: 12e-6,
            ..Default::default()
        }
    }

    /// The Jacobians from automatic differentiation agree with central
    /// differences of the currents and charges, in every region, in both
    /// orientations and for every charge model.
    #[test]
    fn jacobians_match_finite_differences() {
        let biases = [
            [0.05, 0.3, 0.0, -0.3, 0.0, 0.0, 0.0, 0.0],
            [0.5, 0.8, 0.0, -0.3, 0.0, 0.0, 0.0, 0.0],
            [2.0, 2.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
            [-0.4, 1.5, 0.0, -0.2, 0.0, 0.0, 0.0, 0.0],
            [1.0, 0.6, 1.3, 0.2, 0.0, 0.0, 0.0, 0.0],
            [0.02, -1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
        ];
        for capmod in [0.0, 1.0, 2.0, 3.0] {
            for xpart in [0.0, 0.5, 1.0] {
                let mut params = RICH.to_vec();
                params.push(("capmod", capmod));
                params.push(("xpart", xpart));
                let m = device(ModelType::Nmos, &params, inst());
                for v in biases {
                    let e = m.eval(&v);
                    for u in 0..4 {
                        let h = 1e-6;
                        let (mut vp, mut vm) = (v, v);
                        vp[u] += h;
                        vm[u] -= h;
                        let (ep, em) = (m.eval(&vp), m.eval(&vm));
                        for t in 0..4 {
                            let gi = (ep.i[t] - em.i[t]) / (2.0 * h);
                            let gq = (ep.q[t] - em.q[t]) / (2.0 * h);
                            let tol_i = 1e-4 * e.g[t][u].abs() + 1e-9;
                            let tol_q = 1e-4 * e.c[t][u].abs() + 1e-19;
                            assert!(
                                (gi - e.g[t][u]).abs() < tol_i,
                                "capmod {} xpart {} v {:?} g[{}][{}]: {} vs {}",
                                capmod,
                                xpart,
                                v,
                                t,
                                u,
                                e.g[t][u],
                                gi
                            );
                            assert!(
                                (gq - e.c[t][u]).abs() < tol_q,
                                "capmod {} xpart {} v {:?} c[{}][{}]: {} vs {}",
                                capmod,
                                xpart,
                                v,
                                t,
                                u,
                                e.c[t][u],
                                gq
                            );
                        }
                    }
                    // Kirchhoff and charge neutrality.
                    let si: f64 = e.i.iter().sum();
                    let sq: f64 = e.q.iter().sum();
                    assert!(si.abs() < 1e-15, "{}", si);
                    assert!(sq.abs() < 1e-27, "{}", sq);
                }
            }
        }
    }

    #[test]
    fn pmos_mirrors_nmos() {
        let n = device(ModelType::Nmos, RICH, inst());
        let mut p_params = RICH.to_vec();
        // The threshold parameters are signed (VTH0 and its binning).
        for (k, v) in p_params.iter_mut() {
            if *k == "vth0" || *k == "lvth0" {
                *v = -*v;
            }
        }
        let p = device(ModelType::Pmos, &p_params, inst());
        let vn = [1.2, 1.5, 0.0, -0.4, 0.0, 0.0, 0.0, 0.0];
        let vp = vn.map(|x| -x);
        let (en, ep) = (n.eval(&vn), p.eval(&vp));
        for t in 0..4 {
            assert!(
                (en.i[t] + ep.i[t]).abs() < 1e-9 * en.i[0].abs(),
                "{:?} {:?}",
                en.i,
                ep.i
            );
            assert!((en.q[t] + ep.q[t]).abs() < 1e-25);
            for u in 0..4 {
                assert!((en.g[t][u] - ep.g[t][u]).abs() < 1e-9 * en.g[0][1].abs());
            }
        }
    }

    #[test]
    fn source_and_drain_swap_symmetrically() {
        // Exchanging the drain and source voltages reverses the channel
        // current (the device is symmetric when AD = AS and PD = PS).
        let m = device(ModelType::Nmos, RICH, inst());
        let a = m.eval(&[1.0, 2.0, 0.0, -0.5, 0.0, 0.0, 0.0, 0.0]);
        let b = m.eval(&[0.0, 2.0, 1.0, -0.5, 0.0, 0.0, 0.0, 0.0]);
        assert!(
            (a.i[0] + b.i[0]).abs() < 1e-8 * a.i[0].abs(),
            "{} {}",
            a.i[0],
            b.i[0]
        );
        assert!(a.i[0] > 1e-4);
    }

    #[test]
    fn unsupported_options_are_errors() {
        let mut w = Vec::new();
        for (k, v) in [
            ("nqsmod", 1.0),
            ("acm", 1.0),
            ("capmod", 4.0),
            ("mobmod", 4.0),
        ] {
            let c = card(ModelType::Nmos, &[("level", 8.0), (k, v)]);
            assert!(Bsim3Model::from_card(&c, &mut w).is_err(), "{}", k);
        }
        let c = card(ModelType::Nmos, &[("level", 8.0), ("bogus", 1.0)]);
        Bsim3Model::from_card(&c, &mut w).unwrap();
        assert!(w.iter().any(|m| m.contains("bogus")), "{:?}", w);
        // Effective length must stay positive.
        let c = card(ModelType::Nmos, &[("level", 8.0), ("lint", 1e-6)]);
        let m = Bsim3Model::from_card(&c, &mut w).unwrap();
        assert!(Bsim3::new(m, inst()).is_err());
    }

    #[test]
    fn threshold_from_process_parameters() {
        // Without VTH0, K1 and K2 the threshold follows from the doping and
        // oxide thickness (ngspice 42 reports @m1[vth] = 1.689913 V for this
        // device with all defaults at VDS = 0.1 V).
        let m = device(
            ModelType::Nmos,
            &[("level", 8.0)],
            Bsim3Instance {
                l: 10e-6,
                w: 10e-6,
                ..Default::default()
            },
        );
        let vth = m.threshold(0.0, 0.1, 0.0);
        assert!((vth - 1.689913).abs() < 1e-6, "{}", vth);
        let vth_body = m.threshold(0.0, 0.1, -2.0);
        assert!(vth_body > vth + 0.1, "{} {}", vth_body, vth);
    }
}
