//! MOSFET levels 1 (Shichman-Hodges), 2 (Grove-Frohman, analytical), 3
//! (semi-empirical short channel), 6 (Sah's n-th power law) and 9 (level 3
//! as ngspice 42 has it), with Meyer gate capacitances:
//! `Mname drain gate source bulk model [L=] [W=] [AD=] [AS=] [PD=] [PS=]
//! [NRD=] [NRS=] [M=]`. Ports of ngspice's `mos1*.c`, `mos2*.c`, `mos3*.c`
//! and `mos6*.c` (`mos9*.c` differs from `mos3*.c` only in messages)
//! (Berkeley SPICE3 / ngspice, BSD licence; Thomas L. Quarles and others).
//! RD / RS (or RSH times NRD / NRS) are series resistors added by the
//! parser.

use super::dual::Dual;
use super::temp;
use super::{
    cap_between, depletion_charge, pnjlim, read_params, scatter, vcrit, Eval, ModelCard, ModelType,
    NoiseSource, BOLTZ, GMIN, MAX_TERMINALS, TEMPERATURE_AND_NOISE,
};

/// Permittivity of SiO2 and of silicon, as ngspice.
const EPS_OX: f64 = 3.9 * 8.854_214_871e-12;
const EPS_SI: f64 = 11.7 * 8.854_214_871e-12;

#[derive(Debug, Clone, PartialEq)]
pub struct MosModel {
    /// 1 (Shichman-Hodges), 2 (Grove-Frohman), 3 or 9 (semi-empirical),
    /// or 6 (n-th power).
    pub level: u8,
    /// +1 for NMOS, -1 for PMOS.
    pub polarity: f64,
    pub vto: f64,
    pub kp: f64,
    pub gamma: f64,
    pub phi: f64,
    pub lambda: f64,
    /// Gate oxide capacitance per area, 0 if TOX was not given.
    pub cox: f64,
    pub ld: f64,
    pub cgso: f64,
    pub cgdo: f64,
    pub cgbo: f64,
    pub cbd: Option<f64>,
    pub cbs: Option<f64>,
    pub is: f64,
    pub js: f64,
    pub pb: f64,
    pub cj: f64,
    pub mj: f64,
    pub cjsw: f64,
    pub mjsw: f64,
    pub fc: f64,
    /// Flicker-noise coefficient and exponent (`.noise` only).
    pub kf: f64,
    pub af: f64,
    /// Temperature the card was measured at (K; the circuit's TNOM if not
    /// given).
    pub tnom: Option<f64>,
    /// Surface mobility (cm^2/Vs), substrate doping (cm^-3), surface state
    /// density and gate type, for parameters derived from the process.
    pub u0: f64,
    pub nsub: Option<f64>,
    pub nss: f64,
    pub tpg: f64,
    /// Whether VTO, GAMMA, PHI and KP were given (else derived from NSUB
    /// and TOX).
    pub given: [bool; 4],
    /// Level 3: mobility modulation THETA, static feedback ETA,
    /// saturation field factor KAPPA, maximum drift velocity VMAX,
    /// junction depth XJ, fast surface states NFS, width effect DELTA,
    /// width / length offsets WD, XL, XW, and DELVTO.
    pub theta: f64,
    pub eta: f64,
    pub kappa: f64,
    pub vmax: f64,
    pub xj: f64,
    pub nfs: f64,
    pub delta: f64,
    pub wd: f64,
    pub xl: f64,
    pub xw: f64,
    pub delvt0: f64,
    /// Level 2: critical field UCRIT (V/cm) and its exponent UEXP for
    /// mobility degradation, and the channel charge coefficient NEFF.
    pub ucrit: f64,
    pub uexp: f64,
    pub neff: f64,
    /// Level 6: saturation voltage `KV (vgs - von)^NV`, saturation
    /// current `KC W/L (vgs - von)^NC`, body effect GAMMA1 (linear part),
    /// static feedback SIGMA and LAMBDA1 (LAMBDA is LAMBDA0).
    pub kv: f64,
    pub nv: f64,
    pub kc: f64,
    pub nc: f64,
    pub gamma1: f64,
    pub sigma: f64,
    pub lambda1: f64,
    /// Series resistances (handled by the parser): RD, RS, RSH.
    pub rd: f64,
    pub rs: f64,
    pub rsh: f64,
    /// Derived (level 3): `2 eps_si / (q NSUB)` and its square root, and
    /// the narrow-width factor.
    pub alpha: f64,
    pub cdlw: f64,
    pub narrow: f64,
}

impl MosModel {
    /// Level 3, or level 9 (the same model in ngspice 42).
    pub fn level3(&self) -> bool {
        matches!(self.level, 3 | 9)
    }

    /// The card with the parameters ngspice derives from the process
    /// (NSUB, TOX, NSS, TPG, DELTA) filled in, for a card measured at
    /// `tnom` (`mos1temp.c` / `mos3temp.c`).
    pub(crate) fn with_process(&self, tnom: f64) -> MosModel {
        let mut m = self.clone();
        if m.cox > 0.0 && m.level3() {
            m.narrow = m.delta * 0.5 * std::f64::consts::PI * EPS_SI / m.cox;
        }
        let Some(nsub) = m.nsub.filter(|_| m.cox > 0.0) else {
            return m;
        };
        let vtnom = temp::vt(tnom);
        let egfet1 = temp::egfet(tnom);
        let ni = if m.level3() {
            let nifact = (tnom / 300.0)
                * (tnom / 300.0).sqrt()
                * (0.5 * egfet1 * (1.0 / 300.0 - 1.0 / tnom) / temp::KOVERQ).exp();
            1.45e16 * nifact
        } else {
            1.45e16
        };
        if nsub * 1e6 <= ni {
            return m;
        }
        let ty = m.polarity;
        let [vto_given, gamma_given, phi_given, _] = m.given;
        if !phi_given {
            m.phi = (2.0 * vtnom * (nsub * 1e6 / ni).ln()).max(0.1);
        }
        let fermis = ty * 0.5 * m.phi;
        let mut wkfng = 3.2;
        if m.tpg != 0.0 {
            let fermig = ty * m.tpg * 0.5 * egfet1;
            wkfng = 3.25 + 0.5 * egfet1 - fermig;
        }
        let wkfngs = wkfng - (3.25 + 0.5 * egfet1 + fermis);
        if !gamma_given {
            m.gamma = (2.0 * EPS_SI * crate::devices::CHARGE * nsub * 1e6).sqrt() / m.cox;
        }
        if !vto_given {
            let vfb = wkfngs - m.nss * 1e4 * crate::devices::CHARGE / m.cox;
            m.vto = vfb + ty * (m.gamma * m.phi.sqrt() + m.phi);
        }
        if m.level3() || m.level == 2 {
            // Level 2 calls sqrt(alpha) XD.
            m.alpha = (EPS_SI + EPS_SI) / (crate::devices::CHARGE * nsub * 1e6);
            m.cdlw = m.alpha.sqrt();
        }
        m
    }

    pub fn from_card(card: &ModelCard, warnings: &mut Vec<String>) -> MosModel {
        let level = card
            .params
            .iter()
            .find(|(k, _)| k == "level")
            .map_or(1, |(_, v)| *v as u8);
        let p = read_params(
            card,
            &[
                ("level", 1.0),
                ("kv", 2.0),
                ("nv", 0.5),
                ("kc", f64::NAN),
                ("nc", 1.0),
                ("nvth", 0.5),
                ("ps", 0.0),
                ("gamma1", 0.0),
                ("sigma", 0.0),
                ("lambda0", f64::NAN),
                ("lambda1", 0.0),
                ("theta", 0.0),
                ("eta", 0.0),
                ("kappa", 0.2),
                ("vmax", 0.0),
                ("xj", 0.0),
                ("nfs", 0.0),
                ("delta", 0.0),
                ("wd", 0.0),
                ("xl", 0.0),
                ("xw", 0.0),
                ("delvto", 0.0),
                ("ucrit", 1e4),
                ("uexp", 0.0),
                ("utra", 0.0),
                ("neff", 1.0),
                ("delvt0", f64::NAN),
                ("nsub", f64::NAN),
                ("nss", 0.0),
                ("tpg", 1.0),
                ("rsh", 0.0),
                ("vto", 0.0),
                ("vt0", f64::NAN),
                ("kp", f64::NAN),
                ("gamma", 0.0),
                ("phi", 0.6),
                ("lambda", 0.0),
                ("tox", f64::NAN),
                ("uo", 600.0),
                ("u0", f64::NAN),
                ("ld", 0.0),
                ("cgso", 0.0),
                ("cgdo", 0.0),
                ("cgbo", 0.0),
                ("cbd", f64::NAN),
                ("cbs", f64::NAN),
                ("is", 1e-14),
                ("js", 0.0),
                ("pb", 0.8),
                ("cj", f64::NAN),
                ("mj", 0.5),
                ("cjsw", 0.0),
                ("mjsw", if level == 1 || level == 6 { 0.5 } else { 0.33 }),
                ("fc", 0.5),
                ("rd", 0.0),
                ("rs", 0.0),
                ("kf", 0.0),
                ("af", 1.0),
                ("tnom", f64::NAN),
            ],
            TEMPERATURE_AND_NOISE,
            warnings,
        );
        let some = |v: f64| Some(v).filter(|v| !v.is_nan());
        let given = |k: &str| card.params.iter().any(|(n, _)| n == k);
        // Levels 2, 3 and 9 always have an oxide (TOX defaults to 100 nm);
        // level 6 has none unless TOX is given.
        let tox = some(p["tox"]).or((level >= 2 && level != 6).then_some(1e-7));
        // Level 2 derives a CJ from NSUB when none is given, but ngspice
        // then uses no bottom junction capacitance at all (`mos2temp.c`
        // only takes CJ * AD when CJ was given), so neither does this.
        let cj = some(p["cj"]).unwrap_or(0.0);
        let cox = tox.map_or(0.0, |tox| EPS_OX / tox);
        let uo = some(p["u0"]).unwrap_or(p["uo"]);
        let kp = some(p["kp"]).unwrap_or(if cox > 0.0 { uo * 1e-4 * cox } else { 2e-5 });
        // Level 6 (`mos6temp.c`): KC from the oxide is half of KP's.
        let kc = some(p["kc"]).unwrap_or(if cox > 0.0 {
            0.5 * uo * 1e-4 * cox
        } else {
            5e-5
        });
        MosModel {
            level,
            u0: uo,
            nsub: some(p["nsub"]),
            nss: p["nss"],
            tpg: p["tpg"],
            given: [
                given("vto") || given("vt0"),
                given("gamma"),
                given("phi"),
                given("kp"),
            ],
            theta: p["theta"],
            eta: p["eta"],
            kappa: p["kappa"],
            vmax: p["vmax"],
            xj: p["xj"],
            nfs: p["nfs"],
            delta: p["delta"],
            wd: p["wd"],
            xl: p["xl"],
            xw: p["xw"],
            delvt0: some(p["delvt0"]).unwrap_or(p["delvto"]),
            ucrit: p["ucrit"],
            uexp: p["uexp"],
            neff: p["neff"],
            kv: p["kv"],
            nv: p["nv"],
            kc,
            nc: p["nc"],
            gamma1: p["gamma1"],
            sigma: p["sigma"],
            lambda1: p["lambda1"],
            rd: p["rd"],
            rs: p["rs"],
            rsh: p["rsh"],
            alpha: 0.0,
            cdlw: 0.0,
            narrow: 0.0,
            polarity: if card.kind == ModelType::Pmos {
                -1.0
            } else {
                1.0
            },
            vto: some(p["vt0"]).unwrap_or(p["vto"]),
            kp,
            gamma: p["gamma"],
            phi: p["phi"],
            lambda: if level == 6 {
                some(p["lambda0"]).unwrap_or(p["lambda"])
            } else {
                p["lambda"]
            },
            cox,
            ld: p["ld"],
            cgso: p["cgso"],
            cgdo: p["cgdo"],
            cgbo: p["cgbo"],
            cbd: some(p["cbd"]),
            cbs: some(p["cbs"]),
            is: p["is"],
            js: p["js"],
            pb: p["pb"],
            cj,
            mj: p["mj"],
            cjsw: p["cjsw"],
            mjsw: p["mjsw"],
            fc: p["fc"],

            kf: p["kf"],
            af: p["af"],
            tnom: some(p["tnom"]).map(|t| t + temp::CELSIUS0),
        }
    }
}

/// Instance geometry; SPICE's defaults are 100 um for W and L.
#[derive(Debug, Clone, PartialEq)]
pub struct Mosfet {
    pub model: MosModel,
    pub w: f64,
    pub l: f64,
    pub ad: f64,
    pub as_: f64,
    pub pd: f64,
    pub ps: f64,
    /// Parallel multiplier `M=`.
    pub m: f64,
    /// Device temperature (K), its thermal voltage, and the built-in
    /// voltage `type * tVbi` of ngspice's level 1 (set by [`Mosfet::at_temp`]).
    pub temp: f64,
    pub vt: f64,
    pub vbi: f64,
    /// Surface mobility (cm^2/Vs) at the device temperature (level 3).
    pub u0t: f64,
}

const D: usize = 0;
const G: usize = 1;
const S: usize = 2;
const BK: usize = 3;

/// `sqrt(phi - vbs)`, continued along its tangent for forward bulk bias as
/// SPICE does.
fn sarg<const N: usize>(vbs: Dual<N>, phi: f64) -> Dual<N> {
    if vbs.v <= 0.0 {
        (phi - vbs).sqrt()
    } else {
        let s = phi.sqrt();
        (s - vbs / (2.0 * s)).max(Dual::cst(0.0))
    }
}

/// [`sarg`] with the hand-written derivative of ngspice's `mos1load.c`,
/// `-1 / (2 sarg)` for either bias. It is not exact for forward bias, but it
/// decides the path of the Newton iteration when a drain swings past the
/// bulk, and the body transconductance in `.ac`.
fn sarg1<const N: usize>(vbs: Dual<N>, phi: f64) -> Dual<N> {
    let mut s = sarg(vbs, phi);
    if vbs.v > 0.0 && s.v > 0.0 {
        for (o, v) in s.d.iter_mut().zip(vbs.d) {
            *o = -v / (2.0 * s.v);
        }
    }
    s
}

/// Bulk junction current as in ngspice's `mos1load.c`: the ideal diode,
/// replaced below -3 Vt by its saturation current plus GMIN.
fn bulk_diode<const N: usize>(v: Dual<N>, is: f64, vt: f64) -> Dual<N> {
    if v.v <= -3.0 * vt {
        GMIN * v - is
    } else {
        is * ((v / vt).exp() - 1.0) + GMIN * v
    }
}

/// Meyer gate capacitances (gs, gd, gb) for the device in its current
/// orientation, from ngspice 42's `DEVqmeyer` (which returns half values):
/// VDSAT is at least 25 mV, and between -PHI/2 and threshold the gate-source
/// capacitance is split with the drain as in the linear region.
fn meyer(vgs: f64, vds: f64, von: f64, vdsat: f64, phi: f64, cox: f64) -> (f64, f64, f64) {
    const MAGIC_VDS: f64 = 0.025;
    let vgst = vgs - von;
    let vdsat = vdsat.max(MAGIC_VDS);
    let split = |cgs: f64| {
        if vds >= vdsat {
            (cgs, 0.0)
        } else {
            let vddif = 2.0 * vdsat - vds;
            let vddif1 = vdsat - vds;
            let vddif2 = vddif * vddif;
            (
                cgs * (1.0 - vddif1 * vddif1 / vddif2),
                cgs * (1.0 - vdsat * vdsat / vddif2),
            )
        }
    };
    let (gs, gd, gb) = if vgst <= -phi {
        (0.0, 0.0, cox / 2.0)
    } else if vgst <= -phi / 2.0 {
        (0.0, 0.0, -vgst * cox / (2.0 * phi))
    } else if vgst <= 0.0 {
        let (gs, gd) = split(vgst * cox / (1.5 * phi) + cox / 3.0);
        (gs, gd, -vgst * cox / (2.0 * phi))
    } else {
        let (gs, gd) = split(cox / 3.0);
        (gs, gd, 0.0)
    };
    (2.0 * gs, 2.0 * gd, 2.0 * gb)
}

impl Mosfet {
    /// A MOSFET with the given card and geometry at 27 C (card measured at
    /// 27 C unless TNOM says otherwise).
    pub fn new(model: MosModel, w: f64, l: f64, ad: f64, as_: f64, pd: f64, ps: f64) -> Mosfet {
        Mosfet::nominal(model, w, l, ad, as_, pd, ps).at_temp(temp::REFTEMP, temp::REFTEMP)
    }

    /// The MOSFET as its card gives it, before any temperature
    /// adjustment: the input of [`Mosfet::at_temp`], not for evaluation.
    pub fn nominal(model: MosModel, w: f64, l: f64, ad: f64, as_: f64, pd: f64, ps: f64) -> Mosfet {
        Mosfet {
            model,
            w,
            l,
            ad,
            as_,
            pd,
            ps,
            m: 1.0,
            temp: temp::REFTEMP,
            vt: 0.0,
            vbi: 0.0,
            u0t: 0.0,
        }
    }

    /// This MOSFET (built from its nominal card) at `t` kelvin; `tnom` is
    /// the circuit's nominal temperature, used when the card has no TNOM.
    /// Port of ngspice's `MOS1temp`.
    pub fn at_temp(&self, t: f64, tnom: f64) -> Mosfet {
        let tnom = self.model.tnom.unwrap_or(tnom);
        let nom = &self.model.with_process(tnom);
        let mut m = nom.clone();
        let vt = temp::vt(t);
        let vtnom = temp::vt(tnom);
        let ratio = t / tnom;
        m.kp = nom.kp / (ratio * ratio.sqrt());
        m.kc = nom.kc / (ratio * ratio.sqrt());
        let u0t = nom.u0 / (ratio * ratio.sqrt());
        m.phi = temp::potential(nom.phi, t, tnom);
        let (eg, eg1) = (temp::egfet(t), temp::egfet(tnom));
        let ty = nom.polarity;
        let delvt0 = if nom.level3() { nom.delvt0 } else { 0.0 };
        let tvbi = delvt0 + nom.vto - ty * (nom.gamma * nom.phi.sqrt())
            + 0.5 * (eg1 - eg)
            + ty * 0.5 * (m.phi - nom.phi);
        m.vto = tvbi + ty * nom.gamma * m.phi.sqrt();
        let sat = (-eg / vt + eg1 / vtnom).exp();
        m.is = nom.is * sat;
        m.js = nom.js * sat;
        let bot = temp::cap_factor(nom.pb, nom.mj, t, tnom);
        let side = temp::cap_factor(nom.pb, nom.mjsw, t, tnom);
        m.pb = temp::potential(nom.pb, t, tnom);
        m.cj = nom.cj * bot;
        m.cbd = nom.cbd.map(|c| c * bot);
        m.cbs = nom.cbs.map(|c| c * bot);
        m.cjsw = nom.cjsw * side;
        Mosfet {
            model: m,
            temp: t,
            vt,
            vbi: ty * tvbi,
            u0t,
            ..self.clone()
        }
    }

    fn leff(&self) -> f64 {
        let m = &self.model;
        if m.level3() {
            self.l - 2.0 * m.ld + m.xl
        } else {
            self.l - 2.0 * m.ld
        }
    }

    fn weff(&self) -> f64 {
        let m = &self.model;
        if m.level3() {
            self.w - 2.0 * m.wd + m.xw
        } else {
            self.w
        }
    }

    /// Effective width and length are positive.
    pub fn geometry_ok(&self) -> bool {
        // ngspice's level 9 wants at least 1 um.
        let min = if self.model.level == 9 { 1e-6 } else { 0.0 };
        self.leff() > min && self.weff() > min
    }

    fn vto_internal(&self) -> f64 {
        self.model.polarity * self.model.vto
    }

    fn von<const N: usize>(&self, vbs: Dual<N>) -> Dual<N> {
        let m = &self.model;
        self.vbi + m.gamma * sarg1(vbs, m.phi)
    }

    fn sat_currents(&self) -> (f64, f64) {
        let m = &self.model;
        let (d, s) = if m.js == 0.0 || self.ad == 0.0 || self.as_ == 0.0 {
            (m.is, m.is)
        } else {
            (m.js * self.ad, m.js * self.as_)
        };
        (d * self.m, s * self.m)
    }

    /// Drain current in the internal (NMOS) frame, from drain to source,
    /// for `vds >= 0`, with the turn-on voltage and saturation voltage
    /// that the Meyer capacitances use. Variables: (vgs, vds, vbs).
    pub fn drain(&self, vgs: Dual<3>, vds: Dual<3>, vbs: Dual<3>) -> (Dual<3>, f64, f64) {
        if self.model.level3() {
            return self.drain3(vgs, vds, vbs);
        }
        if self.model.level == 6 {
            return self.drain6(vgs, vds, vbs);
        }
        if self.model.level == 2 {
            let (cd, gm, gds, gmbs, von, vdsat) = self.mos2load(vgs.v, vds.v, vbs.v);
            let mut out = Dual::cst(cd);
            for k in 0..3 {
                out.d[k] = gm * vgs.d[k] + gds * vds.d[k] + gmbs * vbs.d[k];
            }
            return (out, von, vdsat);
        }
        let von = self.von(vbs).v;
        (self.ids(vgs, vds, vbs), von, (vgs.v - von).max(0.0))
    }

    /// Level 6 (n-th power law) drain current, from ngspice's `mos6load.c`,
    /// whose derivatives are exact.
    fn drain6(&self, vgs: Dual<3>, vds: Dual<3>, vbs: Dual<3>) -> (Dual<3>, f64, f64) {
        let m = &self.model;
        let von = self.vbi + m.gamma * sarg(vbs, m.phi) - m.gamma1 * vbs - m.sigma * vds;
        let vgon = vgs - von;
        if vgon.v <= 0.0 {
            return (Dual::cst(0.0), von.v, 0.0);
        }
        let betac = m.kc * self.m * self.w / self.leff();
        let lv = vgon.ln();
        let vdsat = m.kv * (lv * m.nv).exp();
        let idsat = betac * (lv * m.nc).exp();
        let lambda = m.lambda - m.lambda1 * vbs;
        let mut cd = idsat * (1.0 + lambda * vds);
        if vdsat.v > vds.v {
            let vdst = vds / vdsat;
            cd = cd * (2.0 - vdst) * vdst;
        }
        (cd, von.v, vdsat.v)
    }

    /// Level 3 drain current, ported from ngspice's `mos3load.c`.
    ///
    /// The derivatives are ngspice's hand-written ones, not exact: they
    /// drop some terms (gm is a few percent low with VMAX), but the small
    /// signal results then agree with ngspice.
    fn drain3(&self, vgs: Dual<3>, vds: Dual<3>, vbs: Dual<3>) -> (Dual<3>, f64, f64) {
        let (cd, gm, gds, gmbs, von, vdsat) = self.mos3load(vgs.v, vds.v, vbs.v);
        let mut out = Dual::cst(cd);
        for k in 0..3 {
            out.d[k] = gm * vgs.d[k] + gds * vds.d[k] + gmbs * vbs.d[k];
        }
        (out, von, vdsat)
    }

    /// `(cdrain, gm, gds, gmbs, von, vdsat)` for `vds >= 0` in the internal
    /// frame, line for line from `mos3load.c` (without the BADMOS3 option).
    #[allow(clippy::many_single_char_names)]
    fn mos3load(&self, vgs: f64, vds: f64, vbs: f64) -> (f64, f64, f64, f64, f64, f64) {
        const COEFF0: f64 = 0.0631353;
        const COEFF1: f64 = 0.8013292;
        const COEFF2: f64 = -0.01110777;
        let m = &self.model;
        let (leff, weff) = (self.leff(), self.weff());
        let mut beta = m.kp * self.m * weff / leff;
        let oxide_cap = m.cox * leff * self.m * weff;
        let vt = self.vt;
        let phi = m.phi;
        let mut vdsat = 0.0;
        let oneoverxl = 1.0 / leff;
        let eta = m.eta * 8.15e-22 / (m.cox * leff * leff * leff);
        // Square root term.
        let (phibs, sqphbs, dsqdvb) = if vbs <= 0.0 {
            let phibs = phi - vbs;
            let sq = phibs.sqrt();
            (phibs, sq, -0.5 / sq)
        } else {
            let sqphis = phi.sqrt();
            let sqphs3 = phi * sqphis;
            let sq = sqphis / (1.0 + vbs / (phi + phi));
            let phibs = sq * sq;
            (phibs, sq, -phibs / (sqphs3 + sqphs3))
        };
        // Short channel effect factor.
        let (fshort, dfsdvb) = if m.xj != 0.0 && m.cdlw != 0.0 {
            let wps = m.cdlw * sqphbs;
            let oneoverxj = 1.0 / m.xj;
            let xjonxl = m.xj * oneoverxl;
            let djonxj = m.ld * oneoverxj;
            let wponxj = wps * oneoverxj;
            let wconxj = COEFF0 + COEFF1 * wponxj + COEFF2 * wponxj * wponxj;
            let arga = wconxj + djonxj;
            let argc = wponxj / (1.0 + wponxj);
            let argb = (1.0 - argc * argc).sqrt();
            let fshort = 1.0 - xjonxl * (arga * argb - djonxj);
            let dwpdvb = m.cdlw * dsqdvb;
            let dadvb = (COEFF1 + COEFF2 * (wponxj + wponxj)) * dwpdvb * oneoverxj;
            let dbdvb = -argc * argc * (1.0 - argc) * dwpdvb / (argb * wps);
            (fshort, -xjonxl * (dadvb * argb + arga * dbdvb))
        } else {
            (1.0, 0.0)
        };
        // Body effect.
        let gammas = m.gamma * fshort;
        let fbodys = 0.5 * gammas / (sqphbs + sqphbs);
        let fbody = fbodys + m.narrow / weff;
        let onfbdy = 1.0 / (1.0 + fbody);
        let dfbdvb = -fbodys * dsqdvb / sqphbs + fbodys * dfsdvb / fshort;
        let qbonco = gammas * sqphbs + m.narrow * phibs / weff;
        let dqbdvb = gammas * dsqdvb + m.gamma * dfsdvb * sqphbs - m.narrow / weff;
        // Static feedback and threshold.
        let vbix = self.vbi - eta * vds;
        let vth = vbix + qbonco;
        let dvtdvd = -eta;
        let dvtdvb = dqbdvb;
        // Joint weak and strong inversion.
        let mut von = vth;
        let (mut xn, mut dxndvb, mut dvodvd, mut dvodvb) = (1.0, 0.0, 0.0, 0.0);
        if m.nfs != 0.0 {
            let csonco = crate::devices::CHARGE * m.nfs * 1e4 * leff * weff * self.m / oxide_cap;
            let cdonco = qbonco / (phibs + phibs);
            xn = 1.0 + csonco + cdonco;
            von = vth + vt * xn;
            dxndvb = dqbdvb / (phibs + phibs) - qbonco * dsqdvb / (phibs * sqphbs);
            dvodvd = dvtdvd;
            dvodvb = dvtdvb + vt * dxndvb;
        } else if vgs <= von {
            return (0.0, 0.0, 0.0, 0.0, von, vdsat);
        }
        let vgsx = vgs.max(von);
        // Mobility modulation by the gate voltage.
        let onfg = 1.0 + m.theta * (vgsx - vth);
        let fgate = 1.0 / onfg;
        let us = self.u0t * 1e-4 * fgate;
        let dfgdvg = -m.theta * fgate * fgate;
        let dfgdvd = -dfgdvg * dvtdvd;
        let dfgdvb = -dfgdvg * dvtdvb;
        // Saturation voltage.
        let (dvsdvg, dvsdvd, dvsdvb);
        let mut onvdsc = 0.0;
        vdsat = (vgsx - vth) * onfbdy;
        if m.vmax <= 0.0 {
            dvsdvg = onfbdy;
            dvsdvd = -dvsdvg * dvtdvd;
            dvsdvb = -dvsdvg * dvtdvb - vdsat * dfbdvb * onfbdy;
        } else {
            let vdsc = leff * m.vmax / us;
            onvdsc = 1.0 / vdsc;
            let arga = (vgsx - vth) * onfbdy;
            let argb = (arga * arga + vdsc * vdsc).sqrt();
            vdsat = arga + vdsc - argb;
            let dvsdga = (1.0 - arga / argb) * onfbdy;
            dvsdvg = dvsdga - (1.0 - vdsc / argb) * vdsc * dfgdvg * onfg;
            dvsdvd = -dvsdvg * dvtdvd;
            dvsdvb = -dvsdvg * dvtdvb - arga * dvsdga * dfbdvb;
        }
        // Current factors in the linear region.
        let vdsx = vds.min(vdsat);
        let (mut cdrain, mut gm, mut gds, mut gmbs);
        if vdsx == 0.0 {
            beta *= fgate;
            cdrain = 0.0;
            gm = 0.0;
            gds = beta * (vgsx - vth);
            gmbs = 0.0;
            if m.nfs != 0.0 && vgs < von {
                gds *= ((vgs - von) / (vt * xn)).exp();
            }
            return (cdrain, gm, gds, gmbs, von, vdsat);
        }
        let cdo = vgsx - vth - 0.5 * (1.0 + fbody) * vdsx;
        let dcodvb = -dvtdvb - 0.5 * dfbdvb * vdsx;
        let cdnorm = cdo * vdsx;
        gm = vdsx;
        gds = if vds > vdsat {
            -dvtdvd * vdsx
        } else {
            vgsx - vth - (1.0 + fbody + dvtdvd) * vdsx
        };
        gmbs = dcodvb * vdsx;
        // Drain current without velocity saturation.
        let cd1 = beta * cdnorm;
        beta *= fgate;
        cdrain = beta * cdnorm;
        gm = beta * gm + dfgdvg * cd1;
        gds = beta * gds + dfgdvd * cd1;
        gmbs = beta * gmbs + dfgdvb * cd1;
        // Velocity saturation factor.
        let (mut fdrain, mut dfddvg, mut dfddvd, mut dfddvb) = (0.0, 0.0, 0.0, 0.0);
        if m.vmax > 0.0 {
            fdrain = 1.0 / (1.0 + vdsx * onvdsc);
            let fd2 = fdrain * fdrain;
            let arga = fd2 * vdsx * onvdsc * onfg;
            dfddvg = -dfgdvg * arga;
            dfddvd = if vds > vdsat {
                -dfgdvd * arga
            } else {
                -dfgdvd * arga - fd2 * onvdsc
            };
            dfddvb = -dfgdvb * arga;
            gm = fdrain * gm + dfddvg * cdrain;
            gds = fdrain * gds + dfddvd * cdrain;
            gmbs = fdrain * gmbs + dfddvb * cdrain;
            cdrain *= fdrain;
        }
        // Channel length modulation: Some((delxl, dldvd, ddldvg, ddldvd, ddldvb)).
        let mut gds0 = 0.0;
        let clm = if vds <= vdsat {
            if m.vmax > 0.0 || m.alpha == 0.0 {
                None
            } else {
                let mut arga = vds / vdsat;
                let mut delxl = (m.kappa * m.alpha * vdsat / 8.0).sqrt();
                let dldvd = 4.0 * delxl * arga * arga * arga / vdsat;
                arga *= arga;
                arga *= arga;
                delxl *= arga;
                Some((delxl, dldvd, 0.0, -dldvd, 0.0))
            }
        } else if m.vmax <= 0.0 {
            let delxl = (m.kappa * m.alpha * (vds - vdsat + vdsat / 8.0)).sqrt();
            let dldvd = 0.5 * delxl / (vds - vdsat + vdsat / 8.0);
            Some((delxl, dldvd, 0.0, -dldvd, 0.0))
        } else if m.alpha == 0.0 {
            None
        } else {
            let cdsat = cdrain;
            let gdsat = (cdsat * (1.0 - fdrain) * onvdsc).max(1.0e-12);
            let gdoncd = gdsat / cdsat;
            let gdonfd = gdsat / (1.0 - fdrain);
            let gdonfg = gdsat * onfg;
            let dgdvg = gdoncd * gm - gdonfd * dfddvg + gdonfg * dfgdvg;
            let dgdvd = gdoncd * gds - gdonfd * dfddvd + gdonfg * dfgdvd;
            let dgdvb = gdoncd * gmbs - gdonfd * dfddvb + gdonfg * dfgdvb;
            let emax = m.kappa * cdsat * oneoverxl / gdsat;
            let emoncd = emax / cdsat;
            let emongd = emax / gdsat;
            let demdvg = emoncd * gm - emongd * dgdvg;
            let demdvd = emoncd * gds - emongd * dgdvd;
            let demdvb = emoncd * gmbs - emongd * dgdvb;
            let arga = 0.5 * emax * m.alpha;
            let argc = m.kappa * m.alpha;
            let argb = (arga * arga + argc * (vds - vdsat)).sqrt();
            let delxl = argb - arga;
            let (dldvd, dldem) = if argb != 0.0 {
                (argc / (argb + argb), 0.5 * (arga / argb - 1.0) * m.alpha)
            } else {
                (0.0, 0.0)
            };
            Some((
                delxl,
                dldvd,
                dldem * demdvg,
                dldem * demdvd - dldvd,
                dldem * demdvb,
            ))
        };
        if let Some((mut delxl, mut dldvd, mut ddldvg, mut ddldvd, mut ddldvb)) = clm {
            // Punch-through approximation.
            if delxl > 0.5 * leff {
                delxl = leff - leff * leff / (4.0 * delxl);
                let arga = 4.0 * (leff - delxl) * (leff - delxl) / (leff * leff);
                ddldvg *= arga;
                ddldvd *= arga;
                ddldvb *= arga;
                dldvd *= arga;
            }
            // Saturation region.
            let dlonxl = delxl * oneoverxl;
            let xlfact = 1.0 / (1.0 - dlonxl);
            cdrain *= xlfact;
            let diddl = cdrain / (leff - delxl);
            gm = gm * xlfact + diddl * ddldvg;
            gmbs = gmbs * xlfact + diddl * ddldvb;
            gds0 = diddl * ddldvd;
            gm += gds0 * dvsdvg;
            gmbs += gds0 * dvsdvb;
            gds = gds * xlfact + diddl * dldvd + gds0 * dvsdvd;
        }
        // Weak inversion.
        if vgs < von {
            let onxn = 1.0 / xn;
            let ondvt = onxn / vt;
            let wfact = ((vgs - von) * ondvt).exp();
            cdrain *= wfact;
            let gms = gm * wfact;
            let gmw = cdrain * ondvt;
            gm = gmw;
            if vds > vdsat {
                gm += gds0 * dvsdvg * wfact;
            }
            gds = gds * wfact + (gms - gmw) * dvodvd;
            gmbs = gmbs * wfact + (gms - gmw) * dvodvb - gmw * (vgs - von) * onxn * dxndvb;
        }
        (cdrain, gm, gds, gmbs, von, vdsat)
    }

    /// `(cdrain, gm, gds, gmbs, von, vdsat)` of level 2 for `vds >= 0` in
    /// the internal frame, line for line from ngspice's `mos2load.c`
    /// (`moseq2`), with its hand-written derivatives. As there, the
    /// mobility is the card's U0, not adjusted for temperature, and the
    /// punch-through limit uses the temperature-adjusted PB.
    #[allow(clippy::many_single_char_names)]
    fn mos2load(&self, vgs: f64, vds: f64, vbs: f64) -> (f64, f64, f64, f64, f64, f64) {
        const SIG1: [f64; 4] = [1.0, -1.0, 1.0, -1.0];
        const SIG2: [f64; 4] = [1.0, 1.0, -1.0, -1.0];
        let m = &self.model;
        let (lvgs, lvds, lvbs) = (vgs, vds, vbs);
        let tphi = m.phi;
        let vt = self.vt;
        let leff = self.l - 2.0 * m.ld;
        let nsub = m.nsub.filter(|_| m.cox > 0.0).unwrap_or(0.0);
        let xd = m.cdlw;
        let oxide_cap = m.cox * leff * self.m * self.w;
        let beta = m.kp * self.w * self.m / leff;
        let nfs_on = m.nfs != 0.0 && oxide_cap != 0.0;
        let phi_min_vbs = tphi - lvbs;
        let mut xlamda = m.lambda;

        let (sarg1, dsrgdb, d2sdb2) = if lvbs <= 0.0 {
            let sarg1 = phi_min_vbs.sqrt();
            let dsrgdb = -0.5 / sarg1;
            (sarg1, dsrgdb, 0.5 * dsrgdb / phi_min_vbs)
        } else {
            let sphi = tphi.sqrt();
            let sphi3 = tphi * sphi;
            let sarg1 = sphi / (1.0 + 0.5 * lvbs / tphi);
            let tmp = sarg1 / sphi3;
            let dsrgdb = -0.5 * sarg1 * tmp;
            (sarg1, dsrgdb, -dsrgdb * tmp)
        };
        let (mut barg, dbrgdb, d2bdb2) = if lvbs - lvds <= 0.0 {
            let barg = (phi_min_vbs + lvds).sqrt();
            let dbrgdb = -0.5 / barg;
            (barg, dbrgdb, 0.5 * dbrgdb / (phi_min_vbs + lvds))
        } else {
            let sphi = tphi.sqrt();
            let sphi3 = tphi * sphi;
            let barg = sphi / (1.0 + 0.5 * (lvbs - lvds) / tphi);
            let tmp = barg / sphi3;
            let dbrgdb = -0.5 * barg * tmp;
            (barg, dbrgdb, -dbrgdb * tmp)
        };
        // Threshold voltage, with the narrow-channel effect.
        let factor = 0.125 * m.delta * 2.0 * std::f64::consts::PI * EPS_SI / oxide_cap * leff;
        let eta = 1.0 + factor;
        let vbin = self.vbi + factor * phi_min_vbs;
        let (gamasd, dgddvb, dgdvds, dgddb2);
        if m.gamma > 0.0 || nsub > 0.0 {
            let xwd = xd * barg;
            let xws = xd * sarg1;
            // Short-channel effect with vds != 0.
            let (mut argss, mut argsd) = (0.0, 0.0);
            let (mut dbargs, mut dbargd) = (0.0, 0.0);
            let mut dgdvds_ = 0.0;
            let mut dgddb2_ = 0.0;
            let (mut args, mut argd, mut argxs, mut argxd) = (0.0, 0.0, 0.0, 0.0);
            if m.xj > 0.0 {
                let tmp = 2.0 / m.xj;
                argxs = 1.0 + xws * tmp;
                argxd = 1.0 + xwd * tmp;
                args = argxs.sqrt();
                argd = argxd.sqrt();
                let tmp = 0.5 * m.xj / leff;
                argss = tmp * (args - 1.0);
                argsd = tmp * (argd - 1.0);
            }
            gamasd = m.gamma * (1.0 - argss - argsd);
            let dbxwd = xd * dbrgdb;
            let dbxws = xd * dsrgdb;
            if m.xj > 0.0 {
                let tmp = 0.5 / leff;
                dbargs = tmp * dbxws / args;
                dbargd = tmp * dbxwd / argd;
                let dasdb2 = -xd * (d2sdb2 + dsrgdb * dsrgdb * xd / (m.xj * argxs)) / (leff * args);
                let daddb2 = -xd * (d2bdb2 + dbrgdb * dbrgdb * xd / (m.xj * argxd)) / (leff * argd);
                dgddb2_ = -0.5 * m.gamma * (dasdb2 + daddb2);
            }
            dgddvb = -m.gamma * (dbargs + dbargd);
            if m.xj > 0.0 {
                let ddxwd = -dbxwd;
                dgdvds_ = -m.gamma * 0.5 * ddxwd / (leff * argd);
            }
            dgdvds = dgdvds_;
            dgddb2 = dgddb2_;
        } else {
            gamasd = m.gamma;
            dgddvb = 0.0;
            dgdvds = 0.0;
            dgddb2 = 0.0;
        }
        let mut von = vbin + gamasd * sarg1;
        let vth = von;
        let mut vdsat = 0.0;
        let (mut xn, mut argg) = (0.0, 0.0);
        let vgst;
        if nfs_on {
            let cfs = crate::devices::CHARGE * m.nfs * 1e4;
            let cdonco = -(gamasd * dsrgdb + dgddvb * sarg1) + factor;
            xn = 1.0 + cfs / oxide_cap * self.m * self.w * leff + cdonco;
            let tmp = vt * xn;
            von += tmp;
            argg = 1.0 / tmp;
            vgst = lvgs - von;
        } else {
            vgst = lvgs - von;
            if lvgs <= vbin {
                // Cutoff.
                return (0.0, 0.0, 0.0, 0.0, von, vdsat);
            }
        }
        let sarg3 = sarg1 * sarg1 * sarg1;
        let sbiarg = m.pb.sqrt();
        let mut gammad = gamasd;
        let mut dgdvbs = dgddvb;
        let mut body = barg * barg * barg - sarg3;
        let mut gdbdv = 2.0 * gammad * (barg * barg * dbrgdb - sarg1 * sarg1 * dsrgdb);
        let mut dodvbs = -factor + dgdvbs * sarg1 + gammad * dsrgdb;
        let (mut dxndvb, mut dxndvd, mut dodvds) = (0.0, 0.0, 0.0);
        if nfs_on {
            dxndvb = 2.0 * dgdvbs * dsrgdb + gammad * d2sdb2 + dgddb2 * sarg1;
            dodvbs += vt * dxndvb;
            dxndvd = dgdvds * dsrgdb;
            dodvds = dgdvds * sarg1 + vt * dxndvd;
        }
        // Effective mobility and its derivatives.
        let crit = m.ucrit * 100.0 * EPS_SI / m.cox;
        let (ufact, ueff, dudvgs, dudvds, dudvbs) = if oxide_cap > 0.0 && vgst > crit {
            let ufact = (m.uexp * (crit / vgst).ln()).exp();
            (
                ufact,
                m.u0 * 1e-4 * ufact,
                -ufact * m.uexp / vgst,
                0.0,
                m.uexp * ufact * dodvbs / vgst,
            )
        } else {
            (1.0, m.u0 * 1e-4, 0.0, 0.0, 0.0)
        };
        // Saturation voltage (Grove-Frohman).
        let mut vgsx = lvgs;
        gammad = gamasd / eta;
        dgdvbs = dgddvb;
        if nfs_on {
            vgsx = lvgs.max(von);
        }
        let (mut dsdvgs, mut dsdvbs);
        if gammad > 0.0 {
            let gammd2 = gammad * gammad;
            let argv = (vgsx - vbin) / eta + phi_min_vbs;
            if argv <= 0.0 {
                vdsat = 0.0;
                dsdvgs = 0.0;
                dsdvbs = 0.0;
            } else {
                let arg1 = (1.0 + 4.0 * argv / gammd2).sqrt();
                vdsat = ((vgsx - vbin) / eta + gammd2 * (1.0 - arg1) / 2.0).max(0.0);
                dsdvgs = (1.0 - 1.0 / arg1) / eta;
                dsdvbs = (gammad * (1.0 - arg1) + 2.0 * argv / (gammad * arg1)) / eta * dgdvbs
                    + 1.0 / arg1
                    + factor * dsdvgs;
            }
        } else {
            vdsat = ((vgsx - vbin) / eta).max(0.0);
            dsdvgs = 1.0;
            dsdvbs = 0.0;
        }
        if m.vmax > 0.0 {
            // Baum's theory of scattering velocity saturation.
            let v1 = (vgsx - vbin) / eta + phi_min_vbs;
            let v2 = phi_min_vbs;
            let xv = m.vmax * leff / ueff;
            let a1 = gammad / 0.75;
            let b1 = -2.0 * (v1 + xv);
            let c1 = -2.0 * gammad * xv;
            let d1 = 2.0 * v1 * (v2 + xv) - v2 * v2 - 4.0 / 3.0 * gammad * sarg3;
            let a = -b1;
            let b = a1 * c1 - 4.0 * d1;
            let c = -d1 * (a1 * a1 - 4.0 * b1) - c1 * c1;
            let r = -a * a / 3.0 + b;
            let s = 2.0 * a * a * a / 27.0 - a * b / 3.0 + c;
            let r3 = r * r * r;
            let s2 = s * s;
            let p = s2 / 4.0 + r3 / 27.0;
            let p0 = p.abs();
            let p2 = p0.sqrt();
            let y3 = if p < 0.0 {
                let ro = ((s2 / 4.0 + p0).sqrt().ln() / 3.0).exp();
                let fi = (-2.0 * p2 / s).atan();
                2.0 * ro * (fi / 3.0).cos() - a / 3.0
            } else {
                let p3 = ((-s / 2.0 + p2).abs().ln() / 3.0).exp();
                let p4 = ((-s / 2.0 - p2).abs().ln() / 3.0).exp();
                p3 + p4 - a / 3.0
            };
            let a3 = (a1 * a1 / 4.0 - b1 + y3).sqrt();
            let b3 = (y3 * y3 / 4.0 - d1).sqrt();
            let mut x4 = Vec::with_capacity(8);
            for i in 0..4 {
                let a4 = a1 / 2.0 + SIG1[i] * a3;
                let b4 = y3 / 2.0 + SIG2[i] * b3;
                let delta4 = a4 * a4 / 4.0 - b4;
                if delta4 < 0.0 {
                    continue;
                }
                let tmp = delta4.sqrt();
                x4.push(-a4 / 2.0 + tmp);
                x4.push(-a4 / 2.0 - tmp);
            }
            let mut jknt = 0;
            let mut xvalid = 0.0;
            for &x in &x4 {
                if x <= 0.0 {
                    continue;
                }
                let poly = x * x * x * x + a1 * x * x * x + b1 * x * x + c1 * x + d1;
                if poly.abs() > 1e-6 {
                    continue;
                }
                jknt += 1;
                if jknt <= 1 {
                    xvalid = x;
                }
                if x > xvalid {
                    continue;
                }
                xvalid = x;
            }
            if jknt > 0 {
                vdsat = xvalid * xvalid - phi_min_vbs;
            }
        }
        // Effective channel length and its derivatives.
        let (mut bsarg, mut bodys, mut gdbdvs) = (0.0, 0.0, 0.0);
        let (mut dldvgs, mut dldvds, mut dldvbs) = (0.0, 0.0, 0.0);
        if lvds != 0.0 {
            gammad = gamasd;
            let dbsrdb;
            if lvbs - vdsat <= 0.0 {
                bsarg = (vdsat + phi_min_vbs).sqrt();
                dbsrdb = -0.5 / bsarg;
            } else {
                let sphi = tphi.sqrt();
                let sphi3 = tphi * sphi;
                bsarg = sphi / (1.0 + 0.5 * (lvbs - vdsat) / tphi);
                dbsrdb = -0.5 * bsarg * bsarg / sphi3;
            }
            bodys = bsarg * bsarg * bsarg - sarg3;
            gdbdvs = 2.0 * gammad * (bsarg * bsarg * dbsrdb - sarg1 * sarg1 * dsrgdb);
            let mut dldsat = None;
            if m.vmax <= 0.0 {
                if nsub != 0.0 && xlamda <= 0.0 {
                    let argv = (lvds - vdsat) / 4.0;
                    let sargv = (1.0 + argv * argv).sqrt();
                    let arg1 = (argv + sargv).sqrt();
                    let xlfact = xd / (leff * lvds);
                    xlamda = xlfact * arg1;
                    dldsat = Some(lvds * xlamda / (8.0 * sargv));
                }
            } else {
                let argv = (vgsx - vbin) / eta - vdsat;
                let xdv = xd / m.neff.sqrt();
                let xlv = m.vmax * xdv / (2.0 * ueff);
                let vqchan = argv - gammad * bsarg;
                let dqdsat = -1.0 + gammad * dbsrdb;
                let vl = m.vmax * leff;
                let dfunds = vl * dqdsat - ueff * vqchan;
                let dfundg = (vl - ueff * vdsat) / eta;
                let dfundb = -vl * (1.0 + dqdsat - factor / eta)
                    + ueff * (gdbdvs - dgdvbs * bodys / 1.5) / eta;
                dsdvgs = -dfundg / dfunds;
                dsdvbs = -dfundb / dfunds;
                if nsub != 0.0 && xlamda <= 0.0 {
                    let argv = (lvds - vdsat).max(0.0);
                    let xls = (xlv * xlv + argv).sqrt();
                    let xlfact = xdv / (leff * lvds);
                    xlamda = xlfact * (xls - xlv);
                    dldsat = Some(xdv / (2.0 * xls) / leff);
                }
            }
            if let Some(dldsat) = dldsat {
                dldvgs = dldsat * dsdvgs;
                dldvds = -xlamda + dldsat;
                dldvbs = dldsat * dsdvbs;
            }
        }
        // Limit channel shortening at punch-through.
        let mut xwb = xd * sbiarg;
        let xld = leff - xwb;
        let mut clfact = 1.0 - xlamda * lvds;
        dldvds = -xlamda - dldvds;
        let mut xleff = leff * clfact;
        let deltal = xlamda * lvds * leff;
        if nsub == 0.0 {
            xwb = 0.25e-6;
        }
        if xleff < xwb {
            xleff = xwb / (1.0 + (deltal - xld) / xwb);
            clfact = xleff / leff;
            let dfact = xleff * xleff / (xwb * xwb);
            dldvgs *= dfact;
            dldvds *= dfact;
            dldvbs *= dfact;
        }
        // Effective beta.
        let beta1 = beta * ufact / clfact;
        gammad = gamasd;
        dgdvbs = dgddvb;
        if lvds <= 1e-10 {
            let gds = if lvgs <= von {
                if !nfs_on {
                    0.0
                } else {
                    beta1 * (von - vbin - gammad * sarg1) * (argg * (lvgs - von)).exp()
                }
            } else {
                beta1 * (lvgs - vbin - gammad * sarg1)
            };
            return (0.0, 0.0, gds, 0.0, von, vdsat);
        }
        let on = if nfs_on { lvgs > von } else { lvgs > vbin };
        if !on {
            // Subthreshold region (only reached with NFS).
            if vdsat <= 0.0 {
                // ngspice keeps stale values when lvgs > vth here.
                let _ = vth;
                return (0.0, 0.0, 0.0, 0.0, von, vdsat);
            }
            let vdson = vdsat.min(lvds);
            if lvds > vdsat {
                barg = bsarg;
                body = bodys;
                gdbdv = gdbdvs;
            }
            let cdson = beta1 * ((von - vbin - eta * vdson * 0.5) * vdson - gammad * body / 1.5);
            let didvds = beta1 * (von - vbin - eta * vdson - gammad * barg);
            let mut gdson = -cdson * dldvds / clfact - beta1 * dgdvds * body / 1.5;
            if lvds < vdsat {
                gdson += didvds;
            }
            let mut gbson = -cdson * dldvbs / clfact
                + beta1 * (dodvbs * vdson + factor * vdson - dgdvbs * body / 1.5 - gdbdv);
            if lvds > vdsat {
                gbson += didvds * dsdvbs;
            }
            let expg = (argg * (lvgs - von)).exp();
            let cdrain = cdson * expg;
            let gmw = cdrain * argg;
            let mut gm = gmw;
            if lvds > vdsat {
                gm = gmw + didvds * dsdvgs * expg;
            }
            let tmp = gmw * (lvgs - von) / xn;
            let gds = gdson * expg - gm * dodvds - tmp * dxndvd;
            let gmbs = gbson * expg - gm * dodvbs - tmp * dxndvb;
            return (cdrain, gm, gds, gmbs, von, vdsat);
        }
        if lvds <= vdsat {
            // Linear region.
            let cdrain = beta1 * ((lvgs - vbin - eta * lvds / 2.0) * lvds - gammad * body / 1.5);
            let gm = cdrain * (dudvgs / ufact - dldvgs / clfact) + beta1 * lvds;
            let gds = cdrain * (dudvds / ufact - dldvds / clfact)
                + beta1 * (lvgs - vbin - eta * lvds - gammad * barg - dgdvds * body / 1.5);
            let gmbs = cdrain * (dudvbs / ufact - dldvbs / clfact)
                - beta1 * (gdbdv + dgdvbs * body / 1.5 - factor * lvds);
            (cdrain, gm, gds, gmbs, von, vdsat)
        } else {
            // Saturation region.
            let cdrain = beta1 * ((lvgs - vbin - eta * vdsat / 2.0) * vdsat - gammad * bodys / 1.5);
            let gm = cdrain * (dudvgs / ufact - dldvgs / clfact)
                + beta1 * vdsat
                + beta1 * (lvgs - vbin - eta * vdsat - gammad * bsarg) * dsdvgs;
            let gds = -cdrain * dldvds / clfact - beta1 * dgdvds * bodys / 1.5;
            let gmbs = cdrain * (dudvbs / ufact - dldvbs / clfact)
                - beta1 * (gdbdvs + dgdvbs * bodys / 1.5 - factor * vdsat)
                + beta1 * (lvgs - vbin - eta * vdsat - gammad * bsarg) * dsdvbs;
            (cdrain, gm, gds, gmbs, von, vdsat)
        }
    }

    /// Level 1 drain current in the internal (NMOS) frame, from drain to
    /// source, for `vds >= 0`. Variables: (vgs, vds, vbs).
    pub fn ids(&self, vgs: Dual<3>, vds: Dual<3>, vbs: Dual<3>) -> Dual<3> {
        let m = &self.model;
        let beta = m.kp * self.m * self.w / self.leff();
        let vgst = vgs - self.von(vbs);
        if vgst.v <= 0.0 {
            return Dual::cst(0.0);
        }
        let betap = beta * (1.0 + m.lambda * vds);
        if vgst.v <= vds.v {
            0.5 * betap * vgst * vgst
        } else {
            betap * vds * (vgst - 0.5 * vds)
        }
    }

    pub fn eval(&self, v: &[f64; MAX_TERMINALS]) -> Eval {
        let m = &self.model;
        let p = m.polarity;
        let vgs = Dual::<3>::var(0, p * (v[G] - v[S]));
        let vds = Dual::<3>::var(1, p * (v[D] - v[S]));
        let vbs = Dual::<3>::var(2, p * (v[BK] - v[S]));
        let vgd = vgs - vds;
        let vbd = vbs - vds;
        let normal = vds.v >= 0.0;
        // Drain-to-source channel current in the internal frame, with the
        // turn-on and saturation voltages of the present orientation.
        let (id, von, vdsat) = if normal {
            self.drain(vgs, vds, vbs)
        } else {
            let (i, von, vdsat) = self.drain(vgd, -vds, vbd);
            (-i, von, vdsat)
        };
        let (isd, iss) = self.sat_currents();
        let cbd = bulk_diode(vbd, isd, self.vt);
        let cbs = bulk_diode(vbs, iss, self.vt);

        let mut e = Eval::default();
        let pairs = [(G, S), (D, S), (BK, S)];
        scatter(id - cbd, D, pairs, p, &mut e.i, &mut e.g);
        scatter(cbd + cbs, BK, pairs, p, &mut e.i, &mut e.g);
        scatter(-id - cbs, S, pairs, p, &mut e.i, &mut e.g);

        // Bulk junction charges.
        let mult = self.m;
        let (czbd, czbs) = (
            mult * m.cbd.unwrap_or(m.cj * self.ad),
            mult * m.cbs.unwrap_or(m.cj * self.as_),
        );
        let qbd = depletion_charge(vbd, czbd, m.pb, m.mj, m.fc)
            + depletion_charge(vbd, mult * m.cjsw * self.pd, m.pb, m.mjsw, m.fc);
        let qbs = depletion_charge(vbs, czbs, m.pb, m.mj, m.fc)
            + depletion_charge(vbs, mult * m.cjsw * self.ps, m.pb, m.mjsw, m.fc);
        scatter(qbd + qbs, BK, pairs, p, &mut e.q, &mut e.c);
        scatter(-qbd, D, pairs, p, &mut e.q, &mut e.c);
        scatter(-qbs, S, pairs, p, &mut e.q, &mut e.c);
        // Overlap capacitances are linear: charge C * v on each pair.
        let (leff, weff) = (self.leff(), self.weff());
        for (k, (cap, a, b)) in [
            (mult * m.cgso * weff, G, S),
            (mult * m.cgdo * weff, G, D),
            (mult * m.cgbo * leff, G, BK),
        ]
        .into_iter()
        .enumerate()
        {
            e.qlte[k] = cap * (v[a] - v[b]);
            if cap != 0.0 {
                let q = cap * (v[a] - v[b]);
                e.q[a] += q;
                e.q[b] -= q;
                cap_between(&mut e.c, a, b, cap);
            }
        }
        // Intrinsic gate capacitances (Meyer), with source and drain
        // swapped in reverse mode.
        if m.cox > 0.0 {
            let cox = mult * m.cox * weff * leff;
            let (vgs_x, vds_x) = if normal {
                (vgs.v, vds.v)
            } else {
                (vgd.v, -vds.v)
            };
            let (cgs, cgd, cgb) = meyer(vgs_x, vds_x, von, vdsat, m.phi, cox);
            let (cgs, cgd) = if normal { (cgs, cgd) } else { (cgd, cgs) };
            cap_between(&mut e.meyer, G, S, cgs);
            cap_between(&mut e.meyer, G, D, cgd);
            cap_between(&mut e.meyer, G, BK, cgb);
        }
        e
    }

    /// Channel area in ngspice's flicker-noise formula: `W M (L - 2 LD)`
    /// for level 1, `(W - 2 WD) (L - 2 LD)` for level 3.
    fn flicker_area(&self) -> f64 {
        let m = &self.model;
        if m.level == 9 {
            (self.w - 2.0 * m.wd) * self.m * (self.l - 2.0 * m.ld)
        } else if m.level == 3 {
            (self.w - 2.0 * m.wd) * (self.l - 2.0 * m.ld)
        } else {
            self.w * self.m * (self.l - 2.0 * m.ld)
        }
    }

    /// Channel thermal noise `4kT (2/3) gm` and flicker noise
    /// `KF |Id|^AF / (f W Leff Cox^2)`, both between drain and source, as
    /// ngspice's level 1 model (which takes Cox for TOX = 100 nm when TOX
    /// is not given).
    pub fn noise(&self, v: &[f64; MAX_TERMINALS]) -> Vec<NoiseSource> {
        let m = &self.model;
        // ngspice's level 6 has no noise model.
        if m.level == 6 {
            return Vec::new();
        }
        let p = m.polarity;
        let vgs = Dual::<3>::var(0, p * (v[G] - v[S]));
        let vds = Dual::<3>::var(1, p * (v[D] - v[S]));
        let vbs = Dual::<3>::var(2, p * (v[BK] - v[S]));
        let id = if vds.v >= 0.0 {
            self.drain(vgs, vds, vbs).0
        } else {
            -self.drain(vgs - vds, -vds, vbs - vds).0
        };
        let gm = id.d[0].abs();
        // Drain terminal current (channel minus bulk-drain junction), as
        // ngspice's `cd`.
        let cd = self.eval(v).i[D];
        let cox = if m.cox > 0.0 { m.cox } else { EPS_OX / 1e-7 };
        vec![
            NoiseSource {
                name: "id",
                a: D,
                b: S,
                white: 4.0 * BOLTZ * self.temp * 2.0 / 3.0 * gm,
                flicker: 0.0,
                ef: 1.0,
            },
            NoiseSource::flicker(D, S, m.kf, m.af, cd, self.flicker_area() * cox * cox),
        ]
    }

    pub fn limit(
        &self,
        new: [f64; MAX_TERMINALS],
        old: Option<[f64; MAX_TERMINALS]>,
        evaluated: Option<[f64; MAX_TERMINALS]>,
    ) -> ([f64; MAX_TERMINALS], bool) {
        let p = self.model.polarity;
        let internal =
            |v: [f64; MAX_TERMINALS]| (p * (v[G] - v[S]), p * (v[D] - v[S]), p * (v[BK] - v[S]));
        let (mut vgs, mut vds, mut vbs) = internal(new);
        let mut limited = false;
        match old {
            None => {
                if vgs == 0.0 && vds == 0.0 && vbs == 0.0 {
                    vbs = -1.0;
                    vgs = self.vto_internal();
                    limited = true;
                }
            }
            Some(o) => {
                let (gs_o, ds_o, bs_o) = internal(o);
                // ngspice uses the turn-on voltage of the last evaluation.
                let von = {
                    let (gs, ds, bs) = internal(evaluated.unwrap_or(o));
                    let c = Dual::<3>::cst;
                    if ds >= 0.0 {
                        self.drain(c(gs), c(ds), c(bs)).1
                    } else {
                        self.drain(c(gs - ds), c(-ds), c(bs - ds)).1
                    }
                };
                if ds_o >= 0.0 {
                    let vgd = vgs - vds;
                    vgs = fetlim(vgs, gs_o, von);
                    vds = limvds(vgs - vgd, ds_o);
                } else {
                    let vgd = fetlim(vgs - vds, gs_o - ds_o, von);
                    vds = -limvds(-(vgs - vgd), -ds_o);
                    vgs = vgd + vds;
                }
                // Limit the junction that is forward biased in this mode
                // (SPICE's MOS1load): bulk-source in forward mode,
                // bulk-drain in reverse mode.
                // The bulk-drain voltage is the one before `limvds`.
                let vbd = internal(new).2 - internal(new).1;
                let (is_d, is_s) = self.sat_currents();
                let l = if vds >= 0.0 {
                    let (vb, l) = pnjlim(vbs, bs_o, self.vt, vcrit(self.vt, is_s));
                    vbs = vb;
                    l
                } else {
                    let (vbd, l) = pnjlim(vbd, bs_o - ds_o, self.vt, vcrit(self.vt, is_d));
                    vbs = vbd + vds;
                    l
                };
                let (n_gs, n_ds, n_bs) = internal(new);
                let moved = |a: f64, b: f64| (a - b).abs() > 1e-12 * (1.0 + a.abs());
                // As in ngspice, only the junction limit (pnjlim) counts
                // against convergence; fetlim and limvds just move the
                // linearisation point.
                limited = l;
                if !(l || moved(vgs, n_gs) || moved(vds, n_ds) || moved(vbs, n_bs)) {
                    return (new, false);
                }
            }
        }
        // Relative to the source: only differences matter, and a stray
        // iterate of 1e7 V would swallow their digits.
        let mut out = [0.0; MAX_TERMINALS];
        out[G] = p * vgs;
        out[D] = p * vds;
        out[BK] = p * vbs;
        (out, limited)
    }
}

/// ngspice 42's `DEVfetlim`: limit gate voltage steps around threshold.
pub(crate) fn fetlim(mut vnew: f64, vold: f64, vto: f64) -> f64 {
    let vtsthi = (2.0 * (vold - vto)).abs() + 2.0;
    let vtstlo = (vold - vto).abs() + 1.0;
    let vtox = vto + 3.5;
    let delv = vnew - vold;
    if vold >= vto {
        if vold >= vtox {
            if delv <= 0.0 {
                if vnew >= vtox {
                    if -delv > vtstlo {
                        vnew = vold - vtstlo;
                    }
                } else {
                    vnew = vnew.max(vto + 2.0);
                }
            } else if delv >= vtsthi {
                vnew = vold + vtsthi;
            }
        } else if delv <= 0.0 {
            vnew = vnew.max(vto - 0.5);
        } else {
            vnew = vnew.min(vto + 4.0);
        }
    } else if delv <= 0.0 {
        if -delv > vtsthi {
            vnew = vold - vtsthi;
        }
    } else {
        let vtemp = vto + 0.5;
        if vnew <= vtemp {
            if delv > vtstlo {
                vnew = vold + vtstlo;
            }
        } else {
            vnew = vtemp;
        }
    }
    vnew
}

/// SPICE `DEVlimvds`: limit drain-source voltage steps.
pub(crate) fn limvds(mut vnew: f64, vold: f64) -> f64 {
    if vold >= 3.5 {
        if vnew > vold {
            vnew = vnew.min(3.0 * vold + 2.0);
        } else if vnew < 3.5 {
            vnew = vnew.max(2.0);
        }
    } else if vnew > vold {
        vnew = vnew.min(4.0);
    } else {
        vnew = vnew.max(-0.5);
    }
    vnew
}

#[cfg(test)]
mod tests {
    use super::*;

    fn nmos(params: &[(&str, f64)]) -> Mosfet {
        let card = ModelCard {
            name: "m".into(),
            kind: ModelType::Nmos,
            params: params.iter().map(|&(k, v)| (k.to_string(), v)).collect(),
        };
        Mosfet::new(
            MosModel::from_card(&card, &mut Vec::new()),
            10e-6,
            1e-6,
            0.0,
            0.0,
            0.0,
            0.0,
        )
    }

    #[test]
    fn square_law() {
        let m = nmos(&[("vto", 1.0), ("kp", 100e-6), ("lambda", 0.02)]);
        // Saturation: vgs = 2, vds = 3.
        let e = m.eval(&[3.0, 2.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]);
        let beta = 100e-6 * 10.0;
        let id = 0.5 * beta * 1.0 * (1.0 + 0.02 * 3.0);
        assert!((e.i[D] - id).abs() < 1e-11, "{} {}", e.i[D], id);
        assert!((e.g[D][G] - beta * (1.0 + 0.06)).abs() < 1e-12);
        // Linear: vds = 0.5.
        let e = m.eval(&[0.5, 2.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]);
        let id = beta * 0.5 * (1.0 - 0.25) * (1.0 + 0.01);
        assert!((e.i[D] - id).abs() < 1e-11);
        // Reversed drain and source: same current, opposite direction.
        let r = m.eval(&[0.0, 2.0, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0]);
        assert!((r.i[S] - id).abs() < 1e-11, "{} {}", r.i[S], id);
        // Kirchhoff.
        assert!(r.i.iter().sum::<f64>().abs() < 1e-18);
    }

    #[test]
    fn pmos_mirrors_nmos() {
        let n = nmos(&[
            ("vto", 0.7),
            ("kp", 50e-6),
            ("gamma", 0.4),
            ("tox", 20e-9),
            ("cgso", 1e-10),
            ("cbd", 1e-14),
        ]);
        let mut p = n.clone();
        p.model.polarity = -1.0;
        p.model.vto = -0.7;
        let vn = [1.5, 2.0, 0.2, -0.5, 0.0, 0.0, 0.0, 0.0];
        let vp = vn.map(|x| -x);
        let (en, ep) = (n.eval(&vn), p.eval(&vp));
        for t in 0..4 {
            assert!((en.i[t] + ep.i[t]).abs() < 1e-15);
            for u in 0..4 {
                assert!((en.g[t][u] - ep.g[t][u]).abs() < 1e-12);
                assert!((en.c[t][u] - ep.c[t][u]).abs() < 1e-24);
                assert!((en.meyer[t][u] - ep.meyer[t][u]).abs() < 1e-24);
            }
        }
    }
}
