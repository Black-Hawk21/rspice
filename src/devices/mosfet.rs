//! MOSFET levels 1 (Shichman-Hodges) and 3 (semi-empirical short
//! channel), with Meyer gate capacitances:
//! `Mname drain gate source bulk model [L=] [W=] [AD=] [AS=] [PD=] [PS=]
//! [NRD=] [NRS=] [M=]`. Ports of ngspice's `mos1*.c` and `mos3*.c`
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
    /// 1 (Shichman-Hodges) or 3 (semi-empirical).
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
    /// The card with the parameters ngspice derives from the process
    /// (NSUB, TOX, NSS, TPG, DELTA) filled in, for a card measured at
    /// `tnom` (`mos1temp.c` / `mos3temp.c`).
    fn with_process(&self, tnom: f64) -> MosModel {
        let mut m = self.clone();
        if m.cox > 0.0 && m.level == 3 {
            m.narrow = m.delta * 0.5 * std::f64::consts::PI * EPS_SI / m.cox;
        }
        let Some(nsub) = m.nsub.filter(|_| m.cox > 0.0) else {
            return m;
        };
        let vtnom = temp::vt(tnom);
        let egfet1 = temp::egfet(tnom);
        let ni = if m.level == 3 {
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
        if m.level == 3 {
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
                ("cj", 0.0),
                ("mj", 0.5),
                ("cjsw", 0.0),
                ("mjsw", if level == 3 { 0.33 } else { 0.5 }),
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
        // Level 3 always has an oxide (TOX defaults to 100 nm).
        let tox = some(p["tox"]).or((level == 3).then_some(1e-7));
        let cox = tox.map_or(0.0, |tox| EPS_OX / tox);
        let uo = some(p["u0"]).unwrap_or(p["uo"]);
        let kp = some(p["kp"]).unwrap_or(if cox > 0.0 { uo * 1e-4 * cox } else { 2e-5 });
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
            lambda: p["lambda"],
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
            cj: p["cj"],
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

/// `sqrt(phi - vbs)`, continued smoothly for forward bulk bias as SPICE does.
fn sarg<const N: usize>(vbs: Dual<N>, phi: f64) -> Dual<N> {
    if vbs.v <= 0.0 {
        (phi - vbs).sqrt()
    } else {
        let s = phi.sqrt();
        (s - vbs / (2.0 * s)).max(Dual::cst(0.0))
    }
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
/// orientation, from ngspice's `DEVqmeyer` (which returns half values).
fn meyer(vgs: f64, vds: f64, von: f64, vdsat: f64, phi: f64, cox: f64) -> (f64, f64, f64) {
    let vgst = vgs - von;
    let (gs, gd, gb) = if vgst <= -phi {
        (0.0, 0.0, cox / 2.0)
    } else if vgst <= -phi / 2.0 {
        (0.0, 0.0, -vgst * cox / (2.0 * phi))
    } else if vgst <= 0.0 {
        (
            vgst * cox / (1.5 * phi) + cox / 3.0,
            0.0,
            -vgst * cox / (2.0 * phi),
        )
    } else if vdsat <= vds {
        (cox / 3.0, 0.0, 0.0)
    } else {
        let vddif = 2.0 * vdsat - vds;
        let vddif1 = vdsat - vds;
        let vddif2 = vddif * vddif;
        (
            cox * (1.0 - vddif1 * vddif1 / vddif2) / 3.0,
            cox * (1.0 - vdsat * vdsat / vddif2) / 3.0,
            0.0,
        )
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
        let u0t = nom.u0 / (ratio * ratio.sqrt());
        m.phi = temp::potential(nom.phi, t, tnom);
        let (eg, eg1) = (temp::egfet(t), temp::egfet(tnom));
        let ty = nom.polarity;
        let delvt0 = if nom.level == 3 { nom.delvt0 } else { 0.0 };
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
        if m.level == 3 {
            self.l - 2.0 * m.ld + m.xl
        } else {
            self.l - 2.0 * m.ld
        }
    }

    fn weff(&self) -> f64 {
        let m = &self.model;
        if m.level == 3 {
            self.w - 2.0 * m.wd + m.xw
        } else {
            self.w
        }
    }

    /// Effective width and length are positive.
    pub fn geometry_ok(&self) -> bool {
        self.leff() > 0.0 && self.weff() > 0.0
    }

    fn vto_internal(&self) -> f64 {
        self.model.polarity * self.model.vto
    }

    fn von<const N: usize>(&self, vbs: Dual<N>) -> Dual<N> {
        let m = &self.model;
        self.vbi + m.gamma * sarg(vbs, m.phi)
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
        if self.model.level == 3 {
            return self.drain3(vgs, vds, vbs);
        }
        let von = self.von(vbs).v;
        (self.ids(vgs, vds, vbs), von, (vgs.v - von).max(0.0))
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
        for (cap, a, b) in [
            (mult * m.cgso * weff, G, S),
            (mult * m.cgdo * weff, G, D),
            (mult * m.cgbo * leff, G, BK),
        ] {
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
        if m.level == 3 {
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
    ) -> ([f64; MAX_TERMINALS], bool) {
        let m = &self.model;
        let p = m.polarity;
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
                let von = if m.level == 3 {
                    let c = Dual::<3>::cst;
                    if ds_o >= 0.0 {
                        self.drain(c(gs_o), c(ds_o), c(bs_o)).1
                    } else {
                        self.drain(c(gs_o - ds_o), c(-ds_o), c(bs_o - ds_o)).1
                    }
                } else {
                    self.von(Dual::<1>::cst(bs_o)).v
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
                let (is_d, is_s) = self.sat_currents();
                let l = if vds >= 0.0 {
                    let (vb, l) = pnjlim(vbs, bs_o, self.vt, vcrit(self.vt, is_s));
                    vbs = vb;
                    l
                } else {
                    let (vbd, l) = pnjlim(vbs - vds, bs_o - ds_o, self.vt, vcrit(self.vt, is_d));
                    vbs = vbd + vds;
                    l
                };
                let (n_gs, n_ds, n_bs) = internal(new);
                let moved = |a: f64, b: f64| (a - b).abs() > 1e-12 * (1.0 + a.abs());
                limited = l || moved(vgs, n_gs) || moved(vds, n_ds) || moved(vbs, n_bs);
                if !limited {
                    return (new, false);
                }
            }
        }
        let mut out = new;
        out[G] = new[S] + p * vgs;
        out[D] = new[S] + p * vds;
        out[BK] = new[S] + p * vbs;
        (out, limited)
    }
}

/// SPICE `DEVfetlim`: limit gate voltage steps around threshold.
pub(crate) fn fetlim(mut vnew: f64, vold: f64, vto: f64) -> f64 {
    let vtsthi = (2.0 * (vold - vto)).abs() + 2.0;
    let vtstlo = vtsthi / 2.0 + 2.0;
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
        let e = m.eval(&[3.0, 2.0, 0.0, 0.0]);
        let beta = 100e-6 * 10.0;
        let id = 0.5 * beta * 1.0 * (1.0 + 0.02 * 3.0);
        assert!((e.i[D] - id).abs() < 1e-11, "{} {}", e.i[D], id);
        assert!((e.g[D][G] - beta * (1.0 + 0.06)).abs() < 1e-12);
        // Linear: vds = 0.5.
        let e = m.eval(&[0.5, 2.0, 0.0, 0.0]);
        let id = beta * 0.5 * (1.0 - 0.25) * (1.0 + 0.01);
        assert!((e.i[D] - id).abs() < 1e-11);
        // Reversed drain and source: same current, opposite direction.
        let r = m.eval(&[0.0, 2.0, 0.5, 0.0]);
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
        let vn = [1.5, 2.0, 0.2, -0.5];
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
