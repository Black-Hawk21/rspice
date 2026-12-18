//! `.sens`: DC and AC sensitivity of one output to the circuit's element
//! values, by ngspice's method (`cktsens.c`, Berkeley SPICE3 / ngspice,
//! BSD licence): at the operating point `E` (or the AC solution at each
//! frequency), each parameter `p` is perturbed by `1e-6 p` (or `1e-6` when
//! it is zero), the change of the linearised system is loaded as `dY` and
//! `dI`, and `dE = Y^-1 (dI - dY E)` gives `d(output)/dp`. The operating
//! point is not re-solved, as in ngspice.
//!
//! Parameters, named as ngspice names them: every resistor's resistance
//! (`r1`) and every independent source's DC value (`v1`, `i1`); in `.ac`
//! also every capacitance (`c1`), inductance (`l1`) and the sources' `AC`
//! magnitudes (`v1_acmag`); and for semiconductor devices their nonzero
//! model parameters (`q1:bf`, `d1:is`, ..., the series resistances
//! included) and area or geometry (`d1_area`, `m1_w`), rebuilt from the
//! card with the parameter perturbed. Not listed, unlike in ngspice:
//! model selectors (`XPART`), safe-operating-area limits and binning
//! ranges, and the self-heating parameters rspice does not model.

use super::dc::time_scale;
use super::mna::Layout;
use super::tran::operating_point;
use super::{AcResult, SimError, Waveforms};
use crate::circuit::{AcPhasor, Circuit, ElementKind, OutputVar, SensSpec, Waveform};
use crate::complex::Complex;
use crate::devices::bsim3::Bsim3Model;
use crate::devices::mosfet::MosModel;
use crate::devices::temp::{CELSIUS0, REFTEMP};
use crate::devices::vbic::VbicModel;
use crate::devices::vdmos::VdmosModel;
use crate::devices::{terminal_voltages, DeviceKind, DeviceSource, ModelCard, ModelType};
use crate::linalg::{CMatrix, Lu};
use crate::netlist;
use std::f64::consts::PI;

/// A perturbable parameter.
#[derive(Clone, PartialEq)]
enum Param {
    /// An element's value.
    Value(usize),
    /// A source's AC magnitude.
    AcMag(usize),
    /// A device model parameter (`card` key) or instance parameter
    /// (`area`, `areab`, `areac`, `l`, `w`) of device `dev`.
    Model {
        dev: usize,
        key: String,
    },
    Inst {
        dev: usize,
        key: String,
    },
}

/// Model parameters `.sens` reports per device letter, with ngspice's
/// defaults (a parameter whose value is zero is not reported, as in
/// ngspice); `None` keys are the series resistances.
fn model_params(letter: u8) -> &'static [(&'static str, f64)] {
    match letter {
        b'd' => &[
            ("is", 1e-14),
            ("n", 1.0),
            ("rs", 0.0),
            ("tt", 0.0),
            ("cjo", 0.0),
            ("vj", 1.0),
            ("m", 0.5),
            ("eg", 1.11),
            ("xti", 3.0),
            ("fc", 0.5),
            ("bv", 0.0),
            ("ibv", 1e-3),
            ("kf", 0.0),
            ("af", 1.0),
        ],
        b'q' => &[
            ("is", 1e-16),
            ("bf", 100.0),
            ("nf", 1.0),
            ("vaf", 0.0),
            ("ikf", 0.0),
            ("ise", 0.0),
            ("ne", 1.5),
            ("br", 1.0),
            ("nr", 1.0),
            ("var", 0.0),
            ("ikr", 0.0),
            ("isc", 0.0),
            ("nc", 2.0),
            ("rb", 0.0),
            ("irb", 0.0),
            ("rbm", 0.0),
            ("re", 0.0),
            ("rc", 0.0),
            ("cje", 0.0),
            ("vje", 0.75),
            ("mje", 0.33),
            ("tf", 0.0),
            ("xtf", 0.0),
            ("vtf", 0.0),
            ("itf", 0.0),
            ("ptf", 0.0),
            ("cjc", 0.0),
            ("vjc", 0.75),
            ("mjc", 0.33),
            ("xcjc", 1.0),
            ("tr", 0.0),
            ("cjs", 0.0),
            ("vjs", 0.75),
            ("mjs", 0.0),
            ("xtb", 0.0),
            ("eg", 1.11),
            ("xti", 3.0),
            ("fc", 0.5),
            ("iss", 0.0),
            ("ns", 1.0),
        ],
        b'j' => &[
            ("vt0", -2.0),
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
        ],
        b'm' => &[
            ("vto", 0.0),
            ("kp", 2e-5),
            ("gamma", 0.0),
            ("phi", 0.6),
            ("lambda", 0.0),
            ("rd", 0.0),
            ("rs", 0.0),
            ("cbd", 0.0),
            ("cbs", 0.0),
            ("is", 1e-14),
            ("pb", 0.8),
            ("cgso", 0.0),
            ("cgdo", 0.0),
            ("cgbo", 0.0),
            ("cj", 0.0),
            ("mj", 0.5),
            ("cjsw", 0.0),
            ("js", 0.0),
            ("tox", 0.0),
            ("ld", 0.0),
            // ngspice only knows U0 when given (its default is set later).
            ("u0", 0.0),
            ("fc", 0.5),
            ("nsub", 0.0),
            ("nss", 0.0),
        ],
        _ => &[],
    }
}

/// MOSFET level of a card (1 if not given).
fn mos_level(card: &ModelCard) -> u8 {
    card.params
        .iter()
        .rev()
        .find(|(k, _)| k == "level")
        .map_or(1, |(_, v)| *v as u8)
}

/// Whether [`model_table`] lists a device's actual parameter values (VDMOS,
/// VBIC and BSIM3), not the values parameters have when not given.
fn table_has_values(src: &DeviceSource) -> bool {
    src.bsim3 || src.card.is_vbic() || src.card.kind == ModelType::Vdmos
}

/// The model parameters ngspice lists for a device with their values when
/// not given (for VDMOS, VBIC and BSIM3, with the values the model uses).
/// MOSFET levels 2, 3, 6 and 9 take the values ngspice derives from the
/// process (KP from U0 and TOX, ...). `tnom` is the circuit's nominal
/// temperature (K).
fn model_table(src: &DeviceSource, tnom: f64) -> Vec<(String, f64)> {
    let mut w = Vec::new();
    let own = |t: Vec<(&str, f64)>| t.into_iter().map(|(k, v)| (k.to_string(), v)).collect();
    if src.bsim3 {
        let Ok(m) = Bsim3Model::from_card(&src.card, &mut w) else {
            return Vec::new();
        };
        let celsius = |v: f64| if v.is_nan() { tnom } else { v } - CELSIUS0;
        return m
            .values()
            .map(|(k, v)| (k.to_string(), if k == "tnom" { celsius(v) } else { v }))
            .collect();
    }
    if src.card.is_vbic() {
        return own(VbicModel::from_card(&src.card, &mut w).values().collect());
    }
    if src.card.kind == ModelType::Vdmos {
        let m = VdmosModel::from_card(&src.card, &mut w);
        let mut t = m.values();
        t.retain(|(k, _)| *k != "tnom");
        t.push(("tnom", m.tnom.unwrap_or(tnom) - CELSIUS0));
        return own(t);
    }
    let level = if src.letter == b'm' {
        mos_level(&src.card)
    } else {
        1
    };
    let keys: &[&'static str] = match level {
        2 => &[
            "vto", "kp", "gamma", "phi", "lambda", "rd", "rs", "cbd", "cbs", "is", "pb", "cgso",
            "cgdo", "cgbo", "rsh", "cj", "mj", "cjsw", "mjsw", "js", "tox", "ld", "u0", "fc",
            "nsub", "nss", "delta", "uexp", "ucrit", "vmax", "xj", "neff", "nfs", "kf", "af",
        ],
        3 | 9 => &[
            "vto", "kp", "gamma", "phi", "rd", "rs", "cbd", "cbs", "is", "pb", "cgso", "cgdo",
            "cgbo", "rsh", "cj", "mj", "cjsw", "mjsw", "js", "tox", "ld", "xl", "wd", "xw",
            "delvto", "u0", "fc", "nsub", "nss", "vmax", "xj", "nfs", "eta", "delta", "theta",
            "kappa", "kf", "af",
        ],
        6 => &[
            "vto", "kv", "nv", "kc", "nc", "nvth", "ps", "gamma", "gamma1", "sigma", "phi",
            "lambda0", "lambda1", "rd", "rs", "cbd", "cbs", "is", "pb", "cgso", "cgdo", "cgbo",
            "rsh", "cj", "mj", "cjsw", "mjsw", "js", "ld", "tox", "u0", "fc", "nsub", "nss",
        ],
        _ => return own(model_params(src.letter).to_vec()),
    };
    let m = MosModel::from_card(&src.card, &mut w);
    let m = m.with_process(m.tnom.unwrap_or(REFTEMP));
    keys.iter()
        .map(|&k| {
            let v = match k {
                "vto" => m.vto,
                "kp" => m.kp,
                "gamma" => m.gamma,
                "phi" => m.phi,
                "lambda" | "lambda0" => m.lambda,
                "rd" => m.rd,
                "rs" => m.rs,
                "cbd" => m.cbd.unwrap_or(0.0),
                "cbs" => m.cbs.unwrap_or(0.0),
                "is" => m.is,
                "pb" => m.pb,
                "cgso" => m.cgso,
                "cgdo" => m.cgdo,
                "cgbo" => m.cgbo,
                "rsh" => m.rsh,
                "cj" => m.cj,
                "mj" => m.mj,
                "cjsw" => m.cjsw,
                "mjsw" => m.mjsw,
                "js" => m.js,
                "tox" => {
                    card_value(&src.card, "tox").unwrap_or(if m.cox > 0.0 { 1e-7 } else { 0.0 })
                }
                "ld" => m.ld,
                "u0" => m.u0,
                "fc" => m.fc,
                "nsub" => m.nsub.unwrap_or(0.0),
                "nss" => m.nss,
                "delta" => m.delta,
                "uexp" => m.uexp,
                "ucrit" => m.ucrit,
                "vmax" => m.vmax,
                "xj" => m.xj,
                "neff" => m.neff,
                "nfs" => m.nfs,
                "xl" => m.xl,
                "wd" => m.wd,
                "xw" => m.xw,
                "delvto" => m.delvt0,
                "eta" => m.eta,
                "theta" => m.theta,
                "kappa" => m.kappa,
                "kv" => m.kv,
                "nv" => m.nv,
                "kc" => m.kc,
                "nc" => m.nc,
                "nvth" => 0.5,
                "gamma1" => m.gamma1,
                "sigma" => m.sigma,
                "lambda1" => m.lambda1,
                "kf" => m.kf,
                "af" => m.af,
                _ => 0.0,
            };
            (k.to_string(), v)
        })
        .collect()
}

/// The other names a card can give parameter `key` by.
fn aliases(key: &str) -> &'static [&'static str] {
    match key {
        "vto" | "vt0" => &["vto", "vt0", "vth0"],
        "vth0" => &["vtho"],
        "tcvth" => &["vtotc"],
        "mu" => &["bex"],
        "u0" => &["u0", "uo"],
        "vaf" => &["vaf", "va"],
        "var" => &["var", "vb"],
        "ikf" => &["ikf", "ik"],
        "vje" => &["vje", "pe"],
        "mje" => &["mje", "me"],
        "vjc" => &["vjc", "pc"],
        "mjc" => &["mjc", "mc"],
        "cjs" => &["cjs", "csub", "ccs"],
        "vjs" => &["vjs", "pjs", "ps"],
        "mjs" => &["mjs", "ms"],
        "cjo" => &["cjo", "cj0", "cj"],
        _ => &[],
    }
}

/// Card value of `key` (or an alias), if given.
fn card_value(card: &ModelCard, key: &str) -> Option<f64> {
    card.params
        .iter()
        .rev()
        .find(|(k, _)| k == key || aliases(key).contains(&k.as_str()))
        .map(|(_, v)| *v)
}

fn params(c: &Circuit, ac: bool) -> Vec<(String, Param)> {
    let mut out = Vec::new();
    for (k, e) in c.elements.iter().enumerate() {
        if e.name.contains('#') {
            continue;
        }
        match &e.kind {
            ElementKind::Resistor { .. } => out.push((e.name.clone(), Param::Value(k))),
            ElementKind::Capacitor { .. } | ElementKind::Inductor { .. } if ac => {
                out.push((e.name.clone(), Param::Value(k)))
            }
            ElementKind::VoltageSource { .. } | ElementKind::CurrentSource { .. } => {
                out.push((e.name.clone(), Param::Value(k)));
                if ac {
                    out.push((format!("{}_acmag", e.name), Param::AcMag(k)));
                }
            }
            _ => {}
        }
    }
    for (dev, d) in c.devices.iter().enumerate() {
        let Some(src) = &d.source else { continue };
        // Parameters ngspice marks as AC-only (`IOPA`): not listed at DC.
        let ac_only: &[&str] = match src.letter {
            _ if src.bsim3 || src.card.is_vbic() => &[],
            _ if src.card.kind == ModelType::Vdmos => &["cjo", "cgdmin", "cgdmax", "a", "cgs"],
            b'q' => &[
                "cje", "vje", "mje", "tf", "xtf", "vtf", "itf", "ptf", "cjc", "vjc", "mjc", "xcjc",
                "tr", "cjs", "vjs", "mjs",
            ],
            b'd' => &["tt", "cjo"],
            b'j' => &["cgs", "cgd"],
            // Level 2 has CBD and CBS as ordinary parameters.
            _ if mos_level(&src.card) == 2 => &["cgso", "cgdo", "cgbo", "cj", "cjsw"],
            _ => &["cbd", "cbs", "cgso", "cgdo", "cgbo", "cj", "cjsw"],
        };
        for (key, default) in model_table(src, c.options.tnom) {
            if !ac && ac_only.contains(&key.as_str()) {
                continue;
            }
            let v = if table_has_values(src) {
                default
            } else {
                card_value(&src.card, &key).unwrap_or(match (src.letter, key.as_str()) {
                    // RBM defaults to RB.
                    (b'q', "rbm") => card_value(&src.card, "rb").unwrap_or(0.0),
                    _ => default,
                })
            };
            if v.abs() >= 1e-30 {
                out.push((format!("{}:{}", d.name, key), Param::Model { dev, key }));
            }
        }
        let inst: &[&str] = match src.letter {
            _ if src.bsim3 => &[
                "l", "w", "ad", "as", "pd", "ps", "nrd", "nrs", "m", "delvto", "mulu0",
            ],
            _ if src.card.is_vbic() => &["area", "m"],
            _ if src.card.kind == ModelType::Vdmos => &["m"],
            b'd' | b'j' => &["area"],
            b'q' => &["area", "areab", "areac"],
            _ if mos_level(&src.card) == 1 => &["l", "w"],
            _ => &["l", "w", "m"],
        };
        for &key in inst {
            if src.bsim3 && bsim3_instance(&d.nominal, key) == 0.0 {
                continue;
            }
            out.push((
                format!("{}_{}", d.name, key),
                Param::Inst {
                    dev,
                    key: key.to_string(),
                },
            ));
        }
    }
    out.sort_by(|a, b| a.0.cmp(&b.0));
    out
}

/// Value of a BSIM3 instance parameter.
fn bsim3_instance(kind: &DeviceKind, key: &str) -> f64 {
    let DeviceKind::Bsim3(m) = kind else {
        return 0.0;
    };
    let i = &m.inst;
    match key {
        "l" => i.l,
        "w" => i.w,
        "ad" => i.ad,
        "as" => i.as_,
        "pd" => i.pd,
        "ps" => i.ps,
        "nrd" => i.nrd,
        "nrs" => i.nrs,
        "m" => i.m,
        "delvto" => i.delvto,
        "mulu0" => i.mulu0,
        _ => 0.0,
    }
}

/// The parameter's value in `c`.
fn get(c: &Circuit, p: &Param) -> f64 {
    match *p {
        Param::Value(k) => match &c.elements[k].kind {
            ElementKind::Resistor { r } => *r,
            ElementKind::Capacitor { c, .. } => *c,
            ElementKind::Inductor { l, .. } => *l,
            ElementKind::VoltageSource { wave, .. } | ElementKind::CurrentSource { wave, .. } => {
                wave.eval(0.0, time_scale(c))
            }
            _ => 0.0,
        },
        Param::AcMag(k) => match &c.elements[k].kind {
            ElementKind::VoltageSource { ac, .. } | ElementKind::CurrentSource { ac, .. } => {
                ac.map_or(0.0, |a| a.mag)
            }
            _ => 0.0,
        },
        Param::Model { dev, ref key } => {
            let src = c.devices[dev]
                .source
                .as_ref()
                .expect("listed with a source");
            let table = || {
                model_table(src, c.options.tnom)
                    .iter()
                    .find(|(k, _)| k == key)
                    .map_or(0.0, |(_, d)| *d)
            };
            if table_has_values(src) {
                return table();
            }
            card_value(&src.card, key).unwrap_or_else(|| {
                if src.letter == b'q' && key == "rbm" {
                    return card_value(&src.card, "rb").unwrap_or(0.0);
                }
                table()
            })
        }
        Param::Inst { dev, ref key } => {
            let src = c.devices[dev]
                .source
                .as_ref()
                .expect("listed with a source");
            match key.as_str() {
                _ if src.bsim3 => bsim3_instance(&c.devices[dev].nominal, key),
                "area" => src.area,
                "areab" | "areac" => src.keys.get(key.as_str()).copied().unwrap_or(src.area),
                "l" => src.keys.get("l").copied().unwrap_or(src.defaults[1]),
                "m" => src.keys.get("m").copied().unwrap_or(1.0),
                _ => src.keys.get("w").copied().unwrap_or(src.defaults[0]),
            }
        }
    }
}

/// The circuit with parameter `p` set to `v`. A device parameter rebuilds
/// the device from its card, together with the parts the parser put around
/// it (series resistors, a VDMOS's body diode, ...).
fn set(c: &mut Circuit, p: &Param, v: f64) {
    match *p {
        Param::Value(k) => match &mut c.elements[k].kind {
            ElementKind::Resistor { r } => *r = v,
            ElementKind::Capacitor { c, .. } => *c = v,
            ElementKind::Inductor { l, .. } => *l = v,
            ElementKind::VoltageSource { wave, .. } | ElementKind::CurrentSource { wave, .. } => {
                *wave = Waveform::Dc(v)
            }
            _ => {}
        },
        Param::AcMag(k) => match &mut c.elements[k].kind {
            ElementKind::VoltageSource { ac, .. } | ElementKind::CurrentSource { ac, .. } => {
                let phase = ac.map_or(0.0, |a| a.phase);
                *ac = Some(AcPhasor { mag: v, phase });
            }
            _ => {}
        },
        Param::Model { dev, ref key } | Param::Inst { dev, ref key } => {
            let d = &c.devices[dev];
            let name = d.name.clone();
            let mut src = (**d.source.as_ref().expect("listed with a source")).clone();
            // A default of BSIM3 is changed in the model, not on the card.
            let bsim3_default = matches!(p, Param::Model { .. })
                && matches!(&d.nominal, DeviceKind::Bsim3(m) if !m.model.is_given(key));
            if matches!(p, Param::Model { .. }) {
                if !bsim3_default {
                    src.card
                        .params
                        .retain(|(k, _)| k != key && !aliases(key).contains(&k.as_str()));
                    src.card.params.push((key.clone(), v));
                }
            } else if key == "area" {
                // ngspice fixes AREAB and AREAC (default AREA) at setup, so
                // perturbing AREA leaves them.
                if src.letter == b'q' {
                    let area = src.area;
                    src.keys.entry("areab".into()).or_insert(area);
                    src.keys.entry("areac".into()).or_insert(area);
                }
                src.area = v;
            } else {
                src.keys.insert(key.clone(), v);
            }
            let Ok(mut kind) = netlist::build_device_kind(&src, &name, &mut Vec::new()) else {
                return;
            };
            if let (DeviceKind::Bsim3(m), true) = (&mut kind, bsim3_default) {
                let v = if key == "tnom" { v + CELSIUS0 } else { v };
                m.model.set_default(key, v);
            }
            // The parts around the device, as the parser makes them from
            // the new parameters, in a circuit of their own.
            let mut parts = Circuit {
                options: c.options,
                ..Circuit::default()
            };
            let placement = netlist::Placement {
                temp: d.temp,
                dtemp: d.dtemp,
                off: d.off,
            };
            let mut nodes: Vec<usize> = (0..5).map(|k| parts.node(&format!("n{k}"))).collect();
            let substrate = nodes.pop().expect("five nodes");
            if netlist::expand_device(&mut parts, &name, &src, &kind, nodes, substrate, &placement)
                .is_err()
                || parts.set_temperature(c.options.temp).is_err()
            {
                return;
            }
            for e in parts.elements {
                if let Some(k) = c.element_index(&e.name) {
                    c.elements[k].kind = e.kind;
                }
            }
            for part in parts.devices {
                if let Some(d) = c.devices.iter_mut().find(|d| d.name == part.name) {
                    d.kind = part.kind;
                    d.nominal = part.nominal;
                }
            }
            let (temp, tnom) = (c.options.temp, c.options.tnom);
            let d = &mut c.devices[dev];
            d.nominal = kind;
            d.kind = d.nominal.clone();
            d.source = Some(Box::new(src));
            d.set_gmin(d.gmin);
            let _ = d.set_temperature(temp, tnom);
        }
    }
}
/// `m x` for a complex matrix.
fn mul(m: &CMatrix, x: &[Complex]) -> Vec<Complex> {
    let mut y = vec![Complex::ZERO; x.len()];
    for (r, k, v) in m.entries() {
        y[r] += v * x[k];
    }
    y
}

/// The output's value in solution `x`.
fn output(c: &Circuit, layout: &Layout, out: &OutputVar, x: &[Complex]) -> Complex {
    let node = |n: &str| -> Complex {
        let id = c.node_index[n];
        Layout::row(id).map_or(Complex::ZERO, |r| x[r])
    };
    match out {
        OutputVar::Voltage { pos, neg } => {
            let v = node(pos);
            match neg {
                Some(n) => v - node(n),
                None => v,
            }
        }
        OutputVar::Current { source } => {
            let k = c.element_index(source).expect("checked by the parser");
            x[layout.branch[k].expect("a voltage source has a branch")]
        }
    }
}

/// The DC residual `Y x - b + i_devices(x)` of the circuit at `x`
/// (behavioural sources and switches left out: no parameter here changes
/// them).
fn residual(c: &Circuit, layout: &Layout, x: &[f64]) -> Vec<f64> {
    let m = layout.matrix(c, None);
    let b = layout.rhs(c, 0.0, time_scale(c), None, &[]);
    let mut r: Vec<f64> = b.iter().map(|v| -v).collect();
    for (row, col, v) in m.entries() {
        r[row] += v * x[col];
    }
    for d in &c.devices {
        let e = d.eval(&terminal_voltages(d, x));
        for (t, &n) in d.nodes.iter().enumerate() {
            if let Some(row) = Layout::row(n) {
                r[row] += e.i[t];
            }
        }
    }
    r
}

/// Sensitivities of the output at one point: `y` is the system at the
/// solution `e` (complex; at DC `omega = 0`, `op` real), `b` its
/// right-hand side.
#[allow(clippy::too_many_arguments)]
fn point(
    c: &Circuit,
    layout: &Layout,
    spec: &SensSpec,
    params: &[(String, Param)],
    op: &[f64],
    omega: f64,
    dc: bool,
    lu: &Lu<Complex>,
    y: &CMatrix,
    b: &[Complex],
    e: &[Complex],
) -> Vec<Complex> {
    let ye = mul(y, e);
    let r0 = if dc {
        residual(c, layout, op)
    } else {
        Vec::new()
    };
    params
        .iter()
        .map(|(_, p)| {
            let v0 = get(c, p);
            // The residual change -(F(p + dv) - F(p - dv0)) / (dv + dv0)
            // through the solution: dE = Y^-1 (dI - dY E).
            let perturbed = |dv: f64| {
                let mut cp = c.clone();
                set(&mut cp, p, v0 + dv);
                cp
            };
            let solve = |rhs: Vec<Complex>, width: f64| -> Complex {
                let de = lu.solve(&rhs);
                let d = output(c, layout, &spec.output, &de);
                Complex::new(d.re / width, d.im / width)
            };
            let scale = if v0 != 0.0 { v0.abs() } else { 1.0 };
            let dv = 1e-6 * scale;
            let cp = perturbed(dv);
            let fwd = if dc {
                let r1 = residual(&cp, layout, op);
                solve(
                    r0.iter()
                        .zip(&r1)
                        .map(|(a, b)| Complex::from(a - b))
                        .collect(),
                    dv,
                )
            } else {
                let (y2, b2) = layout.ac_system(&cp, op, omega);
                let y2e = mul(&y2, e);
                solve(
                    (0..e.len())
                        .map(|k| (b2[k] - b[k]) - (y2e[k] - ye[k]))
                        .collect(),
                    dv,
                )
            };
            if !dc || !matches!(p, Param::Model { .. } | Param::Inst { .. }) {
                return fwd;
            }
            // A device parameter whose effect is far below the device's
            // own currents (a bulk junction's IS next to the channel
            // current) is lost to round-off at ngspice's 1e-6 step, which
            // ngspice avoids by loading each part of a device separately:
            // check it against a central difference with a larger step.
            let central = |h: f64| {
                let rp = residual(&perturbed(h), layout, op);
                let rm = residual(&perturbed(-h), layout, op);
                solve(
                    rm.iter()
                        .zip(&rp)
                        .map(|(a, b)| Complex::from(a - b))
                        .collect(),
                    2.0 * h,
                )
            };
            let differs = |c: Complex| (c - fwd).abs() > 1e-2 * c.abs();
            let wide = central(1e-3 * scale);
            // The larger step can itself be too coarse (1e-3 of a breakdown
            // voltage is about a thermal voltage): then a smaller one comes
            // closer to ngspice's, instead of staying with the larger.
            if differs(wide) && differs(central(1e-4 * scale)) {
                wide
            } else {
                fwd
            }
        })
        .collect()
}

/// DC sensitivities: one row, one column per parameter.
pub fn sens_dc(c: &Circuit) -> Result<Waveforms, SimError> {
    let dc_view = c.dc_view();
    let c: &Circuit = &dc_view;
    let spec = c.sens.as_ref().ok_or(SimError::NoAnalysis)?;
    let (layout, op) = super::ac::small_signal_op(c, ".sens")?;
    let params = params(c, false);
    let (mut y, _) = layout.ac_system(c, &op, 0.0);
    for d in &c.devices {
        let DeviceKind::Vdmos(m) = &d.kind else {
            continue;
        };
        let g = m.quasi_saturation_slope(&terminal_voltages(d, &op));
        for (t, &nt) in d.nodes.iter().enumerate() {
            for (u, &nu) in d.nodes.iter().enumerate() {
                if let (Some(r), Some(k)) = (Layout::row(nt), Layout::row(nu)) {
                    y.add(r, k, Complex::from(g[t][u]));
                }
            }
        }
    }
    let b: Vec<Complex> = layout
        .rhs(c, 0.0, time_scale(c), None, &[])
        .into_iter()
        .map(Complex::from)
        .collect();
    let e: Vec<Complex> = op.iter().map(|&v| Complex::from(v)).collect();
    let lu = Lu::factor(&y).map_err(|err| SimError::SingularDc {
        unknown: layout.unknown_name(c, err.column),
        at: "the operating point of the .sens analysis".into(),
    })?;
    let s = point(c, &layout, spec, &params, &op, 0.0, true, &lu, &y, &b, &e);
    Ok(Waveforms {
        scale: String::new(),
        time: vec![0.0],
        names: params.into_iter().map(|(n, _)| n).collect(),
        data: s.into_iter().map(|z| vec![z.re]).collect(),
    })
}

/// AC sensitivities over the `.sens ... ac` sweep (complex).
pub fn sens_ac(c: &Circuit) -> Result<AcResult, SimError> {
    let dc_view = c.dc_view();
    let c: &Circuit = &dc_view;
    let spec = c.sens.as_ref().ok_or(SimError::NoAnalysis)?;
    let sweep = spec.ac.as_ref().ok_or(SimError::NoAnalysis)?;
    // The operating point, as for `.ac`.
    let (layout, op) = operating_point(c, 0.0, time_scale(c), &[]).map_err(|e| match e {
        SimError::Singular { unknown, .. } => SimError::SingularDc {
            unknown,
            at: "the operating point of the .sens analysis".into(),
        },
        e => e,
    })?;
    let params = params(c, true);
    let freqs = sweep.frequencies();
    let mut data = vec![Vec::with_capacity(freqs.len()); params.len()];
    for &f in &freqs {
        let omega = 2.0 * PI * f;
        let (y, b) = layout.ac_system(c, &op, omega);
        let lu = Lu::factor(&y).map_err(|e| SimError::SingularAc {
            unknown: layout.unknown_name(c, e.column),
            freq: f,
        })?;
        let e = lu.solve(&b);
        let s = point(
            c, &layout, spec, &params, &op, omega, false, &lu, &y, &b, &e,
        );
        for (col, v) in data.iter_mut().zip(s) {
            col.push(v);
        }
    }
    Ok(AcResult {
        freq: freqs,
        names: params.into_iter().map(|(n, _)| n).collect(),
        data,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The output at the operating point of `c`.
    fn solve(c: &Circuit) -> f64 {
        let (layout, op) = crate::analysis::ac::small_signal_op(c, ".sens").unwrap();
        let x: Vec<Complex> = op.iter().map(|&v| Complex::from(v)).collect();
        output(c, &layout, &c.sens.as_ref().unwrap().output, &x).re
    }

    /// Device-parameter sensitivities of every MOSFET level against
    /// central differences of re-solved operating points (ngspice's own
    /// results are not reliable for levels 2, 3, 6 and 9).
    #[test]
    fn mos_parameters_match_finite_differences() {
        let path = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/examples/sens_dc_mos_levels.cir"
        );
        let c = crate::netlist::parse_file(std::path::Path::new(path)).unwrap();
        let c = c.dc_view().into_owned();
        let ours = sens_dc(&c).unwrap();
        let mut checked = 0;
        let mut fails = Vec::new();
        for (name, p) in params(&c, false) {
            if !matches!(p, Param::Model { .. } | Param::Inst { .. }) {
                continue;
            }
            let v0 = get(&c, &p);
            // Steps large enough that the operating points' own tolerance
            // does not show (IS barely moves the solution).
            let rel = if name.ends_with(":is") { 0.5 } else { 1e-2 };
            let h = rel * v0.abs();
            let at = |v: f64| {
                let mut cp: Circuit = c.clone();
                set(&mut cp, &p, v);
                solve(&cp)
            };
            let fd = (at(v0 + h) - at(v0 - h)) / (2.0 * h);
            let col = ours.names.iter().position(|n| *n == name).unwrap();
            let s = ours.data[col][0];
            // Level 3 (and 9) solves with ngspice's inexact hand-written
            // derivatives (gm a few percent low with VMAX), as ngspice does.
            let tol = if name.starts_with("m3") || name.starts_with("m9") {
                3e-2
            } else {
                5e-3
            };
            // Round-off of the solution over the 1e-6 relative step that
            // `sens_dc` takes (m2:rd: 1e-13 V over 1e-5 ohm).
            let noise = 200.0 * f64::EPSILON * solve(&c).abs() / (1e-6 * v0.abs());
            if (s - fd).abs() > tol * fd.abs().max(s.abs()) + noise.max(1e-9) {
                fails.push(format!("{name}: {s:e}, finite difference {fd:e}"));
            }
            checked += 1;
        }
        assert!(checked > 40, "{checked}");
        assert!(fails.is_empty(), "\n{}", fails.join("\n"));
    }

    const TIGHT: &str = ".options reltol=1e-10 abstol=1e-18 vntol=1e-13\n";

    /// `deck` with the parameter called `name` (`m1:kp`, `m1_w`) changed to
    /// `v` in its text: on the `.model` line of the device's model or on the
    /// device's own line, where the last value counts. Independent of
    /// [`set`].
    fn edited(deck: &str, name: &str, v: f64) -> Circuit {
        let (dev, key, on_card) = match name.split_once(':') {
            Some((d, k)) => (d, k, true),
            None => {
                let (d, k) = name.split_once('_').unwrap();
                (d, k, false)
            }
        };
        let is_device = |l: &&str| l.split(' ').next() == Some(dev);
        let device = deck.lines().find(is_device).unwrap();
        let target = deck
            .lines()
            .find(|l| {
                if on_card {
                    l.strip_prefix(".model ").is_some_and(|m| {
                        device.split(' ').any(|w| w == m.split(' ').next().unwrap())
                    })
                } else {
                    *l == device
                }
            })
            .unwrap();
        let changed = match target.strip_suffix(')') {
            Some(t) => format!("{t} {key}={v:e})"),
            None => format!("{target} {key}={v:e}"),
        };
        crate::netlist::parse(&deck.replace(target, &changed)).unwrap()
    }

    /// The DC sensitivities of the semiconductor parameters of `deck`
    /// against central differences of operating points solved for an
    /// edited deck. `min` is how many must be clearly nonzero.
    fn check_dc(deck: &str, min: usize, tol: f64) {
        let deck = deck.replace(".sens", &format!("{TIGHT}.sens"));
        let c = crate::netlist::parse(&deck).unwrap();
        let ours = sens_dc(&c).unwrap();
        let out = solve(&c);
        let mut fails = Vec::new();
        let mut nonzero = 0;
        for (name, p) in params(&c, false) {
            if !matches!(p, Param::Model { .. } | Param::Inst { .. }) {
                continue;
            }
            let v0 = get(&c, &p);
            let h = 1e-4 * v0.abs();
            let at = |v: f64| solve(&edited(&deck, &name, v));
            let fd = (at(v0 + h) - at(v0 - h)) / (2.0 * h);
            let col = ours.names.iter().position(|n| *n == name).unwrap();
            let s = ours.data[col][0];
            // Relative sensitivity, so that it compares across parameters:
            // the change of the output for a 100% change of the parameter.
            let (rs, rfd) = (s * v0, fd * v0);
            if std::env::var("SENS_VERBOSE").is_ok() {
                println!("{name:<14} {v0:>12.4e} {rs:>14.6e} {rfd:>14.6e}");
            }
            nonzero += usize::from(rfd.abs() > 1e-6 * out.abs());
            if (rs - rfd).abs() > tol * rfd.abs().max(rs.abs()) + 1e-8 * out.abs() {
                fails.push(format!("{name}: {rs:e}, finite difference {rfd:e}"));
            }
        }
        assert!(fails.is_empty(), "\n{}", fails.join("\n"));
        assert!(nonzero >= min, "only {nonzero} parameters have an effect");
    }

    #[test]
    fn vdmos_parameters_match_finite_differences() {
        // Quasi saturation, weak inversion, hot: temperature coefficients.
        check_dc(
            "vdmos\nvdd vdd 0 20\nvg g 0 3.3\nrd vdd d 5\nrs s 0 0.1\nm1 d g s mm m=2\n\
             .model mm vdmos(vto=2.5 kp=3 lambda=0.01 theta=0.02 rd=0.4 rs=0.02 rg=3 rq=0.9 \
             vq=20 mtriode=1.2 subshift=0.1 ksubthres=0.15 tksubthres1=1m tksubthres2=1u \
             rds=1k rb=0.01 tcvth=5m trd1=4m trd2=10u trs1=3m trs2=5u trg1=1m)\n\
             .temp 80\n.sens v(d)\n.end\n",
            22,
            1e-3,
        );
        // Fully on, the quasi-saturation resistance dominates and follows
        // the drain voltage.
        check_dc(
            "vdmos on\nvdd vdd 0 20\nvg g 0 10\nrd vdd d 5\nm1 d g 0 mm\n\
             .model mm vdmos(vto=2.5 kp=3 rd=0.2 rq=8 vq=5)\n.sens v(d)\n.end\n",
            6,
            1e-3,
        );
        // Body diode conducting (the p-channel device reversed).
        check_dc(
            "vdmos diode\nvdd vdd 0 2\nvg g 0 0\nrd vdd d 2\nm1 d g 0 mm\n\
             .model mm vdmos(pchan vto=-2 kp=1 is=1e-12 n=1.1 rb=0.05 trb1=2m trb2=3u)\n\
             .temp 60\n.sens v(d)\n.end\n",
            8,
            1e-3,
        );
        // Breakdown.
        check_dc(
            "vdmos breakdown\nvdd vdd 0 40\nvg g 0 0\nrd vdd d 1k\nm1 d g 0 mm\n\
             .model mm vdmos(vth0=3 bv=30 ibv=1m nbv=1.5)\n.sens v(d)\n.end\n",
            3,
            1e-3,
        );
    }

    const VBIC: &str = "is=1e-16 nf=1.01 ibei=1e-18 iben=5e-15 ibci=2e-17 ibcn=5e-15 isp=1e-15 \
         ibeip=1e-17 ibenp=1e-15 rcx=10 rci=60 rbx=10 rbi=40 re=2 rs=20 rbp=40 vef=10 ver=4 \
         ikf=2e-3 ikr=2e-4 ikp=2e-4 cje=1e-13 cjc=2e-14 cjep=1e-13 cjcp=4e-13 tf=1e-11 tr=1e-9 \
         avc1=2 avc2=15 vo=2 gamm=2e-11 wbe=0.9 wsp=0.8 xrcx=1 xrci=1 xrbx=1 xrbi=1 xre=1 \
         xikf=0.5 xvo=1 tnf=1e-4 tavc=1e-3 cbeo=1e-14 cbco=1e-14 qco=1e-12";

    #[test]
    fn vbic_parameters_match_finite_differences() {
        for (kind, sign) in [("npn", ""), ("pnp", "-")] {
            check_dc(
                &format!(
                    "vbic\nvcc vcc 0 {sign}5\nvb b 0 {sign}0.95\nrc vcc c 600\nrb b bb 2k\n\
                     q1 c bb 0 0 qm 2 m=1.5\n.model qm {kind}(level=4 {VBIC})\n.temp 70\n\
                     .sens v(c)\n.end\n"
                ),
                40,
                2e-3,
            );
        }
        // Saturated: the collector resistance and the parasitic PNP.
        check_dc(
            &format!(
                "vbic\nvcc vcc 0 5\nvb b 0 1.2\nrc vcc c 5k\nrb b bb 1k\nq1 c bb 0 0 qm\n\
                 .model qm npn(level=9 {VBIC})\n.sens v(c)\n.end\n"
            ),
            40,
            2e-3,
        );
    }

    const BSIM3: &str =
        "level=49 version=3.3 tox=7.6n vth0=0.52 k1=0.6 k2=0.005 nch=2.4e17 u0=420 \
         lint=2e-8 wint=1e-8 rdsw=600 prwg=0.1 prwb=-0.05 ags=0.2 b0=1e-7 b1=1e-8 a1=0.01 k3b=0.5 \
         dvt0w=0.1 cit=1e-4 cdscb=1e-5 cdscd=1e-5 pdiblcb=-0.01 pvag=0.1 alpha0=1e-7 alpha1=0.1 \
         ngate=1e20 dwg=-5e-9 dwb=3e-9 kt1l=1e-9 prt=10 rsh=5 xl=1e-8 xw=2e-8 ll=1e-15 wl=1e-15 \
         lvth0=0.01 wvth0=-0.01 pvth0=0.002 lu0=-5 wu0=3 pu0=1 lvsat=100 wketa=0.001 letab=0.001 \
         lk1=0.01 wrdsw=10 pa0=0.01 lub=1e-20";

    #[test]
    fn bsim3_parameters_match_finite_differences() {
        // Triode and saturation, hot (temperature coefficients), both types.
        for (kind, sign, vg, rd) in [("nmos", "", "1.3", "15k"), ("pmos", "-", "1.8", "8k")] {
            let card = BSIM3.replace("vth0=0.52", &format!("vth0={sign}0.52"));
            check_dc(
                &format!(
                    "bsim3\nvdd vdd 0 {sign}3.3\nvg g 0 {sign}{vg}\nvb vdd b 0\nrb b bb 1\n\
                     rd vdd d {rd}\nvbb bx 0 {}0.4\nm1 d g 0 bx mm l=0.5u w=5u ad=5p as=5p \
                     pd=12u ps=12u nrd=3 nrs=2 m=2 delvto=0.01 mulu0=0.9\n\
                     .model mm {kind}({card})\n.temp 75\n.sens v(d)\n.end\n",
                    if sign.is_empty() { "-" } else { "" },
                ),
                75,
                3e-3,
            );
        }
        // Weak inversion and a doping-based threshold: K1, K2 and VTH0
        // come from NCH, NSUB, XT and VFB.
        check_dc(
            "bsim3\nvdd vdd 0 2\nvg g 0 0.85\nrd vdd d 2meg\nm1 d g 0 0 mm l=0.4u w=10u\n\
             .model mm nmos(level=8 tox=8n vfb=-0.9 nch=2e17 nsub=5e16 xt=1.5e-7)\n\
             .sens v(d)\n.end\n",
            20,
            3e-3,
        );
        // A forward-biased and a reverse-biased bulk junction.
        check_dc(
            "bsim3\nvdd vdd 0 2\nvb bx 0 0.8\nrb bx b 100k\nrd vdd d 10k\n\
             m1 d 0 0 b mm l=0.5u w=5u ad=5p as=5p pd=12u ps=12u\n\
             .model mm nmos(level=8 tox=8n vth0=0.6 k1=0.5 k2=0 js=1e-3 jsw=1e-9 nj=1.05)\n\
             .temp 50\n.sens v(b)\n.end\n",
            6,
            3e-3,
        );
    }

    /// AC sensitivities to `names` (parameters that do not move the
    /// operating point, which `.sens` holds fixed) against central
    /// differences of the AC response of edited decks.
    fn check_ac(deck: &str, names: &[&str]) {
        let deck = deck.replace(".sens", &format!("{TIGHT}.sens"));
        let c = crate::netlist::parse(&deck).unwrap();
        let ours = sens_ac(&c).unwrap();
        let spec = c.sens.as_ref().unwrap();
        let response = |c: &Circuit| -> Vec<Complex> {
            let (layout, op) = crate::analysis::ac::small_signal_op(c, ".sens").unwrap();
            ours.freq
                .iter()
                .map(|f| {
                    let (m, b) = layout.ac_system(c, &op, 2.0 * PI * f);
                    output(c, &layout, &spec.output, &Lu::factor(&m).unwrap().solve(&b))
                })
                .collect()
        };
        let peak = response(&c).iter().fold(0.0f64, |m, z| m.max(z.abs()));
        let all = params(&c, true);
        for name in names {
            let (_, p) = all.iter().find(|(n, _)| n == name).expect(name);
            let v0 = get(&c, p);
            let h = 1e-3 * v0.abs();
            let (up, down) = (
                response(&edited(&deck, name, v0 + h)),
                response(&edited(&deck, name, v0 - h)),
            );
            let col = ours.names.iter().position(|n| n == name).unwrap();
            let mut largest = 0.0f64;
            for ((s, u), d) in ours.data[col].iter().zip(&up).zip(&down) {
                let (s, fd) = (*s * v0, (*u - *d) * (v0 / (2.0 * h)));
                largest = largest.max(fd.abs());
                assert!(
                    (s - fd).abs() <= 1e-3 * fd.abs() + 1e-7 * peak,
                    "{name}: {s}, finite difference {fd}"
                );
            }
            assert!(largest > 1e-5 * peak, "{name} has no effect ({largest:e})");
        }
    }

    #[test]
    fn ac_parameters_match_finite_differences() {
        check_ac(
            "bjt ptf\nvcc vcc 0 5\nvb in 0 0.75 ac 1\nrb in b 200\nrc vcc c 1k\nq1 c b 0 qn\n\
             .model qn npn(is=1e-16 cje=1p cjc=0.3p tf=50p ptf=40 rb=50 xcjc=0.5)\n\
             .sens v(c) ac dec 2 10meg 10g\n.end\n",
            &["q1:ptf", "q1:tf", "q1:cje", "q1:cjc"],
        );
        check_ac(
            "vdmos\nvdd vdd 0 20\nvg in 0 3.3 ac 1\nrg in g 50\nrd vdd d 5\nm1 d g 0 mm m=2\n\
             .model mm vdmos(vto=2.5 kp=3 rd=0.1 rg=3 cjo=2n m=0.4 vj=0.7 cgs=1n)\n\
             .sens v(d) ac dec 2 10k 100meg\n.end\n",
            &[
                "m1:cgs",
                "m1:cgdmin",
                "m1:cgdmax",
                "m1:a",
                "m1:cjo",
                "m1:m",
                "m1:vj",
                "m1:rg",
            ],
        );
        check_ac(
            &format!(
                "vbic\nvcc vcc 0 5\nvb in 0 0.9 ac 1\nrb in b 100\nrc vcc c 1k\nq1 c b 0 0 qm 2\n\
                 .model qm npn(level=4 {VBIC})\n.sens v(c) ac dec 2 10meg 10g\n.end\n"
            ),
            &[
                "q1:cbeo", "q1:cbco", "q1:cje", "q1:cjc", "q1:cjep", "q1:cjcp", "q1:tf", "q1:qco",
            ],
        );
        check_ac(
            "bsim3\nvdd vdd 0 3.3\nvg in 0 1.3 ac 1\nrg in g 1k\nrd vdd d 15k\n\
             m1 d g 0 0 mm l=0.5u w=20u ad=20p as=20p pd=42u ps=42u\n\
             .model mm nmos(level=49 tox=7.6n vth0=0.52 k1=0.6 k2=0.005 lint=2e-8 cgdl=1e-10 \
             cgsl=1e-10 cgdo=2e-10 cgso=2e-10 cgbo=1e-11)\n\
             .sens v(d) ac dec 2 10meg 10g\n.end\n",
            &[
                "m1:cgdo",
                "m1:cgso",
                "m1:cgdl",
                "m1:cgsl",
                "m1:ckappa",
                "m1:cf",
                "m1:cj",
                "m1:cjsw",
                "m1:mj",
                "m1:pb",
                "m1:clc",
                "m1:cle",
                "m1:dlc",
                "m1:moin",
                "m1:acde",
            ],
        );
    }

    /// Setting a parameter to the value it has must not change the circuit:
    /// no parameter starts to count as given, no part is rebuilt differently.
    #[test]
    fn setting_the_present_value_changes_nothing() {
        let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/examples/");
        let mut decks: Vec<Circuit> = ["sens_dc_bjt", "sens_dc_mos_jfet", "sens_dc_mos_levels"]
            .iter()
            .map(|n| {
                let path = format!("{dir}{n}.cir");
                crate::netlist::parse_file(std::path::Path::new(&path)).unwrap()
            })
            .collect();
        let bias = "vd d 0 2 ac 1\nvg g 0 1\nvb b 0 -0.1\n.temp 60\n.sens i(vd)\n.end\n";
        for device in [
            // Everything left to its default, and a few parameters that turn
            // the defaults of others on and off.
            "m1 d g 0 b mm\n.model mm nmos(level=8)".to_string(),
            "m1 d g 0 b mm\n.model mm pmos(level=8 lint=3e-8 nch=2e23 rsh=3 drout=0.5)".into(),
            "m1 d g 0 b mm ad=1p\n.model mm nmos(level=8 k1=0.5 vfb=-0.9 cjsw=1e-9)".into(),
            "m1 d g 0 b mm\n.model mm nmos(level=8 gamma1=0.6 dlc=2e-8 cgdl=1e-10)".into(),
            format!("m1 d g 0 b mm l=0.5u w=2u m=3\n.model mm nmos({BSIM3})"),
            "m1 d g 0 mm\n.model mm vdmos()".into(),
            "m1 d g 0 mm m=3 temp=50\n.model mm vdmos(vth0=2 bex=-1 vtotc=1m rg=2 rb=1 rs=1 \
             rd=1 rds=1k rq=1 vq=10 bv=50 trs1=1m trb1=1m trg1=1m)"
                .into(),
            "q1 d g 0 b qm\n.model qm npn(level=4)".into(),
            format!("q1 d g 0 b qm 2 m=3 dtemp=5\n.model qm pnp(level=4 {VBIC} dtemp=2)"),
        ] {
            decks.push(crate::netlist::parse(&format!("deck\n{device}\n{bias}")).unwrap());
        }
        for c in decks {
            let c = c.dc_view().into_owned();
            let layout = Layout::new(&c, &[]);
            let x: Vec<f64> = (0..layout.size).map(|k| 0.1 + 0.07 * k as f64).collect();
            let entries = |c: &Circuit| -> Vec<(usize, usize, Complex)> {
                layout.ac_system(c, &x, 1e9).0.entries().collect()
            };
            let (before, r) = (entries(&c), residual(&c, &layout, &x));
            for (name, p) in params(&c, true) {
                let mut cp = c.clone();
                set(&mut cp, &p, get(&c, &p));
                for ((i, j, a), (_, _, b)) in before.iter().zip(entries(&cp)) {
                    assert!(
                        (*a - b).abs() <= 1e-9 * a.abs(),
                        "{}: {name} at ({i}, {j}): {a} became {b}",
                        c.title
                    );
                }
                for (a, b) in r.iter().zip(residual(&cp, &layout, &x)) {
                    assert!((a - b).abs() <= 1e-9 * a.abs(), "{name}: {a} became {b}");
                }
            }
        }
    }

    /// Each kind of device lists its own model and instance parameters.
    #[test]
    fn every_device_lists_its_own_parameters() {
        let names = |device: &str| -> Vec<String> {
            let deck = format!("deck\n{device}\nv1 d 0 1\n.sens i(v1)\n.end\n");
            let c = crate::netlist::parse(&deck).unwrap();
            let all = params(&c, true).into_iter().map(|(n, _)| n);
            all.filter(|n| n.contains("1:") || n.contains("1_"))
                .collect()
        };
        let mos = |level: u8| format!("m1 d d 0 0 mm l=10u w=20u\n.model mm nmos(level={level})");
        let instance = |names: &[String]| -> Vec<String> {
            let it = names
                .iter()
                .filter(|n| n.contains("1_") && *n != "v1_acmag");
            it.cloned().collect()
        };
        for (device, model, inst) in [
            (mos(1), "m1:kp", "m1_l m1_w"),
            (mos(2), "m1:kp", "m1_l m1_m m1_w"),
            (mos(3), "m1:kappa", "m1_l m1_m m1_w"),
            (mos(6), "m1:kc", "m1_l m1_m m1_w"),
            (mos(8), "m1:pclm", "m1_l m1_m m1_mulu0 m1_nrd m1_nrs m1_w"),
            (mos(9), "m1:kappa", "m1_l m1_m m1_w"),
            (mos(49), "m1:pclm", "m1_l m1_m m1_mulu0 m1_nrd m1_nrs m1_w"),
            ("m1 d d 0 mm\n.model mm vdmos()".into(), "m1:cgdmax", "m1_m"),
            (
                "q1 d d 0 qm\n.model qm npn()".into(),
                "q1:bf",
                "q1_area q1_areab q1_areac",
            ),
            (
                "q1 d d 0 qm\n.model qm pnp(level=4)".into(),
                "q1:ibei",
                "q1_area q1_m",
            ),
            (
                "q1 d d 0 qm\n.model qm npn(level=9)".into(),
                "q1:ibei",
                "q1_area q1_m",
            ),
        ] {
            let n = names(&device);
            assert!(n.iter().any(|x| x == model), "{device}: no {model}: {n:?}");
            assert_eq!(instance(&n).join(" "), inst, "{device}");
        }
    }
}
