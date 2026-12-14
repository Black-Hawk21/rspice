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
//! magnitudes (`v1_acmag`); and for diodes, BJTs, JFETs and MOSFETs of
//! levels 1-3 their nonzero model parameters (`q1:bf`, `d1:is`, ..., the
//! series resistances included) and area or geometry (`d1_area`,
//! `m1_w`), rebuilt from the card with the parameter perturbed. BSIM3
//! parameters are not listed (ngspice lists several hundred).

use super::dc::time_scale;
use super::mna::Layout;
use super::tran::operating_point;
use super::{AcResult, SimError, Waveforms};
use crate::circuit::{AcPhasor, Circuit, ElementKind, OutputVar, SensSpec, Waveform};
use crate::complex::Complex;
use crate::linalg::{CMatrix, Lu};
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
fn mos_level(card: &crate::devices::ModelCard) -> u8 {
    card.params
        .iter()
        .rev()
        .find(|(k, _)| k == "level")
        .map_or(1, |(_, v)| *v as u8)
}

/// The model parameters ngspice lists for a device, in its table's order,
/// with their values when not given. MOSFET levels 2, 3, 6 and 9 take the
/// values ngspice derives from the process (KP from U0 and TOX, ...).
fn model_table(src: &crate::devices::DeviceSource) -> Vec<(&'static str, f64)> {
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
        _ => return model_params(src.letter).to_vec(),
    };
    let mut w = Vec::new();
    let m = crate::devices::mosfet::MosModel::from_card(&src.card, &mut w);
    let m = m.with_process(m.tnom.unwrap_or(crate::devices::temp::REFTEMP));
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
            (k, v)
        })
        .collect()
}

/// Card value of `key` (or an alias), if given.
fn card_value(card: &crate::devices::ModelCard, key: &str) -> Option<f64> {
    let aliases: &[&str] = match key {
        "vto" | "vt0" => &["vto", "vt0"],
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
    };
    card.params
        .iter()
        .rev()
        .find(|(k, _)| k == key || aliases.contains(&k.as_str()))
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
        // BSIM3, VBIC and VDMOS parameters are not listed.
        let vbic = src.letter == b'q'
            && src
                .card
                .params
                .iter()
                .any(|(k, v)| k == "level" && (*v == 4.0 || *v == 9.0));
        if src.bsim3 || vbic || src.card.kind == crate::devices::ModelType::Vdmos {
            continue;
        }
        // Parameters ngspice marks as AC-only (`IOPA`): not listed at DC.
        let ac_only: &[&str] = match src.letter {
            b'q' => &[
                "cje", "vje", "mje", "tf", "xtf", "vtf", "itf", "cjc", "vjc", "mjc", "xcjc", "tr",
                "cjs", "vjs", "mjs",
            ],
            b'd' => &["tt", "cjo"],
            b'j' => &["cgs", "cgd"],
            // Level 2 has CBD and CBS as ordinary parameters.
            _ if mos_level(&src.card) == 2 => &["cgso", "cgdo", "cgbo", "cj", "cjsw"],
            _ => &["cbd", "cbs", "cgso", "cgdo", "cgbo", "cj", "cjsw"],
        };
        for (key, default) in model_table(src) {
            if !ac && ac_only.contains(&key) {
                continue;
            }
            let v = card_value(&src.card, key).unwrap_or(match (src.letter, key) {
                // RBM defaults to RB.
                (b'q', "rbm") => card_value(&src.card, "rb").unwrap_or(0.0),
                _ => default,
            });
            if v.abs() >= 1e-30 {
                out.push((
                    format!("{}:{}", d.name, key),
                    Param::Model {
                        dev,
                        key: key.to_string(),
                    },
                ));
            }
        }
        let inst: &[&str] = match src.letter {
            b'd' | b'j' => &["area"],
            b'q' => &["area", "areab", "areac"],
            _ if mos_level(&src.card) == 1 => &["l", "w"],
            _ => &["l", "w", "m"],
        };
        for &key in inst {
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
            card_value(&src.card, key).unwrap_or_else(|| {
                if src.letter == b'q' && key == "rbm" {
                    return card_value(&src.card, "rb").unwrap_or(0.0);
                }
                model_table(src)
                    .iter()
                    .find(|(k, _)| k == key)
                    .map_or(0.0, |(_, d)| *d)
            })
        }
        Param::Inst { dev, ref key } => {
            let src = c.devices[dev]
                .source
                .as_ref()
                .expect("listed with a source");
            match key.as_str() {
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
/// the device from its card, and also updates its series resistors.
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
            let old = get(c, p);
            let d = &mut c.devices[dev];
            let mut src = (**d.source.as_ref().expect("listed with a source")).clone();
            if matches!(p, Param::Model { .. }) {
                src.card.params.retain(|(k, _)| k != key);
                src.card.params.push((key.clone(), v));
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
            let Ok(kind) = crate::netlist::build_device_kind(&src, &d.name, &mut Vec::new()) else {
                return;
            };
            d.nominal = kind;
            d.kind = d.nominal.clone();
            let gmin = d.gmin;
            d.set_gmin(gmin);
            let _ = d.set_temperature(c.options.temp, c.options.tnom);
            let name = d.name.clone();
            // Series resistances proportional to the parameter (RS, RC,
            // RE, RD) or to its inverse (the area).
            let series: &[&str] = match (src.letter, key.as_str()) {
                (b'd', "rs") => &["rs"],
                (b'q', "rc") => &["rc"],
                (b'q', "re") => &["re"],
                (b'm' | b'j', "rd") => &["rd"],
                (b'm' | b'j', "rs") => &["rs"],
                (b'd' | b'j', "area") => &["rs", "rd"],
                (b'q', "area") => &["rc", "re"],
                (b'm', "m") => &["rd", "rs"],
                // RSH sets the series resistors that RD / RS do not.
                (b'm', "rsh") => match (
                    card_value(&src.card, "rd").unwrap_or(0.0) == 0.0,
                    card_value(&src.card, "rs").unwrap_or(0.0) == 0.0,
                ) {
                    (true, true) => &["rd", "rs"],
                    (true, false) => &["rd"],
                    (false, true) => &["rs"],
                    (false, false) => &[],
                },
                _ => &[],
            };
            let factor = if key == "area" || key == "m" {
                old / v
            } else {
                v / old
            };
            for r in series {
                let rname = format!("{}#{}", name, r);
                if let Some(k) = c.element_index(&rname) {
                    if let ElementKind::Resistor { r } = &mut c.elements[k].kind {
                        *r *= factor;
                    }
                }
            }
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
        let e = d.eval(&crate::devices::terminal_voltages(d, x));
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
            let h = 1e-3 * scale;
            let rp = residual(&perturbed(h), layout, op);
            let rm = residual(&perturbed(-h), layout, op);
            let central = solve(
                rm.iter()
                    .zip(&rp)
                    .map(|(a, b)| Complex::from(a - b))
                    .collect(),
                2.0 * h,
            );
            if (central - fwd).abs() > 1e-2 * central.abs() {
                central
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
    let (y, _) = layout.ac_system(c, &op, 0.0);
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
            if (s - fd).abs() > tol * fd.abs().max(s.abs()) + 1e-9 {
                fails.push(format!("{name}: {s:e}, finite difference {fd:e}"));
            }
            checked += 1;
        }
        assert!(checked > 40, "{checked}");
        assert!(fails.is_empty(), "\n{}", fails.join("\n"));
    }
}
