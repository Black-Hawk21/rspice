//! Parser for a subset of the SPICE3 / ngspice netlist format.
//!
//! Supported:
//! - first line is the title; `*` comment lines; `;` and ` $ ` inline comments;
//!   `+` continuation lines; everything is case-insensitive
//! - elements: `R`, `C` (`IC=`), `L` (`IC=`), `V`, `I` with `DC`, `PULSE`,
//!   `SIN`, `EXP`, `PWL` and `AC [MAG [PHASE]]`, lines `T`, `O` and `U`,
//!   semiconductors, controlled and behavioural sources, switches
//! - directives: `.tran TSTEP TSTOP [TSTART [TMAX]] [UIC]`, `.op`,
//!   `.dc SRC START STOP STEP [SRC2 START2 STOP2 STEP2]`,
//!   `.ac DEC|OCT|LIN N FSTART FSTOP`,
//!   `.noise V(OUT[,REF]) SRC DEC|OCT|LIN N FSTART FSTOP [PTS_PER_SUMMARY]`,
//!   `.tf V(OUT[,REF])|I(VSRC) SRC`, `.four FREQ OV1 [OV2 ...]`,
//!   `.ic V(node)=value ...`, `.end`,
//!   `.options method=trap|gear|euler reltol= abstol= vntol= chgtol= trtol=
//!   itl4= maxord= xmu= interp`
//! - `.control` ... `.endc` blocks, `.print`, `.plot`, `.save`, `.probe`,
//!   `.title`, and `.width` are skipped so ngspice decks run unchanged.

use crate::circuit::{
    AcPhasor, AcSpec, AcVariation, BInput, Circuit, DcSpec, DcSweep, Element, ElementKind,
    FourSpec, Method, NoiseSpec, OutputVar, ResistorTemp, TfSpec, TranSpec, Waveform,
};
use crate::devices::{
    bjt::{Bjt, BjtModel},
    bsim3::{Bsim3, Bsim3Instance, Bsim3Model},
    diode::{Diode, DiodeModel},
    jfet::{Jfet, JfetModel},
    mosfet::{MosModel, Mosfet},
    Device, DeviceKind, ModelCard, ModelType,
};
use crate::units::parse_value;
use std::collections::HashMap;
use std::fmt;

#[derive(Debug, Clone, PartialEq)]
pub struct ParseError {
    pub line: usize,
    pub message: String,
}

impl fmt::Display for ParseError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "line {}: {}", self.line, self.message)
    }
}

impl std::error::Error for ParseError {}

/// A logical netlist line (continuations joined) with its source line number.
struct Line {
    number: usize,
    tokens: Vec<String>,
}

pub fn parse(text: &str) -> Result<Circuit, ParseError> {
    parse_in(text, None)
}

/// Read and parse the netlist file at `path`; `.include` and `.lib` paths
/// are relative to its directory.
pub fn parse_file(path: &std::path::Path) -> Result<Circuit, ParseError> {
    let text = std::fs::read_to_string(path).map_err(|e| ParseError {
        line: 0,
        message: format!("cannot read '{}': {}", path.display(), e),
    })?;
    parse_in(&text, path.parent())
}

/// Parse netlist `text`, resolving `.include` and `.lib` paths relative to
/// `dir` (the current directory if `None`).
pub fn parse_in(text: &str, dir: Option<&std::path::Path>) -> Result<Circuit, ParseError> {
    let mut circuit = Circuit::default();
    let deck = crate::frontend::preprocess(text, dir)?;
    circuit.title = deck.title;
    circuit.warnings.extend(deck.warnings);
    let mut logical: Vec<(usize, String)> = Vec::new();
    let mut meas_lines: Vec<(usize, String)> = Vec::new();
    for l in deck.lines {
        let t = l.text.trim_start().to_ascii_lowercase();
        if matches!(t.split_whitespace().next(), Some(".meas" | ".measure")) {
            meas_lines.push((l.number, t));
        } else {
            logical.push((l.number, l.text));
        }
    }
    // `par('expr')` in a measurement becomes a behavioural source, as in
    // ngspice: `bpa_00 pa_00 0 v=expr`, read as `v(pa_00)`.
    let mut par_count = 0;
    let mut par_lines = Vec::new();
    for (number, text) in &mut meas_lines {
        while let Some(at) = text.find("par({") {
            let open = at + 4;
            let mut depth = 0;
            let mut close = None;
            for (k, ch) in text[open..].char_indices() {
                match ch {
                    '{' => depth += 1,
                    '}' => {
                        depth -= 1;
                        if depth == 0 {
                            close = Some(open + k);
                            break;
                        }
                    }
                    _ => {}
                }
            }
            let close = close.ok_or_else(|| ParseError {
                line: *number,
                message: "unbalanced par(...) in .meas".to_string(),
            })?;
            let end = text[close..]
                .find(')')
                .map(|k| close + k)
                .ok_or_else(|| ParseError {
                    line: *number,
                    message: "unbalanced par(...) in .meas".to_string(),
                })?;
            let expr = &text[open..=close];
            let node = format!("pa_{:02}", par_count);
            par_count += 1;
            par_lines.push((*number, format!("b{} {} 0 v={}", node, node, expr)));
            text.replace_range(at..=end, &format!("v({})", node));
        }
        let spec =
            crate::analysis::meas::parse_line(text, *number).map_err(|message| ParseError {
                line: *number,
                message,
            })?;
        circuit.meas.push(spec);
    }
    let end = logical
        .iter()
        .position(|(_, t)| t.trim().eq_ignore_ascii_case(".end"))
        .unwrap_or(logical.len());
    logical.splice(end..end, par_lines);

    // `.model` cards may come after the devices that use them.
    let lines: Vec<Line> = logical
        .into_iter()
        .map(|(number, text)| Line {
            number,
            tokens: tokenize(&text),
        })
        .collect();
    let mut models: HashMap<String, ModelCard> = HashMap::new();
    let mut in_control = false;
    for line in &lines {
        match line.tokens.first().map(String::as_str) {
            Some(".control") => in_control = true,
            Some(".endc") => in_control = false,
            Some(".end") if !in_control => break,
            Some(".options" | ".option" | ".opt") if !in_control => {
                parse_options(line, &mut circuit)
            }
            Some(".model") if !in_control => {
                let card = parse_model(line)?;
                if models.insert(card.name.clone(), card).is_some() {
                    return Err(err(
                        line,
                        format!("model '{}' is defined twice", line.tokens[1]),
                    ));
                }
            }
            _ => {}
        }
    }

    let mut in_control = false;
    let mut refs: Vec<ElementRefs> = Vec::new();
    let mut dc_line = 0;
    let (mut noise_line, mut tf_line, mut sens_line, mut pz_line) = (0, 0, 0, 0);
    let mut four_lines = Vec::new();
    for line in lines {
        let number = line.number;
        let Some(first) = line.tokens.first() else {
            continue;
        };
        if in_control {
            if first == ".endc" {
                in_control = false;
            }
            continue;
        }
        if first.starts_with('.') {
            match first.as_str() {
                ".end" => break,
                ".control" => in_control = true,
                ".tran" => parse_tran(&line, &mut circuit)?,
                ".dc" => {
                    parse_dc(&line, &mut circuit)?;
                    dc_line = number;
                }
                ".op" => circuit.op = true,
                ".ac" => parse_ac(&line, &mut circuit)?,
                ".noise" => {
                    parse_noise(&line, &mut circuit)?;
                    noise_line = number;
                }
                ".tf" => {
                    parse_tf(&line, &mut circuit)?;
                    tf_line = number;
                }
                ".pz" => {
                    parse_pz(&line, &mut circuit)?;
                    pz_line = number;
                }
                ".disto" => parse_disto(&line, &mut circuit)?,
                ".sens" => {
                    parse_sens(&line, &mut circuit)?;
                    sens_line = number;
                }
                ".four" | ".fourier" => {
                    parse_four(&line, &mut circuit)?;
                    four_lines.push(number);
                }
                ".ic" => parse_ic(&line, &mut circuit)?,
                ".nodeset" => parse_nodeset(&line, &mut circuit)?,
                // Read before the elements, so that DEFL and so on apply.
                ".options" | ".option" | ".opt" => {}
                ".temp" => parse_temp(&line, &mut circuit)?,
                ".print" | ".plot" | ".save" | ".probe" | ".title" | ".width" | ".model" => {}
                other => circuit.warnings.push(format!(
                    "line {}: directive '{}' is not supported and was ignored",
                    number, other
                )),
            }
            continue;
        }
        if matches!(first.as_bytes()[0], b's' | b'w') {
            parse_switch(&line, &models, &mut circuit, &mut refs)?;
        } else if matches!(first.as_bytes()[0], b'd' | b'q' | b'm' | b'j') {
            parse_device(&line, &models, &mut circuit)?;
        } else if first.as_bytes()[0] == b'o' {
            parse_ltra(&line, &models, &mut circuit)?;
        } else if first.as_bytes()[0] == b'u' {
            parse_urc(&line, &models, &mut circuit)?;
        } else {
            parse_element(&line, &mut circuit, &mut refs)?;
        }
    }

    resolve_refs(&mut circuit, &refs)?;
    let gmin = circuit.options.gmin;
    for d in &mut circuit.devices {
        d.set_gmin(gmin);
    }
    let temp = circuit.options.temp;
    circuit
        .set_temperature(temp)
        .map_err(|message| ParseError { line: 0, message })?;
    let mut seen = std::collections::HashSet::new();
    let names = circuit
        .elements
        .iter()
        .map(|e| &e.name)
        .chain(circuit.devices.iter().map(|d| &d.name));
    for name in names {
        if !seen.insert(name.clone()) {
            return Err(ParseError {
                line: 0,
                message: format!("duplicate element name '{}'", name),
            });
        }
    }
    if let Some(dc) = &circuit.dc {
        check_dc(dc, &circuit, dc_line)?;
    }
    if let Some(n) = &circuit.noise {
        let fail = |message: String| ParseError {
            line: noise_line,
            message,
        };
        for node in std::iter::once(&n.output).chain(&n.reference) {
            if !circuit.node_index.contains_key(node.as_str()) && node != "gnd" {
                return Err(fail(format!(".noise output node '{}' not found", node)));
            }
        }
        check_input_source(&circuit, &n.input, ".noise").map_err(fail)?;
        let has_ac =
            circuit
                .element_index(&n.input)
                .is_some_and(|i| match &circuit.elements[i].kind {
                    ElementKind::VoltageSource { ac, .. }
                    | ElementKind::CurrentSource { ac, .. } => ac.is_some(),
                    _ => false,
                });
        if !has_ac {
            return Err(fail(format!(
                ".noise input source '{}' has no AC value",
                n.input
            )));
        }
    }
    if let Some(tf) = &circuit.tf {
        let fail = |message: String| ParseError {
            line: tf_line,
            message,
        };
        check_output(&circuit, &tf.output, ".tf").map_err(fail)?;
        check_input_source(&circuit, &tf.input, ".tf").map_err(fail)?;
    }
    if let Some(p) = &circuit.pz {
        let fail = |message: String| ParseError {
            line: pz_line,
            message,
        };
        for n in [&p.in_pos, &p.in_neg, &p.out_pos, &p.out_neg] {
            if !circuit.node_index.contains_key(n.as_str()) {
                return Err(fail(format!(".pz node '{}' not found", n)));
            }
        }
        if p.in_pos == p.in_neg {
            return Err(fail(".pz input is shorted".into()));
        }
        if p.out_pos == p.out_neg {
            return Err(fail(".pz output is shorted".into()));
        }
        if p.input == crate::circuit::PzInput::Voltage
            && ((p.in_pos == p.out_pos && p.in_neg == p.out_neg)
                || (p.in_pos == p.out_neg && p.in_neg == p.out_pos))
        {
            return Err(fail(".pz transfer function is unity".into()));
        }
    }
    if let Some(s) = &circuit.sens {
        check_output(&circuit, &s.output, ".sens").map_err(|message| ParseError {
            line: sens_line,
            message,
        })?;
    }
    for (spec, &line) in circuit.four.iter().zip(&four_lines) {
        for out in &spec.outputs {
            check_output(&circuit, out, ".four").map_err(|message| ParseError { line, message })?;
        }
    }
    if !circuit.four.is_empty() && circuit.tran.is_none() {
        circuit
            .warnings
            .push(".four needs a .tran analysis and was ignored".to_string());
        circuit.four.clear();
    }
    Ok(circuit)
}

/// Lowercase and split into tokens. Parentheses and commas are separators and
/// `=` becomes its own token, so `PULSE(0 1 1n)` and `IC = 2` tokenize cleanly;
/// a `{...}` behavioural expression stays one token.
fn tokenize(text: &str) -> Vec<String> {
    crate::frontend::split_tokens(&text.to_ascii_lowercase())
}

fn err(line: &Line, message: impl Into<String>) -> ParseError {
    ParseError {
        line: line.number,
        message: message.into(),
    }
}

fn value(line: &Line, tok: Option<&String>, what: &str) -> Result<f64, ParseError> {
    let tok = tok.ok_or_else(|| err(line, format!("missing {}", what)))?;
    parse_value(tok).ok_or_else(|| err(line, format!("invalid {} '{}'", what, tok)))
}

/// `.model NAME TYPE [(] PARAM=VALUE ... [)]`
fn parse_model(line: &Line) -> Result<ModelCard, ParseError> {
    let t = &line.tokens;
    if t.len() < 3 {
        return Err(err(line, ".model expects NAME TYPE(PARAM=VALUE ...)"));
    }
    let kind = ModelType::from_name(&t[2]).ok_or_else(|| {
        err(
            line,
            format!(
                "model type '{}' is not supported (use D, NPN, PNP, NJF, PJF, NMOS, PMOS, VDMOS, SW, CSW, LTRA or URC)",
                t[2]
            ),
        )
    })?;
    let mut params = Vec::new();
    if t[2] == "vdmosp" {
        params.push(("pchan".to_string(), 1.0));
    }
    let mut i = 3;
    while i < t.len() {
        const LTRA_FLAGS: [&str; 12] = [
            "ltra",
            "nocontrol",
            "fullcontrol",
            "halfcontrol",
            "steplimit",
            "nosteplimit",
            "lininterp",
            "quadinterp",
            "mixedinterp",
            "truncnr",
            "truncdontcut",
            "print",
        ];
        if (kind == ModelType::Vdmos && (t[i] == "pchan" || t[i] == "nchan"))
            || (kind == ModelType::Ltra && LTRA_FLAGS.contains(&t[i].as_str()))
        {
            // VDMOS channel-type flags.
            params.push((t[i].clone(), 1.0));
            i += 1;
            continue;
        }
        if kind == ModelType::Vdmos
            && t[i] == "mfg"
            && t.get(i + 1).map(String::as_str) == Some("=")
        {
            // Manufacturer name (text): ignored, as ngspice does.
            i += 3;
            continue;
        }
        if t.get(i + 1).map(String::as_str) != Some("=") {
            return Err(err(
                line,
                format!("model '{}': expected PARAM=VALUE at '{}'", t[1], t[i]),
            ));
        }
        let v = if t[i] == "version" {
            // A version string such as 3.3.0: keep major.minor.
            let s = t.get(i + 2).map(String::as_str).unwrap_or("");
            let mut parts = s.split('.');
            let major = parts.next().unwrap_or("");
            let minor = parts.next().unwrap_or("0");
            format!("{}.{}", major, minor)
                .parse::<f64>()
                .map_err(|_| err(line, format!("model '{}': bad version '{}'", t[1], s)))?
        } else {
            value(line, t.get(i + 2), &format!("value of {}", t[i]))?
        };
        params.push((t[i].clone(), v));
        i += 3;
    }
    if matches!(kind, ModelType::Nmos | ModelType::Pmos) {
        if let Some((_, level)) = params.iter().find(|(k, _)| k == "level") {
            if ![1.0, 2.0, 3.0, 6.0, 8.0, 9.0, 49.0].contains(level) {
                return Err(err(
                    line,
                    format!(
                        "model '{}': MOSFET level {} is not supported (use 1, 2, 3, 6, 9, or 8 / 49 for BSIM3)",
                        t[1], level
                    ),
                ));
            }
        }
    }
    Ok(ModelCard {
        name: t[1].clone(),
        kind,
        params,
    })
}

/// `S N+ N- NC+ NC- MODEL [ON|OFF]` or `W N+ N- VNAME MODEL [ON|OFF]`.
fn parse_switch(
    line: &Line,
    models: &HashMap<String, ModelCard>,
    c: &mut Circuit,
    refs: &mut Vec<ElementRefs>,
) -> Result<(), ParseError> {
    use crate::devices::switch::{SwitchCtrl, SwitchModel};
    let t = &line.tokens;
    let name = t[0].clone();
    let voltage = name.starts_with('s');
    let model_at = if voltage { 5 } else { 4 };
    let usage = if voltage {
        "N+ N- NC+ NC- MODEL [ON|OFF]"
    } else {
        "N+ N- VNAME MODEL [ON|OFF]"
    };
    let Some(model_name) = t.get(model_at) else {
        return Err(err(line, format!("'{}' expects {}", name, usage)));
    };
    let card = models
        .get(model_name)
        .ok_or_else(|| err(line, format!("model '{}' is not defined", model_name)))?;
    let want = if voltage {
        ModelType::Sw
    } else {
        ModelType::Csw
    };
    if card.kind != want {
        return Err(err(
            line,
            format!(
                "'{}' needs a {} model",
                name,
                if voltage { "SW" } else { "CSW" }
            ),
        ));
    }
    let mut on = false;
    for tok in &t[model_at + 1..] {
        match tok.as_str() {
            "on" => on = true,
            "off" => on = false,
            _ => return Err(err(line, format!("unexpected parameter '{}'", tok))),
        }
    }
    let (th, hy) = if voltage { ("vt", "vh") } else { ("it", "ih") };
    let mut model = SwitchModel {
        threshold: 0.0,
        hysteresis: 0.0,
        gon: 1.0,
        goff: c.options.gmin,
    };
    for (k, v) in &card.params {
        match k.as_str() {
            k if k == th => model.threshold = *v,
            k if k == hy => model.hysteresis = *v,
            "ron" => model.gon = 1.0 / v,
            "roff" => model.goff = 1.0 / v,
            other => c.warnings.push(format!(
                "model '{}': parameter '{}' is not supported and was ignored",
                card.name, other
            )),
        }
    }
    let pos = c.node(&t[1]);
    let neg = c.node(&t[2]);
    let ctrl = if voltage {
        SwitchCtrl::Voltage {
            cp: c.node(&t[3]),
            cn: c.node(&t[4]),
        }
    } else {
        refs.push(ElementRefs {
            element: c.elements.len(),
            names: vec![t[3].clone()],
            line: line.number,
        });
        SwitchCtrl::Current(0)
    };
    c.elements.push(Element {
        name,
        pos,
        neg,
        kind: ElementKind::Switch { ctrl, model, on },
    });
    Ok(())
}

/// Diode, BJT or MOSFET instance line.
fn parse_device(
    line: &Line,
    models: &HashMap<String, ModelCard>,
    c: &mut Circuit,
) -> Result<(), ParseError> {
    let t = &line.tokens;
    let name = t[0].clone();
    let letter = name.as_bytes()[0];
    // A MOSFET whose fourth token names a VDMOS model has three nodes.
    let vdmos = letter == b'm'
        && t.get(4)
            .and_then(|n| models.get(n))
            .is_some_and(|m| m.kind == ModelType::Vdmos);
    if letter == b'm' && !vdmos && t.iter().any(|x| x == "thermal") {
        return Err(err(
            line,
            "VDMOS self-heating (THERMAL, with junction and case nodes) is not supported",
        ));
    }
    let (min_nodes, what) = match letter {
        b'd' => (2, "diode"),
        b'q' => (3, "BJT"),
        b'j' => (3, "JFET"),
        _ if vdmos => (3, "VDMOS"),
        _ => (4, "MOSFET"),
    };
    let model_at = match letter {
        // Optional substrate node: it is a node unless it names a model.
        b'q' if t.len() > 5 && !models.contains_key(&t[4]) => 5,
        _ => min_nodes + 1,
    };
    let Some(model_name) = t.get(model_at) else {
        return Err(err(
            line,
            format!(
                "{} '{}' needs {} nodes and a model name",
                what, name, min_nodes
            ),
        ));
    };
    let card = models
        .get(model_name)
        .ok_or_else(|| err(line, format!("model '{}' is not defined", model_name)))?;
    let expected: &[ModelType] = match letter {
        b'd' => &[ModelType::D],
        b'q' => &[ModelType::Npn, ModelType::Pnp],
        b'j' => &[ModelType::Njf, ModelType::Pjf],
        _ if vdmos => &[ModelType::Vdmos],
        _ => &[ModelType::Nmos, ModelType::Pmos],
    };
    if !expected.contains(&card.kind) {
        return Err(err(
            line,
            format!(
                "{} '{}' cannot use model '{}' ({:?})",
                what, name, card.name, card.kind
            ),
        ));
    }
    let nodes: Vec<usize> = t[1..=min_nodes].iter().map(|n| c.node(n)).collect();
    // A BJT's substrate node (ground when not given).
    let substrate = if model_at > min_nodes + 1 {
        c.node(&t[4])
    } else {
        0
    };
    let rest = &t[model_at + 1..];

    // Positional area, then keyword parameters; OFF holds the device's
    // junctions at zero while the operating point is first set up.
    let mut area = 1.0;
    let mut off = false;
    let mut keys: HashMap<String, f64> = HashMap::new();
    let mut i = 0;
    while i < rest.len() {
        let tok = rest[i].as_str();
        if tok == "off" {
            off = true;
            i += 1;
        } else if rest.get(i + 1).map(String::as_str) == Some("=") {
            let v = value(line, rest.get(i + 2), &format!("value of {}", tok))?;
            keys.insert(tok.to_string(), v);
            i += 3;
        } else if i == 0 && letter != b'm' {
            area = value(line, Some(&rest[0]), "area")?;
            i += 1;
        } else {
            return Err(err(line, format!("unexpected parameter '{}'", tok)));
        }
    }
    if let Some(a) = keys.remove("area") {
        area = a;
    }
    let inst_temp = keys.remove("temp");
    let dtemp = keys.remove("dtemp").unwrap_or(0.0);
    let bsim3 = letter == b'm' && card.is_bsim3();
    let allowed: &[&str] = match letter {
        b'm' if bsim3 => &[
            "l", "w", "ad", "as", "pd", "ps", "nrd", "nrs", "m", "delvto", "mulu0",
        ],
        b'm' if vdmos => &["m"],
        b'm' => &["l", "w", "ad", "as", "pd", "ps", "nrd", "nrs", "m"],
        b'j' => &["m", "ic-vds", "ic-vgs"],
        b'q' if card.is_vbic() => &["m"],
        b'q' => &["areab", "areac", "m"],
        _ => &["m"],
    };
    if let Some(k) = keys.keys().find(|k| !allowed.contains(&k.as_str())) {
        return Err(err(
            line,
            format!("{} '{}': parameter '{}' is not supported", what, name, k),
        ));
    }

    let mut warnings = Vec::new();
    let source = crate::devices::DeviceSource {
        letter,
        bsim3,
        card: card.clone(),
        keys: keys.clone(),
        area,
        defaults: [
            c.options.defw,
            c.options.defl,
            c.options.defad,
            c.options.defas,
        ],
    };
    let kind = build_device_kind(&source, &name, &mut warnings).map_err(|e| err(line, e))?;
    for w in warnings {
        if !c.warnings.contains(&w) {
            c.warnings.push(w);
        }
    }
    let placement = Placement {
        temp: inst_temp,
        dtemp,
        off,
    };
    let nodes = expand_device(c, &name, &source, &kind, nodes, substrate, &placement)
        .map_err(|e| err(line, e))?;
    let mut dev = Device::new(name, nodes, kind).map_err(|e| err(line, e))?;
    dev.temp = inst_temp;
    dev.dtemp = dtemp;
    dev.off = off;
    dev.source = Some(Box::new(source));
    c.devices.push(dev);
    Ok(())
}

/// Instance temperature settings and `OFF` of a device line.
pub(crate) struct Placement {
    pub temp: Option<f64>,
    pub dtemp: f64,
    pub off: bool,
}

/// Add the linear parts around a device to `c`: series resistors with
/// their internal nodes, VBIC's overlap capacitors, a VDMOS's shunt
/// resistor and body diode. `nodes` are the nodes of its line and
/// `substrate` a BJT's; returns the terminal nodes of the device itself.
/// The parts are named `name#part`, by which `.sens` finds them again after
/// perturbing a parameter they depend on.
pub(crate) fn expand_device(
    c: &mut Circuit,
    name: &str,
    source: &crate::devices::DeviceSource,
    kind: &DeviceKind,
    mut nodes: Vec<usize>,
    substrate: usize,
    placement: &Placement,
) -> Result<Vec<usize>, String> {
    let keys = &source.keys;
    let &Placement {
        temp: inst_temp,
        dtemp,
        off,
    } = placement;
    match kind {
        DeviceKind::Diode(d) => {
            let m = &d.model;
            // `area` includes M.
            let r = m.rs / d.area;
            nodes[0] = series_resistor(c, name, nodes[0], "internal", "rs", r);
            series_temp(c, r, (m.trs1, m.trs2), m.tnom, inst_temp, dtemp);
        }
        DeviceKind::Bjt(b) => {
            let m = &b.model;
            // ngspice: conductances AREA / RC and AREA / RE, times M.
            let scale = b.area * b.m;
            let (rc, re) = (m.rc / scale, m.re / scale);
            nodes[0] = series_resistor(c, name, nodes[0], "collcx", "rc", rc);
            series_temp(c, rc, (m.trc1, m.trc2), m.tnom, inst_temp, dtemp);
            nodes[2] = series_resistor(c, name, nodes[2], "emitter", "re", re);
            series_temp(c, re, (m.tre1, m.tre2), m.tnom, inst_temp, dtemp);
            // Terminals: c b e, external base (the base itself without
            // RB), substrate.
            let external = nodes[1];
            if b.has_base_resistance() {
                nodes[1] = c.node(&format!("{}#base", name));
            }
            nodes.push(external);
            nodes.push(substrate);
        }
        DeviceKind::Mosfet(m) => {
            // ngspice: RD (or RSH times NRD squares), divided by M.
            let md = &m.model;
            let series = |r: f64, squares: f64| {
                if r != 0.0 {
                    r / m.m
                } else {
                    md.rsh * squares / m.m
                }
            };
            // Level 6 makes no internal node for RSH without NRD / NRS.
            let squares = if md.level == 6 { 0.0 } else { 1.0 };
            let rd = series(md.rd, keys.get("nrd").copied().unwrap_or(squares));
            let rs = series(md.rs, keys.get("nrs").copied().unwrap_or(squares));
            nodes[0] = series_resistor(c, name, nodes[0], "drain", "rd", rd);
            series_temp(c, rd, (0.0, 0.0), None, inst_temp, dtemp);
            nodes[2] = series_resistor(c, name, nodes[2], "source", "rs", rs);
            series_temp(c, rs, (0.0, 0.0), None, inst_temp, dtemp);
        }
        DeviceKind::Jfet(j) => {
            // ngspice: conductance 1/RD times area times M.
            let scale = j.area * j.m;
            nodes[0] = series_resistor(c, name, nodes[0], "drain", "rd", j.model.rd / scale);
            series_temp(c, j.model.rd / scale, (0.0, 0.0), None, inst_temp, dtemp);
            nodes[2] = series_resistor(c, name, nodes[2], "source", "rs", j.model.rs / scale);
            series_temp(c, j.model.rs / scale, (0.0, 0.0), None, inst_temp, dtemp);
        }
        DeviceKind::Bsim3(m) => {
            let (rd, rs) = m.series_resistances();
            nodes[0] = series_resistor(c, name, nodes[0], "drain", "rd", rd);
            nodes[2] = series_resistor(c, name, nodes[2], "source", "rs", rs);
        }
        DeviceKind::Vbic(q) => {
            // ngspice: RCX, RBX, RE, RS divided by AREA * M, with power-law
            // temperature dependence from VBIC's own TNOM; CBEO and CBCO
            // between the external terminals; CI, BP and BI always internal.
            let p = q.model.p.clone();
            let s = q.area * q.m;
            let (cn, bn, en) = (nodes[0], nodes[1], nodes[2]);
            let tnom = Some(p[0] + crate::devices::temp::CELSIUS0);
            let dt = dtemp + p[105];
            let mut series = |node, suffix, rname, r: f64, x: f64| {
                let n = series_resistor(c, name, node, suffix, rname, r);
                if r > 0.0 {
                    c.resistor_temps.push(ResistorTemp {
                        element: c.elements.len() - 1,
                        r,
                        tc1: 0.0,
                        tc2: 0.0,
                        tce: None,
                        xpow: Some(x),
                        temp: inst_temp,
                        dtemp: dt,
                        tnom,
                    });
                }
                n
            };
            let cx = series(cn, "collector", "rc", p[1] / s, p[91]);
            let bx = series(bn, "base", "rb", p[6] / s, p[92]);
            let ei = series(en, "emitter", "re", p[8] / s, p[66]);
            let si = series(substrate, "substrate", "rs", p[9] / s, p[69]);
            for (cname, a, b, cap) in [("cbeo", bn, en, p[15] * s), ("cbco", bn, cn, p[20] * s)] {
                if cap > 0.0 {
                    c.elements.push(Element {
                        name: format!("{}#{}", name, cname),
                        pos: a,
                        neg: b,
                        kind: ElementKind::Capacitor { c: cap, ic: None },
                    });
                }
            }
            let ci = c.node(&format!("{}#collCI", name));
            let bp = c.node(&format!("{}#baseBP", name));
            let bi = c.node(&format!("{}#baseBI", name));
            nodes = vec![bi, ci, ei, bx, cx, bp, si, en];
        }
        DeviceKind::Vdmos(v) => {
            // ngspice: conductances M / R; RDS (1e-15 S when not given)
            // from drain to source; the body diode from the source
            // (through RB) to the drain.
            let md = &v.model;
            let (d, s) = (nodes[0], nodes[2]);
            let rds = match md.rds {
                Some(r) if r > 0.0 => r / v.m,
                _ => 1e15,
            };
            c.elements.push(Element {
                name: format!("{}#rds", name),
                pos: d,
                neg: s,
                kind: ElementKind::Resistor { r: rds },
            });
            let tnom = md.tnom;
            let rg = md.rg / v.m;
            nodes[1] = series_resistor(c, name, nodes[1], "gate", "rg", rg);
            series_temp(c, rg, (md.trg1, md.trg2), tnom, inst_temp, dtemp);
            let rs = md.rs / v.m;
            nodes[2] = series_resistor(c, name, s, "source", "rs", rs);
            series_temp(c, rs, (md.trs1, md.trs2), tnom, inst_temp, dtemp);
            if md.rd > 0.0 {
                nodes[0] = c.node(&format!("{}#drain", name));
            }
            nodes.push(d);
            nodes.push(s);
            let rb = md.rb / v.m;
            let anode = series_resistor(c, name, s, "body", "rb", rb);
            series_temp(c, rb, (md.trb1, md.trb2), tnom, inst_temp, dtemp);
            let mut w = Vec::new();
            let card = md.body_diode_card(name);
            let mut diode = Diode::nominal(DiodeModel::from_card(&card, &mut w), v.m);
            diode.quiet = true;
            // The diode points from source to drain in n-channel devices.
            let ends = if md.polarity > 0.0 {
                vec![anode, d]
            } else {
                vec![d, anode]
            };
            let mut body = Device::new(format!("{}#body", name), ends, DeviceKind::Diode(diode))?;
            body.temp = inst_temp;
            body.dtemp = dtemp;
            body.off = off;
            c.devices.push(body);
        }
    }
    Ok(nodes)
}

/// The device kind (at its card's nominal temperature) from its card and
/// instance parameters: used when parsing, and to rebuild a device with
/// one parameter perturbed (`.sens`).
pub(crate) fn build_device_kind(
    src: &crate::devices::DeviceSource,
    name: &str,
    warnings: &mut Vec<String>,
) -> Result<DeviceKind, String> {
    let (letter, bsim3, card, keys, area) = (src.letter, src.bsim3, &src.card, &src.keys, src.area);

    Ok(match letter {
        b'd' => {
            let m = keys.get("m").copied().unwrap_or(1.0);
            if m <= 0.0 {
                return Err(format!("diode '{}': M must be positive", name));
            }
            let mut d = Diode::nominal(DiodeModel::from_card(card, warnings), area * m);
            d.m = m;
            DeviceKind::Diode(d)
        }
        b'q' if card.is_vbic() => {
            let m = keys.get("m").copied().unwrap_or(1.0);
            if m <= 0.0 {
                return Err(format!("VBIC '{}': M must be positive", name));
            }
            DeviceKind::Vbic(crate::devices::vbic::Vbic::nominal(
                crate::devices::vbic::VbicModel::from_card(card, warnings),
                area,
                m,
            ))
        }
        b'q' => {
            let mut b = Bjt::nominal(BjtModel::from_card(card, warnings), area);
            b.areab = keys.get("areab").copied().unwrap_or(area);
            b.areac = keys.get("areac").copied().unwrap_or(area);
            b.m = keys.get("m").copied().unwrap_or(1.0);
            if b.m <= 0.0 {
                return Err(format!("BJT '{}': M must be positive", name));
            }
            DeviceKind::Bjt(b)
        }
        b'm' if card.kind == crate::devices::ModelType::Vdmos => {
            let m = keys.get("m").copied().unwrap_or(1.0);
            if m <= 0.0 {
                return Err(format!("VDMOS '{}': M must be positive", name));
            }
            DeviceKind::Vdmos(crate::devices::vdmos::Vdmos::nominal(
                crate::devices::vdmos::VdmosModel::from_card(card, warnings),
                m,
            ))
        }
        b'j' => {
            let m = keys.get("m").copied().unwrap_or(1.0);
            if m <= 0.0 {
                return Err(format!("JFET '{}': M must be positive", name));
            }
            DeviceKind::Jfet(Jfet::nominal(JfetModel::from_card(card, warnings), area, m))
        }
        _ if bsim3 => {
            let d = Bsim3Instance::default();
            let k = |n: &str, dflt: f64| keys.get(n).copied().unwrap_or(dflt);
            let inst = Bsim3Instance {
                l: k("l", d.l),
                w: k("w", d.w),
                ad: k("ad", d.ad),
                as_: k("as", d.as_),
                pd: k("pd", d.pd),
                ps: k("ps", d.ps),
                nrd: k("nrd", d.nrd),
                nrs: k("nrs", d.nrs),
                m: k("m", d.m),
                delvto: k("delvto", d.delvto),
                mulu0: k("mulu0", d.mulu0),
            };
            if inst.m <= 0.0 {
                return Err(format!("MOSFET '{}': M must be positive", name));
            }
            let model = Bsim3Model::from_card(card, warnings).map_err(|e| e.to_string())?;
            let dev = Bsim3::new(model, inst).map_err(|e| format!("MOSFET '{}': {}", name, e))?;
            DeviceKind::Bsim3(Box::new(dev))
        }
        _ => {
            let k = |n: &str, d: f64| keys.get(n).copied().unwrap_or(d);
            let [defw, defl, defad, defas] = src.defaults;
            let mut m = Mosfet::nominal(
                MosModel::from_card(card, warnings),
                k("w", defw),
                k("l", defl),
                k("ad", defad),
                k("as", defas),
                k("pd", 0.0),
                k("ps", 0.0),
            );
            m.m = k("m", 1.0);
            if m.m <= 0.0 {
                return Err(format!("MOSFET '{}': M must be positive", name));
            }
            if !m.geometry_ok() {
                return Err(format!(
                    "MOSFET '{}' has a non-positive effective W or L",
                    name
                ));
            }
            DeviceKind::Mosfet(m)
        }
    })
}

/// For a series resistance `r > 0` of device `dev` at terminal node `node`,
/// add an internal node named as ngspice does (`dev#suffix`) and a resistor
/// `dev#rname` to it (`rname` being ngspice's noise source name, such as
/// `rs`), and return the internal node; otherwise return `node`.
fn series_resistor(
    c: &mut Circuit,
    dev: &str,
    node: crate::circuit::NodeId,
    suffix: &str,
    rname: &str,
    r: f64,
) -> crate::circuit::NodeId {
    if r <= 0.0 {
        return node;
    }
    let internal = c.node(&format!("{}#{}", dev, suffix));
    c.elements.push(Element {
        name: format!("{}#{}", dev, rname),
        pos: node,
        neg: internal,
        kind: ElementKind::Resistor { r },
    });
    internal
}

/// Lossless transmission line, as ngspice's `tra`:
/// `Tname n1+ n1- n2+ n2- Z0=z [TD=t | F=f [NL=nl]] [IC=v1, i1, v2, i2]`
/// (also `V1=` `I1=` `V2=` `I2=`). Each port is a `Z0` resistor to an
/// internal node `name#int1` / `name#int2` and a delayed source from there
/// to the port's negative terminal (branches `name#i1` / `name#i2`).
/// `Oname N1+ N1- N2+ N2- model [V1= I1= V2= I2= | IC=v1, i1, v2, i2]`
/// with `.model name LTRA(R= L= G= C= LEN= ...)`.
fn parse_ltra(
    line: &Line,
    models: &HashMap<String, ModelCard>,
    c: &mut Circuit,
) -> Result<(), ParseError> {
    use crate::analysis::ltra::{Interp, LtraLine};
    let t = &line.tokens;
    let name = t[0].clone();
    if t.len() < 6 {
        return Err(err(
            line,
            format!("'{}' expects N1+ N1- N2+ N2- MODEL", name),
        ));
    }
    let card = models
        .get(&t[5])
        .ok_or_else(|| err(line, format!("{}: model '{}' not found", name, t[5])))?;
    if card.kind != ModelType::Ltra {
        return Err(err(
            line,
            format!("{}: model '{}' is not an LTRA model", name, t[5]),
        ));
    }
    let mut ic = [0.0; 4];
    let mut i = 6;
    while i < t.len() {
        let key = t[i].as_str();
        if t.get(i + 1).map(String::as_str) != Some("=") {
            return Err(err(line, format!("unexpected parameter '{}'", key)));
        }
        if key == "ic" {
            let mut n = 0;
            i += 2;
            while n < 4 && i < t.len() && t.get(i + 1).map(String::as_str) != Some("=") {
                ic[n] = value(line, t.get(i), "IC value")?;
                n += 1;
                i += 1;
            }
            continue;
        }
        let v = value(line, t.get(i + 2), key)?;
        match key {
            "v1" => ic[0] = v,
            "i1" => ic[1] = v,
            "v2" => ic[2] = v,
            "i2" => ic[3] = v,
            _ => {
                return Err(err(
                    line,
                    format!(
                        "lossy line '{}': parameter '{}' is not supported",
                        name, key
                    ),
                ))
            }
        }
        i += 3;
    }
    let get = |k: &str| {
        card.params
            .iter()
            .rev()
            .find(|(n, _)| n == k)
            .map(|(_, v)| *v)
    };
    let flag = |k: &str| get(k).is_some_and(|v| v != 0.0);
    let len = get("len").ok_or_else(|| {
        err(
            line,
            format!("{}: lossy line length LEN must be given", card.name),
        )
    })?;
    for (k, v) in &card.params {
        if !matches!(
            k.as_str(),
            "r" | "l"
                | "g"
                | "c"
                | "len"
                | "rel"
                | "abs"
                | "nocontrol"
                | "fullcontrol"
                | "halfcontrol"
                | "steplimit"
                | "nosteplimit"
                | "lininterp"
                | "quadinterp"
                | "mixedinterp"
                | "truncnr"
                | "truncdontcut"
                | "compactrel"
                | "compactabs"
                | "ltra"
                | "print"
                | "nl"
                | "f"
        ) {
            c.warnings.push(format!(
                "model '{}': parameter '{}' (= {}) is not supported and was ignored",
                card.name, k, v
            ));
        }
    }
    let opt = c.options;
    let mut l = LtraLine::new(
        get("r").unwrap_or(0.0),
        get("l").unwrap_or(0.0),
        get("g").unwrap_or(0.0),
        get("c").unwrap_or(0.0),
        len,
        opt.reltol,
        opt.abstol,
    )
    .map_err(|e| err(line, format!("{}: {}", card.name, e)))?;
    l.reltol = get("rel").unwrap_or(1.0);
    l.abstol = get("abs").unwrap_or(1.0);
    if let Some(v) = get("compactrel").filter(|&v| v != 0.0) {
        l.st_reltol = v;
    }
    if let Some(v) = get("compactabs").filter(|&v| v != 0.0) {
        l.st_abstol = v;
    }
    l.step_limit = !flag("nosteplimit");
    l.trunc_dont_cut = flag("truncdontcut");
    // As ngspice, the last of the three control flags counts.
    l.lte_control = card
        .params
        .iter()
        .rev()
        .find(|(k, _)| matches!(k.as_str(), "nocontrol" | "fullcontrol" | "halfcontrol"))
        .is_some_and(|(k, v)| k != "nocontrol" && *v != 0.0);
    l.trunc_nr = flag("truncnr");
    l.interp = if flag("lininterp") {
        Interp::Linear
    } else if flag("mixedinterp") {
        Interp::Mixed
    } else if opt.try_to_compact && !flag("quadinterp") {
        // As ngspice: a merged history is made of straight lines.
        let w = format!(
            "model '{}': using linear interpolation because of option trytocompact",
            card.name
        );
        if !c.warnings.contains(&w) {
            c.warnings.push(w);
        }
        Interp::Linear
    } else {
        Interp::Quadratic
    };
    l.ic = ic;
    l.derive();
    let nodes: Vec<_> = t[1..5].iter().map(|n| c.node(n)).collect();
    let (p1, n1, p2, n2) = (nodes[0], nodes[1], nodes[2], nodes[3]);
    let port1 = c.elements.len();
    let port2 = port1 + 1;
    for (suffix, pos, neg, cp, cn, partner, first) in [
        ("i1", p1, n1, p2, n2, port2, true),
        ("i2", p2, n2, p1, n1, port1, false),
    ] {
        c.elements.push(Element {
            name: format!("{}#{}", name, suffix),
            pos,
            neg,
            kind: ElementKind::Ltra {
                cp,
                cn,
                partner,
                first,
                line: Box::new(l.clone()),
            },
        });
    }
    Ok(())
}

/// Uniform distributed RC line,
/// `Uname N1 N2 NREF model L=len [N=lumps]` with
/// `.model name URC(K= FMAX= RPERL= CPERL= [ISPERL= RSPERL=])`.
///
/// Port of ngspice's `urcsetup.c` (Thomas L. Quarles; Berkeley SPICE3 /
/// ngspice, BSD licence): the line becomes a ladder of resistors `rlo<i>`
/// from N1 and `rhi<i>` from N2 that meet in the middle, with a capacitor
/// (or, given ISPERL, a reverse-biased junction diode) to NREF at each
/// inner node. The sections grow by a factor K towards the middle. Nodes
/// and elements are named `uname#lo1`, `uname#rlo1` and so on, as ngspice
/// names them.
fn parse_urc(
    line: &Line,
    models: &HashMap<String, ModelCard>,
    c: &mut Circuit,
) -> Result<(), ParseError> {
    let t = &line.tokens;
    let name = &t[0];
    let fail = |message: String| err(line, format!("RC line '{}': {}", name, message));
    if t.len() < 5 {
        return Err(fail("expects N1 N2 NREF MODEL L=length [N=lumps]".into()));
    }
    let card = models
        .get(&t[4])
        .ok_or_else(|| fail(format!("model '{}' is not defined", t[4])))?;
    if card.kind != ModelType::Urc {
        return Err(fail(format!("model '{}' is not a URC model", card.name)));
    }
    let (mut len, mut lumps) = (None, None);
    let mut i = 5;
    while i < t.len() {
        if t.get(i + 1).map(String::as_str) != Some("=") {
            return Err(fail(format!("unexpected parameter '{}'", t[i])));
        }
        let v = value(line, t.get(i + 2), &t[i])?;
        match t[i].as_str() {
            "l" => len = Some(v),
            // ngspice rounds integer parameters.
            "n" => lumps = Some((0.5 + v).floor()),
            other => return Err(fail(format!("parameter '{}' is not supported", other))),
        }
        i += 3;
    }
    let mut warnings = Vec::new();
    let p = crate::devices::read_params(
        card,
        &[
            ("k", 1.5),
            ("fmax", 1e9),
            ("rperl", 1000.0),
            ("cperl", 1e-12),
            ("isperl", f64::NAN),
            ("rsperl", 0.0),
        ],
        &[],
        &mut warnings,
    );
    for w in warnings {
        if !c.warnings.contains(&w) {
            c.warnings.push(w);
        }
    }
    let len = len.ok_or_else(|| fail("the length L= must be given".into()))?;
    let k = p["k"];
    if k <= 0.0 || k == 1.0 {
        return Err(fail(format!(
            "K must be positive and not 1 (it is {}, the ratio of neighbouring sections)",
            k
        )));
    }
    let (r0, c0) = (len * p["rperl"], len * p["cperl"]);
    let lumps = lumps.unwrap_or_else(|| {
        let wnorm = p["fmax"] * r0 * c0 * 2.0 * std::f64::consts::PI;
        if wnorm < 35.0 {
            3.0
        } else {
            let q = (k - 1.0) / k;
            ((wnorm * (q * q)).ln() / k.ln()).max(3.0).trunc()
        }
    });
    if lumps < 1.0 {
        return Err(fail("the number of lumps N must be at least 1".into()));
    }
    // First (smallest) section.
    let sections = k.powf(lumps - 1.0) * (k + 1.0) - 2.0;
    let r1 = r0 * (k - 1.0) / (2.0 * k.powf(lumps) - 2.0);
    let c1 = c0 * (k - 1.0) / sections;
    if !(r1 > 0.0 && r1.is_finite() && c1 >= 0.0) {
        return Err(fail(
            "L times RPERL must give a positive resistance (and CPERL not be negative)".into(),
        ));
    }
    let diode = (!p["isperl"].is_nan()).then(|| {
        let card = ModelCard {
            name: format!("{}#diodemod", name),
            kind: ModelType::D,
            params: vec![
                ("cjo".into(), c1),
                ("rs".into(), len * lumps * p["rsperl"]),
                ("is".into(), len * p["isperl"] * (k - 1.0) / sections),
            ],
        };
        DiodeModel::from_card(&card, &mut Vec::new())
    });

    let (mut lo, mut hi) = (c.node(&t[1]), c.node(&t[2]));
    let reference = c.node(&t[3]);
    let lumps = lumps as usize;
    let mut scale = 1.0;
    for i in 1..=lumps {
        let hi_next = c.node(&format!("{}#hi{}", name, i));
        // The two halves meet at the last section.
        let lo_next = if i == lumps {
            hi_next
        } else {
            c.node(&format!("{}#lo{}", name, i))
        };
        for (side, pos, neg) in [("rlo", lo, lo_next), ("rhi", hi_next, hi)] {
            c.elements.push(Element {
                name: format!("{}#{}{}", name, side, i),
                pos,
                neg,
                kind: ElementKind::Resistor { r: scale * r1 },
            });
        }
        let shunts = [("lo", lo_next), ("hi", hi_next)];
        for (side, node) in &shunts[..if i == lumps { 1 } else { 2 }] {
            if let Some(model) = &diode {
                let dname = format!("{}#d{}{}", name, side, i);
                let rs = model.rs / scale;
                let anode = series_resistor(c, &dname, *node, "internal", "rs", rs);
                let kind = DeviceKind::Diode(Diode::nominal(model.clone(), scale));
                let dev =
                    Device::new(dname, vec![anode, reference], kind).map_err(|e| err(line, e))?;
                c.devices.push(dev);
            } else {
                c.elements.push(Element {
                    name: format!("{}#c{}{}", name, side, i),
                    pos: *node,
                    neg: reference,
                    kind: ElementKind::Capacitor {
                        c: scale * c1,
                        ic: None,
                    },
                });
            }
        }
        scale *= k;
        (lo, hi) = (lo_next, hi_next);
    }
    Ok(())
}

fn parse_tline(line: &Line, c: &mut Circuit) -> Result<(), ParseError> {
    let t = &line.tokens;
    let name = t[0].clone();
    if t.len() < 5 {
        return Err(err(
            line,
            format!("'{}' expects N1+ N1- N2+ N2- Z0=... TD=...", name),
        ));
    }
    let mut keys: HashMap<String, f64> = HashMap::new();
    let mut ic = [0.0; 4];
    let mut i = 5;
    while i < t.len() {
        let key = t[i].as_str();
        if t.get(i + 1).map(String::as_str) != Some("=") {
            return Err(err(line, format!("unexpected parameter '{}'", key)));
        }
        if key == "ic" {
            // IC=v1, i1, v2, i2 (commas are separators): up to four values.
            let mut n = 0;
            i += 2;
            while n < 4 && i < t.len() && t.get(i + 1).map(String::as_str) != Some("=") {
                ic[n] = value(line, t.get(i), "IC value")?;
                n += 1;
                i += 1;
            }
            if n == 0 {
                return Err(err(line, "missing IC value"));
            }
            continue;
        }
        let v = value(line, t.get(i + 2), key)?;
        match key {
            "z0" | "zo" => keys.insert("z0".into(), v),
            "td" | "f" | "nl" => keys.insert(key.into(), v),
            "v1" => Some(std::mem::replace(&mut ic[0], v)),
            "i1" => Some(std::mem::replace(&mut ic[1], v)),
            "v2" => Some(std::mem::replace(&mut ic[2], v)),
            "i2" => Some(std::mem::replace(&mut ic[3], v)),
            _ => {
                return Err(err(
                    line,
                    format!(
                        "transmission line '{}': parameter '{}' is not supported",
                        name, key
                    ),
                ))
            }
        };
        i += 3;
    }
    let z0 = *keys.get("z0").ok_or_else(|| {
        err(
            line,
            format!("{}: transmission line z0 must be given", name),
        )
    })?;
    // ngspice's defaults: TD = NL / F with NL = 0.25 and F = 1 GHz.
    let td = keys.get("td").copied().unwrap_or_else(|| {
        keys.get("nl").copied().unwrap_or(0.25) / keys.get("f").copied().unwrap_or(1e9)
    });
    if z0.is_nan() || z0 <= 0.0 || td.is_nan() || td <= 0.0 {
        return Err(err(
            line,
            format!("transmission line '{}': Z0 and TD must be positive", name),
        ));
    }
    let nodes: Vec<_> = t[1..5].iter().map(|n| c.node(n)).collect();
    let (p1, n1, p2, n2) = (nodes[0], nodes[1], nodes[2], nodes[3]);
    let int1 = c.node(&format!("{}#int1", name));
    let int2 = c.node(&format!("{}#int2", name));
    let port1 = c.elements.len() + 1;
    let port2 = c.elements.len() + 3;
    let [v1, i1, v2, i2] = ic;
    for (rname, pos, int, bname, neg, cp, cn, partner, uic) in [
        ("z1", p1, int1, "i1", n1, p2, n2, port2, v2 + i2 * z0),
        ("z2", p2, int2, "i2", n2, p1, n1, port1, v1 + i1 * z0),
    ] {
        c.elements.push(Element {
            name: format!("{}#{}", name, rname),
            pos,
            neg: int,
            kind: ElementKind::Resistor { r: z0 },
        });
        c.elements.push(Element {
            name: format!("{}#{}", name, bname),
            pos: int,
            neg,
            kind: ElementKind::TLine {
                cp,
                cn,
                partner,
                z0,
                td,
                uic,
                reltol: 1.0,
                abstol: 1.0,
            },
        });
    }
    Ok(())
}

/// Register the temperature coefficients `tc` of the series resistor of
/// value `r` that [`series_resistor`] just added (if any).
fn series_temp(
    c: &mut Circuit,
    r: f64,
    tc: (f64, f64),
    tnom: Option<f64>,
    temp: Option<f64>,
    dtemp: f64,
) {
    // Also with an instance temperature: the resistor's thermal noise
    // follows the device temperature.
    if r > 0.0 && (tc.0 != 0.0 || tc.1 != 0.0 || temp.is_some() || dtemp != 0.0) {
        c.resistor_temps.push(ResistorTemp {
            element: c.elements.len() - 1,
            r,
            tc1: tc.0,
            tc2: tc.1,
            tce: None,
            xpow: None,
            temp,
            dtemp,
            tnom,
        });
    }
}

/// Names of other elements an element refers to (the controlling source of
/// `F` and `H`, the inductors of `K`), resolved once every element is read.
struct ElementRefs {
    element: usize,
    names: Vec<String>,
    line: usize,
}

fn resolve_refs(c: &mut Circuit, refs: &[ElementRefs]) -> Result<(), ParseError> {
    let index: HashMap<&str, usize> = c
        .elements
        .iter()
        .enumerate()
        .map(|(i, e)| (e.name.as_str(), i))
        .collect();
    let mut found = Vec::new();
    for r in refs {
        let fail = |message: String| ParseError {
            line: r.line,
            message,
        };
        let me = &c.elements[r.element];
        let mut idx = Vec::new();
        for n in &r.names {
            let i = *index
                .get(n.as_str())
                .ok_or_else(|| fail(format!("'{}': element '{}' not found", me.name, n)))?;
            let kind = &c.elements[i].kind;
            let ok = match me.kind {
                ElementKind::Mutual { .. } => matches!(kind, ElementKind::Inductor { .. }),
                _ => kind.has_branch(),
            } && i != r.element;
            if !ok {
                return Err(fail(match me.kind {
                    ElementKind::Mutual { .. } => {
                        format!("'{}': '{}' is not an inductor", me.name, n)
                    }
                    _ => format!(
                        "'{}': '{}' has no branch current (use a voltage source)",
                        me.name, n
                    ),
                }));
            }
            idx.push(i);
        }
        found.push(idx);
    }
    for (r, idx) in refs.iter().zip(found) {
        match &mut c.elements[r.element].kind {
            ElementKind::Cccs { ctrl, .. } | ElementKind::Ccvs { ctrl, .. } => *ctrl = idx[0],
            ElementKind::Switch {
                ctrl: crate::devices::switch::SwitchCtrl::Current(ctrl),
                ..
            } => *ctrl = idx[0],
            ElementKind::Mutual { l1, l2, .. } => {
                *l1 = idx[0];
                *l2 = idx[1];
            }
            ElementKind::Behavioral { inputs, .. } => {
                for inp in inputs {
                    if let BInput::Branch(b) = inp {
                        *b = idx[usize::MAX - *b];
                    }
                }
            }
            _ => unreachable!(),
        }
    }
    Ok(())
}

fn parse_element(
    line: &Line,
    c: &mut Circuit,
    refs: &mut Vec<ElementRefs>,
) -> Result<(), ParseError> {
    let t = &line.tokens;
    let name = t[0].clone();
    if t.len() < 3 {
        return Err(err(line, format!("element '{}' needs two nodes", name)));
    }
    let letter = name.as_bytes()[0];
    if letter == b'k' {
        // K L1 L2 coupling
        if t.len() != 4 {
            return Err(err(line, format!("'{}' expects K L1 L2 COUPLING", name)));
        }
        let k = value(line, t.get(3), "coupling coefficient")?;
        if k.is_nan() || k.abs() > 1.0 || k == 0.0 {
            return Err(err(
                line,
                format!("'{}': coupling must be in [-1, 1] and not 0", name),
            ));
        }
        refs.push(ElementRefs {
            element: c.elements.len(),
            names: vec![t[1].clone(), t[2].clone()],
            line: line.number,
        });
        c.elements.push(Element {
            name,
            pos: 0,
            neg: 0,
            kind: ElementKind::Mutual { l1: 0, l2: 0, k },
        });
        return Ok(());
    }
    if matches!(letter, b'e' | b'g' | b'f' | b'h') {
        return parse_controlled(line, c, refs);
    }
    if letter == b'b' {
        return parse_b_source(line, c, refs);
    }
    if letter == b't' {
        return parse_tline(line, c);
    }
    if !matches!(letter, b'r' | b'c' | b'l' | b'v' | b'i') {
        return Err(err(
            line,
            format!(
                "element type '{}' ({}) is not supported yet",
                letter as char, name
            ),
        ));
    }
    let pos = c.node(&t[1]);
    let neg = c.node(&t[2]);
    let rest = &t[3..];

    let kind = match letter {
        b'r' | b'c' | b'l' => {
            let (v, ic, rt, temper) = passive_value(line, letter, rest)?;
            if let Some(mut rt) = rt {
                rt.element = c.elements.len();
                c.resistor_temps.push(rt);
            }
            if let Some((expr, factor)) = temper {
                c.temper_values.push(crate::circuit::TemperValue {
                    element: c.elements.len(),
                    expr,
                    factor,
                });
            }
            match letter {
                b'r' => {
                    if v == 0.0 {
                        return Err(err(
                            line,
                            format!("resistor '{}' has zero resistance", name),
                        ));
                    }
                    ElementKind::Resistor { r: v }
                }
                b'c' => ElementKind::Capacitor { c: v, ic },
                _ => {
                    if v == 0.0 {
                        return Err(err(
                            line,
                            format!("inductor '{}' has zero inductance", name),
                        ));
                    }
                    ElementKind::Inductor { l: v, ic }
                }
            }
        }
        b'v' | b'i' => {
            // DISTOF1 / DISTOF2 [MAG [PHASE]] inputs of `.disto`.
            let mut kept = Vec::new();
            let mut i = 0;
            while i < rest.len() {
                let which = match rest[i].as_str() {
                    "distof1" => 1,
                    "distof2" => 2,
                    _ => {
                        kept.push(rest[i].clone());
                        i += 1;
                        continue;
                    }
                };
                i += 1;
                let mut vals = Vec::new();
                while i < rest.len() && vals.len() < 2 && parse_value(&rest[i]).is_some() {
                    vals.push(parse_value(&rest[i]).unwrap());
                    i += 1;
                }
                c.disto_sources.push(crate::analysis::disto::DistoSource {
                    element: c.elements.len(),
                    which,
                    mag: vals.first().copied().unwrap_or(1.0),
                    phase: vals.get(1).copied().unwrap_or(0.0),
                });
            }
            let (wave, ac, dc) = parse_source(line, &kept)?;
            if letter == b'v' {
                ElementKind::VoltageSource { wave, ac, dc }
            } else {
                ElementKind::CurrentSource { wave, ac, dc }
            }
        }
        _ => unreachable!(),
    };
    c.elements.push(Element {
        name,
        pos,
        neg,
        kind,
    });
    Ok(())
}

/// Turn the `v(...)`, `i(...)` and `time` references of a behavioural
/// expression into inputs. Branch-current inputs get their element from
/// `names` (resolved later, in order).
fn behavioral_inputs(
    line: &Line,
    c: &mut Circuit,
    e: &crate::expr::Expr,
    names: &mut Vec<String>,
) -> Result<(crate::expr::Expr, Vec<BInput>), ParseError> {
    use crate::expr::Expr;
    let mut inputs: Vec<BInput> = Vec::new();
    let mut failure = None;
    let input = |inputs: &mut Vec<BInput>, b: BInput| -> Expr {
        let k = inputs.iter().position(|x| *x == b).unwrap_or_else(|| {
            inputs.push(b);
            inputs.len() - 1
        });
        Expr::Input(k)
    };
    let out = e.map(&mut |n| match n {
        Expr::Volt(a, b) => {
            let va = input(&mut inputs, BInput::Node(c.node(a)));
            Some(match b {
                Some(b) => {
                    let vb = input(&mut inputs, BInput::Node(c.node(b)));
                    Expr::Bin(crate::expr::BinOp::Sub, Box::new(va), Box::new(vb))
                }
                None => va,
            })
        }
        Expr::Curr(name) => {
            // One input per distinct name; the placeholder index is the
            // name's position in `names`.
            let k = names.iter().position(|x| x == name).unwrap_or_else(|| {
                names.push(name.clone());
                names.len() - 1
            });
            Some(input(&mut inputs, BInput::Branch(usize::MAX - k)))
        }
        Expr::Var(v) if v == "time" => Some(input(&mut inputs, BInput::Time)),
        Expr::Var(v) if v == "temper" => Some(input(&mut inputs, BInput::Temper)),
        Expr::Var(v) if v == "hertz" => Some(Expr::Num(0.0)),
        Expr::Var(v) if v != "pi" && v != "e" => {
            failure.get_or_insert(format!("unknown name '{}' in expression", v));
            None
        }
        Expr::Call(f, _) if f == "ddt" || f == "idt" => {
            failure.get_or_insert(format!("{}() is not supported", f));
            None
        }
        _ => None,
    });
    if let Some(f) = failure {
        return Err(err(line, f));
    }
    Ok((out, inputs))
}

fn push_behavioral(
    line: &Line,
    c: &mut Circuit,
    refs: &mut Vec<ElementRefs>,
    name: String,
    nodes: (usize, usize),
    voltage: bool,
    expr: &crate::expr::Expr,
) -> Result<(), ParseError> {
    let mut names = Vec::new();
    let (expr, inputs) = behavioral_inputs(line, c, expr, &mut names)?;
    if !names.is_empty() {
        refs.push(ElementRefs {
            element: c.elements.len(),
            names,
            line: line.number,
        });
    }
    c.elements.push(Element {
        name,
        pos: nodes.0,
        neg: nodes.1,
        kind: ElementKind::Behavioral {
            voltage,
            expr,
            inputs,
        },
    });
    Ok(())
}

/// A `{expr}` token as an expression.
fn brace_expr(line: &Line, tok: Option<&String>) -> Result<crate::expr::Expr, ParseError> {
    let tok = tok.ok_or_else(|| err(line, "missing expression"))?;
    let inner = tok
        .strip_prefix('{')
        .and_then(|t| t.strip_suffix('}'))
        .unwrap_or(tok);
    crate::expr::Expr::parse(inner).map_err(|e| err(line, e))
}

/// `B N+ N- V={expr}` or `I={expr}`.
fn parse_b_source(
    line: &Line,
    c: &mut Circuit,
    refs: &mut Vec<ElementRefs>,
) -> Result<(), ParseError> {
    let t = &line.tokens;
    let name = t[0].clone();
    if t.len() < 6 || !matches!(t[3].as_str(), "v" | "i") || t[4] != "=" {
        return Err(err(
            line,
            format!("'{}' expects N+ N- V={{expr}} or I={{expr}}", name),
        ));
    }
    let expr = brace_expr(line, t.get(5))?;
    if t.len() > 6 {
        c.warnings.push(format!(
            "line {}: '{}': parameters after the expression are ignored",
            line.number, name
        ));
    }
    let nodes = (c.node(&t[1]), c.node(&t[2]));
    push_behavioral(line, c, refs, name, nodes, t[3] == "v", &expr)
}

/// SPICE2 polynomial `p0 + p1 x1 + ... + pn xn + p(n+1) x1^2 + p x1 x2 ...`
/// (terms of each degree in lexicographic order of the variables). A
/// single coefficient of a one-variable polynomial is the linear gain.
fn poly_expr(xs: &[crate::expr::Expr], coef: &[f64]) -> crate::expr::Expr {
    use crate::expr::{BinOp, Expr};
    let coef: Vec<f64> = if xs.len() == 1 && coef.len() == 1 {
        vec![0.0, coef[0]]
    } else {
        coef.to_vec()
    };
    fn multisets(
        n: usize,
        d: usize,
        start: usize,
        cur: &mut Vec<usize>,
        out: &mut Vec<Vec<usize>>,
    ) {
        if cur.len() == d {
            out.push(cur.clone());
            return;
        }
        for v in start..n {
            cur.push(v);
            multisets(n, d, v, cur, out);
            cur.pop();
        }
    }
    let mut terms: Vec<Vec<usize>> = Vec::new();
    let mut degree = 0;
    while terms.len() < coef.len() {
        multisets(xs.len(), degree, 0, &mut Vec::new(), &mut terms);
        degree += 1;
    }
    let mut sum = Expr::Num(0.0);
    for (p, term) in coef.iter().zip(terms) {
        if *p == 0.0 {
            continue;
        }
        let mut t = Expr::Num(*p);
        for v in term {
            t = Expr::Bin(BinOp::Mul, Box::new(t), Box::new(xs[v].clone()));
        }
        sum = Expr::Bin(BinOp::Add, Box::new(sum), Box::new(t));
    }
    sum
}

/// `E`/`G` with `VALUE=`, `VOL=`/`CUR=`, `TABLE` or `POLY(n)`, and `F`/`H`
/// with `POLY(n)`: rewritten as behavioural sources, as ngspice does.
fn parse_nonlinear_controlled(
    line: &Line,
    c: &mut Circuit,
    refs: &mut Vec<ElementRefs>,
    form: &str,
) -> Result<(), ParseError> {
    use crate::expr::Expr;
    let t = &line.tokens;
    let name = t[0].clone();
    let letter = name.as_bytes()[0];
    let voltage = matches!(letter, b'e' | b'h');
    let nodes = (c.node(&t[1]), c.node(&t[2]));
    let expr = match form {
        "value" | "vol" | "cur" => {
            if t.get(4).map(String::as_str) != Some("=") || !matches!(letter, b'e' | b'g') {
                return Err(err(
                    line,
                    format!("'{}' expects N+ N- VALUE={{expr}}", name),
                ));
            }
            brace_expr(line, t.get(5))?
        }
        "table" => {
            if !matches!(letter, b'e' | b'g') || t.get(5).map(String::as_str) != Some("=") {
                return Err(err(
                    line,
                    format!("'{}' expects N+ N- TABLE {{expr}} = (x, y) ...", name),
                ));
            }
            let x = brace_expr(line, t.get(4))?;
            let vals = t[6..]
                .iter()
                .map(|v| value(line, Some(v), "table value"))
                .collect::<Result<Vec<f64>, _>>()?;
            if vals.len() < 4 || vals.len() % 2 != 0 {
                return Err(err(line, "TABLE needs at least two (x, y) pairs"));
            }
            let mut args = vec![x];
            args.extend(vals.into_iter().map(Expr::Num));
            Expr::Call("xpwl".into(), args)
        }
        _ => {
            // POLY(n)
            let n: usize = t
                .get(4)
                .and_then(|v| v.parse().ok())
                .filter(|&n| n > 0)
                .ok_or_else(|| err(line, "POLY(n) needs a positive n"))?;
            let per = if matches!(letter, b'e' | b'g') { 2 } else { 1 };
            let ctl_end = 5 + per * n;
            if t.len() <= ctl_end {
                return Err(err(
                    line,
                    format!("'{}': POLY({}) needs controls and coefficients", name, n),
                ));
            }
            let xs: Vec<Expr> = (0..n)
                .map(|k| {
                    let at = 5 + per * k;
                    if per == 2 {
                        Expr::Volt(t[at].clone(), Some(t[at + 1].clone()))
                    } else {
                        Expr::Curr(t[at].clone())
                    }
                })
                .collect();
            let coef = t[ctl_end..]
                .iter()
                .map(|v| value(line, Some(v), "coefficient"))
                .collect::<Result<Vec<f64>, _>>()?;
            poly_expr(&xs, &coef)
        }
    };
    push_behavioral(line, c, refs, name, nodes, voltage, &expr)
}

/// Value of an `R`, `C` or `L`: positional or `R=`/`C=`/`L=`, scaled by
/// the multiplier `M=` (parallel copies) and, for resistors, by `SCALE=`;
/// `TC1=`/`TC2=` (temperature coefficients, no effect at the nominal
/// temperature) are accepted. Returns the value and `IC=`.
#[allow(clippy::type_complexity)]
fn passive_value(
    line: &Line,
    letter: u8,
    rest: &[String],
) -> Result<
    (
        f64,
        Option<f64>,
        Option<ResistorTemp>,
        Option<(crate::expr::Expr, f64)>,
    ),
    ParseError,
> {
    let key = (letter as char).to_string();
    let mut v = None;
    // A value expression that reads `temper` (left in braces by the front
    // end): evaluated at 27 C here, again at each circuit temperature.
    let mut temper: Option<crate::expr::Expr> = None;
    let mut main_value = |tok: Option<&String>, what: &str| -> Result<f64, ParseError> {
        if let Some(t) = tok.filter(|t| t.starts_with('{')) {
            let e = brace_expr(line, Some(t))?;
            let x = eval_temper(&e, crate::devices::TNOM).map_err(|m| err(line, m))?;
            temper = Some(e);
            return Ok(x);
        }
        value(line, tok, what)
    };
    let mut ic = None;
    let mut m = 1.0;
    let mut scale = 1.0;
    let mut rt = ResistorTemp {
        element: 0,
        r: 0.0,
        tc1: 0.0,
        tc2: 0.0,
        tce: None,
        xpow: None,
        temp: None,
        dtemp: 0.0,
        tnom: None,
    };
    let mut has_temp = false;
    let mut i = 0;
    while i < rest.len() {
        if rest.get(i + 1).map(String::as_str) == Some("=") {
            let k = rest[i].as_str();
            let is_main = k == key || (letter == b'r' && k == "resistance");
            let x = if is_main {
                main_value(rest.get(i + 2), k)?
            } else {
                value(line, rest.get(i + 2), k)?
            };
            match k {
                "ic" if letter != b'r' => ic = Some(x),
                "m" => m = x,
                "scale" => scale = x,
                "tc1" | "tc" if letter == b'r' => (rt.tc1, has_temp) = (x, true),
                "tc2" if letter == b'r' => (rt.tc2, has_temp) = (x, true),
                "tce" if letter == b'r' => (rt.tce, has_temp) = (Some(x), true),
                "temp" if letter == b'r' => (rt.temp, has_temp) = (Some(x), true),
                "dtemp" if letter == b'r' => (rt.dtemp, has_temp) = (x, true),
                "tc1" | "tc2" | "tc" | "tce" | "temp" | "dtemp" | "noisy" => {}
                k if k == key || (letter == b'r' && k == "resistance") => v = Some(x),
                _ => return Err(err(line, format!("unexpected parameter '{}'", k))),
            }
            i += 3;
        } else if i == 0 && v.is_none() {
            v = Some(main_value(
                Some(&rest[0]),
                &format!("{} value", key.to_uppercase()),
            )?);
            i += 1;
        } else {
            return Err(err(line, format!("unexpected parameter '{}'", rest[i])));
        }
    }
    let what = match letter {
        b'r' => "resistance",
        b'c' => "capacitance",
        _ => "inductance",
    };
    let v = v.ok_or_else(|| err(line, format!("missing {}", what)))?;
    if m <= 0.0 {
        return Err(err(line, "M must be positive"));
    }
    // M parallel copies: R and L divide, C multiplies.
    let factor = match letter {
        b'c' => scale * m,
        _ => scale / m,
    };
    let v = v * factor;
    if rt.temp.is_some() {
        rt.dtemp = 0.0;
    }
    rt.r = v;
    Ok((v, ic, has_temp.then_some(rt), temper.map(|e| (e, factor))))
}

/// Value of an element expression that may read `temper`, at circuit
/// temperature `temp` (K).
pub(crate) fn eval_temper(e: &crate::expr::Expr, temp: f64) -> Result<f64, String> {
    let t = temp - crate::devices::temp::CELSIUS0;
    let v = e.eval(
        &|n| (n == "temper").then_some(t),
        &crate::expr::Funcs::new(),
    )?;
    if v.is_finite() {
        Ok(v)
    } else {
        Err("element value expression is not finite".to_string())
    }
}

/// Linear controlled sources: `E`/`G` `N+ N- NC+ NC- GAIN`, `F`/`H`
/// `N+ N- VNAME GAIN`.
fn parse_controlled(
    line: &Line,
    c: &mut Circuit,
    refs: &mut Vec<ElementRefs>,
) -> Result<(), ParseError> {
    let t = &line.tokens;
    let name = t[0].clone();
    let letter = name.as_bytes()[0];
    if let Some(form) = t
        .get(3)
        .filter(|f| matches!(f.as_str(), "poly" | "value" | "vol" | "cur" | "table"))
    {
        return parse_nonlinear_controlled(line, c, refs, form);
    }
    let voltage_controlled = matches!(letter, b'e' | b'g');
    let expect = if voltage_controlled { 6 } else { 5 };
    if t.len() != expect {
        return Err(err(
            line,
            if voltage_controlled {
                format!("'{}' expects N+ N- NC+ NC- GAIN", name)
            } else {
                format!("'{}' expects N+ N- VNAME GAIN", name)
            },
        ));
    }
    let pos = c.node(&t[1]);
    let neg = c.node(&t[2]);
    let gain = value(line, t.last(), "gain")?;
    let kind = match letter {
        b'e' | b'g' => {
            let (cp, cn) = (c.node(&t[3]), c.node(&t[4]));
            if letter == b'e' {
                ElementKind::Vcvs { cp, cn, gain }
            } else {
                ElementKind::Vccs { cp, cn, gm: gain }
            }
        }
        _ => {
            refs.push(ElementRefs {
                element: c.elements.len(),
                names: vec![t[3].clone()],
                line: line.number,
            });
            if letter == b'f' {
                ElementKind::Cccs { ctrl: 0, gain }
            } else {
                ElementKind::Ccvs { ctrl: 0, r: gain }
            }
        }
    };
    c.elements.push(Element {
        name,
        pos,
        neg,
        kind,
    });
    Ok(())
}

/// The time-domain waveform and the optional `AC` phasor of a source.
/// The `DC` value is returned separately when the source also has a
/// waveform.
fn parse_source(
    line: &Line,
    toks: &[String],
) -> Result<(Waveform, Option<AcPhasor>, Option<f64>), ParseError> {
    let mut dc: Option<f64> = None;
    let mut wave: Option<Waveform> = None;
    let mut ac: Option<AcPhasor> = None;
    let mut i = 0;
    let is_num = |s: &str| parse_value(s).is_some();

    while i < toks.len() {
        let tok = toks[i].as_str();
        match tok {
            "dc" => {
                dc = Some(value(line, toks.get(i + 1), "DC value")?);
                i += 2;
            }
            "ac" => {
                // `AC [MAG [PHASE]]`: magnitude defaults to 1, phase (in
                // degrees) to 0, as in ngspice.
                i += 1;
                let mut vals = Vec::new();
                while i < toks.len() && vals.len() < 2 && is_num(&toks[i]) {
                    vals.push(parse_value(&toks[i]).unwrap());
                    i += 1;
                }
                ac = Some(AcPhasor {
                    mag: vals.first().copied().unwrap_or(1.0),
                    phase: vals.get(1).copied().unwrap_or(0.0),
                });
            }
            "pulse" | "sin" | "exp" | "pwl" => {
                i += 1;
                let mut args = Vec::new();
                while i < toks.len() && is_num(&toks[i]) {
                    args.push(parse_value(&toks[i]).unwrap());
                    i += 1;
                }
                wave = Some(make_wave(line, tok, &args)?);
            }
            _ if dc.is_none() && wave.is_none() && is_num(tok) => {
                dc = Some(parse_value(tok).unwrap());
                i += 1;
            }
            _ => return Err(err(line, format!("unexpected source parameter '{}'", tok))),
        }
    }
    Ok(match wave {
        Some(w) => (w, ac, dc),
        None => (Waveform::Dc(dc.unwrap_or(0.0)), ac, None),
    })
}

fn make_wave(line: &Line, kind: &str, a: &[f64]) -> Result<Waveform, ParseError> {
    let need = |n: usize| -> Result<(), ParseError> {
        if a.len() < n {
            Err(err(
                line,
                format!("{} needs at least {} parameters", kind.to_uppercase(), n),
            ))
        } else {
            Ok(())
        }
    };
    let opt = |k: usize| a.get(k).copied();
    Ok(match kind {
        "pulse" => {
            need(2)?;
            Waveform::Pulse {
                v1: a[0],
                v2: a[1],
                td: opt(2).unwrap_or(0.0),
                tr: opt(3),
                tf: opt(4),
                pw: opt(5),
                per: opt(6),
            }
        }
        "sin" => {
            need(2)?;
            Waveform::Sin {
                vo: a[0],
                va: a[1],
                freq: opt(2).filter(|&f| f != 0.0),
                td: opt(3).unwrap_or(0.0),
                theta: opt(4).unwrap_or(0.0),
                phase: opt(5).unwrap_or(0.0),
            }
        }
        "exp" => {
            need(2)?;
            Waveform::Exp {
                v1: a[0],
                v2: a[1],
                td1: opt(2).unwrap_or(0.0),
                tau1: opt(3),
                td2: opt(4),
                tau2: opt(5),
            }
        }
        "pwl" => {
            need(2)?;
            if !a.len().is_multiple_of(2) {
                return Err(err(line, "PWL needs an even number of values"));
            }
            let pts: Vec<(f64, f64)> = a.chunks(2).map(|p| (p[0], p[1])).collect();
            if pts.windows(2).any(|w| w[1].0 < w[0].0) {
                return Err(err(line, "PWL time points must be non-decreasing"));
            }
            Waveform::Pwl(pts)
        }
        _ => unreachable!(),
    })
}

fn parse_tran(line: &Line, c: &mut Circuit) -> Result<(), ParseError> {
    let mut nums = Vec::new();
    let mut uic = false;
    for tok in &line.tokens[1..] {
        if tok == "uic" {
            uic = true;
        } else {
            nums.push(
                parse_value(tok)
                    .ok_or_else(|| err(line, format!("invalid .tran value '{}'", tok)))?,
            );
        }
    }
    if nums.len() < 2 || nums.len() > 4 {
        return Err(err(line, ".tran expects TSTEP TSTOP [TSTART [TMAX]] [UIC]"));
    }
    let spec = TranSpec {
        tstep: nums[0],
        tstop: nums[1],
        tstart: nums.get(2).copied().unwrap_or(0.0),
        tmax: nums.get(3).copied(),
        uic,
    };
    if spec.tstep <= 0.0 || spec.tstop <= 0.0 {
        return Err(err(line, ".tran TSTEP and TSTOP must be positive"));
    }
    if spec.tstart < 0.0 || spec.tstart >= spec.tstop {
        return Err(err(line, ".tran TSTART must be in [0, TSTOP)"));
    }
    c.tran = Some(spec);
    Ok(())
}

fn parse_dc(line: &Line, c: &mut Circuit) -> Result<(), ParseError> {
    let t = &line.tokens[1..];
    let usage = ".dc expects SRC START STOP STEP [SRC2 START2 STOP2 STEP2]";
    if t.len() != 4 && t.len() != 8 {
        return Err(err(line, usage));
    }
    let mut sweeps = Vec::new();
    for chunk in t.chunks(4) {
        let source = chunk[0].clone();
        if parse_value(&source).is_some() {
            return Err(err(line, usage));
        }
        let start = value(line, chunk.get(1), ".dc start value")?;
        let stop = value(line, chunk.get(2), ".dc stop value")?;
        let step = value(line, chunk.get(3), ".dc step")?;
        if step == 0.0 && start != stop {
            return Err(err(line, ".dc step must not be zero"));
        }
        sweeps.push(DcSweep {
            source,
            start,
            stop,
            step,
        });
    }
    let outer = if sweeps.len() == 2 {
        sweeps.pop()
    } else {
        None
    };
    let inner = sweeps.pop().unwrap();
    if outer.as_ref().is_some_and(|o| o.source == inner.source) {
        return Err(err(line, ".dc cannot sweep the same source twice"));
    }
    if c.dc.is_some() {
        c.warnings.push(format!(
            "line {}: only the last .dc line is used",
            line.number
        ));
    }
    c.dc = Some(DcSpec { inner, outer });
    Ok(())
}

/// Swept elements must exist and be sources or resistors. Checked after the
/// whole deck is read, since `.dc` may come before the elements.
fn check_dc(dc: &DcSpec, c: &Circuit, line: usize) -> Result<(), ParseError> {
    for s in std::iter::once(&dc.inner).chain(&dc.outer) {
        let fail = |message: String| ParseError { line, message };
        if s.source == "temp" {
            if s.values().iter().any(|&t| t <= -273.15) {
                return Err(fail(".dc TEMP sweep goes below absolute zero".to_string()));
            }
            continue;
        }
        let idx = c
            .element_index(&s.source)
            .ok_or_else(|| fail(format!(".dc source '{}' not found", s.source)))?;
        match c.elements[idx].kind {
            ElementKind::VoltageSource { .. } | ElementKind::CurrentSource { .. } => {}
            ElementKind::Resistor { .. } => {
                let vals = s.values();
                if vals.contains(&0.0) {
                    return Err(fail(format!(
                        ".dc sweep of '{}' reaches zero resistance",
                        s.source
                    )));
                }
            }
            _ => {
                return Err(fail(format!(
                    ".dc can only sweep V, I or R elements, not '{}'",
                    s.source
                )))
            }
        }
    }
    Ok(())
}

fn parse_ac(line: &Line, c: &mut Circuit) -> Result<(), ParseError> {
    let t = &line.tokens[1..];
    let usage = ".ac expects DEC|OCT|LIN N FSTART FSTOP";
    if t.len() != 4 {
        return Err(err(line, usage));
    }
    let spec = parse_sweep(line, t, ".ac", usage)?;
    if c.ac.is_some() {
        c.warnings.push(format!(
            "line {}: only the last .ac line is used",
            line.number
        ));
    }
    c.ac = Some(spec);
    Ok(())
}

/// The `DEC|OCT|LIN N FSTART FSTOP` frequency sweep of `.ac` and `.noise`
/// (`t` holds exactly those four tokens; `what` names the directive).
/// `.disto DEC|OCT|LIN N FSTART FSTOP [F2OVERF1]`.
fn parse_disto(line: &Line, c: &mut Circuit) -> Result<(), ParseError> {
    let usage = ".disto expects DEC|OCT|LIN N FSTART FSTOP [F2OVERF1]";
    let t = &line.tokens[1..];
    if t.len() < 4 || t.len() > 5 {
        return Err(err(line, usage));
    }
    let s = parse_sweep(line, &t[..4], ".disto", usage)?;
    let f2overf1 = match t.get(4) {
        Some(_) => {
            let r = value(line, t.get(4), ".disto F2OVERF1")?;
            if !(r > 0.0 && r < 1.0) {
                return Err(err(line, ".disto F2OVERF1 must lie between 0 and 1"));
            }
            Some(r)
        }
        None => None,
    };
    c.disto = Some(crate::analysis::disto::DistoSpec {
        variation: s.variation,
        points: s.points,
        fstart: s.fstart,
        fstop: s.fstop,
        f2overf1,
    });
    Ok(())
}

fn parse_sweep(line: &Line, t: &[String], what: &str, usage: &str) -> Result<AcSpec, ParseError> {
    let variation = match t[0].as_str() {
        "dec" => AcVariation::Dec,
        "oct" => AcVariation::Oct,
        "lin" => AcVariation::Lin,
        _ => return Err(err(line, usage)),
    };
    let n = value(line, t.get(1), &format!("{} number of points", what))?;
    if n < 1.0 || n.fract() != 0.0 || n > 1e7 {
        return Err(err(
            line,
            format!(
                "{} number of points must be a positive integer, not '{}'",
                what, t[1]
            ),
        ));
    }
    let fstart = value(line, t.get(2), &format!("{} start frequency", what))?;
    let fstop = value(line, t.get(3), &format!("{} stop frequency", what))?;
    if variation == AcVariation::Lin && fstart < 0.0 {
        return Err(err(
            line,
            format!("{} start frequency must not be negative", what),
        ));
    }
    if variation != AcVariation::Lin && fstart <= 0.0 {
        return Err(err(
            line,
            format!(
                "{} DEC and OCT sweeps need a positive start frequency",
                what
            ),
        ));
    }
    if fstop < fstart {
        return Err(err(
            line,
            format!(
                "{} stop frequency must not be below the start frequency",
                what
            ),
        ));
    }
    Ok(AcSpec {
        variation,
        points: n as usize,
        fstart,
        fstop,
    })
}

/// `.noise v(out[,ref]) src DEC|OCT|LIN N FSTART FSTOP [PTS_PER_SUMMARY]`
fn parse_noise(line: &Line, c: &mut Circuit) -> Result<(), ParseError> {
    let t = &line.tokens[1..];
    let usage = ".noise expects V(OUT[,REF]) SRC DEC|OCT|LIN N FSTART FSTOP [PTS_PER_SUMMARY]";
    if t.first().map(String::as_str) != Some("v") {
        return Err(err(line, usage));
    }
    let Some(kw) = t
        .iter()
        .position(|w| matches!(w.as_str(), "dec" | "oct" | "lin"))
    else {
        return Err(err(line, usage));
    };
    let (output, reference, input) = match &t[1..kw] {
        [o, s] => (o.clone(), None, s.clone()),
        [o, r, s] => (o.clone(), Some(r.clone()), s.clone()),
        _ => return Err(err(line, usage)),
    };
    let rest = &t[kw..];
    if rest.len() != 4 && rest.len() != 5 {
        return Err(err(line, usage));
    }
    let sweep = parse_sweep(line, &rest[..4], ".noise", usage)?;
    let points_per_summary = match rest.get(4) {
        None => None,
        Some(tok) => {
            let n = value(line, Some(tok), ".noise points per summary")?;
            if n < 0.0 || n.fract() != 0.0 {
                return Err(err(
                    line,
                    ".noise points per summary must be a non-negative integer",
                ));
            }
            Some(n as usize).filter(|&n| n > 0)
        }
    };
    let norm = |n: String| if n == "gnd" { "0".to_string() } else { n };
    if c.noise.is_some() {
        c.warnings.push(format!(
            "line {}: only the last .noise line is used",
            line.number
        ));
    }
    c.noise = Some(NoiseSpec {
        output: norm(output),
        reference: reference.map(norm).filter(|r| r != "0"),
        input,
        sweep,
        points_per_summary,
    });
    Ok(())
}

/// Read one output variable, `v a [b]` or `i src`, from the front of `t`.
/// A second node is taken only if it is not the start of the next variable
/// (`multi` is set for `.four`, which lists several).
fn parse_output_var(t: &[String], multi: bool) -> Option<(OutputVar, usize)> {
    let norm = |n: &String| {
        if n == "gnd" {
            "0".to_string()
        } else {
            n.clone()
        }
    };
    match t {
        [k, src, ..] if k == "i" => Some((
            OutputVar::Current {
                source: src.clone(),
            },
            2,
        )),
        [k, a, rest @ ..] if k == "v" => {
            let second = match rest.first() {
                Some(b) if !(multi && (b == "v" || b == "i")) => Some(b),
                _ => None,
            };
            match second {
                Some(b) if multi || rest.len() > 1 => Some((
                    OutputVar::Voltage {
                        pos: norm(a),
                        neg: Some(norm(b)).filter(|b| b != "0"),
                    },
                    3,
                )),
                _ => Some((
                    OutputVar::Voltage {
                        pos: norm(a),
                        neg: None,
                    },
                    2,
                )),
            }
        }
        _ => None,
    }
}

/// `.tf V(OUT[,REF])|I(VSRC) SRC`
fn parse_tf(line: &Line, c: &mut Circuit) -> Result<(), ParseError> {
    let t = &line.tokens[1..];
    let usage = ".tf expects V(OUT[,REF]) or I(VSRC), then the input source";
    let (output, used) = parse_output_var(t, false).ok_or_else(|| err(line, usage))?;
    if t.len() != used + 1 {
        return Err(err(line, usage));
    }
    if c.tf.is_some() {
        c.warnings.push(format!(
            "line {}: only the last .tf line is used",
            line.number
        ));
    }
    c.tf = Some(TfSpec {
        output,
        input: t[used].clone(),
    });
    Ok(())
}

/// `.pz IN+ IN- OUT+ OUT- VOL|CUR POL|ZER|PZ`
fn parse_pz(line: &Line, c: &mut Circuit) -> Result<(), ParseError> {
    let t = &line.tokens[1..];
    let usage = ".pz expects IN+ IN- OUT+ OUT- VOL|CUR POL|ZER|PZ";
    if t.len() != 6 {
        return Err(err(line, usage));
    }
    let input = match t[4].as_str() {
        "vol" => crate::circuit::PzInput::Voltage,
        "cur" => crate::circuit::PzInput::Current,
        _ => return Err(err(line, usage)),
    };
    let (poles, zeros) = match t[5].as_str() {
        "pol" => (true, false),
        "zer" => (false, true),
        "pz" => (true, true),
        _ => return Err(err(line, usage)),
    };
    let norm = |n: &String| {
        if n == "gnd" {
            "0".to_string()
        } else {
            n.clone()
        }
    };
    if c.pz.is_some() {
        c.warnings.push(format!(
            "line {}: only the last .pz line is used",
            line.number
        ));
    }
    c.pz = Some(crate::circuit::PzSpec {
        in_pos: norm(&t[0]),
        in_neg: norm(&t[1]),
        out_pos: norm(&t[2]),
        out_neg: norm(&t[3]),
        input,
        poles,
        zeros,
    });
    Ok(())
}

/// `.sens V(OUT[,REF])|I(VSRC) [AC DEC|OCT|LIN N FSTART FSTOP]`
fn parse_sens(line: &Line, c: &mut Circuit) -> Result<(), ParseError> {
    let t = &line.tokens[1..];
    let usage =
        ".sens expects V(OUT[,REF]) or I(VSRC), then optionally AC DEC|OCT|LIN N FSTART FSTOP";
    // `v(a) ac ...` and `v(a,b)` tokenize alike: `ac`/`dc` after the node
    // is the keyword.
    let kw = t
        .iter()
        .skip(2)
        .position(|w| w == "ac" || w == "dc")
        .map_or(t.len(), |k| k + 2);
    let (output, used) = parse_output_var(&t[..kw], true).ok_or_else(|| err(line, usage))?;
    if used != kw {
        return Err(err(line, usage));
    }
    let rest = &t[used..];
    let ac = match rest {
        [] => None,
        [kw, sweep @ ..] if kw == "ac" && sweep.len() == 4 => {
            Some(parse_sweep(line, sweep, ".sens", usage)?)
        }
        [kw] if kw == "dc" => None,
        _ => return Err(err(line, usage)),
    };
    if c.sens.is_some() {
        c.warnings.push(format!(
            "line {}: only the last .sens line is used",
            line.number
        ));
    }
    c.sens = Some(crate::circuit::SensSpec { output, ac });
    Ok(())
}

/// `.four FREQ OV1 [OV2 ...]`
fn parse_four(line: &Line, c: &mut Circuit) -> Result<(), ParseError> {
    let t = &line.tokens[1..];
    let usage = ".four expects FREQ and one or more V(NODE[,NODE]) or I(VSRC) outputs";
    let freq = value(line, t.first(), ".four fundamental frequency")?;
    if freq <= 0.0 {
        return Err(err(line, ".four fundamental frequency must be positive"));
    }
    let mut outputs = Vec::new();
    let mut k = 1;
    while k < t.len() {
        let (out, used) = parse_output_var(&t[k..], true).ok_or_else(|| err(line, usage))?;
        outputs.push(out);
        k += used;
    }
    if outputs.is_empty() {
        return Err(err(line, usage));
    }
    c.four.push(FourSpec { freq, outputs });
    Ok(())
}

/// The input source of `.noise` or `.tf` must be an independent V or I
/// source.
fn check_input_source(c: &Circuit, name: &str, what: &str) -> Result<(), String> {
    let idx = c
        .element_index(name)
        .ok_or_else(|| format!("{} input source '{}' not found", what, name))?;
    match c.elements[idx].kind {
        ElementKind::VoltageSource { .. } | ElementKind::CurrentSource { .. } => Ok(()),
        _ => Err(format!(
            "{} input '{}' must be an independent V or I source",
            what, name
        )),
    }
}

/// Nodes of a `v(...)` output must exist; `i(...)` must name a voltage
/// source.
fn check_output(c: &Circuit, out: &OutputVar, what: &str) -> Result<(), String> {
    match out {
        OutputVar::Voltage { pos, neg } => {
            for node in std::iter::once(pos).chain(neg) {
                if !c.node_index.contains_key(node.as_str()) {
                    return Err(format!("{} output node '{}' not found", what, node));
                }
            }
            Ok(())
        }
        OutputVar::Current { source } => match c.element_index(source).map(|i| &c.elements[i].kind)
        {
            Some(ElementKind::VoltageSource { .. }) => Ok(()),
            Some(_) => Err(format!(
                "{} output i({}) must be the current of a voltage source",
                what, source
            )),
            None => Err(format!("{} output source '{}' not found", what, source)),
        },
    }
}

fn parse_ic(line: &Line, c: &mut Circuit) -> Result<(), ParseError> {
    for (node, v) in node_values(line, c, ".ic")? {
        c.initial_conditions.retain(|&(n, _)| n != node);
        c.initial_conditions.push((node, v));
    }
    Ok(())
}

/// `.nodeset V(node)=value ...`: initial guesses that hold the nodes while
/// the operating point is first set up, as ngspice does.
fn parse_nodeset(line: &Line, c: &mut Circuit) -> Result<(), ParseError> {
    for (node, v) in node_values(line, c, ".nodeset")? {
        c.nodesets.retain(|&(n, _)| n != node);
        c.nodesets.push((node, v));
    }
    Ok(())
}

/// The `V(node)=value` entries of `.ic` or `.nodeset` (ground is skipped).
fn node_values(
    line: &Line,
    c: &mut Circuit,
    what: &str,
) -> Result<Vec<(crate::circuit::NodeId, f64)>, ParseError> {
    // Tokens look like: v node = value [v node = value ...]
    let t = &line.tokens[1..];
    let usage = format!("{} expects V(node)=value entries", what);
    if !t.len().is_multiple_of(4) {
        return Err(err(line, usage));
    }
    let mut out = Vec::new();
    for chunk in t.chunks(4) {
        if chunk[0] != "v" || chunk[2] != "=" {
            return Err(err(line, usage));
        }
        let node = c.node(&chunk[1]);
        let v = value(line, Some(&chunk[3]), "node voltage")?;
        if node != 0 {
            out.push((node, v));
        }
    }
    Ok(out)
}

/// `.temp T1 [T2 ...]` (Celsius). ngspice repeats the analyses at each
/// temperature; only the first is simulated here, with a warning.
fn parse_temp(line: &Line, c: &mut Circuit) -> Result<(), ParseError> {
    let t = &line.tokens[1..];
    let first = value(line, t.first(), ".temp value")?;
    if first <= -273.15 {
        return Err(err(line, ".temp is below absolute zero"));
    }
    c.options.temp = first + crate::devices::temp::CELSIUS0;
    if t.len() > 1 {
        c.warnings.push(format!(
            "line {}: only the first .temp value ({}) is simulated",
            line.number, t[0]
        ));
    }
    Ok(())
}

fn parse_options(line: &Line, c: &mut Circuit) {
    let t = &line.tokens[1..];
    let mut i = 0;
    while i < t.len() {
        let has_value = t.get(i + 1).map(String::as_str) == Some("=");
        let name = t[i].as_str();
        if name == "method" && has_value {
            match t.get(i + 2).map(String::as_str) {
                Some("trap") | Some("trapezoidal") => c.method = Method::Trapezoidal,
                Some("gear") => c.method = Method::Gear,
                Some("euler") | Some("be") => c.method = Method::BackwardEuler,
                other => c.warnings.push(format!(
                    "line {}: unknown integration method {:?}, using trapezoidal",
                    line.number, other
                )),
            }
            i += 3;
            continue;
        }
        if name == "interp" && !has_value {
            c.options.interp = true;
            i += 1;
            continue;
        }
        if name == "trytocompact" {
            // A flag, also written `trytocompact=1` (or `=0` for off).
            let on = !has_value || t.get(i + 2).and_then(|v| parse_value(v)) != Some(0.0);
            c.options.try_to_compact = on;
            i += if has_value { 3 } else { 1 };
            continue;
        }
        if (name == "sparse" || name == "dense") && !has_value {
            c.options.solver = if name == "dense" {
                crate::linalg::Solver::Dense
            } else {
                crate::linalg::Solver::Sparse
            };
            i += 1;
            continue;
        }
        if (name == "temp" || name == "tnom") && has_value {
            let raw = t.get(i + 2).map(String::as_str).unwrap_or("");
            match parse_value(raw) {
                Some(v) if v.is_finite() && v > -273.15 => {
                    let k = v + crate::devices::temp::CELSIUS0;
                    if name == "temp" {
                        c.options.temp = k;
                    } else {
                        c.options.tnom = k;
                    }
                }
                _ => c.warnings.push(format!(
                    "line {}: invalid value '{}' for option '{}' ignored",
                    line.number, raw, name
                )),
            }
            i += 3;
            continue;
        }
        // Options that only affect ngspice's printed output or bookkeeping.
        const QUIET: &[&str] = &[
            "post",
            "probe",
            "nomod",
            "nopage",
            "acct",
            "noacct",
            "list",
            "node",
            "opts",
            "keepopinfo",
            "savecurrents",
            "numdgt",
            "norefvalue",
            "noinit",
            "nonode",
            "warn",
            "ingold",
            "brief",
            "ptrace",
            "gui",
            "nosubckt",
            "klu",
            "spice",
        ];
        if QUIET.contains(&name) {
            i += if has_value { 3 } else { 1 };
            continue;
        }
        let numeric = matches!(
            name,
            "reltol"
                | "abstol"
                | "vntol"
                | "chgtol"
                | "trtol"
                | "itl4"
                | "maxord"
                | "xmu"
                | "gmin"
                | "itl1"
                | "itl2"
                | "defl"
                | "defw"
                | "defad"
                | "defas"
        );
        if numeric && has_value {
            let raw = t.get(i + 2).map(String::as_str).unwrap_or("");
            let zero_ok = matches!(name, "xmu" | "defad" | "defas");
            match parse_value(raw) {
                Some(v) if v.is_finite() && (v > 0.0 || (zero_ok && v == 0.0)) => {
                    let o = &mut c.options;
                    match name {
                        "reltol" => o.reltol = v,
                        "abstol" => o.abstol = v,
                        "vntol" => o.vntol = v,
                        "chgtol" => o.chgtol = v,
                        "trtol" => o.trtol = v,
                        "itl4" => o.itl4 = (v.round() as usize).max(1),
                        "xmu" => o.xmu = v.min(0.5),
                        "gmin" => o.gmin = v,
                        "itl1" => o.itl1 = Some((v.round() as usize).max(1)),
                        "itl2" => o.itl2 = (v.round() as usize).max(1),
                        "defl" => o.defl = v,
                        "defw" => o.defw = v,
                        "defad" => o.defad = v,
                        "defas" => o.defas = v,
                        _ => o.maxord = (v.round() as usize).clamp(1, 6),
                    }
                }
                _ => c.warnings.push(format!(
                    "line {}: invalid value '{}' for option '{}' ignored",
                    line.number, raw, name
                )),
            }
            i += 3;
            continue;
        }
        c.warnings
            .push(format!("line {}: option '{}' ignored", line.number, t[i]));
        // Skip "name = value" as a unit.
        i += if has_value { 3 } else { 1 };
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_rc_deck() {
        let deck = "RC test\n\
            * a comment\n\
            V1 in 0 PULSE(0 5 1u 1n 1n 10u 20u) ; inline\n\
            R1 in OUT 1k\n\
            C1 out 0 1n IC=0\n\
            .tran 10n 50u\n\
            .end\n\
            R2 ignored 0 1\n";
        let c = parse(deck).unwrap();
        assert_eq!(c.title, "RC test");
        assert_eq!(c.elements.len(), 3);
        assert_eq!(c.num_nodes(), 3); // 0, in, out
        let tran = c.tran.unwrap();
        assert_eq!(tran.tstep, 10e-9);
        assert!(!tran.uic);
        match &c.elements[2].kind {
            ElementKind::Capacitor { c, ic } => {
                assert!((c - 1e-9).abs() < 1e-21);
                assert_eq!(*ic, Some(0.0));
            }
            k => panic!("unexpected {:?}", k),
        }
    }

    #[test]
    fn continuation_and_control_blocks() {
        let deck = "title\n\
            V1 a 0 PWL(0 0\n\
            + 1m 1 2m 1)\n\
            R1 a gnd 1\n\
            .control\n\
            run\n\
            plot v(a)\n\
            .endc\n\
            .tran 1u 2m UIC\n";
        let c = parse(deck).unwrap();
        assert_eq!(c.num_nodes(), 2);
        assert_eq!(
            c.elements[0].kind,
            ElementKind::VoltageSource {
                wave: Waveform::Pwl(vec![(0.0, 0.0), (1e-3, 1.0), (2e-3, 1.0)]),
                ac: None,
                dc: None,
            }
        );
        assert!(c.tran.unwrap().uic);
    }

    #[test]
    fn dc_source_forms() {
        let c = parse("t\nV1 a 0 5\nV2 b 0 DC 3 AC 1\nI1 a b dc=2\n").err();
        // "dc=2" is not valid SPICE for sources
        assert!(c.is_some());
        let c = parse("t\nV1 a 0 5\nV2 b 0 DC 3 AC 1 0\n").unwrap();
        assert_eq!(
            c.elements[1].kind,
            ElementKind::VoltageSource {
                wave: Waveform::Dc(3.0),
                ac: Some(AcPhasor {
                    mag: 1.0,
                    phase: 0.0
                }),
                dc: None,
            }
        );
        let c = parse("t\nV1 a 0 AC\nI1 a 0 SIN(0 1 1k) AC 2m -90\nV2 b 0 1\n").unwrap();
        let ac = |k: usize| match c.elements[k].kind {
            ElementKind::VoltageSource { ac, .. } | ElementKind::CurrentSource { ac, .. } => ac,
            _ => unreachable!(),
        };
        assert_eq!(
            ac(0),
            Some(AcPhasor {
                mag: 1.0,
                phase: 0.0
            })
        );
        assert_eq!(
            ac(1),
            Some(AcPhasor {
                mag: 2e-3,
                phase: -90.0
            })
        );
        assert_eq!(ac(2), None);
    }

    #[test]
    fn ac_directive() {
        let c = parse("t\nV1 a 0 AC 1\nR1 a 0 1\n.ac dec 10 1 1meg\n").unwrap();
        assert_eq!(
            c.ac,
            Some(AcSpec {
                variation: AcVariation::Dec,
                points: 10,
                fstart: 1.0,
                fstop: 1e6
            })
        );
        for bad in [
            ".ac dec 10 0 1k",
            ".ac oct 0 1 1k",
            ".ac lin 2.5 1 1k",
            ".ac lin 10 1k 1",
            ".ac log 10 1 1k",
            ".ac dec 10 1",
        ] {
            assert!(
                parse(&format!("t\nR1 a 0 1\n{}\n", bad)).is_err(),
                "{}",
                bad
            );
        }
    }

    #[test]
    fn ic_directive() {
        let c = parse("t\nR1 a 0 1\n.ic v(a)=2.5 V(b)=1\n").unwrap();
        assert_eq!(c.initial_conditions, vec![(1, 2.5), (2, 1.0)]);
    }

    #[test]
    fn dc_directive() {
        let c =
            parse("t\n.dc V1 0 5 0.5 i2 1m 2m 0.5m\nV1 a 0 1\nI2 0 a 0\nR1 a 0 1k\n.op\n").unwrap();
        assert!(c.op);
        let dc = c.dc.unwrap();
        assert_eq!(dc.inner.source, "v1");
        assert_eq!(
            (dc.inner.start, dc.inner.stop, dc.inner.step),
            (0.0, 5.0, 0.5)
        );
        assert_eq!(dc.outer.unwrap().source, "i2");

        let e = parse("t\nR1 a 0 1\n.dc v9 0 1 0.1\n").unwrap_err();
        assert_eq!(e.line, 3);
        assert!(e.message.contains("not found"));
        assert!(parse("t\nC1 a 0 1\n.dc c1 0 1 0.1\n").is_err());
        assert!(parse("t\nV1 a 0 1\nR1 a 0 1\n.dc v1 0 1\n").is_err());
        assert!(parse("t\nV1 a 0 1\nR1 a 0 1\n.dc v1 0 1 0\n").is_err());
        assert!(parse("t\nV1 a 0 1\nR1 a 0 1\n.dc r1 -1 1 1\n").is_err());
        assert!(parse("t\nV1 a 0 1\nR1 a 0 1\n.dc r1 1k 2k 100\n").is_ok());
    }

    #[test]
    fn temperature_directives() {
        let c = parse(
            "t\nV1 a 0 1\nR1 a 0 1k tc1=1e-2 tc2=1e-4\nR2 a 0 2k temp=127 tc1=1e-3\n\
             .temp 77\n.options tnom=17\n",
        )
        .unwrap();
        assert!((c.options.temp - 350.15).abs() < 1e-9);
        assert!((c.options.tnom - 290.15).abs() < 1e-9);
        let r = |n: &str| match c.elements[c.element_index(n).unwrap()].kind {
            ElementKind::Resistor { r } => r,
            _ => unreachable!(),
        };
        // dT = 77 - 17 = 60 and 127 - 17 = 110.
        assert!((r("r1") - 1e3 * (1.0 + 0.6 + 0.36)).abs() < 1e-9);
        assert!((r("r2") - 2e3 * 1.11).abs() < 1e-9);
        let e = parse("t\nV1 a 0 1\nR1 a 0 1\n.temp -300\n").unwrap_err();
        assert!(e.message.contains("absolute zero"), "{}", e.message);
        let c = parse("t\nV1 a 0 1\nR1 a 0 1\n.dc temp 0 100 50\n").unwrap();
        assert_eq!(c.dc.unwrap().inner.source, "temp");
    }

    #[test]
    fn nodeset_and_off() {
        let c = parse(
            "t\nV1 a 0 1\nR1 a b 1k\nD1 b 0 dm OFF\n.model dm d\n\
             .nodeset v(b)=0.5 v(a)=1\n.nodeset v(b)=0.6\n.op\n",
        )
        .unwrap();
        let b = c.node_index["b"];
        assert_eq!(c.nodesets.len(), 2);
        assert!(c.nodesets.contains(&(b, parse_value("0.6").unwrap())));
        assert!(c.devices[0].off);
        assert!(parse("t\nR1 a 0 1\n.nodeset a=1\n").is_err());
    }

    #[test]
    fn options_set_tolerances() {
        let c = parse(
            "t\nR1 a 0 1\n.options reltol=1e-4 ABSTOL=1p vntol = 1u chgtol=1e-15\n\
             + trtol=1 itl4=20 maxord=1 xmu=0.4 interp gmin=1e-10 method=gear\n\
             + itl1=300 itl2=20 defl=2u defw=3u post bogus=1\n",
        )
        .unwrap();
        let o = c.options;
        assert_eq!((o.reltol, o.abstol, o.vntol), (1e-4, 1e-12, 1e-6));
        assert_eq!((o.chgtol, o.trtol), (1e-15, 1.0));
        assert_eq!((o.itl4, o.maxord, o.interp, o.xmu), (20, 1, true, 0.4));
        assert_eq!((o.gmin, o.itl1, o.itl2), (1e-10, Some(300), 20));
        assert_eq!((o.defl, o.defw), (2e-6, 3e-6));
        assert_eq!(c.method, Method::Gear);
        assert_eq!(c.warnings.len(), 1, "{:?}", c.warnings);
        assert!(c.warnings[0].contains("bogus"));
        let c = parse("t\nR1 a 0 1\n.options method=euler maxord=9\n").unwrap();
        assert_eq!(c.method, Method::BackwardEuler);
        assert_eq!(c.options.maxord, 6);

        let c = parse("t\nR1 a 0 1\n.options reltol=abc\n").unwrap();
        assert_eq!(c.options.reltol, 1e-3);
        assert!(c.warnings[0].contains("invalid value"));
    }

    #[test]
    fn errors_have_line_numbers() {
        let e = parse("t\nR1 a 0 1\nQ1 c b e mod\n").unwrap_err();
        assert_eq!(e.line, 3);
        let e = parse("t\nR1 a 0 abc\n").unwrap_err();
        assert_eq!(e.line, 2);
    }
}
