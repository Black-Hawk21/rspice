//! Parser for a subset of the SPICE3 / ngspice netlist format.
//!
//! Supported:
//! - first line is the title; `*` comment lines; `;` and ` $ ` inline comments;
//!   `+` continuation lines; everything is case-insensitive
//! - elements: `R`, `C` (`IC=`), `L` (`IC=`), `V`, `I` with `DC`, `PULSE`,
//!   `SIN`, `EXP`, `PWL` (an `AC` spec is accepted and ignored)
//! - directives: `.tran TSTEP TSTOP [TSTART [TMAX]] [UIC]`, `.op`,
//!   `.dc SRC START STOP STEP [SRC2 START2 STOP2 STEP2]`,
//!   `.ic V(node)=value ...`, `.options method=trap|gear`, `.end`
//! - `.control` ... `.endc` blocks, `.print`, `.plot`, `.save`, `.probe`,
//!   `.title`, and `.width` are skipped so ngspice decks run unchanged.

use crate::circuit::{Circuit, DcSpec, DcSweep, Element, ElementKind, Method, TranSpec, Waveform};
use crate::units::parse_value;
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
    let mut circuit = Circuit::default();
    let mut raw = text.lines().enumerate();

    if let Some((_, title)) = raw.next() {
        circuit.title = title.trim().to_string();
    }

    // Join continuation lines and strip comments.
    let mut logical: Vec<(usize, String)> = Vec::new();
    for (idx, line) in raw {
        let line = strip_comment(line);
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('*') {
            continue;
        }
        if let Some(rest) = trimmed.strip_prefix('+') {
            match logical.last_mut() {
                Some((_, prev)) => {
                    prev.push(' ');
                    prev.push_str(rest);
                }
                None => {
                    return Err(ParseError {
                        line: idx + 1,
                        message: "continuation line with nothing to continue".into(),
                    })
                }
            }
        } else {
            logical.push((idx + 1, trimmed.to_string()));
        }
    }

    let mut in_control = false;
    let mut dc_line = 0;
    for (number, text) in logical {
        let line = Line {
            number,
            tokens: tokenize(&text),
        };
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
                ".ic" => parse_ic(&line, &mut circuit)?,
                ".options" | ".option" | ".opt" => parse_options(&line, &mut circuit),
                ".print" | ".plot" | ".save" | ".probe" | ".title" | ".width" => {}
                other => circuit.warnings.push(format!(
                    "line {}: directive '{}' is not supported and was ignored",
                    number, other
                )),
            }
            continue;
        }
        parse_element(&line, &mut circuit)?;
    }

    let mut seen = std::collections::HashSet::new();
    for e in &circuit.elements {
        if !seen.insert(e.name.clone()) {
            return Err(ParseError {
                line: 0,
                message: format!("duplicate element name '{}'", e.name),
            });
        }
    }
    if let Some(dc) = &circuit.dc {
        check_dc(dc, &circuit, dc_line)?;
    }
    Ok(circuit)
}

fn strip_comment(line: &str) -> &str {
    let mut end = line.len();
    if let Some(i) = line.find(';') {
        end = end.min(i);
    }
    if let Some(i) = line.find(" $ ") {
        end = end.min(i);
    }
    if let Some(i) = line.find("\t$ ") {
        end = end.min(i);
    }
    &line[..end]
}

/// Lowercase and split into tokens. Parentheses and commas are separators and
/// `=` becomes its own token, so `PULSE(0 1 1n)` and `IC = 2` tokenize cleanly.
fn tokenize(text: &str) -> Vec<String> {
    let mut s = String::with_capacity(text.len() + 8);
    for c in text.chars() {
        match c {
            '(' | ')' | ',' => s.push(' '),
            '=' => s.push_str(" = "),
            c => s.push(c.to_ascii_lowercase()),
        }
    }
    s.split_whitespace().map(str::to_string).collect()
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

fn parse_element(line: &Line, c: &mut Circuit) -> Result<(), ParseError> {
    let t = &line.tokens;
    let name = t[0].clone();
    if t.len() < 3 {
        return Err(err(line, format!("element '{}' needs two nodes", name)));
    }
    let letter = name.as_bytes()[0];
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
        b'r' => {
            let r = value(line, rest.first(), "resistance")?;
            if r == 0.0 {
                return Err(err(
                    line,
                    format!("resistor '{}' has zero resistance", name),
                ));
            }
            ElementKind::Resistor { r }
        }
        b'c' => {
            let cap = value(line, rest.first(), "capacitance")?;
            ElementKind::Capacitor {
                c: cap,
                ic: keyword_value(line, &rest[1..], "ic")?,
            }
        }
        b'l' => {
            let l = value(line, rest.first(), "inductance")?;
            if l == 0.0 {
                return Err(err(
                    line,
                    format!("inductor '{}' has zero inductance", name),
                ));
            }
            ElementKind::Inductor {
                l,
                ic: keyword_value(line, &rest[1..], "ic")?,
            }
        }
        b'v' => ElementKind::VoltageSource {
            wave: parse_source(line, rest)?,
        },
        b'i' => ElementKind::CurrentSource {
            wave: parse_source(line, rest)?,
        },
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

/// Find `key = value` among trailing tokens; reject anything unrecognised.
fn keyword_value(line: &Line, toks: &[String], key: &str) -> Result<Option<f64>, ParseError> {
    let mut out = None;
    let mut i = 0;
    while i < toks.len() {
        if toks[i] == key && toks.get(i + 1).map(String::as_str) == Some("=") {
            out = Some(value(line, toks.get(i + 2), key)?);
            i += 3;
        } else {
            return Err(err(line, format!("unexpected parameter '{}'", toks[i])));
        }
    }
    Ok(out)
}

fn parse_source(line: &Line, toks: &[String]) -> Result<Waveform, ParseError> {
    let mut dc: Option<f64> = None;
    let mut wave: Option<Waveform> = None;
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
                // AC magnitude and optional phase: not used in transient.
                i += 1;
                let mut n = 0;
                while i < toks.len() && n < 2 && is_num(&toks[i]) {
                    i += 1;
                    n += 1;
                }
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
    Ok(wave.unwrap_or(Waveform::Dc(dc.unwrap_or(0.0))))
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
        if source == "temp" {
            return Err(err(line, ".dc TEMP sweeps are not supported"));
        }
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

fn parse_ic(line: &Line, c: &mut Circuit) -> Result<(), ParseError> {
    // Tokens look like: v node = value [v node = value ...]
    let t = &line.tokens[1..];
    if !t.len().is_multiple_of(4) {
        return Err(err(line, ".ic expects V(node)=value entries"));
    }
    for chunk in t.chunks(4) {
        if chunk[0] != "v" || chunk[2] != "=" {
            return Err(err(line, ".ic expects V(node)=value entries"));
        }
        let node = c.node(&chunk[1]);
        let v = value(line, Some(&chunk[3]), "initial voltage")?;
        c.initial_conditions.push((node, v));
    }
    Ok(())
}

fn parse_options(line: &Line, c: &mut Circuit) {
    let t = &line.tokens[1..];
    let mut i = 0;
    while i < t.len() {
        if t[i] == "method" && t.get(i + 1).map(String::as_str) == Some("=") {
            match t.get(i + 2).map(String::as_str) {
                Some("trap") | Some("trapezoidal") => c.method = Method::Trapezoidal,
                Some("gear") | Some("euler") | Some("be") => c.method = Method::BackwardEuler,
                other => c.warnings.push(format!(
                    "line {}: unknown integration method {:?}, using trapezoidal",
                    line.number, other
                )),
            }
            i += 3;
        } else {
            c.warnings
                .push(format!("line {}: option '{}' ignored", line.number, t[i]));
            // Skip "name = value" as a unit.
            i += if t.get(i + 1).map(String::as_str) == Some("=") {
                3
            } else {
                1
            };
        }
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
                wave: Waveform::Pwl(vec![(0.0, 0.0), (1e-3, 1.0), (2e-3, 1.0)])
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
                wave: Waveform::Dc(3.0)
            }
        );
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
    fn errors_have_line_numbers() {
        let e = parse("t\nR1 a 0 1\nQ1 c b e mod\n").unwrap_err();
        assert_eq!(e.line, 3);
        let e = parse("t\nR1 a 0 abc\n").unwrap_err();
        assert_eq!(e.line, 2);
    }
}
