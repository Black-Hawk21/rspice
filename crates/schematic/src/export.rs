//! Connectivity extraction and netlist generation.
//!
//! Connection rules, the same as most schematic editors:
//! - a wire connects its two endpoints;
//! - a pin, wire endpoint or label that lies anywhere on a wire (a "T") joins
//!   that wire's net, but two wires that merely cross do not connect;
//! - pins at the same grid point are connected;
//! - labels with the same name (case-insensitive) are connected; a label
//!   named `0` or `gnd`, and every ground symbol, is node `0`.
//!
//! Nets are numbered in the order their first pin appears in the component
//! list, so moving or rotating the whole sheet does not change the netlist.

use crate::model::{Device, IntegrationMethod, Pt, Schematic, Source};
use crate::value::{is_valid_node_name, parse_spice_number};
use std::collections::{BTreeSet, HashMap};
use std::fmt::Write as _;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Severity {
    Error,
    Warning,
}

/// What a diagnostic is about, so an editor can highlight it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Subject {
    Sheet,
    Component(usize),
    Wire(usize),
    Label(usize),
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Diagnostic {
    pub severity: Severity,
    pub subject: Subject,
    pub message: String,
}

impl std::fmt::Display for Diagnostic {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let s = match self.severity {
            Severity::Error => "error",
            Severity::Warning => "warning",
        };
        write!(f, "{}: {}", s, self.message)
    }
}

/// Which net every pin, wire and label belongs to.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Connectivity {
    /// Net names indexed by net id; id 0 is ground (`"0"`).
    pub net_names: Vec<String>,
    /// `component_nets[c][p]` is the net of pin `p` of component `c`.
    pub component_nets: Vec<Vec<usize>>,
    pub wire_nets: Vec<usize>,
    pub label_nets: Vec<usize>,
    /// Points where three or more connections meet (drawn as dots).
    pub junctions: Vec<Pt>,
}

impl Connectivity {
    /// Name of the net at grid point `p`, if anything connectable is there.
    pub fn net_at(&self, s: &Schematic, p: Pt) -> Option<&str> {
        for (c, comp) in s.components.iter().enumerate() {
            if let Some(k) = comp.pins().iter().position(|&q| q == p) {
                return Some(&self.net_names[self.component_nets[c][k]]);
            }
        }
        for (w, wire) in s.wires.iter().enumerate() {
            if wire.contains(p) {
                return Some(&self.net_names[self.wire_nets[w]]);
            }
        }
        None
    }
}

/// Result of converting a schematic.
#[derive(Debug, Clone)]
pub struct Export {
    /// The netlist, or `None` if there are errors.
    pub netlist: Option<String>,
    pub connectivity: Connectivity,
    pub diagnostics: Vec<Diagnostic>,
}

impl Export {
    pub fn errors(&self) -> impl Iterator<Item = &Diagnostic> {
        self.diagnostics
            .iter()
            .filter(|d| d.severity == Severity::Error)
    }

    pub fn warnings(&self) -> impl Iterator<Item = &Diagnostic> {
        self.diagnostics
            .iter()
            .filter(|d| d.severity == Severity::Warning)
    }
}

struct UnionFind(Vec<usize>);

impl UnionFind {
    fn add(&mut self) -> usize {
        self.0.push(self.0.len());
        self.0.len() - 1
    }
    fn find(&mut self, mut x: usize) -> usize {
        while self.0[x] != x {
            self.0[x] = self.0[self.0[x]];
            x = self.0[x];
        }
        x
    }
    fn union(&mut self, a: usize, b: usize) {
        let (a, b) = (self.find(a), self.find(b));
        if a != b {
            self.0[b.max(a)] = a.min(b);
        }
    }
}

fn is_ground_name(name: &str) -> bool {
    name == "0" || name == "gnd"
}

/// Work out the nets of a schematic and emit the netlist.
pub fn export(s: &Schematic) -> Export {
    let mut diags = Vec::new();
    let conn = connectivity(s, &mut diags);
    check_elements(s, &conn, &mut diags);
    // Always written, so that every bad value is reported in one go; the
    // text is only handed out if nothing at all is wrong.
    let text = write_netlist(s, &conn, &mut diags);
    let netlist = (!diags.iter().any(|d| d.severity == Severity::Error)).then_some(text);
    Export {
        netlist,
        connectivity: conn,
        diagnostics: diags,
    }
}

fn connectivity(s: &Schematic, diags: &mut Vec<Diagnostic>) -> Connectivity {
    let mut uf = UnionFind(Vec::new());
    let ground = uf.add();
    let mut points: HashMap<Pt, usize> = HashMap::new();
    let mut intern = |uf: &mut UnionFind, p: Pt| *points.entry(p).or_insert_with(|| uf.add());

    let comp_pins: Vec<Vec<Pt>> = s.components.iter().map(|c| c.pins()).collect();
    let pin_ids: Vec<Vec<usize>> = comp_pins
        .iter()
        .map(|ps| ps.iter().map(|&p| intern(&mut uf, p)).collect())
        .collect();
    let wire_ids: Vec<(usize, usize)> = s
        .wires
        .iter()
        .map(|w| (intern(&mut uf, w.a), intern(&mut uf, w.b)))
        .collect();
    let label_ids: Vec<usize> = s.labels.iter().map(|l| intern(&mut uf, l.pos)).collect();

    // Wires join their endpoints and anything lying on them.
    let all_points: Vec<(Pt, usize)> = points.iter().map(|(&p, &i)| (p, i)).collect();
    for (w, &(a, b)) in s.wires.iter().zip(&wire_ids) {
        uf.union(a, b);
        for &(p, id) in &all_points {
            if w.contains_interior(p) {
                uf.union(a, id);
            }
        }
    }
    // Ground symbols.
    for (c, comp) in s.components.iter().enumerate() {
        if comp.device == Device::Ground {
            uf.union(ground, pin_ids[c][0]);
        }
    }
    // Labels: same name means same net.
    let mut label_names: HashMap<String, usize> = HashMap::new();
    for (l, label) in s.labels.iter().enumerate() {
        let name = label.name.trim().to_ascii_lowercase();
        if name.is_empty() {
            diags.push(Diagnostic {
                severity: Severity::Error,
                subject: Subject::Label(l),
                message: "net label has no name".into(),
            });
            continue;
        }
        if !is_valid_node_name(&name) {
            diags.push(Diagnostic {
                severity: Severity::Error,
                subject: Subject::Label(l),
                message: format!(
                    "net label '{}' may only contain letters, digits, '_', '-' and '.'",
                    label.name
                ),
            });
            continue;
        }
        let virt = if is_ground_name(&name) {
            ground
        } else {
            *label_names.entry(name).or_insert_with(|| uf.add())
        };
        uf.union(virt, label_ids[l]);
    }

    // Number the nets: ground first, then in order of first appearance.
    let mut net_of_root: HashMap<usize, usize> = HashMap::new();
    let ground_root = uf.find(ground);
    net_of_root.insert(ground_root, 0);
    let mut net_id = |uf: &mut UnionFind, id: usize| {
        let r = uf.find(id);
        let n = net_of_root.len();
        *net_of_root.entry(r).or_insert(n)
    };
    let component_nets: Vec<Vec<usize>> = pin_ids
        .iter()
        .map(|ids| ids.iter().map(|&i| net_id(&mut uf, i)).collect())
        .collect();
    let wire_nets: Vec<usize> = wire_ids.iter().map(|&(a, _)| net_id(&mut uf, a)).collect();
    let label_nets: Vec<usize> = label_ids.iter().map(|&i| net_id(&mut uf, i)).collect();
    let num_nets = net_of_root.len();

    // Names: labels win, otherwise n1, n2, ... avoiding label names.
    let mut labels_on: Vec<BTreeSet<String>> = vec![BTreeSet::new(); num_nets];
    for (l, label) in s.labels.iter().enumerate() {
        let name = label.name.trim().to_ascii_lowercase();
        if !name.is_empty() && is_valid_node_name(&name) {
            labels_on[label_nets[l]].insert(name);
        }
    }
    let used: BTreeSet<String> = labels_on.iter().flatten().cloned().collect();
    let mut counter = 0;
    let mut net_names = Vec::with_capacity(num_nets);
    for (n, names) in labels_on.iter().enumerate() {
        if n == 0 {
            let other: Vec<&String> = names.iter().filter(|x| !is_ground_name(x)).collect();
            if !other.is_empty() {
                diags.push(Diagnostic {
                    severity: Severity::Warning,
                    subject: Subject::Sheet,
                    message: format!(
                        "net label(s) {} are on the ground net, which is always called 0",
                        quoted(other.iter().map(|s| s.as_str()))
                    ),
                });
            }
            net_names.push("0".to_string());
        } else if let Some(first) = names.iter().next() {
            if names.len() > 1 {
                diags.push(Diagnostic {
                    severity: Severity::Warning,
                    subject: Subject::Sheet,
                    message: format!(
                        "net labels {} are connected to each other; the net is called '{}'",
                        quoted(names.iter().map(|s| s.as_str())),
                        first
                    ),
                });
            }
            net_names.push(first.clone());
        } else {
            let name = loop {
                counter += 1;
                let cand = format!("n{}", counter);
                if !used.contains(&cand) {
                    break cand;
                }
            };
            net_names.push(name);
        }
    }

    // Junction dots.
    let mut degree: HashMap<Pt, (usize, bool)> = HashMap::new();
    for pins in &comp_pins {
        for &p in pins {
            degree.entry(p).or_default().0 += 1;
        }
    }
    for w in &s.wires {
        for p in [w.a, w.b] {
            let e = degree.entry(p).or_default();
            e.0 += 1;
            e.1 = true;
        }
    }
    let pts: Vec<Pt> = degree.keys().copied().collect();
    for w in &s.wires {
        for &p in &pts {
            if w.contains_interior(p) {
                let e = degree.get_mut(&p).unwrap();
                e.0 += 2;
                e.1 = true;
            }
        }
    }
    let mut junctions: Vec<Pt> = degree
        .into_iter()
        .filter(|&(_, (d, wire))| d >= 3 && wire)
        .map(|(p, _)| p)
        .collect();
    junctions.sort();

    // Labels that touch nothing.
    for (l, label) in s.labels.iter().enumerate() {
        let touches = comp_pins.iter().flatten().any(|&p| p == label.pos)
            || s.wires.iter().any(|w| w.contains(label.pos));
        if !touches {
            diags.push(Diagnostic {
                severity: Severity::Warning,
                subject: Subject::Label(l),
                message: format!(
                    "net label '{}' is not attached to a wire or pin",
                    label.name
                ),
            });
        }
    }

    Connectivity {
        net_names,
        component_nets,
        wire_nets,
        label_nets,
        junctions,
    }
}

fn quoted<'a>(names: impl Iterator<Item = &'a str>) -> String {
    names
        .map(|n| format!("'{}'", n))
        .collect::<Vec<_>>()
        .join(", ")
}

fn check_elements(s: &Schematic, conn: &Connectivity, diags: &mut Vec<Diagnostic>) {
    let elements: Vec<usize> = (0..s.components.len())
        .filter(|&c| s.components[c].device != Device::Ground)
        .collect();
    if elements.is_empty() {
        diags.push(Diagnostic {
            severity: Severity::Error,
            subject: Subject::Sheet,
            message: "the schematic has no components".into(),
        });
        return;
    }
    let grounded = conn
        .component_nets
        .iter()
        .zip(&s.components)
        .any(|(nets, c)| c.device != Device::Ground && nets.contains(&0));
    if !grounded {
        diags.push(Diagnostic {
            severity: Severity::Error,
            subject: Subject::Sheet,
            message: "nothing is connected to ground: add a ground symbol".into(),
        });
    }

    // Pins per net, ground symbols excluded.
    let mut pins_on = vec![0usize; conn.net_names.len()];
    for &c in &elements {
        for &n in &conn.component_nets[c] {
            pins_on[n] += 1;
        }
    }

    let mut seen: HashMap<String, usize> = HashMap::new();
    for &c in &elements {
        let comp = &s.components[c];
        let letter = comp.device.letter().unwrap();
        let name = comp.name.trim();
        let mut error = |msg: String| {
            diags.push(Diagnostic {
                severity: Severity::Error,
                subject: Subject::Component(c),
                message: msg,
            })
        };
        if !name
            .chars()
            .next()
            .is_some_and(|f| f.eq_ignore_ascii_case(&letter))
        {
            error(format!(
                "{} '{}' must have a name starting with '{}'",
                comp.device.display_name().to_lowercase(),
                name,
                letter
            ));
        } else if !name
            .chars()
            .all(|ch| ch.is_ascii_alphanumeric() || ch == '_')
        {
            error(format!(
                "name '{}' may only contain letters, digits and '_'",
                name
            ));
        } else if let Some(&first) = seen.get(&name.to_ascii_lowercase()) {
            error(format!(
                "name '{}' is already used by another component (#{})",
                name,
                first + 1
            ));
        } else {
            seen.insert(name.to_ascii_lowercase(), c);
        }

        let nets = &conn.component_nets[c];
        if nets.iter().all(|&n| n == nets[0]) {
            diags.push(Diagnostic {
                severity: Severity::Warning,
                subject: Subject::Component(c),
                message: format!(
                    "{} is shorted: all its pins are on net '{}'",
                    name, conn.net_names[nets[0]]
                ),
            });
        } else {
            let named_pins = comp.device.model().is_some();
            for (k, &n) in nets.iter().enumerate() {
                if n != 0 && pins_on[n] == 1 {
                    let pin = if named_pins {
                        comp.device.pin_names()[k].to_string()
                    } else {
                        (k + 1).to_string()
                    };
                    diags.push(Diagnostic {
                        severity: Severity::Warning,
                        subject: Subject::Component(c),
                        message: format!("pin {} of {} is not connected to anything", pin, name),
                    });
                }
            }
        }
    }
}

/// Check a value field and return it trimmed, or record an error.
fn checked<'a>(
    text: &'a str,
    what: &str,
    owner: &str,
    subject: Subject,
    diags: &mut Vec<Diagnostic>,
) -> Option<(&'a str, f64)> {
    let t = text.trim();
    match parse_spice_number(t) {
        Some(v) => Some((t, v)),
        None => {
            let msg = if t.is_empty() {
                format!("{}: {} is empty", owner, what)
            } else {
                format!(
                    "{}: {} '{}' is not a number (use e.g. 4.7k, 10u, 1meg, 2e-3)",
                    owner, what, t
                )
            };
            diags.push(Diagnostic {
                severity: Severity::Error,
                subject,
                message: msg,
            });
            None
        }
    }
}

fn source_text(src: &Source, owner: &str, subject: Subject, diags: &mut Vec<Diagnostic>) -> String {
    if let Source::Pwl { points } = src {
        if points.is_empty() {
            diags.push(Diagnostic {
                severity: Severity::Error,
                subject,
                message: format!("{}: PWL needs at least one point", owner),
            });
            return String::new();
        }
        let mut parts = Vec::new();
        let mut last_t = f64::NEG_INFINITY;
        for (k, (t, v)) in points.iter().enumerate() {
            let tc = checked(t, &format!("PWL time {}", k + 1), owner, subject, diags);
            let vc = checked(v, &format!("PWL value {}", k + 1), owner, subject, diags);
            if let (Some((ts, tv)), Some((vs, _))) = (tc, vc) {
                if tv < last_t {
                    diags.push(Diagnostic {
                        severity: Severity::Error,
                        subject,
                        message: format!(
                            "{}: PWL times must not decrease (point {})",
                            owner,
                            k + 1
                        ),
                    });
                }
                last_t = tv;
                parts.push(format!("{} {}", ts, vs));
            }
        }
        return format!("PWL({})", parts.join(" "));
    }

    let params = src.params();
    let given = params
        .iter()
        .rposition(|(_, v)| !v.trim().is_empty())
        .map_or(0, |i| i + 1)
        .max(src.required());
    let mut vals = Vec::new();
    for (name, v) in &params[..given] {
        let what = if params.len() == 1 {
            "value".to_string()
        } else {
            format!("{} {}", src.keyword(), name)
        };
        if let Some((t, _)) = checked(v, &what, owner, subject, diags) {
            vals.push(t.to_string());
        }
    }
    match src {
        Source::Dc { .. } => format!("DC {}", vals.join(" ")),
        _ => format!("{}({})", src.keyword(), vals.join(" ")),
    }
}

/// One `.model` card per distinct model name, in order of first use. Parts
/// sharing a name must agree on its type and parameters.
fn write_models(s: &Schematic, out: &mut String, diags: &mut Vec<Diagnostic>) {
    let mut seen: Vec<(String, &'static str, &crate::model::Model, usize)> = Vec::new();
    for (c, comp) in s.components.iter().enumerate() {
        let (Some(model), Some(kind)) = (comp.device.model(), comp.device.model_type()) else {
            continue;
        };
        let subject = Subject::Component(c);
        let owner = comp.name.trim();
        let name = model.name.trim().to_ascii_lowercase();
        if !is_valid_node_name(&name) || name.contains(['-', '.']) {
            diags.push(Diagnostic {
                severity: Severity::Error,
                subject,
                message: format!(
                    "{}: model name '{}' may only contain letters, digits and '_'",
                    owner, model.name
                ),
            });
            continue;
        }
        let normalized = |m: &crate::model::Model| -> Vec<(String, String)> {
            m.params
                .iter()
                .map(|(k, v)| (k.trim().to_ascii_lowercase(), v.trim().to_ascii_lowercase()))
                .collect()
        };
        if let Some((_, k0, m0, c0)) = seen.iter().find(|(n, ..)| *n == name) {
            if *k0 != kind || normalized(m0) != normalized(model) {
                diags.push(Diagnostic {
                    severity: Severity::Error,
                    subject,
                    message: format!(
                        "{}: model '{}' is also used by {} with a different type or parameters; rename one of them",
                        owner,
                        model.name.trim(),
                        s.components[*c0].name.trim()
                    ),
                });
            }
            continue;
        }
        seen.push((name.clone(), kind, model, c));

        let mut params = Vec::new();
        let mut keys = std::collections::HashSet::new();
        for (k, v) in &model.params {
            let key = k.trim();
            if key.is_empty()
                || !key
                    .chars()
                    .all(|ch| ch.is_ascii_alphanumeric() || ch == '_')
            {
                diags.push(Diagnostic {
                    severity: Severity::Error,
                    subject,
                    message: format!("{}: model parameter name '{}' is not valid", owner, k),
                });
                continue;
            }
            if !keys.insert(key.to_ascii_lowercase()) {
                diags.push(Diagnostic {
                    severity: Severity::Error,
                    subject,
                    message: format!("{}: model parameter {} is given twice", owner, key),
                });
            }
            if let Some((t, _)) = checked(
                v,
                &format!("model parameter {}", key),
                owner,
                subject,
                diags,
            ) {
                params.push(format!("{}={}", key.to_ascii_uppercase(), t));
            }
        }
        writeln!(out, ".model {} {}({})", name, kind, params.join(" ")).unwrap();
    }
}

fn write_netlist(s: &Schematic, conn: &Connectivity, diags: &mut Vec<Diagnostic>) -> String {
    let mut out = String::new();
    let title = s.title.split_whitespace().collect::<Vec<_>>().join(" ");
    let title = if title.is_empty() {
        "untitled".to_string()
    } else {
        title
    };
    writeln!(out, "{}", title).unwrap();
    writeln!(
        out,
        "* Generated by rspice-schematic. Edit the schematic, not this file."
    )
    .unwrap();

    for (c, comp) in s.components.iter().enumerate() {
        if comp.device == Device::Ground {
            continue;
        }
        let subject = Subject::Component(c);
        let name = comp.name.trim();
        let nets = &conn.component_nets[c];
        let mut line = name.to_string();
        for &n in nets {
            line.push(' ');
            line.push_str(&conn.net_names[n]);
        }
        let mut nonzero = |text: &str, what: &str, diags: &mut Vec<Diagnostic>| {
            if let Some((t, v)) = checked(text, what, name, subject, diags) {
                if v == 0.0 {
                    diags.push(Diagnostic {
                        severity: Severity::Error,
                        subject,
                        message: format!("{}: {} must not be zero", name, what),
                    });
                }
                write!(line, " {}", t).unwrap();
            }
        };
        match &comp.device {
            Device::Resistor { value } => nonzero(value, "resistance", diags),
            Device::Inductor { value, ic } | Device::Capacitor { value, ic } => {
                let is_l = matches!(comp.device, Device::Inductor { .. });
                if is_l {
                    nonzero(value, "inductance", diags);
                } else if let Some((t, _)) = checked(value, "capacitance", name, subject, diags) {
                    write!(line, " {}", t).unwrap();
                }
                if !ic.trim().is_empty() {
                    if let Some((t, _)) = checked(ic, "initial condition", name, subject, diags) {
                        write!(line, " IC={}", t).unwrap();
                    }
                }
            }
            Device::Vsource { source } | Device::Isource { source } => {
                let text = source_text(source, name, subject, diags);
                write!(line, " {}", text).unwrap();
            }
            Device::Diode { model } | Device::Bjt { model, .. } => {
                write!(line, " {}", model.name.trim().to_ascii_lowercase()).unwrap();
            }
            Device::Mosfet { model, w, l, .. } => {
                write!(line, " {}", model.name.trim().to_ascii_lowercase()).unwrap();
                for (key, text) in [("L", l), ("W", w)] {
                    if let Some((t, v)) = checked(text, key, name, subject, diags) {
                        if v <= 0.0 {
                            diags.push(Diagnostic {
                                severity: Severity::Error,
                                subject,
                                message: format!("{}: {} must be positive", name, key),
                            });
                        }
                        write!(line, " {}={}", key, t).unwrap();
                    }
                }
            }
            Device::Ground => unreachable!(),
        }
        writeln!(out, "{}", line).unwrap();
    }
    write_models(s, &mut out, diags);

    let tran = &s.tran;
    let mut options = Vec::new();
    if tran.method == IntegrationMethod::Gear {
        options.push("method=gear".to_string());
        if !(1..=6).contains(&tran.maxord) {
            diags.push(Diagnostic {
                severity: Severity::Error,
                subject: Subject::Sheet,
                message: format!(".tran: Gear order {} must be 1 to 6", tran.maxord),
            });
        } else if tran.maxord != 2 {
            options.push(format!("maxord={}", tran.maxord));
        }
    }
    if !tran.reltol.trim().is_empty() {
        if let Some((t, v)) = checked(
            &tran.reltol,
            "relative tolerance",
            ".tran",
            Subject::Sheet,
            diags,
        ) {
            if v <= 0.0 {
                diags.push(Diagnostic {
                    severity: Severity::Error,
                    subject: Subject::Sheet,
                    message: ".tran: relative tolerance must be positive".into(),
                });
            }
            options.push(format!("reltol={}", t));
        }
    }
    if !options.is_empty() {
        writeln!(out, ".options {}", options.join(" ")).unwrap();
    }
    let tmax = if tran.tmax.trim().is_empty() {
        None
    } else {
        let m = checked(&tran.tmax, "max step", ".tran", Subject::Sheet, diags);
        if let Some((_, v)) = m {
            if v <= 0.0 {
                diags.push(Diagnostic {
                    severity: Severity::Error,
                    subject: Subject::Sheet,
                    message: ".tran: max step must be positive".into(),
                });
            }
        }
        m
    };
    let step = checked(&tran.tstep, "time step", ".tran", Subject::Sheet, diags);
    let stop = checked(&tran.tstop, "stop time", ".tran", Subject::Sheet, diags);
    if let (Some((ts, tv)), Some((ps, pv))) = (step, stop) {
        if tv <= 0.0 || pv <= 0.0 {
            diags.push(Diagnostic {
                severity: Severity::Error,
                subject: Subject::Sheet,
                message: ".tran: time step and stop time must be positive".into(),
            });
        }
        write!(out, ".tran {} {}", ts, ps).unwrap();
        if let Some((m, _)) = tmax {
            write!(out, " 0 {}", m).unwrap();
        }
        if tran.uic {
            out.push_str(" UIC");
        }
        out.push('\n');
    }
    out.push_str(".end\n");
    out
}
