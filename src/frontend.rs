//! Netlist front end: everything ngspice's `inpcom.c`, numparam and
//! `subckt.c` do before the circuit is built.
//!
//! - comments (`*`, `;`, ` $ `) and `+` continuation lines;
//! - `.include FILE` and `.lib FILE SECTION` (with `.lib SECTION` ...
//!   `.endl` blocks in the library), relative to the including file;
//! - `.control` ... `.endc` blocks are dropped;
//! - `.param name=value ...` and `.func name(args) {body}`, at the top level
//!   and inside subcircuits; `{expr}` and `'expr'` anywhere on a line are
//!   replaced by their value, as is a bare parameter expression after `=`
//!   (`W=wn`);
//! - `.subckt NAME NODES... [params:] [P=default ...]` / `.ends`, nested
//!   definitions, and `X` instances with parameters, flattened with
//!   ngspice's names: node `n` inside instance `x1` becomes `x1.n`, element
//!   `r1` becomes `r.x1.r1`, a nested instance `x2` becomes `x1.x2`
//!   (so its nodes are `x1.x2.n`), and a model defined inside the
//!   subcircuit is renamed per instance. `.global` nodes and ground are
//!   never renamed. References to elements inside a subcircuit (the
//!   controlling source of `F`/`H`/`W`, the inductors of `K`, `i(...)` and
//!   `v(...)` in behavioural expressions) are renamed the same way.
//!
//! The output is a flat list of logical lines, lowercased, for
//! [`crate::netlist`].

use crate::expr::{fmt_num, Expr, Func, Funcs};
use crate::netlist::ParseError;
use std::collections::{HashMap, HashSet};
use std::path::{Path, PathBuf};

/// One logical line with the line number it started on in its file.
#[derive(Debug, Clone, PartialEq)]
pub struct SrcLine {
    pub number: usize,
    pub text: String,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Deck {
    pub title: String,
    pub lines: Vec<SrcLine>,
    pub warnings: Vec<String>,
}

/// Variables that behavioural expressions read while simulating; an
/// expression using them is kept, not evaluated, by the front end.
pub const RUNTIME_VARS: &[&str] = &["time", "temper", "hertz"];

fn fail(number: usize, message: impl Into<String>) -> ParseError {
    ParseError {
        line: number,
        message: message.into(),
    }
}

/// Run the front end on deck `text`. `dir` is the directory `.include` and
/// `.lib` paths are relative to (the deck's own directory), if known.
pub fn preprocess(text: &str, dir: Option<&Path>) -> Result<Deck, ParseError> {
    let mut it = text.lines();
    let title = it.next().unwrap_or("").trim().to_string();
    let body: String = it.collect::<Vec<_>>().join("\n");
    let mut lines = read_source(&body, 2, dir, 0)?;
    for l in &mut lines {
        l.text = quotes_to_braces(&l.text);
    }
    let (top, globals, models) = build_defs(lines)?;
    let mut ex = Expander {
        globals,
        models,
        out: Vec::new(),
        warnings: Vec::new(),
    };
    let scope = Scope {
        params: HashMap::new(),
        funcs: Funcs::new(),
        path: String::new(),
        nodes: HashMap::new(),
        local_models: HashMap::new(),
        defs: vec![&top],
        depth: 0,
    };
    ex.expand(&top, scope)?;
    Ok(Deck {
        title,
        lines: ex.out,
        warnings: ex.warnings,
    })
}

// ------------------------------------------------------ reading the source

fn strip_comment(line: &str) -> &str {
    let mut end = line.len();
    if let Some(i) = line.find(';') {
        end = end.min(i);
    }
    for pat in [" $ ", "\t$ ", " $\t"] {
        if let Some(i) = line.find(pat) {
            end = end.min(i);
        }
    }
    if line.ends_with(" $") {
        end = end.min(line.len() - 2);
    }
    &line[..end]
}

/// Comments removed and continuation lines joined; line numbers start at
/// `first`. Case is kept.
fn logical_lines(text: &str, first: usize) -> Result<Vec<SrcLine>, ParseError> {
    let mut out: Vec<SrcLine> = Vec::new();
    for (k, raw) in text.lines().enumerate() {
        let number = first + k;
        let line = strip_comment(raw);
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('*') {
            continue;
        }
        if let Some(rest) = trimmed.strip_prefix('+') {
            match out.last_mut() {
                Some(prev) => {
                    prev.text.push(' ');
                    prev.text.push_str(rest.trim());
                }
                None => return Err(fail(number, "continuation line with nothing to continue")),
            }
        } else {
            out.push(SrcLine {
                number,
                text: trimmed.to_string(),
            });
        }
    }
    Ok(out)
}

/// First word, lowercased.
fn keyword(text: &str) -> String {
    text.split_whitespace()
        .next()
        .unwrap_or("")
        .to_ascii_lowercase()
}

/// Arguments of an `.include` / `.lib` line, quotes removed, case kept.
fn file_args(text: &str) -> Vec<String> {
    let rest = text.trim_start();
    let rest = &rest[rest.find(char::is_whitespace).unwrap_or(rest.len())..];
    let mut args = Vec::new();
    let mut chars = rest.chars().peekable();
    while let Some(&c) = chars.peek() {
        if c.is_whitespace() {
            chars.next();
        } else if c == '"' || c == '\'' {
            chars.next();
            let s: String = chars.by_ref().take_while(|&d| d != c).collect();
            args.push(s);
        } else {
            let mut s = String::new();
            while let Some(&d) = chars.peek() {
                if d.is_whitespace() {
                    break;
                }
                s.push(d);
                chars.next();
            }
            args.push(s);
        }
    }
    args
}

fn resolve(dir: Option<&Path>, file: &str) -> PathBuf {
    let p = PathBuf::from(file);
    if p.is_absolute() {
        return p;
    }
    if let Some(d) = dir {
        let candidate = d.join(&p);
        if candidate.exists() {
            return candidate;
        }
    }
    p
}

fn read_file(path: &Path, number: usize) -> Result<String, ParseError> {
    std::fs::read_to_string(path)
        .map_err(|e| fail(number, format!("cannot read '{}': {}", path.display(), e)))
}

/// Logical lines of `text` with includes and library sections spliced in,
/// `.control` blocks dropped, and everything but file names lowercased.
fn read_source(
    text: &str,
    first: usize,
    dir: Option<&Path>,
    depth: usize,
) -> Result<Vec<SrcLine>, ParseError> {
    let mut out = Vec::new();
    expand_includes(logical_lines(text, first)?, dir, depth, &mut out)?;
    Ok(out)
}

fn expand_includes(
    lines: Vec<SrcLine>,
    dir: Option<&Path>,
    depth: usize,
    out: &mut Vec<SrcLine>,
) -> Result<(), ParseError> {
    if depth > 50 {
        return Err(fail(
            lines.first().map_or(0, |l| l.number),
            "includes nested too deeply (recursive .include?)",
        ));
    }
    let mut in_control = false;
    for line in lines {
        let kw = keyword(&line.text);
        if in_control {
            if kw == ".endc" {
                in_control = false;
            }
            continue;
        }
        match kw.as_str() {
            ".control" => in_control = true,
            ".include" | ".inc" => {
                let args = file_args(&line.text);
                let Some(file) = args.first() else {
                    return Err(fail(line.number, ".include needs a file name"));
                };
                let path = resolve(dir, file);
                let text = read_file(&path, line.number)?;
                let sub = logical_lines(&text, 1)?;
                expand_includes(sub, path.parent(), depth + 1, out)?;
            }
            ".lib" => {
                let args = file_args(&line.text);
                match args.as_slice() {
                    [file, section] => {
                        let path = resolve(dir, file);
                        let text = read_file(&path, line.number)?;
                        let sec = library_section(&text, section).ok_or_else(|| {
                            fail(
                                line.number,
                                format!("section '{}' not found in '{}'", section, file),
                            )
                        })?;
                        expand_includes(sec, path.parent(), depth + 1, out)?;
                    }
                    [file] => {
                        // `.lib FILE`: include the whole file.
                        let path = resolve(dir, file);
                        let text = read_file(&path, line.number)?;
                        expand_includes(logical_lines(&text, 1)?, path.parent(), depth + 1, out)?;
                    }
                    _ => return Err(fail(line.number, ".lib expects FILE [SECTION]")),
                }
            }
            ".endl" => {}
            _ => out.push(SrcLine {
                number: line.number,
                text: line.text.to_ascii_lowercase(),
            }),
        }
    }
    Ok(())
}

/// The lines of `.lib SECTION` ... `.endl` in library text.
fn library_section(text: &str, section: &str) -> Option<Vec<SrcLine>> {
    let lines = logical_lines(text, 1).ok()?;
    let mut out = Vec::new();
    let mut inside = false;
    let mut found = false;
    for l in lines {
        let kw = keyword(&l.text);
        if !inside {
            if kw == ".lib" {
                let args = file_args(&l.text);
                if args.len() == 1 && args[0].eq_ignore_ascii_case(section) {
                    inside = true;
                    found = true;
                }
            }
            continue;
        }
        if kw == ".endl" {
            inside = false;
            continue;
        }
        out.push(l);
    }
    found.then_some(out)
}

/// `'expr'` becomes `{expr}`, as ngspice does.
fn quotes_to_braces(text: &str) -> String {
    if !text.contains('\'') {
        return text.to_string();
    }
    let mut s = String::with_capacity(text.len());
    let mut open = false;
    for c in text.chars() {
        if c == '\'' {
            s.push(if open { '}' } else { '{' });
            open = !open;
        } else {
            s.push(c);
        }
    }
    s
}

// ------------------------------------------------------------ tokenizing

/// Split an element line: whitespace, `(`, `)` and `,` separate, `=` is a
/// token of its own, and a `{...}` expression is always one token.
pub fn split_tokens(text: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut chars = text.chars().peekable();
    let flush = |cur: &mut String, out: &mut Vec<String>| {
        if !cur.is_empty() {
            out.push(std::mem::take(cur));
        }
    };
    while let Some(c) = chars.next() {
        match c {
            '{' => {
                flush(&mut cur, &mut out);
                let mut depth = 1;
                let mut s = String::from("{");
                for d in chars.by_ref() {
                    s.push(d);
                    match d {
                        '{' => depth += 1,
                        '}' => {
                            depth -= 1;
                            if depth == 0 {
                                break;
                            }
                        }
                        _ => {}
                    }
                }
                out.push(s);
            }
            '=' => {
                flush(&mut cur, &mut out);
                out.push("=".into());
            }
            c if c.is_whitespace() || c == '(' || c == ')' || c == ',' => flush(&mut cur, &mut out),
            c => cur.push(c),
        }
    }
    flush(&mut cur, &mut out);
    out
}

// ------------------------------------------------- subcircuit definitions

#[derive(Debug, Default)]
struct Def {
    name: String,
    ports: Vec<String>,
    /// Parameter defaults from the `.subckt` line, as expression text.
    params: Vec<(String, String)>,
    body: Vec<SrcLine>,
    subckts: Vec<Def>,
    number: usize,
}

impl Def {
    fn find(&self, name: &str) -> Option<&Def> {
        self.subckts.iter().find(|d| d.name == name)
    }
}

/// `name = value` pairs from tokens (`params:` is skipped).
fn assignments(toks: &[String], number: usize) -> Result<Vec<(String, String)>, ParseError> {
    let mut out = Vec::new();
    let mut i = 0;
    while i < toks.len() {
        if toks[i] == "params:" {
            i += 1;
            continue;
        }
        if toks.get(i + 1).map(String::as_str) != Some("=") || i + 2 >= toks.len() {
            return Err(fail(
                number,
                format!("expected NAME=VALUE at '{}'", toks[i]),
            ));
        }
        out.push((toks[i].clone(), toks[i + 2].clone()));
        i += 3;
    }
    Ok(out)
}

/// Split the deck into the top level and its `.subckt` definitions; also
/// returns the `.global` nodes and every model name.
fn build_defs(lines: Vec<SrcLine>) -> Result<(Def, HashSet<String>, HashSet<String>), ParseError> {
    let mut stack = vec![Def::default()];
    let mut globals = HashSet::new();
    let mut models = HashSet::new();
    for line in lines {
        let kw = keyword(&line.text);
        match kw.as_str() {
            ".end" => break,
            ".subckt" => {
                let t = split_tokens(&line.text);
                if t.len() < 2 {
                    return Err(fail(line.number, ".subckt needs a name"));
                }
                let split = t[2..]
                    .iter()
                    .position(|x| x == "params:" || x == "=")
                    .map(|p| p + 2)
                    .unwrap_or(t.len());
                // `p = v` right after the nodes: the name belongs to params.
                let split = if split < t.len() && t[split] == "=" {
                    split - 1
                } else {
                    split
                };
                stack.push(Def {
                    name: t[1].clone(),
                    ports: t[2..split].to_vec(),
                    params: assignments(&t[split..], line.number)?,
                    number: line.number,
                    ..Def::default()
                });
            }
            ".ends" => {
                if stack.len() < 2 {
                    return Err(fail(line.number, ".ends without .subckt"));
                }
                let def = stack.pop().unwrap();
                stack.last_mut().unwrap().subckts.push(def);
            }
            ".global" => {
                for n in line.text.split_whitespace().skip(1) {
                    globals.insert(n.to_string());
                }
            }
            _ => {
                if kw == ".model" {
                    if let Some(n) = line.text.split_whitespace().nth(1) {
                        models.insert(n.to_string());
                    }
                }
                stack.last_mut().unwrap().body.push(line);
            }
        }
    }
    if stack.len() > 1 {
        let d = stack.last().unwrap();
        return Err(fail(d.number, format!(".subckt '{}' has no .ends", d.name)));
    }
    Ok((stack.pop().unwrap(), globals, models))
}

// ---------------------------------------------------------------- expansion

struct Scope<'a> {
    params: HashMap<String, f64>,
    funcs: Funcs,
    /// Instance path: "" at the top level, "x1", "x1.x2", ...
    path: String,
    /// Formal port name -> actual (already translated) node.
    nodes: HashMap<String, String>,
    /// Models defined in this subcircuit -> their per-instance names.
    local_models: HashMap<String, String>,
    /// Definitions visible here, innermost first.
    defs: Vec<&'a Def>,
    depth: usize,
}

impl Scope<'_> {
    fn node(&self, n: &str, globals: &HashSet<String>) -> String {
        if self.path.is_empty() || n == "0" || n == "gnd" || globals.contains(n) {
            return n.to_string();
        }
        match self.nodes.get(n) {
            Some(a) => a.clone(),
            None => format!("{}.{}", self.path, n),
        }
    }

    fn element(&self, name: &str) -> String {
        if self.path.is_empty() {
            return name.to_string();
        }
        if name.starts_with('x') {
            format!("{}.{}", self.path, name)
        } else {
            let (first, _) = name.split_at(1);
            format!("{}.{}.{}", first, self.path, name)
        }
    }

    fn model(&self, name: &str) -> Option<&String> {
        self.local_models.get(name)
    }

    fn find_def(&self, name: &str) -> Option<&Def> {
        self.defs.iter().find_map(|d| d.find(name))
    }

    fn eval(&self, text: &str) -> Result<f64, String> {
        let e = Expr::parse(text)?;
        e.eval(&|n| self.params.get(n).copied(), &self.funcs)
    }

    /// Value of a parameter-expression token: `{expr}`, a number, or a bare
    /// expression of parameters.
    fn value_of(&self, tok: &str) -> Result<f64, String> {
        let inner = tok
            .strip_prefix('{')
            .and_then(|t| t.strip_suffix('}'))
            .unwrap_or(tok);
        self.eval(inner)
    }

    /// Rename node and element references inside a runtime expression.
    fn translate_expr(&self, e: &Expr, globals: &HashSet<String>) -> Result<Expr, String> {
        let mut err = None;
        let out = e.map(&mut |n| match n {
            Expr::Volt(a, b) => Some(Expr::Volt(
                self.node(a, globals),
                b.as_ref().map(|b| self.node(b, globals)),
            )),
            Expr::Curr(a) => Some(Expr::Curr(self.element(a))),
            Expr::Var(v) if !RUNTIME_VARS.contains(&v.as_str()) => {
                if let Some(x) = self.params.get(v) {
                    Some(Expr::Num(*x))
                } else if v == "pi" || v == "e" {
                    None
                } else {
                    err.get_or_insert(format!("unknown parameter '{}'", v));
                    None
                }
            }
            Expr::Call(f, args) if self.funcs.contains_key(f) => {
                // Inline user functions so the runtime evaluator needs no
                // function table.
                let func = &self.funcs[f];
                if func.args.len() != args.len() {
                    err.get_or_insert(format!("function '{}': wrong number of arguments", f));
                    return None;
                }
                let args: Vec<Expr> = args
                    .iter()
                    .map(|a| self.translate_expr(a, globals))
                    .collect::<Result<_, _>>()
                    .map_err(|e| err.get_or_insert(e).clone())
                    .ok()?;
                let body = func.body.map(&mut |b| match b {
                    Expr::Var(v) => func
                        .args
                        .iter()
                        .position(|a| a == v)
                        .map(|k| args[k].clone()),
                    _ => None,
                });
                match self.translate_expr(&body, globals) {
                    Ok(b) => Some(b),
                    Err(e) => {
                        err.get_or_insert(e);
                        None
                    }
                }
            }
            _ => None,
        });
        match err {
            Some(e) => Err(e),
            None => Ok(out),
        }
    }

    /// [`Scope::substitute`], but an expression that reads names other
    /// than parameters is kept in braces, with the parameters it reads
    /// replaced by their values.
    fn substitute_known(&self, text: &str) -> Result<String, String> {
        let mut out = String::with_capacity(text.len());
        let mut rest = text;
        while let Some(start) = rest.find('{') {
            out.push_str(&rest[..start]);
            let mut depth = 0;
            let mut end = None;
            for (k, c) in rest[start..].char_indices() {
                match c {
                    '{' => depth += 1,
                    '}' => {
                        depth -= 1;
                        if depth == 0 {
                            end = Some(start + k);
                            break;
                        }
                    }
                    _ => {}
                }
            }
            let end = end.ok_or("unbalanced '{'")?;
            let inner = &rest[start + 1..end];
            match self.eval(inner) {
                Ok(v) => out.push_str(&fmt_num(v)),
                Err(_) => {
                    let e = Expr::parse(inner)?;
                    let e = e.map(&mut |n| match n {
                        Expr::Var(v) => self.params.get(v).map(|x| Expr::Num(*x)),
                        _ => None,
                    });
                    out.push_str(&format!("{{{}}}", e));
                }
            }
            rest = &rest[end + 1..];
        }
        out.push_str(rest);
        Ok(out)
    }

    /// Replace each `{expr}` in free text by its value.
    fn substitute(&self, text: &str) -> Result<String, String> {
        let mut out = String::with_capacity(text.len());
        let mut rest = text;
        while let Some(start) = rest.find('{') {
            out.push_str(&rest[..start]);
            let mut depth = 0;
            let mut end = None;
            for (k, c) in rest[start..].char_indices() {
                match c {
                    '{' => depth += 1,
                    '}' => {
                        depth -= 1;
                        if depth == 0 {
                            end = Some(start + k);
                            break;
                        }
                    }
                    _ => {}
                }
            }
            let end = end.ok_or("unbalanced '{'")?;
            out.push_str(&fmt_num(self.eval(&rest[start + 1..end])?));
            rest = &rest[end + 1..];
        }
        out.push_str(rest);
        Ok(out)
    }
}

struct Expander {
    globals: HashSet<String>,
    models: HashSet<String>,
    out: Vec<SrcLine>,
    warnings: Vec<String>,
}

/// Evaluate `.param` assignments in dependency order (as ngspice sorts
/// them), adding them to `params`.
fn eval_params(
    assigns: &[(usize, String, String)],
    params: &mut HashMap<String, f64>,
    funcs: &Funcs,
) -> Result<(), ParseError> {
    let mut pending: Vec<&(usize, String, String)> = assigns.iter().collect();
    // Later definitions of the same name win, but each is evaluated once.
    while !pending.is_empty() {
        let mut progress = false;
        let mut last_err = None;
        let mut next = Vec::new();
        for a in pending {
            let (number, name, text) = a;
            let inner = text
                .strip_prefix('{')
                .and_then(|t| t.strip_suffix('}'))
                .unwrap_or(text);
            let res = Expr::parse(inner).and_then(|e| {
                // Wait for parameters still to be defined in this group.
                let mut missing = None;
                e.visit(&mut |n| {
                    if let Expr::Var(v) = n {
                        if !params.contains_key(v)
                            && assigns.iter().any(|(_, m, _)| m == v)
                            && missing.is_none()
                        {
                            missing = Some(v.clone());
                        }
                    }
                });
                if let Some(m) = missing {
                    return Err(format!(
                        "parameter '{}' is used before it can be computed",
                        m
                    ));
                }
                e.eval(&|n| params.get(n).copied(), funcs)
            });
            match res {
                Ok(v) => {
                    params.insert(name.clone(), v);
                    progress = true;
                }
                Err(e) => {
                    last_err = Some(fail(*number, format!(".param {}: {}", name, e)));
                    next.push(a);
                }
            }
        }
        if !progress {
            return Err(last_err.unwrap());
        }
        pending = next;
    }
    Ok(())
}

/// `.func name(a, b) {body}` or `.func name(a,b) = body`.
fn parse_func(text: &str, number: usize) -> Result<(String, Func), ParseError> {
    let rest = text.trim_start()[5..].trim();
    let open = rest
        .find('(')
        .ok_or_else(|| fail(number, ".func expects NAME(ARGS) {BODY}"))?;
    let close = rest[open..]
        .find(')')
        .map(|k| k + open)
        .ok_or_else(|| fail(number, ".func: missing ')'"))?;
    let name = rest[..open].trim().to_string();
    let args: Vec<String> = rest[open + 1..close]
        .split(',')
        .map(|a| a.trim().to_string())
        .filter(|a| !a.is_empty())
        .collect();
    let body = rest[close + 1..].trim();
    let body = body.strip_prefix('=').unwrap_or(body).trim();
    let body = body
        .strip_prefix('{')
        .and_then(|b| b.strip_suffix('}'))
        .unwrap_or(body);
    let body = Expr::parse(body).map_err(|e| fail(number, format!(".func {}: {}", name, e)))?;
    Ok((name, Func { args, body }))
}

/// `.param a=1 b={a*2}`: (name, expression text) pairs.
fn param_assignments(text: &str, number: usize) -> Result<Vec<(String, String)>, ParseError> {
    // Split on top-level `=`: each name is the last word before an `=`,
    // and its value runs up to the next name.
    let body = text.trim_start()[6..].trim();
    let mut out = Vec::new();
    let parts: Vec<&str> = split_top_level_eq(body);
    if parts.len() < 2 {
        return Err(fail(number, ".param expects NAME=VALUE"));
    }
    let mut name = parts[0].trim().to_string();
    for (k, part) in parts[1..].iter().enumerate() {
        let part = part.trim();
        let (value, next) = if k + 2 == parts.len() {
            (part, "")
        } else {
            // The next name is the last word of this part.
            let cut = part
                .rfind(|c: char| c.is_whitespace() || c == ',')
                .ok_or_else(|| fail(number, format!(".param: cannot split '{}'", part)))?;
            (
                part[..cut].trim().trim_end_matches(','),
                part[cut + 1..].trim(),
            )
        };
        if name.is_empty() || value.is_empty() {
            return Err(fail(number, ".param expects NAME=VALUE"));
        }
        out.push((name, value.to_string()));
        name = next.to_string();
    }
    Ok(out)
}

/// Split at `=` signs outside braces and parentheses that are not part of
/// `==`, `!=`, `<=`, `>=`.
fn split_top_level_eq(s: &str) -> Vec<&str> {
    let b = s.as_bytes();
    let mut parts = Vec::new();
    let mut depth = 0i32;
    let mut start = 0;
    for i in 0..b.len() {
        match b[i] {
            b'{' | b'(' => depth += 1,
            b'}' | b')' => depth -= 1,
            b'=' if depth == 0 => {
                let prev = if i > 0 { b[i - 1] } else { b' ' };
                let next = b.get(i + 1).copied().unwrap_or(b' ');
                if !matches!(prev, b'=' | b'!' | b'<' | b'>') && next != b'=' {
                    parts.push(&s[start..i]);
                    start = i + 1;
                }
            }
            _ => {}
        }
    }
    parts.push(&s[start..]);
    parts
}

/// Keys whose value on an element line is a behavioural expression.
fn is_expression_key(letter: u8, key: &str) -> bool {
    match letter {
        b'b' => matches!(key, "v" | "i"),
        b'e' | b'g' => matches!(key, "value" | "vol" | "cur"),
        _ => false,
    }
}

/// Wrap an unbraced behavioural expression (`B1 a 0 V=v(x)*2`) in braces,
/// so it stays one token.
fn brace_behavioural(text: &str) -> String {
    let letter = text.as_bytes()[0];
    if !matches!(letter, b'b' | b'e' | b'g') {
        return text.to_string();
    }
    let b = text.as_bytes();
    for (i, &c) in b.iter().enumerate() {
        if c != b'=' || i == 0 {
            continue;
        }
        let key_end = text[..i].trim_end().len();
        let key_start = text[..key_end]
            .rfind(|c: char| c.is_whitespace())
            .map_or(0, |k| k + 1);
        let key = &text[key_start..key_end];
        if !is_expression_key(letter, key) {
            continue;
        }
        let value = text[i + 1..].trim_start();
        if value.starts_with('{') {
            return text.to_string();
        }
        return format!("{} {{{}}}", &text[..=i], value);
    }
    text.to_string()
}

impl Expander {
    fn expand(&mut self, def: &Def, mut scope: Scope) -> Result<(), ParseError> {
        if scope.depth > 100 {
            return Err(fail(
                def.number,
                "subcircuits nested too deeply (recursive X?)",
            ));
        }
        // Functions and parameters of this level first: they may be used
        // before the lines that define them.
        let mut assigns = Vec::new();
        for l in &def.body {
            match keyword(&l.text).as_str() {
                ".func" => {
                    let (n, f) = parse_func(&l.text, l.number)?;
                    scope.funcs.insert(n, f);
                }
                ".param" => {
                    for (n, v) in param_assignments(&l.text, l.number)? {
                        assigns.push((l.number, n, v));
                    }
                }
                ".model" if !scope.path.is_empty() => {
                    if let Some(n) = l.text.split_whitespace().nth(1) {
                        scope
                            .local_models
                            .insert(n.to_string(), format!("{}:{}", scope.path, n));
                    }
                }
                _ => {}
            }
        }
        eval_params(&assigns, &mut scope.params, &scope.funcs)?;

        for l in &def.body {
            let kw = keyword(&l.text);
            let res = match kw.as_str() {
                ".param" | ".func" | ".endl" => Ok(()),
                ".model" => self.model_line(l, &scope),
                ".meas" | ".measure" if scope.path.is_empty() => {
                    // Expressions may read earlier measurements, known
                    // only after the simulation: keep those in braces.
                    scope.substitute_known(&l.text).map(|text| {
                        self.out.push(SrcLine {
                            number: l.number,
                            text,
                        })
                    })
                }
                k if k.starts_with('.') => {
                    if scope.path.is_empty() {
                        scope.substitute(&l.text).map(|text| {
                            self.out.push(SrcLine {
                                number: l.number,
                                text,
                            })
                        })
                    } else {
                        self.warnings.push(format!(
                            "line {}: '{}' inside a subcircuit is ignored",
                            l.number, k
                        ));
                        Ok(())
                    }
                }
                k if k.starts_with('x') => {
                    self.instance(l, &scope)?;
                    Ok(())
                }
                _ => self.element_line(l, &scope),
            };
            res.map_err(|e| fail(l.number, e))?;
        }
        Ok(())
    }

    fn model_line(&mut self, l: &SrcLine, scope: &Scope) -> Result<(), String> {
        let t = split_tokens(&l.text);
        let mut out: Vec<String> = Vec::with_capacity(t.len());
        for (k, tok) in t.iter().enumerate() {
            let v = if k == 1 {
                scope.model(tok).cloned().unwrap_or_else(|| tok.clone())
            } else {
                self.value_token(tok, k > 0 && t[k - 1] == "=", scope)?
            };
            out.push(v);
        }
        // Keep the `(` after the type so the model parser sees the same
        // tokens either way.
        self.out.push(SrcLine {
            number: l.number,
            text: out.join(" "),
        });
        Ok(())
    }

    /// A token in a value position: `{expr}` evaluated, a bare parameter
    /// expression after `=` evaluated, anything else unchanged.
    fn value_token(&self, tok: &str, after_eq: bool, scope: &Scope) -> Result<String, String> {
        if tok.starts_with('{') {
            let inner = &tok[1..tok.len() - 1];
            let e = Expr::parse(inner)?;
            if e.is_runtime(RUNTIME_VARS) {
                return Ok(format!("{{{}}}", scope.translate_expr(&e, &self.globals)?));
            }
            return Ok(fmt_num(scope.value_of(tok)?));
        }
        if after_eq && crate::units::parse_value(tok).is_none() {
            if let Ok(e) = Expr::parse(tok) {
                let mut known = true;
                let mut any = false;
                e.visit(&mut |n| {
                    if let Expr::Var(v) = n {
                        any = true;
                        known &= scope.params.contains_key(v);
                    }
                    if matches!(n, Expr::Volt(..) | Expr::Curr(_)) {
                        known = false;
                    }
                });
                if any && known {
                    return Ok(fmt_num(scope.value_of(tok)?));
                }
            }
        }
        Ok(tok.to_string())
    }

    /// Positions of node tokens (and of tokens naming other elements) on an
    /// element line, by element letter.
    fn roles(&self, t: &[String], scope: &Scope) -> (Vec<usize>, Vec<(usize, u8)>) {
        let letter = t[0].as_bytes()[0];
        let n = t.len();
        let upto = |k: usize| (1..=k.min(n - 1)).collect::<Vec<_>>();
        let is_model = |s: &str| self.models.contains(s) || scope.model(s).is_some();
        match letter {
            b'q' => {
                if n > 5 && !is_model(&t[4]) {
                    (upto(4), vec![])
                } else {
                    (upto(3), vec![])
                }
            }
            b'm' | b't' | b'o' => (upto(4), vec![]),
            b'j' | b'z' | b'u' => (upto(3), vec![]),
            b's' => (upto(4), vec![]),
            b'w' => (upto(2), if n > 3 { vec![(3, b'v')] } else { vec![] }),
            b'e' | b'g' => {
                if n > 4 && t[3] == "poly" {
                    let k: usize = t[4].parse().unwrap_or(0);
                    let mut nodes = upto(2);
                    nodes.extend((5..5 + 2 * k).filter(|&i| i < n));
                    (nodes, vec![])
                } else if n > 3 && matches!(t[3].as_str(), "value" | "vol" | "cur" | "table") {
                    (upto(2), vec![])
                } else {
                    (upto(4), vec![])
                }
            }
            b'f' | b'h' => {
                if n > 4 && t[3] == "poly" {
                    let k: usize = t[4].parse().unwrap_or(0);
                    (
                        upto(2),
                        (5..5 + k).filter(|&i| i < n).map(|i| (i, b'v')).collect(),
                    )
                } else {
                    (upto(2), if n > 3 { vec![(3, b'v')] } else { vec![] })
                }
            }
            b'k' => {
                let refs = (1..n)
                    .take_while(|&i| {
                        crate::units::parse_value(&t[i]).is_none() && !t[i].starts_with('{')
                    })
                    .map(|i| (i, b'l'))
                    .collect();
                (vec![], refs)
            }
            _ => (upto(2), vec![]),
        }
    }

    fn element_line(&mut self, l: &SrcLine, scope: &Scope) -> Result<(), String> {
        let text = brace_behavioural(&l.text);
        let t = split_tokens(&text);
        if t.is_empty() {
            return Ok(());
        }
        let (nodes, refs) = self.roles(&t, scope);
        let mut out = Vec::with_capacity(t.len());
        for (k, tok) in t.iter().enumerate() {
            let v = if k == 0 {
                scope.element(tok)
            } else if nodes.contains(&k) {
                scope.node(tok, &self.globals)
            } else if refs.iter().any(|&(i, _)| i == k) {
                scope.element(tok)
            } else if let Some(m) = scope.model(tok) {
                m.clone()
            } else {
                self.value_token(tok, t[k - 1] == "=", scope)?
            };
            out.push(v);
        }
        self.out.push(SrcLine {
            number: l.number,
            text: out.join(" "),
        });
        Ok(())
    }

    fn instance(&mut self, l: &SrcLine, scope: &Scope) -> Result<(), ParseError> {
        let e = |m: String| fail(l.number, m);
        let t = split_tokens(&l.text);
        let split = t
            .iter()
            .position(|x| x == "params:" || x == "=")
            .unwrap_or(t.len());
        let split = if split < t.len() && t[split] == "=" {
            split - 1
        } else {
            split
        };
        if split < 2 {
            return Err(e(format!("'{}' needs nodes and a subcircuit name", t[0])));
        }
        let sub = &t[split - 1];
        let actual = &t[1..split - 1];
        let def = scope
            .find_def(sub)
            .ok_or_else(|| e(format!("subcircuit '{}' is not defined", sub)))?;
        if def.ports.len() != actual.len() {
            return Err(e(format!(
                "'{}' connects {} nodes, subcircuit '{}' has {}",
                t[0],
                actual.len(),
                sub,
                def.ports.len()
            )));
        }
        let inst_params = assignments(&t[split..], l.number)?;
        let mut params = scope.params.clone();
        // Defaults, evaluated in the new scope in order, then the
        // instance's values (evaluated in the caller's scope).
        let mut given = HashMap::new();
        for (n, v) in &inst_params {
            let x = scope
                .value_of(v)
                .map_err(|m| e(format!("'{}' parameter {}: {}", t[0], n, m)))?;
            given.insert(n.clone(), x);
        }
        for (n, v) in &def.params {
            if let Some(x) = given.get(n) {
                params.insert(n.clone(), *x);
                continue;
            }
            let inner = v
                .strip_prefix('{')
                .and_then(|s| s.strip_suffix('}'))
                .unwrap_or(v);
            let x = Expr::parse(inner)
                .and_then(|ex| ex.eval(&|k| params.get(k).copied(), &scope.funcs))
                .map_err(|m| e(format!("subcircuit '{}' parameter {}: {}", sub, n, m)))?;
            params.insert(n.clone(), x);
        }
        for (n, x) in given {
            if !def.params.iter().any(|(p, _)| *p == n) {
                return Err(e(format!("subcircuit '{}' has no parameter '{}'", sub, n)));
            }
            params.insert(n, x);
        }
        let nodes = def
            .ports
            .iter()
            .zip(actual)
            .map(|(f, a)| (f.clone(), scope.node(a, &self.globals)))
            .collect();
        // Definitions visible inside: the subcircuit's own nested ones, then
        // everything visible where it was defined (approximated by the
        // caller's scope, which contains it).
        let mut defs = vec![def];
        defs.extend(scope.defs.iter().copied());
        let inner = Scope {
            params,
            funcs: scope.funcs.clone(),
            path: scope.element(&t[0]),
            nodes,
            local_models: HashMap::new(),
            defs,
            depth: scope.depth + 1,
        };
        self.expand(def, inner)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn flat(deck: &str) -> Vec<String> {
        preprocess(deck, None)
            .unwrap()
            .lines
            .into_iter()
            .map(|l| l.text)
            .collect()
    }

    #[test]
    fn params_and_expressions() {
        let out = flat(
            "t\n.param r0=1k  rtot={2*r0} c0='1n'\nR1 a 0 {rtot}\nC1 a 0 c0\nC2 a 0 {c0*2}\nV1 a 0 PULSE(0 {r0/1k} 1n)\n.tran {c0} 1u\n.end\n",
        );
        assert_eq!(out[0], "r1 a 0 2e3");
        assert_eq!(out[1], "c1 a 0 c0"); // bare names in value position stay
        assert_eq!(out[2], "c2 a 0 2e-9");
        assert_eq!(out[3], "v1 a 0 pulse 0 1e0 1n");
        assert_eq!(out[4], ".tran 1e-9 1u");
    }

    #[test]
    fn params_in_any_order_and_funcs() {
        let out = flat("t\nR1 a 0 {f(b)}\n.param b={a+1}\n.param a=2\n.func f(x) {x*x}\n");
        assert_eq!(out, ["r1 a 0 9e0"]);
    }

    #[test]
    fn subcircuit_flattening() {
        let out = flat(
            "t\n.subckt div in out r=1k\nR1 in out {r}\nR2 out 0 {r}\nC1 out mid 1p\n.ends div\nX1 a b div r=2k\nX2 b c div\n",
        );
        assert_eq!(
            out,
            [
                "r.x1.r1 a b 2e3",
                "r.x1.r2 b 0 2e3",
                "c.x1.c1 b x1.mid 1p",
                "r.x2.r1 b c 1e3",
                "r.x2.r2 c 0 1e3",
                "c.x2.c1 c x2.mid 1p",
            ]
        );
    }

    #[test]
    fn nested_subcircuits_models_and_references() {
        let out = flat(
            "t\n.global vdd\n.subckt inner a\n.model dm d(is={is0})\nD1 a k dm\nVs k 0 0\nF1 a 0 vs 2\nB1 a 0 V=v(a)*i(vs)+{is0}\n.ends\n.subckt outer p params: is0=1f\nX9 p inner\nR1 p vdd 1\n.ends\nXa n outer is0=2f\n",
        );
        assert_eq!(
            out,
            [
                ".model xa.x9:dm d is = 2e-15",
                "d.xa.x9.d1 n xa.x9.k xa.x9:dm",
                "v.xa.x9.vs xa.x9.k 0 0",
                "f.xa.x9.f1 n 0 v.xa.x9.vs 2",
                "b.xa.x9.b1 n 0 v = {((v(n)*i(v.xa.x9.vs))+2e-15)}",
                "r.xa.r1 n vdd 1",
            ]
        );
    }

    #[test]
    fn includes_and_libraries() {
        let dir = std::env::temp_dir().join(format!("rspice-fe-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("part.inc"), "* part\nR9 x 0 {rr}\n").unwrap();
        std::fs::write(
            dir.join("models.lib"),
            ".lib fast\n.param rr=5\n.endl\n.lib slow\n.param rr=50\n.include part.inc\n.endl slow\n",
        )
        .unwrap();
        let d = preprocess("t\n.lib 'models.lib' slow\nR1 a 0 1\n.end\n", Some(&dir)).unwrap();
        let out: Vec<String> = d.lines.into_iter().map(|l| l.text).collect();
        assert_eq!(out, ["r9 x 0 5e1", "r1 a 0 1"]);
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn errors() {
        assert!(preprocess("t\nR1 a 0 {nope}\n", None).is_err());
        assert!(preprocess("t\nX1 a b missing\n", None).is_err());
        assert!(preprocess("t\n.subckt s a\nR1 a 0 1\n", None).is_err());
        assert!(preprocess("t\n.param a={b}\n.param b={a}\n", None).is_err());
    }
}
