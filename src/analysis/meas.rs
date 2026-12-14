//! `.meas` / `.measure`: measurements on the results of `.tran`, `.dc` and
//! `.ac`, as ngspice's `com_measure2.c` and `measure.c` do them (Berkeley
//! SPICE3 / ngspice, BSD licence; Bill Swartz, Holger Vogt and others).
//!
//! Supported forms:
//!
//! ```text
//! .meas {tran|dc|ac} NAME TRIG VEC VAL=v [TD=] [RISE=|FALL=|CROSS=n|LAST]
//! +     TARG VEC VAL=v [TD=] [RISE=|FALL=|CROSS=n|LAST]       (also TRIG AT=t)
//! .meas ... NAME WHEN VEC=val|VEC2 [TD=] [FROM=] [TO=] [RISE=|FALL=|CROSS=]
//! .meas ... NAME FIND VEC WHEN VEC2=val|VEC3 [...]
//! .meas ... NAME FIND VEC AT=x
//! .meas ... NAME {AVG|MIN|MAX|MIN_AT|MAX_AT|PP|RMS|INTEG} VEC [FROM=] [TO=]
//! .meas ... NAME PARAM='expression of .param and earlier results'
//! ```
//!
//! Vectors are `v(n)`, `v(a,b)`, `i(vsrc)`, and in `.ac` the forms `vm`,
//! `vp` (radians, ngspice's default unit), `vr`, `vi` and `vdb`; a plain
//! `v(n)` or `i(vsrc)` in `.ac` reads the real part, as in ngspice. `par('expr')` in
//! place of a vector becomes a behavioural source, as ngspice does. The
//! algorithms are ngspice's, including its edge cases: crossings are
//! interpolated linearly between time points, `AVG` uses the trapezoidal
//! rule, `RMS` and `INTEG` Simpson's rules where the points are evenly
//! spaced. `DERIV` and `ERR` are not supported (nor are they in ngspice
//! 42). A measurement that fails has the value NaN.

use super::{AcResult, Waveforms};
use crate::complex::Complex;
use crate::expr::{Expr, Funcs};
use std::collections::HashMap;

/// Analysis a measurement reads.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MeasAnalysis {
    Tran,
    Dc,
    Ac,
}

impl MeasAnalysis {
    fn from_name(s: &str) -> Option<MeasAnalysis> {
        Some(match s {
            "tran" => MeasAnalysis::Tran,
            "dc" => MeasAnalysis::Dc,
            "ac" => MeasAnalysis::Ac,
            _ => return None,
        })
    }
}

/// One `.meas` line, split into ngspice's words.
#[derive(Debug, Clone, PartialEq)]
pub struct MeasSpec {
    /// Deck line number.
    pub line: usize,
    pub analysis: MeasAnalysis,
    /// Result name (lowercase).
    pub name: String,
    /// The words after the name: the function and its arguments.
    pub words: Vec<String>,
}

/// Split a `.meas` line (lowercased, braces from the front end kept) into
/// its analysis, name and words. Words follow ngspice's `gettok`: they end
/// at white space or at a comma outside parentheses; `x = y` is joined to
/// `x=y`.
pub fn parse_line(text: &str, line: usize) -> Result<MeasSpec, String> {
    let words = split_words(text);
    let usage = ".meas expects {TRAN|DC|AC} NAME FUNCTION ...";
    if words.len() < 4 {
        return Err(usage.to_string());
    }
    let analysis = MeasAnalysis::from_name(&words[1])
        .ok_or_else(|| format!(".meas analysis must be tran, dc or ac, not '{}'", words[1]))?;
    Ok(MeasSpec {
        line,
        analysis,
        name: words[2].clone(),
        words: words[3..].to_vec(),
    })
}

fn split_words(text: &str) -> Vec<String> {
    let mut raw: Vec<String> = Vec::new();
    let mut cur = String::new();
    let (mut paren, mut brace) = (0i32, 0i32);
    for ch in text.chars() {
        match ch {
            '(' => paren += 1,
            ')' => paren -= 1,
            '{' => brace += 1,
            '}' => brace -= 1,
            _ => {}
        }
        let sep = brace <= 0 && (ch.is_whitespace() || (ch == ',' && paren < 1));
        if sep {
            if !cur.is_empty() {
                raw.push(std::mem::take(&mut cur));
            }
        } else {
            cur.push(ch);
        }
    }
    if !cur.is_empty() {
        raw.push(cur);
    }
    // Join `a = b`, `a= b` and `a =b` into `a=b`.
    let mut out: Vec<String> = Vec::new();
    let mut k = 0;
    while k < raw.len() {
        let mut w = raw[k].clone();
        k += 1;
        while k < raw.len() && (w.ends_with('=') || raw[k].starts_with('=')) {
            w.push_str(&raw[k]);
            k += 1;
        }
        out.push(w);
    }
    out
}

/// Result of one measurement.
#[derive(Debug, Clone, PartialEq)]
pub struct MeasResult {
    pub name: String,
    /// NaN when the measurement failed.
    pub value: f64,
    /// Why it failed, as ngspice would say.
    pub error: Option<String>,
}

/// The data a measurement reads.
pub enum MeasData<'a> {
    /// `.tran` or `.dc` output.
    Real(&'a Waveforms),
    /// `.ac` output.
    Ac(&'a AcResult),
}

impl MeasData<'_> {
    fn scale(&self) -> Vec<f64> {
        match self {
            MeasData::Real(w) => w.time.clone(),
            MeasData::Ac(a) => a.freq.clone(),
        }
    }

    /// Whether `name` names a vector (ngspice's `measure_valid_vector`):
    /// a plain integer never does.
    fn valid(&self, name: &str) -> bool {
        if name.parse::<i64>().is_ok() {
            return false;
        }
        self.vector(name).is_some()
    }

    /// The vector `name` (`v(out)`, `vdb(out)`, `i(v1)`, `v(a,b)`, ...),
    /// reduced to real values.
    fn vector(&self, name: &str) -> Option<Vec<f64>> {
        let open = name.find('(')?;
        let inner = name[open + 1..].strip_suffix(')')?;
        let head = &name[..open];
        let mut chars = head.chars();
        let kind = chars.next()?;
        if kind != 'v' && kind != 'i' {
            return None;
        }
        let vtype = chars.as_str();
        // As ngspice, only voltages take a type in `.ac` (`vdb(out)`, ...).
        let typed = matches!(self, MeasData::Ac(_)) && kind == 'v';
        if !(vtype.is_empty() || typed && matches!(vtype, "m" | "p" | "r" | "i" | "db")) {
            return None;
        }
        let cx = self.complex(kind, inner)?;
        Some(
            cx.into_iter()
                .map(|z| match vtype {
                    "m" => z.abs(),
                    "i" => z.im,
                    // Radians: ngspice's default `units`.
                    "p" => z.im.atan2(z.re),
                    "db" => 20.0 * z.abs().log10(),
                    _ => z.re,
                })
                .collect(),
        )
    }

    fn complex(&self, kind: char, inner: &str) -> Option<Vec<Complex>> {
        let one = |n: &str| -> Option<Vec<Complex>> {
            let n = n.trim();
            let sig = format!("{}({})", kind, n);
            match self {
                MeasData::Real(w) => {
                    if kind == 'v' && (n == "0" || n == "gnd") {
                        return Some(vec![Complex::from(0.0); w.time.len()]);
                    }
                    w.signal(&sig)
                        .map(|s| s.iter().map(|&v| Complex::from(v)).collect())
                }
                MeasData::Ac(a) => {
                    if kind == 'v' && (n == "0" || n == "gnd") {
                        return Some(vec![Complex::from(0.0); a.freq.len()]);
                    }
                    a.signal(&sig).map(<[Complex]>::to_vec)
                }
            }
        };
        match inner.split_once(',') {
            Some((a, b)) if kind == 'v' => {
                let (a, b) = (one(a)?, one(b)?);
                Some(a.iter().zip(&b).map(|(x, y)| *x - *y).collect())
            }
            Some(_) => None,
            None => one(inner),
        }
    }
}

const DEFAULT: i64 = -1;
const LAST: i64 = -2;

/// ngspice's `struct measure`.
#[derive(Debug, Clone)]
struct Meas {
    vec: Option<String>,
    vec2: Option<String>,
    val: f64,
    rise: i64,
    fall: i64,
    cross: i64,
    td: f64,
    from: f64,
    to: f64,
    at: f64,
    measured: f64,
    measured_at: f64,
}

impl Meas {
    fn new(an: MeasAnalysis) -> Meas {
        let (from, to) = if an == MeasAnalysis::Dc {
            (-1e99, 1e99)
        } else {
            (0.0, 0.0)
        };
        Meas {
            vec: None,
            vec2: None,
            val: 0.0,
            rise: DEFAULT,
            fall: DEFAULT,
            cross: DEFAULT,
            td: 0.0,
            from,
            to,
            at: 1e99,
            measured: f64::NAN,
            measured_at: f64::NAN,
        }
    }
}

/// ngspice's `AlmostEqualUlps`.
fn almost_equal_ulps(a: f64, b: f64, max_ulps: i64) -> bool {
    if a == b {
        return true;
    }
    let ord = |x: f64| {
        let i = x.to_bits() as i64;
        if i < 0 {
            i64::MIN.wrapping_sub(i)
        } else {
            i
        }
    };
    ord(a).wrapping_sub(ord(b)).wrapping_abs() <= max_ulps
}

/// `.meas` number: a SPICE value, or `LAST`.
fn number(s: &str) -> Option<f64> {
    if s == "last" {
        return Some(LAST as f64);
    }
    crate::units::parse_value(s)
}

/// `measure_parse_stdParams`.
fn std_params(
    m: &mut Meas,
    words: &[String],
    an: MeasAnalysis,
    data: &MeasData,
) -> Result<(), String> {
    if words.is_empty() {
        return Err("bad syntax".into());
    }
    for w in words {
        let Some((name, value)) = w.split_once('=') else {
            if w == "last" {
                m.cross = LAST;
                m.rise = DEFAULT;
                m.fall = DEFAULT;
                continue;
            }
            return Err("bad syntax. equal sign missing ?".into());
        };
        let v = number(value).ok_or_else(|| {
            format!(
                "bad syntax, cannot evaluate right hand side of {}={}",
                name, value
            )
        })?;
        let n = (v + 0.5).floor() as i64;
        match name {
            "rise" => (m.rise, m.fall, m.cross) = (n, DEFAULT, DEFAULT),
            "fall" => (m.fall, m.rise, m.cross) = (n, DEFAULT, DEFAULT),
            "cross" => (m.cross, m.rise, m.fall) = (n, DEFAULT, DEFAULT),
            "val" => m.val = v,
            "td" => m.td = v,
            "from" => m.from = v,
            "to" => m.to = v,
            "at" => m.at = v,
            _ => return Err(format!("no such parameter as '{}'", name)),
        }
    }
    for v in [&m.vec, &m.vec2].into_iter().flatten() {
        if !data.valid(v) {
            return Err(format!("no such vector as '{}'", v));
        }
    }
    if an == MeasAnalysis::Dc && m.to < m.from {
        std::mem::swap(&mut m.from, &mut m.to);
    }
    Ok(())
}

/// `measure_parse_trigtarg`.
fn parse_trigtarg(
    an: MeasAnalysis,
    words: &[String],
    data: &MeasData,
    what: &str,
) -> Result<Meas, String> {
    let mut m = Meas::new(an);
    if words.is_empty() {
        return Err(format!("bad syntax of '{}'", what));
    }
    let rest = if words[0].starts_with("at") {
        words
    } else {
        m.vec = Some(words[0].clone());
        &words[1..]
    };
    if !rest.is_empty() {
        std_params(&mut m, rest, an, data)?;
    }
    if let Some(v) = &m.vec {
        if !data.valid(v) {
            return Err(format!("no such vector as '{}'", v));
        }
    }
    Ok(m)
}

/// `measure_parse_when`.
fn parse_when(an: MeasAnalysis, words: &[String], data: &MeasData) -> Result<Meas, String> {
    let mut m = Meas::new(an);
    m.val = 1e99;
    let first = words.first().ok_or("bad syntax")?;
    let mut parts = first.split('=');
    let v1 = parts.next().unwrap_or("");
    let v2 = parts.next().filter(|s| !s.is_empty()).ok_or("bad syntax")?;
    m.vec = Some(v1.to_string());
    if data.valid(v2) {
        m.vec2 = Some(v2.to_string());
    } else {
        // ngspice's INPevaluate: a value, 0 if it cannot be read.
        m.val = crate::units::parse_value(v2).unwrap_or(0.0);
    }
    if words.len() > 1 {
        std_params(&mut m, &words[1..], an, data)?;
    }
    Ok(m)
}

/// `com_measure_when`.
fn measure_when(m: &mut Meas, an: MeasAnalysis, data: &MeasData) -> Result<(), String> {
    let get = |v: &Option<String>| -> Result<Option<Vec<f64>>, String> {
        match v {
            None => Ok(None),
            Some(n) => data
                .vector(n)
                .map(Some)
                .ok_or_else(|| format!("no such vector as {}", n)),
        }
    };
    let d = get(&m.vec)?.ok_or("missing vector")?;
    let d2 = get(&m.vec2)?;
    let scale = data.scale();
    #[derive(PartialEq)]
    enum Side {
        Above,
        Below,
    }
    let (mut rise_cnt, mut fall_cnt, mut cross_cnt) = (0i64, 0i64, 0i64);
    let mut section = Side::Below;
    let mut pending = false;
    let mut init_measured = true;
    let (mut prev, mut prev2, mut prev_scale) = (0.0, 0.0, 0.0);
    let mut first = 0;
    let interp2 = |ps: f64, s: f64, pv: f64, v: f64, pv2: f64, v2: f64| {
        ps + (pv2 - pv) * (s - ps) / (v - pv - v2 + pv2)
    };
    for i in 0..d.len() {
        let value = d[i];
        let sv = scale[i];
        let value2 = d2.as_ref().map_or(f64::NAN, |d2| d2[i]);
        if an == MeasAnalysis::Dc && i == 0 {
            m.td = sv;
        }
        match an {
            MeasAnalysis::Tran if sv < m.td => continue,
            MeasAnalysis::Ac if sv < 0.0 => continue,
            _ => {}
        }
        if an == MeasAnalysis::Dc {
            if sv < m.from || sv > m.to {
                continue;
            }
        } else {
            if sv < m.from {
                continue;
            }
            if m.to != 0.0 && sv > m.to {
                break;
            }
        }
        if first > 1 && an == MeasAnalysis::Dc && m.td == sv {
            first = 1;
        }
        let target = if d2.is_some() { value2 } else { m.val };
        let prev_target = if d2.is_some() { prev2 } else { m.val };
        if first == 1 {
            cross_cnt = 0;
            if value < target {
                section = Side::Below;
                if prev >= prev_target {
                    fall_cnt = 1;
                    cross_cnt = 1;
                }
            } else {
                section = Side::Above;
                if prev < prev_target {
                    rise_cnt = 1;
                    cross_cnt = 1;
                }
            }
        }
        if first > 1 {
            if section == Side::Below && value >= target {
                section = Side::Above;
                cross_cnt += 1;
                rise_cnt += 1;
                if m.fall != LAST {
                    pending = true;
                }
            } else if section == Side::Above && value <= target {
                section = Side::Below;
                cross_cnt += 1;
                fall_cnt += 1;
                if m.rise != LAST {
                    pending = true;
                }
            }
            let at = if d2.is_some() {
                interp2(prev_scale, sv, prev, value, prev2, value2)
            } else {
                prev_scale + (m.val - prev) * (sv - prev_scale) / (value - prev)
            };
            if cross_cnt == m.cross || rise_cnt == m.rise || fall_cnt == m.fall {
                m.measured = at;
                return Ok(());
            }
            if pending {
                if m.cross == DEFAULT && m.rise == DEFAULT && m.fall == DEFAULT {
                    m.measured = at;
                    return Ok(());
                } else if m.cross == LAST || m.rise == LAST || m.fall == LAST {
                    m.measured = at;
                    init_measured = false;
                }
                pending = false;
            }
        }
        first += 1;
        prev = value;
        if d2.is_some() {
            prev2 = value2;
        }
        prev_scale = sv;
    }
    if init_measured {
        m.measured = f64::NAN;
    }
    Ok(())
}

/// `measure_at`.
fn measure_at(m: &mut Meas, an: MeasAnalysis, data: &MeasData, at: f64) -> Result<(), String> {
    let name = m.vec.as_ref().ok_or("missing vector")?;
    let d = data
        .vector(name)
        .ok_or_else(|| format!("no such vector as {}", name))?;
    let scale = data.scale();
    let (mut ps, mut pv) = (0.0, 0.0);
    for i in 0..d.len() {
        let (v, s) = (d[i], scale[i]);
        if i > 0 && ((ps <= at && s >= at) || (an == MeasAnalysis::Dc && ps >= at && s <= at)) {
            m.measured = pv + (at - ps) * (v - pv) / (s - ps);
            return Ok(());
        }
        ps = s;
        pv = v;
    }
    m.measured = f64::NAN;
    Ok(())
}

#[derive(Clone, Copy, PartialEq)]
enum Stat {
    Avg,
    Min,
    Max,
}

/// `measure_minMaxAvg`.
fn min_max_avg(m: &mut Meas, an: MeasAnalysis, data: &MeasData, f: Stat) -> Result<(), String> {
    m.measured = f64::NAN;
    m.measured_at = f64::NAN;
    let name = m.vec.as_ref().ok_or("syntax error in meas line")?;
    let d = data
        .vector(name)
        .ok_or_else(|| format!("no such vector as {}", name))?;
    let scale = data.scale();
    let (mut mv, mut mat, mut sv) = (0.0, 0.0, 0.0);
    let (mut pv, mut sprev, mut tsum) = (0.0, 0.0, 0.0);
    let mut first = false;
    for i in 0..d.len() {
        let value = d[i];
        sv = scale[i];
        if an == MeasAnalysis::Dc {
            if sv < m.from || sv > m.to {
                continue;
            }
        } else {
            if sv < m.from {
                continue;
            }
            if m.to != 0.0 && sv > m.to {
                break;
            }
        }
        if !first {
            first = true;
            match f {
                Stat::Min | Stat::Max => {
                    mv = value;
                    mat = sv;
                }
                Stat::Avg => {
                    mv = 0.0;
                    mat = sv;
                    tsum = 0.0;
                    pv = value;
                    sprev = sv;
                }
            }
        } else {
            match f {
                Stat::Min => {
                    if value <= mv {
                        mv = value;
                        mat = sv;
                    }
                }
                Stat::Max => {
                    if value >= mv {
                        mv = value;
                        mat = sv;
                    }
                }
                Stat::Avg => {
                    mv += 0.5 * (value + pv) * (sv - sprev);
                    tsum += sv - sprev;
                    pv = value;
                    sprev = sv;
                }
            }
        }
    }
    match f {
        Stat::Avg => {
            m.measured = mv / if first { tsum } else { 1.0 };
            m.measured_at = sv;
        }
        _ => {
            m.measured = mv;
            m.measured_at = mat;
        }
    }
    Ok(())
}

/// `measure_rms_integral`.
fn rms_integral(m: &mut Meas, data: &MeasData, rms: bool) -> Result<(), String> {
    m.measured = f64::NAN;
    m.measured_at = f64::NAN;
    let name = m.vec.as_ref().ok_or("missing vector")?;
    let d = data
        .vector(name)
        .ok_or_else(|| format!("no such vector as {}", name))?;
    let xs = data.scale();
    let interp = |i: usize, j: usize, x: f64| {
        let slope = (d[j] - d[i]) / (xs[j] - xs[i]);
        let yint = d[i] - slope * xs[i];
        slope * x + yint
    };
    let sq = |v: f64| if rms { v * v } else { v };
    let mut x: Vec<f64> = Vec::new();
    let mut y: Vec<f64> = Vec::new();
    let mut to_val = -1.0;
    let mut first = false;
    for i in 0..d.len() {
        let (mut value, mut xv) = (d[i], xs[i]);
        if xv < m.from {
            continue;
        }
        if m.to != 0.0 && xv > m.to {
            if !almost_equal_ulps(xv, m.to, 100) {
                value = interp(i - 1, i, m.to);
                xv = m.to;
            }
            x.push(xv);
            y.push(sq(value));
            to_val = xv;
            break;
        }
        if !first {
            if m.from != 0.0 && i > 0 && !almost_equal_ulps(xv, m.from, 100) {
                value = interp(i - 1, i, m.from);
                xv = m.from;
            }
            m.measured_at = xv;
            first = true;
        }
        x.push(xv);
        y.push(sq(value));
    }
    let n = x.len();
    let mut width = vec![0.0; n + 2];
    for i in 0..n.saturating_sub(1) {
        width[i] = x[i + 1] - x[i];
    }
    let yv = |k: usize| y.get(k).copied().unwrap_or(0.0);
    let (mut s1, mut s2, mut s3) = (0.0, 0.0, 0.0);
    let mut i = 0;
    while i + 1 < n {
        if almost_equal_ulps(width[i], width[i + 1], 100)
            && almost_equal_ulps(width[i], width[i + 2], 100)
        {
            s1 += 3.0 * width[i] * (yv(i) + 3.0 * (yv(i + 1) + yv(i + 2)) + yv(i + 3)) / 8.0;
            i += 3;
        } else if almost_equal_ulps(width[i], width[i + 1], 100) {
            s2 += width[i] * (yv(i) + 4.0 * yv(i + 1) + yv(i + 2)) / 3.0;
            i += 2;
        } else {
            s3 += width[i] * (yv(i) + yv(i + 1)) / 2.0;
            i += 1;
        }
    }
    if to_val < 0.0 {
        to_val = xs.last().copied().unwrap_or(0.0);
    }
    m.from = m.measured_at;
    m.to = to_val;
    let sum = s1 + s2 + s3;
    m.measured = if rms {
        (sum / (to_val - m.measured_at)).sqrt()
    } else {
        sum
    };
    Ok(())
}

/// One measurement (not `PARAM`): ngspice's `get_measure2`.
fn measure(spec: &MeasSpec, data: &MeasData) -> Result<f64, String> {
    let an = spec.analysis;
    let w = &spec.words;
    let func = w[0].as_str();
    let args = &w[1..];
    let out_of_interval = |m: &Meas| -> Result<f64, String> {
        if m.measured.is_nan() {
            Err("out of interval".into())
        } else {
            Ok(m.measured)
        }
    };
    match func {
        "trig" | "delay" | "targ" => {
            let k = args.iter().position(|x| x == "targ").unwrap_or(args.len());
            let mut trig = parse_trigtarg(an, &args[..k], data, "trig")?;
            let given = |m: &Meas| {
                !(m.rise == DEFAULT && m.fall == DEFAULT && m.cross == DEFAULT && m.at == 1e99)
            };
            if !given(&trig) {
                return Err("TRIG: at, rise, fall or cross must be given".into());
            }
            let targ_words = if k < args.len() { &args[k + 1..] } else { &[] };
            let mut targ = parse_trigtarg(an, targ_words, data, "targ")?;
            if !given(&targ) {
                return Err("TARG: at, rise, fall or cross must be given".into());
            }
            if trig.from != 0.0 && targ.from == 0.0 {
                targ.from = trig.from;
            } else if targ.from != 0.0 && trig.from == 0.0 {
                trig.from = targ.from;
            }
            for m in [&mut trig, &mut targ] {
                if m.at == 1e99 {
                    measure_when(m, an, data)?;
                } else {
                    m.measured = m.at;
                }
                out_of_interval(m)?;
            }
            Ok(targ.measured - trig.measured)
        }
        "find" => {
            let k = args.iter().position(|x| x == "when").unwrap_or(args.len());
            let mut m = Meas::new(an);
            m.val = 1e99;
            let head = &args[..k];
            let vec = head.first().ok_or("bad syntax of FIND")?;
            m.vec = Some(vec.clone());
            if let Some(atw) = head.get(1) {
                match atw.split_once('=') {
                    Some(("at", v)) => {
                        m.at = number(v).ok_or("bad syntax of WHEN")?;
                    }
                    _ => return Err("bad syntax of WHEN".into()),
                }
            }
            if head.len() > 2 {
                std_params(&mut m, &head[2..], an, data)?;
            }
            if m.at == 1e99 {
                let mut when = parse_when(an, args.get(k + 1..).unwrap_or(&[]), data)?;
                measure_when(&mut when, an, data)?;
                let at = out_of_interval(&when)?;
                measure_at(&mut m, an, data, at)?;
            } else {
                let at = m.at;
                measure_at(&mut m, an, data, at)?;
            }
            out_of_interval(&m)
        }
        "when" => {
            let mut m = parse_when(an, args, data)?;
            measure_when(&mut m, an, data)?;
            out_of_interval(&m)
        }
        "rms" | "integ" | "integral" => {
            if func == "integral" {
                // ngspice 42 knows only INTEG.
                return Err(format!("no such function as '{}'", func));
            }
            let mut m = parse_trigtarg(an, args, data, "trig")?;
            rms_integral(&mut m, data, func == "rms")?;
            out_of_interval(&m)
        }
        "avg" => {
            let mut m = parse_trigtarg(an, args, data, "trig")?;
            min_max_avg(&mut m, an, data, Stat::Avg)?;
            out_of_interval(&m)
        }
        "min" | "max" | "min_at" | "max_at" => {
            let mut m = parse_trigtarg(an, args, data, "trig")?;
            let stat = if func.starts_with("min") {
                Stat::Min
            } else {
                Stat::Max
            };
            min_max_avg(&mut m, an, data, stat)?;
            out_of_interval(&m)?;
            Ok(if func.ends_with("_at") {
                m.measured_at
            } else {
                m.measured
            })
        }
        "pp" => {
            let mut m = parse_trigtarg(an, args, data, "trig")?;
            min_max_avg(&mut m, an, data, Stat::Min)?;
            let min = out_of_interval(&m)?;
            min_max_avg(&mut m, an, data, Stat::Max)?;
            let max = out_of_interval(&m)?;
            Ok(max - min)
        }
        "deriv" | "derivative" | "err" | "err1" | "err2" | "err3" => {
            Err(format!("function '{}' currently not supported", func))
        }
        _ => Err(format!("no such function as '{}'", func)),
    }
}

/// Whether the measurement is a `PARAM=`/`EXPR=` expression.
fn param_expr(spec: &MeasSpec) -> Option<String> {
    let w = spec.words.join(" ");
    let rest = w.strip_prefix("param").or_else(|| w.strip_prefix("expr"))?;
    let rest = rest.trim_start().strip_prefix('=')?.trim();
    Some(
        rest.strip_prefix('{')
            .and_then(|r| r.strip_suffix('}'))
            .unwrap_or(rest)
            .to_string(),
    )
}

/// Run every measurement of analysis `an` on `data`, in ngspice's order:
/// the measurements first, then the `PARAM` expressions, which may read
/// earlier results. Results are in deck order.
pub fn run(specs: &[MeasSpec], an: MeasAnalysis, data: &MeasData) -> Vec<MeasResult> {
    let mine: Vec<&MeasSpec> = specs.iter().filter(|s| s.analysis == an).collect();
    let mut params: HashMap<String, f64> = HashMap::new();
    let mut out: Vec<Option<MeasResult>> = vec![None; mine.len()];
    for (k, s) in mine.iter().enumerate() {
        if param_expr(s).is_some() {
            continue;
        }
        let r = measure(s, data);
        if let Ok(v) = r {
            params.insert(s.name.clone(), v);
        }
        out[k] = Some(result(s, r));
    }
    for (k, s) in mine.iter().enumerate() {
        let Some(text) = param_expr(s) else { continue };
        let r = Expr::parse(&text).and_then(|e| {
            e.eval(&|n| params.get(n).copied(), &Funcs::new())
                .and_then(|v| {
                    if v.is_finite() {
                        Ok(v)
                    } else {
                        Err("not a finite value".to_string())
                    }
                })
        });
        if let Ok(v) = r {
            params.insert(s.name.clone(), v);
        }
        out[k] = Some(result(s, r));
    }
    out.into_iter().flatten().collect()
}

fn result(s: &MeasSpec, r: Result<f64, String>) -> MeasResult {
    match r {
        Ok(value) => MeasResult {
            name: s.name.clone(),
            value,
            error: None,
        },
        Err(e) => MeasResult {
            name: s.name.clone(),
            value: f64::NAN,
            error: Some(format!("line {}: .meas {} failed: {}", s.line, s.name, e)),
        },
    }
}

/// Results as a one-row table (no scale), one column per measurement.
pub fn to_waveforms(results: &[MeasResult]) -> Waveforms {
    Waveforms {
        scale: String::new(),
        time: vec![0.0],
        names: results.iter().map(|r| r.name.clone()).collect(),
        data: results.iter().map(|r| vec![r.value]).collect(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn data(time: Vec<f64>, v: Vec<f64>) -> Waveforms {
        Waveforms {
            scale: "time".into(),
            time,
            names: vec!["v(out)".into(), "v(in)".into()],
            data: vec![v.clone(), v.iter().map(|x| 1.0 - x).collect()],
        }
    }

    fn one(line: &str, w: &Waveforms) -> f64 {
        let s = parse_line(line, 1).unwrap();
        let r = run(&[s], MeasAnalysis::Tran, &MeasData::Real(w));
        r[0].value
    }

    #[test]
    fn words() {
        assert_eq!(
            split_words(".meas tran d when v(a,b) = 0.5 cross = last"),
            [".meas", "tran", "d", "when", "v(a,b)=0.5", "cross=last"]
        );
        assert_eq!(
            split_words(".meas tran p param = {a/b + 1}"),
            [".meas", "tran", "p", "param={a/b + 1}"]
        );
    }

    #[test]
    fn functions() {
        let t: Vec<f64> = (0..=10).map(|k| k as f64).collect();
        let v: Vec<f64> = vec![0.0, 1.0, 2.0, 1.0, 0.0, 1.0, 2.0, 1.0, 0.0, 1.0, 2.0];
        let w = data(t, v);
        assert_eq!(one(".meas tran x max v(out)", &w), 2.0);
        assert_eq!(one(".meas tran x max_at v(out)", &w), 10.0);
        assert_eq!(one(".meas tran x min v(out) from=1 to=9", &w), 0.0);
        assert_eq!(one(".meas tran x pp v(out)", &w), 2.0);
        assert_eq!(one(".meas tran x when v(out)=1.5", &w), 1.5);
        assert_eq!(one(".meas tran x when v(out)=1.5 fall=1", &w), 2.5);
        assert_eq!(one(".meas tran x when v(out)=1.5 cross=last", &w), 9.5);
        assert_eq!(one(".meas tran x when v(out)=v(in) rise=2", &w), 4.5);
        assert_eq!(one(".meas tran x find v(in) at=2.5", &w), -0.5);
        assert_eq!(one(".meas tran x find v(out) when v(in)=0 fall=2", &w), 1.0);
        assert_eq!(
            one(
                ".meas tran x trig v(out) val=1 rise=1 targ v(out) val=1 fall=1",
                &w
            ),
            2.0
        );
        assert_eq!(one(".meas tran x trig at=2 targ at=7", &w), 5.0);
        assert!((one(".meas tran x avg v(out)", &w) - 1.0).abs() < 1e-12);
        assert!((one(".meas tran x integ v(out) from=0 to=2", &w) - 2.0).abs() < 1e-12);
        assert!(one(".meas tran x when v(out)=5", &w).is_nan());
        assert!(one(".meas tran x deriv v(out) at=1", &w).is_nan());
    }

    #[test]
    fn params_read_earlier_results() {
        let t: Vec<f64> = (0..=4).map(|k| k as f64).collect();
        let w = data(t, vec![0.0, 1.0, 2.0, 3.0, 4.0]);
        let specs: Vec<MeasSpec> = [
            ".meas tran ratio param={hi/lo}",
            ".meas tran hi max v(out)",
            ".meas tran lo find v(out) at=0.5",
        ]
        .iter()
        .map(|l| parse_line(l, 1).unwrap())
        .collect();
        let r = run(&specs, MeasAnalysis::Tran, &MeasData::Real(&w));
        assert_eq!(r[0].name, "ratio");
        assert_eq!(r[0].value, 8.0);
    }
}
