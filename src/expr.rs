//! Arithmetic expressions as ngspice accepts them: in `{...}` / `'...'`
//! parameter expressions (numparam, `.param`, `.func`) and in behavioural
//! sources (`B`, `E`/`G` with `VALUE=`), whose expressions also read node
//! voltages `v(a)`, `v(a,b)`, branch currents `i(vsrc)` and `time`.
//!
//! The grammar follows ngspice's: `c ? a : b`, `||`, `&&`, comparisons
//! (`== != < <= > >=`), `+ -`, `* / %`, unary `- + !`, and `^` / `**`
//! (right associative, binding tighter than unary minus). Numbers take SPICE
//! suffixes (`1k`, `2.2meg`, `10pF`). The built-in functions are the union
//! of numparam's (`xpressn.c`) and the B source's (`inpptree.c`, `ptfuncs.c`)
//! with ngspice's definitions: `pow(a,b)` and `a^b` are `|a|^b`,
//! `pwr(a,b)` is `sign(a)|a|^b`, `u(x)` is 0.5 at 0, `log` is the natural
//! logarithm. Statistical functions (`agauss`, `gauss`, `unif`, `aunif`)
//! return their nominal value.
//!
//! Evaluation is generic over [`Num`], so the same tree gives plain values
//! (`f64`) and values with exact partial derivatives ([`Grad`]) for the
//! Newton-Raphson Jacobian of a behavioural source.

use crate::units::parse_value;
use std::collections::HashMap;
use std::fmt;
use std::ops::{Add, Div, Mul, Neg, Sub};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BinOp {
    Add,
    Sub,
    Mul,
    Div,
    Mod,
    Pow,
    Eq,
    Ne,
    Lt,
    Le,
    Gt,
    Ge,
    And,
    Or,
}

impl BinOp {
    fn symbol(self) -> &'static str {
        match self {
            BinOp::Add => "+",
            BinOp::Sub => "-",
            BinOp::Mul => "*",
            BinOp::Div => "/",
            BinOp::Mod => "%",
            BinOp::Pow => "^",
            BinOp::Eq => "==",
            BinOp::Ne => "!=",
            BinOp::Lt => "<",
            BinOp::Le => "<=",
            BinOp::Gt => ">",
            BinOp::Ge => ">=",
            BinOp::And => "&&",
            BinOp::Or => "||",
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub enum Expr {
    Num(f64),
    /// A parameter, `.func` argument, or a runtime variable such as `time`.
    Var(String),
    /// Runtime input `k` (a resolved `v(...)`, `i(...)` or `time`).
    Input(usize),
    /// `v(a)` or `v(a,b)`: node voltage (difference).
    Volt(String, Option<String>),
    /// `i(name)`: branch current of a voltage source (or inductor).
    Curr(String),
    Call(String, Vec<Expr>),
    Neg(Box<Expr>),
    Not(Box<Expr>),
    Bin(BinOp, Box<Expr>, Box<Expr>),
    Cond(Box<Expr>, Box<Expr>, Box<Expr>),
}

/// A user function from `.func name(args) {body}`.
#[derive(Debug, Clone, PartialEq)]
pub struct Func {
    pub args: Vec<String>,
    pub body: Expr,
}

pub type Funcs = HashMap<String, Func>;

// ---------------------------------------------------------------- parsing

#[derive(Debug, Clone, PartialEq)]
enum Tok {
    /// Value and source text (kept for node names such as `v(1)`).
    Num(f64, String),
    Ident(String),
    Op(&'static str),
}

const OPS: &[&str] = &[
    "**", "==", "!=", "<>", "<=", ">=", "&&", "||", "+", "-", "*", "/", "%", "^", "(", ")", ",",
    "?", ":", "<", ">", "!", "=",
];

fn is_ident_start(c: char) -> bool {
    c.is_ascii_alphabetic() || c == '_'
}

fn is_ident_char(c: char) -> bool {
    c.is_ascii_alphanumeric() || matches!(c, '_' | '.' | '#' | '$' | '@' | '[' | ']')
}

fn lex(s: &str) -> Result<Vec<Tok>, String> {
    let chars: Vec<char> = s.chars().collect();
    let mut out = Vec::new();
    let mut i = 0;
    while i < chars.len() {
        // Nested `{...}` (parameter braces inside a behavioural expression)
        // group like parentheses.
        let c = match chars[i] {
            '{' => '(',
            '}' => ')',
            c => c,
        };
        if c.is_whitespace() {
            i += 1;
        } else if c.is_ascii_digit()
            || (c == '.' && chars.get(i + 1).is_some_and(|d| d.is_ascii_digit()))
        {
            let start = i;
            while i < chars.len() && (chars[i].is_ascii_digit() || chars[i] == '.') {
                i += 1;
            }
            // Exponent.
            if i < chars.len() && (chars[i] == 'e' || chars[i] == 'E') {
                let mut j = i + 1;
                if j < chars.len() && (chars[j] == '+' || chars[j] == '-') {
                    j += 1;
                }
                if j < chars.len() && chars[j].is_ascii_digit() {
                    while j < chars.len() && chars[j].is_ascii_digit() {
                        j += 1;
                    }
                    i = j;
                }
            }
            // Scale suffix and unit letters.
            while i < chars.len() && chars[i].is_ascii_alphabetic() {
                i += 1;
            }
            let text: String = chars[start..i].iter().collect();
            let v = parse_value(&text).ok_or_else(|| format!("bad number '{}'", text))?;
            out.push(Tok::Num(v, text.to_ascii_lowercase()));
        } else if is_ident_start(c) {
            let start = i;
            while i < chars.len() && is_ident_char(chars[i]) {
                i += 1;
            }
            out.push(Tok::Ident(
                chars[start..i]
                    .iter()
                    .collect::<String>()
                    .to_ascii_lowercase(),
            ));
        } else {
            let mut rest: String = chars[i..chars.len().min(i + 2)].iter().collect();
            rest.replace_range(..c.len_utf8().min(rest.len()), &c.to_string());
            let op = OPS
                .iter()
                .find(|op| rest.starts_with(**op))
                .ok_or_else(|| format!("unexpected character '{}'", c))?;
            out.push(Tok::Op(op));
            i += op.len();
        }
    }
    Ok(out)
}

struct Parser<'a> {
    toks: Vec<Tok>,
    pos: usize,
    src: &'a str,
}

impl Parser<'_> {
    fn peek_op(&self) -> Option<&'static str> {
        match self.toks.get(self.pos) {
            Some(Tok::Op(o)) => Some(o),
            _ => None,
        }
    }

    fn eat(&mut self, op: &str) -> bool {
        if self.peek_op() == Some(op) || (op == "!=" && self.peek_op() == Some("<>")) {
            self.pos += 1;
            true
        } else {
            false
        }
    }

    fn expect(&mut self, op: &str) -> Result<(), String> {
        if self.eat(op) {
            Ok(())
        } else {
            Err(format!("expected '{}' in '{}'", op, self.src))
        }
    }

    fn ternary(&mut self) -> Result<Expr, String> {
        let c = self.or()?;
        if self.eat("?") {
            let a = self.ternary()?;
            self.expect(":")?;
            let b = self.ternary()?;
            return Ok(Expr::Cond(Box::new(c), Box::new(a), Box::new(b)));
        }
        Ok(c)
    }

    fn binary_level(
        &mut self,
        ops: &[(&str, BinOp)],
        next: fn(&mut Self) -> Result<Expr, String>,
    ) -> Result<Expr, String> {
        let mut lhs = next(self)?;
        'outer: loop {
            for &(s, op) in ops {
                if self.eat(s) {
                    let rhs = next(self)?;
                    lhs = Expr::Bin(op, Box::new(lhs), Box::new(rhs));
                    continue 'outer;
                }
            }
            return Ok(lhs);
        }
    }

    fn or(&mut self) -> Result<Expr, String> {
        self.binary_level(&[("||", BinOp::Or)], Self::and)
    }
    fn and(&mut self) -> Result<Expr, String> {
        self.binary_level(&[("&&", BinOp::And)], Self::cmp)
    }
    fn cmp(&mut self) -> Result<Expr, String> {
        self.binary_level(
            &[
                ("==", BinOp::Eq),
                ("!=", BinOp::Ne),
                ("<=", BinOp::Le),
                (">=", BinOp::Ge),
                ("<", BinOp::Lt),
                (">", BinOp::Gt),
            ],
            Self::add,
        )
    }
    fn add(&mut self) -> Result<Expr, String> {
        self.binary_level(&[("+", BinOp::Add), ("-", BinOp::Sub)], Self::mul)
    }
    fn mul(&mut self) -> Result<Expr, String> {
        self.binary_level(
            &[("*", BinOp::Mul), ("/", BinOp::Div), ("%", BinOp::Mod)],
            Self::unary,
        )
    }

    fn unary(&mut self) -> Result<Expr, String> {
        if self.eat("-") {
            let e = self.unary()?;
            return Ok(match e {
                Expr::Num(v) => Expr::Num(-v),
                e => Expr::Neg(Box::new(e)),
            });
        }
        if self.eat("+") {
            return self.unary();
        }
        if self.eat("!") {
            return Ok(Expr::Not(Box::new(self.unary()?)));
        }
        self.power()
    }

    fn power(&mut self) -> Result<Expr, String> {
        let base = self.primary()?;
        if self.eat("^") || self.eat("**") {
            // Right associative; the exponent may carry a sign.
            let exp = self.unary()?;
            return Ok(Expr::Bin(BinOp::Pow, Box::new(base), Box::new(exp)));
        }
        Ok(base)
    }

    /// Raw node or source name inside `v(...)` / `i(...)`: any tokens up to
    /// `,` or `)`, glued back together (node names such as `1` or `x1.n2`).
    fn raw_name(&mut self) -> Result<String, String> {
        let mut s = String::new();
        while let Some(t) = self.toks.get(self.pos) {
            match t {
                Tok::Op(",") | Tok::Op(")") => break,
                Tok::Op(o) => s.push_str(o),
                Tok::Ident(n) => s.push_str(n),
                Tok::Num(_, text) => s.push_str(text),
            }
            self.pos += 1;
        }
        if s.is_empty() {
            return Err(format!("empty name in '{}'", self.src));
        }
        Ok(s)
    }

    fn primary(&mut self) -> Result<Expr, String> {
        match self.toks.get(self.pos).cloned() {
            Some(Tok::Num(v, _)) => {
                self.pos += 1;
                Ok(Expr::Num(v))
            }
            Some(Tok::Op("(")) => {
                self.pos += 1;
                let e = self.ternary()?;
                self.expect(")")?;
                Ok(e)
            }
            Some(Tok::Ident(name)) => {
                self.pos += 1;
                if !self.eat("(") {
                    return Ok(Expr::Var(name));
                }
                if name == "v" {
                    let a = self.raw_name()?;
                    let b = if self.eat(",") {
                        Some(self.raw_name()?)
                    } else {
                        None
                    };
                    self.expect(")")?;
                    return Ok(Expr::Volt(a, b));
                }
                if name == "i" {
                    let a = self.raw_name()?;
                    self.expect(")")?;
                    return Ok(Expr::Curr(a));
                }
                let mut args = Vec::new();
                if !self.eat(")") {
                    loop {
                        args.push(self.ternary()?);
                        if self.eat(")") {
                            break;
                        }
                        self.expect(",")?;
                    }
                }
                Ok(Expr::Call(name, args))
            }
            Some(Tok::Op(o)) => Err(format!("unexpected '{}' in '{}'", o, self.src)),
            None => Err(format!("unexpected end of expression '{}'", self.src)),
        }
    }
}

impl Expr {
    /// Parse a whole expression (without the surrounding braces).
    pub fn parse(s: &str) -> Result<Expr, String> {
        let toks = lex(s)?;
        let mut p = Parser {
            toks,
            pos: 0,
            src: s,
        };
        let e = p.ternary()?;
        if p.pos != p.toks.len() {
            return Err(format!("unexpected text after expression '{}'", s));
        }
        Ok(e)
    }

    /// Call `f` on every node of the tree.
    pub fn visit(&self, f: &mut impl FnMut(&Expr)) {
        f(self);
        match self {
            Expr::Call(_, a) => a.iter().for_each(|e| e.visit(f)),
            Expr::Neg(a) | Expr::Not(a) => a.visit(f),
            Expr::Bin(_, a, b) => {
                a.visit(f);
                b.visit(f);
            }
            Expr::Cond(a, b, c) => {
                a.visit(f);
                b.visit(f);
                c.visit(f);
            }
            _ => {}
        }
    }

    /// Rebuild the tree bottom-up, replacing nodes for which `f` returns
    /// `Some`.
    pub fn map(&self, f: &mut impl FnMut(&Expr) -> Option<Expr>) -> Expr {
        if let Some(e) = f(self) {
            return e;
        }
        match self {
            Expr::Call(n, a) => Expr::Call(n.clone(), a.iter().map(|e| e.map(f)).collect()),
            Expr::Neg(a) => Expr::Neg(Box::new(a.map(f))),
            Expr::Not(a) => Expr::Not(Box::new(a.map(f))),
            Expr::Bin(op, a, b) => Expr::Bin(*op, Box::new(a.map(f)), Box::new(b.map(f))),
            Expr::Cond(a, b, c) => {
                Expr::Cond(Box::new(a.map(f)), Box::new(b.map(f)), Box::new(c.map(f)))
            }
            e => e.clone(),
        }
    }

    /// Whether the expression reads anything only known while simulating
    /// (node voltages, branch currents, or the given runtime variables).
    pub fn is_runtime(&self, runtime_vars: &[&str]) -> bool {
        let mut r = false;
        self.visit(&mut |e| match e {
            Expr::Volt(..) | Expr::Curr(_) | Expr::Input(_) => r = true,
            Expr::Var(v) if runtime_vars.contains(&v.as_str()) => r = true,
            Expr::Call(n, _) if n == "ddt" => r = true,
            _ => {}
        });
        r
    }

    /// Value with every variable looked up in `vars` and no runtime inputs.
    pub fn eval(&self, vars: &dyn Fn(&str) -> Option<f64>, funcs: &Funcs) -> Result<f64, String> {
        self.eval_with::<f64>(&|n| vars(n), funcs, &[])
    }

    /// Generic evaluation; `inputs[k]` is the value of `Expr::Input(k)`.
    pub fn eval_with<T: Num>(
        &self,
        vars: &dyn Fn(&str) -> Option<T>,
        funcs: &Funcs,
        inputs: &[T],
    ) -> Result<T, String> {
        let ev = |e: &Expr| e.eval_with(vars, funcs, inputs);
        Ok(match self {
            Expr::Num(v) => T::cst(*v),
            Expr::Var(n) => match vars(n) {
                Some(v) => v,
                None => match n.as_str() {
                    "pi" => T::cst(std::f64::consts::PI),
                    "e" => T::cst(std::f64::consts::E),
                    _ => return Err(format!("unknown parameter '{}'", n)),
                },
            },
            Expr::Input(k) => inputs[*k].clone(),
            Expr::Volt(a, b) => {
                return Err(match b {
                    Some(b) => format!("v({},{}) cannot be used here", a, b),
                    None => format!("v({}) cannot be used here", a),
                })
            }
            Expr::Curr(a) => return Err(format!("i({}) cannot be used here", a)),
            Expr::Neg(a) => -ev(a)?,
            Expr::Not(a) => T::cst(if ev(a)?.val() == 0.0 { 1.0 } else { 0.0 }),
            Expr::Cond(c, a, b) => {
                if ev(c)?.val() != 0.0 {
                    ev(a)?
                } else {
                    ev(b)?
                }
            }
            Expr::Bin(op, a, b) => {
                let (x, y) = (ev(a)?, ev(b)?);
                let truth = |t: bool| T::cst(if t { 1.0 } else { 0.0 });
                match op {
                    BinOp::Add => x + y,
                    BinOp::Sub => x - y,
                    BinOp::Mul => x * y,
                    BinOp::Div => x / y,
                    BinOp::Mod => {
                        let r = x.val() % y.val();
                        x.map(r, 1.0)
                    }
                    BinOp::Pow => pow_abs(x, y),
                    BinOp::Eq => truth(x.val() == y.val()),
                    BinOp::Ne => truth(x.val() != y.val()),
                    BinOp::Lt => truth(x.val() < y.val()),
                    BinOp::Le => truth(x.val() <= y.val()),
                    BinOp::Gt => truth(x.val() > y.val()),
                    BinOp::Ge => truth(x.val() >= y.val()),
                    BinOp::And => truth(x.val() != 0.0 && y.val() != 0.0),
                    BinOp::Or => truth(x.val() != 0.0 || y.val() != 0.0),
                }
            }
            Expr::Call(name, args) => {
                if let Some(f) = funcs.get(name) {
                    if f.args.len() != args.len() {
                        return Err(format!(
                            "function '{}' takes {} arguments, {} given",
                            name,
                            f.args.len(),
                            args.len()
                        ));
                    }
                    let vals = args.iter().map(ev).collect::<Result<Vec<T>, _>>()?;
                    let local = |n: &str| {
                        f.args
                            .iter()
                            .position(|a| a == n)
                            .map(|k| vals[k].clone())
                            .or_else(|| vars(n))
                    };
                    return f.body.eval_with(&local, funcs, inputs);
                }
                let vals = args.iter().map(ev).collect::<Result<Vec<T>, _>>()?;
                builtin(name, vals)?
            }
        })
    }
}

/// `|a|^b`, as ngspice's `^` and `pow`, with ngspice's derivative
/// (`pwr(a, b-1) * b` with respect to `a`).
fn pow_abs<T: Num>(a: T, b: T) -> T {
    let (x, y) = (a.val(), b.val());
    let v = x.abs().powf(y);
    let dx = if x == 0.0 && y < 1.0 {
        0.0
    } else {
        y * x.signum() * x.abs().powf(y - 1.0)
    };
    let dy = if x == 0.0 { 0.0 } else { v * x.abs().ln() };
    T::map2(&a, &b, v, dx, dy)
}

fn builtin<T: Num>(name: &str, a: Vec<T>) -> Result<T, String> {
    let need = |n: usize| -> Result<(), String> {
        if a.len() == n {
            Ok(())
        } else {
            Err(format!("function '{}' takes {} argument(s)", name, n))
        }
    };
    let one = |f: fn(f64) -> f64, df: fn(f64) -> f64| -> Result<T, String> {
        need(1)?;
        let x = a[0].val();
        Ok(a[0].map(f(x), df(x)))
    };
    match name {
        "abs" => one(f64::abs, f64::signum),
        "sqrt" => one(
            |x| if x < 0.0 { 0.0 } else { x.sqrt() },
            |x| if x <= 0.0 { 0.0 } else { 0.5 / x.sqrt() },
        ),
        "sqr" => one(|x| x * x, |x| 2.0 * x),
        "exp" => one(f64::exp, f64::exp),
        "ln" | "log" => one(|x| if x == 0.0 { -1e99 } else { x.ln() }, |x| 1.0 / x),
        "log10" => one(f64::log10, |x| 1.0 / (x * std::f64::consts::LN_10)),
        "sin" => one(f64::sin, f64::cos),
        "cos" => one(f64::cos, |x| -x.sin()),
        "tan" => one(f64::tan, |x| 1.0 / (x.cos() * x.cos())),
        "asin" => one(f64::asin, |x| 1.0 / (1.0 - x * x).sqrt()),
        "acos" => one(f64::acos, |x| -1.0 / (1.0 - x * x).sqrt()),
        "atan" | "arctan" => one(f64::atan, |x| 1.0 / (1.0 + x * x)),
        "sinh" => one(f64::sinh, f64::cosh),
        "cosh" => one(f64::cosh, f64::sinh),
        "tanh" => one(f64::tanh, |x| 1.0 - x.tanh() * x.tanh()),
        "asinh" => one(f64::asinh, |x| 1.0 / (x * x + 1.0).sqrt()),
        "acosh" => one(f64::acosh, |x| 1.0 / (x * x - 1.0).sqrt()),
        "atanh" => one(f64::atanh, |x| 1.0 / (1.0 - x * x)),
        "int" => one(f64::trunc, |_| 0.0),
        "nint" => one(round_half_even, |_| 0.0),
        "floor" => one(f64::floor, |_| 0.0),
        "ceil" => one(f64::ceil, |_| 0.0),
        "sgn" => one(
            |x| {
                if x > 0.0 {
                    1.0
                } else if x < 0.0 {
                    -1.0
                } else {
                    0.0
                }
            },
            |_| 0.0,
        ),
        "u" => one(
            |x| {
                if x > 0.0 {
                    1.0
                } else if x < 0.0 {
                    0.0
                } else {
                    0.5
                }
            },
            |_| 0.0,
        ),
        "u2" => one(
            |x| x.clamp(0.0, 1.0),
            |x| if x > 0.0 && x <= 1.0 { 1.0 } else { 0.0 },
        ),
        "uramp" => one(|x| x.max(0.0), |x| if x > 0.0 { 1.0 } else { 0.0 }),
        "eq0" => one(|x| (x == 0.0) as i32 as f64, |_| 0.0),
        "ne0" => one(|x| (x != 0.0) as i32 as f64, |_| 0.0),
        "gt0" => one(|x| (x > 0.0) as i32 as f64, |_| 0.0),
        "lt0" => one(|x| (x < 0.0) as i32 as f64, |_| 0.0),
        "ge0" => one(|x| (x >= 0.0) as i32 as f64, |_| 0.0),
        "le0" => one(|x| (x <= 0.0) as i32 as f64, |_| 0.0),
        "pow" => {
            need(2)?;
            let mut it = a.into_iter();
            Ok(pow_abs(it.next().unwrap(), it.next().unwrap()))
        }
        "pwr" => {
            need(2)?;
            let (x, y) = (a[0].val(), a[1].val());
            let v = x.signum() * x.abs().powf(y);
            let dx = if x == 0.0 {
                0.0
            } else {
                y * x.abs().powf(y - 1.0)
            };
            let dy = if x == 0.0 { 0.0 } else { v * x.abs().ln() };
            Ok(T::map2(&a[0], &a[1], v, dx, dy))
        }
        "min" | "max" => {
            if a.is_empty() {
                return Err(format!("function '{}' needs arguments", name));
            }
            let mut it = a.into_iter();
            let mut best = it.next().unwrap();
            for x in it {
                let better = if name == "min" {
                    x.val() < best.val()
                } else {
                    x.val() > best.val()
                };
                if better {
                    best = x;
                }
            }
            Ok(best)
        }
        "limit" => {
            need(3)?;
            let mut it = a.into_iter();
            let (x, lo, hi) = (it.next().unwrap(), it.next().unwrap(), it.next().unwrap());
            Ok(if x.val() < lo.val() {
                lo
            } else if x.val() > hi.val() {
                hi
            } else {
                x
            })
        }
        "if" | "ternary_fcn" => {
            need(3)?;
            let mut it = a.into_iter();
            let c = it.next().unwrap();
            let (x, y) = (it.next().unwrap(), it.next().unwrap());
            Ok(if c.val() != 0.0 { x } else { y })
        }
        // `pwl(x, x1, y1, x2, y2, ...)`: ngspice's B-source table, linear
        // between points and extrapolated along the end segments.
        "pwl" | "xpwl" => {
            if a.len() < 5 || a.len().is_multiple_of(2) {
                return Err(format!("{}() needs x and at least two (x, y) pairs", name));
            }
            let x = a[0].val();
            let pts: Vec<(f64, f64)> = a[1..].chunks(2).map(|p| (p[0].val(), p[1].val())).collect();
            let (v, dv) = if name == "pwl" {
                pwl_linear(&pts, x)
            } else {
                pwl_smooth(&pts, x)
            };
            Ok(a[0].map(v, dv))
        }
        "atan2" => {
            need(2)?;
            let (y, x) = (a[0].val(), a[1].val());
            let r2 = x * x + y * y;
            Ok(T::map2(&a[0], &a[1], y.atan2(x), x / r2, -y / r2))
        }
        // Monte Carlo functions: the nominal value (ngspice draws a random
        // number; a deterministic run needs the nominal one).
        "agauss" | "gauss" | "aunif" | "unif" => {
            if a.is_empty() {
                return Err(format!("function '{}' needs arguments", name));
            }
            Ok(a.into_iter().next().unwrap())
        }
        _ => Err(format!("unknown function '{}'", name)),
    }
}

/// ngspice's `PTpwl`: piecewise linear through `pts`, extrapolated along
/// the first and last segments. Returns the value and slope.
fn pwl_linear(pts: &[(f64, f64)], x: f64) -> (f64, f64) {
    let (mut k0, mut k1) = (0, pts.len() - 1);
    while k1 - k0 > 1 {
        let k = (k0 + k1) / 2;
        if pts[k].0 > x {
            k1 = k;
        } else {
            k0 = k;
        }
    }
    let slope = (pts[k1].1 - pts[k0].1) / (pts[k1].0 - pts[k0].0);
    (pts[k0].1 + slope * (x - pts[k0].0), slope)
}

/// The transfer curve of ngspice's XSPICE `pwl` code model as used for
/// `E`/`G` `TABLE` sources (`input_domain=0.1 fraction=TRUE limit=TRUE`):
/// constant beyond the end points, linear between points, with each corner
/// rounded by a parabola over a tenth of the shorter adjacent segment
/// (`cm_smooth_corner`). Returns the value and slope.
fn pwl_smooth(pts: &[(f64, f64)], xin: f64) -> (f64, f64) {
    let n = pts.len();
    let mut x = Vec::with_capacity(n + 2);
    let mut y = Vec::with_capacity(n + 2);
    x.push(2.0 * pts[0].0 - pts[1].0);
    y.push(pts[0].1);
    for p in pts {
        x.push(p.0);
        y.push(p.1);
    }
    x.push(2.0 * pts[n - 1].0 - pts[n - 2].0);
    y.push(pts[n - 1].1);
    let size = n + 2;
    if xin <= (x[0] + x[1]) / 2.0 {
        let s = (y[1] - y[0]) / (x[1] - x[0]);
        return (y[0] + (xin - x[0]) * s, s);
    }
    if xin >= (x[size - 2] + x[size - 1]) / 2.0 {
        let s = (y[size - 1] - y[size - 2]) / (x[size - 1] - x[size - 2]);
        return (y[size - 1] + (xin - x[size - 1]) * s, s);
    }
    for i in 1..size - 1 {
        if xin < (x[i] + x[i + 1]) / 2.0 {
            let lower_seg = x[i] - x[i - 1];
            let upper_seg = x[i + 1] - x[i];
            let domain = 0.1 * lower_seg.min(upper_seg);
            let lower_slope = (y[i] - y[i - 1]) / lower_seg;
            let upper_slope = (y[i + 1] - y[i]) / upper_seg;
            if xin < x[i] - domain {
                return (y[i] + (xin - x[i]) * lower_slope, lower_slope);
            }
            if xin < x[i] + domain {
                let x_upper = x[i] + domain;
                let y_upper = y[i] + upper_slope * domain;
                let a = (upper_slope - lower_slope) / 4.0 / domain;
                let b = upper_slope - 2.0 * a * x_upper;
                let c = y_upper - a * x_upper * x_upper - b * x_upper;
                return (a * xin * xin + b * xin + c, 2.0 * a * xin + b);
            }
            return (y[i] + (xin - x[i]) * upper_slope, upper_slope);
        }
    }
    (y[size - 1], 0.0)
}

/// Round half-way cases to even, as C's `nearbyint`.
fn round_half_even(x: f64) -> f64 {
    let r = x.round();
    if (x - x.trunc()).abs() == 0.5 {
        2.0 * (x / 2.0).round()
    } else {
        r
    }
}

/// Shortest decimal that reads back as the same `f64`, in a form every
/// SPICE number parser accepts (`1e-6`, `2.5e3`, `-4e0`).
pub fn fmt_num(v: f64) -> String {
    format!("{:e}", v)
}

impl fmt::Display for Expr {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Expr::Num(v) => {
                if *v < 0.0 {
                    write!(f, "({})", fmt_num(*v))
                } else {
                    write!(f, "{}", fmt_num(*v))
                }
            }
            Expr::Var(n) => write!(f, "{}", n),
            Expr::Input(k) => write!(f, "$input{}", k),
            Expr::Volt(a, None) => write!(f, "v({})", a),
            Expr::Volt(a, Some(b)) => write!(f, "v({},{})", a, b),
            Expr::Curr(a) => write!(f, "i({})", a),
            Expr::Call(n, args) => {
                write!(f, "{}(", n)?;
                for (k, a) in args.iter().enumerate() {
                    if k > 0 {
                        write!(f, ",")?;
                    }
                    write!(f, "{}", a)?;
                }
                write!(f, ")")
            }
            Expr::Neg(a) => write!(f, "(-{})", a),
            Expr::Not(a) => write!(f, "(!{})", a),
            Expr::Bin(op, a, b) => write!(f, "({}{}{})", a, op.symbol(), b),
            Expr::Cond(c, a, b) => write!(f, "({}?{}:{})", c, a, b),
        }
    }
}

// ------------------------------------------------------- numeric backends

/// A number type expressions can be evaluated in.
pub trait Num:
    Clone
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + Div<Output = Self>
    + Neg<Output = Self>
{
    fn cst(v: f64) -> Self;
    fn val(&self) -> f64;
    /// `f(self)` given its value `v` and derivative `dv`.
    fn map(&self, v: f64, dv: f64) -> Self;
    /// `f(a, b)` given its value and partial derivatives.
    fn map2(a: &Self, b: &Self, v: f64, da: f64, db: f64) -> Self;
}

impl Num for f64 {
    fn cst(v: f64) -> f64 {
        v
    }
    fn val(&self) -> f64 {
        *self
    }
    fn map(&self, v: f64, _: f64) -> f64 {
        v
    }
    fn map2(_: &f64, _: &f64, v: f64, _: f64, _: f64) -> f64 {
        v
    }
}

/// A value with its gradient with respect to a behavioural source's inputs.
#[derive(Debug, Clone, PartialEq)]
pub struct Grad {
    pub v: f64,
    /// Partial derivatives; empty means all zero (a constant).
    pub d: Vec<f64>,
}

impl Grad {
    pub fn var(k: usize, n: usize, v: f64) -> Grad {
        let mut d = vec![0.0; n];
        d[k] = 1.0;
        Grad { v, d }
    }

    fn combine(a: &Grad, b: &Grad, v: f64, da: f64, db: f64) -> Grad {
        let n = a.d.len().max(b.d.len());
        let mut d = vec![0.0; n];
        for (k, x) in a.d.iter().enumerate() {
            d[k] += da * x;
        }
        for (k, x) in b.d.iter().enumerate() {
            d[k] += db * x;
        }
        Grad { v, d }
    }
}

impl Num for Grad {
    fn cst(v: f64) -> Grad {
        Grad { v, d: Vec::new() }
    }
    fn val(&self) -> f64 {
        self.v
    }
    fn map(&self, v: f64, dv: f64) -> Grad {
        Grad {
            v,
            d: self.d.iter().map(|x| x * dv).collect(),
        }
    }
    fn map2(a: &Grad, b: &Grad, v: f64, da: f64, db: f64) -> Grad {
        Grad::combine(a, b, v, da, db)
    }
}

impl Add for Grad {
    type Output = Grad;
    fn add(self, o: Grad) -> Grad {
        Grad::combine(&self, &o, self.v + o.v, 1.0, 1.0)
    }
}
impl Sub for Grad {
    type Output = Grad;
    fn sub(self, o: Grad) -> Grad {
        Grad::combine(&self, &o, self.v - o.v, 1.0, -1.0)
    }
}
impl Mul for Grad {
    type Output = Grad;
    fn mul(self, o: Grad) -> Grad {
        Grad::combine(&self, &o, self.v * o.v, o.v, self.v)
    }
}
impl Div for Grad {
    type Output = Grad;
    fn div(self, o: Grad) -> Grad {
        let v = self.v / o.v;
        Grad::combine(&self, &o, v, 1.0 / o.v, -v / o.v)
    }
}
impl Neg for Grad {
    type Output = Grad;
    fn neg(self) -> Grad {
        Grad {
            v: -self.v,
            d: self.d.iter().map(|x| -x).collect(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ev(s: &str) -> f64 {
        let p: HashMap<String, f64> = [("a".to_string(), 2.0), ("b".to_string(), 3.0)].into();
        Expr::parse(s)
            .unwrap()
            .eval(&|n| p.get(n).copied(), &Funcs::new())
            .unwrap()
    }

    #[test]
    fn arithmetic_and_precedence() {
        assert_eq!(ev("1+2*3"), 7.0);
        assert_eq!(ev("(1+2)*3"), 9.0);
        assert_eq!(ev("-2^2"), -4.0);
        assert_eq!(ev("2^3^2"), 512.0);
        assert_eq!(ev("2**-1"), 0.5);
        assert_eq!(ev("a*b+1k"), 1006.0);
        assert_eq!(ev("10/4"), 2.5);
        assert!((ev("1meg*2u") - 2.0).abs() < 1e-12);
        assert_eq!(ev("a > 1 ? b : 0"), 3.0);
        assert_eq!(ev("a < 1 || b == 3"), 1.0);
        assert_eq!(ev("!(a == 2)"), 0.0);
        assert_eq!(ev("max(a, b, 1)"), 3.0);
        assert_eq!(ev("pwr(-2, 2)"), -4.0);
        assert_eq!(ev("pow(-2, 2)"), 4.0);
        assert_eq!(ev("nint(2.5)"), 2.0);
        assert_eq!(ev("u(0)"), 0.5);
        assert_eq!(ev("limit(5, 0, 1)"), 1.0);
        assert!((ev("2*pi") - 2.0 * std::f64::consts::PI).abs() < 1e-15);
    }

    #[test]
    fn user_functions() {
        let mut funcs = Funcs::new();
        funcs.insert(
            "f".into(),
            Func {
                args: vec!["x".into(), "y".into()],
                body: Expr::parse("x*y + a").unwrap(),
            },
        );
        let e = Expr::parse("f(2, 3) + 1").unwrap();
        let v = e.eval(&|n| (n == "a").then_some(10.0), &funcs).unwrap();
        assert_eq!(v, 17.0);
    }

    #[test]
    fn runtime_references() {
        let e = Expr::parse("v(1) - v(x1.out, 0)*i(vdd) + time").unwrap();
        let mut refs = Vec::new();
        e.visit(&mut |n| match n {
            Expr::Volt(a, b) => refs.push(format!("v {} {:?}", a, b)),
            Expr::Curr(a) => refs.push(format!("i {}", a)),
            _ => {}
        });
        assert_eq!(refs, ["v 1 None", "v x1.out Some(\"0\")", "i vdd"]);
        assert!(e.is_runtime(&["time"]));
        // Printing gives an expression that parses back to the same tree.
        assert_eq!(Expr::parse(&e.to_string()).unwrap(), e);
    }

    #[test]
    fn gradients() {
        let e = Expr::parse("x^3 + 2*x*y").unwrap().map(&mut |n| match n {
            Expr::Var(v) if v == "x" => Some(Expr::Input(0)),
            Expr::Var(v) if v == "y" => Some(Expr::Input(1)),
            _ => None,
        });
        let g = e
            .eval_with(
                &|_| None,
                &Funcs::new(),
                &[Grad::var(0, 2, 2.0), Grad::var(1, 2, 5.0)],
            )
            .unwrap();
        assert_eq!(g.v, 8.0 + 20.0);
        assert_eq!(g.d, vec![3.0 * 4.0 + 10.0, 4.0]);
    }
}
