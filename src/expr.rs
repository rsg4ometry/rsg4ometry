//! Expression parsing and evaluation compatible with the CLHEP evaluator
//! used by Geant4 for GDML.
//!
//! Expressions are kept symbolically (as strings) in the registry, just as
//! pyg4ometry does, and evaluated on demand against a [`Context`].

use crate::error::{Error, Result};
use std::fmt;

/// A symbolic expression, stored as its source text.
#[derive(Clone, Debug, PartialEq, Default)]
pub struct Expr(pub String);

impl Expr {
    pub fn new(s: impl Into<String>) -> Self {
        Expr(s.into())
    }
    pub fn as_str(&self) -> &str {
        &self.0
    }
    /// Evaluate against the given context.
    pub fn eval(&self, ctx: &dyn Context) -> Result<f64> {
        eval_str(&self.0, ctx)
    }
    /// Identifiers (variables) referenced by this expression.
    pub fn identifiers(&self) -> Vec<String> {
        identifiers(&self.0).unwrap_or_default()
    }
    pub fn is_empty(&self) -> bool {
        self.0.trim().is_empty()
    }
}

impl fmt::Display for Expr {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}

impl From<f64> for Expr {
    fn from(v: f64) -> Self {
        Expr(format_f64(v))
    }
}
impl From<i32> for Expr {
    fn from(v: i32) -> Self {
        Expr(v.to_string())
    }
}
impl From<i64> for Expr {
    fn from(v: i64) -> Self {
        Expr(v.to_string())
    }
}
impl From<usize> for Expr {
    fn from(v: usize) -> Self {
        Expr(v.to_string())
    }
}
impl From<&str> for Expr {
    fn from(v: &str) -> Self {
        Expr(v.to_string())
    }
}
impl From<String> for Expr {
    fn from(v: String) -> Self {
        Expr(v)
    }
}
impl From<&String> for Expr {
    fn from(v: &String) -> Self {
        Expr(v.clone())
    }
}

// ---------- building expressions (pyg4ometry's `gdml.Defines` operators) ----------

impl Expr {
    /// The expression parenthesised, as an operand.
    fn operand(&self) -> String {
        let s = self.0.trim();
        let simple = !s.is_empty() && s.chars().all(|c| c.is_alphanumeric() || c == '_' || c == '.') && !s.starts_with('-');
        if simple { s.to_string() } else { format!("({s})") }
    }
    /// `name(self)`.
    pub fn apply(&self, func: &str) -> Expr {
        Expr(format!("{func}({})", self.0))
    }
    /// `pow(self, e)`.
    pub fn pow(&self, e: impl Into<Expr>) -> Expr {
        Expr(format!("pow({},{})", self.0, e.into().0))
    }
}

macro_rules! binop {
    ($tr:ident, $f:ident, $op:literal) => {
        impl<T: Into<Expr>> std::ops::$tr<T> for Expr {
            type Output = Expr;
            fn $f(self, o: T) -> Expr {
                Expr(format!(concat!("{}", $op, "{}"), self.operand(), o.into().operand()))
            }
        }
        impl<T: Into<Expr>> std::ops::$tr<T> for &Expr {
            type Output = Expr;
            fn $f(self, o: T) -> Expr {
                std::ops::$tr::$f(self.clone(), o)
            }
        }
        impl std::ops::$tr<Expr> for f64 {
            type Output = Expr;
            fn $f(self, o: Expr) -> Expr {
                std::ops::$tr::$f(Expr::from(self), o)
            }
        }
        impl std::ops::$tr<&Expr> for f64 {
            type Output = Expr;
            fn $f(self, o: &Expr) -> Expr {
                std::ops::$tr::$f(Expr::from(self), o.clone())
            }
        }
    };
}
binop!(Add, add, "+");
binop!(Sub, sub, "-");
binop!(Mul, mul, "*");
binop!(Div, div, "/");

impl std::ops::Neg for Expr {
    type Output = Expr;
    fn neg(self) -> Expr {
        Expr(format!("-{}", self.operand()))
    }
}
impl std::ops::Neg for &Expr {
    type Output = Expr;
    fn neg(self) -> Expr {
        -self.clone()
    }
}
impl From<&Expr> for Expr {
    fn from(v: &Expr) -> Self {
        v.clone()
    }
}

/// Functions building expressions (pyg4ometry `gdml.sin`, `gdml.min`, ...).
pub mod func {
    use super::Expr;
    macro_rules! f1 {
        ($($n:ident),*) => {$(
            pub fn $n(x: impl Into<Expr>) -> Expr {
                x.into().apply(stringify!($n))
            }
        )*};
    }
    f1!(sin, cos, tan, exp, log, log10, sqrt, asin, acos, atan, abs);
    pub fn pow(x: impl Into<Expr>, e: impl Into<Expr>) -> Expr {
        x.into().pow(e)
    }
    pub fn min(a: impl Into<Expr>, b: impl Into<Expr>) -> Expr {
        Expr(format!("min({},{})", a.into().0, b.into().0))
    }
    pub fn max(a: impl Into<Expr>, b: impl Into<Expr>) -> Expr {
        Expr(format!("max({},{})", a.into().0, b.into().0))
    }
}

/// A number as pyg4ometry writes it into an expression string
/// (`upgradeToStringExpression`): 15 decimal places.
pub fn format_fixed(v: f64) -> String {
    format!("{v:.15}")
}

/// Shortest round-trip representation of a float.
pub fn format_f64(v: f64) -> String {
    if v == v.trunc() && v.abs() < 1e15 {
        format!("{}", v as i64)
    } else {
        format!("{}", v)
    }
}

/// Variable resolution for expression evaluation.
pub trait Context {
    fn lookup(&self, name: &str) -> Result<f64>;
    /// Matrix element lookup, `name[i]` or `name[i,j]` (1-based, as in GDML).
    fn lookup_index(&self, name: &str, idx: &[f64]) -> Result<f64> {
        let _ = idx;
        Err(Error::undefined("matrix", name))
    }
}

/// Context that only knows about units and mathematical constants.
pub struct UnitsContext;

impl Context for UnitsContext {
    fn lookup(&self, name: &str) -> Result<f64> {
        crate::units::lookup(name).ok_or_else(|| Error::undefined("variable", name))
    }
}

// ---------------------------------------------------------------- lexer

#[derive(Debug, Clone, PartialEq)]
enum Tok {
    Num(f64),
    Ident(String),
    Op(&'static str),
    LParen,
    RParen,
    LBrack,
    RBrack,
    Comma,
}

fn lex(src: &str) -> Result<Vec<(Tok, usize, usize)>> {
    let b = src.as_bytes();
    let mut i = 0;
    let mut out = Vec::new();
    while i < b.len() {
        let c = b[i];
        if c.is_ascii_whitespace() {
            i += 1;
            continue;
        }
        let start = i;
        if c.is_ascii_digit() || (c == b'.' && i + 1 < b.len() && b[i + 1].is_ascii_digit()) {
            while i < b.len() && (b[i].is_ascii_digit() || b[i] == b'.') {
                i += 1;
            }
            if i < b.len() && (b[i] == b'e' || b[i] == b'E') {
                let mut j = i + 1;
                if j < b.len() && (b[j] == b'+' || b[j] == b'-') {
                    j += 1;
                }
                if j < b.len() && b[j].is_ascii_digit() {
                    i = j;
                    while i < b.len() && b[i].is_ascii_digit() {
                        i += 1;
                    }
                }
            }
            let s = &src[start..i];
            let v: f64 = s.parse().map_err(|_| Error::expr(src, format!("bad number `{s}`")))?;
            out.push((Tok::Num(v), start, i));
            continue;
        }
        if c.is_ascii_alphabetic() || c == b'_' {
            while i < b.len() && (b[i].is_ascii_alphanumeric() || b[i] == b'_') {
                i += 1;
            }
            out.push((Tok::Ident(src[start..i].to_string()), start, i));
            continue;
        }
        let two = if i + 1 < b.len() { &src[i..i + 2] } else { "" };
        let op2: Option<&'static str> = match two {
            "**" => Some("^"),
            "<=" => Some("<="),
            ">=" => Some(">="),
            "==" => Some("=="),
            "!=" => Some("!="),
            "&&" => Some("&&"),
            "||" => Some("||"),
            _ => None,
        };
        if let Some(op) = op2 {
            out.push((Tok::Op(op), i, i + 2));
            i += 2;
            continue;
        }
        let tok = match c {
            b'+' => Tok::Op("+"),
            b'-' => Tok::Op("-"),
            b'*' => Tok::Op("*"),
            b'/' => Tok::Op("/"),
            b'^' => Tok::Op("^"),
            b'%' => Tok::Op("%"),
            b'<' => Tok::Op("<"),
            b'>' => Tok::Op(">"),
            b'!' => Tok::Op("!"),
            b'(' => Tok::LParen,
            b')' => Tok::RParen,
            b'[' => Tok::LBrack,
            b']' => Tok::RBrack,
            b',' => Tok::Comma,
            _ => {
                return Err(Error::expr(src, format!("unexpected character `{}`", c as char)));
            }
        };
        out.push((tok, i, i + 1));
        i += 1;
    }
    Ok(out)
}

// ---------------------------------------------------------------- parser

/// Parsed expression tree.
#[derive(Debug, Clone, PartialEq)]
pub enum Ast {
    Num(f64),
    Var(String),
    Index(String, Vec<Ast>),
    Call(String, Vec<Ast>),
    Neg(Box<Ast>),
    Not(Box<Ast>),
    Bin(&'static str, Box<Ast>, Box<Ast>),
}

struct Parser<'a> {
    src: &'a str,
    toks: Vec<(Tok, usize, usize)>,
    pos: usize,
}

impl<'a> Parser<'a> {
    fn peek(&self) -> Option<&Tok> {
        self.toks.get(self.pos).map(|t| &t.0)
    }
    fn next(&mut self) -> Option<Tok> {
        let t = self.toks.get(self.pos).map(|t| t.0.clone());
        self.pos += 1;
        t
    }
    fn err(&self, msg: &str) -> Error {
        Error::expr(self.src, msg)
    }
    fn expect(&mut self, t: Tok) -> Result<()> {
        match self.next() {
            Some(ref x) if *x == t => Ok(()),
            other => Err(self.err(&format!("expected {:?}, found {:?}", t, other))),
        }
    }

    fn infix_bp(op: &str) -> Option<(u8, u8)> {
        Some(match op {
            "||" => (2, 3),
            "&&" => (4, 5),
            "==" | "!=" => (6, 7),
            "<" | ">" | "<=" | ">=" => (8, 9),
            "+" | "-" => (10, 11),
            "*" | "/" | "%" => (12, 13),
            "^" => (17, 16),
            _ => return None,
        })
    }

    fn args(&mut self, close: Tok) -> Result<Vec<Ast>> {
        let mut args = Vec::new();
        if self.peek() == Some(&close) {
            self.next();
            return Ok(args);
        }
        loop {
            args.push(self.expr(0)?);
            match self.next() {
                Some(Tok::Comma) => continue,
                Some(ref t) if *t == close => break,
                other => return Err(self.err(&format!("expected `,` or closing bracket, found {:?}", other))),
            }
        }
        Ok(args)
    }

    fn primary(&mut self) -> Result<Ast> {
        match self.next() {
            Some(Tok::Num(v)) => Ok(Ast::Num(v)),
            Some(Tok::Ident(name)) => match self.peek() {
                Some(Tok::LParen) => {
                    self.next();
                    Ok(Ast::Call(name, self.args(Tok::RParen)?))
                }
                Some(Tok::LBrack) => {
                    self.next();
                    Ok(Ast::Index(name, self.args(Tok::RBrack)?))
                }
                _ => Ok(Ast::Var(name)),
            },
            Some(Tok::LParen) => {
                let e = self.expr(0)?;
                self.expect(Tok::RParen)?;
                Ok(e)
            }
            Some(Tok::Op("-")) => Ok(Ast::Neg(Box::new(self.expr(14)?))),
            Some(Tok::Op("+")) => self.expr(14),
            Some(Tok::Op("!")) => Ok(Ast::Not(Box::new(self.expr(14)?))),
            other => Err(self.err(&format!("unexpected token {:?}", other))),
        }
    }

    fn expr(&mut self, min_bp: u8) -> Result<Ast> {
        let mut lhs = self.primary()?;
        while let Some(Tok::Op(op)) = self.peek() {
            let op = *op;
            let Some((l, r)) = Self::infix_bp(op) else { break };
            if l < min_bp {
                break;
            }
            self.next();
            let rhs = self.expr(r)?;
            lhs = Ast::Bin(op, Box::new(lhs), Box::new(rhs));
        }
        Ok(lhs)
    }
}

/// Parse an expression into an AST.
pub fn parse(src: &str) -> Result<Ast> {
    let toks = lex(src)?;
    if toks.is_empty() {
        return Err(Error::expr(src, "empty expression"));
    }
    let mut p = Parser { src, toks, pos: 0 };
    let ast = p.expr(0)?;
    if p.pos != p.toks.len() {
        return Err(p.err("trailing tokens"));
    }
    Ok(ast)
}

fn call(name: &str, a: &[f64], src: &str) -> Result<f64> {
    let need = |n: usize| -> Result<()> {
        if a.len() == n {
            Ok(())
        } else {
            Err(Error::expr(src, format!("function `{name}` expects {n} argument(s)")))
        }
    };
    Ok(match name {
        "sin" => { need(1)?; a[0].sin() }
        "cos" => { need(1)?; a[0].cos() }
        "tan" => { need(1)?; a[0].tan() }
        "asin" => { need(1)?; a[0].asin() }
        "acos" => { need(1)?; a[0].acos() }
        "atan" => { need(1)?; a[0].atan() }
        "atan2" => { need(2)?; a[0].atan2(a[1]) }
        "sinh" => { need(1)?; a[0].sinh() }
        "cosh" => { need(1)?; a[0].cosh() }
        "tanh" => { need(1)?; a[0].tanh() }
        "asinh" => { need(1)?; a[0].asinh() }
        "acosh" => { need(1)?; a[0].acosh() }
        "atanh" => { need(1)?; a[0].atanh() }
        "exp" => { need(1)?; a[0].exp() }
        "log" => { need(1)?; a[0].ln() }
        "log10" => { need(1)?; a[0].log10() }
        "sqrt" => { need(1)?; a[0].sqrt() }
        "pow" => { need(2)?; a[0].powf(a[1]) }
        "abs" | "fabs" => { need(1)?; a[0].abs() }
        "floor" => { need(1)?; a[0].floor() }
        "ceil" => { need(1)?; a[0].ceil() }
        "round" => { need(1)?; a[0].round() }
        "int" => { need(1)?; a[0].trunc() }
        "min" => {
            if a.is_empty() { return Err(Error::expr(src, "min() needs arguments")); }
            a.iter().cloned().fold(f64::INFINITY, f64::min)
        }
        "max" => {
            if a.is_empty() { return Err(Error::expr(src, "max() needs arguments")); }
            a.iter().cloned().fold(f64::NEG_INFINITY, f64::max)
        }
        "fmod" => { need(2)?; a[0] % a[1] }
        _ => return Err(Error::expr(src, format!("unknown function `{name}`"))),
    })
}

fn b2f(b: bool) -> f64 {
    if b { 1.0 } else { 0.0 }
}

/// Evaluate an AST.
pub fn eval_ast(ast: &Ast, ctx: &dyn Context, src: &str) -> Result<f64> {
    Ok(match ast {
        Ast::Num(v) => *v,
        Ast::Var(n) => ctx.lookup(n)?,
        Ast::Index(n, idx) => {
            let iv: Result<Vec<f64>> = idx.iter().map(|e| eval_ast(e, ctx, src)).collect();
            ctx.lookup_index(n, &iv?)?
        }
        Ast::Call(n, args) => {
            let av: Result<Vec<f64>> = args.iter().map(|e| eval_ast(e, ctx, src)).collect();
            call(n, &av?, src)?
        }
        Ast::Neg(e) => -eval_ast(e, ctx, src)?,
        Ast::Not(e) => b2f(eval_ast(e, ctx, src)? == 0.0),
        Ast::Bin(op, l, r) => {
            let a = eval_ast(l, ctx, src)?;
            let b = eval_ast(r, ctx, src)?;
            match *op {
                "+" => a + b,
                "-" => a - b,
                "*" => a * b,
                "/" => a / b,
                "%" => a % b,
                "^" => a.powf(b),
                "<" => b2f(a < b),
                ">" => b2f(a > b),
                "<=" => b2f(a <= b),
                ">=" => b2f(a >= b),
                "==" => b2f(a == b),
                "!=" => b2f(a != b),
                "&&" => b2f(a != 0.0 && b != 0.0),
                "||" => b2f(a != 0.0 || b != 0.0),
                _ => unreachable!(),
            }
        }
    })
}

/// Parse and evaluate an expression string.
pub fn eval_str(src: &str, ctx: &dyn Context) -> Result<f64> {
    // fast path for plain numbers
    if let Ok(v) = src.trim().parse::<f64>() {
        return Ok(v);
    }
    let ast = parse(src)?;
    eval_ast(&ast, ctx, src)
}

fn collect_ids(ast: &Ast, out: &mut Vec<String>) {
    match ast {
        Ast::Num(_) => {}
        Ast::Var(n) => {
            if !out.contains(n) {
                out.push(n.clone())
            }
        }
        Ast::Index(n, a) => {
            if !out.contains(n) {
                out.push(n.clone())
            }
            a.iter().for_each(|e| collect_ids(e, out))
        }
        Ast::Call(_, a) => a.iter().for_each(|e| collect_ids(e, out)),
        Ast::Neg(e) | Ast::Not(e) => collect_ids(e, out),
        Ast::Bin(_, l, r) => {
            collect_ids(l, out);
            collect_ids(r, out)
        }
    }
}

/// Names of variables (and matrices) referenced by an expression.
pub fn identifiers(src: &str) -> Result<Vec<String>> {
    let mut out = Vec::new();
    collect_ids(&parse(src)?, &mut out);
    Ok(out)
}

/// Rewrite variable identifiers in an expression, keeping the rest of the
/// text untouched. Function names are never passed to `f`.
pub fn rename_identifiers(src: &str, f: &dyn Fn(&str) -> Option<String>) -> String {
    let Ok(toks) = lex(src) else { return src.to_string() };
    let mut out = String::with_capacity(src.len());
    let mut last = 0;
    for (k, (t, s, e)) in toks.iter().enumerate() {
        if let Tok::Ident(name) = t {
            let is_call = matches!(toks.get(k + 1), Some((Tok::LParen, _, _)));
            if !is_call
                && let Some(new) = f(name) {
                    out.push_str(&src[last..*s]);
                    out.push_str(&new);
                    last = *e;
                }
        }
    }
    out.push_str(&src[last..]);
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn arithmetic() {
        let c = UnitsContext;
        assert_eq!(eval_str("1+2*3", &c).unwrap(), 7.0);
        assert_eq!(eval_str("2^3^2", &c).unwrap(), 512.0);
        assert_eq!(eval_str("-2^2", &c).unwrap(), -4.0);
        assert_eq!(eval_str("2**3", &c).unwrap(), 8.0);
        assert!((eval_str("10*cm", &c).unwrap() - 100.0).abs() < 1e-12);
        assert!((eval_str("sin(pi/2)", &c).unwrap() - 1.0).abs() < 1e-12);
        assert!((eval_str("90*deg", &c).unwrap() - std::f64::consts::FRAC_PI_2).abs() < 1e-12);
        assert_eq!(eval_str("1.5e3", &c).unwrap(), 1500.0);
        assert_eq!(eval_str("max(1,5,3)", &c).unwrap(), 5.0);
        assert_eq!(eval_str("(1<2)&&(3>2)", &c).unwrap(), 1.0);
    }

    #[test]
    fn rename() {
        let s = rename_identifiers("a*sin(b)+a_1*mm", &|n| if n.starts_with('a') { Some(format!("p_{n}")) } else { None });
        assert_eq!(s, "p_a*sin(b)+p_a_1*mm");
        assert_eq!(identifiers("x+m[1,2]*cos(y)").unwrap(), vec!["x", "m", "y"]);
    }
}
