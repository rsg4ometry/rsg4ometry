//! ISO 10303-21 ("STEP Part 21") exchange structure parser.

use crate::error::{Error, Result};
use std::collections::HashMap;

/// A parameter value.
#[derive(Clone, Debug, PartialEq)]
pub enum Param {
    Ref(u64),
    Int(i64),
    Real(f64),
    Str(String),
    /// `.ENUM.` (without the dots); booleans are `.T.` / `.F.`.
    Enum(String),
    List(Vec<Param>),
    /// Typed value such as `LENGTH_MEASURE(1.)`.
    Typed(String, Box<Param>),
    /// `$`
    Null,
    /// `*`
    Derived,
    Binary(String),
}

impl Param {
    pub fn as_ref(&self) -> Option<u64> {
        match self {
            Param::Ref(r) => Some(*r),
            _ => None,
        }
    }
    pub fn as_f64(&self) -> Option<f64> {
        match self {
            Param::Real(x) => Some(*x),
            Param::Int(i) => Some(*i as f64),
            Param::Typed(_, p) => p.as_f64(),
            _ => None,
        }
    }
    pub fn as_i64(&self) -> Option<i64> {
        match self {
            Param::Int(i) => Some(*i),
            Param::Real(x) if x.fract() == 0.0 => Some(*x as i64),
            _ => None,
        }
    }
    pub fn as_str(&self) -> Option<&str> {
        match self {
            Param::Str(s) => Some(s),
            _ => None,
        }
    }
    pub fn as_list(&self) -> Option<&[Param]> {
        match self {
            Param::List(l) => Some(l),
            _ => None,
        }
    }
    pub fn as_bool(&self) -> Option<bool> {
        match self {
            Param::Enum(e) if e == "T" => Some(true),
            Param::Enum(e) if e == "F" => Some(false),
            _ => None,
        }
    }
    pub fn as_enum(&self) -> Option<&str> {
        match self {
            Param::Enum(e) => Some(e),
            _ => None,
        }
    }
}

/// An instance: a simple entity, or a complex one made of several
/// partial entities `(A(..) B(..))`.
#[derive(Clone, Debug, PartialEq)]
pub struct Entity {
    pub parts: Vec<(String, Vec<Param>)>,
}

impl Entity {
    /// Type name of a simple entity (first part of a complex one).
    pub fn name(&self) -> &str {
        &self.parts[0].0
    }
    pub fn is(&self, name: &str) -> bool {
        self.parts.iter().any(|p| p.0 == name)
    }
    /// Parameters of the partial entity `name`.
    pub fn part(&self, name: &str) -> Option<&[Param]> {
        self.parts.iter().find(|p| p.0 == name).map(|p| p.1.as_slice())
    }
    /// Parameters of a simple entity.
    pub fn args(&self) -> &[Param] {
        &self.parts[0].1
    }
}

/// A parsed STEP file.
#[derive(Clone, Debug, Default)]
pub struct StepFile {
    /// Header entities (FILE_DESCRIPTION, FILE_NAME, FILE_SCHEMA).
    pub header: Vec<(String, Vec<Param>)>,
    pub entities: HashMap<u64, Entity>,
}

impl StepFile {
    pub fn get(&self, id: u64) -> Result<&Entity> {
        self.entities.get(&id).ok_or_else(|| Error::Invalid(format!("STEP: undefined instance #{id}")))
    }

    /// Ids of all instances of a (simple or partial) entity type.
    pub fn ids_of(&self, name: &str) -> Vec<u64> {
        let mut v: Vec<u64> = self.entities.iter().filter(|(_, e)| e.is(name)).map(|(i, _)| *i).collect();
        v.sort_unstable();
        v
    }

    /// Schema names from the header.
    pub fn schema(&self) -> Vec<String> {
        self.header
            .iter()
            .filter(|h| h.0 == "FILE_SCHEMA")
            .flat_map(|h| h.1.iter())
            .flat_map(|p| match p {
                Param::List(l) => l.iter().filter_map(|x| x.as_str().map(str::to_string)).collect(),
                _ => vec![],
            })
            .collect()
    }
}

struct Lexer<'a> {
    s: &'a [u8],
    i: usize,
}

#[derive(Debug, Clone, PartialEq)]
enum Tok {
    Ident(String),
    Ref(u64),
    Int(i64),
    Real(f64),
    Str(String),
    Enum(String),
    Binary(String),
    LParen,
    RParen,
    Comma,
    Eq,
    Semi,
    Dollar,
    Star,
}

impl<'a> Lexer<'a> {
    fn err(&self, m: &str) -> Error {
        let line = self.s[..self.i.min(self.s.len())].iter().filter(|c| **c == b'\n').count() + 1;
        Error::Invalid(format!("STEP line {line}: {m}"))
    }

    fn skip_ws(&mut self) {
        loop {
            while self.i < self.s.len() && self.s[self.i].is_ascii_whitespace() {
                self.i += 1;
            }
            if self.s[self.i..].starts_with(b"/*") {
                match self.s[self.i + 2..].windows(2).position(|w| w == b"*/") {
                    Some(p) => self.i += p + 4,
                    None => self.i = self.s.len(),
                }
            } else {
                break;
            }
        }
    }

    fn next(&mut self) -> Result<Option<Tok>> {
        self.skip_ws();
        if self.i >= self.s.len() {
            return Ok(None);
        }
        let c = self.s[self.i];
        let tok = match c {
            b'(' => {
                self.i += 1;
                Tok::LParen
            }
            b')' => {
                self.i += 1;
                Tok::RParen
            }
            b',' => {
                self.i += 1;
                Tok::Comma
            }
            b'=' => {
                self.i += 1;
                Tok::Eq
            }
            b';' => {
                self.i += 1;
                Tok::Semi
            }
            b'$' => {
                self.i += 1;
                Tok::Dollar
            }
            b'*' => {
                self.i += 1;
                Tok::Star
            }
            b'#' => {
                self.i += 1;
                let st = self.i;
                while self.i < self.s.len() && self.s[self.i].is_ascii_digit() {
                    self.i += 1;
                }
                let n = std::str::from_utf8(&self.s[st..self.i]).unwrap().parse().map_err(|_| self.err("bad instance name"))?;
                Tok::Ref(n)
            }
            b'\'' => {
                self.i += 1;
                let mut out = Vec::new();
                loop {
                    if self.i >= self.s.len() {
                        return Err(self.err("unterminated string"));
                    }
                    let ch = self.s[self.i];
                    self.i += 1;
                    if ch == b'\'' {
                        if self.s.get(self.i) == Some(&b'\'') {
                            out.push(b'\'');
                            self.i += 1;
                            continue;
                        }
                        break;
                    }
                    if ch == b'\n' || ch == b'\r' {
                        continue;
                    }
                    out.push(ch);
                }
                Tok::Str(decode_string(&String::from_utf8_lossy(&out)))
            }
            b'"' => {
                self.i += 1;
                let st = self.i;
                while self.i < self.s.len() && self.s[self.i] != b'"' {
                    self.i += 1;
                }
                let t = String::from_utf8_lossy(&self.s[st..self.i]).to_string();
                self.i += 1;
                Tok::Binary(t)
            }
            b'.' if self.s.get(self.i + 1).is_some_and(|c| c.is_ascii_alphabetic() || *c == b'_') => {
                self.i += 1;
                let st = self.i;
                while self.i < self.s.len() && self.s[self.i] != b'.' {
                    self.i += 1;
                }
                let t = String::from_utf8_lossy(&self.s[st..self.i]).to_string();
                self.i += 1;
                Tok::Enum(t)
            }
            b'+' | b'-' | b'0'..=b'9' | b'.' => {
                let st = self.i;
                self.i += 1;
                let mut real = c == b'.';
                while self.i < self.s.len() {
                    let d = self.s[self.i];
                    if d.is_ascii_digit() {
                        self.i += 1;
                    } else if d == b'.' {
                        real = true;
                        self.i += 1;
                    } else if d == b'E' || d == b'e' {
                        real = true;
                        self.i += 1;
                        if matches!(self.s.get(self.i), Some(b'+' | b'-')) {
                            self.i += 1;
                        }
                    } else {
                        break;
                    }
                }
                let t = std::str::from_utf8(&self.s[st..self.i]).unwrap();
                if real {
                    let t2 = if t.ends_with('.') { format!("{t}0") } else { t.to_string() };
                    let t2 = t2.replace(".E", ".0E").replace(".e", ".0e");
                    Tok::Real(t2.parse().map_err(|_| self.err(&format!("bad real `{t}`")))?)
                } else {
                    Tok::Int(t.parse().map_err(|_| self.err(&format!("bad integer `{t}`")))?)
                }
            }
            c if c.is_ascii_alphabetic() || c == b'!' || c == b'_' => {
                let st = self.i;
                self.i += 1;
                while self.i < self.s.len() && (self.s[self.i].is_ascii_alphanumeric() || self.s[self.i] == b'_' || self.s[self.i] == b'-') {
                    self.i += 1;
                }
                Tok::Ident(String::from_utf8_lossy(&self.s[st..self.i]).to_ascii_uppercase())
            }
            _ => return Err(self.err(&format!("unexpected character `{}`", c as char))),
        };
        Ok(Some(tok))
    }
}

/// Decode `\X2\...\X0\` and `\X\hh` control directives (ISO 10303-21).
fn decode_string(s: &str) -> String {
    if !s.contains('\\') {
        return s.to_string();
    }
    let mut out = String::new();
    let mut rest = s;
    while let Some(p) = rest.find('\\') {
        out.push_str(&rest[..p]);
        rest = &rest[p..];
        if let Some(r) = rest.strip_prefix("\\X2\\") {
            let end = r.find("\\X0\\").unwrap_or(r.len());
            let hex = &r[..end];
            for k in (0..hex.len() / 4).map(|i| &hex[4 * i..4 * i + 4]) {
                if let Some(c) = u32::from_str_radix(k, 16).ok().and_then(char::from_u32) {
                    out.push(c);
                }
            }
            rest = r.get(end + 4..).unwrap_or("");
        } else if let Some(r) = rest.strip_prefix("\\X\\") {
            if let Some(c) = r.get(..2).and_then(|h| u8::from_str_radix(h, 16).ok()) {
                out.push(c as char);
            }
            rest = r.get(2..).unwrap_or("");
        } else if let Some(r) = rest.strip_prefix("\\\\") {
            out.push('\\');
            rest = r;
        } else {
            out.push('\\');
            rest = &rest[1..];
        }
    }
    out.push_str(rest);
    out
}

struct Parser<'a> {
    lx: Lexer<'a>,
    peeked: Option<Tok>,
}

impl<'a> Parser<'a> {
    fn peek(&mut self) -> Result<Option<&Tok>> {
        if self.peeked.is_none() {
            self.peeked = self.lx.next()?;
        }
        Ok(self.peeked.as_ref())
    }
    fn bump(&mut self) -> Result<Option<Tok>> {
        if let Some(t) = self.peeked.take() {
            return Ok(Some(t));
        }
        self.lx.next()
    }
    fn expect(&mut self, t: Tok) -> Result<()> {
        match self.bump()? {
            Some(x) if x == t => Ok(()),
            x => Err(self.lx.err(&format!("expected {t:?}, found {x:?}"))),
        }
    }

    /// `( p, p, ... )`
    fn params(&mut self) -> Result<Vec<Param>> {
        self.expect(Tok::LParen)?;
        let mut out = Vec::new();
        if self.peek()? == Some(&Tok::RParen) {
            self.bump()?;
            return Ok(out);
        }
        loop {
            out.push(self.param()?);
            match self.bump()? {
                Some(Tok::Comma) => continue,
                Some(Tok::RParen) => break,
                t => return Err(self.lx.err(&format!("expected `,` or `)`, found {t:?}"))),
            }
        }
        Ok(out)
    }

    fn param(&mut self) -> Result<Param> {
        let t = self.bump()?.ok_or_else(|| self.lx.err("unexpected end of file"))?;
        Ok(match t {
            Tok::Ref(r) => Param::Ref(r),
            Tok::Int(i) => Param::Int(i),
            Tok::Real(x) => Param::Real(x),
            Tok::Str(s) => Param::Str(s),
            Tok::Enum(e) => Param::Enum(e),
            Tok::Binary(b) => Param::Binary(b),
            Tok::Dollar => Param::Null,
            Tok::Star => Param::Derived,
            Tok::LParen => {
                self.peeked = Some(Tok::LParen);
                Param::List(self.params()?)
            }
            Tok::Ident(name) => {
                let mut p = self.params()?;
                let inner = if p.len() == 1 { p.pop().unwrap() } else { Param::List(p) };
                Param::Typed(name, Box::new(inner))
            }
            t => return Err(self.lx.err(&format!("unexpected {t:?}"))),
        })
    }

    /// Entity instance body after `#n =`.
    fn instance(&mut self) -> Result<Entity> {
        match self.bump()? {
            Some(Tok::Ident(name)) => {
                let args = self.params()?;
                self.expect(Tok::Semi)?;
                Ok(Entity { parts: vec![(name, args)] })
            }
            Some(Tok::LParen) => {
                let mut parts = Vec::new();
                loop {
                    match self.bump()? {
                        Some(Tok::Ident(name)) => {
                            let args = self.params()?;
                            parts.push((name, args));
                        }
                        Some(Tok::RParen) => break,
                        t => return Err(self.lx.err(&format!("bad complex entity: {t:?}"))),
                    }
                }
                self.expect(Tok::Semi)?;
                if parts.is_empty() {
                    return Err(self.lx.err("empty complex entity"));
                }
                Ok(Entity { parts })
            }
            t => Err(self.lx.err(&format!("expected entity, found {t:?}"))),
        }
    }
}

/// Parse STEP Part 21 text.
pub fn parse(text: &str) -> Result<StepFile> {
    let mut p = Parser { lx: Lexer { s: text.as_bytes(), i: 0 }, peeked: None };
    let mut f = StepFile::default();
    let mut section = String::new();
    while let Some(t) = p.bump()? {
        match t {
            Tok::Ident(id) if id == "ISO-10303-21" || id == "END-ISO-10303-21" => p.expect(Tok::Semi)?,
            Tok::Ident(id) if id == "HEADER" || id == "DATA" => {
                // DATA may carry parameters in edition 3
                if p.peek()? == Some(&Tok::LParen) {
                    p.params()?;
                }
                p.expect(Tok::Semi)?;
                section = id;
            }
            Tok::Ident(id) if id == "ENDSEC" => {
                p.expect(Tok::Semi)?;
                section.clear();
            }
            Tok::Ident(name) if section == "HEADER" => {
                let args = p.params()?;
                p.expect(Tok::Semi)?;
                f.header.push((name, args));
            }
            Tok::Ref(n) if section == "DATA" => {
                p.expect(Tok::Eq)?;
                let e = p.instance()?;
                f.entities.insert(n, e);
            }
            t => return Err(p.lx.err(&format!("unexpected {t:?}"))),
        }
    }
    Ok(f)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn small() {
        let f = parse(
            "ISO-10303-21;\nHEADER;\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n\
             #1=CARTESIAN_POINT('it''s',(0.,1.5,-2.E-1));\n\
             #2=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));\n\
             /* comment */ #3=MEASURE_REPRESENTATION_ITEM('',LENGTH_MEASURE(1.),#2);\n\
             #4=FOO($,'\\X2\\00E9\\X0\\',(#1,#2));\nENDSEC;\nEND-ISO-10303-21;\n",
        )
        .unwrap();
        assert_eq!(f.schema(), vec!["AUTOMOTIVE_DESIGN"]);
        let e = f.get(1).unwrap();
        assert_eq!(e.args()[0].as_str(), Some("it's"));
        assert_eq!(e.args()[1].as_list().unwrap()[2].as_f64(), Some(-0.2));
        let u = f.get(2).unwrap();
        assert!(u.is("SI_UNIT"));
        assert_eq!(u.part("SI_UNIT").unwrap()[0].as_enum(), Some("MILLI"));
        assert_eq!(f.get(3).unwrap().args()[1].as_f64(), Some(1.0));
        assert_eq!(f.get(4).unwrap().args()[1].as_str(), Some("é"));
    }
}
