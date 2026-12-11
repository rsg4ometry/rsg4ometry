//! FLUKA input reader (pyg4ometry `fluka.Reader` and `preprocessor`).

use super::{parse_fortran_f64, Body, Card, FlukaMaterial, FlukaRegistry, FractionType, Lattice, Region, RotAxis, RotDefi, Zone, ZoneItem};
use crate::error::{Error, Result};
use crate::expr::{self, Context};
use crate::math::{Affine, Mat3, Vec3};
use std::collections::HashMap;
use std::path::{Path, PathBuf};

/// Read a FLUKA input file.
pub fn read_file(path: impl AsRef<Path>) -> Result<FlukaRegistry> {
    read_file_with_defines(path, &[])
}

/// Read a FLUKA input file with preprocessor names defined beforehand
/// (`(name, None)` defines a flag, `(name, Some(expr))` a value).
pub fn read_file_with_defines(path: impl AsRef<Path>, defines: &[(&str, Option<&str>)]) -> Result<FlukaRegistry> {
    let path = path.as_ref();
    let text = std::fs::read_to_string(path)?;
    let dir = path.parent().map(|p| p.to_path_buf()).unwrap_or_default();
    read_impl(&text, &dir, defines)
}

/// Read FLUKA input from a string (`#include` is relative to the current
/// directory).
pub fn read_str(text: &str) -> Result<FlukaRegistry> {
    read_impl(text, Path::new("."), &[])
}

fn ferr(msg: impl Into<String>) -> Error {
    Error::Invalid(format!("FLUKA: {}", msg.into()))
}

// ------------------------------------------------------------------ preprocessor

struct IfState {
    any_satisfied: bool,
    reading: bool,
}

/// A preprocessor value; integers (an expression of integer literals
/// and integer defines with `+ - *`) are substituted without a decimal
/// point, as in pyg4ometry (Python int vs float).
#[derive(Clone, Copy, Debug)]
struct DefValue {
    value: f64,
    int: bool,
}

struct Defines {
    values: HashMap<String, Option<DefValue>>,
}

impl Defines {
    fn eval(&self, text: &str) -> Result<DefValue> {
        let value = expr::eval_str(&translate_functions(text), self)?;
        let mut int = !text.contains(['.', '/', '(', '^']) && !text.contains("**");
        // identifiers must be integer defines (a digit followed by e/E is
        // an exponent: a float)
        let mut chars = text.char_indices().peekable();
        while let Some((i, c)) = chars.next() {
            if c.is_ascii_alphabetic() || c == '_' {
                let mut end = i + c.len_utf8();
                while let Some(&(j, d)) = chars.peek() {
                    if d.is_ascii_alphanumeric() || d == '_' {
                        end = j + d.len_utf8();
                        chars.next();
                    } else {
                        break;
                    }
                }
                let after_digit = text[..i].chars().last().is_some_and(|p| p.is_ascii_digit());
                let name = &text[i..end];
                if after_digit || !matches!(self.values.get(name), Some(Some(DefValue { int: true, .. }))) {
                    int = false;
                }
            } else if c.is_ascii_digit() {
                while let Some(&(_, d)) = chars.peek() {
                    if d.is_ascii_digit() {
                        chars.next();
                    } else {
                        break;
                    }
                }
            }
        }
        Ok(DefValue { value, int: int && value.fract() == 0.0 })
    }
}

impl Context for Defines {
    fn lookup(&self, name: &str) -> Result<f64> {
        if let Some(Some(v)) = self.values.get(name) {
            return Ok(v.value);
        }
        match name {
            "Pipipi" | "pi" => Ok(std::f64::consts::PI),
            "Minute" => Ok(60.0),
            "Hour" => Ok(3600.0),
            "Day" => Ok(86400.0),
            "Week" => Ok(604800.0),
            "Month" => Ok(2629745.0927999998),
            "Year" => Ok(31556941.113599997),
            _ => Err(Error::Undefined { kind: "preprocessor name", name: name.into() }),
        }
    }
}

/// Map FLUKA preprocessor function names to the expression evaluator's.
fn translate_functions(expr: &str) -> String {
    let mut out = expr.replace("**", "^");
    for (f, g) in [
        ("Sind(", "sin((pi/180)*"),
        ("Cosd(", "cos((pi/180)*"),
        ("Tand(", "tan((pi/180)*"),
        ("Asind(", "(180/pi)*asin("),
        ("Acosd(", "(180/pi)*acos("),
        ("Atand(", "(180/pi)*atan("),
        ("Asinh(", "asinh("),
        ("Acosh(", "acosh("),
        ("Sinh(", "sinh("),
        ("Cosh(", "cosh("),
        ("Sin(", "sin("),
        ("Cos(", "cos("),
        ("Tan(", "tan("),
        ("Asin(", "asin("),
        ("Acos(", "acos("),
        ("Atan(", "atan("),
        ("Exp(", "exp("),
        ("Log(", "log("),
        ("Abs(", "abs("),
        ("Sqrt(", "sqrt("),
    ] {
        out = out.replace(f, g);
    }
    out
}

/// Run the FLUKA preprocessor (`#define`, `#undef`, `#if`, `#ifdef`,
/// `#ifndef`, `#elif`, `#else`, `#endif`, `#include` and `$name`
/// substitution) on a file and return the resulting lines (pyg4ometry
/// `fluka.preprocessor.preprocess`).
pub fn preprocess_file(path: impl AsRef<Path>, defines: &[(&str, Option<&str>)]) -> Result<Vec<String>> {
    let path = path.as_ref();
    let text = std::fs::read_to_string(path)?;
    let dir = path.parent().map(|d| d.to_path_buf()).unwrap_or_default();
    preprocess(&text, &dir, defines)
}

fn preprocess(text: &str, dir: &Path, defines: &[(&str, Option<&str>)]) -> Result<Vec<String>> {
    let mut defs = Defines { values: HashMap::new() };
    for (n, v) in defines {
        if n.is_empty() || n.split_whitespace().count() != 1 || n.trim() != *n {
            return Err(ferr(format!("invalid preprocessor define name: {n:?}")));
        }
        let value = match v {
            Some(e) if !e.trim().is_empty() => Some(defs.eval(e)?),
            _ => None,
        };
        defs.values.insert(n.to_string(), value);
    }
    let mut stack: Vec<(String, PathBuf)> = text.lines().rev().map(|l| (l.to_string(), dir.to_path_buf())).collect();
    let mut ifs: Vec<IfState> = Vec::new();
    let mut out = Vec::new();
    while let Some((raw, here)) = stack.pop() {
        let line = match raw.find('!') {
            Some(i) => &raw[..i],
            None => raw.as_str(),
        };
        let line = line.trim_end();
        if line.starts_with('*') {
            continue;
        }
        if line.trim().is_empty() {
            // kept: a TITLE card may be followed by an empty title line
            if ifs.iter().all(|s| s.reading) {
                out.push(String::new());
            }
            continue;
        }
        let t = line.trim_start();
        if t.starts_with('#') {
            let parts: Vec<&str> = t.split_whitespace().collect();
            let directive = parts[0];
            let reading = ifs.iter().all(|s| s.reading);
            match directive {
                "#define" | "#undef" if reading => {
                    let name = parts.get(1).ok_or_else(|| ferr(format!("{directive} without a name")))?;
                    if directive == "#undef" {
                        defs.values.remove(*name);
                    } else {
                        let value = if parts.len() > 2 {
                            Some(defs.eval(&parts[2..].join(""))?)
                        } else {
                            None
                        };
                        defs.values.insert(name.to_string(), value);
                    }
                }
                "#define" | "#undef" => {}
                "#include" if reading => {
                    let f = parts.get(1).ok_or_else(|| ferr("#include without a file"))?;
                    let mut p = PathBuf::from(f);
                    if p.is_relative() {
                        p = here.join(p);
                    }
                    let inc = std::fs::read_to_string(&p).map_err(|e| ferr(format!("included file {}: {e}", p.display())))?;
                    let idir = p.parent().map(|d| d.to_path_buf()).unwrap_or_default();
                    for l in inc.lines().rev() {
                        stack.push((l.to_string(), idir.clone()));
                    }
                }
                "#include" => {}
                "#if" | "#ifdef" | "#ifndef" => {
                    let name = parts.get(1).ok_or_else(|| ferr(format!("{directive} without a name")))?;
                    let mut sat = defs.values.contains_key(*name);
                    if directive == "#ifndef" {
                        sat = !sat;
                    }
                    ifs.push(IfState { any_satisfied: sat, reading: sat });
                }
                "#elif" => {
                    let s = ifs.last_mut().ok_or_else(|| ferr("#elif without #if"))?;
                    if s.any_satisfied {
                        s.reading = false;
                    } else {
                        let name = parts.get(1).ok_or_else(|| ferr("#elif without a name"))?;
                        if defs.values.contains_key(*name) {
                            s.any_satisfied = true;
                            s.reading = true;
                        }
                    }
                }
                "#else" => {
                    let s = ifs.last_mut().ok_or_else(|| ferr("#else without #if"))?;
                    s.reading = !s.any_satisfied;
                    s.any_satisfied = true;
                }
                "#endif" => {
                    ifs.pop().ok_or_else(|| ferr("#endif without #if"))?;
                }
                _ => return Err(ferr(format!("unknown preprocessor directive {directive}"))),
            }
            continue;
        }
        if !ifs.iter().all(|s| s.reading) {
            continue;
        }
        out.push(substitute_defines(line, &defs));
    }
    if !ifs.is_empty() {
        return Err(ferr("unterminated #if"));
    }
    Ok(out)
}

/// Text substituted for `$name`: integers without a decimal point, other
/// values as the shortest round-trip float (Python `repr`).
fn format_define(v: DefValue) -> String {
    if v.int {
        format!("{}", v.value as i64)
    } else {
        format!("{:?}", v.value)
    }
}

/// Replace `$name` by define values, right-aligned in the token's columns.
fn substitute_defines(line: &str, defs: &Defines) -> String {
    if !line.contains('$') || line.trim_start().starts_with("$start") || line.trim_start().starts_with("$end") {
        return line.to_string();
    }
    let mut names: Vec<(&String, DefValue)> = defs.values.iter().filter_map(|(k, v)| v.map(|v| (k, v))).collect();
    names.sort_by_key(|(k, _)| std::cmp::Reverse(k.len()));
    let mut s = line.to_string();
    for (name, value) in names {
        let pat = format!("${name}");
        let mut pos = 0;
        while let Some(found) = s[pos..].find(&pat).map(|i| i + pos) {
            let end = found + pat.len();
            if s[end..].chars().next().is_some_and(|c| c.is_ascii_alphanumeric() || c == '_') {
                pos = end;
                continue;
            }
            // a sign stays attached to its value: "-$L" -> "-715"
            let (i, sign) = match s[..found].chars().last() {
                Some(c @ ('+' | '-')) => (found - 1, c.to_string()),
                _ => (found, String::new()),
            };
            let text = sign + &format_define(value);
            let width = end - i;
            let replacement = if text.len() < width { format!("{}{}", " ".repeat(width - text.len()), text) } else { text };
            // keep at least one separating space when growing
            let start = if replacement.len() > width {
                let before = &s[..i];
                let spaces = before.len() - before.trim_end_matches(' ').len();
                let take = (replacement.len() - width).min(spaces.saturating_sub(1));
                i - take
            } else {
                i
            };
            s = format!("{}{}{}", &s[..start], replacement, &s[end..]);
            pos = start + replacement.len();
        }
    }
    s
}

// ------------------------------------------------------------------ cards

/// Split a free-format line (delimiters: blanks, `,`, `:`, `;`, `\`).
pub(crate) fn free_split(line: &str) -> Vec<Option<String>> {
    let mut fields = Vec::new();
    let mut cur = String::new();
    let mut have = false; // current field has content or was explicitly delimited
    let mut last_was_sep = false;
    let chars: Vec<char> = line.trim().chars().collect();
    let mut i = 0;
    while i < chars.len() {
        let c = chars[i];
        if matches!(c, ',' | ':' | ';' | '\\') {
            fields.push(if cur.is_empty() { None } else { Some(std::mem::take(&mut cur)) });
            have = false;
            last_was_sep = true;
            i += 1;
            // skip blanks after a hard separator
            while i < chars.len() && chars[i] == ' ' {
                i += 1;
            }
            continue;
        }
        if c == ' ' || c == '\t' {
            // a run of blanks; if followed by a hard separator it is ignored
            let mut j = i;
            while j < chars.len() && (chars[j] == ' ' || chars[j] == '\t') {
                j += 1;
            }
            if j < chars.len() && matches!(chars[j], ',' | ':' | ';' | '\\') {
                i = j;
                continue;
            }
            if !cur.is_empty() {
                fields.push(Some(std::mem::take(&mut cur)));
            }
            have = false;
            last_was_sep = false;
            i = j;
            continue;
        }
        cur.push(c);
        have = true;
        last_was_sep = false;
        i += 1;
    }
    if have || !cur.is_empty() {
        fields.push(Some(cur));
    } else if last_was_sep {
        fields.push(None);
    }
    fields
}

fn card_from_free(line: &str) -> Card {
    let f = free_split(line);
    let mut c = Card::new(f.first().cloned().flatten().unwrap_or_default().as_str());
    for (i, w) in c.whats.iter_mut().enumerate() {
        *w = f.get(i + 1).cloned().flatten();
    }
    c.sdum = f.get(7).cloned().flatten();
    c
}

fn card_from_fixed(line: &str) -> Card {
    let chars: Vec<char> = line.chars().collect();
    let col = |a: usize, b: usize| -> Option<String> {
        if a >= chars.len() {
            return None;
        }
        let s: String = chars[a..b.min(chars.len())].iter().collect();
        let s = s.trim().to_string();
        if s.is_empty() {
            None
        } else {
            Some(s)
        }
    };
    let mut c = Card::new(&col(0, 10).unwrap_or_default());
    for (i, w) in c.whats.iter_mut().enumerate() {
        *w = col(10 + 10 * i, 20 + 10 * i);
    }
    c.sdum = col(70, 80);
    c
}

// ------------------------------------------------------------------ main

fn read_impl(text: &str, dir: &Path, defines: &[(&str, Option<&str>)]) -> Result<FlukaRegistry> {
    let lines = preprocess(text, dir, defines)?;
    let mut reg = FlukaRegistry::new();

    // locate the geometry
    let geobegin = lines
        .iter()
        .position(|l| l.trim_start().starts_with("GEOBEGIN"))
        .ok_or_else(|| ferr("missing GEOBEGIN card"))?;
    let geoend = lines
        .iter()
        .position(|l| l.trim_start().starts_with("GEOEND"))
        .ok_or_else(|| ferr("missing GEOEND card"))?;
    let mut ends = Vec::new();
    for (i, l) in lines.iter().enumerate().take(geoend).skip(geobegin + 1) {
        let t = l.trim();
        if t == "END" || t.starts_with("END ") || t.starts_with("END,") {
            ends.push(i);
        }
    }
    if ends.len() < 2 {
        return Err(ferr("missing END cards in the geometry section"));
    }
    let (bodies_end, regions_end) = (ends[0], ends[1]);

    // cards (everything outside bodies/regions), tracking FIXED/FREE
    let mut free = false;
    let mut in_title = false;
    let mut lattice_cards = Vec::new();
    let mut all_cards: Vec<(usize, Card)> = Vec::new();
    let card_lines = (0..geobegin).chain(regions_end + 1..lines.len());
    for i in card_lines {
        let line = &lines[i];
        if in_title {
            reg.title = line.trim().to_string();
            in_title = false;
            continue;
        }
        if line.trim().is_empty() {
            continue;
        }
        if line.trim_start().starts_with('$') {
            continue;
        }
        let card = if free { card_from_free(line) } else { card_from_fixed(line) };
        match card.keyword.as_str() {
            "TITLE" => in_title = true,
            "FREE" => free = true,
            "FIXED" => free = false,
            "GLOBAL"
                if card.what_f64(4).is_some_and(|v| v >= 2.0) => {
                    free = true;
                }
            _ => {}
        }
        if i > regions_end && i < geoend {
            if card.keyword == "LATTICE" {
                lattice_cards.push(card);
            }
            continue;
        }
        all_cards.push((i, card));
    }

    // ROT-DEFI
    for (_, c) in &all_cards {
        if c.keyword == "ROT-DEFI" {
            reg.add_rotdefi(parse_rotdefi(c)?);
        }
    }

    // bodies
    parse_bodies(&lines[geobegin + 2..bodies_end], &mut reg)?;

    // regions
    parse_regions(&lines[bodies_end + 1..regions_end], &mut reg)?;
    let region_order: Vec<String> = reg.regions.keys().cloned().collect();

    // lattices
    for c in &lattice_cards {
        let cell = c.what(1).ok_or_else(|| ferr("LATTICE without a cell region"))?.to_string();
        let tr = c.sdum.clone().ok_or_else(|| ferr("LATTICE without a transformation name"))?;
        let mut cells = vec![cell.clone()];
        if let Some(last) = c.what(2)
            && let (Some(a), Some(b)) = (region_order.iter().position(|r| *r == cell), region_order.iter().position(|r| r == last)) {
                cells = region_order[a..=b].to_vec();
            }
        for cname in cells {
            let region = reg.regions.shift_remove(&cname).ok_or_else(|| Error::Undefined { kind: "region", name: cname.clone() })?;
            let (tname, inverse) = match tr.strip_prefix('-') {
                Some(n) => (n.to_string(), true),
                None => (tr.clone(), false),
            };
            if !reg.rotdefis.contains_key(&tname) {
                return Err(Error::Undefined { kind: "ROT-DEFI", name: tname });
            }
            reg.lattices.insert(cname, Lattice { cell: region, transform: tname, inverse });
        }
    }

    // materials
    parse_materials(&all_cards, &mut reg)?;

    // assignments (indices count all regions in definition order)
    for (_, c) in &all_cards {
        if c.keyword != "ASSIGNMA" && c.keyword != "ASSIGNMAT" {
            continue;
        }
        let mat = match c.what(1) {
            None => "BLCKHOLE".to_string(),
            Some(m) => match parse_fortran_f64(m) {
                Some(idx) => material_by_index(&reg, idx as i64).unwrap_or_else(|| "BLCKHOLE".to_string()),
                None => m.to_string(),
            },
        };
        let lookup = |w: &str| -> Option<usize> {
            match parse_fortran_f64(w) {
                Some(i) => Some((i as usize).saturating_sub(1)),
                None => region_order.iter().position(|r| r == w),
            }
        };
        let Some(lower) = c.what(2) else { continue };
        let Some(start) = lookup(lower) else { continue };
        let stop = match c.what(3) {
            Some("@LASTREG") => region_order.len().saturating_sub(1),
            Some(u) => lookup(u).unwrap_or(start),
            None => start,
        };
        let step = c.what_f64(4).filter(|s| *s >= 1.0).unwrap_or(1.0) as usize;
        let mut i = start;
        while i <= stop && i < region_order.len() {
            reg.assignments.insert(region_order[i].clone(), mat.clone());
            i += step;
        }
    }

    // keep the remaining cards
    for (i, c) in all_cards {
        if matches!(c.keyword.as_str(), "ROT-DEFI" | "MATERIAL" | "COMPOUND" | "ASSIGNMA" | "ASSIGNMAT" | "GEOBEGIN" | "GEOEND" | "FREE" | "FIXED" | "TITLE") {
            continue;
        }
        if i < geobegin {
            reg.pre_cards.push(c);
        } else {
            reg.cards.push(c);
        }
    }
    Ok(reg)
}

fn parse_rotdefi(c: &Card) -> Result<RotDefi> {
    let w1 = c.what_f64(1).unwrap_or(0.0) as i64;
    let (index, j) = if w1 >= 1000 {
        (w1 / 1000, w1 % 10)
    } else if w1 >= 100 {
        (w1 % 100, w1 / 100)
    } else if w1 > 0 {
        (w1, 0)
    } else {
        (0, 0)
    };
    let axis = match j {
        1 => RotAxis::X,
        2 => RotAxis::Y,
        0 | 3 => RotAxis::Z,
        _ => return Err(ferr(format!("ROT-DEFI: cannot determine the axis from WHAT(1)={w1}"))),
    };
    let name = c.sdum.clone().unwrap_or_else(|| format!("ROT{index}"));
    let mut r = RotDefi::new(
        &name,
        axis,
        c.what_f64(2).unwrap_or(0.0),
        c.what_f64(3).unwrap_or(0.0),
        Vec3::new(c.what_f64(4).unwrap_or(0.0), c.what_f64(5).unwrap_or(0.0), c.what_f64(6).unwrap_or(0.0)) * 10.0,
    );
    r.index = if index > 0 { Some(index as i32) } else { None };
    Ok(r)
}

const BODY_TYPES: &[&str] = &[
    "RPP", "BOX", "SPH", "RCC", "REC", "TRC", "ELL", "WED", "RAW", "ARB", "XYP", "XZP", "YZP", "PLA", "XCC", "YCC", "ZCC", "XEC", "YEC",
    "ZEC", "QUA",
];

fn parse_bodies(lines: &[String], reg: &mut FlukaRegistry) -> Result<()> {
    let mut expansions: Vec<f64> = Vec::new();
    let mut translations: Vec<Vec3> = Vec::new();
    let mut transforms: Vec<Affine> = Vec::new();
    let mut current: Vec<String> = Vec::new();

    let flush = |current: &mut Vec<String>, reg: &mut FlukaRegistry, e: &[f64], t: &[Vec3], r: &[Affine]| -> Result<()> {
        if current.is_empty() {
            return Ok(());
        }
        let kind = current[0].clone();
        let name = current.get(1).cloned().ok_or_else(|| ferr(format!("{kind} body without a name")))?;
        let params = current[2..]
            .iter()
            .map(|s| parse_fortran_f64(s).ok_or_else(|| ferr(format!("body {name}: bad number `{s}`"))))
            .collect::<Result<Vec<f64>>>()?;
        let body = Body::from_fluka(&kind, &params)?;
        // expansion, then translation, then roto-translations innermost first
        let scale: f64 = e.iter().product();
        let shift = t.iter().fold(Vec3::ZERO, |a, b| a + *b);
        let mut m = Affine::new(Mat3::scale(Vec3::new(scale, scale, scale)), Vec3::ZERO);
        m = Affine::translation(shift).compose(&m);
        for rt in r.iter().rev() {
            m = rt.compose(&m);
        }
        let body = body.transformed(&m)?;
        reg.add_body(&name, body)?;
        current.clear();
        Ok(())
    };

    for line in lines {
        let parts: Vec<String> = free_split(line).into_iter().flatten().collect();
        let Some(first) = parts.first() else { continue };
        if BODY_TYPES.contains(&first.as_str()) {
            flush(&mut current, reg, &expansions, &translations, &transforms)?;
            current = parts;
        } else if first.starts_with('$') {
            flush(&mut current, reg, &expansions, &translations, &transforms)?;
            match first.to_lowercase().as_str() {
                "$start_translat" => {
                    let v: Vec<f64> = parts[1..].iter().filter_map(|s| parse_fortran_f64(s)).collect();
                    if v.len() < 3 {
                        return Err(ferr("$start_translat needs 3 numbers"));
                    }
                    translations.push(Vec3::new(v[0], v[1], v[2]) * 10.0);
                }
                "$end_translat" => {
                    translations.pop();
                }
                "$start_expansion" => {
                    let f = parts.get(1).and_then(|s| parse_fortran_f64(s)).ok_or_else(|| ferr("$start_expansion needs a factor"))?;
                    expansions.push(f);
                }
                "$end_expansion" => {
                    expansions.pop();
                }
                "$start_transform" => {
                    let n = parts.get(1).ok_or_else(|| ferr("$start_transform needs a name"))?;
                    transforms.push(reg.transform(n)?);
                }
                "$end_transform" => {
                    transforms.pop();
                }
                d => return Err(ferr(format!("unknown geometry directive {d}"))),
            }
        } else if !current.is_empty() {
            current.extend(parts);
        } else {
            return Err(ferr(format!("cannot parse body line `{line}`")));
        }
    }
    flush(&mut current, reg, &expansions, &translations, &transforms)
}

// ------------------------------------------------------------------ regions

#[derive(Clone, Debug, PartialEq)]
enum Tok {
    Plus,
    Minus,
    Bar,
    LParen,
    RParen,
    Name(String),
}

fn tokenize(s: &str) -> Result<Vec<Tok>> {
    let mut out = Vec::new();
    let cs: Vec<char> = s.chars().collect();
    let mut i = 0;
    while i < cs.len() {
        let c = cs[i];
        match c {
            ' ' | '\t' | ',' => i += 1,
            '+' => {
                out.push(Tok::Plus);
                i += 1
            }
            '-' => {
                out.push(Tok::Minus);
                i += 1
            }
            '|' => {
                out.push(Tok::Bar);
                i += 1
            }
            '(' => {
                out.push(Tok::LParen);
                i += 1
            }
            ')' => {
                out.push(Tok::RParen);
                i += 1
            }
            c if c.is_ascii_alphanumeric() || c == '_' || c == '.' => {
                let st = i;
                while i < cs.len() && (cs[i].is_ascii_alphanumeric() || cs[i] == '_' || cs[i] == '.') {
                    i += 1;
                }
                out.push(Tok::Name(cs[st..i].iter().collect()));
            }
            _ => return Err(ferr(format!("unexpected character `{c}` in region definition"))),
        }
    }
    Ok(out)
}

struct RegionParser<'a> {
    toks: &'a [Tok],
    pos: usize,
}

impl RegionParser<'_> {
    fn peek(&self) -> Option<&Tok> {
        self.toks.get(self.pos)
    }
    fn union(&mut self) -> Result<Vec<Zone>> {
        let mut zones = Vec::new();
        if self.peek() == Some(&Tok::Bar) {
            self.pos += 1;
        }
        loop {
            let z = self.zone()?;
            if !z.items.is_empty() {
                zones.push(z);
            }
            if self.peek() == Some(&Tok::Bar) {
                self.pos += 1;
                continue;
            }
            break;
        }
        Ok(zones)
    }
    fn zone(&mut self) -> Result<Zone> {
        let mut z = Zone::new();
        loop {
            match self.peek().cloned() {
                Some(Tok::Plus) | Some(Tok::Minus) => {
                    let plus = self.peek() == Some(&Tok::Plus);
                    self.pos += 1;
                    match self.peek().cloned() {
                        Some(Tok::Name(n)) => {
                            self.pos += 1;
                            z.items.push((plus, ZoneItem::Body(n)));
                        }
                        Some(Tok::LParen) => {
                            self.pos += 1;
                            let inner = self.union()?;
                            if self.peek() != Some(&Tok::RParen) {
                                return Err(ferr("missing `)` in region definition"));
                            }
                            self.pos += 1;
                            z.items.push((plus, ZoneItem::Sub(inner)));
                        }
                        t => return Err(ferr(format!("expected a body name or `(` after a sign, got {t:?}"))),
                    }
                }
                Some(Tok::Name(n)) => {
                    // implicit intersection
                    self.pos += 1;
                    z.items.push((true, ZoneItem::Body(n)));
                }
                _ => break,
            }
        }
        Ok(z)
    }
}

fn parse_regions(lines: &[String], reg: &mut FlukaRegistry) -> Result<()> {
    let mut defs: Vec<(String, String)> = Vec::new();
    for line in lines {
        if line.trim().is_empty() {
            continue;
        }
        // a region starts with its name followed by the NAZ integer
        let mut words = line.split_whitespace();
        let w0 = words.next().unwrap_or("");
        let w1 = words.next().unwrap_or("");
        let starts_region = w0.chars().next().is_some_and(|c| c.is_ascii_alphabetic())
            && !w1.is_empty()
            && w1.trim_start_matches('-').chars().all(|c| c.is_ascii_digit());
        if starts_region {
            let line = line.trim_start();
            let mut it = line.splitn(2, char::is_whitespace);
            let name = it.next().unwrap().to_string();
            let rest = it.next().unwrap_or("").trim_start();
            // skip the NAZ number
            let rest = rest.trim_start_matches('-');
            let digits = rest.chars().take_while(|c| c.is_ascii_digit()).count();
            let expr = rest[digits..].to_string();
            defs.push((name, expr));
        } else if let Some(last) = defs.last_mut() {
            last.1.push(' ');
            last.1.push_str(line);
        } else {
            return Err(ferr(format!("region continuation line without a region: `{line}`")));
        }
    }
    for (name, expr) in defs {
        let toks = tokenize(&expr)?;
        let mut p = RegionParser { toks: &toks, pos: 0 };
        let zones = p.union()?;
        if p.pos != toks.len() {
            return Err(ferr(format!("cannot parse the definition of region {name}: `{expr}`")));
        }
        let mut r = Region::new(&name);
        r.zones = zones;
        reg.add_region(r)?;
    }
    Ok(())
}

// ------------------------------------------------------------------ materials

/// FLUKA predefined material index order.
fn builtin_index_names() -> Vec<String> {
    let mut v: Vec<String> = super::BUILTIN_ELEMENTS.iter().map(|e| e.0.to_string()).collect();
    v.extend(super::BUILTIN_COMPOUNDS.iter().map(|c| c.0.to_string()));
    v
}

fn material_by_index(reg: &FlukaRegistry, idx: i64) -> Option<String> {
    // user materials are appended after the predefined ones in definition order
    let names: Vec<&String> = reg.materials.keys().collect();
    if idx >= 1 && (idx as usize) <= names.len() {
        return Some(names[idx as usize - 1].clone());
    }
    None
}

fn parse_materials(cards: &[(usize, Card)], reg: &mut FlukaRegistry) -> Result<()> {
    let compound_names: Vec<String> = cards.iter().filter(|(_, c)| c.keyword == "COMPOUND").filter_map(|(_, c)| c.sdum.clone()).collect();
    let mut index_names = builtin_index_names();
    // MATERIAL cards first
    for (_, c) in cards {
        if c.keyword != "MATERIAL" {
            continue;
        }
        let name = c.sdum.clone().ok_or_else(|| ferr("MATERIAL without a name"))?;
        let density = c.what_f64(3).unwrap_or(0.0);
        if let Some(i) = c.what_f64(4).filter(|i| *i > 0.0) {
            let i = i as usize;
            if index_names.len() < i {
                index_names.resize(i, String::new());
            }
            index_names[i - 1] = name.clone();
        } else if !index_names.contains(&name) {
            index_names.push(name.clone());
        }
        if compound_names.contains(&name) {
            reg.add_material(FlukaMaterial::Compound { name, density, fractions: Vec::new(), fraction_type: FractionType::Atomic });
        } else {
            reg.add_material(FlukaMaterial::Element {
                name,
                z: c.what_f64(1).unwrap_or(0.0),
                atomic_mass: c.what_f64(2).filter(|a| *a > 0.0),
                density,
                mass_number: c.what_f64(6).filter(|a| *a > 0.0),
            });
        }
    }
    let resolve = |s: &str| -> String {
        match parse_fortran_f64(s) {
            Some(i) if i.abs() >= 1.0 => index_names.get(i.abs() as usize - 1).cloned().unwrap_or_else(|| s.to_string()),
            _ => s.to_string(),
        }
    };
    for (_, c) in cards {
        if c.keyword != "COMPOUND" {
            continue;
        }
        let name = c.sdum.clone().ok_or_else(|| ferr("COMPOUND without a name"))?;
        for k in 0..3 {
            let (Some(f), Some(m)) = (c.what(2 * k + 1), c.what(2 * k + 2)) else { continue };
            let frac = parse_fortran_f64(f).ok_or_else(|| ferr(format!("COMPOUND {name}: bad fraction {f}")))?;
            let (mname, neg_name) = match m.strip_prefix('-') {
                Some(n) => (n.to_string(), true),
                None => (m.to_string(), false),
            };
            let ftype = match (frac < 0.0, neg_name) {
                (false, _) => FractionType::Atomic,
                (true, false) => FractionType::Mass,
                (true, true) => FractionType::Volume,
            };
            let mname = resolve(&mname);
            if let Some(FlukaMaterial::Compound { fractions, fraction_type, .. }) = reg.materials.get_mut(&name) {
                if fractions.is_empty() {
                    *fraction_type = ftype;
                }
                fractions.push((mname, frac.abs()));
            } else {
                return Err(ferr(format!("COMPOUND {name} without a MATERIAL card")));
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn free_format_split() {
        let f = free_split("ASSIGNMA  , BERYLLIU, BE3, BE4, 0.0, 0.0");
        assert_eq!(f.len(), 6);
        assert_eq!(f[1].as_deref(), Some("BERYLLIU"));
        let f = free_split("BEAMPOS   , , 0.0, -50.");
        assert_eq!(f[1], None);
        assert_eq!(f[3].as_deref(), Some("-50."));
        let f = free_split("RPP blackhole  -200. 200. -200. 200. -200. 200.");
        assert_eq!(f.len(), 8);
    }

    #[test]
    fn fixed_card() {
        let c = card_from_fixed("ROT-DEFI                   45.       45.       50.       50.       50.bb1rotdefi");
        assert_eq!(c.keyword, "ROT-DEFI");
        assert_eq!(c.what(1), None);
        assert_eq!(c.what_f64(2), Some(45.0));
        assert_eq!(c.sdum.as_deref(), Some("bb1rotdefi"));
    }

    #[test]
    fn regions_and_subzones() {
        let src = "TITLE\n\nGEOBEGIN                                                              COMBNAME\n    0    0\nRPP a -1 1 -1 1 -1 1\nSPH b 0 0 0 0.5\nXYP c 0.0\nEND\nR1           5 +a -(+b +c) | +b -c\nR2           5 | +b\n               +c\nEND\nGEOEND\nASSIGNMA        IRON        R1\n";
        let r = read_str(src).unwrap();
        assert_eq!(r.regions.len(), 2);
        let r1 = &r.regions["R1"];
        assert_eq!(r1.zones.len(), 2);
        assert_eq!(r1.zones[0].to_fluka(), "+a -(+b +c)");
        assert_eq!(r.regions["R2"].zones[0].to_fluka(), "+b +c");
        assert_eq!(r.assignments["R1"], "IRON");
        assert!(r.region_contains("R1", Vec3::new(0.0, 0.0, 0.5)).unwrap());
        assert!(!r.region_contains("R1", Vec3::new(0.0, 0.0, -0.5)).unwrap());
    }
}
