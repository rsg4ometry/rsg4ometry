//! MCNP input reader.

use super::{Cell, Fill, Geom, Material, McnpModel, Surface, TrSpec, Transform};
use crate::error::{Error, Result};
use std::path::Path;

/// Read an MCNP input file.
pub fn read_file(path: impl AsRef<Path>) -> Result<McnpModel> {
    let text = std::fs::read_to_string(path.as_ref())?;
    read_str(&text)
}

fn err(line: usize, msg: impl std::fmt::Display) -> Error {
    Error::Invalid(format!("MCNP line {line}: {msg}"))
}

/// A logical card: text joined over continuation lines, first line number.
struct Card {
    text: String,
    line: usize,
    comment: String,
}

fn is_comment(line: &str) -> bool {
    // `c` in columns 1-5 followed by a blank or end of line
    let lead = line.len() - line.trim_start().len();
    if lead > 4 {
        return false;
    }
    let t = line.trim_start();
    let mut ch = t.chars();
    matches!(ch.next(), Some('c' | 'C')) && matches!(ch.next(), None | Some(' '))
}

/// Split the deck into title and the three blocks of cards.
fn blocks(text: &str) -> (String, Vec<Vec<Card>>) {
    let lines: Vec<String> = text.lines().map(|l| l.replace('\t', "        ").trim_end_matches('\r').to_string()).collect();
    let mut i = 0;
    // optional message block
    if lines.first().is_some_and(|l| l.trim_start().to_ascii_lowercase().starts_with("message:")) {
        while i < lines.len() && !lines[i].trim().is_empty() {
            i += 1;
        }
        i += 1;
    }
    let title = lines.get(i).cloned().unwrap_or_default().trim().to_string();
    i += 1;
    let mut out: Vec<Vec<Card>> = vec![Vec::new()];
    let mut cont = false;
    let mut pending_comment = String::new();
    while i < lines.len() {
        let raw = &lines[i];
        let ln = i + 1;
        i += 1;
        if raw.trim().is_empty() {
            pending_comment.clear();
            if out.len() == 3 {
                break; // end of data block
            }
            out.push(Vec::new());
            cont = false;
            continue;
        }
        if is_comment(raw) {
            // the last non-empty comment line directly above a card is kept
            // as its comment; an empty `c` line resets it
            pending_comment = raw.trim_start()[1..].trim().to_string();
            continue;
        }
        let (body, inline) = match raw.find('$') {
            Some(p) => (&raw[..p], raw[p + 1..].trim().to_string()),
            None => (raw.as_str(), String::new()),
        };
        let mut body = body.to_string();
        let amp = body.trim_end().ends_with('&');
        if amp {
            let p = body.rfind('&').unwrap();
            body.truncate(p);
        }
        let blk = out.last_mut().unwrap();
        let continuation = cont || (body.starts_with("     ") && !blk.is_empty());
        if continuation && !blk.is_empty() {
            let c = blk.last_mut().unwrap();
            c.text.push(' ');
            c.text.push_str(body.trim());
            if c.comment.is_empty() {
                c.comment = inline;
            }
        } else {
            let pending = std::mem::take(&mut pending_comment);
            let comment = if inline.is_empty() { pending } else { inline };
            blk.push(Card { text: body.trim().to_string(), line: ln, comment });
        }
        cont = amp;
    }
    (title, out)
}

/// Expand repeat notation (`nR`, `nI`, `nJ`, `xM`) in a list of numbers.
/// Jumped entries are returned as NaN.
pub fn expand_numbers(tokens: &[&str], line: usize) -> Result<Vec<f64>> {
    let mut out: Vec<f64> = Vec::new();
    let mut k = 0;
    while k < tokens.len() {
        let t = tokens[k];
        k += 1;
        let up = t.to_ascii_uppercase();
        if let Ok(v) = up.parse::<f64>() {
            out.push(v);
            continue;
        }
        let (num, op) = up.split_at(up.len() - 1);
        let n: f64 = if num.is_empty() { 1.0 } else { num.parse().map_err(|_| err(line, format!("bad number `{t}`")))? };
        match op {
            "R" => {
                let last = *out.last().ok_or_else(|| err(line, "R without a value"))?;
                for _ in 0..n as usize {
                    out.push(last);
                }
            }
            "J" => {
                for _ in 0..n as usize {
                    out.push(f64::NAN);
                }
            }
            "M" => {
                let last = *out.last().ok_or_else(|| err(line, "M without a value"))?;
                out.push(last * n);
            }
            "I" => {
                let last = *out.last().ok_or_else(|| err(line, "I without a value"))?;
                let next: f64 = tokens.get(k).and_then(|s| s.parse().ok()).ok_or_else(|| err(line, "I without a following value"))?;
                let m = n as usize;
                for j in 1..=m {
                    out.push(last + (next - last) * j as f64 / (m + 1) as f64);
                }
            }
            _ => return Err(err(line, format!("bad number `{t}`"))),
        }
    }
    Ok(out)
}

// ------------------------------------------------------------------ geometry

#[derive(Debug, Clone, PartialEq)]
enum Tok {
    Num(String),
    LParen,
    RParen,
    Colon,
    Hash,
}

fn tokenize_geom(s: &str, line: usize) -> Result<Vec<Tok>> {
    let mut out = Vec::new();
    let cs: Vec<char> = s.chars().collect();
    let mut i = 0;
    while i < cs.len() {
        let c = cs[i];
        match c {
            ' ' => i += 1,
            '(' => {
                out.push(Tok::LParen);
                i += 1
            }
            ')' => {
                out.push(Tok::RParen);
                i += 1
            }
            ':' => {
                out.push(Tok::Colon);
                i += 1
            }
            '#' => {
                out.push(Tok::Hash);
                i += 1
            }
            '+' | '-' | '0'..='9' | '.' => {
                let st = i;
                i += 1;
                while i < cs.len() && (cs[i].is_ascii_digit() || cs[i] == '.') {
                    i += 1;
                }
                out.push(Tok::Num(cs[st..i].iter().collect()));
            }
            _ => return Err(err(line, format!("unexpected `{c}` in cell geometry"))),
        }
    }
    Ok(out)
}

struct GeomParser {
    toks: Vec<Tok>,
    pos: usize,
    line: usize,
}

impl GeomParser {
    fn peek(&self) -> Option<&Tok> {
        self.toks.get(self.pos)
    }
    fn union(&mut self) -> Result<Geom> {
        let mut v = vec![self.inter()?];
        while self.peek() == Some(&Tok::Colon) {
            self.pos += 1;
            v.push(self.inter()?);
        }
        Ok(if v.len() == 1 { v.pop().unwrap() } else { Geom::Or(v) })
    }
    fn inter(&mut self) -> Result<Geom> {
        let mut v = Vec::new();
        while let Some(t) = self.peek() {
            if matches!(t, Tok::Colon | Tok::RParen) {
                break;
            }
            v.push(self.unary()?);
        }
        if v.is_empty() {
            return Err(err(self.line, "empty geometry term"));
        }
        Ok(if v.len() == 1 { v.pop().unwrap() } else { Geom::And(v) })
    }
    fn unary(&mut self) -> Result<Geom> {
        let t = self.toks.get(self.pos).cloned().ok_or_else(|| err(self.line, "unexpected end of geometry"))?;
        self.pos += 1;
        match t {
            Tok::Hash => match self.toks.get(self.pos).cloned() {
                Some(Tok::LParen) => {
                    self.pos += 1;
                    let g = self.union()?;
                    self.expect_rparen()?;
                    Ok(Geom::Complement(Box::new(g)))
                }
                Some(Tok::Num(n)) => {
                    self.pos += 1;
                    let c: i64 = n.parse().map_err(|_| err(self.line, format!("bad cell number `#{n}`")))?;
                    Ok(Geom::CellComplement(c))
                }
                _ => Err(err(self.line, "`#` must be followed by a cell number or `(`")),
            },
            Tok::LParen => {
                let g = self.union()?;
                self.expect_rparen()?;
                Ok(g)
            }
            Tok::Num(n) => {
                let (id, facet) = match n.split_once('.') {
                    Some((a, b)) => (a, Some(b.parse::<u8>().map_err(|_| err(self.line, format!("bad facet `{n}`")))?)),
                    None => (n.as_str(), None),
                };
                let id: i64 = id.trim_start_matches('+').parse().map_err(|_| err(self.line, format!("bad surface `{n}`")))?;
                if id == 0 {
                    return Err(err(self.line, "surface number 0"));
                }
                Ok(Geom::Surface { id, facet })
            }
            t => Err(err(self.line, format!("unexpected {t:?} in geometry"))),
        }
    }
    fn expect_rparen(&mut self) -> Result<()> {
        if self.peek() == Some(&Tok::RParen) {
            self.pos += 1;
            Ok(())
        } else {
            Err(err(self.line, "missing `)` in geometry"))
        }
    }
}

/// Parse a cell geometry expression.
pub fn parse_geometry(s: &str) -> Result<Geom> {
    parse_geom_line(s, 0)
}

fn parse_geom_line(s: &str, line: usize) -> Result<Geom> {
    let toks = tokenize_geom(s, line)?;
    let mut p = GeomParser { toks, pos: 0, line };
    let g = p.union()?;
    if p.pos != p.toks.len() {
        return Err(err(line, "unbalanced `)` in geometry"));
    }
    Ok(g)
}

fn is_keyword(w: &str) -> bool {
    let w = w.strip_prefix('*').unwrap_or(w);
    w.chars().next().is_some_and(|c| c.is_ascii_alphabetic())
}

/// Split cell parameters `KEY=value ...` (the `=` is optional).
fn parse_params(s: &str) -> Vec<(String, String)> {
    let s = s.replace('=', " = ").replace('(', " ( ").replace(')', " ) ");
    let words: Vec<&str> = s.split_whitespace().collect();
    let mut out: Vec<(String, String)> = Vec::new();
    let mut depth = 0;
    for w in words {
        if depth == 0 && is_keyword(w) {
            out.push((w.to_ascii_uppercase(), String::new()));
            continue;
        }
        if w == "(" {
            depth += 1;
        }
        if w == ")" {
            depth -= 1;
        }
        if w == "=" && out.last().is_some_and(|p| p.1.is_empty()) {
            continue;
        }
        if let Some(last) = out.last_mut() {
            if !last.1.is_empty() {
                last.1.push(' ');
            }
            last.1.push_str(w);
        }
    }
    out
}

fn parse_trspec(v: &str, degrees: bool, line: usize) -> Result<TrSpec> {
    let inner = v.trim().trim_start_matches('(').trim_end_matches(')').trim();
    let toks: Vec<&str> = inner.split_whitespace().collect();
    let vals = expand_numbers(&toks, line)?;
    if vals.len() == 1 && !v.trim().starts_with('(') {
        return Ok(TrSpec::Ref(vals[0] as i64));
    }
    if vals.len() == 1 {
        return Ok(TrSpec::Ref(vals[0] as i64));
    }
    Ok(TrSpec::Inline { values: vals, degrees })
}

fn apply_params(c: &mut Cell, params: Vec<(String, String)>, line: usize) -> Result<()> {
    for (k, v) in params {
        let key = k.as_str();
        let first = || -> Result<f64> {
            v.split_whitespace().next().and_then(|x| x.parse::<f64>().ok()).ok_or_else(|| err(line, format!("bad value for {k}: `{v}`")))
        };
        if key.starts_with("IMP:") {
            if c.importance.is_none() || key.contains('N') {
                c.importance = Some(first()?);
            }
            c.params.retain(|p| p.0 != k);
            c.params.push((k.clone(), v.clone()));
        } else if key == "U" {
            c.universe = Some(first()? as i64);
        } else if key == "FILL" || key == "*FILL" {
            let (u, rest) = match v.find('(') {
                Some(p) => (&v[..p], Some(&v[p..])),
                None => (v.as_str(), None),
            };
            let uw: Vec<&str> = u.split_whitespace().collect();
            if uw.len() != 1 || uw[0].contains(':') {
                return Err(Error::Unsupported(format!("MCNP line {line}: lattice FILL arrays")));
            }
            let universe: i64 = uw[0].parse().map_err(|_| err(line, format!("bad FILL `{v}`")))?;
            let transform = match rest {
                Some(r) => Some(parse_trspec(r, key.starts_with('*'), line)?),
                None => None,
            };
            c.fill = Some(Fill { universe, transform });
        } else if key == "TRCL" || key == "*TRCL" {
            c.trcl = Some(parse_trspec(&v, key.starts_with('*'), line)?);
        } else if key == "LAT" {
            c.lat = Some(first()? as i64);
        } else {
            c.params.retain(|p| p.0 != k);
            c.params.push((k, v));
        }
    }
    Ok(())
}

fn parse_cell(card: &Card, model: &McnpModel) -> Result<Cell> {
    let line = card.line;
    let words: Vec<&str> = card.text.split_whitespace().collect();
    let num: i64 = words.first().and_then(|w| w.parse().ok()).ok_or_else(|| err(line, format!("bad cell card `{}`", card.text)))?;
    // LIKE n BUT
    if words.get(1).is_some_and(|w| w.eq_ignore_ascii_case("LIKE")) {
        let base: i64 = words.get(2).and_then(|w| w.parse().ok()).ok_or_else(|| err(line, "bad LIKE card"))?;
        let mut c = model.cells.get(&base).cloned().ok_or_else(|| err(line, format!("LIKE refers to unknown cell {base}")))?;
        c.number = num;
        c.comment = card.comment.clone();
        let rest = words.iter().skip(3).skip_while(|w| w.eq_ignore_ascii_case("BUT")).copied().collect::<Vec<_>>().join(" ");
        let params = parse_params(&rest);
        for (k, v) in &params {
            if k == "MAT" {
                c.material = v.parse().map_err(|_| err(line, "bad MAT"))?;
            } else if k == "RHO" {
                c.density = Some(v.parse().map_err(|_| err(line, "bad RHO"))?);
            }
        }
        let params: Vec<_> = params.into_iter().filter(|(k, _)| k != "MAT" && k != "RHO").collect();
        apply_params(&mut c, params, line)?;
        return Ok(c);
    }
    let mat: i64 = words.get(1).and_then(|w| w.parse().ok()).ok_or_else(|| err(line, "bad material number"))?;
    // locate the rest of the card after material (and density)
    let mut rest = card.text.trim_start();
    for _ in 0..(if mat == 0 { 2 } else { 3 }) {
        rest = rest.trim_start();
        let end = rest.find(char::is_whitespace).unwrap_or(rest.len());
        rest = &rest[end..];
    }
    let density = if mat == 0 { None } else { Some(words.get(2).and_then(|w| w.parse::<f64>().ok()).ok_or_else(|| err(line, "bad density"))?) };
    // geometry ends at the first keyword
    let mut split = rest.len();
    let mut pos = 0;
    for w in rest.split_whitespace() {
        let at = rest[pos..].find(w).unwrap() + pos;
        if is_keyword(w) {
            split = at;
            break;
        }
        pos = at + w.len();
    }
    let geometry = parse_geom_line(rest[..split].trim(), line)?;
    let mut c = Cell::new(num, mat, density, geometry);
    c.comment = card.comment.clone();
    apply_params(&mut c, parse_params(&rest[split..]), line)?;
    Ok(c)
}

fn parse_surface(card: &Card) -> Result<Surface> {
    let line = card.line;
    let words: Vec<&str> = card.text.split_whitespace().collect();
    let w0 = *words.first().ok_or_else(|| err(line, "empty surface card"))?;
    let (boundary, nstr) = match w0.chars().next() {
        Some(c @ ('*' | '+')) => (Some(c), &w0[1..]),
        _ => (None, w0),
    };
    let number: i64 = nstr.parse().map_err(|_| err(line, format!("bad surface number `{w0}`")))?;
    let mut k = 1;
    let mut transform = None;
    if let Some(t) = words.get(1).and_then(|w| w.parse::<i64>().ok()) {
        if t > 0 {
            transform = Some(t);
        } else {
            return Err(Error::Unsupported(format!("MCNP line {line}: periodic boundary surfaces")));
        }
        k = 2;
    }
    let kind = words.get(k).ok_or_else(|| err(line, "missing surface mnemonic"))?.to_ascii_uppercase();
    let params = expand_numbers(&words[k + 1..], line)?;
    Ok(Surface { number, transform, kind, params, boundary, comment: card.comment.clone() })
}

/// Parse an MCNP input deck.
pub fn read_str(text: &str) -> Result<McnpModel> {
    let (title, blocks) = blocks(text);
    if blocks.len() < 2 {
        return Err(Error::Invalid("MCNP input needs cell and surface blocks".into()));
    }
    let mut m = McnpModel::new(&title);
    for card in &blocks[1] {
        let s = parse_surface(card)?;
        m.add_surface(s)?;
    }
    let mut cell_imp_data: Option<(Vec<f64>, usize)> = None;
    if let Some(data) = blocks.get(2) {
        for card in data {
            let line = card.line;
            let words: Vec<&str> = card.text.split_whitespace().collect();
            let Some(name) = words.first() else { continue };
            let up = name.to_ascii_uppercase();
            let (star, bare) = match up.strip_prefix('*') {
                Some(b) => (true, b.to_string()),
                None => (false, up.clone()),
            };
            if let Some(n) = bare.strip_prefix("TR").and_then(|n| n.parse::<i64>().ok()) {
                let values = expand_numbers(&words[1..], line)?;
                m.transforms.insert(n, Transform { number: n, values, degrees: star });
            } else if let Some(n) = bare.strip_prefix('M').and_then(|n| n.parse::<i64>().ok()) {
                let mut mat = Material { number: n, comment: card.comment.clone(), ..Default::default() };
                let mut k = 1;
                while k < words.len() {
                    let w = words[k];
                    if w.contains('=') || w.chars().next().is_some_and(|c| c.is_ascii_alphabetic()) {
                        mat.keywords.push(w.to_string());
                        k += 1;
                        continue;
                    }
                    let f: f64 = words.get(k + 1).and_then(|x| x.parse().ok()).ok_or_else(|| err(line, format!("bad material component after `{w}`")))?;
                    mat.components.push((w.to_string(), f));
                    k += 2;
                }
                m.materials.insert(n, mat);
            } else if bare.starts_with("IMP:") && !star {
                let vals = expand_numbers(&words[1..], line)?;
                cell_imp_data = Some((vals, line));
            } else {
                m.data_cards.push(card.text.clone());
            }
        }
    }
    for card in &blocks[0] {
        let c = parse_cell(card, &m)?;
        m.add_cell(c)?;
    }
    if let Some((vals, line)) = cell_imp_data {
        if vals.len() != m.cells.len() {
            return Err(err(line, format!("IMP card has {} entries for {} cells", vals.len(), m.cells.len())));
        }
        for (c, v) in m.cells.values_mut().zip(vals) {
            if !v.is_nan() {
                c.importance = Some(v);
            }
        }
    }
    Ok(m)
}

#[cfg(test)]
mod tests {
    use super::*;

    const DECK: &str = "\
test deck
c cells
1 1 -7.874 -1 2 -3 imp:n=1 $ iron
2 0 (-4:5) #1 imp:n=1
3 like 1 but trcl=(10 0 0)
     u=2
4 0 #(-4:5) 1 &
     imp:n 0

c surfaces
1 rpp -1 1 -1 1 -1 1
2 1 px -0.5
3 so 50
4 cz 2
*5 pz 3

m1 26000 1 nlib=70c
tr1 0 0 0 0 1 0 -1 0 0 0 0 1
imp:n 1 1 1 0
mode n
";

    #[test]
    fn deck() {
        let m = read_str(DECK).unwrap();
        assert_eq!(m.title, "test deck");
        assert_eq!(m.cells.len(), 4);
        assert_eq!(m.surfaces.len(), 5);
        let c1 = &m.cells[&1];
        assert_eq!(c1.material, 1);
        assert_eq!(c1.density, Some(-7.874));
        assert_eq!(c1.comment, "iron");
        assert_eq!(c1.geometry.to_mcnp(), "-1 2 -3");
        assert_eq!(m.cells[&2].geometry.to_mcnp(), "(-4:5) #1");
        let c3 = &m.cells[&3];
        assert_eq!(c3.universe, Some(2));
        assert!(matches!(&c3.trcl, Some(TrSpec::Inline { values, .. }) if values.len() == 3));
        assert_eq!(m.cells[&4].importance, Some(0.0));
        assert_eq!(m.surfaces[&2].transform, Some(1));
        assert_eq!(m.surfaces[&5].boundary, Some('*'));
        assert_eq!(m.materials[&1].components, vec![("26000".to_string(), 1.0)]);
        assert_eq!(m.data_cards, vec!["mode n".to_string()]);
        assert_eq!(expand_numbers(&["1", "2r", "3", "1i", "5", "2m"], 0).unwrap(), vec![1.0, 1.0, 1.0, 3.0, 4.0, 5.0, 10.0]);
    }
}
