//! MCNP input writer.

use super::{Cell, Geom, McnpModel, TrSpec};
use crate::error::Result;
use std::fmt::Write as _;
use std::path::Path;

/// Number formatting accepted by MCNP (shortest round-trip form).
pub(crate) fn num(x: f64) -> String {
    if x == 0.0 {
        return "0".into();
    }
    let a = x.abs();
    if !(1e-4..1e9).contains(&a) {
        format!("{x:e}")
    } else {
        format!("{x}")
    }
}

/// Append words to card lines of at most 80 columns, continuing with five
/// blanks.
fn wrap(out: &mut String, words: &[String], comment: &str) {
    let start = out.len();
    let mut line = String::new();
    for w in words {
        if !line.is_empty() && line.len() + 1 + w.len() > 78 {
            out.push_str(&line);
            out.push('\n');
            line = "     ".to_string();
        } else if !line.is_empty() && !line.ends_with("     ") {
            line.push(' ');
        }
        line.push_str(w);
    }
    if !comment.is_empty() && line.len() + 3 + comment.len() <= 78 {
        line.push_str(" $ ");
        line.push_str(comment);
    } else if !comment.is_empty() {
        // comment card just before the card
        out.insert_str(start, &format!("c {comment}\n"));
    }
    out.push_str(&line);
    out.push('\n');
}

fn geom_words(g: &Geom) -> Vec<String> {
    // split the expression at blanks so that long cells can be wrapped
    g.to_mcnp().split(' ').map(str::to_string).collect()
}

fn tr_words(t: &TrSpec) -> String {
    match t {
        TrSpec::Ref(n) => format!("({n})"),
        TrSpec::Inline { values, .. } => format!("({})", values.iter().map(|v| num(*v)).collect::<Vec<_>>().join(" ")),
    }
}

fn cell_words(c: &Cell) -> Vec<String> {
    let mut w = vec![c.number.to_string(), c.material.to_string()];
    if c.material != 0 {
        w.push(num(c.density.unwrap_or(0.0)));
    }
    w.extend(geom_words(&c.geometry));
    if let Some(i) = c.importance
        && !c.params.iter().any(|p| p.0.starts_with("IMP:"))
    {
        w.push(format!("IMP:N={}", num(i)));
    }
    if let Some(u) = c.universe {
        w.push(format!("U={u}"));
    }
    if let Some(f) = &c.fill {
        let star = matches!(f.transform, Some(TrSpec::Inline { degrees: true, .. }));
        let t = f.transform.as_ref().map(tr_words).unwrap_or_default();
        w.push(format!("{}FILL={}{}", if star { "*" } else { "" }, f.universe, t));
    }
    if let Some(t) = &c.trcl {
        let star = matches!(t, TrSpec::Inline { degrees: true, .. });
        let s = match t {
            TrSpec::Ref(n) => n.to_string(),
            _ => tr_words(t),
        };
        w.push(format!("{}TRCL={s}", if star { "*" } else { "" }));
    }
    if let Some(l) = c.lat {
        w.push(format!("LAT={l}"));
    }
    for (k, v) in &c.params {
        w.push(format!("{k}={v}"));
    }
    w
}

/// MCNP input text of a model.
pub fn write_string(m: &McnpModel) -> Result<String> {
    let mut out = String::new();
    let _ = writeln!(out, "{}", if m.title.is_empty() { "rsg4ometry" } else { &m.title });
    out.push_str("c ---------------------------------------------------------------- cells\nc\n");
    for c in m.cells.values() {
        wrap(&mut out, &cell_words(c), &c.comment);
    }
    out.push('\n');
    out.push_str("c ------------------------------------------------------------- surfaces\nc\n");
    for s in m.surfaces.values() {
        let mut w = vec![format!("{}{}", s.boundary.map(String::from).unwrap_or_default(), s.number)];
        if let Some(t) = s.transform {
            w.push(t.to_string());
        }
        w.push(s.kind.clone());
        w.extend(s.params.iter().map(|x| num(*x)));
        wrap(&mut out, &w, &s.comment);
    }
    out.push('\n');
    out.push_str("c ----------------------------------------------------------------- data\nc\n");
    for t in m.transforms.values() {
        let mut w = vec![format!("{}TR{}", if t.degrees { "*" } else { "" }, t.number)];
        w.extend(t.values.iter().map(|x| num(*x)));
        wrap(&mut out, &w, "");
    }
    for mat in m.materials.values() {
        let mut w = vec![format!("M{}", mat.number)];
        for (z, f) in &mat.components {
            w.push(z.clone());
            w.push(num(*f));
        }
        w.extend(mat.keywords.iter().cloned());
        wrap(&mut out, &w, &mat.comment);
    }
    for d in &m.data_cards {
        let w: Vec<String> = d.split_whitespace().map(str::to_string).collect();
        wrap(&mut out, &w, "");
    }
    Ok(out)
}

/// Write an MCNP input file.
pub fn write_file(m: &McnpModel, path: impl AsRef<Path>) -> Result<()> {
    std::fs::write(path, write_string(m)?)?;
    Ok(())
}
