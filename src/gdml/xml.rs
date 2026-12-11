//! Minimal owned XML tree used by the GDML reader, plus external entity
//! inclusion and Geant4 `<loop>` expansion.

use crate::error::{Error, Result};
use crate::expr;
use crate::registry::Registry;
use std::path::Path;

#[derive(Clone, Debug, Default)]
pub struct XNode {
    pub tag: String,
    pub attrs: Vec<(String, String)>,
    pub children: Vec<XNode>,
    pub text: String,
}

impl XNode {
    pub fn tag(&self) -> &str {
        &self.tag
    }
    pub fn attribute(&self, k: &str) -> Option<&str> {
        self.attrs.iter().find(|a| a.0 == k).map(|a| a.1.as_str())
    }
}

fn convert(n: roxmltree::Node) -> XNode {
    XNode {
        tag: n.tag_name().name().to_string(),
        attrs: n.attributes().map(|a| (a.name().to_string(), a.value().to_string())).collect(),
        children: n.children().filter(|c| c.is_element()).map(convert).collect(),
        text: n.children().filter(|c| c.is_text()).filter_map(|c| c.text()).collect::<String>(),
    }
}

/// Parse XML text into an owned tree (root element).
pub fn parse(text: &str) -> Result<XNode> {
    let opts = roxmltree::ParsingOptions { allow_dtd: true, ..Default::default() };
    let doc = roxmltree::Document::parse_with_options(text, opts).map_err(|e| Error::Xml(e.to_string()))?;
    Ok(convert(doc.root_element()))
}

/// Inline `<!ENTITY name SYSTEM "file">` references (as Geant4's Xerces
/// parser does), resolving files relative to `base`.
pub fn resolve_entities(text: &str, base: &Path) -> Result<String> {
    let mut out = text.to_string();
    let mut entities = Vec::new();
    let mut pos = 0;
    while let Some(i) = out[pos..].find("<!ENTITY") {
        let start = pos + i;
        let Some(len) = out[start..].find('>') else { break };
        let decl = out[start..start + len + 1].to_string();
        let parts: Vec<&str> = decl.trim_start_matches("<!ENTITY").trim_end_matches('>').split_whitespace().collect();
        if parts.len() >= 3 && parts[1] == "SYSTEM" {
            let file = parts[2].trim_matches(|c| c == '"' || c == '\'');
            let mut content = std::fs::read_to_string(base.join(file))?;
            if let Some(j) = content.find("?>")
                && content.trim_start().starts_with("<?xml") {
                    content = content[j + 2..].to_string();
                }
            entities.push((parts[0].to_string(), content));
            out.replace_range(start..start + len + 1, "");
            pos = start;
        } else {
            pos = start + len + 1;
        }
    }
    for (name, content) in entities {
        out = out.replace(&format!("&{name};"), &content);
    }
    Ok(out)
}

/// Attributes holding names/references, where `x[i]` becomes `x_<value>`.
const NAME_ATTRS: &[&str] = &["name", "ref", "vertex1", "vertex2", "vertex3", "vertex4", "surfaceproperty"];

fn solve_brackets(s: &str, reg: &Registry) -> Result<String> {
    let Some(open) = s.find('[') else { return Ok(s.to_string()) };
    let close = s.rfind(']').ok_or_else(|| Error::Xml(format!("unbalanced brackets in `{s}`")))?;
    let mut out = s[..open].to_string();
    for idx in s[open + 1..close].split(',') {
        let v = reg.eval_str(idx)?;
        out.push('_');
        out.push_str(&expr::format_f64(v.round()));
    }
    out.push_str(&s[close + 1..]);
    Ok(out)
}

fn substitute(n: &XNode, var: &str, val: f64, reg: &Registry) -> Result<XNode> {
    let vs = if val < 0.0 { format!("({})", expr::format_f64(val)) } else { expr::format_f64(val) };
    let sub = |s: &str| expr::rename_identifiers(s, &|id| if id == var { Some(vs.clone()) } else { None });
    let mut out = n.clone();
    for (k, v) in out.attrs.iter_mut() {
        if NAME_ATTRS.contains(&k.as_str()) {
            if v.contains('[') {
                *v = solve_brackets(&sub(v), reg)?;
            }
        } else if k != "for" {
            *v = sub(v);
        }
    }
    if !out.text.trim().is_empty() {
        out.text = sub(&out.text);
    }
    out.children = n.children.iter().map(|c| substitute(c, var, val, reg)).collect::<Result<_>>()?;
    Ok(out)
}

/// Expand one `<loop for from to step>` element into copies of its
/// children with the loop variable substituted.
pub fn expand_loop(l: &XNode, reg: &Registry) -> Result<Vec<XNode>> {
    let var = l.attribute("for").ok_or_else(|| Error::Xml("<loop> lacks `for`".into()))?;
    let cur = reg.value_of(var).unwrap_or(0.0);
    let from = match l.attribute("from") {
        Some(f) => reg.eval_str(f)?,
        None => cur,
    };
    let to = reg.eval_str(l.attribute("to").ok_or_else(|| Error::Xml("<loop> lacks `to`".into()))?)?;
    let step = l.attribute("step").map(|s| reg.eval_str(s)).transpose()?.unwrap_or(1.0);
    if step == 0.0 {
        return Err(Error::Xml("<loop> with zero step".into()));
    }
    let mut out = Vec::new();
    let mut v = from;
    let mut guard = 0;
    while (step > 0.0 && v <= to + 1e-9) || (step < 0.0 && v >= to - 1e-9) {
        for c in &l.children {
            out.push(substitute(c, var, v, reg)?);
        }
        v += step;
        guard += 1;
        if guard > 10_000_000 {
            return Err(Error::Xml("<loop> too long".into()));
        }
    }
    Ok(out)
}
