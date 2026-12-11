//! FLUKA input writer (free format; pyg4ometry `fluka.Writer`).

use super::{is_builtin_material, Card, FlukaMaterial, FlukaRegistry, FractionType, RotAxis};
use crate::error::Result;
use crate::expr::format_f64;
use std::fmt::Write as _;
use std::path::Path;

/// Write a FLUKA registry to a file.
pub fn write_file(reg: &FlukaRegistry, path: impl AsRef<Path>) -> Result<()> {
    std::fs::write(path, write_string(reg)?)?;
    Ok(())
}

fn num(v: f64) -> String {
    let s = format_f64(v);
    if s.contains('.') || s.contains('e') || s.contains("inf") || s.contains("NaN") {
        s
    } else {
        format!("{s}.")
    }
}

fn card_string(c: &Card) -> String {
    let mut parts = vec![c.keyword.clone()];
    for w in &c.whats {
        parts.push(w.clone().unwrap_or_default());
    }
    parts.push(c.sdum.clone().unwrap_or_default());
    while parts.len() > 1 && parts.last().is_some_and(|s| s.is_empty()) {
        parts.pop();
    }
    parts.join(", ")
}

fn wrap_region(name: &str, body: &str, width: usize) -> String {
    let head = format!("{name:<12} 5 ");
    let indent = " ".repeat(head.len());
    let mut out = String::new();
    let mut line = head.clone();
    for tok in body.split(' ') {
        if line.len() + tok.len() + 1 > width && line.len() > head.len() {
            out.push_str(line.trim_end());
            out.push('\n');
            line = indent.clone();
        }
        line.push_str(tok);
        line.push(' ');
    }
    out.push_str(line.trim_end());
    out.push('\n');
    out
}

/// Render a FLUKA registry as free-format input.
pub fn write_string(reg: &FlukaRegistry) -> Result<String> {
    let mut s = String::new();
    writeln!(s, "TITLE").unwrap();
    writeln!(s, "{}", reg.title).unwrap();
    writeln!(s, "FREE").unwrap();
    for c in &reg.pre_cards {
        if c.keyword == "GLOBAL" || c.keyword == "FREE" || c.keyword == "FIXED" {
            continue;
        }
        writeln!(s, "{}", card_string(c)).unwrap();
    }
    writeln!(s, "GEOBEGIN, , , , , , , COMBNAME").unwrap();
    writeln!(s, "    0    0").unwrap();
    for (name, nb) in &reg.bodies {
        if !nb.comment.is_empty() {
            for l in nb.comment.lines() {
                writeln!(s, "* {l}").unwrap();
            }
        }
        let p: Vec<String> = nb.body.fluka_parameters()?.into_iter().map(num).collect();
        let mut line = format!("{} {name}", nb.body.type_name());
        for (i, v) in p.iter().enumerate() {
            if i > 0 && i % 6 == 0 {
                line.push_str("\n   ");
            }
            line.push(' ');
            line.push_str(v);
        }
        writeln!(s, "{line}").unwrap();
    }
    writeln!(s, "END").unwrap();
    let all_regions = reg.regions.values().chain(reg.lattices.values().map(|l| &l.cell));
    for r in all_regions {
        if !r.comment.is_empty() {
            for l in r.comment.lines() {
                writeln!(s, "* {l}").unwrap();
            }
        }
        let zones: Vec<String> = r.zones.iter().map(|z| format!("| {}", z.to_fluka())).collect();
        let body = if zones.len() == 1 { zones[0][2..].to_string() } else { zones.join(" ") };
        s.push_str(&wrap_region(&r.name, &body, 120));
    }
    writeln!(s, "END").unwrap();
    for (cell, l) in &reg.lattices {
        let t = if l.inverse { format!("-{}", l.transform) } else { l.transform.clone() };
        writeln!(s, "{}", card_string(&Card::new("LATTICE").with(1, cell).with_sdum(&t))).unwrap();
    }
    writeln!(s, "GEOEND").unwrap();

    // materials (only non-predefined ones, or redefinitions)
    for m in reg.materials.values() {
        match m {
            FlukaMaterial::Builtin { .. } => {}
            FlukaMaterial::Element { name, z, atomic_mass, density, mass_number } => {
                let mut c = Card::new("MATERIAL").with(1, num(*z)).with(3, num(*density)).with_sdum(name);
                if let Some(a) = atomic_mass {
                    c = c.with(2, num(*a));
                }
                if let Some(a) = mass_number {
                    c = c.with(6, num(*a));
                }
                writeln!(s, "{}", card_string(&c)).unwrap();
            }
            FlukaMaterial::Compound { name, density, fractions, fraction_type } => {
                writeln!(s, "{}", card_string(&Card::new("MATERIAL").with(3, num(*density)).with_sdum(name))).unwrap();
                for chunk in fractions.chunks(3) {
                    let mut c = Card::new("COMPOUND").with_sdum(name);
                    for (k, (mname, f)) in chunk.iter().enumerate() {
                        let (fs, ns) = match fraction_type {
                            FractionType::Atomic => (num(*f), mname.clone()),
                            FractionType::Mass => (num(-f), mname.clone()),
                            FractionType::Volume => (num(-f), format!("-{mname}")),
                        };
                        c = c.with(2 * k + 1, fs).with(2 * k + 2, ns);
                    }
                    writeln!(s, "{}", card_string(&c)).unwrap();
                }
            }
        }
    }
    let _ = is_builtin_material;
    for (region, mat) in &reg.assignments {
        writeln!(s, "{}", card_string(&Card::new("ASSIGNMA").with(1, mat).with(2, region))).unwrap();
    }
    for cards in reg.rotdefis.values() {
        for r in cards {
            let axis = match r.axis {
                RotAxis::X => 100,
                RotAxis::Y => 200,
                RotAxis::Z => 300,
            };
            let w1 = axis + r.index.filter(|i| *i < 100).unwrap_or(0);
            let c = Card::new("ROT-DEFI")
                .with(1, num(w1 as f64))
                .with(2, num(r.polar))
                .with(3, num(r.azimuth))
                .with(4, num(r.translation.x / 10.0))
                .with(5, num(r.translation.y / 10.0))
                .with(6, num(r.translation.z / 10.0))
                .with_sdum(&r.name);
            writeln!(s, "{}", card_string(&c)).unwrap();
        }
    }
    for c in &reg.cards {
        writeln!(s, "{}", card_string(c)).unwrap();
    }
    Ok(s)
}
