//! GDML writer.

use crate::define::{Define, Placement, VecRef, Vector};
use crate::error::Result;
use crate::material::{ComponentKind, ElementKind, MaterialKind, Quantity};
use crate::registry::{Registry, VolumeRef};
use crate::solid::{Solid, SolidKind};
use crate::volume::{Auxiliary, PhysicalVolume, PvKind};
use std::fmt::Write as _;
use std::path::Path;

/// Write a registry to a GDML file.
pub fn write_file(reg: &Registry, path: impl AsRef<Path>) -> Result<()> {
    std::fs::write(path, write_string(reg)?)?;
    Ok(())
}

/// Write a BDSIM input file (as pyg4ometry's `Writer.writeGmadTester`)
/// that places the GDML file `gdml_file` (as referenced from the gmad
/// file) in a beam line element long enough for the world volume of
/// `reg`, for testing the geometry in BDSIM.
pub fn write_gmad_tester(reg: &Registry, path: impl AsRef<Path>, gdml_file: &str) -> Result<()> {
    std::fs::write(path, gmad_tester(reg, gdml_file)?)?;
    Ok(())
}

/// Text of [`write_gmad_tester`].
pub fn gmad_tester(reg: &Registry, gdml_file: &str) -> Result<String> {
    let world = reg.world.clone().ok_or_else(|| crate::error::Error::Invalid("registry has no world volume".into()))?;
    // element length (m): the world's extent along z, at least 1 mm
    let length = match crate::analysis::lv_extent(reg, &world, true)? {
        Some((lo, hi)) => ((hi.z - lo.z) / 1000.0).max(1e-3),
        None => 1.0,
    };
    let mut s = String::new();
    writeln!(s, "e1: element, geometry=\"gdml:{}\", l={length}*m;", gdml_file.replace('"', "")).unwrap();
    writeln!(s, "l1: line = (e1);").unwrap();
    writeln!(s, "use, period=l1;").unwrap();
    writeln!(s, "sample, all;").unwrap();
    writeln!(s, "beam, particle=\"e-\", energy=250.0*GeV;").unwrap();
    Ok(s)
}

fn esc(s: &str) -> String {
    let mut o = String::with_capacity(s.len());
    for c in s.chars() {
        match c {
            '&' => o.push_str("&amp;"),
            '<' => o.push_str("&lt;"),
            '>' => o.push_str("&gt;"),
            '"' => o.push_str("&quot;"),
            '\'' => o.push_str("&apos;"),
            c => o.push(c),
        }
    }
    o
}

/// Element builder: `<tag a="..." .../>`.
struct El {
    tag: String,
    attrs: Vec<(String, String)>,
    children: Vec<El>,
    text: Option<String>,
}

impl El {
    fn new(tag: &str) -> El {
        El { tag: tag.into(), attrs: vec![], children: vec![], text: None }
    }
    fn a(mut self, k: &str, v: impl ToString) -> El {
        self.attrs.push((k.into(), v.to_string()));
        self
    }
    fn c(mut self, ch: El) -> El {
        self.children.push(ch);
        self
    }
    fn render(&self, out: &mut String, indent: usize) {
        let pad = "  ".repeat(indent);
        let _ = write!(out, "{pad}<{}", self.tag);
        for (k, v) in &self.attrs {
            let _ = write!(out, " {k}=\"{}\"", esc(v));
        }
        if self.children.is_empty() && self.text.is_none() {
            out.push_str("/>\n");
            return;
        }
        out.push('>');
        if let Some(t) = &self.text {
            out.push_str(&esc(t));
            let _ = writeln!(out, "</{}>", self.tag);
            return;
        }
        out.push('\n');
        for c in &self.children {
            c.render(out, indent + 1);
        }
        let _ = writeln!(out, "{pad}</{}>", self.tag);
    }
}

/// Keeps generated/inline element names unique across the document
/// (GDML names are `xs:ID`).
struct Names {
    used: std::collections::HashSet<String>,
}

impl Names {
    fn new(reg: &Registry) -> Names {
        let mut used = std::collections::HashSet::new();
        used.extend(reg.defines.keys().cloned());
        used.extend(reg.isotopes.keys().cloned());
        used.extend(reg.elements.keys().cloned());
        used.extend(reg.materials.keys().cloned());
        used.extend(reg.solids.keys().cloned());
        used.extend(reg.optical_surfaces.keys().cloned());
        used.extend(reg.logical_volumes.keys().cloned());
        used.extend(reg.assemblies.keys().cloned());
        for d in reg.logical_volumes.values().flat_map(|l| l.daughters.iter()).chain(reg.assemblies.values().flat_map(|a| a.daughters.iter())) {
            used.insert(d.name.clone());
        }
        Names { used }
    }
    fn unique(&mut self, wanted: Option<&str>, base: &str) -> String {
        if let Some(w) = wanted
            && self.used.insert(w.to_string()) {
                return w.to_string();
            }
        if self.used.insert(base.to_string()) {
            return base.to_string();
        }
        let mut k = 1;
        loop {
            let c = format!("{base}_{k}");
            if self.used.insert(c.clone()) {
                return c;
            }
            k += 1;
        }
    }
}

fn vec_el(tag: &str, v: &Vector) -> El {
    let mut e = El::new(tag).a("x", &v.x).a("y", &v.y).a("z", &v.z);
    if !v.unit.is_empty() {
        e = e.a("unit", &v.unit);
    }
    e
}

/// position/rotation/scale element for a VecRef, `prefix` e.g. "first".
fn vecref_el(prefix: &str, kind: &str, r: &VecRef, owner: &str, names: &mut Names) -> El {
    match r {
        VecRef::Ref(n) => El::new(&format!("{prefix}{kind}ref")).a("ref", n),
        VecRef::Inline { name, v } => {
            let nm = names.unique(name.as_deref(), &format!("{owner}_{prefix}{kind}"));
            let mut e = El::new(&format!("{prefix}{kind}")).a("name", nm);
            let inner = vec_el("x", v);
            e.attrs.extend(inner.attrs);
            e
        }
    }
}

fn placement_els(p: &Placement, prefix: &str, owner: &str, names: &mut Names) -> Vec<El> {
    let mut v = Vec::new();
    if let Some(r) = &p.position {
        v.push(vecref_el(prefix, "position", r, owner, names));
    }
    if let Some(r) = &p.rotation {
        v.push(vecref_el(prefix, "rotation", r, owner, names));
    }
    if let Some(r) = &p.scale {
        v.push(vecref_el(prefix, "scale", r, owner, names));
    }
    v
}

fn aux_el(a: &Auxiliary) -> El {
    let mut e = El::new("auxiliary").a("auxtype", &a.auxtype).a("auxvalue", &a.auxvalue);
    if let Some(u) = &a.auxunit {
        e = e.a("auxunit", u);
    }
    for c in &a.children {
        e = e.c(aux_el(c));
    }
    e
}

fn is_identifier(s: &str) -> bool {
    let s = s.trim();
    !s.is_empty() && s.chars().next().is_some_and(|c| c.is_ascii_alphabetic() || c == '_') && s.chars().all(|c| c.is_ascii_alphanumeric() || c == '_')
}

fn quantity_el(tag: &str, q: &Quantity, reg: &Registry) -> El {
    if q.unit.is_empty() && is_identifier(&q.value.0) && reg.defines.contains_key(q.value.0.trim()) {
        El::new(&format!("{tag}ref")).a("ref", q.value.0.trim())
    } else {
        let mut e = El::new(tag).a("value", &q.value);
        if !q.unit.is_empty() {
            e = e.a("unit", &q.unit);
        }
        e
    }
}

fn solid_el(s: &Solid, names: &mut Names) -> El {
    let mut e;
    if let Some((tag, params)) = s.kind.simple_gdml() {
        e = El::new(tag).a("name", &s.name);
        for (k, v) in params {
            e = e.a(k, v);
        }
    } else {
        match &s.kind {
            SolidKind::Polycone { startphi, deltaphi, zplanes } | SolidKind::Polyhedra { startphi, deltaphi, zplanes, .. } => {
                let tag = if matches!(s.kind, SolidKind::Polycone { .. }) { "polycone" } else { "polyhedra" };
                e = El::new(tag).a("name", &s.name).a("startphi", startphi).a("deltaphi", deltaphi);
                if let SolidKind::Polyhedra { numsides, .. } = &s.kind {
                    e = e.a("numsides", numsides);
                }
                for z in zplanes {
                    e = e.c(El::new("zplane").a("rmin", &z.rmin).a("rmax", &z.rmax).a("z", &z.z));
                }
            }
            SolidKind::GenericPolycone { startphi, deltaphi, rz } | SolidKind::GenericPolyhedra { startphi, deltaphi, rz, .. } => {
                let tag = if matches!(s.kind, SolidKind::GenericPolycone { .. }) { "genericPolycone" } else { "genericPolyhedra" };
                e = El::new(tag).a("name", &s.name).a("startphi", startphi).a("deltaphi", deltaphi);
                if let SolidKind::GenericPolyhedra { numsides, .. } = &s.kind {
                    e = e.a("numsides", numsides);
                }
                for p in rz {
                    e = e.c(El::new("rzpoint").a("r", &p.r).a("z", &p.z));
                }
            }
            SolidKind::Tet { vertices } => {
                e = El::new("tet").a("name", &s.name);
                for (i, v) in vertices.iter().enumerate() {
                    e = e.a(&format!("vertex{}", i + 1), v);
                }
            }
            SolidKind::ExtrudedSolid { polygon, sections } => {
                e = El::new("xtru").a("name", &s.name);
                for p in polygon {
                    e = e.c(El::new("twoDimVertex").a("x", &p[0]).a("y", &p[1]));
                }
                for (i, sec) in sections.iter().enumerate() {
                    e = e.c(El::new("section")
                        .a("zOrder", i)
                        .a("zPosition", &sec.z)
                        .a("xOffset", &sec.x_offset)
                        .a("yOffset", &sec.y_offset)
                        .a("scalingFactor", &sec.scale));
                }
            }
            SolidKind::Tessellated { facets } => {
                e = El::new("tessellated").a("name", &s.name);
                for f in facets {
                    let mut fe = El::new(if f.vertices.len() == 3 { "triangular" } else { "quadrangular" });
                    for (i, v) in f.vertices.iter().enumerate() {
                        fe = fe.a(&format!("vertex{}", i + 1), v);
                    }
                    e = e.c(fe.a("type", if f.relative { "RELATIVE" } else { "ABSOLUTE" }));
                }
            }
            SolidKind::Boolean { op, first, second, placement, first_placement } => {
                e = El::new(op.tag()).a("name", &s.name);
                e = e.c(El::new("first").a("ref", first)).c(El::new("second").a("ref", second));
                e.children.extend(placement_els(placement, "", &s.name, names));
                e.children.extend(placement_els(first_placement, "first", &s.name, names));
            }
            SolidKind::MultiUnion { nodes } => {
                e = El::new("multiUnion").a("name", &s.name);
                for n in nodes {
                    let mut ne = El::new("multiUnionNode").a("name", &n.name).c(El::new("solid").a("ref", &n.solid));
                    ne.children.extend(placement_els(&n.placement, "", &n.name, names));
                    e = e.c(ne);
                }
            }
            SolidKind::Scaled { solid, scale } => {
                e = El::new("scaledSolid").a("name", &s.name).c(El::new("solidref").a("ref", solid));
                e = e.c(vecref_el("", "scale", scale, &s.name, names));
            }
            _ => unreachable!("simple solids handled above"),
        }
    }
    let has_l = !matches!(s.kind, SolidKind::Boolean { .. } | SolidKind::MultiUnion { .. } | SolidKind::Scaled { .. });
    if has_l {
        e = e.a("lunit", &s.lunit);
        let has_a = matches!(
            s.kind,
            SolidKind::Tubs { .. }
                | SolidKind::CutTubs { .. }
                | SolidKind::Cons { .. }
                | SolidKind::Para { .. }
                | SolidKind::Trap { .. }
                | SolidKind::Sphere { .. }
                | SolidKind::Torus { .. }
                | SolidKind::Hype { .. }
                | SolidKind::TwistedBox { .. }
                | SolidKind::TwistedTrd { .. }
                | SolidKind::TwistedTrap { .. }
                | SolidKind::TwistedTubs { .. }
                | SolidKind::Polycone { .. }
                | SolidKind::Polyhedra { .. }
                | SolidKind::GenericPolycone { .. }
                | SolidKind::GenericPolyhedra { .. }
        );
        if has_a {
            e = e.a("aunit", &s.aunit);
        }
    }
    e
}

fn pv_el(pv: &PhysicalVolume, names: &mut Names, reg: &Registry) -> El {
    let vref = El::new("volumeref").a("ref", &pv.volume);
    match &pv.kind {
        PvKind::Placement { placement, copy_number } => {
            let mut e = El::new("physvol").a("name", &pv.name);
            if *copy_number != 0 {
                e = e.a("copynumber", copy_number);
            }
            e = e.c(vref);
            e.children.extend(placement_els(placement, "", &pv.name, names));
            e
        }
        PvKind::Replica { number, axis, width, offset, unit } => {
            let dir = El::new("direction").a(axis.direction_name(), 1);
            let mut w = El::new("width").a("value", width);
            let mut o = El::new("offset").a("value", offset);
            if !unit.is_empty() {
                w = w.a("unit", unit);
                o = o.a("unit", unit);
            }
            El::new("replicavol")
                .a("number", number)
                .c(vref)
                .c(El::new("replicate_along_axis").c(dir).c(w).c(o))
        }
        PvKind::Division { axis, number, width, offset, unit } => {
            let mut e = El::new("divisionvol")
                .a("axis", axis.division_name())
                .a("number", number)
                .a("width", width)
                .a("offset", offset);
            if !unit.is_empty() {
                e = e.a("unit", unit);
            }
            e.c(vref)
        }
        PvKind::Parameterised { ncopies, params } => {
            let mut pps = El::new("parameterised_position_size");
            for p in params {
                let mut pe = El::new("parameters").a("number", p.number);
                let owner = format!("{}_p{}", pv.name, p.number);
                // schema order: (rotation), position, dimensions; position is mandatory
                if let Some(r) = &p.rotation {
                    let zero = reg.eval_vecref(r).map(|v| v == crate::math::Vec3::ZERO).unwrap_or(false);
                    if !zero {
                        pe = pe.c(vecref_el("", "rotation", r, &owner, names));
                    }
                }
                let zero_pos = VecRef::inline(0, 0, 0, "mm");
                pe = pe.c(vecref_el("", "position", p.position.as_ref().unwrap_or(&zero_pos), &owner, names));
                if let Some(d) = &p.dims {
                    let mut de = El::new(&d.tag);
                    de.attrs = d.attrs.clone();
                    for (t, a) in &d.children {
                        let mut ce = El::new(t);
                        ce.attrs = a.clone();
                        de = de.c(ce);
                    }
                    pe = pe.c(de);
                }
                pps = pps.c(pe);
            }
            El::new("paramvol").a("ncopies", ncopies).c(vref).c(pps)
        }
    }
}

/// Serialise a registry to a GDML string.
pub fn write_string(reg: &Registry) -> Result<String> {
    let mut names = Names::new(reg);
    let names = &mut names;
    let mut defines = El::new("define");
    for n in reg.ordered_defines() {
        let e = match &reg.defines[n] {
            Define::Constant(v) => El::new("constant").a("name", n).a("value", v),
            Define::Variable(v) => El::new("variable").a("name", n).a("value", v),
            Define::Expression(v) => {
                let mut e = El::new("expression").a("name", n);
                e.text = Some(v.0.clone());
                e
            }
            Define::Quantity { value, unit, qtype } => {
                let mut e = El::new("quantity").a("name", n).a("value", value);
                if !unit.is_empty() {
                    e = e.a("unit", unit);
                }
                if !qtype.is_empty() {
                    e = e.a("type", qtype);
                }
                e
            }
            Define::Position(v) => vec_el("position", v).a("name", n),
            Define::Rotation(v) => vec_el("rotation", v).a("name", n),
            Define::Scale(v) => vec_el("scale", v).a("name", n),
            Define::Matrix { coldim, values } => El::new("matrix")
                .a("name", n)
                .a("coldim", coldim)
                .a("values", values.iter().map(|e| e.0.as_str()).collect::<Vec<_>>().join(" ")),
        };
        // put name first for readability
        let mut e = e;
        if let Some(i) = e.attrs.iter().position(|a| a.0 == "name") {
            let a = e.attrs.remove(i);
            e.attrs.insert(0, a);
        }
        defines = defines.c(e);
    }

    let mut materials = El::new("materials");
    for i in reg.isotopes.values() {
        let mut e = El::new("isotope").a("name", &i.name).a("N", &i.n).a("Z", &i.z);
        if let Some(s) = &i.state {
            e = e.a("state", s);
        }
        materials = materials.c(e.c(El::new("atom").a("unit", &i.a.unit).a("value", &i.a.value)));
    }
    for el in reg.elements.values() {
        let mut e = El::new("element").a("name", &el.name);
        if !el.formula.is_empty() {
            e = e.a("formula", &el.formula);
        }
        match &el.kind {
            ElementKind::Simple { z, a } => {
                e = e.a("Z", z).c(El::new("atom").a("unit", &a.unit).a("value", &a.value));
            }
            ElementKind::Isotopes(v) => {
                for (r, f) in v {
                    e = e.c(El::new("fraction").a("n", f).a("ref", r));
                }
            }
        }
        materials = materials.c(e);
    }
    for n in reg.ordered_materials() {
        let m = &reg.materials[n];
        if m.is_nist() {
            continue;
        }
        let mut e = El::new("material").a("name", &m.name);
        if let Some(s) = &m.state {
            e = e.a("state", s);
        }
        if let MaterialKind::SingleElement { z, .. } = &m.kind {
            e = e.a("Z", z);
        }
        for (pn, pr) in &m.properties {
            e = e.c(El::new("property").a("name", pn).a("ref", pr));
        }
        for (tag, q) in [("T", &m.temperature), ("P", &m.pressure), ("MEE", &m.mee), ("D", &m.density)] {
            if let Some(q) = q {
                e = e.c(quantity_el(tag, q, reg));
            }
        }
        match &m.kind {
            MaterialKind::SingleElement { a, .. } => e = e.c(El::new("atom").a("unit", &a.unit).a("value", &a.value)),
            MaterialKind::Mixture(c) => {
                for comp in c {
                    let tag = if comp.kind == ComponentKind::MassFraction { "fraction" } else { "composite" };
                    e = e.c(El::new(tag).a("n", &comp.amount).a("ref", &comp.reference));
                }
            }
            MaterialKind::Nist => {}
        }
        materials = materials.c(e);
    }

    let mut solids = El::new("solids");
    for o in reg.optical_surfaces.values() {
        let mut e = El::new("opticalsurface")
            .a("name", &o.name)
            .a("model", &o.model)
            .a("finish", &o.finish)
            .a("type", &o.surface_type)
            .a("value", &o.value);
        for (pn, pr) in &o.properties {
            e = e.c(El::new("property").a("name", pn).a("ref", pr));
        }
        solids = solids.c(e);
    }
    for n in reg.ordered_solids() {
        solids = solids.c(solid_el(&reg.solids[n], names));
    }

    let mut structure = El::new("structure");
    for v in reg.ordered_volumes() {
        match v {
            VolumeRef::Logical(n) => {
                let lv = &reg.logical_volumes[&n];
                let mut e = El::new("volume")
                    .a("name", &lv.name)
                    .c(El::new("materialref").a("ref", &lv.material))
                    .c(El::new("solidref").a("ref", &lv.solid));
                for d in &lv.daughters {
                    e = e.c(pv_el(d, names, reg));
                }
                for a in &lv.auxiliary {
                    e = e.c(aux_el(a));
                }
                structure = structure.c(e);
            }
            VolumeRef::Assembly(n) => {
                let a = &reg.assemblies[&n];
                let mut e = El::new("assembly").a("name", &a.name);
                for d in &a.daughters {
                    e = e.c(pv_el(d, names, reg));
                }
                structure = structure.c(e);
            }
        }
    }
    for s in &reg.skin_surfaces {
        structure = structure.c(El::new("skinsurface")
            .a("name", &s.name)
            .a("surfaceproperty", &s.surface_property)
            .c(El::new("volumeref").a("ref", &s.volume)));
    }
    for b in &reg.border_surfaces {
        structure = structure.c(El::new("bordersurface")
            .a("name", &b.name)
            .a("surfaceproperty", &b.surface_property)
            .c(El::new("physvolref").a("ref", &b.pv1))
            .c(El::new("physvolref").a("ref", &b.pv2)));
    }

    let mut out = String::from("<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n");
    out.push_str("<gdml xmlns:xsi=\"http://www.w3.org/2001/XMLSchema-instance\" xsi:noNamespaceSchemaLocation=\"http://service-spi.web.cern.ch/service-spi/app/releases/GDML/schema/gdml.xsd\">\n");
    defines.render(&mut out, 1);
    materials.render(&mut out, 1);
    solids.render(&mut out, 1);
    structure.render(&mut out, 1);
    if !reg.user_info.is_empty() {
        let mut ui = El::new("userinfo");
        for a in &reg.user_info {
            ui = ui.c(aux_el(a));
        }
        ui.render(&mut out, 1);
    }
    let mut setup = El::new("setup").a("name", &reg.setup_name).a("version", &reg.setup_version);
    if let Some(w) = &reg.world {
        setup = setup.c(El::new("world").a("ref", w));
    }
    setup.render(&mut out, 1);
    out.push_str("</gdml>\n");
    Ok(out)
}
