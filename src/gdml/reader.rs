//! GDML reader.

use crate::define::{Define, Placement, VecRef, Vector};
use crate::error::{Error, Result};
use crate::expr::Expr;
use crate::material::{Component, ComponentKind, Element, ElementKind, Isotope, Material, MaterialKind, Quantity};
use crate::registry::Registry;
use crate::solid::{BoolOp, Facet, MultiUnionNode, RZPoint, Solid, SolidKind, XtruSection, ZPlane};
use crate::surface::{BorderSurface, OpticalSurface, SkinSurface};
use crate::volume::{
    AssemblyVolume, Auxiliary, Axis, LogicalVolume, ParamDims, Parameter, PhysicalVolume, PvKind,
};
use super::xml::XNode;
use std::path::{Path, PathBuf};

/// Read a GDML file. `<file>` references in physical volumes are resolved
/// relative to the file's directory.
pub fn read_file(path: impl AsRef<Path>) -> Result<Registry> {
    let path = path.as_ref();
    let text = std::fs::read_to_string(path)?;
    let base = path.parent().map(Path::to_path_buf).unwrap_or_default();
    read_str(&text, &base)
}

/// Read GDML from a string; `base_dir` is used to resolve `<file>` references.
pub fn read_str(text: &str, base_dir: &Path) -> Result<Registry> {
    let text = super::xml::resolve_entities(text, base_dir)?;
    let root = super::xml::parse(&text)?;
    let root = &root;
    if root.tag() != "gdml" {
        return Err(Error::Xml(format!("root element is <{}>, expected <gdml>", root.tag())));
    }
    let mut r = Reader { reg: Registry::new(), base: base_dir.to_path_buf(), pv_counter: 0 };
    for sec in elems(root) {
        match sec.tag() {
            "define" => r.defines(sec)?,
            "materials" => r.materials(sec)?,
            "solids" => r.solids(sec)?,
            "structure" => r.structure(sec)?,
            "userinfo" => {
                for a in elems(sec).filter(|n| n.tag() == "auxiliary") {
                    r.reg.user_info.push(auxiliary(a));
                }
            }
            "setup" => {
                if r.reg.world.is_none() {
                    r.reg.setup_name = sec.attribute("name").unwrap_or("Default").into();
                    r.reg.setup_version = sec.attribute("version").unwrap_or("1.0").into();
                    if let Some(w) = elems(sec).find(|n| n.tag() == "world") {
                        r.reg.world = Some(req(w, "ref")?);
                    }
                }
            }
            other => return Err(Error::Unsupported(format!("GDML section <{other}>"))),
        }
    }
    Ok(r.reg)
}

struct Reader {
    reg: Registry,
    base: PathBuf,
    pv_counter: usize,
}

fn elems(n: &XNode) -> impl Iterator<Item = &XNode> {
    n.children.iter()
}

fn child<'a>(n: &'a XNode, tag: &str) -> Option<&'a XNode> {
    elems(n).find(|c| c.tag() == tag)
}

fn req(n: &XNode, a: &str) -> Result<String> {
    n.attribute(a)
        .map(|s| s.to_string())
        .ok_or_else(|| Error::Xml(format!("<{}> is missing attribute `{a}`", n.tag())))
}

fn ex(n: &XNode, a: &str, default: &str) -> Expr {
    Expr(n.attribute(a).unwrap_or(default).trim().to_string())
}

fn name_of(n: &XNode) -> Result<String> {
    req(n, "name")
}

fn vector(n: &XNode, default_unit: &str, default_val: &str) -> Vector {
    Vector {
        x: ex(n, "x", default_val),
        y: ex(n, "y", default_val),
        z: ex(n, "z", default_val),
        unit: n.attribute("unit").unwrap_or(default_unit).to_string(),
    }
}

fn inline_vec(n: &XNode, default_unit: &str, default_val: &str) -> VecRef {
    VecRef::Inline { name: n.attribute("name").map(str::to_string), v: vector(n, default_unit, default_val) }
}

fn quantity(n: &XNode, default_unit: &str) -> Quantity {
    Quantity { value: ex(n, "value", "0"), unit: n.attribute("unit").unwrap_or(default_unit).to_string() }
}

fn auxiliary(n: &XNode) -> Auxiliary {
    Auxiliary {
        auxtype: n.attribute("auxtype").unwrap_or("").into(),
        auxvalue: n.attribute("auxvalue").unwrap_or("").into(),
        auxunit: n.attribute("auxunit").map(str::to_string),
        children: elems(n).filter(|c| c.tag() == "auxiliary").map(auxiliary).collect(),
    }
}

fn attrs(n: &XNode) -> Vec<(String, String)> {
    n.attrs.clone()
}

/// Read position/rotation/scale (inline or ref) children with the given
/// tag prefix ("" or "first").
fn placement(n: &XNode, prefix: &str) -> Placement {
    let mut p = Placement::default();
    for c in elems(n) {
        let t = c.tag();
        let Some(t) = t.strip_prefix(prefix) else { continue };
        let r = c.attribute("ref").map(|s| VecRef::Ref(s.to_string()));
        match t {
            "position" => p.position = Some(inline_vec(c, "mm", "0")),
            "rotation" => p.rotation = Some(inline_vec(c, "rad", "0")),
            "scale" => p.scale = Some(inline_vec(c, "", "1")),
            "positionref" => p.position = r,
            "rotationref" => p.rotation = r,
            "scaleref" => p.scale = r,
            _ => {}
        }
    }
    p
}

impl Reader {
    /// Expand `<loop>` elements (recursively) at this level.
    fn expand(&self, nodes: &[XNode]) -> Result<Vec<XNode>> {
        let mut out = Vec::with_capacity(nodes.len());
        for n in nodes {
            if n.tag() == "loop" {
                out.extend(self.expand(&super::xml::expand_loop(n, &self.reg)?)?);
            } else {
                out.push(n.clone());
            }
        }
        Ok(out)
    }

    fn defines(&mut self, sec: &XNode) -> Result<()> {
        self.define_nodes(&sec.children)
    }

    fn define_nodes(&mut self, nodes: &[XNode]) -> Result<()> {
        for n in nodes {
            if n.tag() == "loop" {
                let ex = super::xml::expand_loop(n, &self.reg)?;
                self.define_nodes(&ex)?;
                continue;
            }
            let name = name_of(n)?;
            let d = match n.tag() {
                "constant" => Define::Constant(ex(n, "value", "0")),
                "variable" => Define::Variable(ex(n, "value", "0")),
                "quantity" => Define::Quantity {
                    value: ex(n, "value", "0"),
                    unit: n.attribute("unit").unwrap_or("").into(),
                    qtype: n.attribute("type").unwrap_or("").into(),
                },
                "expression" => Define::Expression(Expr(n.text.trim().to_string())),
                "position" => Define::Position(vector(n, "mm", "0")),
                "rotation" => Define::Rotation(vector(n, "rad", "0")),
                "scale" => Define::Scale(vector(n, "", "1")),
                "matrix" => {
                    let coldim: usize = n.attribute("coldim").unwrap_or("1").trim().parse().unwrap_or(1);
                    let values = n.attribute("values").unwrap_or("").split_whitespace().map(Expr::from).collect();
                    Define::Matrix { coldim, values }
                }
                // as pyg4ometry (which logs a warning) and Geant4, unknown
                // define elements are ignored
                _ => continue,
            };
            match self.reg.defines.get(&name) {
                // Geant4 tolerates identical redefinitions
                Some(old) if *old == d => {}
                Some(_) if matches!(d, Define::Variable(_)) => {
                    self.reg.defines.insert(name, d);
                }
                _ => self.reg.add_define(&name, d)?,
            }
        }
        Ok(())
    }

    fn materials(&mut self, sec: &XNode) -> Result<()> {
        for n in &self.expand(&sec.children)? {
            match n.tag() {
                "isotope" => {
                    let atom = child(n, "atom").map(|a| quantity(a, "g/mole")).unwrap_or(Quantity::new(0.0, "g/mole"));
                    self.reg.add_isotope(Isotope {
                        name: name_of(n)?,
                        z: ex(n, "Z", "0"),
                        n: ex(n, "N", "0"),
                        a: atom,
                        state: n.attribute("state").map(str::to_string),
                    })?;
                }
                "element" => {
                    let fr: Vec<(String, Expr)> = elems(n)
                        .filter(|c| c.tag() == "fraction")
                        .map(|c| Ok((req(c, "ref")?, ex(c, "n", "0"))))
                        .collect::<Result<_>>()?;
                    let kind = if fr.is_empty() {
                        let a = child(n, "atom").map(|a| quantity(a, "g/mole")).unwrap_or(Quantity::new(0.0, "g/mole"));
                        ElementKind::Simple { z: ex(n, "Z", "0"), a }
                    } else {
                        ElementKind::Isotopes(fr)
                    };
                    self.reg.add_element(Element { name: name_of(n)?, formula: n.attribute("formula").unwrap_or("").into(), kind })?;
                }
                "material" => {
                    let name = name_of(n)?;
                    let mut comps = Vec::new();
                    let mut props = Vec::new();
                    let (mut d, mut t, mut p, mut mee) = (None, None, None, None);
                    let mut atom = None;
                    for c in elems(n) {
                        match c.tag() {
                            "D" => d = Some(quantity(c, "g/cm3")),
                            "T" => t = Some(quantity(c, "K")),
                            "P" => p = Some(quantity(c, "pascal")),
                            "MEE" => mee = Some(quantity(c, "eV")),
                            "Dref" => d = Some(Quantity { value: Expr(req(c, "ref")?), unit: "".into() }),
                            "Tref" => t = Some(Quantity { value: Expr(req(c, "ref")?), unit: "".into() }),
                            "Pref" => p = Some(Quantity { value: Expr(req(c, "ref")?), unit: "".into() }),
                            "MEEref" => mee = Some(Quantity { value: Expr(req(c, "ref")?), unit: "".into() }),
                            "atom" => atom = Some(quantity(c, "g/mole")),
                            "fraction" | "composite" => comps.push(Component {
                                reference: req(c, "ref")?,
                                amount: ex(c, "n", "0"),
                                kind: if c.tag() == "fraction" {
                                    ComponentKind::MassFraction
                                } else {
                                    ComponentKind::NAtoms
                                },
                            }),
                            "property" => props.push((req(c, "name")?, req(c, "ref")?)),
                            other => return Err(Error::Unsupported(format!("material child <{other}>"))),
                        }
                    }
                    let kind = if let Some(z) = n.attribute("Z") {
                        MaterialKind::SingleElement { z: Expr(z.into()), a: atom.unwrap_or(Quantity::new(0.0, "g/mole")) }
                    } else if comps.is_empty() && d.is_none() {
                        MaterialKind::Nist
                    } else {
                        // NIST materials used as components (`G4_Cu` in a
                        // mixture) are implicit, like those of volumes
                        for c in &comps {
                            if !self.reg.elements.contains_key(&c.reference) {
                                self.reg.ensure_nist_material(&c.reference);
                            }
                        }
                        MaterialKind::Mixture(comps)
                    };
                    self.reg.add_material(Material {
                        name,
                        kind,
                        density: d,
                        state: n.attribute("state").map(str::to_string),
                        temperature: t,
                        pressure: p,
                        mee,
                        properties: props,
                    })?;
                }
                other => return Err(Error::Unsupported(format!("materials child <{other}>"))),
            }
        }
        Ok(())
    }

    fn solids(&mut self, sec: &XNode) -> Result<()> {
        for n in &self.expand(&sec.children)? {
            let tag = n.tag();
            let name = name_of(n)?;
            if tag == "opticalsurface" {
                let mut o = OpticalSurface::new(
                    &name,
                    n.attribute("model").unwrap_or("glisur"),
                    n.attribute("finish").unwrap_or("polished"),
                    n.attribute("type").unwrap_or("dielectric_dielectric"),
                    ex(n, "value", "1.0"),
                );
                for p in elems(n).filter(|c| c.tag() == "property") {
                    o.properties.push((req(p, "name")?, req(p, "ref")?));
                }
                self.reg.add_optical_surface(o)?;
                continue;
            }
            let get = |a: &str| n.attribute(a).map(|s| s.trim().to_string());
            let kind = if let Some(k) = SolidKind::simple_from_gdml(tag, &get) {
                k
            } else {
                match tag {
                    "polycone" | "polyhedra" => {
                        let zplanes = elems(n)
                            .filter(|c| c.tag() == "zplane")
                            .map(|c| ZPlane { rmin: ex(c, "rmin", "0"), rmax: ex(c, "rmax", "0"), z: ex(c, "z", "0") })
                            .collect();
                        let (sp, dp) = (ex(n, "startphi", "0"), ex(n, "deltaphi", "2*pi"));
                        if tag == "polycone" {
                            SolidKind::Polycone { startphi: sp, deltaphi: dp, zplanes }
                        } else {
                            SolidKind::Polyhedra { startphi: sp, deltaphi: dp, numsides: ex(n, "numsides", "1"), zplanes }
                        }
                    }
                    "genericPolycone" | "genericPolyhedra" => {
                        let rz = elems(n)
                            .filter(|c| c.tag() == "rzpoint")
                            .map(|c| RZPoint { r: ex(c, "r", "0"), z: ex(c, "z", "0") })
                            .collect();
                        let (sp, dp) = (ex(n, "startphi", "0"), ex(n, "deltaphi", "2*pi"));
                        if tag == "genericPolycone" {
                            SolidKind::GenericPolycone { startphi: sp, deltaphi: dp, rz }
                        } else {
                            SolidKind::GenericPolyhedra { startphi: sp, deltaphi: dp, numsides: ex(n, "numsides", "1"), rz }
                        }
                    }
                    "tet" => SolidKind::Tet {
                        vertices: [req(n, "vertex1")?, req(n, "vertex2")?, req(n, "vertex3")?, req(n, "vertex4")?],
                    },
                    "xtru" => {
                        let mut polygon = Vec::new();
                        let mut sections = Vec::new();
                        for c in elems(n) {
                            match c.tag() {
                                "twoDimVertex" => polygon.push([ex(c, "x", "0"), ex(c, "y", "0")]),
                                "section" => sections.push(XtruSection {
                                    z_order: c.attribute("zOrder").and_then(|s| s.trim().parse().ok()).unwrap_or(sections.len() as i32),
                                    z: ex(c, "zPosition", "0"),
                                    x_offset: ex(c, "xOffset", "0"),
                                    y_offset: ex(c, "yOffset", "0"),
                                    scale: ex(c, "scalingFactor", "1"),
                                }),
                                _ => {}
                            }
                        }
                        sections.sort_by_key(|s| s.z_order);
                        SolidKind::ExtrudedSolid { polygon, sections }
                    }
                    "tessellated" => {
                        let mut facets = Vec::new();
                        for c in elems(n) {
                            let nv = match c.tag() {
                                "triangular" => 3,
                                "quadrangular" => 4,
                                _ => continue,
                            };
                            let vertices = (1..=nv).map(|i| req(c, &format!("vertex{i}"))).collect::<Result<_>>()?;
                            let relative = c.attribute("type").map(|t| t.eq_ignore_ascii_case("RELATIVE")).unwrap_or(false);
                            facets.push(Facet { vertices, relative });
                        }
                        SolidKind::Tessellated { facets }
                    }
                    "union" | "subtraction" | "intersection" => {
                        let op = match tag {
                            "union" => BoolOp::Union,
                            "subtraction" => BoolOp::Subtraction,
                            _ => BoolOp::Intersection,
                        };
                        let first = child(n, "first").ok_or_else(|| Error::Xml(format!("boolean `{name}` lacks <first>")))?;
                        let second = child(n, "second").ok_or_else(|| Error::Xml(format!("boolean `{name}` lacks <second>")))?;
                        SolidKind::Boolean {
                            op,
                            first: req(first, "ref")?,
                            second: req(second, "ref")?,
                            placement: placement(n, ""),
                            first_placement: placement(n, "first"),
                        }
                    }
                    "multiUnion" => {
                        let nodes = elems(n)
                            .filter(|c| c.tag() == "multiUnionNode")
                            .map(|c| {
                                let s = child(c, "solid").ok_or_else(|| Error::Xml("multiUnionNode lacks <solid>".into()))?;
                                Ok(MultiUnionNode { name: name_of(c).unwrap_or_default(), solid: req(s, "ref")?, placement: placement(c, "") })
                            })
                            .collect::<Result<_>>()?;
                        SolidKind::MultiUnion { nodes }
                    }
                    "scaledSolid" => {
                        let s = child(n, "solidref").ok_or_else(|| Error::Xml("scaledSolid lacks <solidref>".into()))?;
                        let sc = match (child(n, "scale"), child(n, "scaleref")) {
                            (Some(c), _) => inline_vec(c, "", "1"),
                            (None, Some(c)) => VecRef::Ref(req(c, "ref")?),
                            _ => VecRef::inline(1, 1, 1, ""),
                        };
                        SolidKind::Scaled { solid: req(s, "ref")?, scale: sc }
                    }
                    other => return Err(Error::Unsupported(format!("solid <{other}>"))),
                }
            };
            let mut s = Solid::new(&name, kind);
            if let Some(l) = n.attribute("lunit") {
                s.lunit = l.into();
            }
            if let Some(a) = n.attribute("aunit") {
                s.aunit = a.into();
            }
            self.reg.add_solid(s)?;
        }
        Ok(())
    }

    fn structure(&mut self, sec: &XNode) -> Result<()> {
        for n in &self.expand(&sec.children)? {
            match n.tag() {
                "volume" => {
                    let name = name_of(n)?;
                    let mat = child(n, "materialref").map(|c| req(c, "ref")).transpose()?.unwrap_or_default();
                    let sol = child(n, "solidref").map(|c| req(c, "ref")).transpose()?.unwrap_or_default();
                    self.reg.ensure_nist_material(&mat);
                    let mut lv = LogicalVolume::new(&name, &sol, &mat);
                    for c in &self.expand(&n.children)? {
                        match c.tag() {
                            "materialref" | "solidref" => {}
                            "auxiliary" => lv.auxiliary.push(auxiliary(c)),
                            _ => lv.daughters.push(self.daughter(c)?),
                        }
                    }
                    self.reg.add_logical_volume(lv)?;
                }
                "assembly" => {
                    let mut a = AssemblyVolume::new(&name_of(n)?);
                    for c in &self.expand(&n.children)? {
                        a.daughters.push(self.daughter(c)?);
                    }
                    self.reg.add_assembly(a)?;
                }
                "skinsurface" => {
                    let v = child(n, "volumeref").ok_or_else(|| Error::Xml("skinsurface lacks <volumeref>".into()))?;
                    self.reg.add_skin_surface(SkinSurface {
                        name: name_of(n)?,
                        surface_property: req(n, "surfaceproperty")?,
                        volume: req(v, "ref")?,
                    });
                }
                "bordersurface" => {
                    let refs: Vec<String> = elems(n)
                        .filter(|c| c.tag() == "physvolref")
                        .map(|c| req(c, "ref"))
                        .collect::<Result<_>>()?;
                    if refs.len() != 2 {
                        return Err(Error::Xml("bordersurface needs two <physvolref>".into()));
                    }
                    self.reg.add_border_surface(BorderSurface {
                        name: name_of(n)?,
                        surface_property: req(n, "surfaceproperty")?,
                        pv1: refs[0].clone(),
                        pv2: refs[1].clone(),
                    });
                }
                other => return Err(Error::Unsupported(format!("structure child <{other}>"))),
            }
        }
        Ok(())
    }

    fn volumeref(&mut self, n: &XNode) -> Result<String> {
        if let Some(v) = child(n, "volumeref") {
            return req(v, "ref");
        }
        if let Some(f) = child(n, "file") {
            let path = self.base.join(req(f, "name")?);
            let sub = read_file(&path)?;
            let vol = match f.attribute("volname") {
                Some(v) => v.to_string(),
                None => sub.world_volume()?.to_string(),
            };
            return self.reg.add_volume_recursive(&sub, &vol);
        }
        Err(Error::Xml(format!("<{}> lacks <volumeref> or <file>", n.tag())))
    }

    fn daughter(&mut self, n: &XNode) -> Result<PhysicalVolume> {
        let tag = n.tag();
        let volume = self.volumeref(n)?;
        self.pv_counter += 1;
        let default_name = || format!("{volume}_PV{}", self.pv_counter);
        let name = n.attribute("name").map(str::to_string).unwrap_or_else(default_name);
        let kind = match tag {
            "physvol" => PvKind::Placement {
                placement: placement(n, ""),
                copy_number: n.attribute("copynumber").and_then(|s| s.trim().parse().ok()).unwrap_or(0),
            },
            "replicavol" => {
                let ra = child(n, "replicate_along_axis").ok_or_else(|| Error::Xml("replicavol lacks <replicate_along_axis>".into()))?;
                let dir = child(ra, "direction").ok_or_else(|| Error::Xml("replicate_along_axis lacks <direction>".into()))?;
                let axis = ["x", "y", "z", "rho", "phi"]
                    .iter()
                    .find(|a| dir.attribute(a).is_some_and(|v| v.trim() != "0"))
                    .and_then(|a| Axis::from_name(a))
                    .ok_or_else(|| Error::Xml("replica direction not recognised".into()))?;
                let default_unit = if axis.is_angular() { "rad" } else { "mm" };
                let width = child(ra, "width").map(|c| quantity(c, default_unit)).unwrap_or(Quantity::new(0.0, default_unit));
                let offset = child(ra, "offset").map(|c| quantity(c, default_unit)).unwrap_or(Quantity::new(0.0, default_unit));
                // store width/offset in a common unit
                let unit = width.unit.clone();
                let off = if offset.unit == unit {
                    offset.value
                } else {
                    Expr(format!("({})*{}/{}", offset.value, paren(&offset.unit), paren(&unit)))
                };
                PvKind::Replica { number: ex(n, "number", "1"), axis, width: width.value, offset: off, unit }
            }
            "divisionvol" => PvKind::Division {
                axis: Axis::from_name(&req(n, "axis")?).ok_or_else(|| Error::Xml("bad division axis".into()))?,
                number: ex(n, "number", "0"),
                width: ex(n, "width", "0"),
                offset: ex(n, "offset", "0"),
                unit: n.attribute("unit").unwrap_or("").into(),
            },
            "paramvol" => {
                let pps = child(n, "parameterised_position_size")
                    .ok_or_else(|| Error::Xml("paramvol lacks <parameterised_position_size>".into()))?;
                let mut params = Vec::new();
                for p in elems(pps).filter(|c| c.tag() == "parameters") {
                    let pl = placement(p, "");
                    let dims = elems(p).find(|c| c.tag().ends_with("_dimensions")).map(|d| ParamDims {
                        tag: d.tag().into(),
                        attrs: attrs(d),
                        children: elems(d).map(|c| (c.tag().to_string(), attrs(c))).collect(),
                    });
                    params.push(Parameter {
                        number: p.attribute("number").and_then(|s| s.trim().parse().ok()).unwrap_or(params.len() + 1),
                        position: pl.position,
                        rotation: pl.rotation,
                        dims,
                    });
                }
                PvKind::Parameterised {
                    ncopies: n.attribute("ncopies").and_then(|s| s.trim().parse().ok()).unwrap_or(params.len()),
                    params,
                }
            }
            other => return Err(Error::Unsupported(format!("volume child <{other}>"))),
        };
        Ok(PhysicalVolume { name, volume, kind })
    }
}

fn paren(u: &str) -> String {
    if u.is_empty() { "1".into() } else { format!("({u})") }
}
