//! The [`Registry`]: container for a complete geometry (pyg4ometry
//! `geant4.Registry`), including expression evaluation, dependency
//! ordering and merging of registries.

use crate::define::{Define, Placement, VecRef, Vector};
use crate::error::{Error, Result};
use crate::expr::{self, Context, Expr};
use crate::material::{Element, ElementKind, Isotope, Material, MaterialKind};
use crate::math::{v3, Affine, Mat3, Vec3};
use crate::solid::Solid;
use crate::surface::{BorderSurface, OpticalSurface, SkinSurface};
use crate::units;
use crate::volume::{AssemblyVolume, Auxiliary, LogicalVolume, PhysicalVolume, PvKind};
use indexmap::{IndexMap, IndexSet};
use std::collections::{BTreeMap, HashMap};

/// Reference to either a logical volume or an assembly.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub enum VolumeRef {
    Logical(String),
    Assembly(String),
}

impl VolumeRef {
    pub fn name(&self) -> &str {
        match self {
            VolumeRef::Logical(n) | VolumeRef::Assembly(n) => n,
        }
    }
}

/// A complete geometry description.
#[derive(Clone, Debug)]
pub struct Registry {
    pub defines: IndexMap<String, Define>,
    pub isotopes: IndexMap<String, Isotope>,
    pub elements: IndexMap<String, Element>,
    pub materials: IndexMap<String, Material>,
    pub solids: IndexMap<String, Solid>,
    pub optical_surfaces: IndexMap<String, OpticalSurface>,
    pub logical_volumes: IndexMap<String, LogicalVolume>,
    pub assemblies: IndexMap<String, AssemblyVolume>,
    pub skin_surfaces: Vec<SkinSurface>,
    pub border_surfaces: Vec<BorderSurface>,
    /// `<userinfo>` auxiliaries.
    pub user_info: Vec<Auxiliary>,
    /// Name of the world logical volume (or assembly).
    pub world: Option<String>,
    pub setup_name: String,
    pub setup_version: String,
}

impl Default for Registry {
    fn default() -> Self {
        Registry {
            defines: IndexMap::new(),
            isotopes: IndexMap::new(),
            elements: IndexMap::new(),
            materials: IndexMap::new(),
            solids: IndexMap::new(),
            optical_surfaces: IndexMap::new(),
            logical_volumes: IndexMap::new(),
            assemblies: IndexMap::new(),
            skin_surfaces: Vec::new(),
            border_surfaces: Vec::new(),
            user_info: Vec::new(),
            world: None,
            setup_name: "Default".into(),
            setup_version: "1.0".into(),
        }
    }
}

macro_rules! adder {
    ($fn:ident, $field:ident, $ty:ty, $kind:literal) => {
        #[doc = concat!("Add a ", $kind, "; fails if the name is already used.")]
        pub fn $fn(&mut self, v: $ty) -> Result<()> {
            if self.$field.contains_key(&v.name) {
                return Err(Error::Duplicate { kind: $kind, name: v.name.clone() });
            }
            self.$field.insert(v.name.clone(), v);
            Ok(())
        }
    };
}

/// Evaluation context bound to a registry, with recursion guard.
struct EvalCtx<'a> {
    reg: &'a Registry,
    depth: u32,
}

impl<'a> EvalCtx<'a> {
    fn sub(&self, e: &Expr) -> Result<f64> {
        if self.depth > 256 {
            return Err(Error::expr(e, "recursion too deep (circular definition?)"));
        }
        expr::eval_str(&e.0, &EvalCtx { reg: self.reg, depth: self.depth + 1 })
    }
}

impl<'a> Context for EvalCtx<'a> {
    fn lookup(&self, name: &str) -> Result<f64> {
        match self.reg.defines.get(name) {
            Some(Define::Constant(e)) | Some(Define::Variable(e)) | Some(Define::Expression(e)) => self.sub(e),
            Some(Define::Quantity { value, unit, .. }) => Ok(self.sub(value)? * units::unit_value(unit)?),
            Some(Define::Matrix { values, .. }) if values.len() == 1 => self.sub(&values[0]),
            Some(d) => Err(Error::Invalid(format!("{} `{name}` used as a scalar", d.type_name()))),
            None => units::lookup(name).ok_or_else(|| Error::undefined("variable", name)),
        }
    }
    fn lookup_index(&self, name: &str, idx: &[f64]) -> Result<f64> {
        match self.reg.defines.get(name) {
            Some(Define::Matrix { coldim, values }) => {
                let k = match idx {
                    [i] => (*i as i64 - 1) as usize,
                    [i, j] => (*i as i64 - 1) as usize * coldim + (*j as i64 - 1) as usize,
                    _ => return Err(Error::Invalid(format!("bad index into matrix `{name}`"))),
                };
                let e = values.get(k).ok_or_else(|| Error::Invalid(format!("index out of range for matrix `{name}`")))?;
                self.sub(e)
            }
            _ => Err(Error::undefined("matrix", name)),
        }
    }
}

impl Registry {
    pub fn new() -> Self {
        Self::default()
    }

    // ------------------------------------------------------------ adding

    /// Add a named define; fails if the name is already used.
    pub fn add_define(&mut self, name: &str, d: Define) -> Result<()> {
        if self.defines.contains_key(name) {
            return Err(Error::Duplicate { kind: "define", name: name.into() });
        }
        self.defines.insert(name.into(), d);
        Ok(())
    }
    pub fn add_constant(&mut self, name: &str, v: impl Into<Expr>) -> Result<()> {
        self.add_define(name, Define::Constant(v.into()))
    }
    pub fn add_variable(&mut self, name: &str, v: impl Into<Expr>) -> Result<()> {
        self.add_define(name, Define::Variable(v.into()))
    }
    pub fn add_expression(&mut self, name: &str, v: impl Into<Expr>) -> Result<()> {
        self.add_define(name, Define::Expression(v.into()))
    }
    pub fn add_quantity(&mut self, name: &str, v: impl Into<Expr>, unit: &str, qtype: &str) -> Result<()> {
        self.add_define(name, Define::Quantity { value: v.into(), unit: unit.into(), qtype: qtype.into() })
    }
    pub fn add_position(&mut self, name: &str, x: impl Into<Expr>, y: impl Into<Expr>, z: impl Into<Expr>, unit: &str) -> Result<()> {
        self.add_define(name, Define::Position(Vector::new(x, y, z, unit)))
    }
    pub fn add_rotation(&mut self, name: &str, x: impl Into<Expr>, y: impl Into<Expr>, z: impl Into<Expr>, unit: &str) -> Result<()> {
        self.add_define(name, Define::Rotation(Vector::new(x, y, z, unit)))
    }
    pub fn add_scale(&mut self, name: &str, x: impl Into<Expr>, y: impl Into<Expr>, z: impl Into<Expr>) -> Result<()> {
        self.add_define(name, Define::Scale(Vector::new(x, y, z, "")))
    }
    pub fn add_matrix(&mut self, name: &str, coldim: usize, values: Vec<Expr>) -> Result<()> {
        self.add_define(name, Define::Matrix { coldim, values })
    }

    adder!(add_isotope, isotopes, Isotope, "isotope");
    adder!(add_element, elements, Element, "element");
    adder!(add_material, materials, Material, "material");
    adder!(add_solid, solids, Solid, "solid");
    adder!(add_optical_surface, optical_surfaces, OpticalSurface, "optical surface");
    adder!(add_logical_volume, logical_volumes, LogicalVolume, "logical volume");
    adder!(add_assembly, assemblies, AssemblyVolume, "assembly volume");

    pub fn add_skin_surface(&mut self, s: SkinSurface) {
        self.skin_surfaces.push(s);
    }
    pub fn add_border_surface(&mut self, s: BorderSurface) {
        self.border_surfaces.push(s);
    }

    /// Make sure a NIST material named `name` exists if it is a `G4_` name.
    pub fn ensure_nist_material(&mut self, name: &str) {
        if crate::nist::is_nist_material(name) && !self.materials.contains_key(name) {
            self.materials.insert(name.into(), Material::nist(name));
        }
    }

    /// Add a daughter placement to a logical volume or assembly.
    /// Define a NIST element explicitly (pyg4ometry
    /// `nist_element_2geant4Element`): an element from its isotopes
    /// `<name>_<N>`, or, with a single isotope, a simple element whose
    /// molar mass is (as in pyg4ometry) its nucleon number. Already
    /// defined isotopes and elements are reused. Returns the element name.
    pub fn add_nist_element(&mut self, name: &str) -> Result<String> {
        let Some(crate::nist::NistEntry::Element(e)) = crate::nist::lookup(name) else {
            return Err(Error::Invalid(format!("`{name}` is not a NIST element")));
        };
        if self.elements.contains_key(&e.name) {
            return Ok(e.name.clone());
        }
        let symbol = e.name.trim_start_matches("G4_");
        let el = if e.isotopes.len() > 1 {
            let mut isos = Vec::new();
            for (n, molar, frac) in &e.isotopes {
                let iname = format!("{}_{n}", e.name);
                if !self.isotopes.contains_key(&iname) {
                    self.add_isotope(Isotope::new(&iname, e.z as i32, *n as i32, *molar))?;
                }
                isos.push((iname, Expr::from(*frac)));
            }
            Element::from_isotopes(&e.name, symbol, isos)
        } else {
            Element::simple(&e.name, symbol, e.z as i32, e.isotopes.first().map(|i| i.0 as f64).unwrap_or(0.0))
        };
        self.add_element(el)?;
        Ok(e.name.clone())
    }

    /// Define a NIST material explicitly (pyg4ometry
    /// `nist_material_2geant4Material`): a compound of NIST elements by
    /// mass fraction, or for an element `Material_<name>`, made of that
    /// element only. Returns the material name.
    pub fn add_nist_material(&mut self, name: &str) -> Result<String> {
        let (mname, density, state, comps) = match crate::nist::lookup(name) {
            Some(crate::nist::NistEntry::Material(m)) => {
                let mut comps = Vec::new();
                for (z, _, frac) in &m.elements {
                    let el = crate::nist::element_with_z(*z).ok_or_else(|| Error::Invalid(format!("no NIST element Z={z}")))?;
                    comps.push((self.add_nist_element(&el.name)?, *frac));
                }
                (m.name.clone(), m.density, m.state.clone(), comps)
            }
            Some(crate::nist::NistEntry::Element(e)) => {
                let el = self.add_nist_element(&e.name)?;
                (format!("Material_{}", e.name), e.density, e.state.clone(), vec![(el, 1.0)])
            }
            None => return Err(Error::Invalid(format!("`{name}` is not a NIST material"))),
        };
        if !self.materials.contains_key(&mname) {
            let c: Vec<(&str, f64)> = comps.iter().map(|(n, f)| (n.as_str(), *f)).collect();
            let mut mat = Material::mass_fractions(&mname, density, &c);
            mat.state = Some(state);
            self.add_material(mat)?;
        }
        Ok(mname)
    }

    pub fn add_daughter(&mut self, mother: &str, pv: PhysicalVolume) -> Result<()> {
        if let Some(lv) = self.logical_volumes.get_mut(mother) {
            lv.daughters.push(pv);
            Ok(())
        } else if let Some(a) = self.assemblies.get_mut(mother) {
            a.daughters.push(pv);
            Ok(())
        } else {
            Err(Error::undefined("volume", mother))
        }
    }

    pub fn set_world(&mut self, name: &str) {
        self.world = Some(name.into());
    }

    // ------------------------------------------------------------ lookup

    pub fn solid(&self, name: &str) -> Result<&Solid> {
        self.solids.get(name).ok_or_else(|| Error::undefined("solid", name))
    }
    pub fn material(&self, name: &str) -> Result<&Material> {
        self.materials.get(name).ok_or_else(|| Error::undefined("material", name))
    }
    pub fn logical_volume(&self, name: &str) -> Result<&LogicalVolume> {
        self.logical_volumes.get(name).ok_or_else(|| Error::undefined("logical volume", name))
    }
    pub fn logical_volume_mut(&mut self, name: &str) -> Result<&mut LogicalVolume> {
        self.logical_volumes.get_mut(name).ok_or_else(|| Error::undefined("logical volume", name))
    }
    pub fn assembly(&self, name: &str) -> Result<&AssemblyVolume> {
        self.assemblies.get(name).ok_or_else(|| Error::undefined("assembly", name))
    }
    pub fn volume_ref(&self, name: &str) -> Result<VolumeRef> {
        if self.logical_volumes.contains_key(name) {
            Ok(VolumeRef::Logical(name.into()))
        } else if self.assemblies.contains_key(name) {
            Ok(VolumeRef::Assembly(name.into()))
        } else {
            Err(Error::undefined("volume", name))
        }
    }
    /// Daughters of a logical volume or assembly.
    pub fn daughters(&self, name: &str) -> Result<&[PhysicalVolume]> {
        match self.volume_ref(name)? {
            VolumeRef::Logical(n) => Ok(&self.logical_volumes[&n].daughters),
            VolumeRef::Assembly(n) => Ok(&self.assemblies[&n].daughters),
        }
    }
    pub fn world_volume(&self) -> Result<&str> {
        self.world.as_deref().ok_or_else(|| Error::Invalid("no world volume set".into()))
    }
    /// Find a physical volume by name (first match) and its mother.
    pub fn find_physical_volume(&self, name: &str) -> Option<(&str, &PhysicalVolume)> {
        for lv in self.logical_volumes.values() {
            if let Some(pv) = lv.daughters.iter().find(|p| p.name == name) {
                return Some((&lv.name, pv));
            }
        }
        for a in self.assemblies.values() {
            if let Some(pv) = a.daughters.iter().find(|p| p.name == name) {
                return Some((&a.name, pv));
            }
        }
        None
    }

    // ------------------------------------------------------------ evaluation

    /// Evaluate an expression in the context of this registry.
    pub fn eval(&self, e: &Expr) -> Result<f64> {
        expr::eval_str(&e.0, &EvalCtx { reg: self, depth: 0 })
    }
    /// pyg4ometry `gdml.upgradeToStringExpression` for a string: the
    /// expression itself if it can be evaluated with this registry's
    /// defines, an error otherwise. (Numbers become
    /// [`expr::format_fixed`] strings.)
    pub fn upgrade_to_string_expression(&self, s: &str) -> Result<String> {
        self.eval_str(s)?;
        Ok(s.to_string())
    }
    /// Expression for element `idx` (0-based, as in pyg4ometry) of matrix
    /// define `name`: `name[i+1,j+1]` (GDML is 1-based).
    pub fn matrix_element(&self, name: &str, idx: &[usize]) -> Result<Expr> {
        match self.defines.get(name) {
            Some(Define::Matrix { coldim, values }) => {
                let flat = match idx {
                    [i] => *i,
                    [i, j] => i * coldim + j,
                    _ => return Err(Error::Invalid(format!("matrix `{name}`: index must have 1 or 2 values"))),
                };
                if flat >= values.len() || (idx.len() == 2 && idx[1] >= *coldim) {
                    return Err(Error::Invalid(format!("matrix `{name}`: index {idx:?} out of range")));
                }
                let i: Vec<String> = idx.iter().map(|i| (i + 1).to_string()).collect();
                Ok(Expr(format!("{name}[{}]", i.join(","))))
            }
            _ => Err(Error::undefined("matrix", name)),
        }
    }
    /// Rename define `old` to `new` (pyg4ometry `Define.setName`),
    /// updating the expressions and references that use it (in defines,
    /// solids and physical volumes).
    pub fn rename_define(&mut self, old: &str, new: &str) -> Result<()> {
        if old == new {
            return Ok(());
        }
        if self.defines.contains_key(new) {
            return Err(Error::Duplicate { kind: "define", name: new.into() });
        }
        let i = self.defines.get_index_of(old).ok_or_else(|| Error::undefined("define", old))?;
        let (_, d) = self.defines.shift_remove_index(i).unwrap();
        self.defines.shift_insert(i, new.to_string(), d);
        let mut rn = Renames::default();
        rn.defines.insert(old.to_string(), new.to_string());
        for d in self.defines.values_mut() {
            for e in d.exprs_mut() {
                rn.expr(e);
            }
        }
        for s in self.solids.values_mut() {
            for e in s.exprs_mut() {
                rn.expr(e);
            }
            for r in s.vec_refs_mut() {
                rn.vecref(r);
            }
            for r in s.vertex_refs_mut() {
                *r = rn.get(&rn.defines, r);
            }
        }
        for pv in self.logical_volumes.values_mut().flat_map(|l| l.daughters.iter_mut()).chain(self.assemblies.values_mut().flat_map(|a| a.daughters.iter_mut())) {
            for e in pv.exprs_mut() {
                rn.expr(e);
            }
            for r in pv.vec_refs_mut() {
                rn.vecref(r);
            }
        }
        Ok(())
    }
    /// Evaluate an expression string.
    pub fn eval_str(&self, s: &str) -> Result<f64> {
        expr::eval_str(s, &EvalCtx { reg: self, depth: 0 })
    }
    /// Evaluate `e * unit`.
    pub fn eval_unit(&self, e: &Expr, unit: &str) -> Result<f64> {
        Ok(self.eval(e)? * units::unit_value(unit)?)
    }
    /// Evaluate a named scalar define.
    pub fn value_of(&self, name: &str) -> Result<f64> {
        EvalCtx { reg: self, depth: 0 }.lookup(name)
    }
    /// Change the value of an existing scalar define (constant, variable,
    /// expression or quantity value).
    pub fn set_value(&mut self, name: &str, v: impl Into<Expr>) -> Result<()> {
        match self.defines.get_mut(name) {
            Some(Define::Constant(e)) | Some(Define::Variable(e)) | Some(Define::Expression(e)) => *e = v.into(),
            Some(Define::Quantity { value, .. }) => *value = v.into(),
            Some(d) => return Err(Error::Invalid(format!("{} `{name}` is not a scalar", d.type_name()))),
            None => return Err(Error::undefined("define", name)),
        }
        Ok(())
    }

    /// Evaluate a vector in internal units.
    pub fn eval_vector(&self, v: &Vector) -> Result<Vec3> {
        let u = units::unit_value(&v.unit)?;
        Ok(v3(self.eval(&v.x)? * u, self.eval(&v.y)? * u, self.eval(&v.z)? * u))
    }

    /// Resolve a position/rotation/scale reference in internal units.
    pub fn eval_vecref(&self, r: &VecRef) -> Result<Vec3> {
        match r {
            VecRef::Inline { v, .. } => self.eval_vector(v),
            VecRef::Ref(n) => match self.defines.get(n) {
                Some(Define::Position(v)) | Some(Define::Rotation(v)) | Some(Define::Scale(v)) => self.eval_vector(v),
                Some(d) => Err(Error::Invalid(format!("{} `{n}` used as a vector", d.type_name()))),
                None => Err(Error::undefined("position/rotation/scale", n)),
            },
        }
    }

    /// Affine transform (daughter → mother) of a placement, following
    /// Geant4's GDML conventions.
    pub fn placement_transform(&self, p: &Placement) -> Result<Affine> {
        let pos = p.position.as_ref().map(|r| self.eval_vecref(r)).transpose()?.unwrap_or_default();
        let rot = p.rotation.as_ref().map(|r| self.eval_vecref(r)).transpose()?.unwrap_or_default();
        let scl = p.scale.as_ref().map(|r| self.eval_vecref(r)).transpose()?.unwrap_or(v3(1.0, 1.0, 1.0));
        Ok(Affine::from_gdml(pos, rot, scl))
    }

    /// Density of a material in g/cm3.
    pub fn material_density(&self, name: &str) -> Result<f64> {
        let gcm3 = units::unit_value("g/cm3")?;
        match self.materials.get(name) {
            Some(m) => match &m.density {
                Some(q) => Ok(self.eval_unit(&q.value, &q.unit)? / gcm3),
                None => crate::nist::material_density(name)
                    .ok_or_else(|| Error::Unsupported(format!("density of NIST material `{name}` unknown"))),
            },
            None => crate::nist::material_density(name).ok_or_else(|| Error::undefined("material", name)),
        }
    }

    // ------------------------------------------------------------ ordering

    /// Defines ordered so that every define comes after those it uses.
    pub fn ordered_defines(&self) -> Vec<&str> {
        let mut out = IndexSet::new();
        fn visit<'a>(r: &'a Registry, n: &'a str, out: &mut IndexSet<&'a str>, stack: &mut Vec<&'a str>) {
            if out.contains(n) || stack.contains(&n) {
                return;
            }
            let Some((key, d)) = r.defines.get_key_value(n) else { return };
            stack.push(key);
            for e in d.exprs() {
                for id in e.identifiers() {
                    if let Some((k, _)) = r.defines.get_key_value(id.as_str()) {
                        visit(r, k, out, stack);
                    }
                }
            }
            stack.pop();
            out.insert(key.as_str());
        }
        for k in self.defines.keys() {
            visit(self, k, &mut out, &mut vec![]);
        }
        out.into_iter().collect()
    }

    /// Materials ordered so that component materials come first.
    pub fn ordered_materials(&self) -> Vec<&str> {
        let mut out = IndexSet::new();
        fn visit<'a>(r: &'a Registry, n: &str, out: &mut IndexSet<&'a str>, depth: usize) {
            let Some((key, m)) = r.materials.get_key_value(n) else { return };
            if out.contains(key.as_str()) || depth > 64 {
                return;
            }
            if let MaterialKind::Mixture(c) = &m.kind {
                for comp in c {
                    visit(r, &comp.reference, out, depth + 1);
                }
            }
            out.insert(key.as_str());
        }
        for k in self.materials.keys() {
            visit(self, k, &mut out, 0);
        }
        out.into_iter().collect()
    }

    /// Solids ordered so that boolean operands come first.
    pub fn ordered_solids(&self) -> Vec<&str> {
        let mut out = IndexSet::new();
        fn visit<'a>(r: &'a Registry, n: &str, out: &mut IndexSet<&'a str>, depth: usize) {
            let Some((key, s)) = r.solids.get_key_value(n) else { return };
            if out.contains(key.as_str()) || depth > 4096 {
                return;
            }
            for d in s.solid_refs() {
                visit(r, d, out, depth + 1);
            }
            out.insert(key.as_str());
        }
        for k in self.solids.keys() {
            visit(self, k, &mut out, 0);
        }
        out.into_iter().collect()
    }

    /// Logical volumes and assemblies ordered daughters-first, starting
    /// from the world and then any remaining volumes.
    pub fn ordered_volumes(&self) -> Vec<VolumeRef> {
        let mut out: IndexSet<VolumeRef> = IndexSet::new();
        fn visit(r: &Registry, n: &str, out: &mut IndexSet<VolumeRef>, depth: usize) {
            let Ok(vr) = r.volume_ref(n) else { return };
            if out.contains(&vr) || depth > 4096 {
                return;
            }
            if let Ok(ds) = r.daughters(n) {
                for d in ds {
                    visit(r, &d.volume, out, depth + 1);
                }
            }
            out.insert(vr);
        }
        if let Some(w) = &self.world {
            visit(self, w, &mut out, 0);
        }
        for k in self.logical_volumes.keys().chain(self.assemblies.keys()) {
            visit(self, k, &mut out, 0);
        }
        out.into_iter().collect()
    }

    // ------------------------------------------------------------ analysis

    /// Summary of the registry content (pyg4ometry `structureAnalysis` /
    /// `solidTypeCountAnalysis`).
    pub fn stats(&self) -> Stats {
        let mut solid_types = BTreeMap::new();
        for s in self.solids.values() {
            *solid_types.entry(s.type_name().to_string()).or_insert(0usize) += 1;
        }
        let mut placements = 0usize;
        let mut max_depth = 0usize;
        let mut material_use = BTreeMap::new();
        if let Some(w) = &self.world {
            fn walk(r: &Registry, n: &str, depth: usize, p: &mut usize, md: &mut usize, mu: &mut BTreeMap<String, usize>) {
                *md = (*md).max(depth);
                if depth > 4096 {
                    return;
                }
                if let Some(lv) = r.logical_volumes.get(n) {
                    *mu.entry(lv.material.clone()).or_insert(0) += 1;
                }
                if let Ok(ds) = r.daughters(n) {
                    for d in ds {
                        *p += 1;
                        walk(r, &d.volume, depth + 1, p, md, mu);
                    }
                }
            }
            walk(self, w, 0, &mut placements, &mut max_depth, &mut material_use);
        }
        Stats {
            n_defines: self.defines.len(),
            n_materials: self.materials.len(),
            n_elements: self.elements.len(),
            n_isotopes: self.isotopes.len(),
            n_solids: self.solids.len(),
            n_logical_volumes: self.logical_volumes.len(),
            n_assemblies: self.assemblies.len(),
            n_physical_volumes: self.logical_volumes.values().map(|l| l.daughters.len()).sum::<usize>()
                + self.assemblies.values().map(|a| a.daughters.len()).sum::<usize>(),
            n_placements_in_tree: placements,
            max_depth,
            solid_types,
            material_use,
        }
    }

    // ------------------------------------------------------------ merging

    /// Assembly `assembly_<lv>` holding copies of the daughters of logical
    /// volume `lv`, i.e. the volume without its own solid and material
    /// (pyg4ometry `LogicalVolume.assemblyVolume`). Returns its name.
    pub fn assembly_from_logical_volume(&mut self, lv: &str) -> Result<String> {
        let daughters = self.logical_volume(lv)?.daughters.clone();
        let name = format!("assembly_{lv}");
        let mut a = AssemblyVolume::new(&name);
        a.daughters = daughters;
        self.add_assembly(a)?;
        Ok(name)
    }

    /// Replace each placement of an assembly in logical volume `lv` by
    /// placements of the assembly's contents (nested assemblies are
    /// flattened too), named `<assembly pv>_<daughter pv>` and positioned in
    /// `lv`'s frame. Reflections are kept as a scale of (1, 1, -1).
    /// Assemblies themselves stay in the registry.
    pub fn collapse_assemblies(&mut self, lv: &str) -> Result<()> {
        fn flatten(reg: &Registry, prefix: &str, t: &Affine, assembly: &str, out: &mut Vec<PhysicalVolume>) -> Result<()> {
            for d in &reg.assembly(assembly)?.daughters {
                let Some(p) = d.placement() else {
                    return Err(Error::Invalid(format!("assembly `{assembly}`: only plain placements can be collapsed")));
                };
                let tt = t.compose(&reg.placement_transform(p)?);
                let name = format!("{prefix}_{}", d.name);
                if reg.assemblies.contains_key(&d.volume) {
                    flatten(reg, &name, &tt, &d.volume, out)?;
                    continue;
                }
                let (m, scale) = if tt.m.det() < 0.0 { (tt.m * Mat3::scale(v3(1.0, 1.0, -1.0)), Some(v3(1.0, 1.0, -1.0))) } else { (tt.m, None) };
                let r = m.to_gdml_rotation();
                let placement = Placement {
                    position: Some(VecRef::Inline { name: Some(format!("{name}_pos")), v: Vector::new(tt.t.x, tt.t.y, tt.t.z, "mm") }),
                    rotation: Some(VecRef::Inline { name: Some(format!("{name}_rot")), v: Vector::new(r.x, r.y, r.z, "rad") }),
                    scale: scale.map(|s| VecRef::Inline { name: Some(format!("{name}_sca")), v: Vector::new(s.x, s.y, s.z, "") }),
                };
                out.push(PhysicalVolume::new(&name, &d.volume, placement).with_copy_number(d.copy_number()));
            }
            Ok(())
        }
        let daughters = self.logical_volume(lv)?.daughters.clone();
        let mut out = Vec::new();
        for d in daughters {
            match d.placement() {
                Some(p) if self.assemblies.contains_key(&d.volume) => {
                    let t = self.placement_transform(p)?;
                    flatten(self, &d.name, &t, &d.volume, &mut out)?;
                }
                _ => out.push(d),
            }
        }
        self.logical_volume_mut(lv)?.daughters = out;
        Ok(())
    }

    /// [`Registry::add_volume_recursive`], optionally collapsing
    /// assemblies into the logical volumes placing them (pyg4ometry
    /// `addVolumeRecursive(volume, collapseAssemblies=True)`); the
    /// collapsed assemblies are not copied. `name` must then be a logical
    /// volume.
    pub fn add_volume_recursive_with(&mut self, other: &Registry, name: &str, collapse_assemblies: bool) -> Result<String> {
        if !collapse_assemblies {
            return self.add_volume_recursive(other, name);
        }
        if other.assemblies.contains_key(name) {
            return Err(Error::Invalid(format!("cannot collapse assemblies when the top volume `{name}` is an assembly")));
        }
        let mut src = other.clone();
        let lvs: Vec<String> = src.collect_dependencies(name)?.volumes.iter().filter(|v| src.logical_volumes.contains_key(*v)).cloned().collect();
        for lv in &lvs {
            src.collapse_assemblies(lv)?;
        }
        self.add_volume_recursive(&src, name)
    }

    /// Copy volume `name` of `other` (and everything it depends on) into
    /// this registry, renaming any object whose name is already taken by a
    /// different object. Returns the (possibly renamed) volume name.
    ///
    /// This is pyg4ometry's `Registry.addVolumeRecursive`.
    pub fn add_volume_recursive(&mut self, other: &Registry, name: &str) -> Result<String> {
        let dep = other.collect_dependencies(name)?;
        let mut rn = Renames::default();

        // decide renames ------------------------------------------------
        fn pick<T: PartialEq>(
            mine: &IndexMap<String, T>,
            theirs: &IndexMap<String, T>,
            names: &IndexSet<String>,
            map: &mut HashMap<String, String>,
            reuse_identical: bool,
            taken: &dyn Fn(&str) -> bool,
        ) {
            for n in names {
                match mine.get(n) {
                    None if !taken(n) => {}
                    Some(m) if reuse_identical && Some(m) == theirs.get(n) => {}
                    _ => {
                        let mut k = 1;
                        loop {
                            let cand = format!("{n}_{k}");
                            if !mine.contains_key(&cand) && !taken(&cand) && !theirs.contains_key(&cand) {
                                map.insert(n.clone(), cand);
                                break;
                            }
                            k += 1;
                        }
                    }
                }
            }
        }
        let no = |_: &str| false;
        pick(&self.defines, &other.defines, &dep.defines, &mut rn.defines, true, &no);
        pick(&self.isotopes, &other.isotopes, &dep.isotopes, &mut rn.isotopes, true, &no);
        pick(&self.elements, &other.elements, &dep.elements, &mut rn.elements, true, &no);
        pick(&self.materials, &other.materials, &dep.materials, &mut rn.materials, true, &no);
        pick(&self.solids, &other.solids, &dep.solids, &mut rn.solids, false, &no);
        pick(&self.optical_surfaces, &other.optical_surfaces, &dep.optical, &mut rn.optical, true, &no);
        let asm = self.assemblies.clone();
        let lvs: IndexSet<String> = dep.volumes.iter().filter(|v| other.logical_volumes.contains_key(*v)).cloned().collect();
        let ams: IndexSet<String> = dep.volumes.iter().filter(|v| other.assemblies.contains_key(*v)).cloned().collect();
        pick(&self.logical_volumes, &other.logical_volumes, &lvs, &mut rn.volumes, false, &|n| asm.contains_key(n));
        let lvn = self.logical_volumes.clone();
        pick(&self.assemblies, &other.assemblies, &ams, &mut rn.volumes, false, &|n| lvn.contains_key(n));

        // copy -------------------------------------------------------------
        for n in &dep.defines {
            let new = rn.get(&rn.defines, n);
            if self.defines.contains_key(&new) {
                continue;
            }
            let mut d = other.defines[n].clone();
            for e in d.exprs_mut() {
                rn.expr(e);
            }
            self.defines.insert(new, d);
        }
        for n in &dep.isotopes {
            let new = rn.get(&rn.isotopes, n);
            if self.isotopes.contains_key(&new) {
                continue;
            }
            let mut i = other.isotopes[n].clone();
            i.name = new.clone();
            rn.expr(&mut i.z);
            rn.expr(&mut i.n);
            rn.expr(&mut i.a.value);
            self.isotopes.insert(new, i);
        }
        for n in &dep.elements {
            let new = rn.get(&rn.elements, n);
            if self.elements.contains_key(&new) {
                continue;
            }
            let mut e = other.elements[n].clone();
            e.name = new.clone();
            match &mut e.kind {
                ElementKind::Simple { z, a } => {
                    rn.expr(z);
                    rn.expr(&mut a.value);
                }
                ElementKind::Isotopes(v) => {
                    for (iso, f) in v {
                        *iso = rn.get(&rn.isotopes, iso);
                        rn.expr(f);
                    }
                }
            }
            self.elements.insert(new, e);
        }
        for n in &dep.materials {
            let new = rn.get(&rn.materials, n);
            if self.materials.contains_key(&new) {
                continue;
            }
            let mut m = other.materials[n].clone();
            m.name = new.clone();
            for q in [&mut m.density, &mut m.temperature, &mut m.pressure, &mut m.mee].into_iter().flatten() {
                rn.expr(&mut q.value);
            }
            match &mut m.kind {
                MaterialKind::SingleElement { z, a } => {
                    rn.expr(z);
                    rn.expr(&mut a.value);
                }
                MaterialKind::Mixture(c) => {
                    for comp in c {
                        comp.reference = if other.materials.contains_key(&comp.reference) {
                            rn.get(&rn.materials, &comp.reference)
                        } else {
                            rn.get(&rn.elements, &comp.reference)
                        };
                        rn.expr(&mut comp.amount);
                    }
                }
                MaterialKind::Nist => {}
            }
            for p in &mut m.properties {
                p.1 = rn.get(&rn.defines, &p.1);
            }
            self.materials.insert(new, m);
        }
        for n in &dep.optical {
            let new = rn.get(&rn.optical, n);
            if self.optical_surfaces.contains_key(&new) {
                continue;
            }
            let mut o = other.optical_surfaces[n].clone();
            o.name = new.clone();
            rn.expr(&mut o.value);
            for p in &mut o.properties {
                p.1 = rn.get(&rn.defines, &p.1);
            }
            self.optical_surfaces.insert(new, o);
        }
        for n in &dep.solids {
            let new = rn.get(&rn.solids, n);
            let mut s = other.solids[n].clone();
            s.name = new.clone();
            for e in s.exprs_mut() {
                rn.expr(e);
            }
            for r in s.solid_refs_mut() {
                *r = rn.get(&rn.solids, r);
            }
            for r in s.vec_refs_mut() {
                rn.vecref(r);
            }
            for r in s.vertex_refs_mut() {
                *r = rn.get(&rn.defines, r);
            }
            self.solids.insert(new, s);
        }
        let fix_pvs = |rn: &Renames, pvs: &mut Vec<PhysicalVolume>| {
            for pv in pvs {
                pv.volume = rn.get(&rn.volumes, &pv.volume);
                for e in pv.exprs_mut() {
                    rn.expr(e);
                }
                for r in pv.vec_refs_mut() {
                    rn.vecref(r);
                }
                if let PvKind::Parameterised { params, .. } = &mut pv.kind {
                    for p in params {
                        if let Some(d) = &mut p.dims {
                            for a in d.attrs.iter_mut().chain(d.children.iter_mut().flat_map(|c| c.1.iter_mut())) {
                                let mut e = Expr(a.1.clone());
                                rn.expr(&mut e);
                                a.1 = e.0;
                            }
                        }
                    }
                }
            }
        };
        for n in &dep.volumes {
            let new = rn.get(&rn.volumes, n);
            if let Some(lv) = other.logical_volumes.get(n) {
                let mut lv = lv.clone();
                lv.name = new.clone();
                lv.solid = rn.get(&rn.solids, &lv.solid);
                lv.material = rn.get(&rn.materials, &lv.material);
                fix_pvs(&rn, &mut lv.daughters);
                self.logical_volumes.insert(new, lv);
            } else if let Some(a) = other.assemblies.get(n) {
                let mut a = a.clone();
                a.name = new.clone();
                fix_pvs(&rn, &mut a.daughters);
                self.assemblies.insert(new, a);
            }
        }
        for s in &other.skin_surfaces {
            if dep.volumes.contains(&s.volume) {
                let mut s = s.clone();
                s.volume = rn.get(&rn.volumes, &s.volume);
                s.surface_property = rn.get(&rn.optical, &s.surface_property);
                self.skin_surfaces.push(s);
            }
        }
        for b in &other.border_surfaces {
            if dep.pvs.contains(&b.pv1) && dep.pvs.contains(&b.pv2) {
                let mut b = b.clone();
                b.surface_property = rn.get(&rn.optical, &b.surface_property);
                self.border_surfaces.push(b);
            }
        }
        Ok(rn.get(&rn.volumes, name))
    }

    /// Everything a volume depends on.
    pub fn collect_dependencies(&self, name: &str) -> Result<Dependencies> {
        let mut d = Dependencies::default();
        self.volume_ref(name)?;
        let mut stack = vec![name.to_string()];
        while let Some(v) = stack.pop() {
            if !d.volumes.insert(v.clone()) {
                continue;
            }
            let pvs: &[PhysicalVolume] = if let Some(lv) = self.logical_volumes.get(&v) {
                self.collect_solid(&lv.solid, &mut d)?;
                self.collect_material(&lv.material, &mut d);
                &lv.daughters
            } else {
                &self.assembly(&v)?.daughters
            };
            for pv in pvs {
                d.pvs.insert(pv.name.clone());
                stack.push(pv.volume.clone());
                let mut pv = pv.clone();
                for e in pv.exprs_mut() {
                    self.collect_expr(e, &mut d);
                }
                for r in pv.vec_refs_mut() {
                    self.collect_vecref(r, &mut d);
                }
                if let PvKind::Parameterised { params, .. } = &pv.kind {
                    for p in params {
                        if let Some(dims) = &p.dims {
                            for a in dims.attrs.iter().chain(dims.children.iter().flat_map(|c| c.1.iter())) {
                                self.collect_expr(&Expr(a.1.clone()), &mut d);
                            }
                        }
                    }
                }
            }
        }
        for s in &self.skin_surfaces {
            if d.volumes.contains(&s.volume) {
                self.collect_optical(&s.surface_property, &mut d);
            }
        }
        for b in &self.border_surfaces {
            if d.pvs.contains(&b.pv1) && d.pvs.contains(&b.pv2) {
                self.collect_optical(&b.surface_property, &mut d);
            }
        }
        // volumes were pushed parent-first; reverse to daughters-first
        let mut v: Vec<String> = d.volumes.into_iter().collect();
        v.reverse();
        d.volumes = v.into_iter().collect();
        Ok(d)
    }

    fn collect_optical(&self, n: &str, d: &mut Dependencies) {
        if let Some(o) = self.optical_surfaces.get(n)
            && d.optical.insert(n.to_string()) {
                self.collect_expr(&o.value, d);
                for p in &o.properties {
                    self.collect_define(&p.1, d);
                }
            }
    }

    fn collect_define(&self, n: &str, d: &mut Dependencies) {
        if let Some(def) = self.defines.get(n) {
            if d.defines.contains(n) {
                return;
            }
            for e in def.exprs() {
                self.collect_expr(e, d);
            }
            d.defines.insert(n.to_string());
        }
    }

    fn collect_expr(&self, e: &Expr, d: &mut Dependencies) {
        for id in e.identifiers() {
            self.collect_define(&id, d);
        }
    }

    fn collect_vecref(&self, r: &VecRef, d: &mut Dependencies) {
        match r {
            VecRef::Ref(n) => self.collect_define(n, d),
            VecRef::Inline { v, .. } => v.exprs().iter().for_each(|e| self.collect_expr(e, d)),
        }
    }

    fn collect_solid(&self, n: &str, d: &mut Dependencies) -> Result<()> {
        if d.solids.contains(n) {
            return Ok(());
        }
        let mut s = self.solid(n)?.clone();
        for r in s.solid_refs() {
            self.collect_solid(r, d)?;
        }
        for e in s.exprs_mut() {
            self.collect_expr(e, d);
        }
        for r in s.vec_refs_mut() {
            self.collect_vecref(r, d);
        }
        for r in s.vertex_refs_mut() {
            self.collect_define(r, d);
        }
        d.solids.insert(n.to_string());
        Ok(())
    }

    fn collect_material(&self, n: &str, d: &mut Dependencies) {
        if let Some(m) = self.materials.get(n) {
            if d.materials.contains(n) {
                return;
            }
            for q in [&m.density, &m.temperature, &m.pressure, &m.mee].into_iter().flatten() {
                self.collect_expr(&q.value, d);
            }
            for p in &m.properties {
                self.collect_define(&p.1, d);
            }
            match &m.kind {
                MaterialKind::Mixture(c) => {
                    for comp in c {
                        self.collect_expr(&comp.amount, d);
                        if self.materials.contains_key(&comp.reference) {
                            self.collect_material(&comp.reference, d);
                        } else {
                            self.collect_element(&comp.reference, d);
                        }
                    }
                }
                MaterialKind::SingleElement { z, a } => {
                    self.collect_expr(z, d);
                    self.collect_expr(&a.value, d);
                }
                MaterialKind::Nist => {}
            }
            d.materials.insert(n.to_string());
        }
    }

    fn collect_element(&self, n: &str, d: &mut Dependencies) {
        if let Some(e) = self.elements.get(n) {
            if let ElementKind::Isotopes(v) = &e.kind {
                for (iso, f) in v {
                    self.collect_expr(f, d);
                    if let Some(i) = self.isotopes.get(iso) {
                        self.collect_expr(&i.a.value, d);
                        d.isotopes.insert(iso.clone());
                    }
                }
            }
            d.elements.insert(n.to_string());
        }
    }
}

/// Objects a volume depends on (see [`Registry::collect_dependencies`]).
#[derive(Default, Debug, Clone)]
pub struct Dependencies {
    pub defines: IndexSet<String>,
    pub isotopes: IndexSet<String>,
    pub elements: IndexSet<String>,
    pub materials: IndexSet<String>,
    pub solids: IndexSet<String>,
    pub optical: IndexSet<String>,
    /// Logical volumes and assemblies, daughters first.
    pub volumes: IndexSet<String>,
    pub pvs: IndexSet<String>,
}

#[derive(Default)]
struct Renames {
    defines: HashMap<String, String>,
    isotopes: HashMap<String, String>,
    elements: HashMap<String, String>,
    materials: HashMap<String, String>,
    solids: HashMap<String, String>,
    optical: HashMap<String, String>,
    volumes: HashMap<String, String>,
}

impl Renames {
    fn get(&self, m: &HashMap<String, String>, n: &str) -> String {
        m.get(n).cloned().unwrap_or_else(|| n.to_string())
    }
    fn expr(&self, e: &mut Expr) {
        if self.defines.is_empty() {
            return;
        }
        e.0 = expr::rename_identifiers(&e.0, &|n| self.defines.get(n).cloned());
    }
    fn vecref(&self, r: &mut VecRef) {
        match r {
            VecRef::Ref(n) => *n = self.get(&self.defines, n),
            VecRef::Inline { v, .. } => {
                for e in v.exprs_mut() {
                    self.expr(e);
                }
            }
        }
    }
}

/// Registry summary, see [`Registry::stats`].
#[derive(Debug, Clone)]
pub struct Stats {
    pub n_defines: usize,
    pub n_materials: usize,
    pub n_elements: usize,
    pub n_isotopes: usize,
    pub n_solids: usize,
    pub n_logical_volumes: usize,
    pub n_assemblies: usize,
    pub n_physical_volumes: usize,
    pub n_placements_in_tree: usize,
    pub max_depth: usize,
    pub solid_types: BTreeMap<String, usize>,
    pub material_use: BTreeMap<String, usize>,
}

impl std::fmt::Display for Stats {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        writeln!(f, "defines            : {}", self.n_defines)?;
        writeln!(f, "isotopes/elements  : {}/{}", self.n_isotopes, self.n_elements)?;
        writeln!(f, "materials          : {}", self.n_materials)?;
        writeln!(f, "solids             : {}", self.n_solids)?;
        writeln!(f, "logical volumes    : {}", self.n_logical_volumes)?;
        writeln!(f, "assemblies         : {}", self.n_assemblies)?;
        writeln!(f, "physical volumes   : {}", self.n_physical_volumes)?;
        writeln!(f, "placements in tree : {}", self.n_placements_in_tree)?;
        writeln!(f, "max depth          : {}", self.max_depth)?;
        writeln!(f, "solid types:")?;
        for (k, v) in &self.solid_types {
            writeln!(f, "  {k:<20} {v}")?;
        }
        writeln!(f, "material use (logical volumes visited from world):")?;
        for (k, v) in &self.material_use {
            writeln!(f, "  {k:<30} {v}")?;
        }
        Ok(())
    }
}
