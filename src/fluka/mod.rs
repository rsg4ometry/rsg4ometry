//! FLUKA geometry and materials (pyg4ometry `fluka`).
//!
//! * [`read_file`] / [`read_str`]: FLUKA input (fixed and free format,
//!   preprocessor `#define/#if/#ifdef/#ifndef/#elif/#else/#endif/#include`,
//!   geometry directives `$start_transform/translat/expansion`,
//!   `ROT-DEFI`, `LATTICE`, `MATERIAL`, `COMPOUND`, `ASSIGNMA`).
//! * [`write_file`] / [`write_string`]: free-format FLUKA input.
//! * [`to_geant4`]: FLUKA → Geant4 registry (pyg4ometry `fluka2Geant4`).
//! * [`from_geant4`]: Geant4 registry → FLUKA (pyg4ometry `geant4Reg2FlukaReg`).
//!
//! All lengths are stored in millimetres (FLUKA files use centimetres;
//! the conversion happens on reading and writing), angles of `ROT-DEFI`
//! in degrees, densities in g/cm3.

mod body;
mod from_geant4;
mod cards;
mod extruder;
mod flair;
mod reader;
mod to_geant4;
mod writer;

pub use body::Body;
pub use from_geant4::{from_geant4, G4ToFlukaOptions};
pub use cards::{find_low_energy_neutron_data, UsrBdx, UsrBin, LOW_ENERGY_NEUTRON_DATA};
pub use extruder::Extruder;
pub use flair::Flair;
pub use reader::{preprocess_file, read_file, read_file_with_defines, read_str};
pub use to_geant4::{to_geant4, FlukaToG4Options};
pub use writer::{write_file, write_string};

use crate::error::{Error, Result};
use crate::math::{v3, Affine, Mat3, Vec3};
use indexmap::IndexMap;

/// One item of a zone: a body or a parenthesised sub-expression.
#[derive(Clone, Debug, PartialEq)]
pub enum ZoneItem {
    Body(String),
    /// `( ... )`: a union of zones (usually a single zone).
    Sub(Vec<Zone>),
}

/// Intersection of signed items (`+` = inside, `-` = outside).
#[derive(Clone, Debug, PartialEq, Default)]
pub struct Zone {
    pub items: Vec<(bool, ZoneItem)>,
}

impl Zone {
    pub fn new() -> Zone {
        Zone::default()
    }
    pub fn plus(mut self, body: &str) -> Zone {
        self.items.push((true, ZoneItem::Body(body.into())));
        self
    }
    pub fn minus(mut self, body: &str) -> Zone {
        self.items.push((false, ZoneItem::Body(body.into())));
        self
    }
    pub fn plus_sub(mut self, zones: Vec<Zone>) -> Zone {
        self.items.push((true, ZoneItem::Sub(zones)));
        self
    }
    pub fn minus_sub(mut self, zones: Vec<Zone>) -> Zone {
        self.items.push((false, ZoneItem::Sub(zones)));
        self
    }
    /// Names of all bodies used (recursively).
    pub fn bodies(&self, out: &mut Vec<String>) {
        for (_, it) in &self.items {
            match it {
                ZoneItem::Body(b) => {
                    if !out.contains(b) {
                        out.push(b.clone())
                    }
                }
                ZoneItem::Sub(zs) => zs.iter().for_each(|z| z.bodies(out)),
            }
        }
    }
    /// Point classification given a body classifier.
    pub fn contains(&self, inside: &dyn Fn(&str) -> bool) -> bool {
        self.items.iter().all(|(plus, it)| {
            let v = match it {
                ZoneItem::Body(b) => inside(b),
                ZoneItem::Sub(zs) => zs.iter().any(|z| z.contains(inside)),
            };
            v == *plus
        })
    }
    fn rename_bodies(&mut self, f: &dyn Fn(&str) -> String) {
        for (_, it) in &mut self.items {
            match it {
                ZoneItem::Body(b) => *b = f(b),
                ZoneItem::Sub(zs) => zs.iter_mut().for_each(|z| z.rename_bodies(f)),
            }
        }
    }
    /// FLUKA syntax.
    pub fn to_fluka(&self) -> String {
        let mut s = String::new();
        for (plus, it) in &self.items {
            if !s.is_empty() {
                s.push(' ');
            }
            s.push(if *plus { '+' } else { '-' });
            match it {
                ZoneItem::Body(b) => s.push_str(b),
                ZoneItem::Sub(zs) => {
                    s.push('(');
                    let inner: Vec<String> = zs.iter().map(|z| z.to_fluka()).collect();
                    s.push_str(&inner.join(" | "));
                    s.push(')');
                }
            }
        }
        s
    }
}

/// A FLUKA region: union of zones.
#[derive(Clone, Debug, PartialEq, Default)]
pub struct Region {
    pub name: String,
    pub zones: Vec<Zone>,
    pub comment: String,
}

impl Region {
    pub fn new(name: &str) -> Region {
        Region { name: name.into(), zones: Vec::new(), comment: String::new() }
    }
    pub fn with_zone(mut self, z: Zone) -> Region {
        self.zones.push(z);
        self
    }
    pub fn bodies(&self) -> Vec<String> {
        let mut out = Vec::new();
        self.zones.iter().for_each(|z| z.bodies(&mut out));
        out
    }
    pub fn contains(&self, inside: &dyn Fn(&str) -> bool) -> bool {
        self.zones.iter().any(|z| z.contains(inside))
    }
}

/// Rotation axis of a `ROT-DEFI` card.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RotAxis {
    X,
    Y,
    Z,
}

/// One `ROT-DEFI` card (lengths in mm, angles in degrees).
#[derive(Clone, Debug, PartialEq)]
pub struct RotDefi {
    pub name: String,
    pub axis: RotAxis,
    pub polar: f64,
    pub azimuth: f64,
    pub translation: Vec3,
    /// Transformation index (WHAT(1) without the axis part), if given.
    pub index: Option<i32>,
}

impl RotDefi {
    pub fn new(name: &str, axis: RotAxis, polar: f64, azimuth: f64, translation: Vec3) -> RotDefi {
        RotDefi { name: name.into(), axis, polar, azimuth, translation, index: None }
    }

    /// The point transformation `x → R (x + T)` that FLUKA applies (same
    /// matrices as pyg4ometry `RotoTranslation.to4DMatrix`).
    pub fn to_affine(&self) -> Affine {
        let (st, ct) = self.polar.to_radians().sin_cos();
        let (sp, cp) = self.azimuth.to_radians().sin_cos();
        let t = self.translation;
        let (r1, r2) = match self.axis {
            RotAxis::X => (
                Mat3 { m: [[ct, st, 0.0], [-st, ct, 0.0], [0.0, 0.0, 1.0]] },
                Mat3 { m: [[1.0, 0.0, 0.0], [0.0, cp, sp], [0.0, -sp, cp]] },
            ),
            RotAxis::Y => (
                Mat3 { m: [[1.0, 0.0, 0.0], [0.0, ct, st], [0.0, -st, ct]] },
                Mat3 { m: [[cp, 0.0, -sp], [0.0, 1.0, 0.0], [sp, 0.0, cp]] },
            ),
            RotAxis::Z => (
                Mat3 { m: [[ct, 0.0, -st], [0.0, 1.0, 0.0], [st, 0.0, ct]] },
                Mat3 { m: [[cp, sp, 0.0], [-sp, cp, 0.0], [0.0, 0.0, 1.0]] },
            ),
        };
        // translation first, then r2, then r1
        let m = r1 * r2;
        Affine::new(m, m * t)
    }
}

impl RotDefi {
    /// Check the angle ranges FLUKA accepts (polar in [0, 180],
    /// azimuth in [-180, 180] degrees), as pyg4ometry's `RotoTranslation`.
    pub fn validate(&self) -> Result<()> {
        if !(0.0..=180.0).contains(&self.polar) {
            return Err(Error::Invalid(format!("ROT-DEFI {}: polar must be between 0 and 180 degrees: {}", self.name, self.polar)));
        }
        if !(-180.0..=180.0).contains(&self.azimuth) {
            return Err(Error::Invalid(format!("ROT-DEFI {}: azimuth must be between -180 and 180 degrees: {}", self.name, self.azimuth)));
        }
        Ok(())
    }
}

/// `ROT-DEFI` cards for Tait-Bryan xyz angles (radians), as pyg4ometry's
/// `rotoTranslationFromTBxyz`: one card per non-zero angle, with the
/// azimuth negated (FLUKA's passive convention).
pub fn rotdefis_from_tbxyz(name: &str, tbxyz: [f64; 3]) -> Vec<RotDefi> {
    [RotAxis::X, RotAxis::Y, RotAxis::Z]
        .into_iter()
        .zip(tbxyz)
        .filter(|(_, a)| *a != 0.0)
        .map(|(axis, a)| RotDefi::new(name, axis, 0.0, -a.to_degrees(), Vec3::ZERO))
        .collect()
}

/// `ROT-DEFI` cards for a GDML-style `[rotation, translation]` pair
/// (radians, mm), as pyg4ometry's `rotoTranslationFromTra2`: the
/// rotation cards then, if non-zero, a translation card.
pub fn rotdefis_from_tra2(name: &str, rotation: [f64; 3], translation: Vec3) -> Vec<RotDefi> {
    let mut v = rotdefis_from_tbxyz(name, rotation);
    if translation != Vec3::ZERO {
        v.push(RotDefi::new(name, RotAxis::Z, 0.0, 0.0, translation));
    }
    v
}

/// The transformation of a (possibly recursive: several cards with the
/// same name) `ROT-DEFI`; the cards are applied in order.
pub fn rotdefi_affine(cards: &[RotDefi]) -> Affine {
    cards.iter().fold(Affine::IDENTITY, |acc, c| c.to_affine().compose(&acc))
}

/// A `LATTICE` cell: region `cell` is filled with the contents of the
/// prototype geometry seen through `transform` (cell → prototype).
#[derive(Clone, Debug, PartialEq)]
pub struct Lattice {
    pub cell: Region,
    pub transform: String,
    pub inverse: bool,
}

/// How compound fractions are given.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FractionType {
    Atomic,
    Mass,
    Volume,
}

/// FLUKA material.
#[derive(Clone, Debug, PartialEq)]
pub enum FlukaMaterial {
    /// Predefined FLUKA material (BLCKHOLE, VACUUM, WATER, ...).
    Builtin { name: String },
    /// `MATERIAL` card for a single element (`mass_number` selects an isotope).
    Element { name: String, z: f64, atomic_mass: Option<f64>, density: f64, mass_number: Option<f64> },
    /// `MATERIAL` + `COMPOUND` cards.
    Compound { name: String, density: f64, fractions: Vec<(String, f64)>, fraction_type: FractionType },
}

impl FlukaMaterial {
    pub fn name(&self) -> &str {
        match self {
            FlukaMaterial::Builtin { name } | FlukaMaterial::Element { name, .. } | FlukaMaterial::Compound { name, .. } => name,
        }
    }
}

/// FLUKA predefined materials: (name, Z, A, density g/cm3).
pub const BUILTIN_ELEMENTS: &[(&str, f64, f64, f64)] = &[
    ("BLCKHOLE", 0.0, 0.0, 0.0),
    ("VACUUM", 0.0, 0.0, 0.0),
    ("HYDROGEN", 1.0, 1.00794, 0.0000837),
    ("HELIUM", 2.0, 4.002602, 0.000166),
    ("BERYLLIU", 4.0, 9.012182, 1.848),
    ("CARBON", 6.0, 12.0107, 2.000),
    ("NITROGEN", 7.0, 14.0067, 0.00117),
    ("OXYGEN", 8.0, 15.9994, 0.00133),
    ("MAGNESIU", 12.0, 24.3050, 1.740),
    ("ALUMINUM", 13.0, 26.981538, 2.699),
    ("IRON", 26.0, 55.845, 7.874),
    ("COPPER", 29.0, 63.546, 8.960),
    ("SILVER", 47.0, 107.8682, 10.500),
    ("SILICON", 14.0, 28.0855, 2.329),
    ("GOLD", 79.0, 196.96655, 19.320),
    ("MERCURY", 80.0, 200.59, 13.546),
    ("LEAD", 82.0, 207.2, 11.350),
    ("TANTALUM", 73.0, 180.9479, 16.654),
    ("SODIUM", 11.0, 22.989770, 0.971),
    ("ARGON", 18.0, 39.948, 0.00166),
    ("CALCIUM", 20.0, 40.078, 1.550),
    ("TIN", 50.0, 118.710, 7.310),
    ("TUNGSTEN", 74.0, 183.84, 19.300),
    ("TITANIUM", 22.0, 47.867, 4.540),
    ("NICKEL", 28.0, 58.6934, 8.902),
];

/// FLUKA predefined compounds: (name, density, Geant4 NIST equivalent).
pub const BUILTIN_COMPOUNDS: &[(&str, f64, &str)] = &[
    ("WATER", 1.0, "G4_WATER"),
    ("POLYSTYR", 1.06, "G4_POLYSTYRENE"),
    ("PLASCINT", 1.032, "G4_PLASTIC_SC_VINYLTOLUENE"),
    ("PMMA", 1.19, "G4_PLEXIGLASS"),
    ("BONECOMP", 1.85, "G4_BONE_COMPACT_ICRU"),
    ("BONECORT", 1.85, "G4_BONE_CORTICAL_ICRP"),
    ("MUSCLESK", 1.04, "G4_MUSCLE_SKELETAL_ICRP"),
    ("MUSCLEST", 1.04, "G4_MUSCLE_STRIATED_ICRU"),
    ("ADTISSUE", 0.92, "G4_ADIPOSE_TISSUE_ICRP"),
    ("KAPTON", 1.42, "G4_KAPTON"),
    ("POLYETHY", 0.94, "G4_POLYETHYLENE"),
    ("AIR", 0.00120479, "G4_AIR"),
];

pub fn is_builtin_material(name: &str) -> bool {
    BUILTIN_ELEMENTS.iter().any(|e| e.0 == name) || BUILTIN_COMPOUNDS.iter().any(|c| c.0 == name)
}

/// A non-geometry input card kept verbatim (WHATs and SDUM as strings).
#[derive(Clone, Debug, PartialEq, Default)]
pub struct Card {
    pub keyword: String,
    pub whats: [Option<String>; 6],
    pub sdum: Option<String>,
}

impl Card {
    pub fn new(keyword: &str) -> Card {
        Card { keyword: keyword.into(), ..Default::default() }
    }
    pub fn what(&self, i: usize) -> Option<&str> {
        self.whats.get(i - 1).and_then(|w| w.as_deref())
    }
    pub fn what_f64(&self, i: usize) -> Option<f64> {
        self.what(i).and_then(parse_fortran_f64)
    }
    pub fn with(mut self, i: usize, v: impl ToString) -> Card {
        self.whats[i - 1] = Some(v.to_string());
        self
    }
    pub fn with_sdum(mut self, v: &str) -> Card {
        self.sdum = Some(v.into());
        self
    }
}

/// Parse a number, accepting Fortran `D` exponents.
pub fn parse_fortran_f64(s: &str) -> Option<f64> {
    let s = s.trim();
    s.parse::<f64>().ok().or_else(|| s.replace(['D', 'd'], "E").parse::<f64>().ok())
}

/// A named body with an optional comment.
#[derive(Clone, Debug, PartialEq)]
pub struct NamedBody {
    pub body: Body,
    pub comment: String,
}

/// Container for a FLUKA model.
#[derive(Clone, Debug, Default)]
pub struct FlukaRegistry {
    pub title: String,
    pub bodies: IndexMap<String, NamedBody>,
    pub regions: IndexMap<String, Region>,
    pub lattices: IndexMap<String, Lattice>,
    pub rotdefis: IndexMap<String, Vec<RotDefi>>,
    pub materials: IndexMap<String, FlukaMaterial>,
    /// region name → material name
    pub assignments: IndexMap<String, String>,
    /// Other cards before `GEOBEGIN` (DEFAULTS, BEAM, ...), kept for writing.
    pub pre_cards: Vec<Card>,
    /// Other cards after the geometry (physics, scoring, ...), kept for writing.
    pub cards: Vec<Card>,
}

impl FlukaRegistry {
    pub fn new() -> Self {
        let mut r = FlukaRegistry::default();
        for (n, ..) in BUILTIN_ELEMENTS {
            r.materials.insert(n.to_string(), FlukaMaterial::Builtin { name: n.to_string() });
        }
        for (n, ..) in BUILTIN_COMPOUNDS {
            r.materials.insert(n.to_string(), FlukaMaterial::Builtin { name: n.to_string() });
        }
        r
    }

    pub fn add_body(&mut self, name: &str, body: Body) -> Result<()> {
        self.add_body_commented(name, body, "")
    }

    pub fn add_body_commented(&mut self, name: &str, body: Body, comment: &str) -> Result<()> {
        if self.bodies.contains_key(name) {
            return Err(Error::Duplicate { kind: "body", name: name.into() });
        }
        self.bodies.insert(name.into(), NamedBody { body, comment: comment.into() });
        Ok(())
    }

    pub fn add_region(&mut self, region: Region) -> Result<()> {
        for b in region.bodies() {
            if !self.bodies.contains_key(&b) {
                return Err(Error::Undefined { kind: "body", name: b });
            }
        }
        if self.regions.contains_key(&region.name) || self.lattices.contains_key(&region.name) {
            return Err(Error::Duplicate { kind: "region", name: region.name });
        }
        self.regions.insert(region.name.clone(), region);
        Ok(())
    }

    pub fn add_material(&mut self, m: FlukaMaterial) {
        self.materials.insert(m.name().to_string(), m);
    }

    pub fn assign_material(&mut self, material: &str, region: &str) {
        self.assignments.insert(region.into(), material.into());
    }

    pub fn add_rotdefi(&mut self, r: RotDefi) {
        self.rotdefis.entry(r.name.clone()).or_default().push(r);
    }

    pub fn body(&self, name: &str) -> Result<&Body> {
        self.bodies.get(name).map(|b| &b.body).ok_or_else(|| Error::Undefined { kind: "body", name: name.into() })
    }

    /// The transformation named `name` (a leading `-` means inverse).
    pub fn transform(&self, name: &str) -> Result<Affine> {
        let (n, inv) = match name.strip_prefix('-') {
            Some(n) => (n, true),
            None => (name, false),
        };
        let cards = self.rotdefis.get(n).ok_or_else(|| Error::Undefined { kind: "ROT-DEFI", name: n.into() })?;
        let a = rotdefi_affine(cards);
        Ok(if inv { a.inverse() } else { a })
    }

    /// Material assigned to a region (FLUKA default when unassigned is
    /// the first material, i.e. none: we return `None`).
    pub fn material_of(&self, region: &str) -> Option<&str> {
        self.assignments.get(region).map(|s| s.as_str())
    }

    /// Point classification of a region (or lattice cell).
    pub fn region_contains(&self, region: &str, p: Vec3) -> Result<bool> {
        let r = self
            .regions
            .get(region)
            .or_else(|| self.lattices.get(region).map(|l| &l.cell))
            .ok_or_else(|| Error::Undefined { kind: "region", name: region.into() })?;
        let inside = |b: &str| self.bodies.get(b).map(|nb| nb.body.contains(p)).unwrap_or(false);
        Ok(r.contains(&inside))
    }

    /// Names of the regions (excluding lattice cells) containing `p`.
    pub fn regions_at(&self, p: Vec3) -> Vec<&str> {
        self.regions
            .keys()
            .filter(|r| self.region_contains(r, p).unwrap_or(false))
            .map(|s| s.as_str())
            .collect()
    }

    /// Rename bodies with a function (used when merging registries).
    pub fn rename_bodies(&mut self, f: &dyn Fn(&str) -> String) {
        let bodies = std::mem::take(&mut self.bodies);
        self.bodies = bodies.into_iter().map(|(k, v)| (f(&k), v)).collect();
        for r in self.regions.values_mut() {
            r.zones.iter_mut().for_each(|z| z.rename_bodies(f));
        }
        for l in self.lattices.values_mut() {
            l.cell.zones.iter_mut().for_each(|z| z.rename_bodies(f));
        }
    }
}

/// Unit vectors.
pub(crate) const EX: Vec3 = v3(1.0, 0.0, 0.0);
pub(crate) const EY: Vec3 = v3(0.0, 1.0, 0.0);
pub(crate) const EZ: Vec3 = v3(0.0, 0.0, 1.0);

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rotdefi_matches_pyg4ometry() {
        // polar 0, azimuth 90 about z: x -> -y? (matrix [[cp, sp],[-sp, cp]])
        let r = RotDefi::new("r", RotAxis::Z, 0.0, 90.0, Vec3::ZERO);
        let a = r.to_affine();
        let p = a.apply(v3(1.0, 0.0, 0.0));
        assert!((p - v3(0.0, -1.0, 0.0)).length() < 1e-12);
        // translation applied before rotation
        let r = RotDefi::new("r", RotAxis::Z, 0.0, 90.0, v3(10.0, 0.0, 0.0));
        let p = r.to_affine().apply(Vec3::ZERO);
        assert!((p - v3(0.0, -10.0, 0.0)).length() < 1e-12);
    }
}
