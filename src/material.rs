//! Isotopes, elements and materials (pyg4ometry `geant4._Material`).

use crate::expr::Expr;

/// A value with a unit string, e.g. density `1.0 g/cm3`.
#[derive(Clone, Debug, PartialEq)]
pub struct Quantity {
    pub value: Expr,
    pub unit: String,
}

impl Quantity {
    pub fn new(value: impl Into<Expr>, unit: &str) -> Self {
        Quantity { value: value.into(), unit: unit.to_string() }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Isotope {
    pub name: String,
    pub z: Expr,
    pub n: Expr,
    /// Molar mass, unit usually `g/mole`.
    pub a: Quantity,
    pub state: Option<String>,
}

impl Isotope {
    pub fn new(name: &str, z: i32, n: i32, a: f64) -> Self {
        Isotope { name: name.into(), z: z.into(), n: n.into(), a: Quantity::new(a, "g/mole"), state: None }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub enum ElementKind {
    /// Element defined by Z and molar mass.
    Simple { z: Expr, a: Quantity },
    /// Element defined by isotope abundances (isotope name, fraction).
    Isotopes(Vec<(String, Expr)>),
}

#[derive(Clone, Debug, PartialEq)]
pub struct Element {
    pub name: String,
    pub formula: String,
    pub kind: ElementKind,
}

impl Element {
    pub fn simple(name: &str, formula: &str, z: i32, a: f64) -> Self {
        Element {
            name: name.into(),
            formula: formula.into(),
            kind: ElementKind::Simple { z: z.into(), a: Quantity::new(a, "g/mole") },
        }
    }
    pub fn from_isotopes(name: &str, formula: &str, isotopes: Vec<(String, Expr)>) -> Self {
        Element { name: name.into(), formula: formula.into(), kind: ElementKind::Isotopes(isotopes) }
    }
}

/// How a mixture component is specified.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ComponentKind {
    /// `<fraction n="..." ref="..."/>`: mass fraction.
    MassFraction,
    /// `<composite n="..." ref="..."/>`: number of atoms.
    NAtoms,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Component {
    /// Name of the element or material.
    pub reference: String,
    pub amount: Expr,
    pub kind: ComponentKind,
}

#[derive(Clone, Debug, PartialEq)]
pub enum MaterialKind {
    /// Predefined NIST material (`G4_...`), not written to GDML.
    Nist,
    /// Material made of a single element.
    SingleElement { z: Expr, a: Quantity },
    /// Mixture of elements/materials.
    Mixture(Vec<Component>),
}

#[derive(Clone, Debug, PartialEq)]
pub struct Material {
    pub name: String,
    pub kind: MaterialKind,
    pub density: Option<Quantity>,
    pub state: Option<String>,
    pub temperature: Option<Quantity>,
    pub pressure: Option<Quantity>,
    pub mee: Option<Quantity>,
    /// Material properties: (property name, define reference).
    pub properties: Vec<(String, String)>,
}

impl Material {
    fn base(name: &str, kind: MaterialKind, density: Option<Quantity>) -> Self {
        Material {
            name: name.into(),
            kind,
            density,
            state: None,
            temperature: None,
            pressure: None,
            mee: None,
            properties: Vec::new(),
        }
    }
    /// Predefined NIST material, e.g. `G4_AIR`.
    pub fn nist(name: &str) -> Self {
        Self::base(name, MaterialKind::Nist, None)
    }
    pub fn single_element(name: &str, z: f64, a: f64, density_g_cm3: f64) -> Self {
        Self::base(
            name,
            MaterialKind::SingleElement { z: z.into(), a: Quantity::new(a, "g/mole") },
            Some(Quantity::new(density_g_cm3, "g/cm3")),
        )
    }
    /// Mixture by mass fractions.
    pub fn mass_fractions(name: &str, density_g_cm3: f64, comps: &[(&str, f64)]) -> Self {
        Self::mixture(name, density_g_cm3, comps, ComponentKind::MassFraction)
    }
    /// Compound by number of atoms.
    pub fn n_atoms(name: &str, density_g_cm3: f64, comps: &[(&str, f64)]) -> Self {
        Self::mixture(name, density_g_cm3, comps, ComponentKind::NAtoms)
    }
    fn mixture(name: &str, density: f64, comps: &[(&str, f64)], kind: ComponentKind) -> Self {
        let c = comps
            .iter()
            .map(|(r, n)| Component { reference: r.to_string(), amount: (*n).into(), kind })
            .collect();
        Self::base(name, MaterialKind::Mixture(c), Some(Quantity::new(density, "g/cm3")))
    }
    pub fn add_property(&mut self, name: &str, define_ref: &str) {
        self.properties.push((name.into(), define_ref.into()));
    }
    pub fn is_nist(&self) -> bool {
        matches!(self.kind, MaterialKind::Nist)
    }
}
