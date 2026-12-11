//! Logical, physical, assembly, replica, division and parameterised
//! volumes (pyg4ometry `geant4.LogicalVolume`, `PhysicalVolume`, ...).

use crate::define::{Placement, VecRef};
use crate::expr::Expr;

/// `<auxiliary auxtype auxvalue auxunit>` (may be nested).
#[derive(Clone, Debug, PartialEq)]
pub struct Auxiliary {
    pub auxtype: String,
    pub auxvalue: String,
    pub auxunit: Option<String>,
    pub children: Vec<Auxiliary>,
}

impl Auxiliary {
    pub fn new(auxtype: &str, auxvalue: &str) -> Self {
        Auxiliary { auxtype: auxtype.into(), auxvalue: auxvalue.into(), auxunit: None, children: vec![] }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct LogicalVolume {
    pub name: String,
    pub solid: String,
    pub material: String,
    pub daughters: Vec<PhysicalVolume>,
    pub auxiliary: Vec<Auxiliary>,
}

impl LogicalVolume {
    pub fn new(name: &str, solid: &str, material: &str) -> Self {
        LogicalVolume {
            name: name.into(),
            solid: solid.into(),
            material: material.into(),
            daughters: Vec::new(),
            auxiliary: Vec::new(),
        }
    }
    pub fn add_daughter(&mut self, pv: PhysicalVolume) {
        self.daughters.push(pv);
    }
}

/// A group of placements that is itself placed (G4AssemblyVolume).
#[derive(Clone, Debug, PartialEq)]
pub struct AssemblyVolume {
    pub name: String,
    pub daughters: Vec<PhysicalVolume>,
}

impl AssemblyVolume {
    pub fn new(name: &str) -> Self {
        AssemblyVolume { name: name.into(), daughters: Vec::new() }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Axis {
    X,
    Y,
    Z,
    Rho,
    Phi,
}

impl Axis {
    /// `kXAxis` etc. as used by `<divisionvol>`.
    pub fn division_name(&self) -> &'static str {
        match self {
            Axis::X => "kXAxis",
            Axis::Y => "kYAxis",
            Axis::Z => "kZAxis",
            Axis::Rho => "kRho",
            Axis::Phi => "kPhi",
        }
    }
    /// `x`, `rho` etc. as used in `<direction>`.
    pub fn direction_name(&self) -> &'static str {
        match self {
            Axis::X => "x",
            Axis::Y => "y",
            Axis::Z => "z",
            Axis::Rho => "rho",
            Axis::Phi => "phi",
        }
    }
    pub fn from_name(s: &str) -> Option<Axis> {
        Some(match s {
            "kXAxis" | "x" | "X" => Axis::X,
            "kYAxis" | "y" | "Y" => Axis::Y,
            "kZAxis" | "z" | "Z" => Axis::Z,
            "kRho" | "rho" => Axis::Rho,
            "kPhi" | "phi" => Axis::Phi,
            _ => return None,
        })
    }
    pub fn is_angular(&self) -> bool {
        matches!(self, Axis::Phi)
    }
}

/// Solid dimensions of one copy of a parameterised volume, kept as the
/// GDML element (e.g. `box_dimensions`) with its attributes.
#[derive(Clone, Debug, PartialEq)]
pub struct ParamDims {
    pub tag: String,
    pub attrs: Vec<(String, String)>,
    /// Child elements (e.g. `zplane` for polycone dimensions).
    pub children: Vec<(String, Vec<(String, String)>)>,
}

impl ParamDims {
    /// Dimensions element `tag` (e.g. `box_dimensions`) with attributes.
    pub fn new(tag: &str, attrs: &[(&str, &str)]) -> Self {
        ParamDims { tag: tag.into(), attrs: attrs.iter().map(|(k, v)| (k.to_string(), v.to_string())).collect(), children: Vec::new() }
    }
    pub fn get(&self, k: &str) -> Option<&str> {
        self.attrs.iter().find(|a| a.0 == k).map(|a| a.1.as_str())
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Parameter {
    pub number: usize,
    pub position: Option<VecRef>,
    pub rotation: Option<VecRef>,
    pub dims: Option<ParamDims>,
}

#[derive(Clone, Debug, PartialEq)]
pub enum PvKind {
    /// Ordinary placement (`<physvol>`).
    Placement { placement: Placement, copy_number: i64 },
    /// `<replicavol>`
    Replica { number: Expr, axis: Axis, width: Expr, offset: Expr, unit: String },
    /// `<divisionvol>`; `number` or `width` may be zero.
    Division { axis: Axis, number: Expr, width: Expr, offset: Expr, unit: String },
    /// `<paramvol>`
    Parameterised { ncopies: usize, params: Vec<Parameter> },
}

/// A daughter of a logical volume or assembly.
#[derive(Clone, Debug, PartialEq)]
pub struct PhysicalVolume {
    pub name: String,
    /// Logical volume or assembly placed.
    pub volume: String,
    pub kind: PvKind,
}

impl PhysicalVolume {
    /// Plain placement.
    pub fn new(name: &str, volume: &str, placement: Placement) -> Self {
        PhysicalVolume { name: name.into(), volume: volume.into(), kind: PvKind::Placement { placement, copy_number: 0 } }
    }
    pub fn with_copy_number(mut self, n: i64) -> Self {
        if let PvKind::Placement { copy_number, .. } = &mut self.kind {
            *copy_number = n;
        }
        self
    }
    pub fn replica(
        name: &str,
        volume: &str,
        axis: Axis,
        number: impl Into<Expr>,
        width: impl Into<Expr>,
        offset: impl Into<Expr>,
        unit: &str,
    ) -> Self {
        PhysicalVolume {
            name: name.into(),
            volume: volume.into(),
            kind: PvKind::Replica { number: number.into(), axis, width: width.into(), offset: offset.into(), unit: unit.into() },
        }
    }
    pub fn division(
        name: &str,
        volume: &str,
        axis: Axis,
        number: impl Into<Expr>,
        width: impl Into<Expr>,
        offset: impl Into<Expr>,
        unit: &str,
    ) -> Self {
        PhysicalVolume {
            name: name.into(),
            volume: volume.into(),
            kind: PvKind::Division { axis, number: number.into(), width: width.into(), offset: offset.into(), unit: unit.into() },
        }
    }
    pub fn placement(&self) -> Option<&Placement> {
        match &self.kind {
            PvKind::Placement { placement, .. } => Some(placement),
            _ => None,
        }
    }
    pub fn copy_number(&self) -> i64 {
        match &self.kind {
            PvKind::Placement { copy_number, .. } => *copy_number,
            _ => 0,
        }
    }
    pub fn exprs_mut(&mut self) -> Vec<&mut Expr> {
        match &mut self.kind {
            PvKind::Placement { .. } | PvKind::Parameterised { .. } => vec![],
            PvKind::Replica { number, width, offset, .. } | PvKind::Division { number, width, offset, .. } => {
                vec![number, width, offset]
            }
        }
    }
    pub fn vec_refs_mut(&mut self) -> Vec<&mut VecRef> {
        match &mut self.kind {
            PvKind::Placement { placement, .. } => placement.refs_mut().collect(),
            PvKind::Parameterised { params, .. } => {
                params.iter_mut().flat_map(|p| p.position.iter_mut().chain(p.rotation.iter_mut())).collect()
            }
            _ => vec![],
        }
    }
}
