//! # rsg4ometry
//!
//! A pure-Rust toolkit for Geant4 geometry and GDML, modelled on the
//! Python package [pyg4ometry](https://github.com/g4edge/pyg4ometry).
//!
//! * [`Registry`]: complete geometry description (defines, materials,
//!   solids, logical/physical/assembly/replica/division/parameterised
//!   volumes, optical surfaces), with symbolic expressions.
//! * [`gdml`]: GDML reader and writer.
//! * [`mesh`]: polygon meshes of every Geant4 solid, constructive solid
//!   geometry (booleans), volumes and areas, STL/OBJ/VTK/PLY export and STL import.
//! * [`analysis`]: placement flattening, overlap checking, extents and
//!   masses.
//! * [`fluka`], [`mcnp`]: FLUKA and MCNP input readers/writers and
//!   conversion to and from Geant4.
//! * [`step`]: STEP (AP203/214/242) B-rep import as tessellated solids, and
//!   faceted export.
//! * [`root`]: ROOT `TGeoManager` import.
//!
//! ```no_run
//! use rsg4ometry::{gdml, analysis};
//! let reg = gdml::read_file("geometry.gdml").unwrap();
//! let world = reg.world_volume().unwrap();
//! for o in analysis::check_overlaps(&reg, world, true, &Default::default()).unwrap() {
//!     println!("{o}");
//! }
//! gdml::write_file(&reg, "out.gdml").unwrap();
//! ```

#![allow(clippy::large_enum_variant)]

pub mod analysis;
pub mod cli;
pub mod compare;
pub mod convert;
pub mod edit;
pub mod define;
pub mod error;
pub mod expr;
pub mod features;
pub mod fluka;
pub mod fluka_data;
pub mod mcnp;
pub mod root;
pub mod step;
pub mod gdml;
pub mod material;
pub mod math;
pub mod mesh;
pub mod nist;
pub mod polygon2d;
pub mod quadric;
pub mod registry;
pub mod solid;
pub mod surface;
pub mod transformation;
pub mod units;
pub mod visualisation;
pub mod volume;

/// The version of this crate, as in its `Cargo.toml` (e.g. `"0.1.2"`).
pub const VERSION: &str = env!("CARGO_PKG_VERSION");

pub use define::{Define, Placement, VecRef, Vector};
pub use error::{Error, Result};
pub use expr::Expr;
pub use material::{Component, ComponentKind, Element, ElementKind, Isotope, Material, MaterialKind, Quantity};
pub use math::{Aabb, Affine, Mat3, Vec3};
pub use registry::{Registry, VolumeRef};
pub use solid::{BoolOp, Facet, MultiUnionNode, ParamValue, RZPoint, Solid, SolidKind, TwoVector, XtruSection, ZPlane};
pub use surface::{BorderSurface, OpticalSurface, SkinSurface};
pub use volume::{AssemblyVolume, Auxiliary, Axis, LogicalVolume, Parameter, ParamDims, PhysicalVolume, PvKind};
