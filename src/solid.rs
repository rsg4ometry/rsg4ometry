//! Geant4 solids (pyg4ometry `geant4.solid`).
//!
//! All parameters are stored as symbolic [`Expr`]essions, in the same
//! convention as GDML (e.g. `Box` takes *full* lengths, `Tubs::z` is the
//! full length). Lengths are multiplied by `lunit` and angles by `aunit`.

use crate::define::{Placement, VecRef};
use crate::expr::Expr;

macro_rules! solid_kinds {
    (
        simple { $( $V:ident = $tag:literal { $( $f:ident = $attr:literal : $def:literal ),* $(,)? } ),* $(,)? }
        complex { $($rest:tt)* }
    ) => {
        /// The shape-specific part of a solid.
        #[derive(Clone, Debug, PartialEq)]
        pub enum SolidKind {
            $( $V { $( $f: Expr ),* }, )*
            $($rest)*
        }

        impl SolidKind {
            /// GDML tag and (attribute, expression) list for primitive solids
            /// whose parameters are all plain attributes.
            pub fn simple_gdml(&self) -> Option<(&'static str, Vec<(&'static str, &Expr)>)> {
                match self {
                    $( SolidKind::$V { $($f),* } => Some(($tag, vec![ $( ($attr, $f) ),* ])), )*
                    _ => None,
                }
            }
            fn simple_exprs_mut(&mut self) -> Vec<&mut Expr> {
                match self {
                    $( SolidKind::$V { $($f),* } => vec![$($f),*], )*
                    _ => vec![],
                }
            }
            /// Build a primitive from GDML attributes.
            pub fn simple_from_gdml(tag: &str, get: &dyn Fn(&str) -> Option<String>) -> Option<SolidKind> {
                match tag {
                    $( $tag => Some(SolidKind::$V {
                        $( $f: Expr(get($attr).unwrap_or_else(|| $def.to_string())) ),*
                    }), )*
                    _ => None,
                }
            }
            /// GDML tag names of all primitive solids.
            pub const SIMPLE_TAGS: &'static [&'static str] = &[ $( $tag ),* ];
        }
    };
}

solid_kinds! {
    simple {
        Box = "box" { x = "x": "0", y = "y": "0", z = "z": "0" },
        Tubs = "tube" { rmin = "rmin": "0", rmax = "rmax": "0", z = "z": "0", startphi = "startphi": "0", deltaphi = "deltaphi": "2*pi" },
        CutTubs = "cutTube" {
            rmin = "rmin": "0", rmax = "rmax": "0", z = "z": "0", startphi = "startphi": "0", deltaphi = "deltaphi": "2*pi",
            low_x = "lowX": "0", low_y = "lowY": "0", low_z = "lowZ": "-1",
            high_x = "highX": "0", high_y = "highY": "0", high_z = "highZ": "1"
        },
        Cons = "cone" {
            rmin1 = "rmin1": "0", rmax1 = "rmax1": "0", rmin2 = "rmin2": "0", rmax2 = "rmax2": "0",
            z = "z": "0", startphi = "startphi": "0", deltaphi = "deltaphi": "2*pi"
        },
        Para = "para" { x = "x": "0", y = "y": "0", z = "z": "0", alpha = "alpha": "0", theta = "theta": "0", phi = "phi": "0" },
        Trd = "trd" { x1 = "x1": "0", x2 = "x2": "0", y1 = "y1": "0", y2 = "y2": "0", z = "z": "0" },
        Trap = "trap" {
            z = "z": "0", theta = "theta": "0", phi = "phi": "0",
            y1 = "y1": "0", x1 = "x1": "0", x2 = "x2": "0", alpha1 = "alpha1": "0",
            y2 = "y2": "0", x3 = "x3": "0", x4 = "x4": "0", alpha2 = "alpha2": "0"
        },
        Sphere = "sphere" {
            rmin = "rmin": "0", rmax = "rmax": "0", startphi = "startphi": "0", deltaphi = "deltaphi": "2*pi",
            starttheta = "starttheta": "0", deltatheta = "deltatheta": "pi"
        },
        Orb = "orb" { r = "r": "0" },
        Torus = "torus" { rmin = "rmin": "0", rmax = "rmax": "0", rtor = "rtor": "0", startphi = "startphi": "0", deltaphi = "deltaphi": "2*pi" },
        EllipticalTube = "eltube" { dx = "dx": "0", dy = "dy": "0", dz = "dz": "0" },
        Ellipsoid = "ellipsoid" { ax = "ax": "0", by = "by": "0", cz = "cz": "0", zcut1 = "zcut1": "0", zcut2 = "zcut2": "0" },
        EllipticalCone = "elcone" { dx = "dx": "0", dy = "dy": "0", zmax = "zmax": "0", zcut = "zcut": "0" },
        Paraboloid = "paraboloid" { rlo = "rlo": "0", rhi = "rhi": "0", dz = "dz": "0" },
        Hype = "hype" { rmin = "rmin": "0", rmax = "rmax": "0", inst = "inst": "0", outst = "outst": "0", z = "z": "0" },
        TwistedBox = "twistedbox" { twist = "PhiTwist": "0", x = "x": "0", y = "y": "0", z = "z": "0" },
        TwistedTrd = "twistedtrd" { twist = "PhiTwist": "0", x1 = "x1": "0", x2 = "x2": "0", y1 = "y1": "0", y2 = "y2": "0", z = "z": "0" },
        TwistedTrap = "twistedtrap" {
            twist = "PhiTwist": "0", z = "z": "0", theta = "Theta": "0", phi = "Phi": "0",
            y1 = "y1": "0", x1 = "x1": "0", x2 = "x2": "0", y2 = "y2": "0", x3 = "x3": "0", x4 = "x4": "0", alpha = "Alph": "0"
        },
        TwistedTubs = "twistedtubs" {
            twist = "twistedangle": "0", endinnerrad = "endinnerrad": "0", endouterrad = "endouterrad": "0",
            zlen = "zlen": "0", phi = "phi": "0"
        },
        GenericTrap = "arb8" {
            v1x = "v1x": "0", v1y = "v1y": "0", v2x = "v2x": "0", v2y = "v2y": "0",
            v3x = "v3x": "0", v3y = "v3y": "0", v4x = "v4x": "0", v4y = "v4y": "0",
            v5x = "v5x": "0", v5y = "v5y": "0", v6x = "v6x": "0", v6y = "v6y": "0",
            v7x = "v7x": "0", v7y = "v7y": "0", v8x = "v8x": "0", v8y = "v8y": "0",
            dz = "dz": "0"
        },
    }
    complex {
        /// `<polycone>`: z-planes with inner and outer radius.
        Polycone { startphi: Expr, deltaphi: Expr, zplanes: Vec<ZPlane> },
        /// `<genericPolycone>`: arbitrary (r,z) contour.
        GenericPolycone { startphi: Expr, deltaphi: Expr, rz: Vec<RZPoint> },
        /// `<polyhedra>`: radii are distances to the flat sides.
        Polyhedra { startphi: Expr, deltaphi: Expr, numsides: Expr, zplanes: Vec<ZPlane> },
        /// `<genericPolyhedra>`
        GenericPolyhedra { startphi: Expr, deltaphi: Expr, numsides: Expr, rz: Vec<RZPoint> },
        /// `<tet>`: four position define references.
        Tet { vertices: [String; 4] },
        /// `<xtru>`: polygon extruded through sections.
        ExtrudedSolid { polygon: Vec<[Expr; 2]>, sections: Vec<XtruSection> },
        /// `<tessellated>`: facets referring to position defines.
        Tessellated { facets: Vec<Facet> },
        /// `<union>`, `<subtraction>`, `<intersection>`.
        Boolean { op: BoolOp, first: String, second: String, placement: Placement, first_placement: Placement },
        /// `<multiUnion>`
        MultiUnion { nodes: Vec<MultiUnionNode> },
        /// `<scaledSolid>`
        Scaled { solid: String, scale: VecRef },
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct ZPlane {
    pub rmin: Expr,
    pub rmax: Expr,
    pub z: Expr,
}

impl ZPlane {
    pub fn new(rmin: impl Into<Expr>, rmax: impl Into<Expr>, z: impl Into<Expr>) -> Self {
        ZPlane { rmin: rmin.into(), rmax: rmax.into(), z: z.into() }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct RZPoint {
    pub r: Expr,
    pub z: Expr,
}

#[derive(Clone, Debug, PartialEq)]
pub struct XtruSection {
    pub z_order: i32,
    pub z: Expr,
    pub x_offset: Expr,
    pub y_offset: Expr,
    pub scale: Expr,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Facet {
    /// Position define references (3 or 4).
    pub vertices: Vec<String>,
    /// `RELATIVE` facets give vertices 2.. relative to vertex 1.
    pub relative: bool,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BoolOp {
    Union,
    Subtraction,
    Intersection,
}

impl BoolOp {
    pub fn tag(&self) -> &'static str {
        match self {
            BoolOp::Union => "union",
            BoolOp::Subtraction => "subtraction",
            BoolOp::Intersection => "intersection",
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct MultiUnionNode {
    pub name: String,
    pub solid: String,
    pub placement: Placement,
}

/// A named solid.
#[derive(Clone, Debug, PartialEq)]
pub struct Solid {
    pub name: String,
    pub kind: SolidKind,
    pub lunit: String,
    pub aunit: String,
    /// Mesh resolution in phi (pyg4ometry `nslice`), default 16.
    pub nslice: Option<usize>,
    /// Mesh resolution in theta/z (pyg4ometry `nstack`), default 16.
    pub nstack: Option<usize>,
}

fn e(v: impl Into<Expr>) -> Expr {
    v.into()
}

impl Solid {
    pub fn new(name: &str, kind: SolidKind) -> Self {
        Solid { name: name.into(), kind, lunit: "mm".into(), aunit: "rad".into(), nslice: None, nstack: None }
    }
    pub fn with_units(mut self, lunit: &str, aunit: &str) -> Self {
        self.lunit = lunit.into();
        self.aunit = aunit.into();
        self
    }
    pub fn with_mesh_resolution(mut self, nslice: usize, nstack: usize) -> Self {
        self.nslice = Some(nslice);
        self.nstack = Some(nstack);
        self
    }

    /// Box with *full* lengths.
    pub fn box_(name: &str, x: impl Into<Expr>, y: impl Into<Expr>, z: impl Into<Expr>) -> Self {
        Self::new(name, SolidKind::Box { x: e(x), y: e(y), z: e(z) })
    }
    /// Tube segment, `z` is the full length.
    pub fn tubs(
        name: &str,
        rmin: impl Into<Expr>,
        rmax: impl Into<Expr>,
        z: impl Into<Expr>,
        startphi: impl Into<Expr>,
        deltaphi: impl Into<Expr>,
    ) -> Self {
        Self::new(
            name,
            SolidKind::Tubs { rmin: e(rmin), rmax: e(rmax), z: e(z), startphi: e(startphi), deltaphi: e(deltaphi) },
        )
    }
    #[allow(clippy::too_many_arguments)]
    pub fn cons(
        name: &str,
        rmin1: impl Into<Expr>,
        rmax1: impl Into<Expr>,
        rmin2: impl Into<Expr>,
        rmax2: impl Into<Expr>,
        z: impl Into<Expr>,
        startphi: impl Into<Expr>,
        deltaphi: impl Into<Expr>,
    ) -> Self {
        Self::new(
            name,
            SolidKind::Cons {
                rmin1: e(rmin1),
                rmax1: e(rmax1),
                rmin2: e(rmin2),
                rmax2: e(rmax2),
                z: e(z),
                startphi: e(startphi),
                deltaphi: e(deltaphi),
            },
        )
    }
    pub fn sphere(
        name: &str,
        rmin: impl Into<Expr>,
        rmax: impl Into<Expr>,
        startphi: impl Into<Expr>,
        deltaphi: impl Into<Expr>,
        starttheta: impl Into<Expr>,
        deltatheta: impl Into<Expr>,
    ) -> Self {
        Self::new(
            name,
            SolidKind::Sphere {
                rmin: e(rmin),
                rmax: e(rmax),
                startphi: e(startphi),
                deltaphi: e(deltaphi),
                starttheta: e(starttheta),
                deltatheta: e(deltatheta),
            },
        )
    }
    pub fn orb(name: &str, r: impl Into<Expr>) -> Self {
        Self::new(name, SolidKind::Orb { r: e(r) })
    }
    pub fn torus(
        name: &str,
        rmin: impl Into<Expr>,
        rmax: impl Into<Expr>,
        rtor: impl Into<Expr>,
        startphi: impl Into<Expr>,
        deltaphi: impl Into<Expr>,
    ) -> Self {
        Self::new(
            name,
            SolidKind::Torus { rmin: e(rmin), rmax: e(rmax), rtor: e(rtor), startphi: e(startphi), deltaphi: e(deltaphi) },
        )
    }
    pub fn trd(
        name: &str,
        x1: impl Into<Expr>,
        x2: impl Into<Expr>,
        y1: impl Into<Expr>,
        y2: impl Into<Expr>,
        z: impl Into<Expr>,
    ) -> Self {
        Self::new(name, SolidKind::Trd { x1: e(x1), x2: e(x2), y1: e(y1), y2: e(y2), z: e(z) })
    }
    pub fn polycone(name: &str, startphi: impl Into<Expr>, deltaphi: impl Into<Expr>, zplanes: Vec<ZPlane>) -> Self {
        Self::new(name, SolidKind::Polycone { startphi: e(startphi), deltaphi: e(deltaphi), zplanes })
    }
    pub fn polyhedra(
        name: &str,
        startphi: impl Into<Expr>,
        deltaphi: impl Into<Expr>,
        numsides: impl Into<Expr>,
        zplanes: Vec<ZPlane>,
    ) -> Self {
        Self::new(
            name,
            SolidKind::Polyhedra { startphi: e(startphi), deltaphi: e(deltaphi), numsides: e(numsides), zplanes },
        )
    }
    /// Extruded solid; `polygon` in (x,y), sections as (z, x0, y0, scale).
    pub fn extruded(name: &str, polygon: &[[f64; 2]], sections: &[(f64, f64, f64, f64)]) -> Self {
        Self::new(
            name,
            SolidKind::ExtrudedSolid {
                polygon: polygon.iter().map(|p| [e(p[0]), e(p[1])]).collect(),
                sections: sections
                    .iter()
                    .enumerate()
                    .map(|(i, s)| XtruSection {
                        z_order: i as i32,
                        z: e(s.0),
                        x_offset: e(s.1),
                        y_offset: e(s.2),
                        scale: e(s.3),
                    })
                    .collect(),
            },
        )
    }
    fn boolean(name: &str, op: BoolOp, first: &str, second: &str, placement: Placement) -> Self {
        Self::new(
            name,
            SolidKind::Boolean {
                op,
                first: first.into(),
                second: second.into(),
                placement,
                first_placement: Placement::default(),
            },
        )
    }
    pub fn union(name: &str, first: &str, second: &str, placement: Placement) -> Self {
        Self::boolean(name, BoolOp::Union, first, second, placement)
    }
    pub fn subtraction(name: &str, first: &str, second: &str, placement: Placement) -> Self {
        Self::boolean(name, BoolOp::Subtraction, first, second, placement)
    }
    pub fn intersection(name: &str, first: &str, second: &str, placement: Placement) -> Self {
        Self::boolean(name, BoolOp::Intersection, first, second, placement)
    }
    pub fn scaled(name: &str, solid: &str, sx: impl Into<Expr>, sy: impl Into<Expr>, sz: impl Into<Expr>) -> Self {
        Self::new(name, SolidKind::Scaled { solid: solid.into(), scale: VecRef::inline(sx, sy, sz, "") })
    }

    /// Human readable type name (pyg4ometry class name).
    pub fn type_name(&self) -> &'static str {
        match &self.kind {
            SolidKind::Box { .. } => "Box",
            SolidKind::Tubs { .. } => "Tubs",
            SolidKind::CutTubs { .. } => "CutTubs",
            SolidKind::Cons { .. } => "Cons",
            SolidKind::Para { .. } => "Para",
            SolidKind::Trd { .. } => "Trd",
            SolidKind::Trap { .. } => "Trap",
            SolidKind::Sphere { .. } => "Sphere",
            SolidKind::Orb { .. } => "Orb",
            SolidKind::Torus { .. } => "Torus",
            SolidKind::EllipticalTube { .. } => "EllipticalTube",
            SolidKind::Ellipsoid { .. } => "Ellipsoid",
            SolidKind::EllipticalCone { .. } => "EllipticalCone",
            SolidKind::Paraboloid { .. } => "Paraboloid",
            SolidKind::Hype { .. } => "Hype",
            SolidKind::TwistedBox { .. } => "TwistedBox",
            SolidKind::TwistedTrd { .. } => "TwistedTrd",
            SolidKind::TwistedTrap { .. } => "TwistedTrap",
            SolidKind::TwistedTubs { .. } => "TwistedTubs",
            SolidKind::GenericTrap { .. } => "GenericTrap",
            SolidKind::Polycone { .. } => "Polycone",
            SolidKind::GenericPolycone { .. } => "GenericPolycone",
            SolidKind::Polyhedra { .. } => "Polyhedra",
            SolidKind::GenericPolyhedra { .. } => "GenericPolyhedra",
            SolidKind::Tet { .. } => "Tet",
            SolidKind::ExtrudedSolid { .. } => "ExtrudedSolid",
            SolidKind::Tessellated { .. } => "TessellatedSolid",
            SolidKind::Boolean { op: BoolOp::Union, .. } => "Union",
            SolidKind::Boolean { op: BoolOp::Subtraction, .. } => "Subtraction",
            SolidKind::Boolean { op: BoolOp::Intersection, .. } => "Intersection",
            SolidKind::MultiUnion { .. } => "MultiUnion",
            SolidKind::Scaled { .. } => "ScaledSolid",
        }
    }

    /// Names of the solids this solid depends on.
    pub fn solid_refs(&self) -> Vec<&str> {
        match &self.kind {
            SolidKind::Boolean { first, second, .. } => vec![first, second],
            SolidKind::MultiUnion { nodes } => nodes.iter().map(|n| n.solid.as_str()).collect(),
            SolidKind::Scaled { solid, .. } => vec![solid],
            _ => vec![],
        }
    }

    /// Mutable access to names of referenced solids.
    pub fn solid_refs_mut(&mut self) -> Vec<&mut String> {
        match &mut self.kind {
            SolidKind::Boolean { first, second, .. } => vec![first, second],
            SolidKind::MultiUnion { nodes } => nodes.iter_mut().map(|n| &mut n.solid).collect(),
            SolidKind::Scaled { solid, .. } => vec![solid],
            _ => vec![],
        }
    }

    /// Mutable access to every placement-like vector reference.
    pub fn vec_refs_mut(&mut self) -> Vec<&mut VecRef> {
        match &mut self.kind {
            SolidKind::Boolean { placement, first_placement, .. } => {
                placement.refs_mut().chain(first_placement.refs_mut()).collect()
            }
            SolidKind::MultiUnion { nodes } => nodes.iter_mut().flat_map(|n| n.placement.refs_mut()).collect(),
            SolidKind::Scaled { scale, .. } => vec![scale],
            _ => vec![],
        }
    }

    /// Mutable access to position-define names used as vertices.
    pub fn vertex_refs_mut(&mut self) -> Vec<&mut String> {
        match &mut self.kind {
            SolidKind::Tet { vertices } => vertices.iter_mut().collect(),
            SolidKind::Tessellated { facets } => facets.iter_mut().flat_map(|f| f.vertices.iter_mut()).collect(),
            _ => vec![],
        }
    }

    /// Mutable access to every scalar expression of the solid (excluding
    /// those inside inline placement vectors; see [`Solid::vec_refs_mut`]).
    pub fn exprs_mut(&mut self) -> Vec<&mut Expr> {
        let mut v: Vec<&mut Expr> = Vec::new();
        match &mut self.kind {
            SolidKind::Polycone { startphi, deltaphi, zplanes } => {
                v.push(startphi);
                v.push(deltaphi);
                for z in zplanes {
                    v.extend([&mut z.rmin, &mut z.rmax, &mut z.z]);
                }
            }
            SolidKind::Polyhedra { startphi, deltaphi, numsides, zplanes } => {
                v.extend([startphi, deltaphi, numsides]);
                for z in zplanes {
                    v.extend([&mut z.rmin, &mut z.rmax, &mut z.z]);
                }
            }
            SolidKind::GenericPolycone { startphi, deltaphi, rz } => {
                v.extend([startphi, deltaphi]);
                for p in rz {
                    v.extend([&mut p.r, &mut p.z]);
                }
            }
            SolidKind::GenericPolyhedra { startphi, deltaphi, numsides, rz } => {
                v.extend([startphi, deltaphi, numsides]);
                for p in rz {
                    v.extend([&mut p.r, &mut p.z]);
                }
            }
            SolidKind::ExtrudedSolid { polygon, sections } => {
                for p in polygon {
                    let [a, b] = p;
                    v.extend([a, b]);
                }
                for s in sections {
                    v.extend([&mut s.z, &mut s.x_offset, &mut s.y_offset, &mut s.scale]);
                }
            }
            other => return other.simple_exprs_mut(),
        }
        v
    }
}
