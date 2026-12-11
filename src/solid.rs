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

/// A 2D vector (pyg4ometry `geant4.solid.TwoVector`), e.g. a polygon
/// vertex. Adding or subtracting a scalar applies it to both components.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct TwoVector {
    pub x: f64,
    pub y: f64,
}

impl TwoVector {
    pub fn new(x: f64, y: f64) -> Self {
        TwoVector { x, y }
    }
}

impl std::fmt::Display for TwoVector {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "[{}, {}]", self.x, self.y)
    }
}

impl std::ops::Index<usize> for TwoVector {
    type Output = f64;
    fn index(&self, i: usize) -> &f64 {
        match i {
            0 => &self.x,
            1 => &self.y,
            _ => panic!("TwoVector index {i} out of range"),
        }
    }
}

impl TwoVector {
    /// Checked indexing (`None` beyond 1).
    pub fn get(&self, i: usize) -> Option<f64> {
        match i {
            0 => Some(self.x),
            1 => Some(self.y),
            _ => None,
        }
    }
}

impl std::ops::Add for TwoVector {
    type Output = TwoVector;
    fn add(self, o: TwoVector) -> TwoVector {
        TwoVector::new(self.x + o.x, self.y + o.y)
    }
}
impl std::ops::Add<f64> for TwoVector {
    type Output = TwoVector;
    fn add(self, o: f64) -> TwoVector {
        TwoVector::new(self.x + o, self.y + o)
    }
}
impl std::ops::Sub for TwoVector {
    type Output = TwoVector;
    fn sub(self, o: TwoVector) -> TwoVector {
        TwoVector::new(self.x - o.x, self.y - o.y)
    }
}
impl std::ops::Sub<f64> for TwoVector {
    type Output = TwoVector;
    fn sub(self, o: f64) -> TwoVector {
        TwoVector::new(self.x - o, self.y - o)
    }
}
impl std::ops::Mul<f64> for TwoVector {
    type Output = TwoVector;
    fn mul(self, o: f64) -> TwoVector {
        TwoVector::new(self.x * o, self.y * o)
    }
}

// ------------------------------------------------------------ evaluated parameters

/// An evaluated solid parameter (with units applied: mm, rad).
#[derive(Clone, Debug, PartialEq)]
pub enum ParamValue {
    Num(f64),
    List(Vec<ParamValue>),
}

impl ParamValue {
    /// Equal within an absolute tolerance (element-wise for lists).
    pub fn close_abs(&self, o: &ParamValue, tol: f64) -> bool {
        match (self, o) {
            (ParamValue::Num(a), ParamValue::Num(b)) => (a - b).abs() <= tol || (a.is_nan() && b.is_nan()),
            (ParamValue::List(a), ParamValue::List(b)) => a.len() == b.len() && a.iter().zip(b).all(|(x, y)| x.close_abs(y, tol)),
            _ => false,
        }
    }
    /// The number, if a scalar.
    pub fn as_f64(&self) -> Option<f64> {
        match self {
            ParamValue::Num(v) => Some(*v),
            ParamValue::List(_) => None,
        }
    }
    /// Flattened numbers.
    pub fn to_vec(&self) -> Vec<f64> {
        match self {
            ParamValue::Num(v) => vec![*v],
            ParamValue::List(l) => l.iter().flat_map(|x| x.to_vec()).collect(),
        }
    }
    /// Equal within a relative tolerance (element-wise for lists).
    pub fn close(&self, o: &ParamValue, tol: f64) -> bool {
        match (self, o) {
            (ParamValue::Num(a), ParamValue::Num(b)) => a == b || (a != &0.0 && ((b - a) / a).abs() <= tol) || (*a == 0.0 && b.abs() <= tol * 1e-3),
            (ParamValue::List(a), ParamValue::List(b)) => a.len() == b.len() && a.iter().zip(b).all(|(x, y)| x.close(y, tol)),
            _ => false,
        }
    }
}

impl std::fmt::Display for ParamValue {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            ParamValue::Num(v) => write!(f, "{v}"),
            ParamValue::List(l) => {
                f.write_str("[")?;
                for (i, v) in l.iter().enumerate() {
                    if i > 0 {
                        f.write_str(", ")?;
                    }
                    write!(f, "{v}")?;
                }
                f.write_str("]")
            }
        }
    }
}

const ANGLE_ATTRS: &[&str] = &[
    "startphi", "deltaphi", "starttheta", "deltatheta", "alpha", "theta", "phi", "alpha1", "alpha2", "inst", "outst", "PhiTwist", "Theta",
    "Phi", "Alph", "twistedangle",
];
const UNITLESS_ATTRS: &[&str] = &["lowX", "lowY", "lowZ", "highX", "highY", "highZ"];

/// Evaluated parameters of a solid, in a fixed order per solid type.
pub fn solid_parameters(reg: &crate::registry::Registry, s: &Solid) -> crate::error::Result<Vec<(String, ParamValue)>> {
    let lu = crate::units::unit_value(&s.lunit)?;
    let au = crate::units::unit_value(&s.aunit)?;
    let num = |e| -> crate::error::Result<ParamValue> { Ok(ParamValue::Num(reg.eval(e)?)) };
    let len = |e| -> crate::error::Result<ParamValue> { Ok(ParamValue::Num(reg.eval(e)? * lu)) };
    let ang = |e| -> crate::error::Result<ParamValue> { Ok(ParamValue::Num(reg.eval(e)? * au)) };
    let vec = |v: crate::math::Vec3| ParamValue::List(v.to_array().iter().map(|x| ParamValue::Num(*x)).collect());
    let placement = |p: &Placement, out: &mut Vec<(String, ParamValue)>, prefix: &str| -> crate::error::Result<()> {
        let pos = p.position.as_ref().map(|v| reg.eval_vecref(v)).transpose()?.unwrap_or_default();
        let rot = p.rotation.as_ref().map(|v| reg.eval_vecref(v)).transpose()?.unwrap_or_default();
        out.push((format!("{prefix}position"), vec(pos)));
        out.push((format!("{prefix}rotation"), vec(rot)));
        Ok(())
    };
    let mut out = Vec::new();
    if let Some((_, attrs)) = s.kind.simple_gdml() {
        for (a, e) in attrs {
            let v = if ANGLE_ATTRS.contains(&a) {
                ang(e)?
            } else if UNITLESS_ATTRS.contains(&a) {
                num(e)?
            } else {
                len(e)?
            };
            out.push((a.to_string(), v));
        }
        return Ok(out);
    }
    let list = |v: Vec<ParamValue>| ParamValue::List(v);
    match &s.kind {
        SolidKind::Polycone { startphi, deltaphi, zplanes } | SolidKind::Polyhedra { startphi, deltaphi, zplanes, .. } => {
            out.push(("startphi".into(), ang(startphi)?));
            out.push(("deltaphi".into(), ang(deltaphi)?));
            if let SolidKind::Polyhedra { numsides, .. } = &s.kind {
                out.push(("numsides".into(), num(numsides)?));
            }
            out.push(("z".into(), list(zplanes.iter().map(|p| len(&p.z)).collect::<crate::error::Result<_>>()?)));
            out.push(("rmin".into(), list(zplanes.iter().map(|p| len(&p.rmin)).collect::<crate::error::Result<_>>()?)));
            out.push(("rmax".into(), list(zplanes.iter().map(|p| len(&p.rmax)).collect::<crate::error::Result<_>>()?)));
        }
        SolidKind::GenericPolycone { startphi, deltaphi, rz } | SolidKind::GenericPolyhedra { startphi, deltaphi, rz, .. } => {
            out.push(("startphi".into(), ang(startphi)?));
            out.push(("deltaphi".into(), ang(deltaphi)?));
            if let SolidKind::GenericPolyhedra { numsides, .. } = &s.kind {
                out.push(("numsides".into(), num(numsides)?));
            }
            out.push(("r".into(), list(rz.iter().map(|p| len(&p.r)).collect::<crate::error::Result<_>>()?)));
            out.push(("z".into(), list(rz.iter().map(|p| len(&p.z)).collect::<crate::error::Result<_>>()?)));
        }
        SolidKind::Tet { vertices } => {
            for (i, v) in vertices.iter().enumerate() {
                out.push((format!("vertex{}", i + 1), vec(reg.eval_vecref(&VecRef::Ref(v.clone()))? * lu)));
            }
        }
        SolidKind::ExtrudedSolid { polygon, sections } => {
            out.push((
                "polygon".into(),
                list(polygon.iter().map(|[x, y]| Ok(list(vec![len(x)?, len(y)?]))).collect::<crate::error::Result<_>>()?),
            ));
            out.push((
                "sections".into(),
                list(
                    sections
                        .iter()
                        .map(|z| Ok(list(vec![len(&z.z)?, len(&z.x_offset)?, len(&z.y_offset)?, num(&z.scale)?])))
                        .collect::<crate::error::Result<_>>()?,
                ),
            ));
        }
        SolidKind::Tessellated { facets } => {
            let mut fl = Vec::new();
            for f in facets {
                let mut vs = Vec::new();
                for v in &f.vertices {
                    vs.push(vec(reg.eval_vecref(&VecRef::Ref(v.clone()))? * lu));
                }
                fl.push(list(vs));
            }
            out.push(("facets".into(), list(fl)));
        }
        SolidKind::Boolean { placement: p, first_placement, .. } => {
            placement(first_placement, &mut out, "first ")?;
            placement(p, &mut out, "")?;
        }
        SolidKind::MultiUnion { nodes } => {
            for (i, n) in nodes.iter().enumerate() {
                placement(&n.placement, &mut out, &format!("node {i} "))?;
            }
        }
        SolidKind::Scaled { scale, .. } => {
            out.push(("scale".into(), vec(reg.eval_vecref(scale)?)));
        }
        _ => {}
    }
    Ok(out)
}


/// pyg4ometry parameter names (`varNames`) and the GDML attributes or
/// [`solid_parameters`] entries they correspond to. A name mapped to
/// several entries gives a list.
fn pyg4_parameter_names(type_name: &str) -> &'static [(&'static str, &'static [&'static str])] {
    match type_name {
        "Box" => &[("pX", &["x"]), ("pY", &["y"]), ("pZ", &["z"])],
        "Tubs" => &[("pRMin", &["rmin"]), ("pRMax", &["rmax"]), ("pDz", &["z"]), ("pSPhi", &["startphi"]), ("pDPhi", &["deltaphi"])],
        "CutTubs" => &[
            ("pRMin", &["rmin"]),
            ("pRMax", &["rmax"]),
            ("pDz", &["z"]),
            ("pSPhi", &["startphi"]),
            ("pDPhi", &["deltaphi"]),
            ("pLowNorm", &["lowX", "lowY", "lowZ"]),
            ("pHighNorm", &["highX", "highY", "highZ"]),
        ],
        "Cons" => &[
            ("pRmin1", &["rmin1"]),
            ("pRmin2", &["rmin2"]),
            ("pRmax1", &["rmax1"]),
            ("pRmax2", &["rmax2"]),
            ("pDz", &["z"]),
            ("pSPhi", &["startphi"]),
            ("pDPhi", &["deltaphi"]),
        ],
        "Para" => &[("pX", &["x"]), ("pY", &["y"]), ("pZ", &["z"]), ("pAlpha", &["alpha"]), ("pTheta", &["theta"]), ("pPhi", &["phi"])],
        "Trd" => &[("pX1", &["x1"]), ("pX2", &["x2"]), ("pY1", &["y1"]), ("pY2", &["y2"]), ("pZ", &["z"])],
        "Trap" => &[
            ("pDz", &["z"]),
            ("pTheta", &["theta"]),
            ("pDPhi", &["phi"]),
            ("pDy1", &["y1"]),
            ("pDx1", &["x1"]),
            ("pDx2", &["x2"]),
            ("pAlp1", &["alpha1"]),
            ("pDy2", &["y2"]),
            ("pDx3", &["x3"]),
            ("pDx4", &["x4"]),
            ("pAlp2", &["alpha2"]),
        ],
        "Sphere" => &[
            ("pRmin", &["rmin"]),
            ("pRmax", &["rmax"]),
            ("pSPhi", &["startphi"]),
            ("pDPhi", &["deltaphi"]),
            ("pSTheta", &["starttheta"]),
            ("pDTheta", &["deltatheta"]),
        ],
        "Orb" => &[("pRMax", &["r"])],
        "Torus" => &[("pRmin", &["rmin"]), ("pRmax", &["rmax"]), ("pRtor", &["rtor"]), ("pSPhi", &["startphi"]), ("pDPhi", &["deltaphi"])],
        "EllipticalTube" => &[("pDx", &["dx"]), ("pDy", &["dy"]), ("pDz", &["dz"])],
        "Ellipsoid" => &[
            ("pxSemiAxis", &["ax"]),
            ("pySemiAxis", &["by"]),
            ("pzSemiAxis", &["cz"]),
            ("pzBottomCut", &["zcut1"]),
            ("pzTopCut", &["zcut2"]),
        ],
        "EllipticalCone" => &[("pxSemiAxis", &["dx"]), ("pySemiAxis", &["dy"]), ("zMax", &["zmax"]), ("pzTopCut", &["zcut"])],
        "Paraboloid" => &[("pDz", &["dz"]), ("pR1", &["rlo"]), ("pR2", &["rhi"])],
        "Hype" => &[
            ("innerRadius", &["rmin"]),
            ("outerRadius", &["rmax"]),
            ("innerStereo", &["inst"]),
            ("outerStereo", &["outst"]),
            ("lenZ", &["z"]),
        ],
        "TwistedBox" => &[("twistedAngle", &["PhiTwist"]), ("pDx", &["x"]), ("pDy", &["y"]), ("pDz", &["z"])],
        "TwistedTrd" => &[
            ("twistedAngle", &["PhiTwist"]),
            ("pDx1", &["x1"]),
            ("pDx2", &["x2"]),
            ("pDy1", &["y1"]),
            ("pDy2", &["y2"]),
            ("pDz", &["z"]),
        ],
        "TwistedTrap" => &[
            ("twistedAngle", &["PhiTwist"]),
            ("pDz", &["z"]),
            ("pTheta", &["Theta"]),
            ("pDPhi", &["Phi"]),
            ("pDy1", &["y1"]),
            ("pDx1", &["x1"]),
            ("pDx2", &["x2"]),
            ("pDy2", &["y2"]),
            ("pDx3", &["x3"]),
            ("pDx4", &["x4"]),
            ("pAlp", &["Alph"]),
        ],
        "Polycone" => &[("pSPhi", &["startphi"]), ("pDPhi", &["deltaphi"]), ("pZpl", &["z"]), ("pRMin", &["rmin"]), ("pRMax", &["rmax"])],
        "Polyhedra" => &[
            ("pSPhi", &["startphi"]),
            ("pDPhi", &["deltaphi"]),
            ("numSide", &["numsides"]),
            ("zPlane", &["z"]),
            ("rInner", &["rmin"]),
            ("rOuter", &["rmax"]),
        ],
        "GenericPolycone" => &[("pSPhi", &["startphi"]), ("pDPhi", &["deltaphi"]), ("pR", &["r"]), ("pZ", &["z"])],
        "GenericPolyhedra" => &[("pSPhi", &["startphi"]), ("pDPhi", &["deltaphi"]), ("numSide", &["numsides"]), ("pR", &["r"]), ("pZ", &["z"])],
        "ExtrudedSolid" => &[("pPolygon", &["polygon"]), ("pZslices", &["sections"])],
        "Tet" => &[("anchor", &["vertex1"]), ("p2", &["vertex2"]), ("p3", &["vertex3"]), ("p4", &["vertex4"])],
        "ScaledSolid" => &[("scale", &["scale"])],
        _ => &[],
    }
}

impl Solid {
    /// Evaluated parameters (lengths in mm, angles in rad), in a fixed
    /// order per solid type, named by GDML attribute.
    pub fn parameters(&self, reg: &crate::registry::Registry) -> crate::error::Result<Vec<(String, ParamValue)>> {
        solid_parameters(reg, self)
    }

    /// One evaluated parameter with units applied (pyg4ometry
    /// `evaluateParameterWithUnits`). Accepts pyg4ometry names (`pRMin`,
    /// `pDz`, ...) or GDML attribute names (`rmin`, `z`, ...), and
    /// `nslice`, `nstack`, `numZPlanes`. As in pyg4ometry, the `TwistedTrd`
    /// lengths are half lengths. Cut normals of `CutTubs` are unit free
    /// (pyg4ometry scales them by the length unit).
    pub fn parameter(&self, reg: &crate::registry::Registry, name: &str) -> crate::error::Result<ParamValue> {
        match name {
            "nslice" => return Ok(ParamValue::Num(self.nslice.unwrap_or(16) as f64)),
            "nstack" => return Ok(ParamValue::Num(self.nstack.unwrap_or(16) as f64)),
            "numZPlanes" => {
                if let SolidKind::Polycone { zplanes, .. } | SolidKind::Polyhedra { zplanes, .. } = &self.kind {
                    return Ok(ParamValue::Num(zplanes.len() as f64));
                }
            }
            _ => {}
        }
        let params = self.parameters(reg)?;
        let find = |n: &str| params.iter().find(|p| p.0 == n).map(|p| p.1.clone());
        // composite solids: transformation [[rotation], [position]]
        match (&self.kind, name) {
            (SolidKind::Boolean { .. }, "tra2") => {
                if let (Some(r), Some(p)) = (find("rotation"), find("position")) {
                    return Ok(ParamValue::List(vec![r, p]));
                }
            }
            (SolidKind::Boolean { .. }, "tra1") => {
                if let (Some(r), Some(p)) = (find("first rotation"), find("first position")) {
                    return Ok(ParamValue::List(vec![r, p]));
                }
            }
            (SolidKind::MultiUnion { nodes }, "transformations") => {
                let t = (0..nodes.len())
                    .map(|i| Ok(ParamValue::List(vec![find(&format!("node {i} rotation")).unwrap(), find(&format!("node {i} position")).unwrap()])))
                    .collect::<crate::error::Result<Vec<_>>>()?;
                return Ok(ParamValue::List(t));
            }
            (SolidKind::Scaled { .. }, "pX" | "pY" | "pZ") => {
                let v = find("scale").unwrap().to_vec();
                return Ok(ParamValue::Num(v[["pX", "pY", "pZ"].iter().position(|x| *x == name).unwrap()]));
            }
            _ => {}
        }
        if let Some((_, attrs)) = pyg4_parameter_names(self.type_name()).iter().find(|p| p.0 == name) {
            let mut vals: Vec<ParamValue> = attrs.iter().filter_map(|a| find(a)).collect();
            // pyg4ometry's TwistedTrd keeps half lengths (GDML: full)
            if matches!(self.kind, SolidKind::TwistedTrd { .. }) && name != "twistedAngle" {
                vals = vals.into_iter().map(|v| ParamValue::Num(v.as_f64().unwrap_or(f64::NAN) / 2.0)).collect();
            }
            if vals.len() == attrs.len() {
                return Ok(if vals.len() == 1 { vals.into_iter().next().unwrap() } else { ParamValue::List(vals) });
            }
        }
        find(name).ok_or_else(|| crate::error::Error::Invalid(format!("{} `{}` has no parameter `{name}`", self.type_name(), self.name)))
    }

    /// Scalar parameter (see [`Solid::parameter`]).
    pub fn parameter_f64(&self, reg: &crate::registry::Registry, name: &str) -> crate::error::Result<f64> {
        self.parameter(reg, name)?
            .as_f64()
            .ok_or_else(|| crate::error::Error::Invalid(format!("parameter `{name}` of `{}` is not a number", self.name)))
    }

    /// One-line description with evaluated parameters, e.g.
    /// `Box : name=bs x=10.0 y=10.0 z=10.0` (pyg4ometry `repr`).
    pub fn describe(&self, reg: &crate::registry::Registry) -> String {
        let mut s = format!("{} : name={}", self.type_name(), self.name);
        if let Ok(ps) = self.parameters(reg) {
            for (n, v) in ps {
                match v {
                    ParamValue::Num(x) => s += &format!(" {n}={x:?}"),
                    l => s += &format!(" {n}={l}"),
                }
            }
        }
        s
    }
}

/// Tolerance of the "sweep angle not above 2π" checks (pyg4ometry
/// `config.twoPiComparisonTolerance`).
pub const TWO_PI_COMPARISON_TOLERANCE: f64 = 1e-7;

impl Solid {
    /// Parameter validity checks done by pyg4ometry when constructing a
    /// solid: `rmin <= rmax`, `deltaphi <= 2π`, sphere `deltatheta <= π`,
    /// twist angles `<= π`, generic polycones/polyhedra with at least three
    /// (r, z) points.
    pub fn check_parameters(&self, reg: &crate::registry::Registry) -> crate::error::Result<()> {
        use crate::error::Error;
        let p = |n: &str| self.parameter_f64(reg, n);
        let bad = |msg: String| Err(Error::Invalid(format!("{} `{}`: {msg}", self.type_name(), self.name)));
        let two_pi = |n: &str| -> crate::error::Result<()> {
            let v = p(n)?;
            if v - 2.0 * std::f64::consts::PI > TWO_PI_COMPARISON_TOLERANCE {
                return bad(format!("{n} is strictly greater than 2 x pi"));
            }
            Ok(())
        };
        match &self.kind {
            SolidKind::Tubs { .. } | SolidKind::CutTubs { .. } | SolidKind::Torus { .. } => two_pi("deltaphi")?,
            SolidKind::Polycone { .. } | SolidKind::Polyhedra { .. } => two_pi("deltaphi")?,
            SolidKind::Cons { .. } => {
                if p("rmin1")? > p("rmax1")? {
                    return bad("inner radius must be less than outer radius (rmin1 > rmax1)".into());
                }
                if p("rmin2")? > p("rmax2")? {
                    return bad("inner radius must be less than outer radius (rmin2 > rmax2)".into());
                }
                two_pi("deltaphi")?;
            }
            SolidKind::Sphere { .. } => {
                if p("rmin")? > p("rmax")? {
                    return bad("inner radius must be less than outer radius".into());
                }
                if p("deltatheta")? > std::f64::consts::PI {
                    return bad("deltatheta must be less than pi".into());
                }
                two_pi("deltaphi")?;
            }
            SolidKind::Hype { .. } => {
                if p("rmin")? > p("rmax")? {
                    return bad("inner radius must be less than outer radius".into());
                }
            }
            SolidKind::TwistedBox { .. } | SolidKind::TwistedTrd { .. } | SolidKind::TwistedTrap { .. } => {
                if p("PhiTwist")? > std::f64::consts::PI {
                    return bad("twisted angle must be less than pi".into());
                }
            }
            SolidKind::GenericPolycone { rz, .. } | SolidKind::GenericPolyhedra { rz, .. } => {
                if rz.len() < 3 {
                    return bad("needs at least 3 (r, z) points".into());
                }
            }
            _ => {}
        }
        Ok(())
    }
}
