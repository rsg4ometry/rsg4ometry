//! Geometry analysis: flattening of the placement tree (including
//! assemblies, replicas, divisions and parameterisations), overlap
//! checking, extents and masses (pyg4ometry `LogicalVolume.checkOverlaps`,
//! `extent`, `mass`, and the visualisation scene builder).

use crate::error::{Error, Result};
use crate::expr::Expr;
use crate::math::{v3, Affine, Mat3, Vec3};
use crate::mesh::{Csg, LabelledMesh, Mesh, MeshOptions, Mesher};
use crate::registry::Registry;
use crate::solid::{Solid, SolidKind, ZPlane};
use crate::units;
use crate::volume::{Axis, ParamDims, PhysicalVolume, PvKind};
use std::collections::HashSet;
use std::fmt;

/// Solid of a placed volume: the logical volume's own solid, or a solid
/// computed for a replica/division/parameterised copy.
#[derive(Clone, Debug)]
pub enum SolidSource {
    Named(String),
    Synthetic(Box<Solid>),
    /// Precomputed mesh (e.g. generic division cells).
    Mesh(Box<Csg>),
}

/// A logical volume placed in the frame of some ancestor.
#[derive(Clone, Debug)]
pub struct PlacedVolume {
    /// Slash-separated physical volume path.
    pub path: String,
    pub logical: String,
    pub material: String,
    pub copy_number: i64,
    pub depth: usize,
    /// Transform from the volume's frame to the reference frame.
    pub transform: Affine,
    pub solid: SolidSource,
    /// True for replica and division copies, which tile their mother by
    /// construction (excluded from coplanar checks).
    pub replicated: bool,
}

impl PlacedVolume {
    /// Mesh in the reference frame.
    pub fn mesh(&self, m: &Mesher) -> Result<Csg> {
        Ok(self.local_mesh(m)?.transformed(&self.transform))
    }

    /// Mesh in the volume's own frame.
    pub fn local_mesh(&self, m: &Mesher) -> Result<Csg> {
        match &self.solid {
            SolidSource::Named(n) => m.solid(n),
            SolidSource::Synthetic(s) => m.build(s),
            SolidSource::Mesh(c) => Ok((**c).clone()),
        }
    }
}

fn num(v: f64, unit_factor: f64) -> Expr {
    Expr::from(v / unit_factor)
}

/// Expand one daughter into concrete placements (frame of `parent`).
pub fn expand_daughter(
    reg: &Registry,
    mother_lv: &str,
    pv: &PhysicalVolume,
    parent: &Affine,
    prefix: &str,
    depth: usize,
) -> Result<Vec<PlacedVolume>> {
    let mut out = Vec::new();
    let path = format!("{prefix}/{}", pv.name);
    match &pv.kind {
        PvKind::Placement { placement, copy_number } => {
            let t = parent.compose(&reg.placement_transform(placement)?);
            if let Some(lv) = reg.logical_volumes.get(&pv.volume) {
                out.push(PlacedVolume {
                    path,
                    logical: lv.name.clone(),
                    material: lv.material.clone(),
                    copy_number: *copy_number,
                    depth,
                    transform: t,
                    solid: SolidSource::Named(lv.solid.clone()),
                    replicated: false,
                });
            } else {
                let a = reg.assembly(&pv.volume)?;
                for d in &a.daughters {
                    out.extend(expand_daughter(reg, mother_lv, d, &t, &path, depth)?);
                }
            }
        }
        PvKind::Replica { number, axis, width, offset, unit } => {
            let lv = reg.logical_volume(&pv.volume)?;
            let n = reg.eval(number)?.round() as i64;
            let uf = units::unit_value(unit)?;
            let w = reg.eval(width)? * uf;
            let off = reg.eval(offset)? * uf;
            for i in 0..n {
                let fi = i as f64;
                let (t, solid) = match axis {
                    Axis::X | Axis::Y | Axis::Z => {
                        let val = -w * 0.5 * (n as f64 - 1.0) + w * fi;
                        let d = match axis {
                            Axis::X => v3(val, 0.0, 0.0),
                            Axis::Y => v3(0.0, val, 0.0),
                            _ => v3(0.0, 0.0, val),
                        };
                        (Affine::translation(d), SolidSource::Named(lv.solid.clone()))
                    }
                    Axis::Phi => {
                        let ang = off + w * (fi + 0.5);
                        (Affine::new(Mat3::rot_z(ang), Vec3::ZERO), SolidSource::Named(lv.solid.clone()))
                    }
                    Axis::Rho => {
                        let mut s = reg.solid(&lv.solid)?.clone();
                        let lu = units::unit_value(&s.lunit)?;
                        match &mut s.kind {
                            SolidKind::Tubs { rmin, rmax, .. } => {
                                *rmin = num(off + w * fi, lu);
                                *rmax = num(off + w * (fi + 1.0), lu);
                            }
                            SolidKind::Cons { rmin1, rmax1, rmin2, rmax2, .. } => {
                                *rmin1 = num(off + w * fi, lu);
                                *rmax1 = num(off + w * (fi + 1.0), lu);
                                *rmin2 = rmin1.clone();
                                *rmax2 = rmax1.clone();
                            }
                            _ => return Err(Error::Unsupported(format!("rho replica of {}", s.type_name()))),
                        }
                        s.name = format!("{}_rho{}", lv.solid, i);
                        (Affine::IDENTITY, SolidSource::Synthetic(Box::new(s)))
                    }
                };
                out.push(PlacedVolume {
                    path: format!("{path}[{i}]"),
                    logical: lv.name.clone(),
                    material: lv.material.clone(),
                    copy_number: i,
                    depth,
                    transform: parent.compose(&t),
                    solid,
                    replicated: !matches!(pv.kind, PvKind::Parameterised { .. }),
                });
            }
        }
        PvKind::Division { axis, number, width, offset, unit } => {
            let lv = reg.logical_volume(&pv.volume)?;
            let mother = reg.solid(&reg.logical_volume(mother_lv)?.solid)?;
            let copies = division_copies(reg, mother, *axis, number, width, offset, unit)?;
            for (i, (t, s)) in copies.into_iter().enumerate() {
                out.push(PlacedVolume {
                    path: format!("{path}[{i}]"),
                    logical: lv.name.clone(),
                    material: lv.material.clone(),
                    copy_number: i as i64,
                    depth,
                    transform: parent.compose(&t),
                    solid: s,
                    replicated: true,
                });
            }
        }
        PvKind::Parameterised { params, .. } => {
            let lv = reg.logical_volume(&pv.volume)?;
            for p in params {
                let pos = p.position.as_ref().map(|r| reg.eval_vecref(r)).transpose()?.unwrap_or_default();
                let rot = p.rotation.as_ref().map(|r| reg.eval_vecref(r)).transpose()?.unwrap_or_default();
                let t = Affine::from_gdml(pos, rot, v3(1.0, 1.0, 1.0));
                let solid = match &p.dims {
                    Some(d) => {
                        let mut s = param_solid(d)?;
                        s.name = format!("{}_param{}", lv.name, p.number);
                        SolidSource::Synthetic(Box::new(s))
                    }
                    None => SolidSource::Named(lv.solid.clone()),
                };
                out.push(PlacedVolume {
                    path: format!("{path}[{}]", p.number),
                    logical: lv.name.clone(),
                    material: lv.material.clone(),
                    copy_number: p.number as i64,
                    depth,
                    transform: parent.compose(&t),
                    solid,
                    replicated: !matches!(pv.kind, PvKind::Parameterised { .. }),
                });
            }
        }
    }
    Ok(out)
}

/// Solid built from the dimensions of one parameterised copy.
pub fn param_solid(d: &ParamDims) -> Result<Solid> {
    let alias = |k: &str| -> String {
        if d.tag == "tube_dimensions" {
            match k {
                "rmin" => "InR",
                "rmax" => "OutR",
                "z" => "hz",
                "startphi" => "StartPhi",
                "deltaphi" => "DeltaPhi",
                o => o,
            }
            .to_string()
        } else {
            k.to_string()
        }
    };
    let get = |k: &str| d.get(&alias(k)).map(|s| s.to_string());
    let lunit = d.get("lunit").unwrap_or("mm");
    let aunit = d.get("aunit").unwrap_or("rad");
    let kind = match d.tag.as_str() {
        "polycone_dimensions" | "polyhedra_dimensions" => {
            let zplanes: Vec<ZPlane> = d
                .children
                .iter()
                .filter(|c| c.0 == "zplane")
                .map(|c| {
                    let g = |k: &str| Expr(c.1.iter().find(|a| a.0 == k).map(|a| a.1.clone()).unwrap_or("0".into()));
                    ZPlane { rmin: g("rmin"), rmax: g("rmax"), z: g("z") }
                })
                .collect();
            let sp = Expr(d.get("startPhi").unwrap_or("0").into());
            let op = Expr(d.get("openPhi").unwrap_or("2*pi").into());
            if d.tag == "polycone_dimensions" {
                SolidKind::Polycone { startphi: sp, deltaphi: op, zplanes }
            } else {
                SolidKind::Polyhedra { startphi: sp, deltaphi: op, numsides: Expr(d.get("numSide").unwrap_or("1").into()), zplanes }
            }
        }
        tag => {
            let solid_tag = tag.trim_end_matches("_dimensions");
            let solid_tag = if solid_tag == "tube" { "tube" } else { solid_tag };
            SolidKind::simple_from_gdml(solid_tag, &get)
                .ok_or_else(|| Error::Unsupported(format!("parameterised dimensions `{tag}`")))?
        }
    };
    Ok(Solid::new("param", kind).with_units(lunit, aunit))
}

/// Per-copy transform and solid of a division of `mother`.
fn division_copies(
    reg: &Registry,
    mother: &Solid,
    axis: Axis,
    number: &Expr,
    width: &Expr,
    offset: &Expr,
    unit: &str,
) -> Result<Vec<(Affine, SolidSource)>> {
    let lu = units::unit_value(&mother.lunit)?;
    let au = units::unit_value(&mother.aunit)?;
    let uf = if unit.is_empty() { if axis.is_angular() { au } else { lu } } else { units::unit_value(unit)? };
    let n_in = reg.eval(number)?.round() as i64;
    let w_in = reg.eval(width)? * uf;
    let off = reg.eval(offset)? * uf;
    let resolve = |extent: f64| -> (i64, f64) {
        if n_in > 0 && w_in > 0.0 {
            (n_in, w_in)
        } else if n_in > 0 {
            (n_in, (extent - off) / n_in as f64)
        } else if w_in > 0.0 {
            (((extent - off) / w_in + 1e-9).floor() as i64, w_in)
        } else {
            (0, 0.0)
        }
    };
    let l = |e: &Expr| -> Result<f64> { Ok(reg.eval(e)? * lu) };
    let a = |e: &Expr| -> Result<f64> { Ok(reg.eval(e)? * au) };
    let mut out: Vec<(Affine, Solid)> = Vec::new();
    match (&mother.kind, axis) {
        (SolidKind::Box { x, y, z }, Axis::X | Axis::Y | Axis::Z) => {
            let full = [l(x)?, l(y)?, l(z)?];
            let k = match axis {
                Axis::X => 0,
                Axis::Y => 1,
                _ => 2,
            };
            let (n, w) = resolve(full[k]);
            for i in 0..n {
                let c = -full[k] / 2.0 + off + w * (i as f64 + 0.5);
                let mut dims = full;
                dims[k] = w;
                let mut d = [0.0; 3];
                d[k] = c;
                let s = Solid::box_("div", dims[0], dims[1], dims[2]);
                out.push((Affine::translation(v3(d[0], d[1], d[2])), s));
            }
        }
        (SolidKind::Tubs { rmin, rmax, z, startphi, deltaphi }, _) => {
            let (r0, r1, zz, sp, dp) = (l(rmin)?, l(rmax)?, l(z)?, a(startphi)?, a(deltaphi)?);
            let ext = match axis {
                Axis::Rho => r1 - r0,
                Axis::Phi => dp,
                Axis::Z => zz,
                _ => return Err(Error::Unsupported(format!("division of Tubs along {axis:?}"))),
            };
            let (n, w) = resolve(ext);
            for i in 0..n {
                let fi = i as f64;
                let (t, s) = match axis {
                    Axis::Rho => (Affine::IDENTITY, Solid::tubs("div", r0 + off + w * fi, r0 + off + w * (fi + 1.0), zz, sp, dp)),
                    Axis::Phi => (Affine::IDENTITY, Solid::tubs("div", r0, r1, zz, sp + off + w * fi, w)),
                    _ => (
                        Affine::translation(v3(0.0, 0.0, -zz / 2.0 + off + w * (fi + 0.5))),
                        Solid::tubs("div", r0, r1, w, sp, dp),
                    ),
                };
                out.push((t, s));
            }
        }
        (SolidKind::Cons { rmin1, rmax1, rmin2, rmax2, z, startphi, deltaphi }, Axis::Phi | Axis::Z) => {
            let (a1, b1, a2, b2, zz, sp, dp) = (l(rmin1)?, l(rmax1)?, l(rmin2)?, l(rmax2)?, l(z)?, a(startphi)?, a(deltaphi)?);
            let (n, w) = resolve(if axis == Axis::Phi { dp } else { zz });
            for i in 0..n {
                let fi = i as f64;
                if axis == Axis::Phi {
                    out.push((Affine::IDENTITY, Solid::cons("div", a1, b1, a2, b2, zz, sp + off + w * fi, w)));
                } else {
                    let (z0, z1) = (-zz / 2.0 + off + w * fi, -zz / 2.0 + off + w * (fi + 1.0));
                    let f = |r1: f64, r2: f64, zv: f64| r1 + (r2 - r1) * (zv + zz / 2.0) / zz;
                    let s = Solid::cons("div", f(a1, a2, z0), f(b1, b2, z0), f(a1, a2, z1), f(b1, b2, z1), w, sp, dp);
                    out.push((Affine::translation(v3(0.0, 0.0, (z0 + z1) / 2.0)), s));
                }
            }
        }
        _ => return generic_division(reg, mother, axis, n_in, w_in, off),
    }
    Ok(out.into_iter().map(|(t, s)| (t, SolidSource::Synthetic(Box::new(s)))).collect())
}

/// Division of an arbitrary solid: each cell is the mother mesh
/// intersected with a slab (x/y/z), an annulus (rho) or a wedge (phi).
fn generic_division(reg: &Registry, mother: &Solid, axis: Axis, n_in: i64, w_in: f64, off: f64) -> Result<Vec<(Affine, SolidSource)>> {
    let m = Mesher::new(reg);
    let mm = m.build(mother)?;
    let (lo, hi) = mm.bounding_box().ok_or_else(|| Error::Invalid(format!("empty mesh for `{}`", mother.name)))?;
    let big = 4.0 * (hi - lo).length() + 1.0;
    let au = units::unit_value(&mother.aunit)?;
    let (start, extent) = match axis {
        Axis::X => (lo.x, hi.x - lo.x),
        Axis::Y => (lo.y, hi.y - lo.y),
        Axis::Z => (lo.z, hi.z - lo.z),
        Axis::Rho => {
            let rs = mm.polygons.iter().flat_map(|p| p.vertices.iter()).map(|v| (v.x * v.x + v.y * v.y).sqrt());
            let (a, b) = rs.fold((f64::INFINITY, 0.0f64), |(a, b), r| (a.min(r), b.max(r)));
            (a, b - a)
        }
        Axis::Phi => match &mother.kind {
            SolidKind::Polycone { startphi, deltaphi, .. }
            | SolidKind::Polyhedra { startphi, deltaphi, .. }
            | SolidKind::GenericPolycone { startphi, deltaphi, .. }
            | SolidKind::GenericPolyhedra { startphi, deltaphi, .. }
            | SolidKind::Sphere { startphi, deltaphi, .. }
            | SolidKind::Torus { startphi, deltaphi, .. }
            | SolidKind::Cons { startphi, deltaphi, .. }
            | SolidKind::Tubs { startphi, deltaphi, .. } => (reg.eval(startphi)? * au, reg.eval(deltaphi)? * au),
            _ => (0.0, 2.0 * std::f64::consts::PI),
        },
    };
    let (n, w) = if n_in > 0 && w_in > 0.0 {
        (n_in, w_in)
    } else if n_in > 0 {
        (n_in, (extent - off) / n_in as f64)
    } else if w_in > 0.0 {
        (((extent - off) / w_in + 1e-9).floor() as i64, w_in)
    } else {
        (0, 0.0)
    };
    let mut out = Vec::new();
    for i in 0..n {
        let a = start + off + w * i as f64;
        let b = a + w;
        let cutter = match axis {
            Axis::X | Axis::Y | Axis::Z => {
                let mut dims = [big, big, big];
                let mut c = [0.0; 3];
                let k = match axis {
                    Axis::X => 0,
                    Axis::Y => 1,
                    _ => 2,
                };
                dims[k] = w;
                c[k] = (a + b) / 2.0;
                m.build(&Solid::box_("cut", dims[0], dims[1], dims[2]))?.transformed(&Affine::translation(v3(c[0], c[1], c[2])))
            }
            Axis::Rho => m.build(&Solid::tubs("cut", a, b, big, 0, 2.0 * std::f64::consts::PI))?,
            Axis::Phi => m.build(&Solid::tubs("cut", 0, big, big, a, w).with_mesh_resolution(64, 1))?,
        };
        out.push((Affine::IDENTITY, SolidSource::Mesh(Box::new(mm.intersect(&cutter)))));
    }
    Ok(out)
}

/// All volumes under `root` in the frame of `root` (root included at
/// depth 0), down to `max_depth` (None = unlimited).
pub fn flatten(reg: &Registry, root: &str, max_depth: Option<usize>) -> Result<Vec<PlacedVolume>> {
    let lv = reg.logical_volume(root)?;
    let mut out = vec![PlacedVolume {
        path: lv.name.clone(),
        logical: lv.name.clone(),
        material: lv.material.clone(),
        copy_number: 0,
        depth: 0,
        transform: Affine::IDENTITY,
        solid: SolidSource::Named(lv.solid.clone()),
        replicated: false,
    }];
    let mut i = 0;
    while i < out.len() {
        let p = out[i].clone();
        i += 1;
        if max_depth.is_some_and(|m| p.depth >= m) {
            continue;
        }
        if p.depth > 1000 {
            return Err(Error::Invalid("placement hierarchy too deep (recursive placement?)".into()));
        }
        let lv = reg.logical_volume(&p.logical)?;
        for d in &lv.daughters {
            out.extend(expand_daughter(reg, &lv.name, d, &p.transform, &p.path, p.depth + 1)?);
        }
    }
    Ok(out)
}

/// Meshes of all volumes under `root` (in root frame), for export or
/// visualisation. `skip_root` omits the root (world) volume itself.
pub fn scene_meshes(
    reg: &Registry,
    root: &str,
    max_depth: Option<usize>,
    skip_root: bool,
    opts: MeshOptions,
) -> Result<Vec<LabelledMesh>> {
    let m = Mesher::with_options(reg, opts);
    let mut out = Vec::new();
    for p in flatten(reg, root, max_depth)? {
        if skip_root && p.depth == 0 {
            continue;
        }
        let mesh = Mesh::from_csg(&p.mesh(&m)?);
        out.push(LabelledMesh { name: p.path.clone(), material: p.material.clone(), mesh });
    }
    Ok(out)
}

// ------------------------------------------------------------------ overlaps

#[derive(Clone, Debug, PartialEq)]
pub enum OverlapKind {
    /// Two daughters of the same mother intersect.
    Daughters { a: String, b: String },
    /// A daughter extends outside its mother.
    Protrusion { daughter: String },
    /// Two daughters touch with a shared (coplanar) surface patch.
    CoplanarDaughters { a: String, b: String },
    /// A daughter surface lies on its mother's surface.
    CoplanarMother { daughter: String },
}

#[derive(Clone, Debug, PartialEq)]
pub struct Overlap {
    pub mother: String,
    pub kind: OverlapKind,
    /// Overlapping (or protruding) volume in mm3; shared area in mm2 for
    /// coplanar findings.
    pub volume: f64,
}

impl fmt::Display for Overlap {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match &self.kind {
            OverlapKind::Daughters { a, b } => {
                write!(f, "[{}] daughters `{a}` and `{b}` overlap ({:.6} mm3)", self.mother, self.volume)
            }
            OverlapKind::Protrusion { daughter } => {
                write!(f, "[{}] daughter `{daughter}` protrudes from mother ({:.6} mm3)", self.mother, self.volume)
            }
            OverlapKind::CoplanarDaughters { a, b } => {
                write!(f, "[{}] daughters `{a}` and `{b}` share a coplanar surface ({:.6} mm2)", self.mother, self.volume)
            }
            OverlapKind::CoplanarMother { daughter } => {
                write!(f, "[{}] daughter `{daughter}` has a surface coplanar with the mother ({:.6} mm2)", self.mother, self.volume)
            }
        }
    }
}

/// Settings for [`check_overlaps`].
#[derive(Clone, Copy, Debug)]
pub struct OverlapOptions {
    pub mesh: MeshOptions,
    /// Relative tolerance on overlap volume (fraction of the smaller volume).
    pub rel_tolerance: f64,
    /// Absolute tolerance on overlap volume (mm3).
    pub abs_tolerance: f64,
    /// Also report coplanar (touching) surfaces, as pyg4ometry's
    /// `checkOverlaps(coplanar=True)`.
    pub coplanar: bool,
    /// Minimum shared area (mm2) for a coplanar finding.
    pub coplanar_area_tolerance: f64,
}

impl Default for OverlapOptions {
    fn default() -> Self {
        OverlapOptions {
            mesh: MeshOptions::default(),
            rel_tolerance: 1e-6,
            abs_tolerance: 1e-6,
            coplanar: true,
            coplanar_area_tolerance: 1e-6,
        }
    }
}

fn bbox_overlap(a: &(Vec3, Vec3), b: &(Vec3, Vec3)) -> bool {
    let e = 1e-9;
    a.0.x <= b.1.x + e && b.0.x <= a.1.x + e && a.0.y <= b.1.y + e && b.0.y <= a.1.y + e && a.0.z <= b.1.z + e && b.0.z <= a.1.z + e
}

/// Check daughters of logical volume `lv` for mutual overlaps and
/// protrusion from the mother, using mesh booleans. With `recursive`,
/// every logical volume below is checked too (each only once).
pub fn check_overlaps(reg: &Registry, lv: &str, recursive: bool, opts: &OverlapOptions) -> Result<Vec<Overlap>> {
    let m = Mesher::with_options(reg, opts.mesh);
    let mut out = Vec::new();
    let mut seen = HashSet::new();
    let mut todo = vec![lv.to_string()];
    while let Some(name) = todo.pop() {
        if !seen.insert(name.clone()) {
            continue;
        }
        let lvo = reg.logical_volume(&name)?;
        let mut placed = Vec::new();
        for d in &lvo.daughters {
            placed.extend(expand_daughter(reg, &name, d, &Affine::IDENTITY, "", 1)?);
        }
        if recursive {
            for p in &placed {
                todo.push(p.logical.clone());
            }
        }
        out.extend(check_placed(&m, &name, &lvo.solid, &placed, opts)?);
    }
    Ok(out)
}

/// Fraction of the surface area of `piece` (the result of a boolean)
/// whose inside, probed just behind each face, satisfies `inside`. A
/// genuine intersection (or protrusion) is inside both operands (or
/// inside the daughter and outside the mother) behind all its faces;
/// pieces a boolean leaks through cracks in an operand's mesh, or stray
/// coplanar faces, are not.
fn confirmed_fraction(piece: &Csg, inside: impl Fn(Vec3) -> bool) -> f64 {
    let scale = piece.polygons.iter().flat_map(|p| &p.vertices).fold(0.0f64, |a, v| a.max(v.x.abs()).max(v.y.abs()).max(v.z.abs()));
    // well above rounding at this distance from the origin
    let delta = (1e-8 * scale).max(1e-5);
    let mut faces: Vec<(f64, Vec3, Vec3)> = piece
        .polygons
        .iter()
        .filter_map(|p| {
            let tris = (1..p.vertices.len() - 1).map(|i| [p.vertices[0], p.vertices[i], p.vertices[i + 1]]);
            let area = p.area();
            (area > 0.0).then(|| (area, crate::mesh::csg::surface_centroid(tris), p.plane.normal))
        })
        .collect();
    faces.sort_by(|a, b| b.0.total_cmp(&a.0));
    // the largest faces, up to 64, carry the decision
    let faces = &faces[..faces.len().min(64)];
    let total: f64 = faces.iter().map(|f| f.0).sum();
    if total <= 0.0 {
        return 0.0;
    }
    faces.iter().filter(|(_, c, n)| inside(*c - *n * delta)).map(|f| f.0).sum::<f64>() / total
}

fn check_placed(m: &Mesher, mother: &str, mother_solid: &str, placed: &[PlacedVolume], opts: &OverlapOptions) -> Result<Vec<Overlap>> {
    let mut out = Vec::new();
    let mother_mesh = m.solid(mother_solid)?;
    let meshes: Vec<Csg> = placed.iter().map(|p| p.mesh(m)).collect::<Result<_>>()?;
    // surface meshes for point tests, built when a candidate needs them
    let surfaces: Vec<std::cell::OnceCell<Mesh>> = (0..meshes.len()).map(|_| std::cell::OnceCell::new()).collect();
    let surface = |i: usize| surfaces[i].get_or_init(|| Mesh::from_csg(&meshes[i]));
    let mother_surface = std::cell::OnceCell::new();
    let mother_surface = || mother_surface.get_or_init(|| Mesh::from_csg(&mother_mesh));
    let vols: Vec<f64> = meshes.iter().map(|c| c.volume().abs()).collect();
    let boxes: Vec<Option<(Vec3, Vec3)>> = meshes.iter().map(|c| c.bounding_box()).collect();
    let tol = |v: f64| (v * opts.rel_tolerance).max(opts.abs_tolerance);
    let name = |p: &PlacedVolume| p.path.trim_start_matches('/').to_string();
    for i in 0..meshes.len() {
        for j in i + 1..meshes.len() {
            let (Some(a), Some(b)) = (&boxes[i], &boxes[j]) else { continue };
            if !bbox_overlap(a, b) {
                continue;
            }
            let piece = meshes[i].intersect(&meshes[j]);
            let v = piece.volume();
            if v > tol(vols[i].min(vols[j])) && confirmed_fraction(&piece, |p| surface(i).contains_voted(p) && surface(j).contains_voted(p)) >= 0.5 {
                out.push(Overlap {
                    mother: mother.into(),
                    kind: OverlapKind::Daughters { a: name(&placed[i]), b: name(&placed[j]) },
                    volume: v,
                });
            } else if opts.coplanar && !(placed[i].replicated && placed[j].replicated) {
                let area = coplanar_area(&meshes[i], &meshes[j], true);
                if area > opts.coplanar_area_tolerance {
                    out.push(Overlap {
                        mother: mother.into(),
                        kind: OverlapKind::CoplanarDaughters { a: name(&placed[i]), b: name(&placed[j]) },
                        volume: area,
                    });
                }
            }
        }
        let piece = meshes[i].subtract(&mother_mesh);
        let v = piece.volume();
        if v > tol(vols[i]) && confirmed_fraction(&piece, |p| surface(i).contains_voted(p) && !mother_surface().contains_voted(p)) >= 0.5 {
            out.push(Overlap { mother: mother.into(), kind: OverlapKind::Protrusion { daughter: name(&placed[i]) }, volume: v });
        } else if opts.coplanar && !placed[i].replicated {
            let area = coplanar_area(&meshes[i], &mother_mesh, false);
            if area > opts.coplanar_area_tolerance {
                out.push(Overlap {
                    mother: mother.into(),
                    kind: OverlapKind::CoplanarMother { daughter: name(&placed[i]) },
                    volume: area,
                });
            }
        }
    }
    Ok(out)
}

/// Total area shared by coplanar faces of `a` and `b`. With `opposite`,
/// faces must have opposite normals (touching solids); otherwise equal
/// normals (a surface lying on a containing surface).
pub fn coplanar_area(a: &Csg, b: &Csg, opposite: bool) -> f64 {
    let pbox = |p: &crate::mesh::Polygon| {
        let f = p.vertices[0];
        p.vertices.iter().fold((f, f), |(lo, hi), v| (lo.min(*v), hi.max(*v)))
    };
    let bb: Vec<(Vec3, Vec3)> = b.polygons.iter().map(pbox).collect();
    let mut total = 0.0;
    for pa in &a.polygons {
        let ba = pbox(pa);
        let na = pa.plane.normal;
        // in-plane basis
        let u = if na.x.abs() < 0.9 { v3(1.0, 0.0, 0.0) } else { v3(0.0, 1.0, 0.0) }.cross(na).normalized();
        let w = na.cross(u);
        let proj = |p: &Vec3| [p.dot(u), p.dot(w)];
        let clip: Vec<[f64; 2]> = pa.vertices.iter().map(proj).collect();
        for (k, pb) in b.polygons.iter().enumerate() {
            let d = na.dot(pb.plane.normal);
            let ok = if opposite {
                d < -1.0 + 1e-9 && (pa.plane.w + pb.plane.w).abs() < 1e-6
            } else {
                d > 1.0 - 1e-9 && (pa.plane.w - pb.plane.w).abs() < 1e-6
            };
            if !ok || !bbox_overlap(&ba, &bb[k]) {
                continue;
            }
            let mut subj: Vec<[f64; 2]> = pb.vertices.iter().map(proj).collect();
            if crate::mesh::triangulate::signed_area(&subj) < 0.0 {
                subj.reverse();
            }
            total += convex_clip_area(&subj, &clip);
        }
    }
    total
}

/// Area of the intersection of two convex polygons (Sutherland–Hodgman).
fn convex_clip_area(subject: &[[f64; 2]], clip: &[[f64; 2]]) -> f64 {
    use crate::mesh::triangulate::signed_area;
    let mut clip = clip.to_vec();
    if signed_area(&clip) < 0.0 {
        clip.reverse();
    }
    let mut out = subject.to_vec();
    let n = clip.len();
    for i in 0..n {
        if out.is_empty() {
            return 0.0;
        }
        let (a, b) = (clip[i], clip[(i + 1) % n]);
        let side = |p: [f64; 2]| (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0]);
        let input = std::mem::take(&mut out);
        for j in 0..input.len() {
            let (p, q) = (input[j], input[(j + 1) % input.len()]);
            let (sp, sq) = (side(p), side(q));
            if sp >= 0.0 {
                out.push(p);
            }
            if (sp >= 0.0) != (sq >= 0.0) {
                let t = sp / (sp - sq);
                out.push([p[0] + (q[0] - p[0]) * t, p[1] + (q[1] - p[1]) * t]);
            }
        }
    }
    if out.len() < 3 { 0.0 } else { signed_area(&out).abs() }
}

// ------------------------------------------------------------------ extents & mass

/// Axis-aligned bounding box (mm) of a logical volume's solid, or of all
/// its contents when `recursive`.
pub fn extent(reg: &Registry, lv: &str, recursive: bool) -> Result<(Vec3, Vec3)> {
    let m = Mesher::new(reg);
    let placed = flatten(reg, lv, if recursive { None } else { Some(0) })?;
    let mut bb: Option<(Vec3, Vec3)> = None;
    for p in placed {
        if let Some((lo, hi)) = p.mesh(&m)?.bounding_box() {
            bb = Some(match bb {
                None => (lo, hi),
                Some((a, b)) => (a.min(lo), b.max(hi)),
            });
        }
    }
    bb.ok_or_else(|| Error::Invalid(format!("logical volume `{lv}` has an empty mesh")))
}

/// Bounding box (mm) of everything placed under logical volume `lv`
/// (pyg4ometry `LogicalVolume.extent(includeBoundingSolid)`): all
/// daughters recursively, plus `lv`'s own solid when
/// `include_bounding_solid`. `None` if there is nothing to measure.
pub fn lv_extent(reg: &Registry, lv: &str, include_bounding_solid: bool) -> Result<Option<(Vec3, Vec3)>> {
    let m = Mesher::new(reg);
    let placed = flatten(reg, lv, None)?;
    let mut bb: Option<(Vec3, Vec3)> = None;
    for p in placed.into_iter().skip(if include_bounding_solid { 0 } else { 1 }) {
        if let Some((lo, hi)) = p.mesh(&m)?.bounding_box() {
            bb = Some(match bb {
                None => (lo, hi),
                Some((a, b)) => (a.min(lo), b.max(hi)),
            });
        }
    }
    Ok(bb)
}

/// Axis aligned extent of a placed daughter in its mother's frame
/// (pyg4ometry `PhysicalVolume.extent`): the eight corners of its
/// logical volume's extent (including its solid), placed. `None` for
/// non-placement daughters and empty volumes.
pub fn pv_extent(reg: &Registry, pv: &crate::volume::PhysicalVolume) -> Result<Option<(Vec3, Vec3)>> {
    let Some(p) = pv.placement() else { return Ok(None) };
    let Some((lo, hi)) = lv_extent(reg, &pv.volume, true)? else { return Ok(None) };
    let t = reg.placement_transform(p)?;
    let mut bb: Option<(Vec3, Vec3)> = None;
    for i in 0..8 {
        let c = Vec3::new(if i & 1 == 0 { lo.x } else { hi.x }, if i & 2 == 0 { lo.y } else { hi.y }, if i & 4 == 0 { lo.z } else { hi.z });
        let q = t.apply(c);
        bb = Some(match bb {
            None => (q, q),
            Some((a, b)) => (a.min(q), b.max(q)),
        });
    }
    Ok(bb)
}

/// Volume (mm3) of a solid computed from its mesh.
pub fn solid_volume(reg: &Registry, solid: &str, opts: MeshOptions) -> Result<f64> {
    Ok(Mesher::with_options(reg, opts).solid(solid)?.volume())
}

/// Mass in kg of a logical volume including all daughters
/// (mother material fills the space not occupied by daughters).
pub fn mass(reg: &Registry, lv: &str, opts: MeshOptions) -> Result<f64> {
    let m = Mesher::with_options(reg, opts);
    mass_rec(reg, &m, lv, 0)
}

fn mass_rec(reg: &Registry, m: &Mesher, lv: &str, depth: usize) -> Result<f64> {
    if depth > 1000 {
        return Err(Error::Invalid("placement hierarchy too deep".into()));
    }
    let l = reg.logical_volume(lv)?;
    let rho = reg.material_density(&l.material)?; // g/cm3
    let v_mother = m.solid(&l.solid)?.volume();
    let mut v_daughters = 0.0;
    let mut m_daughters = 0.0;
    for d in &l.daughters {
        for p in expand_daughter(reg, lv, d, &Affine::IDENTITY, "", 1)? {
            let c = p.local_mesh(m)?;
            let det = p.transform.m.det().abs();
            let v = c.volume() * det;
            v_daughters += v;
            let inner = mass_rec(reg, m, &p.logical, depth + 1)?;
            // rescale when the daughter's own solid was replaced (replica/division/param)
            let own = m.solid(&reg.logical_volume(&p.logical)?.solid)?.volume();
            let factor = if !matches!(p.solid, SolidSource::Named(_)) && own > 0.0 { c.volume() / own } else { 1.0 };
            m_daughters += inner * factor * det;
        }
    }
    // mm3 -> cm3 (1e-3), g -> kg (1e-3)
    Ok(rho * (v_mother - v_daughters) * 1e-6 + m_daughters)
}

#[cfg(test)]
mod overlap_tests {
    use super::*;
    use crate::math::v3;
    use crate::mesh::Csg;

    fn cuboid(lo: Vec3, hi: Vec3) -> Csg {
        let c = |x: bool, y: bool, z: bool| v3(if x { hi.x } else { lo.x }, if y { hi.y } else { lo.y }, if z { hi.z } else { lo.z });
        Csg::from_loops(vec![
            vec![c(false, false, false), c(false, false, true), c(false, true, true), c(false, true, false)],
            vec![c(true, false, false), c(true, true, false), c(true, true, true), c(true, false, true)],
            vec![c(false, false, false), c(true, false, false), c(true, false, true), c(false, false, true)],
            vec![c(false, true, false), c(false, true, true), c(true, true, true), c(true, true, false)],
            vec![c(false, false, false), c(false, true, false), c(true, true, false), c(true, false, false)],
            vec![c(false, false, true), c(true, false, true), c(true, true, true), c(false, true, true)],
        ])
    }

    /// A genuine intersection is inside both operands behind its faces; a
    /// piece somewhere else (as leaked through a crack in an operand's
    /// mesh) is not, and is not reported.
    #[test]
    fn confirmed_fraction_rejects_leaked_pieces() {
        let o = v3(-3.0e4, 1.0e4, 7.0e5);
        let a = cuboid(o, o + v3(100.0, 100.0, 100.0));
        let b = cuboid(o + v3(50.0, 50.0, 50.0), o + v3(150.0, 150.0, 150.0));
        let (ma, mb) = (Mesh::from_csg(&a), Mesh::from_csg(&b));
        let inside = |p: Vec3| ma.contains_voted(p) && mb.contains_voted(p);
        let real = a.intersect(&b);
        assert!((real.volume() - 125000.0).abs() < 1e-3);
        assert_eq!(confirmed_fraction(&real, inside), 1.0);
        let leaked = cuboid(o + v3(120.0, 0.0, 0.0), o + v3(140.0, 20.0, 20.0));
        assert_eq!(confirmed_fraction(&leaked, inside), 0.0);
    }
}
