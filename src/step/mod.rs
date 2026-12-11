//! STEP (ISO 10303-21, AP203/AP214/AP242) import and export.
//!
//! The reader tessellates boundary representations (advanced faces on
//! planes, cylinders, cones, spheres, tori, surfaces of revolution and
//! extrusion and B-spline surfaces; faceted B-reps) into Geant4
//! tessellated solids, one logical volume per body, and reproduces the
//! product/assembly structure with assembly volumes. This plays the role
//! of pyg4ometry's FreeCAD/OpenCascade readers without depending on a
//! CAD kernel.
//!
//! The writer exports the meshes of a geometry as faceted B-reps.

pub mod geom;
pub mod parser;
pub mod tess;

use crate::convert::{mesh_to_tessellated, placement_from_affine, Converted};
use crate::error::{Error, Result};
use crate::material::Material;
use crate::math::{v3, Aabb, Affine, Vec3};
use crate::mesh::{Mesh, MeshOptions};
use crate::registry::Registry;
use crate::solid::Solid;
use crate::volume::{AssemblyVolume, LogicalVolume, PhysicalVolume};
use geom::{Curve, Geo};
use parser::{Param, StepFile};
use std::collections::{HashMap, HashSet};
use std::path::Path;
pub use tess::TessOptions;

pub use parser::parse;

/// Options for [`read_file`].
///
/// Products are addressed by name or by label, as the entries of
/// OpenCASCADE's XCAF document that pyg4ometry uses: the top-level
/// products are `0:1:1:1`, `0:1:1:2`, ... and the `j`-th component
/// (assembly usage, in file order) of a product with label `l` is
/// `l:j`, e.g. `0:1:1:1:4`; the bodies of a product follow its
/// components (`l:(n + b)` for body `b` = 1, 2, ... of a product with `n`
/// components). Options given for a component apply to the product it
/// uses (all its instances).
#[derive(Clone, Debug)]
pub struct StepOptions {
    pub tess: TessOptions,
    /// Material of every body (overridable per body name with
    /// `materials`).
    pub material: String,
    /// Material per product/body name or label (see below).
    pub materials: HashMap<String, String>,
    /// Products to leave out, by name or label.
    pub skip: Vec<String>,
    /// Tessellation per product, by name or label.
    pub meshing: HashMap<String, TessOptions>,
    pub world_material: String,
    /// Clearance between the model and the world box (mm).
    pub world_margin: f64,
}

impl Default for StepOptions {
    fn default() -> Self {
        StepOptions {
            tess: TessOptions::default(),
            material: "G4_Galactic".into(),
            materials: HashMap::new(),
            skip: Vec::new(),
            meshing: HashMap::new(),
            world_material: "G4_Galactic".into(),
            world_margin: 10.0,
        }
    }
}

/// Read a STEP file into a registry.
pub fn read_file(path: impl AsRef<Path>, opts: &StepOptions) -> Result<Converted<Registry>> {
    let path = path.as_ref();
    let text = std::fs::read(path)?;
    read_str(&String::from_utf8_lossy(&text), opts)
}

/// Read STEP text into a registry.
pub fn read_str(text: &str, opts: &StepOptions) -> Result<Converted<Registry>> {
    let f = parser::parse(text)?;
    to_registry(&f, opts)
}

/// Bodies (meshes) and children of a product.
#[derive(Default)]
struct Node {
    name: String,
    /// Labels of the instances of this product (see [`StepOptions`]).
    labels: Vec<String>,
    skipped: bool,
    bodies: Vec<(String, Mesh)>,
    children: Vec<(usize, Affine)>,
}

struct Reader<'a> {
    f: &'a StepFile,
    warnings: Vec<String>,
    edge_cache: HashMap<(u64, u64), Vec<Vec3>>,
    unit_cache: HashMap<u64, f64>,
    body_cache: HashMap<(u64, u64), Option<Mesh>>,
    /// Tessellation in use (`opts.tess` or a per-product override).
    tess: TessOptions,
}

fn sanitize(s: &str) -> String {
    let mut out: String = s.chars().map(|c| if c.is_ascii_alphanumeric() || c == '_' { c } else { '_' }).collect();
    if out.is_empty() || out.chars().next().unwrap().is_ascii_digit() {
        out.insert(0, 'P');
    }
    out
}

fn refs(p: Option<&Param>) -> Vec<u64> {
    match p {
        Some(Param::List(l)) => l.iter().filter_map(|x| x.as_ref()).collect(),
        Some(Param::Ref(r)) => vec![*r],
        _ => vec![],
    }
}

impl<'a> Reader<'a> {
    fn warn(&mut self, w: String) {
        if !self.warnings.contains(&w) {
            self.warnings.push(w);
        }
    }

    // ---------------------------------------------------------------- units

    /// Scale (mm per unit) of a unit entity.
    fn unit_scale(&self, id: u64) -> Option<f64> {
        let e = self.f.get(id).ok()?;
        if let Some(si) = e.part("SI_UNIT") {
            let prefix = match si.first().and_then(|p| p.as_enum()) {
                Some("MILLI") => 1e-3,
                Some("CENTI") => 1e-2,
                Some("DECI") => 1e-1,
                Some("KILO") => 1e3,
                Some("MICRO") => 1e-6,
                Some("NANO") => 1e-9,
                _ => 1.0,
            };
            return Some(prefix * 1000.0);
        }
        if let Some(cb) = e.part("CONVERSION_BASED_UNIT") {
            let m = self.f.get(cb.get(1)?.as_ref()?).ok()?;
            let a = m.part("MEASURE_WITH_UNIT").or_else(|| m.part("LENGTH_MEASURE_WITH_UNIT")).unwrap_or(m.args());
            let v = a.first()?.as_f64()?;
            let u = self.unit_scale(a.get(1)?.as_ref()?)?;
            return Some(v * u);
        }
        None
    }

    /// Length scale of a representation context.
    fn context_scale(&mut self, ctx: u64) -> f64 {
        if let Some(s) = self.unit_cache.get(&ctx) {
            return *s;
        }
        let mut s = None;
        if let Ok(e) = self.f.get(ctx)
            && let Some(g) = e.part("GLOBAL_UNIT_ASSIGNED_CONTEXT")
        {
            for u in refs(g.first()) {
                if self.f.get(u).is_ok_and(|ue| ue.is("LENGTH_UNIT")) {
                    s = self.unit_scale(u);
                }
            }
        }
        let s = s.unwrap_or_else(|| {
            self.warn(format!("STEP: no length unit for context #{ctx}; assuming mm"));
            1.0
        });
        self.unit_cache.insert(ctx, s);
        s
    }

    fn rep_scale(&mut self, rep: u64) -> f64 {
        let ctx = self.f.get(rep).ok().and_then(|e| e.args().get(2).and_then(|p| p.as_ref()));
        match ctx {
            Some(c) => self.context_scale(c),
            None => 1.0,
        }
    }

    // ---------------------------------------------------------------- edges

    /// Points along an edge curve from its start to its end vertex.
    fn edge_points(&mut self, geo: &Geo, edge: u64) -> Result<Vec<Vec3>> {
        let key = (edge, geo.scale.to_bits());
        if let Some(p) = self.edge_cache.get(&key) {
            return Ok(p.clone());
        }
        let e = self.f.get(edge)?;
        let a = e.args();
        let vs = geo.point(a[1].as_ref().ok_or_else(|| Error::Invalid(format!("STEP #{edge}: edge without start")))?)?;
        let ve = geo.point(a[2].as_ref().ok_or_else(|| Error::Invalid(format!("STEP #{edge}: edge without end")))?)?;
        let same = a.get(4).and_then(|p| p.as_bool()).unwrap_or(true);
        let curve = geo.curve(a[3].as_ref().ok_or_else(|| Error::Invalid(format!("STEP #{edge}: edge without curve")))?)?;
        let pts = sample_curve(&curve, vs, ve, same, &self.tess);
        self.edge_cache.insert(key, pts.clone());
        Ok(pts)
    }

    /// 3D points of a loop (without repeating the first point).
    fn loop_points(&mut self, geo: &Geo, lp: u64) -> Result<Vec<Vec3>> {
        let e = self.f.get(lp)?;
        match e.name() {
            "EDGE_LOOP" => {
                let mut out = Vec::new();
                for oe in refs(e.args().get(1)) {
                    let o = self.f.get(oe)?;
                    let a = o.args();
                    let edge = a[3].as_ref().ok_or_else(|| Error::Invalid(format!("STEP #{oe}: oriented edge")))?;
                    let fwd = a.get(4).and_then(|p| p.as_bool()).unwrap_or(true);
                    let mut pts = self.edge_points(geo, edge)?;
                    if !fwd {
                        pts.reverse();
                    }
                    pts.pop();
                    out.extend(pts);
                }
                Ok(out)
            }
            "POLY_LOOP" => refs(e.args().get(1)).into_iter().map(|p| geo.point(p)).collect(),
            "VERTEX_LOOP" => Ok(vec![geo.point(e.args()[1].as_ref().unwrap_or(0))?]),
            n => Err(Error::Unsupported(format!("STEP loop {n} (#{lp})"))),
        }
    }

    // ---------------------------------------------------------------- faces

    fn face_triangles(&mut self, geo: &Geo, face: u64) -> Result<Vec<[Vec3; 3]>> {
        let e = self.f.get(face)?;
        let a = e.args().to_vec();
        let name = e.name().to_string();
        let bounds = refs(a.get(1));
        let mut loops = Vec::new();
        for b in &bounds {
            let be = self.f.get(*b)?;
            let lp = be.args()[1].as_ref().ok_or_else(|| Error::Invalid(format!("STEP #{b}: bound without loop")))?;
            let ori = be.args().get(2).and_then(|p| p.as_bool()).unwrap_or(true);
            let mut pts = self.loop_points(geo, lp)?;
            if !ori {
                pts.reverse();
            }
            loops.push(pts);
        }
        if name == "FACE" || name == "POLY_FACE" || a.get(2).and_then(|p| p.as_ref()).is_none() {
            // planar polygon(s): fit a plane
            return Ok(planar_face(&loops));
        }
        let surf_id = a[2].as_ref().unwrap();
        let same = a.get(3).and_then(|p| p.as_bool()).unwrap_or(true);
        let surf = geo.surface(surf_id)?;
        if !same {
            for l in &mut loops {
                l.reverse();
            }
        }
        let tl: Vec<tess::Loop> = loops.into_iter().map(|points| tess::Loop { points }).collect();
        let mut tris = tess::tessellate(&surf, &tl, &self.tess);
        if !same {
            for t in &mut tris {
                t.swap(1, 2);
            }
        }
        Ok(tris)
    }

    fn shell_triangles(&mut self, geo: &Geo, shell: u64, out: &mut Vec<[Vec3; 3]>) -> Result<()> {
        let e = self.f.get(shell)?;
        if e.name() == "ORIENTED_CLOSED_SHELL" || e.name() == "ORIENTED_OPEN_SHELL" {
            let a = e.args();
            let inner = a[2].as_ref().ok_or_else(|| Error::Invalid(format!("STEP #{shell}: oriented shell")))?;
            let ori = a.get(3).and_then(|p| p.as_bool()).unwrap_or(true);
            let st = out.len();
            self.shell_triangles(geo, inner, out)?;
            if !ori {
                for t in &mut out[st..] {
                    t.swap(1, 2);
                }
            }
            return Ok(());
        }
        for face in refs(e.args().get(1)) {
            match self.face_triangles(geo, face) {
                Ok(t) => out.extend(t),
                Err(err) => self.warn(format!("STEP face #{face} skipped: {err}")),
            }
        }
        Ok(())
    }

    /// Mesh of a solid/shell item, or None for non-geometric items.
    fn item_mesh(&mut self, item: u64, scale: f64) -> Result<Option<Mesh>> {
        let key = (item, scale.to_bits());
        if let Some(m) = self.body_cache.get(&key) {
            return Ok(m.clone());
        }
        let geo = Geo { f: self.f, scale };
        let e = self.f.get(item)?;
        let a = e.args().to_vec();
        let mut tris = Vec::new();
        let r = match e.name() {
            "MANIFOLD_SOLID_BREP" | "FACETED_BREP" => {
                self.shell_triangles(&geo, a[1].as_ref().unwrap_or(0), &mut tris)?;
                true
            }
            "BREP_WITH_VOIDS" => {
                self.shell_triangles(&geo, a[1].as_ref().unwrap_or(0), &mut tris)?;
                for v in refs(a.get(2)) {
                    self.shell_triangles(&geo, v, &mut tris)?;
                }
                true
            }
            "SHELL_BASED_SURFACE_MODEL" => {
                for s in refs(a.get(1)) {
                    self.shell_triangles(&geo, s, &mut tris)?;
                }
                true
            }
            _ => false,
        };
        let m = if r {
            let mut m = weld(&tris);
            if m.volume() < 0.0 {
                for t in &mut m.triangles {
                    t.swap(1, 2);
                }
            }
            if !m.is_closed() {
                self.warn(format!("STEP: body #{item} tessellation is not closed"));
            }
            Some(m)
        } else {
            None
        };
        self.body_cache.insert(key, m.clone());
        Ok(m)
    }

    /// Bodies of a representation (following plain shape representation
    /// relationships and mapped items), in the representation's frame.
    fn rep_bodies(&mut self, rep: u64, linked: &HashMap<u64, Vec<u64>>, seen: &mut HashSet<u64>, out: &mut Vec<(String, Mesh)>) -> Result<()> {
        if !seen.insert(rep) {
            return Ok(());
        }
        let scale = self.rep_scale(rep);
        let items = refs(self.f.get(rep)?.args().get(1));
        for it in items {
            let ie = self.f.get(it)?;
            if ie.name() == "MAPPED_ITEM" {
                // MAPPED_ITEM(name, REPRESENTATION_MAP(origin, rep), target)
                let a = ie.args();
                let map = self.f.get(a[1].as_ref().unwrap_or(0))?;
                let origin = map.args()[0].as_ref().unwrap_or(0);
                let mrep = map.args()[1].as_ref().unwrap_or(0);
                let target = a[2].as_ref().unwrap_or(0);
                let geo = Geo { f: self.f, scale };
                let t = geo.transformation(target)?;
                let mscale = self.rep_scale(mrep);
                let o = Geo { f: self.f, scale: mscale }.transformation(origin)?;
                let xf = t.compose(&o.inverse());
                let mut sub = Vec::new();
                self.rep_bodies(mrep, linked, &mut HashSet::new(), &mut sub)?;
                out.extend(sub.into_iter().map(|(n, m)| (n, m.transformed(&xf))));
                continue;
            }
            let name = ie.args().first().and_then(|p| p.as_str()).unwrap_or("").to_string();
            if let Some(m) = self.item_mesh(it, scale)?
                && !m.triangles.is_empty() {
                    out.push((name, m));
                }
        }
        for r in linked.get(&rep).cloned().unwrap_or_default() {
            self.rep_bodies(r, linked, seen, out)?;
        }
        Ok(())
    }
}

/// Sample an edge curve from `vs` to `ve`.
fn sample_curve(curve: &Curve, vs: Vec3, ve: Vec3, same: bool, opts: &TessOptions) -> Vec<Vec3> {
    if let Curve::Line { .. } = curve {
        return vec![vs, ve];
    }
    if let Curve::Polyline(p) = curve {
        let mut pts = p.clone();
        if !same {
            pts.reverse();
        }
        pts[0] = vs;
        *pts.last_mut().unwrap() = ve;
        return pts;
    }
    let t0 = curve.param(vs);
    let mut t1 = curve.param(ve);
    let closed = (vs - ve).length() < 1e-9 * (1.0 + vs.length());
    if let Some(per) = curve.period() {
        if same {
            while t1 <= t0 + 1e-12 {
                t1 += per;
            }
            if !closed && t1 - t0 > per {
                t1 -= per;
            }
        } else {
            while t1 >= t0 - 1e-12 {
                t1 -= per;
            }
            if !closed && t0 - t1 > per {
                t1 += per;
            }
        }
    } else if closed {
        let (a, b) = curve.domain();
        let (s, e) = if same { (a, b) } else { (b, a) };
        return finish(curve, s, e, vs, ve, opts);
    }
    finish(curve, t0, t1, vs, ve, opts)
}

fn finish(curve: &Curve, t0: f64, t1: f64, vs: Vec3, ve: Vec3, opts: &TessOptions) -> Vec<Vec3> {
    let mut ts = vec![t0];
    match curve {
        Curve::Circle { r, .. } | Curve::Ellipse { a: r, .. } => {
            let r = match curve {
                Curve::Ellipse { a, b, .. } => a.max(*b),
                _ => *r,
            };
            let ang = if opts.chord_tolerance < r { 2.0 * (1.0 - opts.chord_tolerance / r).acos() } else { opts.max_angle };
            let n = ((t1 - t0).abs() / ang.min(opts.max_angle)).ceil().max(1.0) as usize;
            for i in 1..n {
                ts.push(t0 + (t1 - t0) * i as f64 / n as f64);
            }
        }
        Curve::Nurbs(nb) => {
            // uniform start, then adaptive bisection
            let n0 = (nb.spans() * 2).max(4);
            let mut base: Vec<f64> = (0..=n0).map(|i| t0 + (t1 - t0) * i as f64 / n0 as f64).collect();
            for _ in 0..12 {
                let mut next = vec![base[0]];
                let mut changed = false;
                for w in base.windows(2) {
                    let tm = 0.5 * (w[0] + w[1]);
                    let (pa, pb, pm) = (curve.eval(w[0]), curve.eval(w[1]), curve.eval(tm));
                    let chord = pb - pa;
                    let dev = (pm - (pa + pb) * 0.5).length();
                    let turn = {
                        let (d1, d2) = (pm - pa, pb - pm);
                        let c = d1.dot(d2) / (d1.length() * d2.length()).max(1e-300);
                        2.0 * c.clamp(-1.0, 1.0).acos()
                    };
                    if (dev > opts.chord_tolerance || turn > opts.max_angle) && chord.length() > 1e-9 {
                        next.push(tm);
                        changed = true;
                    }
                    next.push(w[1]);
                }
                base = next;
                if !changed {
                    break;
                }
            }
            ts.extend_from_slice(&base[1..base.len() - 1]);
        }
        _ => {}
    }
    let mut pts = vec![vs];
    pts.extend(ts[1..].iter().map(|t| curve.eval(*t)));
    pts.push(ve);
    pts
}

/// Triangulate planar polygon loops (outer + holes) by projecting on the
/// best-fit plane.
fn planar_face(loops: &[Vec<Vec3>]) -> Vec<[Vec3; 3]> {
    let Some(outer) = loops.iter().max_by(|a, b| poly_area(a).length().total_cmp(&poly_area(b).length())) else {
        return vec![];
    };
    let n = poly_area(outer);
    if n.length() == 0.0 || outer.len() < 3 {
        return vec![];
    }
    let n = n.normalized();
    let m = crate::math::Mat3::frame_z(n);
    let (ex, ey) = (m.col(0), m.col(1));
    let mut pts2 = Vec::new();
    let mut pts3 = Vec::new();
    let mut outers = Vec::new();
    let mut holes = Vec::new();
    for l in loops {
        if l.len() < 3 {
            continue;
        }
        let base = pts2.len();
        for p in l {
            pts2.push([p.dot(ex), p.dot(ey)]);
            pts3.push(*p);
        }
        let idx: Vec<usize> = (base..pts2.len()).collect();
        if tess::signed_area(&idx.iter().map(|i| pts2[*i]).collect::<Vec<_>>()) > 0.0 {
            outers.push(idx);
        } else {
            holes.push(idx);
        }
    }
    tess::triangulate_regions(&pts2, &outers, &holes).into_iter().map(|t| [pts3[t[0]], pts3[t[1]], pts3[t[2]]]).collect()
}

fn poly_area(l: &[Vec3]) -> Vec3 {
    let mut a = Vec3::ZERO;
    for i in 0..l.len() {
        a += l[i].cross(l[(i + 1) % l.len()]);
    }
    a * 0.5
}

/// Merge coincident vertices of a triangle soup.
fn weld(tris: &[[Vec3; 3]]) -> Mesh {
    let mut map: HashMap<[i64; 3], usize> = HashMap::new();
    let mut m = Mesh::default();
    let q = |x: f64| (x * 1e7).round() as i64;
    for t in tris {
        let mut idx = [0usize; 3];
        for (k, p) in t.iter().enumerate() {
            let key = [q(p.x), q(p.y), q(p.z)];
            idx[k] = *map.entry(key).or_insert_with(|| {
                m.vertices.push(*p);
                m.vertices.len() - 1
            });
        }
        if idx[0] != idx[1] && idx[1] != idx[2] && idx[0] != idx[2] {
            m.triangles.push(idx);
        }
    }
    m
}

/// Convert a parsed STEP file.
pub fn to_registry(f: &StepFile, opts: &StepOptions) -> Result<Converted<Registry>> {
    let mut rd = Reader { f, warnings: Vec::new(), edge_cache: HashMap::new(), unit_cache: HashMap::new(), body_cache: HashMap::new(), tess: opts.tess.clone() };

    // plain representation links (rep_1 <-> rep_2), excluding transforms
    let mut linked: HashMap<u64, Vec<u64>> = HashMap::new();
    for id in f.ids_of("SHAPE_REPRESENTATION_RELATIONSHIP") {
        let e = f.get(id)?;
        if e.is("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION") {
            continue;
        }
        let a = e.part("REPRESENTATION_RELATIONSHIP").or_else(|| e.part("SHAPE_REPRESENTATION_RELATIONSHIP")).unwrap_or(e.args());
        if let (Some(r1), Some(r2)) = (a.get(2).and_then(|p| p.as_ref()), a.get(3).and_then(|p| p.as_ref())) {
            linked.entry(r1).or_default().push(r2);
            linked.entry(r2).or_default().push(r1);
        }
    }

    // product definitions and their shape representations
    let mut pd_rep: HashMap<u64, u64> = HashMap::new();
    let mut pds_def: HashMap<u64, u64> = HashMap::new();
    for id in f.ids_of("PRODUCT_DEFINITION_SHAPE") {
        if let Some(d) = f.get(id)?.args().get(2).and_then(|p| p.as_ref()) {
            pds_def.insert(id, d);
        }
    }
    for id in f.ids_of("SHAPE_DEFINITION_REPRESENTATION") {
        let a = f.get(id)?.args();
        if let (Some(pds), Some(rep)) = (a.first().and_then(|p| p.as_ref()), a.get(1).and_then(|p| p.as_ref()))
            && let Some(def) = pds_def.get(&pds)
            && f.get(*def).is_ok_and(|e| e.name() == "PRODUCT_DEFINITION")
        {
            pd_rep.insert(*def, rep);
        }
    }

    let pd_name = |pd: u64| -> String {
        let name = (|| {
            let e = f.get(pd).ok()?;
            let pdf = f.get(e.args().get(2)?.as_ref()?).ok()?;
            let prod = f.get(pdf.args().get(2)?.as_ref()?).ok()?;
            let n = prod.args().get(1)?.as_str()?.to_string();
            if n.is_empty() { prod.args().first()?.as_str().map(str::to_string) } else { Some(n) }
        })();
        name.filter(|n| !n.trim().is_empty()).unwrap_or_else(|| format!("part{pd}"))
    };

    // assembly links: NAUO -> (parent PD, child PD, transform)
    let mut children: HashMap<u64, Vec<(u64, Affine)>> = HashMap::new();
    let mut is_child: HashSet<u64> = HashSet::new();
    let mut nauo_xf: HashMap<u64, Affine> = HashMap::new();
    for id in f.ids_of("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION") {
        let a = f.get(id)?.args();
        let (Some(rr), Some(pds)) = (a.first().and_then(|p| p.as_ref()), a.get(1).and_then(|p| p.as_ref())) else { continue };
        let Some(nauo) = pds_def.get(&pds).copied() else { continue };
        let ne = f.get(nauo)?;
        let child = ne.args().get(4).and_then(|p| p.as_ref()).unwrap_or(0);
        let rre = f.get(rr)?;
        let rel = rre.part("REPRESENTATION_RELATIONSHIP").unwrap_or(rre.args());
        let r1 = rel.get(2).and_then(|p| p.as_ref()).unwrap_or(0);
        let Some(op) = rre.part("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION").and_then(|p| p.first()).and_then(|p| p.as_ref()) else { continue };
        let ope = f.get(op)?;
        let child_rep = pd_rep.get(&child).copied();
        let child_is_r1 = match child_rep {
            Some(cr) => cr == r1 || linked.get(&cr).is_some_and(|l| l.contains(&r1)),
            None => true,
        };
        let xf = if ope.name() == "ITEM_DEFINED_TRANSFORMATION" {
            let oa = ope.args();
            let i1 = oa[2].as_ref().unwrap_or(0);
            let i2 = oa[3].as_ref().unwrap_or(0);
            let r2 = rel.get(3).and_then(|p| p.as_ref()).unwrap_or(0);
            let s1 = rd.rep_scale(r1);
            let s2 = rd.rep_scale(r2);
            let t1 = Geo { f, scale: s1 }.transformation(i1)?;
            let t2 = Geo { f, scale: s2 }.transformation(i2)?;
            if child_is_r1 { t2.compose(&t1.inverse()) } else { t1.compose(&t2.inverse()) }
        } else {
            let s = rd.rep_scale(r1);
            let t = Geo { f, scale: s }.transformation(op)?;
            if child_is_r1 { t } else { t.inverse() }
        };
        nauo_xf.insert(nauo, xf);
    }
    for nauo in f.ids_of("NEXT_ASSEMBLY_USAGE_OCCURRENCE") {
        let a = f.get(nauo)?.args();
        let (Some(parent), Some(child)) = (a.get(3).and_then(|p| p.as_ref()), a.get(4).and_then(|p| p.as_ref())) else { continue };
        let xf = nauo_xf.get(&nauo).copied().unwrap_or_else(|| {
            rd.warn(format!("STEP: no placement for assembly usage #{nauo}; using identity"));
            Affine::IDENTITY
        });
        children.entry(parent).or_default().push((child, xf));
        is_child.insert(child);
    }

    // build nodes
    let mut pds: Vec<u64> = f.ids_of("PRODUCT_DEFINITION");
    pds.retain(|p| pd_rep.contains_key(p) || children.contains_key(p));
    // labels: top-level products 0:1:1:i, components <parent>:j
    let mut labels: HashMap<u64, Vec<String>> = HashMap::new();
    {
        fn label(pd: u64, l: String, children: &HashMap<u64, Vec<(u64, Affine)>>, labels: &mut HashMap<u64, Vec<String>>, depth: usize) {
            if depth > 64 {
                return;
            }
            for (j, (c, _)) in children.get(&pd).into_iter().flatten().enumerate() {
                label(*c, format!("{l}:{}", j + 1), children, labels, depth + 1);
            }
            labels.entry(pd).or_default().push(l);
        }
        for (i, pd) in pds.iter().filter(|p| !is_child.contains(p)).enumerate() {
            label(*pd, format!("0:1:1:{}", i + 1), &children, &mut labels, 0);
        }
    }
    let mut nodes: Vec<Node> = Vec::new();
    let mut index: HashMap<u64, usize> = HashMap::new();
    for pd in &pds {
        index.insert(*pd, nodes.len());
        let name = pd_name(*pd);
        let labels = labels.remove(pd).unwrap_or_default();
        let skipped = opts.skip.iter().any(|k| *k == name || labels.contains(k));
        nodes.push(Node { name, labels, skipped, ..Default::default() });
    }
    // reps reached through an assembly's own links belong to children:
    // exclude child reps when collecting an assembly's bodies
    for pd in &pds {
        let k = index[pd];
        if nodes[k].skipped {
            continue;
        }
        let mut bodies = Vec::new();
        if let Some(rep) = pd_rep.get(pd) {
            let n = &nodes[k];
            let tess = std::iter::once(&n.name).chain(&n.labels).find_map(|key| opts.meshing.get(key)).cloned();
            if let Some(t) = &tess {
                rd.tess = t.clone();
                rd.edge_cache.clear();
                rd.body_cache.clear();
            }
            let seen: HashSet<u64> = children.get(pd).into_iter().flatten().filter_map(|(c, _)| pd_rep.get(c).copied()).collect();
            rd.rep_bodies(*rep, &linked, &mut seen.clone(), &mut bodies)?;
            if tess.is_some() {
                rd.tess = opts.tess.clone();
                rd.edge_cache.clear();
                rd.body_cache.clear();
            }
            // bodies with their own tessellation
            let nc = children.get(pd).map_or(0, |c| c.len());
            for b in 0..bodies.len() {
                let body_labels = body_labels(&nodes[k].labels, nc, b);
                if let Some(t) = body_labels.iter().find_map(|key| opts.meshing.get(key)) {
                    rd.tess = t.clone();
                    rd.edge_cache.clear();
                    rd.body_cache.clear();
                    let mut again = Vec::new();
                    rd.rep_bodies(*rep, &linked, &mut seen.clone(), &mut again)?;
                    if let Some(body) = again.into_iter().nth(b) {
                        bodies[b] = body;
                    }
                    rd.tess = opts.tess.clone();
                    rd.edge_cache.clear();
                    rd.body_cache.clear();
                }
            }
        }
        nodes[k].bodies = bodies;
        nodes[k].children = children.get(pd).into_iter().flatten().filter_map(|(c, x)| index.get(c).map(|i| (*i, *x))).collect();
    }
    let mut roots: Vec<usize> = pds.iter().filter(|p| !is_child.contains(p)).map(|p| index[p]).collect();
    if nodes.is_empty() {
        // no product structure: every solid in every representation
        let mut bodies = Vec::new();
        let mut seen = HashSet::new();
        for kind in ["ADVANCED_BREP_SHAPE_REPRESENTATION", "FACETED_BREP_SHAPE_REPRESENTATION", "MANIFOLD_SURFACE_SHAPE_REPRESENTATION", "SHAPE_REPRESENTATION"] {
            for rep in f.ids_of(kind) {
                rd.rep_bodies(rep, &HashMap::new(), &mut seen, &mut bodies)?;
            }
        }
        nodes.push(Node { name: "model".into(), labels: vec!["0:1:1:1".into()], bodies, ..Default::default() });
        roots = vec![0];
    }
    let mut warnings = std::mem::take(&mut rd.warnings);
    let reg = build_registry(&nodes, &roots, opts, &mut warnings)?;
    Ok(Converted { model: reg, warnings })
}

/// Labels of body `b` (from 0) of a product with labels `labels` and
/// `ncomponents` components.
fn body_labels(labels: &[String], ncomponents: usize, b: usize) -> Vec<String> {
    labels.iter().map(|l| format!("{l}:{}", ncomponents + b + 1)).collect()
}

fn build_registry(nodes: &[Node], roots: &[usize], opts: &StepOptions, warnings: &mut Vec<String>) -> Result<Registry> {
    let mut reg = Registry::new();
    let mut used: HashSet<String> = HashSet::new();
    let mut unique = |base: &str| -> String {
        let b = sanitize(base);
        let mut n = b.clone();
        let mut k = 1;
        while used.contains(&n) {
            n = format!("{b}_{k}");
            k += 1;
        }
        used.insert(n.clone());
        n
    };
    let mut ensure_mat = |reg: &mut Registry, m: &str| -> Result<()> {
        if !reg.materials.contains_key(m) {
            reg.add_material(Material::nist(m))?;
        }
        Ok(())
    };
    ensure_mat(&mut reg, &opts.world_material)?;
    // volume name per node (built bottom-up, memoised)
    let mut vol: Vec<Option<String>> = vec![None; nodes.len()];
    let mut bbox: Vec<Option<Aabb>> = vec![None; nodes.len()];
    #[allow(clippy::too_many_arguments)]
    fn build(
        k: usize,
        nodes: &[Node],
        reg: &mut Registry,
        vol: &mut Vec<Option<String>>,
        bbox: &mut Vec<Option<Aabb>>,
        unique: &mut dyn FnMut(&str) -> String,
        mat: &mut dyn FnMut(&mut Registry, &str) -> Result<()>,
        opts: &StepOptions,
        depth: usize,
        warnings: &mut Vec<String>,
    ) -> Result<()> {
        if vol[k].is_some() {
            return Ok(());
        }
        if depth > 64 {
            return Err(Error::Invalid("STEP: assembly structure is cyclic".into()));
        }
        let n = &nodes[k];
        let mut daughters: Vec<(String, Affine)> = Vec::new();
        let mut bb: Option<Aabb> = None;
        let mut skipped = false;
        for (bi, (bname, mesh)) in n.bodies.iter().enumerate() {
            let blabels = body_labels(&n.labels, n.children.len(), bi);
            if opts.skip.iter().any(|k| blabels.contains(k)) {
                skipped = true;
                continue;
            }
            let base = if n.bodies.len() == 1 || bname.trim().is_empty() {
                if n.bodies.len() == 1 { n.name.clone() } else { format!("{}_{bi}", n.name) }
            } else {
                bname.clone()
            };
            let lv = unique(&base);
            let solid = mesh_to_tessellated(reg, mesh, &format!("{lv}_solid"))?;
            let material = blabels
                .iter()
                .chain(std::iter::once(bname))
                .chain(std::iter::once(&n.name))
                .chain(&n.labels)
                .find_map(|key| opts.materials.get(key))
                .cloned()
                .unwrap_or_else(|| opts.material.clone());
            mat(reg, &material)?;
            reg.add_logical_volume(LogicalVolume::new(&lv, &solid, &material))?;
            if let Some((lo, hi)) = mesh.bounding_box() {
                let b = Aabb::new(lo, hi);
                bb = Some(bb.map_or(b, |x| x.union(&b)));
            }
            daughters.push((lv, Affine::IDENTITY));
        }
        for (c, xf) in &n.children {
            if nodes[*c].skipped {
                skipped = true;
                continue;
            }
            build(*c, nodes, reg, vol, bbox, unique, mat, opts, depth + 1, warnings)?;
            if let (Some(name), cb) = (&vol[*c], bbox[*c]) {
                daughters.push((name.clone(), *xf));
                if let Some(cb) = cb {
                    let b = Aabb::from_points(cb.corners().iter().map(|p| xf.apply(*p))).unwrap();
                    bb = Some(bb.map_or(b, |x| x.union(&b)));
                }
            }
        }
        if daughters.is_empty() {
            if !skipped {
                warnings.push(format!("STEP: product `{}` has no geometry", n.name));
            }
            return Ok(());
        }
        let name = if daughters.len() == 1 && n.children.is_empty() {
            daughters[0].0.clone()
        } else {
            let an = unique(&format!("{}_assembly", n.name));
            let mut av = AssemblyVolume::new(&an);
            for (i, (d, xf)) in daughters.iter().enumerate() {
                av.daughters.push(PhysicalVolume::new(&unique(&format!("{d}_pv{i}")), d, placement_from_affine(xf)));
            }
            reg.add_assembly(av)?;
            an
        };
        vol[k] = Some(name);
        bbox[k] = bb;
        Ok(())
    }
    for r in roots {
        build(*r, nodes, &mut reg, &mut vol, &mut bbox, &mut unique, &mut ensure_mat, opts, 0, warnings)?;
    }
    let mut world_bb: Option<Aabb> = None;
    for r in roots {
        if let Some(b) = bbox[*r] {
            world_bb = Some(world_bb.map_or(b, |x| x.union(&b)));
        }
    }
    let wb = world_bb.ok_or_else(|| Error::Invalid("STEP: no solid geometry found".into()))?;
    let c = wb.centre();
    let s = wb.size() + v3(2.0, 2.0, 2.0) * opts.world_margin;
    let wname = unique("world");
    reg.add_solid(Solid::box_(&format!("{wname}_solid"), 2.0 * (s.x / 2.0 + c.x.abs()), 2.0 * (s.y / 2.0 + c.y.abs()), 2.0 * (s.z / 2.0 + c.z.abs())))?;
    let mut world = LogicalVolume::new(&wname, &format!("{wname}_solid"), &opts.world_material);
    for r in roots {
        if let Some(v) = &vol[*r] {
            world.add_daughter(PhysicalVolume::new(&unique(&format!("{v}_pv")), v, crate::define::Placement::new()));
        }
    }
    reg.add_logical_volume(world)?;
    reg.set_world(&wname);
    Ok(reg)
}

// ------------------------------------------------------------------ writer

/// Write the meshes of all volumes below the world as a STEP AP214 file
/// of faceted B-reps (one body per placed volume, in world coordinates).
pub fn write_file(reg: &Registry, path: impl AsRef<Path>, opts: MeshOptions) -> Result<()> {
    let s = write_string(reg, opts)?;
    Ok(std::fs::write(path.as_ref(), s)?)
}

/// STEP text of the meshes of all volumes below the world.
pub fn write_string(reg: &Registry, opts: MeshOptions) -> Result<String> {
    let meshes = crate::analysis::scene_meshes(reg, reg.world_volume()?, None, true, opts)?;
    let bodies: Vec<(String, Mesh)> = meshes.into_iter().map(|m| (m.name.clone(), m.mesh)).collect();
    Ok(write_meshes(&bodies))
}

/// STEP text for named meshes (mm).
pub fn write_meshes(bodies: &[(String, Mesh)]) -> String {
    let mut w = StepWriter::default();
    let ctx = w.add(
        "(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#UNC)) GLOBAL_UNIT_ASSIGNED_CONTEXT((#MM,#RAD,#SR)) REPRESENTATION_CONTEXT('',''))"
            .to_string(),
    );
    let mm = w.add("(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.))".into());
    let rad = w.add("(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.))".into());
    let sr = w.add("(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT())".into());
    let unc = w.add(format!("UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-07),#{mm},'distance_accuracy_value','')"));
    w.lines[ctx - 1] = w.lines[ctx - 1].replace("#UNC", &format!("#{unc}")).replace("#MM", &format!("#{mm}")).replace("#RAD", &format!("#{rad}")).replace("#SR", &format!("#{sr}"));
    let app = w.add("APPLICATION_CONTEXT('automotive design')".into());
    w.add(format!("APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000,#{app})"));
    let pctx = w.add(format!("PRODUCT_CONTEXT('',#{app},'mechanical')"));
    let dctx = w.add(format!("PRODUCT_DEFINITION_CONTEXT('part definition',#{app},'design')"));
    let origin = w.add("CARTESIAN_POINT('',(0.,0.,0.))".into());
    let dz = w.add("DIRECTION('',(0.,0.,1.))".into());
    let dx = w.add("DIRECTION('',(1.,0.,0.))".into());
    let place = w.add(format!("AXIS2_PLACEMENT_3D('',#{origin},#{dz},#{dx})"));
    let mut items = vec![place];
    for (name, mesh) in bodies {
        let pts: Vec<usize> = mesh.vertices.iter().map(|p| w.add(format!("CARTESIAN_POINT('',({},{},{}))", real(p.x), real(p.y), real(p.z)))).collect();
        let mut faces = Vec::new();
        for t in &mesh.triangles {
            let lp = w.add(format!("POLY_LOOP('',(#{},#{},#{}))", pts[t[0]], pts[t[1]], pts[t[2]]));
            let b = w.add(format!("FACE_OUTER_BOUND('',#{lp},.T.)"));
            faces.push(w.add(format!("FACE('',(#{b}))")));
        }
        let shell = w.add(format!("CLOSED_SHELL('',({}))", join(&faces)));
        items.push(w.add(format!("FACETED_BREP('{}',#{shell})", escape(name))));
    }
    let rep = w.add(format!("FACETED_BREP_SHAPE_REPRESENTATION('',({}),#{ctx})", join(&items)));
    let prod = w.add(format!("PRODUCT('model','model','',(#{pctx}))"));
    let pdf = w.add(format!("PRODUCT_DEFINITION_FORMATION('','',#{prod})"));
    let pd = w.add(format!("PRODUCT_DEFINITION('design','',#{pdf},#{dctx})"));
    let pds = w.add(format!("PRODUCT_DEFINITION_SHAPE('','',#{pd})"));
    w.add(format!("SHAPE_DEFINITION_REPRESENTATION(#{pds},#{rep})"));
    let mut out = String::from(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('rsg4ometry faceted model'),'2;1');\nFILE_NAME('model.step','',(''),(''),'rsg4ometry','rsg4ometry','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));\nENDSEC;\nDATA;\n",
    );
    for (i, l) in w.lines.iter().enumerate() {
        out.push_str(&format!("#{}={};\n", i + 1, l));
    }
    out.push_str("ENDSEC;\nEND-ISO-10303-21;\n");
    out
}

#[derive(Default)]
struct StepWriter {
    lines: Vec<String>,
}

impl StepWriter {
    fn add(&mut self, s: String) -> usize {
        self.lines.push(s);
        self.lines.len()
    }
}

fn join(ids: &[usize]) -> String {
    ids.iter().map(|i| format!("#{i}")).collect::<Vec<_>>().join(",")
}

fn real(x: f64) -> String {
    let s = format!("{x:?}");
    match s.split_once('e') {
        Some((m, e)) if m.contains('.') => format!("{m}E{e}"),
        Some((m, e)) => format!("{m}.E{e}"),
        None if s.contains('.') => s,
        None => format!("{s}."),
    }
}

fn escape(s: &str) -> String {
    s.chars().filter(|c| c.is_ascii() && !c.is_ascii_control()).collect::<String>().replace('\'', "''").replace('\\', "\\\\")
}
