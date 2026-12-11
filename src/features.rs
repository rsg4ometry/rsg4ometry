//! Feature extraction from triangle meshes (pyg4ometry `features`).
//!
//! [`extract`] finds the sharp (feature), boundary and non-manifold edges of
//! a mesh, as VTK's `vtkFeatureEdges`, and splits them into connected
//! loops. For each loop it fits a plane and reports its centre, extent and
//! length ([`EdgeInfo`]). This is typically used to find the flanges or
//! end faces of CAD parts (e.g. the two end cuts of a bent beam pipe) so
//! that coordinate systems ([`CoordinateSystem::from_planes`]) and
//! cross-sections ([`cut`]) can be derived from them. Results can be
//! written to and read back from pyg4ometry's `.dat` format
//! ([`FeatureData`]).

use crate::error::{Error, Result};
use crate::math::{v3, Mat3, Vec3};
use crate::mesh::Mesh;
use crate::quadric::jacobi_eigen;
use std::collections::HashMap;
use std::fmt::Write as _;
use std::path::Path;

/// A line through `point` along `dir`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Line {
    pub point: Vec3,
    pub dir: Vec3,
}

impl Line {
    pub fn new(point: Vec3, dir: Vec3) -> Self {
        Line { point, dir }
    }
    pub fn eval(&self, t: f64) -> Vec3 {
        self.point + self.dir * t
    }
    /// Intersection point with a plane.
    pub fn intersect_plane(&self, p: &Plane) -> Vec3 {
        p.intersect_line(self)
    }
}

/// A plane through `point` with normal `normal`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Plane {
    pub point: Vec3,
    pub normal: Vec3,
}

impl Plane {
    pub fn new(point: Vec3, normal: Vec3) -> Self {
        Plane { point, normal }
    }
    /// Intersection point with a line.
    pub fn intersect_line(&self, l: &Line) -> Vec3 {
        let t = self.normal.dot(self.point - l.point) / self.normal.dot(l.dir);
        l.eval(t)
    }
    /// Intersection line with another plane (the point is the one closest
    /// to the origin).
    pub fn intersect_plane(&self, o: &Plane) -> Line {
        let (n1, n2) = (self.normal, o.normal);
        let d = n1.cross(n2).normalized();
        let (h1, h2) = (n1.dot(self.point), n2.dot(o.point));
        // minimum norm solution of [n1; n2] p = [h1; h2]
        let (a, b, c) = (n1.dot(n1), n1.dot(n2), n2.dot(n2));
        let det = a * c - b * b;
        let (c1, c2) = ((h1 * c - h2 * b) / det, (h2 * a - h1 * b) / det);
        Line::new(n1 * c1 + n2 * c2, d)
    }
    /// Angle between the normals (rad).
    pub fn angle_between(&self, o: &Plane) -> f64 {
        self.normal.dot(o.normal).clamp(-1.0, 1.0).acos()
    }
    fn values(&self) -> [f64; 6] {
        [self.point.x, self.point.y, self.point.z, self.normal.x, self.normal.y, self.normal.z]
    }
}

/// A right-handed coordinate system with origin and axes `e1`, `e2`,
/// `e3 = e1 × e2`. `rot` has the axes as columns.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CoordinateSystem {
    pub origin: Vec3,
    pub e1: Vec3,
    pub e2: Vec3,
    pub e3: Vec3,
    pub rot: Mat3,
    /// Distance from the origin to the first plane's point (set by
    /// [`CoordinateSystem::from_planes`]).
    pub dist: f64,
}

impl Default for CoordinateSystem {
    fn default() -> Self {
        CoordinateSystem::new(Vec3::ZERO, v3(1.0, 0.0, 0.0), v3(0.0, 1.0, 0.0))
    }
}

impl CoordinateSystem {
    pub fn new(origin: Vec3, e1: Vec3, e2: Vec3) -> Self {
        let e3 = e1.cross(e2);
        // best rotation taking the unit axes to (e1, e2, e3)
        let rot = nearest_rotation(Mat3::from_cols(e1, e2, e3));
        CoordinateSystem { origin, e1, e2, e3, rot, dist: 0.0 }
    }

    /// System with origin on the intersection line of `p1` and `p2`, where
    /// `p3` cuts it; `e1` points to `p1`'s point and `e2` along the line
    /// (pyg4ometry `makeFromPlanes`).
    pub fn from_planes(p1: &Plane, p2: &Plane, p3: &Plane) -> Self {
        let l = p1.intersect_plane(p2);
        let o = p3.intersect_line(&l);
        let e1 = p1.point - o;
        let dist = e1.length();
        let mut cs = CoordinateSystem::new(o, e1 * (1.0 / dist), l.dir);
        cs.dist = dist;
        cs
    }

    fn rotated(&self, rx: f64, ry: f64, rz: f64) -> Mat3 {
        // scipy Rotation.from_euler("xyz") (extrinsic), applied in the
        // local frame
        self.rot * (Mat3::rot_z(rz) * Mat3::rot_y(ry) * Mat3::rot_x(rx))
    }

    /// The system rotated about its own axes (pyg4ometry `coordinateSystem`).
    pub fn coordinate_system(&self, rx: f64, ry: f64, rz: f64) -> CoordinateSystem {
        let r = self.rotated(rx, ry, rz);
        let mut cs = CoordinateSystem::new(self.origin, r * v3(1.0, 0.0, 0.0), r * v3(0.0, 1.0, 0.0));
        cs.dist = self.dist;
        cs
    }

    /// Plane through the origin normal to the (rotated) third axis.
    pub fn plane(&self, rx: f64, ry: f64, rz: f64) -> Plane {
        Plane::new(self.origin, self.rotated(rx, ry, rz) * v3(0.0, 0.0, 1.0))
    }

    /// pyg4ometry `transform`: `rot⁻¹ · p + origin` for each point.
    pub fn transform(&self, points: &[Vec3]) -> Vec<Vec3> {
        let inv = self.rot.transpose();
        points.iter().map(|p| inv * *p + self.origin).collect()
    }

    /// Coordinates of a global point in this system.
    pub fn to_local(&self, p: Vec3) -> Vec3 {
        self.rot.transpose() * (p - self.origin)
    }
}

/// Closest proper rotation to `m` (polar decomposition by Newton
/// iteration), so slightly non-orthogonal axes still give a rotation.
fn nearest_rotation(m: Mat3) -> Mat3 {
    let mut r = m;
    if r.det().abs() < 1e-12 {
        return Mat3::IDENTITY;
    }
    for _ in 0..50 {
        let inv_t = r.inverse().transpose();
        let mut next = r;
        for i in 0..3 {
            for j in 0..3 {
                next.m[i][j] = 0.5 * (r.m[i][j] + inv_t.m[i][j]);
            }
        }
        let diff: f64 = (0..9).map(|k| (next.m[k / 3][k % 3] - r.m[k / 3][k % 3]).abs()).sum();
        r = next;
        if diff < 1e-15 {
            break;
        }
    }
    r
}

/// Geometric information on a connected set of edges.
#[derive(Clone, Debug, PartialEq)]
pub struct EdgeInfo {
    /// Mean of the unique points.
    pub centre: Vec3,
    /// Best-fit plane (point = foot of the perpendicular from the origin).
    pub plane: Plane,
    /// Sum of the distances of the points from the fitted plane.
    pub plane_quality: f64,
    /// Total length of the edges.
    pub circumference: f64,
    /// Extent of the points relative to the centre.
    pub max: Vec3,
    pub min: Vec3,
    pub range: Vec3,
    pub unique_points: Vec<Vec3>,
    /// Points relative to the centre, rotated so the plane is the xy plane
    /// (or transformed into a cutter's coordinate system).
    pub unique_points_xy: Vec<Vec3>,
}

/// A line segment.
pub type Segment = [Vec3; 2];

/// Feature information of the segments (pyg4ometry
/// `vtkPolydataEdgeInformation`).
pub fn edge_information(segments: &[Segment]) -> EdgeInfo {
    let mut unique: Vec<Vec3> = Vec::new();
    let mut seen: HashMap<(u64, u64, u64), ()> = HashMap::new();
    let mut circumference = 0.0;
    for s in segments {
        circumference += (s[1] - s[0]).length();
        for p in s {
            if seen.insert((p.x.to_bits(), p.y.to_bits(), p.z.to_bits()), ()).is_none() {
                unique.push(*p);
            }
        }
    }
    let n = unique.len().max(1) as f64;
    let centre = unique.iter().fold(Vec3::ZERO, |a, p| a + *p) * (1.0 / n);
    let centred: Vec<Vec3> = unique.iter().map(|p| *p - centre).collect();
    // plane normal: direction of least variance
    let mut cov = Mat3 { m: [[0.0; 3]; 3] };
    for p in &centred {
        let a = p.to_array();
        for i in 0..3 {
            for j in 0..3 {
                cov.m[i][j] += a[i] * a[j];
            }
        }
    }
    let (vals, vecs) = jacobi_eigen(&cov);
    let k = (0..3).min_by(|&a, &b| vals[a].total_cmp(&vals[b])).unwrap();
    let mut normal = vecs.col(k).normalized();
    if !normal.x.is_finite() {
        normal = v3(0.0, 0.0, 1.0);
    }
    // deterministic sign: largest component positive
    let a = normal.to_array();
    let big = (0..3).max_by(|&i, &j| a[i].abs().total_cmp(&a[j].abs())).unwrap();
    if a[big] < 0.0 {
        normal = -normal;
    }
    let plane = Plane::new(normal * normal.dot(centre), normal);
    let plane_quality = centred.iter().map(|p| p.dot(normal).abs()).sum();
    let (mut lo, mut hi) = (v3(f64::INFINITY, f64::INFINITY, f64::INFINITY), v3(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY));
    for p in &centred {
        lo = lo.min(*p);
        hi = hi.max(*p);
    }
    if centred.is_empty() {
        lo = Vec3::ZERO;
        hi = Vec3::ZERO;
    }
    // rotate the plane onto xy (as pyg4ometry: about n × z by asin|n × z|)
    let ez = v3(0.0, 0.0, 1.0);
    let er = normal.cross(ez);
    let en = er.length().min(1.0);
    let rot = if en != 0.0 { Mat3::axis_angle(er * (1.0 / en), en.asin()) } else { Mat3::IDENTITY };
    let xy = centred.iter().map(|p| rot * *p).collect();
    EdgeInfo {
        centre,
        plane,
        plane_quality,
        circumference,
        max: hi,
        min: lo,
        range: hi - lo,
        unique_points: unique,
        unique_points_xy: xy,
    }
}

/// Feature, boundary and non-manifold edges of a mesh. An edge shared by
/// two triangles is a feature edge when their normals differ by more than
/// `angle_deg` (VTK `vtkFeatureEdges` with `FeatureAngle = angle_deg`).
pub fn feature_edges(mesh: &Mesh, angle_deg: f64) -> Vec<Segment> {
    let normals: Vec<Option<Vec3>> = mesh
        .triangles
        .iter()
        .map(|t| {
            let [a, b, c] = t.map(|i| mesh.vertices[i]);
            let n = (b - a).cross(c - a);
            (n.length() > 0.0).then(|| n.normalized())
        })
        .collect();
    let mut edges: Vec<(usize, usize)> = Vec::new();
    let mut faces: HashMap<(usize, usize), Vec<usize>> = HashMap::new();
    for (k, t) in mesh.triangles.iter().enumerate() {
        for i in 0..3 {
            let (a, b) = (t[i], t[(i + 1) % 3]);
            let key = (a.min(b), a.max(b));
            let f = faces.entry(key).or_default();
            if f.is_empty() {
                edges.push(key);
            }
            f.push(k);
        }
    }
    let cos = angle_deg.to_radians().cos();
    edges
        .into_iter()
        .filter(|e| {
            let f = &faces[e];
            match f.len() {
                2 => match (normals[f[0]], normals[f[1]]) {
                    (Some(a), Some(b)) => a.dot(b) <= cos,
                    _ => false,
                },
                _ => true,
            }
        })
        .map(|(a, b)| [mesh.vertices[a], mesh.vertices[b]])
        .collect()
}

/// Split segments into connected sets (sharing end points), in order of
/// first appearance.
pub fn connected_segments(segments: &[Segment]) -> Vec<Vec<Segment>> {
    let key = |p: &Vec3| ((p.x * 1e9).round() as i64, (p.y * 1e9).round() as i64, (p.z * 1e9).round() as i64);
    let mut ids: HashMap<(i64, i64, i64), usize> = HashMap::new();
    let mut parent: Vec<usize> = Vec::new();
    fn find(p: &mut [usize], mut i: usize) -> usize {
        while p[i] != i {
            p[i] = p[p[i]];
            i = p[i];
        }
        i
    }
    let mut seg_pts = Vec::with_capacity(segments.len());
    for s in segments {
        let mut ab = [0; 2];
        for (k, p) in s.iter().enumerate() {
            let n = ids.len();
            ab[k] = *ids.entry(key(p)).or_insert_with(|| {
                parent.push(n);
                n
            });
        }
        let (ra, rb) = (find(&mut parent, ab[0]), find(&mut parent, ab[1]));
        if ra != rb {
            parent[ra.max(rb)] = ra.min(rb);
        }
        seg_pts.push(ab[0]);
    }
    let mut groups: Vec<Vec<Segment>> = Vec::new();
    let mut index: HashMap<usize, usize> = HashMap::new();
    for (s, p) in segments.iter().zip(seg_pts) {
        let r = find(&mut parent, p);
        let g = *index.entry(r).or_insert_with(|| {
            groups.push(Vec::new());
            groups.len() - 1
        });
        groups[g].push(*s);
    }
    groups
}

/// Intersection segments of a mesh with a plane (VTK `vtkCutter`).
pub fn cut(mesh: &Mesh, plane: &Plane) -> Vec<Segment> {
    let d: Vec<f64> = mesh.vertices.iter().map(|p| plane.normal.dot(*p - plane.point)).collect();
    let mut out = Vec::new();
    for t in &mesh.triangles {
        let mut pts: Vec<Vec3> = Vec::new();
        for i in 0..3 {
            let (a, b) = (t[i], t[(i + 1) % 3]);
            let (da, db) = (d[a], d[b]);
            if (da < 0.0 && db >= 0.0) || (da >= 0.0 && db < 0.0) {
                let s = da / (da - db);
                pts.push(mesh.vertices[a].lerp(mesh.vertices[b], s));
            }
        }
        if pts.len() == 2 && pts[0] != pts[1] {
            out.push([pts[0], pts[1]]);
        }
    }
    out
}

/// One cutting plane's result: the whole section and its connected parts.
#[derive(Clone, Debug, PartialEq)]
pub struct Cutter {
    pub info: EdgeInfo,
    pub features: Vec<EdgeInfo>,
}

/// Options of [`extract`].
#[derive(Clone, Debug, PartialEq)]
pub struct ExtractOptions {
    /// Feature angle (degrees).
    pub angle: f64,
    /// Planes of the coordinate systems at which the mesh is cut.
    pub planes: Vec<CoordinateSystem>,
}

impl Default for ExtractOptions {
    fn default() -> Self {
        ExtractOptions { angle: 89.0, planes: Vec::new() }
    }
}

/// Features and cuts of a mesh.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct FeatureData {
    pub features: Vec<EdgeInfo>,
    pub cutters: Vec<Cutter>,
}

/// Extract features from a mesh (pyg4ometry `features.extract`).
pub fn extract_mesh(mesh: &Mesh, opts: &ExtractOptions) -> FeatureData {
    let features = connected_segments(&feature_edges(mesh, opts.angle)).iter().map(|s| edge_information(s)).collect();
    let cutters = opts
        .planes
        .iter()
        .map(|cs| {
            let segs = cut(mesh, &cs.plane(0.0, 0.0, 0.0));
            let mut info = edge_information(&segs);
            info.unique_points_xy = cs.transform(&info.unique_points);
            let features = connected_segments(&segs)
                .iter()
                .map(|s| {
                    let mut i = edge_information(s);
                    i.unique_points_xy = cs.transform(&i.unique_points);
                    i
                })
                .collect();
            Cutter { info, features }
        })
        .collect();
    FeatureData { features, cutters }
}

/// Extract features from an STL file, optionally writing them to a `.dat`
/// file (pyg4ometry `features.extract`).
pub fn extract(stl: impl AsRef<Path>, opts: &ExtractOptions, output: Option<&Path>) -> Result<FeatureData> {
    let mesh = Mesh::read_stl_file(stl)?;
    let fd = extract_mesh(&mesh, opts);
    if let Some(o) = output {
        fd.write_file(o)?;
    }
    Ok(fd)
}

fn fmt_vals(s: &mut String, key: &str, vals: impl IntoIterator<Item = f64>) {
    s.push_str(key);
    s.push(':');
    for v in vals {
        let _ = write!(s, " {v:?}");
    }
    s.push_str(" \n");
}

fn write_info(s: &mut String, i: &EdgeInfo) {
    fmt_vals(s, "centre", i.centre.to_array());
    fmt_vals(s, "plane", i.plane.values());
    fmt_vals(s, "planeQuality", [i.plane_quality]);
    fmt_vals(s, "circumference", [i.circumference]);
    fmt_vals(s, "max", i.max.to_array());
    fmt_vals(s, "min", i.min.to_array());
    fmt_vals(s, "range", i.range.to_array());
    fmt_vals(s, "uniquepoints", i.unique_points.iter().flat_map(|p| p.to_array()));
    fmt_vals(s, "uniquepointsxy", i.unique_points_xy.iter().flat_map(|p| p.to_array()));
}

impl FeatureData {
    /// pyg4ometry's `.dat` feature file.
    pub fn to_dat(&self) -> String {
        let mut s = String::new();
        for f in &self.features {
            s.push_str("feature\n");
            write_info(&mut s, f);
        }
        for c in &self.cutters {
            s.push_str("cutter\n");
            write_info(&mut s, &c.info);
            for f in &c.features {
                s.push_str("cutter-feature \n");
                write_info(&mut s, f);
            }
        }
        s
    }

    pub fn write_file(&self, path: impl AsRef<Path>) -> Result<()> {
        Ok(std::fs::write(path, self.to_dat())?)
    }

    /// Read a `.dat` feature file (pyg4ometry `FeatureData.readFile`).
    pub fn read_file(path: impl AsRef<Path>) -> Result<FeatureData> {
        FeatureData::read_str(&std::fs::read_to_string(path)?)
    }

    pub fn read_str(text: &str) -> Result<FeatureData> {
        let mut lines = text.lines();
        let mut fd = FeatureData::default();
        let info = |lines: &mut std::str::Lines| -> Result<EdgeInfo> {
            let mut vals = |key: &str| -> Result<Vec<f64>> {
                let l = lines.next().ok_or_else(|| Error::Invalid(format!("feature file: missing `{key}`")))?;
                let mut it = l.split_whitespace();
                let k = it.next().unwrap_or("");
                if k.trim_end_matches(':') != key {
                    return Err(Error::Invalid(format!("feature file: expected `{key}`, found `{l}`")));
                }
                it.map(|v| v.parse::<f64>().map_err(|e| Error::Invalid(format!("feature file: `{v}`: {e}")))).collect()
            };
            let vec3 = |v: Vec<f64>| -> Result<Vec3> {
                if v.len() != 3 {
                    return Err(Error::Invalid("feature file: expected 3 values".into()));
                }
                Ok(v3(v[0], v[1], v[2]))
            };
            let points = |v: Vec<f64>| -> Vec<Vec3> { v.chunks_exact(3).map(|c| v3(c[0], c[1], c[2])).collect() };
            let centre = vec3(vals("centre")?)?;
            let p = vals("plane")?;
            if p.len() != 6 {
                return Err(Error::Invalid("feature file: plane needs 6 values".into()));
            }
            Ok(EdgeInfo {
                centre,
                plane: Plane::new(v3(p[0], p[1], p[2]), v3(p[3], p[4], p[5])),
                plane_quality: *vals("planeQuality")?.first().unwrap_or(&0.0),
                circumference: *vals("circumference")?.first().unwrap_or(&0.0),
                max: vec3(vals("max")?)?,
                min: vec3(vals("min")?)?,
                range: vec3(vals("range")?)?,
                unique_points: points(vals("uniquepoints")?),
                unique_points_xy: points(vals("uniquepointsxy")?),
            })
        };
        while let Some(l) = lines.next() {
            let l = l.trim();
            if l == "cutter-feature" {
                let i = info(&mut lines)?;
                fd.cutters.last_mut().ok_or_else(|| Error::Invalid("feature file: cutter-feature before cutter".into()))?.features.push(i);
            } else if l == "feature" {
                fd.features.push(info(&mut lines)?);
            } else if l == "cutter" {
                let i = info(&mut lines)?;
                fd.cutters.push(Cutter { info: i, features: Vec::new() });
            }
        }
        Ok(fd)
    }
}
