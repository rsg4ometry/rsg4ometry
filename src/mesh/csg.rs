//! Constructive solid geometry on polygon soups using BSP trees
//! (an iterative, arena-based port of the classic csg.js algorithm,
//! which is what pyg4ometry's `pycsg` backend implements).

use crate::math::{Affine, Vec3};

/// Tolerance for point/plane classification (mm).
pub const EPSILON: f64 = 1e-7;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Plane {
    pub normal: Vec3,
    pub w: f64,
}

impl Plane {
    pub fn from_points(a: Vec3, b: Vec3, c: Vec3) -> Option<Plane> {
        let n = (b - a).cross(c - a);
        let l = n.length();
        if l < 1e-300 || !l.is_finite() {
            return None;
        }
        let n = n / l;
        Some(Plane { normal: n, w: n.dot(a) })
    }
    fn flip(&mut self) {
        self.normal = -self.normal;
        self.w = -self.w;
    }
}

/// Convex planar polygon with outward-facing winding (counter-clockwise
/// seen from outside).
#[derive(Clone, Debug, PartialEq)]
pub struct Polygon {
    pub vertices: Vec<Vec3>,
    pub plane: Plane,
}

impl Polygon {
    /// Build a polygon; returns `None` for degenerate input.
    pub fn new(mut vertices: Vec<Vec3>) -> Option<Polygon> {
        // remove consecutive duplicates
        vertices.dedup_by(|a, b| (*a - *b).length() < 1e-12);
        while vertices.len() > 1 && (vertices[0] - *vertices.last().unwrap()).length() < 1e-12 {
            vertices.pop();
        }
        if vertices.len() < 3 {
            return None;
        }
        // Newell's method for a robust normal
        let mut n = Vec3::ZERO;
        for i in 0..vertices.len() {
            let a = vertices[i];
            let b = vertices[(i + 1) % vertices.len()];
            n += crate::math::v3((a.y - b.y) * (a.z + b.z), (a.z - b.z) * (a.x + b.x), (a.x - b.x) * (a.y + b.y));
        }
        let l = n.length();
        if l < 1e-14 || !l.is_finite() {
            return None;
        }
        let n = n / l;
        let c = vertices.iter().fold(Vec3::ZERO, |s, v| s + *v) / vertices.len() as f64;
        Some(Polygon { plane: Plane { normal: n, w: n.dot(c) }, vertices })
    }
    pub fn flip(&mut self) {
        self.vertices.reverse();
        self.plane.flip();
    }
    pub fn area(&self) -> f64 {
        let mut s = Vec3::ZERO;
        for i in 1..self.vertices.len() - 1 {
            s += (self.vertices[i] - self.vertices[0]).cross(self.vertices[i + 1] - self.vertices[0]);
        }
        0.5 * s.length()
    }
}

const COPLANAR: u8 = 0;
const FRONT: u8 = 1;
const BACK: u8 = 2;
const SPANNING: u8 = 3;

/// Split `poly` by `plane` into the four output lists.
fn split_polygon(
    plane: &Plane,
    poly: Polygon,
    cop_front: &mut Vec<Polygon>,
    cop_back: &mut Vec<Polygon>,
    front: &mut Vec<Polygon>,
    back: &mut Vec<Polygon>,
) {
    // A polygon is always coplanar with its own plane, even when (for
    // slivers with an imprecise normal) its vertices are not within
    // EPSILON of it; otherwise BSP construction can split it forever.
    if poly.plane == *plane {
        cop_front.push(poly);
        return;
    }
    let mut ptype = 0u8;
    let mut types = Vec::with_capacity(poly.vertices.len());
    for v in &poly.vertices {
        let t = plane.normal.dot(*v) - plane.w;
        let ty = if t < -EPSILON {
            BACK
        } else if t > EPSILON {
            FRONT
        } else {
            COPLANAR
        };
        ptype |= ty;
        types.push(ty);
    }
    match ptype {
        COPLANAR => {
            if plane.normal.dot(poly.plane.normal) > 0.0 {
                cop_front.push(poly)
            } else {
                cop_back.push(poly)
            }
        }
        FRONT => front.push(poly),
        BACK => back.push(poly),
        _ => {
            let n = poly.vertices.len();
            let mut f = Vec::with_capacity(n + 1);
            let mut b = Vec::with_capacity(n + 1);
            for i in 0..n {
                let j = (i + 1) % n;
                let (ti, tj) = (types[i], types[j]);
                let (vi, vj) = (poly.vertices[i], poly.vertices[j]);
                if ti != BACK {
                    f.push(vi);
                }
                if ti != FRONT {
                    b.push(vi);
                }
                if (ti | tj) == SPANNING {
                    let t = (plane.w - plane.normal.dot(vi)) / plane.normal.dot(vj - vi);
                    let v = vi.lerp(vj, t);
                    f.push(v);
                    b.push(v);
                }
            }
            if f.len() >= 3
                && let Some(mut p) = Polygon::new(f) {
                    p.plane = poly.plane;
                    front.push(p);
                }
            if b.len() >= 3
                && let Some(mut p) = Polygon::new(b) {
                    p.plane = poly.plane;
                    back.push(p);
                }
        }
    }
}

/// Convex polytope `{x : n·x < w for all planes} ∩ [lo, hi]`.
///
/// Returns the de-duplicated planes and the outward-oriented faces, each
/// tagged with the index of its plane (`None` for faces of the box), or
/// `None` if the polytope is empty or degenerate.
#[allow(clippy::type_complexity)]
pub fn convex_polytope(planes: &[Plane], lo: Vec3, hi: Vec3) -> Option<(Vec<Plane>, Vec<(Option<usize>, Vec<Vec3>)>)> {
    let mut uniq: Vec<Plane> = Vec::new();
    for p in planes {
        if !uniq.iter().any(|q| q.normal.dot(p.normal) > 1.0 - 1e-12 && (q.w - p.w).abs() < 1e-9 * (1.0 + p.w.abs())) {
            uniq.push(*p);
        }
    }
    let c = [
        lo,
        Vec3::new(hi.x, lo.y, lo.z),
        Vec3::new(hi.x, hi.y, lo.z),
        Vec3::new(lo.x, hi.y, lo.z),
        Vec3::new(lo.x, lo.y, hi.z),
        Vec3::new(hi.x, lo.y, hi.z),
        hi,
        Vec3::new(lo.x, hi.y, hi.z),
    ];
    let quads = [[0, 3, 2, 1], [4, 5, 6, 7], [0, 1, 5, 4], [2, 3, 7, 6], [1, 2, 6, 5], [0, 4, 7, 3]];
    let mut faces: Vec<(Option<usize>, Vec<Vec3>)> = quads.iter().map(|q| (None, q.iter().map(|&i| c[i]).collect())).collect();
    let scale = (hi - lo).length().max(1e-9);
    let eps = 1e-10 * scale;
    for (pi, p) in uniq.iter().enumerate() {
        let mut out = Vec::new();
        let mut cut: Vec<Vec3> = Vec::new();
        for (tag, poly) in &faces {
            let mut np = Vec::new();
            let k = poly.len();
            for i in 0..k {
                let (a, b) = (poly[i], poly[(i + 1) % k]);
                let (da, db) = (p.normal.dot(a) - p.w, p.normal.dot(b) - p.w);
                if da <= eps {
                    np.push(a);
                }
                if (da < -eps && db > eps) || (da > eps && db < -eps) {
                    let x = a + (b - a) * (da / (da - db));
                    np.push(x);
                    cut.push(x);
                } else if da.abs() <= eps {
                    cut.push(a);
                }
            }
            if np.len() >= 3 {
                out.push((*tag, np));
            }
        }
        if out.is_empty() {
            return None;
        }
        // cap polygon on the plane, counter-clockwise around the normal
        if cut.len() >= 3 {
            let cen = cut.iter().fold(Vec3::ZERO, |s, v| s + *v) * (1.0 / cut.len() as f64);
            let far = cut.iter().copied().max_by(|a, b| (*a - cen).length().total_cmp(&(*b - cen).length())).unwrap();
            if (far - cen).length() > eps {
                let u = (far - cen).normalized();
                let w = p.normal.cross(u);
                cut.sort_by(|a, b| {
                    let (x, y) = (*a - cen, *b - cen);
                    x.dot(w).atan2(x.dot(u)).total_cmp(&y.dot(w).atan2(y.dot(u)))
                });
                cut.dedup_by(|a, b| (*a - *b).length() < eps * 10.0);
                while cut.len() > 1 && (cut[0] - *cut.last().unwrap()).length() < eps * 10.0 {
                    cut.pop();
                }
                if cut.len() >= 3 {
                    out.push((Some(pi), cut));
                }
            }
        }
        faces = out;
    }
    let area = |poly: &[Vec3]| -> f64 {
        let mut s = Vec3::ZERO;
        for i in 1..poly.len().saturating_sub(1) {
            s += (poly[i] - poly[0]).cross(poly[i + 1] - poly[0]);
        }
        s.length() * 0.5
    };
    faces.retain(|(_, f)| area(f) > 1e-12 * scale * scale);
    if faces.len() < 4 {
        return None;
    }
    let o = faces[0].1[0];
    let vol: f64 = faces
        .iter()
        .map(|(_, f)| (1..f.len() - 1).map(|i| (f[0] - o).dot((f[i] - o).cross(f[i + 1] - o))).sum::<f64>())
        .sum::<f64>()
        / 6.0;
    if vol < 1e-9 * scale * scale * scale {
        return None;
    }
    Some((uniq, faces))
}

#[derive(Clone, Debug)]
struct Node {
    plane: Option<Plane>,
    front: Option<usize>,
    back: Option<usize>,
    polygons: Vec<Polygon>,
}

impl Node {
    fn empty() -> Node {
        Node { plane: None, front: None, back: None, polygons: Vec::new() }
    }
}

#[derive(Clone, Debug)]
struct Bsp {
    nodes: Vec<Node>,
}

impl Bsp {
    fn new(polys: Vec<Polygon>) -> Bsp {
        let mut b = Bsp { nodes: vec![Node::empty()] };
        b.build(polys);
        b
    }

    fn build(&mut self, polys: Vec<Polygon>) {
        if polys.is_empty() {
            return;
        }
        let mut stack = vec![(0usize, polys)];
        while let Some((idx, polys)) = stack.pop() {
            if polys.is_empty() {
                continue;
            }
            let plane = *self.nodes[idx].plane.get_or_insert(polys[0].plane);
            let (mut f, mut b) = (Vec::new(), Vec::new());
            let (mut cf, mut cb) = (Vec::new(), Vec::new());
            for p in polys {
                split_polygon(&plane, p, &mut cf, &mut cb, &mut f, &mut b);
            }
            self.nodes[idx].polygons.extend(cf);
            self.nodes[idx].polygons.extend(cb);
            if !f.is_empty() {
                let c = match self.nodes[idx].front {
                    Some(c) => c,
                    None => {
                        self.nodes.push(Node::empty());
                        let c = self.nodes.len() - 1;
                        self.nodes[idx].front = Some(c);
                        c
                    }
                };
                stack.push((c, f));
            }
            if !b.is_empty() {
                let c = match self.nodes[idx].back {
                    Some(c) => c,
                    None => {
                        self.nodes.push(Node::empty());
                        let c = self.nodes.len() - 1;
                        self.nodes[idx].back = Some(c);
                        c
                    }
                };
                stack.push((c, b));
            }
        }
    }

    fn invert(&mut self) {
        for n in &mut self.nodes {
            for p in &mut n.polygons {
                p.flip();
            }
            if let Some(p) = &mut n.plane {
                p.flip();
            }
            std::mem::swap(&mut n.front, &mut n.back);
        }
    }

    /// Remove the parts of `polys` that are inside this BSP.
    fn clip_polygons(&self, polys: Vec<Polygon>) -> Vec<Polygon> {
        let mut out = Vec::new();
        let mut stack = vec![(0usize, polys)];
        while let Some((idx, polys)) = stack.pop() {
            let node = &self.nodes[idx];
            let Some(plane) = node.plane else {
                out.extend(polys);
                continue;
            };
            let (mut f, mut b) = (Vec::new(), Vec::new());
            let (mut cf, mut cb) = (Vec::new(), Vec::new());
            for p in polys {
                split_polygon(&plane, p, &mut cf, &mut cb, &mut f, &mut b);
            }
            f.extend(cf);
            b.extend(cb);
            match node.front {
                Some(c) => stack.push((c, f)),
                None => out.extend(f),
            }
            if let Some(c) = node.back {
                stack.push((c, b));
            }
        }
        out
    }

    fn clip_to(&mut self, other: &Bsp) {
        for i in 0..self.nodes.len() {
            let polys = std::mem::take(&mut self.nodes[i].polygons);
            self.nodes[i].polygons = other.clip_polygons(polys);
        }
    }

    fn all_polygons(&self) -> Vec<Polygon> {
        self.nodes.iter().flat_map(|n| n.polygons.iter().cloned()).collect()
    }
}

/// A closed polygonal solid on which boolean operations can be applied.
/// Area-weighted centroid of triangles (the origin if they have no area).
pub fn surface_centroid(tris: impl Iterator<Item = [Vec3; 3]>) -> Vec3 {
    let (mut sum, mut area) = (Vec3::ZERO, 0.0);
    let mut first: Option<Vec3> = None;
    for [a, b, c] in tris {
        // relative to the first vertex, for precision far from the origin
        let o = *first.get_or_insert(a);
        let w = 0.5 * (b - a).cross(c - a).length();
        sum = sum + ((a - o) + (b - o) + (c - o)) * (w / 3.0);
        area += w;
    }
    match first {
        Some(o) if area > 0.0 => o + sum * (1.0 / area),
        Some(o) => o,
        None => Vec3::ZERO,
    }
}

#[derive(Clone, Debug, Default)]
pub struct Csg {
    pub polygons: Vec<Polygon>,
}

impl Csg {
    pub fn from_polygons(polygons: Vec<Polygon>) -> Csg {
        Csg { polygons }
    }
    /// Build from raw vertex loops (degenerate loops are skipped).
    pub fn from_loops(loops: Vec<Vec<Vec3>>) -> Csg {
        Csg { polygons: loops.into_iter().filter_map(Polygon::new).collect() }
    }
    /// Convex decomposition from the solid cells of a BSP tree built on
    /// the polygons. Each cell is the set `{x : n·x < w}` for all its
    /// planes (plane normals point out of the cell).
    pub fn convex_cells(&self) -> Vec<Vec<Plane>> {
        let mut out = Vec::new();
        if self.polygons.is_empty() {
            return out;
        }
        let mut stack: Vec<(Vec<Polygon>, Vec<Plane>)> = vec![(self.polygons.clone(), Vec::new())];
        while let Some((polys, path)) = stack.pop() {
            // splitter: fewest polygon splits, then best balance, among a
            // sample of candidate planes
            let n = polys.len();
            let step = (n / 32).max(1);
            let mut best = (usize::MAX, 0);
            for ci in (0..n).step_by(step) {
                let pl = polys[ci].plane;
                let (mut f, mut b, mut sp) = (0usize, 0usize, 0usize);
                for p in &polys {
                    let mut t = 0u8;
                    for v in &p.vertices {
                        let d = pl.normal.dot(*v) - pl.w;
                        t |= if d < -EPSILON { BACK } else if d > EPSILON { FRONT } else { COPLANAR };
                    }
                    match t {
                        FRONT => f += 1,
                        BACK => b += 1,
                        SPANNING => sp += 1,
                        _ => {}
                    }
                }
                let score = sp * 8 + f.abs_diff(b);
                if score < best.0 {
                    best = (score, ci);
                }
            }
            let plane = polys[best.1].plane;
            let (mut f, mut b, mut cf, mut cb) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
            for p in polys {
                split_polygon(&plane, p, &mut cf, &mut cb, &mut f, &mut b);
            }
            if !f.is_empty() {
                let mut fp = path.clone();
                let mut flipped = plane;
                flipped.flip();
                fp.push(flipped);
                stack.push((f, fp));
            }
            let mut bp = path;
            bp.push(plane);
            if b.is_empty() {
                out.push(bp);
            } else {
                stack.push((b, bp));
            }
        }
        out
    }

    pub fn is_empty(&self) -> bool {
        self.polygons.is_empty()
    }

    fn bbox_disjoint(&self, other: &Csg) -> bool {
        match (self.bounding_box(), other.bounding_box()) {
            (Some((a0, a1)), Some((b0, b1))) => {
                a1.x < b0.x - EPSILON
                    || b1.x < a0.x - EPSILON
                    || a1.y < b0.y - EPSILON
                    || b1.y < a0.y - EPSILON
                    || a1.z < b0.z - EPSILON
                    || b1.z < a0.z - EPSILON
            }
            _ => true,
        }
    }

    pub fn union(&self, other: &Csg) -> Csg {
        if self.is_empty() {
            return other.clone();
        }
        if other.is_empty() {
            return self.clone();
        }
        if self.bbox_disjoint(other) {
            let mut p = self.polygons.clone();
            p.extend(other.polygons.iter().cloned());
            return Csg { polygons: p };
        }
        let mut a = Bsp::new(self.polygons.clone());
        let mut b = Bsp::new(other.polygons.clone());
        a.clip_to(&b);
        b.clip_to(&a);
        b.invert();
        b.clip_to(&a);
        b.invert();
        a.build(b.all_polygons());
        Csg { polygons: a.all_polygons() }
    }

    pub fn subtract(&self, other: &Csg) -> Csg {
        if self.is_empty() || other.is_empty() || self.bbox_disjoint(other) {
            return self.clone();
        }
        let mut a = Bsp::new(self.polygons.clone());
        let mut b = Bsp::new(other.polygons.clone());
        a.invert();
        a.clip_to(&b);
        b.clip_to(&a);
        b.invert();
        b.clip_to(&a);
        b.invert();
        a.build(b.all_polygons());
        a.invert();
        Csg { polygons: a.all_polygons() }
    }

    pub fn intersect(&self, other: &Csg) -> Csg {
        if self.is_empty() || other.is_empty() || self.bbox_disjoint(other) {
            return Csg::default();
        }
        let mut a = Bsp::new(self.polygons.clone());
        let mut b = Bsp::new(other.polygons.clone());
        a.invert();
        b.clip_to(&a);
        b.invert();
        a.clip_to(&b);
        b.clip_to(&a);
        a.build(b.all_polygons());
        a.invert();
        Csg { polygons: a.all_polygons() }
    }

    /// Flip inside and outside.
    pub fn inverse(&self) -> Csg {
        let mut c = self.clone();
        c.polygons.iter_mut().for_each(|p| p.flip());
        c
    }

    /// Apply an affine transform (reflections flip the winding).
    ///
    /// Each polygon's plane is mapped exactly (normal by the inverse
    /// transpose, through the image of a point on the plane) rather than
    /// refitted to the moved vertices: for a sliver (such as the thin
    /// gaps left by the length safety of FLUKA conversions) a refitted
    /// normal can be off by 1e-7 rad, and the plane, used as a BSP
    /// splitter, then misclassifies geometry metres away.
    pub fn transformed(&self, t: &Affine) -> Csg {
        let flip = t.is_reflection();
        let normal_map = (t.m.det().abs() > 1e-300).then(|| t.m.inverse().transpose());
        let polygons = self
            .polygons
            .iter()
            .filter_map(|p| {
                let mut v: Vec<Vec3> = p.vertices.iter().map(|v| t.apply(*v)).collect();
                if flip {
                    v.reverse();
                }
                let mut q = Polygon::new(v)?;
                if let Some(nm) = &normal_map {
                    let n = *nm * p.plane.normal;
                    let l = n.length();
                    if l > 0.0 && l.is_finite() {
                        let n = n / l;
                        q.plane = Plane { normal: n, w: n.dot(t.apply(p.plane.normal * p.plane.w)) };
                    }
                }
                Some(q)
            })
            .collect();
        Csg { polygons }
    }

    /// Enclosed volume (divergence theorem).
    ///
    /// Measured from the area-weighted centroid of the surface rather
    /// than the origin: the same for a closed surface, but more precise
    /// far from the origin, and a stray flat piece (such as a coplanar
    /// face left by a boolean of touching solids) counts as nothing
    /// instead of by its distance from the origin.
    pub fn volume(&self) -> f64 {
        let tris = || self.polygons.iter().flat_map(|p| (1..p.vertices.len() - 1).map(move |i| [p.vertices[0], p.vertices[i], p.vertices[i + 1]]));
        let c = surface_centroid(tris());
        tris().map(|[a, b, d]| (a - c).dot((b - c).cross(d - c))).sum::<f64>() / 6.0
    }

    pub fn area(&self) -> f64 {
        self.polygons.iter().map(|p| p.area()).sum()
    }

    pub fn bounding_box(&self) -> Option<(Vec3, Vec3)> {
        let mut it = self.polygons.iter().flat_map(|p| p.vertices.iter());
        let first = *it.next()?;
        Some(it.fold((first, first), |(lo, hi), v| (lo.min(*v), hi.max(*v))))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::{v3, Mat3};

    /// Axis-aligned box from `lo` to `hi` (outward faces).
    pub(crate) fn cuboid(lo: Vec3, hi: Vec3) -> Csg {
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

    /// Transforming keeps a polygon's plane exact: refitted to the moved
    /// vertices, the plane of a sliver tilts, and as a BSP splitter it
    /// then misclassifies geometry far away (phantom overlaps of FLUKA
    /// regions).
    #[test]
    fn transformed_keeps_sliver_planes_exact() {
        // 2 nm x 60 m sliver in the plane z = 0 (normal +z)
        let sliver = Csg::from_loops(vec![vec![v3(0.0, 0.0, 0.0), v3(6.0e4, 0.0, 0.0), v3(6.0e4, 2.0e-6, 0.0), v3(0.0, 2.0e-6, 0.0)]]);
        let t = Affine { m: Mat3::rot_z(0.3) * Mat3::rot_x(0.011), t: v3(-3.5e4, 5.7e3, 6.5e5) };
        let p = &sliver.transformed(&t).polygons[0];
        let n = (t.m * v3(0.0, 0.0, 1.0)).normalized();
        assert!((p.plane.normal - n).length() < 1e-14, "{:?}", p.plane.normal - n);
        assert!((p.plane.w - n.dot(t.t)).abs() < 1e-9);
        // a point 50 km along the plane stays on it
        let far = t.apply(v3(5.0e7, 1.0e-6, 0.0));
        assert!((p.plane.normal.dot(far) - p.plane.w).abs() < EPSILON);
    }

    #[test]
    fn volume_far_from_origin() {
        // a closed box: exact, wherever it is
        for o in [v3(0.0, 0.0, 0.0), v3(-4.0e4, 2.0e4, 8.0e5)] {
            let b = cuboid(o, o + v3(10.0, 20.0, 30.0));
            assert!((b.volume() - 6000.0).abs() < 1e-6, "{}", b.volume());
        }
        // a lone flat face (what a boolean of touching solids can leave)
        // encloses nothing; measured from the origin it counted as
        // distance x area / 3 (here 2.7e12 mm3)
        let sheet = Csg::from_loops(vec![vec![v3(0.0, 0.0, 8.0e5), v3(1.0e4, 0.0, 8.0e5), v3(1.0e4, 1.0e3, 8.0e5), v3(0.0, 1.0e3, 8.0e5)]]);
        assert!(sheet.volume().abs() < 1e-3, "{}", sheet.volume());
        assert!(crate::mesh::Mesh::from_csg(&sheet).volume().abs() < 1e-3);
    }
}
