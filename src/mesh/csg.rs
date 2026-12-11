//! Constructive solid geometry on polygon soups using BSP trees
//! (an iterative, arena-based port of the classic csg.js algorithm,
//! which is what pyg4ometry's `pycsg` backend implements).

use crate::math::{Affine, Vec3};

/// Tolerance for point/plane classification (mm).
pub const EPSILON: f64 = 1e-5;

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
    pub fn transformed(&self, t: &Affine) -> Csg {
        let flip = t.is_reflection();
        let polygons = self
            .polygons
            .iter()
            .filter_map(|p| {
                let mut v: Vec<Vec3> = p.vertices.iter().map(|v| t.apply(*v)).collect();
                if flip {
                    v.reverse();
                }
                Polygon::new(v)
            })
            .collect();
        Csg { polygons }
    }

    /// Enclosed volume (divergence theorem).
    pub fn volume(&self) -> f64 {
        let mut vol = 0.0;
        for p in &self.polygons {
            let v0 = p.vertices[0];
            for i in 1..p.vertices.len() - 1 {
                vol += v0.dot(p.vertices[i].cross(p.vertices[i + 1]));
            }
        }
        vol / 6.0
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
