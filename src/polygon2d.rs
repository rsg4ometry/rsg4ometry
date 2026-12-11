//! Planar polygons: boolean operations, triangulation and convex
//! decomposition (the parts of pyg4ometry's pycgal `Polygon_2`,
//! `Polygon_with_holes_2`, `CGAL.join/intersection/difference` and
//! `PolygonProcessing.decomposePolygon2d(WithHoles)` that it uses).
//!
//! Outer boundaries are counter-clockwise and holes clockwise. Boolean
//! operations use a 2D BSP tree of boundary segments (the planar version
//! of the csg.js algorithm of [`crate::mesh::Csg`]).

pub type Point2 = [f64; 2];

fn sub(a: Point2, b: Point2) -> Point2 {
    [a[0] - b[0], a[1] - b[1]]
}

fn cross(a: Point2, b: Point2) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}

fn dist2(a: Point2, b: Point2) -> f64 {
    let d = sub(a, b);
    d[0] * d[0] + d[1] * d[1]
}

/// Signed area (positive for counter-clockwise), shoelace formula.
pub fn signed_area(p: &[Point2]) -> f64 {
    let n = p.len();
    (0..n).map(|i| cross(p[i], p[(i + 1) % n])).sum::<f64>() / 2.0
}

/// Point in polygon (even-odd rule; boundary points are undetermined).
pub fn contains(poly: &[Point2], q: Point2) -> bool {
    let mut inside = false;
    let n = poly.len();
    let mut j = n.wrapping_sub(1);
    for i in 0..n {
        let (a, b) = (poly[i], poly[j]);
        if (a[1] > q[1]) != (b[1] > q[1]) && q[0] < (b[0] - a[0]) * (q[1] - a[1]) / (b[1] - a[1]) + a[0] {
            inside = !inside;
        }
        j = i;
    }
    inside
}

/// The polygon counter-clockwise.
pub fn ccw(p: &[Point2]) -> Vec<Point2> {
    let mut v = p.to_vec();
    if signed_area(&v) < 0.0 {
        v.reverse();
    }
    v
}

/// Is the (counter-clockwise) polygon convex?
pub fn is_convex(p: &[Point2]) -> bool {
    let n = p.len();
    let scale = p.iter().fold(0.0f64, |m, q| m.max(q[0].abs()).max(q[1].abs())).max(1.0);
    let eps = 1e-12 * scale * scale;
    (0..n).all(|i| cross(sub(p[(i + 1) % n], p[i]), sub(p[(i + 2) % n], p[(i + 1) % n])) >= -eps)
}

/// Remove repeated and collinear vertices.
pub fn simplify(p: &[Point2]) -> Vec<Point2> {
    let scale = p.iter().fold(0.0f64, |m, q| m.max(q[0].abs()).max(q[1].abs())).max(1.0);
    let eps = 1e-12 * scale;
    let mut v: Vec<Point2> = vec![];
    for q in p {
        if v.last().is_none_or(|l| dist2(*l, *q) > eps * eps) {
            v.push(*q);
        }
    }
    while v.len() > 1 && dist2(v[0], *v.last().unwrap()) <= eps * eps {
        v.pop();
    }
    let mut changed = true;
    while changed && v.len() > 3 {
        changed = false;
        for i in 0..v.len() {
            let n = v.len();
            let (a, b, c) = (v[(i + n - 1) % n], v[i], v[(i + 1) % n]);
            let ab = sub(b, a);
            let bc = sub(c, b);
            let len = (dist2(a, b).sqrt() * dist2(b, c).sqrt()).max(1e-300);
            if cross(ab, bc).abs() / len < 1e-12 && ab[0] * bc[0] + ab[1] * bc[1] > 0.0 {
                v.remove(i);
                changed = true;
                break;
            }
        }
    }
    v
}

/// A polygon with holes (outer counter-clockwise, holes clockwise).
#[derive(Clone, Debug, PartialEq)]
pub struct PolygonWithHoles {
    pub outer: Vec<Point2>,
    pub holes: Vec<Vec<Point2>>,
}

impl PolygonWithHoles {
    pub fn new(outer: &[Point2]) -> PolygonWithHoles {
        PolygonWithHoles { outer: ccw(outer), holes: vec![] }
    }

    pub fn with_holes(outer: &[Point2], holes: &[Vec<Point2>]) -> PolygonWithHoles {
        let holes = holes
            .iter()
            .map(|h| {
                let mut h = ccw(h);
                h.reverse();
                h
            })
            .collect();
        PolygonWithHoles { outer: ccw(outer), holes }
    }

    pub fn area(&self) -> f64 {
        signed_area(&self.outer) + self.holes.iter().map(|h| signed_area(h)).sum::<f64>()
    }

    pub fn contains(&self, q: Point2) -> bool {
        contains(&self.outer, q) && !self.holes.iter().any(|h| contains(h, q))
    }

    fn segments(&self) -> Vec<Segment> {
        std::iter::once(&self.outer).chain(&self.holes).flat_map(|l| loop_segments(l)).collect()
    }
}

// ------------------------------------------------------------------ BSP

const EPS: f64 = 1e-9;

#[derive(Clone, Copy, Debug)]
struct Line {
    n: Point2,
    w: f64,
}

impl Line {
    fn from_points(a: Point2, b: Point2) -> Line {
        let d = sub(b, a);
        let l = (d[0] * d[0] + d[1] * d[1]).sqrt();
        // outward normal of a counter-clockwise boundary
        let n = [d[1] / l, -d[0] / l];
        Line { n, w: n[0] * a[0] + n[1] * a[1] }
    }
    fn flip(&mut self) {
        self.n = [-self.n[0], -self.n[1]];
        self.w = -self.w;
    }
    fn dist(&self, p: Point2) -> f64 {
        self.n[0] * p[0] + self.n[1] * p[1] - self.w
    }
}

#[derive(Clone, Copy, Debug)]
struct Segment {
    a: Point2,
    b: Point2,
    line: Line,
}

impl Segment {
    fn new(a: Point2, b: Point2) -> Segment {
        Segment { a, b, line: Line::from_points(a, b) }
    }
    fn flip(&mut self) {
        std::mem::swap(&mut self.a, &mut self.b);
        self.line.flip();
    }
}

fn loop_segments(l: &[Point2]) -> Vec<Segment> {
    let l = simplify(l);
    let n = l.len();
    if n < 3 {
        return vec![];
    }
    (0..n).map(|i| Segment::new(l[i], l[(i + 1) % n])).collect()
}

/// Split `s` by `line` into coplanar-front, coplanar-back, front and back.
fn split(line: &Line, s: Segment, cf: &mut Vec<Segment>, cb: &mut Vec<Segment>, f: &mut Vec<Segment>, b: &mut Vec<Segment>) {
    let (da, db) = (line.dist(s.a), line.dist(s.b));
    let ta = if da < -EPS { 2 } else if da > EPS { 1 } else { 0 };
    let tb = if db < -EPS { 2 } else if db > EPS { 1 } else { 0 };
    match ta | tb {
        0 => {
            if line.n[0] * s.line.n[0] + line.n[1] * s.line.n[1] > 0.0 {
                cf.push(s)
            } else {
                cb.push(s)
            }
        }
        1 => f.push(s),
        2 => b.push(s),
        _ => {
            let t = da / (da - db);
            let m = [s.a[0] + t * (s.b[0] - s.a[0]), s.a[1] + t * (s.b[1] - s.a[1])];
            let (s1, s2) = (Segment { a: s.a, b: m, line: s.line }, Segment { a: m, b: s.b, line: s.line });
            if ta == 1 {
                f.push(s1);
                b.push(s2);
            } else {
                b.push(s1);
                f.push(s2);
            }
        }
    }
}

#[derive(Default)]
struct Node {
    line: Option<Line>,
    front: Option<Box<Node>>,
    back: Option<Box<Node>>,
    segs: Vec<Segment>,
}

impl Node {
    fn new(segs: Vec<Segment>) -> Node {
        let mut n = Node::default();
        n.build(segs);
        n
    }
    fn invert(&mut self) {
        for s in &mut self.segs {
            s.flip();
        }
        if let Some(l) = &mut self.line {
            l.flip();
        }
        if let Some(f) = &mut self.front {
            f.invert();
        }
        if let Some(b) = &mut self.back {
            b.invert();
        }
        std::mem::swap(&mut self.front, &mut self.back);
    }
    fn clip_segments(&self, segs: Vec<Segment>) -> Vec<Segment> {
        let Some(line) = self.line else { return segs };
        let (mut f, mut b) = (vec![], vec![]);
        for s in segs {
            let (mut cf, mut cb) = (vec![], vec![]);
            split(&line, s, &mut cf, &mut cb, &mut f, &mut b);
            f.extend(cf);
            b.extend(cb);
        }
        let f = match &self.front {
            Some(n) => n.clip_segments(f),
            None => f,
        };
        let b = match &self.back {
            Some(n) => n.clip_segments(b),
            None => vec![],
        };
        f.into_iter().chain(b).collect()
    }
    fn clip_to(&mut self, other: &Node) {
        self.segs = other.clip_segments(std::mem::take(&mut self.segs));
        if let Some(f) = &mut self.front {
            f.clip_to(other);
        }
        if let Some(b) = &mut self.back {
            b.clip_to(other);
        }
    }
    fn all(&self) -> Vec<Segment> {
        let mut v = self.segs.clone();
        if let Some(f) = &self.front {
            v.extend(f.all());
        }
        if let Some(b) = &self.back {
            v.extend(b.all());
        }
        v
    }
    fn build(&mut self, segs: Vec<Segment>) {
        if segs.is_empty() {
            return;
        }
        let line = *self.line.get_or_insert(segs[0].line);
        let (mut f, mut b) = (vec![], vec![]);
        for s in segs {
            let (mut cf, mut cb) = (vec![], vec![]);
            split(&line, s, &mut cf, &mut cb, &mut f, &mut b);
            self.segs.extend(cf);
            self.segs.extend(cb);
        }
        if !f.is_empty() {
            self.front.get_or_insert_with(Default::default).build(f);
        }
        if !b.is_empty() {
            self.back.get_or_insert_with(Default::default).build(b);
        }
    }
}

/// Chain boundary segments into closed loops and sort them into polygons
/// with holes.
fn assemble(segs: Vec<Segment>) -> Vec<PolygonWithHoles> {
    let segs: Vec<Segment> = segs.into_iter().filter(|s| dist2(s.a, s.b) > 1e-24).collect();
    let scale = segs.iter().fold(0.0f64, |m, s| m.max(s.a[0].abs()).max(s.a[1].abs())).max(1.0);
    let tol2 = (1e-8 * scale).powi(2);
    let mut used = vec![false; segs.len()];
    let mut loops: Vec<Vec<Point2>> = vec![];
    for i in 0..segs.len() {
        if used[i] {
            continue;
        }
        used[i] = true;
        let start = segs[i].a;
        let mut pts = vec![segs[i].a];
        let mut end = segs[i].b;
        while dist2(end, start) > tol2 {
            // the unused segment starting nearest to `end`
            let next = (0..segs.len()).filter(|&j| !used[j]).min_by(|&x, &y| dist2(segs[x].a, end).total_cmp(&dist2(segs[y].a, end)));
            match next {
                Some(j) if dist2(segs[j].a, end) <= tol2 * 1e4 => {
                    used[j] = true;
                    pts.push(segs[j].a);
                    end = segs[j].b;
                }
                _ => break,
            }
        }
        let l = simplify(&pts);
        if l.len() >= 3 && signed_area(&l).abs() > 1e-18 * scale * scale {
            loops.push(l);
        }
    }
    let (outers, holes): (Vec<_>, Vec<_>) = loops.into_iter().partition(|l| signed_area(l) > 0.0);
    let mut out: Vec<PolygonWithHoles> = outers.into_iter().map(|o| PolygonWithHoles { outer: o, holes: vec![] }).collect();
    for h in holes {
        // the smallest outer boundary around the hole
        let probe = interior_point(&h);
        let k = (0..out.len()).filter(|&k| contains(&out[k].outer, probe)).min_by(|&x, &y| signed_area(&out[x].outer).total_cmp(&signed_area(&out[y].outer)));
        if let Some(k) = k {
            out[k].holes.push(h);
        }
    }
    out
}

/// A point strictly inside the region next to the loop's first edge (to
/// its left for a counter-clockwise loop, inside a clockwise hole too).
fn interior_point(l: &[Point2]) -> Point2 {
    let (a, b) = (l[0], l[1]);
    let m = [(a[0] + b[0]) / 2.0, (a[1] + b[1]) / 2.0];
    let d = sub(b, a);
    let len = (d[0] * d[0] + d[1] * d[1]).sqrt();
    // inward for counter-clockwise, outward (into the hole) for clockwise:
    // to the right of a clockwise hole edge is inside the hole
    let s = if signed_area(l) > 0.0 { 1.0 } else { -1.0 };
    let e = 1e-6 * len;
    [m[0] - s * d[1] / len * e, m[1] + s * d[0] / len * e]
}

fn segments_of(p: &[PolygonWithHoles]) -> Vec<Segment> {
    p.iter().flat_map(|q| q.segments()).collect()
}

/// Union of two sets of polygons (CGAL `join`).
pub fn union(a: &[PolygonWithHoles], b: &[PolygonWithHoles]) -> Vec<PolygonWithHoles> {
    let (mut a, mut b) = (Node::new(segments_of(a)), Node::new(segments_of(b)));
    a.clip_to(&b);
    b.clip_to(&a);
    b.invert();
    b.clip_to(&a);
    b.invert();
    a.build(b.all());
    assemble(a.all())
}

/// Intersection of two sets of polygons.
pub fn intersection(a: &[PolygonWithHoles], b: &[PolygonWithHoles]) -> Vec<PolygonWithHoles> {
    let (mut a, mut b) = (Node::new(segments_of(a)), Node::new(segments_of(b)));
    a.invert();
    b.clip_to(&a);
    b.invert();
    a.clip_to(&b);
    b.clip_to(&a);
    a.build(b.all());
    a.invert();
    assemble(a.all())
}

/// Difference `a - b`.
pub fn difference(a: &[PolygonWithHoles], b: &[PolygonWithHoles]) -> Vec<PolygonWithHoles> {
    let (mut a, mut b) = (Node::new(segments_of(a)), Node::new(segments_of(b)));
    a.invert();
    a.clip_to(&b);
    b.clip_to(&a);
    b.invert();
    b.clip_to(&a);
    b.invert();
    a.build(b.all());
    a.invert();
    assemble(a.all())
}

// ------------------------------------------------------------------ triangulation

fn segments_cross(p1: Point2, p2: Point2, q1: Point2, q2: Point2) -> bool {
    let d1 = cross(sub(q2, q1), sub(p1, q1));
    let d2 = cross(sub(q2, q1), sub(p2, q1));
    let d3 = cross(sub(p2, p1), sub(q1, p1));
    let d4 = cross(sub(p2, p1), sub(q2, p1));
    ((d1 > 0.0 && d2 < 0.0) || (d1 < 0.0 && d2 > 0.0)) && ((d3 > 0.0 && d4 < 0.0) || (d3 < 0.0 && d4 > 0.0))
}

/// One counter-clockwise loop with the holes joined in by bridge edges.
fn bridge_holes(p: &PolygonWithHoles) -> Vec<Point2> {
    let mut outer = simplify(&ccw(&p.outer));
    let mut holes: Vec<Vec<Point2>> = p
        .holes
        .iter()
        .map(|h| {
            let mut h = simplify(&ccw(h));
            h.reverse();
            h
        })
        .collect();
    // rightmost holes first
    holes.sort_by(|a, b| {
        let ma = a.iter().map(|q| q[0]).fold(f64::MIN, f64::max);
        let mb = b.iter().map(|q| q[0]).fold(f64::MIN, f64::max);
        mb.total_cmp(&ma)
    });
    for (hi, h) in holes.iter().enumerate() {
        let others: Vec<&Vec<Point2>> = holes.iter().skip(hi + 1).collect();
        // the closest (hole vertex, outer vertex) pair joined by a segment
        // crossing no edge
        let mut best: Option<(f64, usize, usize)> = None;
        for (i, &m) in h.iter().enumerate() {
            for (j, &q) in outer.iter().enumerate() {
                let d = dist2(m, q);
                if best.is_some_and(|b| b.0 <= d) {
                    continue;
                }
                let blocked = std::iter::once(&outer).chain(others.iter().copied()).chain(std::iter::once(h)).any(|l| {
                    let n = l.len();
                    (0..n).any(|k| segments_cross(m, q, l[k], l[(k + 1) % n]))
                });
                // the bridge must leave q into the polygon interior
                let n = outer.len();
                let (prev, next) = (outer[(j + n - 1) % n], outer[(j + 1) % n]);
                let inside_cone = {
                    let (e1, e2, v) = (sub(prev, q), sub(next, q), sub(m, q));
                    if cross(sub(q, prev), sub(next, q)) >= 0.0 {
                        cross(e2, v) > 0.0 && cross(v, e1) > 0.0
                    } else {
                        !(cross(e1, v) >= 0.0 && cross(v, e2) >= 0.0)
                    }
                };
                if !blocked && inside_cone {
                    best = Some((d, i, j));
                }
            }
        }
        let Some((_, i, j)) = best else { continue };
        let mut v = outer[..=j].to_vec();
        v.extend(h[i..].iter().chain(&h[..=i]));
        v.extend(outer[j..].iter());
        outer = v;
    }
    outer
}

fn point_in_triangle(p: Point2, a: Point2, b: Point2, c: Point2) -> bool {
    cross(sub(b, a), sub(p, a)) >= 0.0 && cross(sub(c, b), sub(p, b)) >= 0.0 && cross(sub(a, c), sub(p, c)) >= 0.0
}

/// Ear-clipping triangulation of a polygon with holes; triangles are
/// counter-clockwise.
pub fn triangulate(p: &PolygonWithHoles) -> Vec<[Point2; 3]> {
    let pts = bridge_holes(p);
    let mut idx: Vec<usize> = (0..pts.len()).collect();
    let mut out = vec![];
    let mut guard = 0;
    while idx.len() > 3 && guard < 10 * pts.len() * pts.len() + 100 {
        guard += 1;
        let n = idx.len();
        let mut clipped = false;
        for k in 0..n {
            let (ia, ib, ic) = (idx[(k + n - 1) % n], idx[k], idx[(k + 1) % n]);
            let (a, b, c) = (pts[ia], pts[ib], pts[ic]);
            if cross(sub(b, a), sub(c, b)) <= 0.0 {
                continue; // reflex or degenerate
            }
            let blocked = idx.iter().any(|&m| {
                let q = pts[m];
                m != ia && m != ib && m != ic && q != a && q != b && q != c && point_in_triangle(q, a, b, c)
            });
            if !blocked {
                out.push([a, b, c]);
                idx.remove(k);
                clipped = true;
                break;
            }
        }
        if !clipped {
            // only degenerate (collinear) corners are left: drop one
            let n = idx.len();
            let k = (0..n)
                .min_by(|&x, &y| {
                    let f = |k: usize| cross(sub(pts[idx[k]], pts[idx[(k + n - 1) % n]]), sub(pts[idx[(k + 1) % n]], pts[idx[k]])).abs();
                    f(x).total_cmp(&f(y))
                })
                .unwrap();
            idx.remove(k);
        }
    }
    if idx.len() == 3 {
        let (a, b, c) = (pts[idx[0]], pts[idx[1]], pts[idx[2]]);
        if cross(sub(b, a), sub(c, b)) > 0.0 {
            out.push([a, b, c]);
        }
    }
    out
}

/// Convex decomposition (triangulation, then Hertel-Mehlhorn merging of
/// neighbouring pieces while the union stays convex). Pieces are
/// counter-clockwise.
pub fn convex_decomposition(p: &PolygonWithHoles) -> Vec<Vec<Point2>> {
    let mut pieces: Vec<Vec<Point2>> = triangulate(p).into_iter().map(|t| t.to_vec()).collect();
    if p.holes.is_empty() && is_convex(&simplify(&p.outer)) {
        return vec![simplify(&ccw(&p.outer))];
    }
    loop {
        let mut merged = false;
        'outer: for i in 0..pieces.len() {
            for j in (i + 1)..pieces.len() {
                if let Some(m) = merge_along_shared_edge(&pieces[i], &pieces[j]) {
                    if is_convex(&m) {
                        pieces[i] = m;
                        pieces.remove(j);
                        merged = true;
                        break 'outer;
                    }
                }
            }
        }
        if !merged {
            break;
        }
    }
    pieces.into_iter().map(|q| simplify(&q)).collect()
}

/// pyg4ometry `decomposePolygon2d`: convex pieces of a simple polygon.
pub fn decompose_polygon(p: &[Point2]) -> Vec<Vec<Point2>> {
    convex_decomposition(&PolygonWithHoles::new(p))
}

/// pyg4ometry `decomposePolygon2dWithHoles`.
pub fn decompose_polygon_with_holes(outer: &[Point2], holes: &[Vec<Point2>]) -> Vec<Vec<Point2>> {
    convex_decomposition(&PolygonWithHoles::with_holes(outer, holes))
}

fn merge_along_shared_edge(a: &[Point2], b: &[Point2]) -> Option<Vec<Point2>> {
    let (na, nb) = (a.len(), b.len());
    for i in 0..na {
        let (p, q) = (a[i], a[(i + 1) % na]);
        for j in 0..nb {
            if b[j] == q && b[(j + 1) % nb] == p {
                // a from q around to p, then b from p around to q
                let mut m = vec![];
                for k in 0..na {
                    m.push(a[(i + 1 + k) % na]);
                }
                // m = q ... p (all of a, starting at q, ending at p)
                for k in 2..nb {
                    m.push(b[(j + k) % nb]);
                }
                return Some(m);
            }
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    fn square(s: f64, x: f64, y: f64) -> Vec<Point2> {
        vec![[x, y], [x + s, y], [x + s, y + s], [x, y + s]]
    }

    #[test]
    fn triangulate_square_with_hole() {
        let p = PolygonWithHoles::with_holes(&square(5.0, 0.0, 0.0), &[square(2.0, 1.0, 1.0)]);
        let t = triangulate(&p);
        let a: f64 = t.iter().map(|t| signed_area(t)).sum();
        assert!((a - 21.0).abs() < 1e-9, "{a}");
        let d = convex_decomposition(&p);
        assert!(d.iter().all(|q| is_convex(q)));
        let a: f64 = d.iter().map(|q| signed_area(q)).sum();
        assert!((a - 21.0).abs() < 1e-9, "{a}");
    }
}
