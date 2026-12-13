//! Meshes: constructive solid geometry, meshing of every solid, and mesh
//! file input/output (STL, OBJ, PLY, legacy VTK).

pub mod csg;
pub mod solids;
pub mod triangulate;

pub use csg::{Csg, Plane, Polygon};
pub use solids::{MeshOptions, Mesher};

use crate::error::{Error, Result};
use crate::math::{v3, Affine, Vec3};
use std::collections::HashMap;
use std::io::{BufWriter, Read, Write};
use std::path::Path;

/// Indexed triangle mesh.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Mesh {
    pub vertices: Vec<Vec3>,
    pub triangles: Vec<[usize; 3]>,
}

impl Mesh {
    /// Triangulate (fan) the polygons of a CSG object and weld vertices.
    pub fn from_csg(c: &Csg) -> Mesh {
        let mut m = Mesh::default();
        // weld vertices closer than `tol` (relative to the model size):
        // look in the neighbouring grid cells too, so that points either
        // side of a cell boundary are found
        let scale = c
            .polygons
            .iter()
            .flat_map(|p| p.vertices.iter())
            .fold(1.0f64, |a, v| a.max(v.x.abs()).max(v.y.abs()).max(v.z.abs()));
        // the BSP booleans treat points within EPSILON of a plane as on
        // it, so a vertex they compute twice (along two paths, where
        // planes meet at a shallow angle) can differ by about that much
        let tol = (1e-12 * scale).max(csg::EPSILON);
        let cell = 4.0 * tol;
        let mut map: HashMap<(i64, i64, i64), Vec<usize>> = HashMap::new();
        let mut idx = |m: &mut Mesh, v: Vec3| -> usize {
            let key = ((v.x / cell).floor() as i64, (v.y / cell).floor() as i64, (v.z / cell).floor() as i64);
            for dx in -1..=1 {
                for dy in -1..=1 {
                    for dz in -1..=1 {
                        if let Some(ids) = map.get(&(key.0 + dx, key.1 + dy, key.2 + dz)) {
                            for &i in ids {
                                if (m.vertices[i] - v).length() <= tol {
                                    return i;
                                }
                            }
                        }
                    }
                }
            }
            m.vertices.push(v);
            let i = m.vertices.len() - 1;
            map.entry(key).or_default().push(i);
            i
        };
        for p in &c.polygons {
            let ids: Vec<usize> = p.vertices.iter().map(|v| idx(&mut m, *v)).collect();
            for k in 1..ids.len() - 1 {
                let t = [ids[0], ids[k], ids[k + 1]];
                if t[0] != t[1] && t[1] != t[2] && t[0] != t[2] {
                    m.triangles.push(t);
                }
            }
        }
        m.repair_t_junctions();
        if !m.is_watertight() {
            m.close_cracks((1e-10 * scale).max(1e-4));
        }
        m
    }

    /// Split triangles at T-junctions: a vertex lying inside an edge that
    /// has no matching opposite edge (BSP booleans split neighbouring
    /// polygons differently). Makes the surface watertight without
    /// changing its shape.
    pub fn repair_t_junctions(&mut self) {
        let scale = self.vertices.iter().fold(0.0f64, |a, v| a.max(v.x.abs()).max(v.y.abs()).max(v.z.abs())).max(1.0);
        // well above the rounding of BSP split points (~1e-16 x scale)
        // and their coplanarity tolerance, but below real features: FLUKA conversions leave slivers down to a
        // few nm (length safety, rounded rotations), which a looser
        // tolerance mistakes for T-junctions (and so tears the surface)
        let eps = (1e-13 * scale).max(csg::EPSILON);
        self.repair_t_junctions_within(eps);
    }

    /// Close the cracks BSP booleans leave where planes meet at a shallow
    /// angle: there the booleans' coplanarity tolerance (EPSILON) moves
    /// the shared edge sideways by up to EPSILON / sin(angle), so the two
    /// faces end on edges a few nm apart. Only vertices of open edges (the
    /// crack's boundary) move: those within `delta` of each other merge,
    /// then T-junctions within `delta` are split. A closed surface is
    /// unchanged.
    pub fn close_cracks(&mut self, delta: f64) {
        for _ in 0..4 {
            let mut edges: std::collections::HashSet<(usize, usize)> = std::collections::HashSet::new();
            for t in &self.triangles {
                for k in 0..3 {
                    edges.insert((t[k], t[(k + 1) % 3]));
                }
            }
            let mut boundary: Vec<usize> = edges.iter().filter(|(a, b)| !edges.contains(&(*b, *a))).flat_map(|&(a, b)| [a, b]).collect();
            if boundary.is_empty() {
                return;
            }
            boundary.sort_unstable();
            boundary.dedup();
            // merge boundary vertices within delta (into the first found)
            let mut target: Vec<usize> = (0..self.vertices.len()).collect();
            let cell = 2.0 * delta;
            let mut grid: HashMap<(i64, i64, i64), Vec<usize>> = HashMap::new();
            let key = |v: Vec3| ((v.x / cell).floor() as i64, (v.y / cell).floor() as i64, (v.z / cell).floor() as i64);
            let mut merged = false;
            for &i in &boundary {
                let v = self.vertices[i];
                let k = key(v);
                let mut found = None;
                'search: for dx in -1..=1 {
                    for dy in -1..=1 {
                        for dz in -1..=1 {
                            if let Some(ids) = grid.get(&(k.0 + dx, k.1 + dy, k.2 + dz)) {
                                if let Some(&j) = ids.iter().find(|&&j| (self.vertices[j] - v).length() <= delta) {
                                    found = Some(j);
                                    break 'search;
                                }
                            }
                        }
                    }
                }
                match found {
                    Some(j) => {
                        target[i] = j;
                        merged = true;
                    }
                    None => grid.entry(k).or_default().push(i),
                }
            }
            if merged {
                for t in &mut self.triangles {
                    for i in t.iter_mut() {
                        *i = target[*i];
                    }
                }
                self.triangles.retain(|t| t[0] != t[1] && t[1] != t[2] && t[0] != t[2]);
            }
            let before = self.triangles.len();
            self.repair_t_junctions_within(delta);
            if !merged && self.triangles.len() == before {
                break;
            }
        }
        self.fill_sliver_holes(1e-3);
    }

    /// Fill the holes left as slivers (loops of open edges whose mean
    /// width, area / perimeter, is below `width`) with a fan of triangles.
    /// Real openings are far wider and are left alone.
    fn fill_sliver_holes(&mut self, width: f64) {
        let mut count: HashMap<(usize, usize), i32> = HashMap::new();
        for t in &self.triangles {
            for k in 0..3 {
                *count.entry((t[k], t[(k + 1) % 3])).or_insert(0) += 1;
            }
        }
        // directed edges in excess of their reverse: the holes' rims,
        // which the filling must traverse the other way round
        let mut next: HashMap<usize, Vec<usize>> = HashMap::new();
        for (&(a, b), &n) in &count {
            for _ in 0..(n - count.get(&(b, a)).copied().unwrap_or(0)).max(0) {
                next.entry(a).or_default().push(b);
            }
        }
        let mut starts: Vec<usize> = next.keys().copied().collect();
        starts.sort_unstable();
        for s in starts {
            while next.get(&s).is_some_and(|v| !v.is_empty()) {
                // follow the rim from s until it returns
                let mut lp = vec![s];
                let mut cur = s;
                let closed = loop {
                    let Some(n) = next.get_mut(&cur).and_then(|v| v.pop()) else { break false };
                    if n == s {
                        break true;
                    }
                    if lp.len() > 64 || lp.contains(&n) {
                        break false;
                    }
                    lp.push(n);
                    cur = n;
                };
                if !closed || lp.len() < 3 {
                    continue;
                }
                let pts: Vec<Vec3> = lp.iter().map(|&i| self.vertices[i]).collect();
                let mut area2 = Vec3::ZERO;
                let mut perimeter = 0.0;
                for i in 0..pts.len() {
                    let j = (i + 1) % pts.len();
                    area2 += (pts[i] - pts[0]).cross(pts[j] - pts[0]);
                    perimeter += (pts[j] - pts[i]).length();
                }
                if 0.5 * area2.length() <= width * perimeter {
                    for k in 1..lp.len() - 1 {
                        self.triangles.push([lp[0], lp[k + 1], lp[k]]);
                    }
                }
            }
        }
    }

    fn repair_t_junctions_within(&mut self, eps: f64) {
        // vertices sorted by x, to find the candidates of an edge quickly
        let mut by_x: Vec<usize> = (0..self.vertices.len()).collect();
        by_x.sort_by(|&i, &j| self.vertices[i].x.total_cmp(&self.vertices[j].x));
        let xs: Vec<f64> = by_x.iter().map(|&i| self.vertices[i].x).collect();
        for _ in 0..8 {
            let mut edges: HashMap<(usize, usize), usize> = HashMap::new();
            for (ti, t) in self.triangles.iter().enumerate() {
                for k in 0..3 {
                    edges.insert((t[k], t[(k + 1) % 3]), ti);
                }
            }
            // open edges by vertex
            let mut open_at: HashMap<usize, Vec<(usize, usize)>> = HashMap::new();
            for &(a, b) in edges.keys() {
                if !edges.contains_key(&(b, a)) {
                    open_at.entry(a).or_default().push((a, b));
                    open_at.entry(b).or_default().push((a, b));
                }
            }
            // triangle -> (edge index in triangle, sorted interior vertices)
            let mut splits: HashMap<usize, (usize, Vec<usize>)> = HashMap::new();
            for (&(a, b), &ti) in &edges {
                if edges.contains_key(&(b, a)) || splits.contains_key(&ti) {
                    continue;
                }
                let (pa, pb) = (self.vertices[a], self.vertices[b]);
                let d = pb - pa;
                let l2 = d.dot(d);
                if l2 == 0.0 {
                    continue;
                }
                let mut on: Vec<(f64, usize)> = Vec::new();
                let (x0, x1) = (pa.x.min(pb.x) - eps, pa.x.max(pb.x) + eps);
                let lo = xs.partition_point(|&x| x < x0);
                let hi = xs.partition_point(|&x| x <= x1);
                for &vi in &by_x[lo..hi] {
                    let p = self.vertices[vi];
                    if vi == a || vi == b {
                        continue;
                    }
                    let t = (p - pa).dot(d) / l2;
                    if t <= 1e-12 || t >= 1.0 - 1e-12 {
                        continue;
                    }
                    if (pa + d * t - p).length() <= eps {
                        on.push((t, vi));
                    }
                }
                if !on.is_empty() {
                    on.sort_by(|x, y| x.0.total_cmp(&y.0));
                    // At a genuine T-junction the vertex ends an open edge
                    // of the other side, along this edge and the other way
                    // round. Requiring that keeps a vertex that is merely
                    // close (across a sliver thinner than `eps`, all its
                    // edges paired) from tearing the surface.
                    let on_line = |w: usize| {
                        let p = self.vertices[w];
                        let t = (p - pa).dot(d) / l2;
                        (pa + d * t - p).length() <= eps
                    };
                    let genuine = |v: usize| {
                        open_at.get(&v).is_some_and(|es| es.iter().any(|&(x, y)| {
                            let w = if x == v { y } else { x };
                            on_line(w) && (self.vertices[y] - self.vertices[x]).dot(d) < 0.0
                        }))
                    };
                    on.retain(|&(_, v)| genuine(v));
                    if on.is_empty() {
                        continue;
                    }
                    let tri = self.triangles[ti];
                    let k = (0..3).find(|&k| tri[k] == a && tri[(k + 1) % 3] == b).unwrap();
                    splits.insert(ti, (k, on.into_iter().map(|x| x.1).collect()));
                }
            }
            if splits.is_empty() {
                return;
            }
            let mut out = Vec::with_capacity(self.triangles.len() + splits.len() * 2);
            for (ti, t) in self.triangles.iter().enumerate() {
                match splits.get(&ti) {
                    None => out.push(*t),
                    Some((k, mid)) => {
                        let (a, b, c) = (t[*k], t[(k + 1) % 3], t[(k + 2) % 3]);
                        let mut chain = vec![a];
                        chain.extend(mid);
                        chain.push(b);
                        for w in chain.windows(2) {
                            out.push([w[0], w[1], c]);
                        }
                    }
                }
            }
            self.triangles = out;
        }
    }

    pub fn to_csg(&self) -> Csg {
        Csg::from_loops(self.triangles.iter().map(|t| t.iter().map(|&i| self.vertices[i]).collect()).collect())
    }

    /// Enclosed volume (divergence theorem), measured from the
    /// area-weighted centroid of the surface (see [`Csg::volume`]).
    pub fn volume(&self) -> f64 {
        let tris = || self.triangles.iter().map(|t| t.map(|i| self.vertices[i]));
        let c = csg::surface_centroid(tris());
        tris().map(|[a, b, d]| (a - c).dot((b - c).cross(d - c))).sum::<f64>() / 6.0
    }

    pub fn area(&self) -> f64 {
        self.triangles
            .iter()
            .map(|t| {
                let (a, b, c) = (self.vertices[t[0]], self.vertices[t[1]], self.vertices[t[2]]);
                0.5 * (b - a).cross(c - a).length()
            })
            .sum()
    }

    pub fn bounding_box(&self) -> Option<(Vec3, Vec3)> {
        let f = *self.vertices.first()?;
        Some(self.vertices.iter().fold((f, f), |(lo, hi), v| (lo.min(*v), hi.max(*v))))
    }

    pub fn transformed(&self, t: &Affine) -> Mesh {
        let mut m = Mesh { vertices: self.vertices.iter().map(|v| t.apply(*v)).collect(), triangles: self.triangles.clone() };
        if t.is_reflection() {
            m.triangles.iter_mut().for_each(|t| t.swap(1, 2));
        }
        m
    }

    /// Append another mesh.
    pub fn append(&mut self, o: &Mesh) {
        let off = self.vertices.len();
        self.vertices.extend_from_slice(&o.vertices);
        self.triangles.extend(o.triangles.iter().map(|t| [t[0] + off, t[1] + off, t[2] + off]));
    }

    /// Check that every edge is shared by exactly two triangles with
    /// opposite orientation (closed, consistently oriented, 2-manifold
    /// surface). Stricter than [`Mesh::is_watertight`].
    pub fn is_closed(&self) -> bool {
        let mut edges: HashMap<(usize, usize), i32> = HashMap::new();
        for t in &self.triangles {
            for k in 0..3 {
                let (a, b) = (t[k], t[(k + 1) % 3]);
                *edges.entry((a, b)).or_insert(0) += 1;
            }
        }
        edges.iter().all(|(&(a, b), &n)| n == 1 && edges.get(&(b, a)) == Some(&1))
    }

    /// Check that the surface has no gaps: every edge is used as many
    /// times in one direction as in the other, so it encloses a volume
    /// and [`Mesh::contains`] and [`Mesh::volume`] are exact. Unlike
    /// [`Mesh::is_closed`] an edge may be shared by more than two
    /// triangles, as where two parts of a region touch along a line (a
    /// non-manifold edge).
    pub fn is_watertight(&self) -> bool {
        let mut edges: HashMap<(usize, usize), i32> = HashMap::new();
        for t in &self.triangles {
            for k in 0..3 {
                *edges.entry((t[k], t[(k + 1) % 3])).or_insert(0) += 1;
            }
        }
        edges.iter().all(|(&(a, b), &n)| edges.get(&(b, a)) == Some(&n))
    }

    /// Summary of the mesh's validity and size (pyg4ometry / pycgal
    /// `info()`).
    pub fn info(&self) -> MeshInfo {
        let mut lengths: Vec<f64> = Vec::new();
        let mut angles: Vec<f64> = Vec::new();
        for t in &self.triangles {
            let p = t.map(|i| self.vertices[i]);
            for k in 0..3 {
                let (a, b, c) = (p[k], p[(k + 1) % 3], p[(k + 2) % 3]);
                lengths.push((b - a).length());
                let (u, v) = ((b - a).normalized(), (c - a).normalized());
                angles.push(u.dot(v).clamp(-1.0, 1.0).acos().to_degrees());
            }
        }
        let fold = |v: &[f64], f: fn(f64, f64) -> f64, init: f64| v.iter().cloned().fold(init, f);
        let volume = self.volume();
        MeshInfo {
            null: self.triangles.is_empty(),
            closed: self.is_closed(),
            watertight: self.is_watertight(),
            triangle: true,
            outward: volume > 0.0,
            self_intersect: self.self_intersects(),
            volume,
            area: self.area(),
            number_faces: self.triangles.len(),
            number_vertices: self.vertices.len(),
            min_edge: fold(&lengths, f64::min, f64::INFINITY),
            max_edge: fold(&lengths, f64::max, 0.0),
            min_angle: fold(&angles, f64::min, f64::INFINITY),
            max_angle: fold(&angles, f64::max, 0.0),
        }
    }

    /// Do two triangles not sharing a vertex intersect?
    pub fn self_intersects(&self) -> bool {
        let tris: Vec<[Vec3; 3]> = self.triangles.iter().map(|t| t.map(|i| self.vertices[i])).collect();
        let boxes: Vec<(Vec3, Vec3)> = tris.iter().map(|t| (t[0].min(t[1]).min(t[2]), t[0].max(t[1]).max(t[2]))).collect();
        let scale = self.bounding_box().map(|(a, b)| (b - a).length()).unwrap_or(1.0);
        let eps = 1e-9 * scale;
        let mut order: Vec<usize> = (0..tris.len()).collect();
        order.sort_by(|&a, &b| boxes[a].0.x.total_cmp(&boxes[b].0.x));
        for (k, &i) in order.iter().enumerate() {
            for &j in &order[k + 1..] {
                if boxes[j].0.x > boxes[i].1.x + eps {
                    break;
                }
                let (bi, bj) = (boxes[i], boxes[j]);
                if bi.0.y > bj.1.y + eps || bj.0.y > bi.1.y + eps || bi.0.z > bj.1.z + eps || bj.0.z > bi.1.z + eps {
                    continue;
                }
                let (ti, tj) = (self.triangles[i], self.triangles[j]);
                if ti.iter().any(|v| tj.contains(v)) {
                    continue;
                }
                if tri_tri_intersect(&tris[i], &tris[j], eps) {
                    return true;
                }
            }
        }
        false
    }

    /// Point-in-solid test by ray parity (the mesh must be closed).
    pub fn contains(&self, p: Vec3) -> bool {
        // an irrational-ish direction avoids hitting edges exactly
        self.ray_parity(p, Vec3::new(0.5773502691896258, 0.6123724356957945, 0.5400617248673217))
    }

    /// Point-in-solid test by the majority of three rays: tolerates a
    /// mesh with small cracks (a single ray through a crack gives the
    /// wrong parity).
    pub fn contains_voted(&self, p: Vec3) -> bool {
        let dirs = [
            Vec3::new(0.5773502691896258, 0.6123724356957945, 0.5400617248673217),
            Vec3::new(-0.6837944101633611, 0.2195617312046376, 0.6958016484520911),
            Vec3::new(0.1381631536712331, -0.8942617036416478, -0.4256478122837162),
        ];
        dirs.iter().filter(|d| self.ray_parity(p, **d)).count() >= 2
    }

    fn ray_parity(&self, p: Vec3, d: Vec3) -> bool {
        let mut hits = 0;
        for t in &self.triangles {
            let (a, b, c) = (self.vertices[t[0]], self.vertices[t[1]], self.vertices[t[2]]);
            // Moeller-Trumbore
            let e1 = b - a;
            let e2 = c - a;
            let h = d.cross(e2);
            let det = e1.dot(h);
            if det.abs() < 1e-15 {
                continue;
            }
            let f = 1.0 / det;
            let s = p - a;
            let u = f * s.dot(h);
            if !(0.0..=1.0).contains(&u) {
                continue;
            }
            let q = s.cross(e1);
            let v = f * d.dot(q);
            if v < 0.0 || u + v > 1.0 {
                continue;
            }
            if f * e2.dot(q) > 0.0 {
                hits += 1;
            }
        }
        hits % 2 == 1
    }

    fn normal(&self, t: &[usize; 3]) -> Vec3 {
        let (a, b, c) = (self.vertices[t[0]], self.vertices[t[1]], self.vertices[t[2]]);
        (b - a).cross(c - a).normalized()
    }

    // --------------------------------------------------------------- output

    pub fn write_stl_ascii<W: Write>(&self, w: &mut W, name: &str) -> Result<()> {
        writeln!(w, "solid {name}")?;
        for t in &self.triangles {
            let n = self.normal(t);
            writeln!(w, "  facet normal {:e} {:e} {:e}", n.x, n.y, n.z)?;
            writeln!(w, "    outer loop")?;
            for &i in t {
                let v = self.vertices[i];
                writeln!(w, "      vertex {:e} {:e} {:e}", v.x, v.y, v.z)?;
            }
            writeln!(w, "    endloop")?;
            writeln!(w, "  endfacet")?;
        }
        writeln!(w, "endsolid {name}")?;
        Ok(())
    }

    pub fn write_stl_binary<W: Write>(&self, w: &mut W) -> Result<()> {
        let mut header = [0u8; 80];
        let h = b"rsg4ometry binary STL";
        header[..h.len()].copy_from_slice(h);
        w.write_all(&header)?;
        w.write_all(&(self.triangles.len() as u32).to_le_bytes())?;
        for t in &self.triangles {
            let n = self.normal(t);
            for v in std::iter::once(n).chain(t.iter().map(|&i| self.vertices[i])) {
                for c in [v.x, v.y, v.z] {
                    w.write_all(&(c as f32).to_le_bytes())?;
                }
            }
            w.write_all(&[0, 0])?;
        }
        Ok(())
    }

    /// Write an STL file (binary if the extension is `.stlb` or `binary`).
    pub fn write_stl_file(&self, path: impl AsRef<Path>, binary: bool) -> Result<()> {
        let mut w = BufWriter::new(std::fs::File::create(path)?);
        if binary {
            self.write_stl_binary(&mut w)
        } else {
            self.write_stl_ascii(&mut w, "rsg4ometry")
        }
    }

    /// Read an ASCII or binary STL file.
    pub fn read_stl_file(path: impl AsRef<Path>) -> Result<Mesh> {
        let mut data = Vec::new();
        std::fs::File::open(path)?.read_to_end(&mut data)?;
        Mesh::read_stl(&data)
    }

    /// Parse STL data (ASCII or binary), welding identical vertices.
    pub fn read_stl(data: &[u8]) -> Result<Mesh> {
        let mut tris: Vec<[Vec3; 3]> = Vec::new();
        let is_binary = data.len() >= 84 && {
            let n = u32::from_le_bytes([data[80], data[81], data[82], data[83]]) as usize;
            data.len() == 84 + n * 50
        };
        if is_binary {
            let n = u32::from_le_bytes([data[80], data[81], data[82], data[83]]) as usize;
            let f = |o: usize| f32::from_le_bytes([data[o], data[o + 1], data[o + 2], data[o + 3]]) as f64;
            for i in 0..n {
                let b = 84 + i * 50 + 12;
                let p = |k: usize| v3(f(b + k * 12), f(b + k * 12 + 4), f(b + k * 12 + 8));
                tris.push([p(0), p(1), p(2)]);
            }
        } else {
            let text = String::from_utf8_lossy(data);
            let mut cur = Vec::new();
            for line in text.lines() {
                let mut it = line.split_whitespace();
                if it.next() == Some("vertex") {
                    let c: Vec<f64> = it.map(|s| s.parse::<f64>()).collect::<std::result::Result<_, _>>().map_err(|e| {
                        Error::Invalid(format!("bad STL vertex `{line}`: {e}"))
                    })?;
                    if c.len() != 3 {
                        return Err(Error::Invalid(format!("bad STL vertex `{line}`")));
                    }
                    cur.push(v3(c[0], c[1], c[2]));
                    if cur.len() == 3 {
                        tris.push([cur[0], cur[1], cur[2]]);
                        cur.clear();
                    }
                }
            }
        }
        let mut m = Mesh::default();
        let mut map: HashMap<(u64, u64, u64), usize> = HashMap::new();
        for t in tris {
            let mut ids = [0; 3];
            for (k, v) in t.iter().enumerate() {
                let key = (v.x.to_bits(), v.y.to_bits(), v.z.to_bits());
                ids[k] = *map.entry(key).or_insert_with(|| {
                    m.vertices.push(*v);
                    m.vertices.len() - 1
                });
            }
            if ids[0] != ids[1] && ids[1] != ids[2] && ids[0] != ids[2] {
                m.triangles.push(ids);
            }
        }
        Ok(m)
    }
}

/// Result of [`Mesh::info`]. Angles are the interior angles of the
/// triangles, in degrees.
#[derive(Clone, Debug, PartialEq)]
pub struct MeshInfo {
    pub null: bool,
    /// Every edge shared by exactly two triangles ([`Mesh::is_closed`]).
    pub closed: bool,
    /// No gaps, non-manifold edges allowed ([`Mesh::is_watertight`]).
    pub watertight: bool,
    pub triangle: bool,
    pub outward: bool,
    pub self_intersect: bool,
    pub volume: f64,
    pub area: f64,
    pub number_faces: usize,
    pub number_vertices: usize,
    pub min_edge: f64,
    pub max_edge: f64,
    pub min_angle: f64,
    pub max_angle: f64,
}

/// Proper intersection of a segment with a triangle (excluding touching
/// within `eps`).
fn segment_hits_triangle(p: Vec3, q: Vec3, t: &[Vec3; 3], eps: f64) -> bool {
    let n = (t[1] - t[0]).cross(t[2] - t[0]);
    let nl = n.length();
    if nl == 0.0 {
        return false;
    }
    let n = n * (1.0 / nl);
    let (dp, dq) = (n.dot(p - t[0]), n.dot(q - t[0]));
    if (dp > eps && dq > eps) || (dp < -eps && dq < -eps) || (dp.abs() <= eps && dq.abs() <= eps) {
        return false;
    }
    if dp.abs() <= eps || dq.abs() <= eps {
        return false; // touching only
    }
    let x = p + (q - p) * (dp / (dp - dq));
    // strictly inside the triangle
    (0..3).all(|k| {
        let (a, b) = (t[k], t[(k + 1) % 3]);
        (b - a).cross(x - a).dot(n) > eps * (b - a).length()
    })
}

fn tri_tri_intersect(a: &[Vec3; 3], b: &[Vec3; 3], eps: f64) -> bool {
    (0..3).any(|k| segment_hits_triangle(a[k], a[(k + 1) % 3], b, eps) || segment_hits_triangle(b[k], b[(k + 1) % 3], a, eps))
}

/// A mesh with a name and material, e.g. one placed volume of a scene.
#[derive(Clone, Debug)]
pub struct LabelledMesh {
    pub name: String,
    pub material: String,
    pub mesh: Mesh,
}

/// Write several meshes as a Wavefront OBJ file, one object each.
pub fn write_obj<W: Write>(w: &mut W, meshes: &[LabelledMesh]) -> Result<()> {
    writeln!(w, "# rsg4ometry")?;
    let mut off = 1;
    for m in meshes {
        writeln!(w, "o {}", m.name.replace(char::is_whitespace, "_"))?;
        writeln!(w, "usemtl {}", m.material.replace(char::is_whitespace, "_"))?;
        for v in &m.mesh.vertices {
            writeln!(w, "v {} {} {}", v.x, v.y, v.z)?;
        }
        for t in &m.mesh.triangles {
            writeln!(w, "f {} {} {}", t[0] + off, t[1] + off, t[2] + off)?;
        }
        off += m.mesh.vertices.len();
    }
    Ok(())
}

/// Write several meshes as one ASCII PLY file.
pub fn write_ply<W: Write>(w: &mut W, meshes: &[LabelledMesh]) -> Result<()> {
    let nv: usize = meshes.iter().map(|m| m.mesh.vertices.len()).sum();
    let nf: usize = meshes.iter().map(|m| m.mesh.triangles.len()).sum();
    writeln!(w, "ply\nformat ascii 1.0\ncomment rsg4ometry")?;
    writeln!(w, "element vertex {nv}\nproperty double x\nproperty double y\nproperty double z")?;
    writeln!(w, "element face {nf}\nproperty list uchar int vertex_indices\nproperty int volume_id\nend_header")?;
    for m in meshes {
        for v in &m.mesh.vertices {
            writeln!(w, "{} {} {}", v.x, v.y, v.z)?;
        }
    }
    let mut off = 0;
    for (id, m) in meshes.iter().enumerate() {
        for t in &m.mesh.triangles {
            writeln!(w, "3 {} {} {} {}", t[0] + off, t[1] + off, t[2] + off, id)?;
        }
        off += m.mesh.vertices.len();
    }
    Ok(())
}

/// Write several meshes as a legacy VTK polydata file with per-cell
/// `volume_id` and `material_id` data (viewable in ParaView), the
/// replacement for pyg4ometry's VTK viewer.
pub fn write_vtk<W: Write>(w: &mut W, meshes: &[LabelledMesh]) -> Result<()> {
    let nv: usize = meshes.iter().map(|m| m.mesh.vertices.len()).sum();
    let nf: usize = meshes.iter().map(|m| m.mesh.triangles.len()).sum();
    writeln!(w, "# vtk DataFile Version 3.0\nrsg4ometry\nASCII\nDATASET POLYDATA")?;
    writeln!(w, "POINTS {nv} double")?;
    for m in meshes {
        for v in &m.mesh.vertices {
            writeln!(w, "{} {} {}", v.x, v.y, v.z)?;
        }
    }
    writeln!(w, "POLYGONS {nf} {}", nf * 4)?;
    let mut off = 0;
    for m in meshes {
        for t in &m.mesh.triangles {
            writeln!(w, "3 {} {} {}", t[0] + off, t[1] + off, t[2] + off)?;
        }
        off += m.mesh.vertices.len();
    }
    let mut mats: Vec<&str> = Vec::new();
    writeln!(w, "CELL_DATA {nf}\nSCALARS volume_id int 1\nLOOKUP_TABLE default")?;
    for (id, m) in meshes.iter().enumerate() {
        for _ in &m.mesh.triangles {
            writeln!(w, "{id}")?;
        }
    }
    writeln!(w, "SCALARS material_id int 1\nLOOKUP_TABLE default")?;
    for m in meshes {
        let id = match mats.iter().position(|x| *x == m.material) {
            Some(i) => i,
            None => {
                mats.push(&m.material);
                mats.len() - 1
            }
        };
        for _ in &m.mesh.triangles {
            writeln!(w, "{id}")?;
        }
    }
    Ok(())
}

/// File format of [`write_meshes_as`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MeshFormat {
    /// ASCII STL: all meshes as one solid.
    Stl,
    /// Wavefront OBJ, one group per mesh.
    Obj,
    /// ASCII PLY.
    Ply,
    /// Legacy VTK poly data.
    Vtk,
}

impl MeshFormat {
    /// The format named `stl`, `obj`, `ply` or `vtk` (any case).
    pub fn from_name(name: &str) -> Option<Self> {
        match name.to_ascii_lowercase().as_str() {
            "stl" => Some(Self::Stl),
            "obj" => Some(Self::Obj),
            "ply" => Some(Self::Ply),
            "vtk" => Some(Self::Vtk),
            _ => None,
        }
    }

    /// The format of a path's extension (`.stl`, `.obj`, `.ply`, `.vtk`).
    pub fn from_path(path: impl AsRef<Path>) -> Option<Self> {
        Self::from_name(path.as_ref().extension()?.to_str()?)
    }
}

/// Write labelled meshes to a file; the format is chosen from the
/// extension (`.stl`, `.obj`, `.ply`, `.vtk`).
pub fn write_meshes(path: impl AsRef<Path>, meshes: &[LabelledMesh]) -> Result<()> {
    let path = path.as_ref();
    let Some(format) = MeshFormat::from_path(path) else {
        let ext = path.extension().and_then(|e| e.to_str()).unwrap_or("");
        return Err(Error::Unsupported(format!("mesh format `.{ext}`")));
    };
    write_meshes_as(path, format, meshes)
}

/// Write labelled meshes to a file in `format`, whatever its extension.
pub fn write_meshes_as(path: impl AsRef<Path>, format: MeshFormat, meshes: &[LabelledMesh]) -> Result<()> {
    let mut w = BufWriter::new(std::fs::File::create(path)?);
    write_meshes_to(&mut w, format, meshes)?;
    w.flush()?;
    Ok(())
}

/// Write labelled meshes in `format` to any writer (e.g. a `Vec<u8>`).
pub fn write_meshes_to<W: Write>(w: &mut W, format: MeshFormat, meshes: &[LabelledMesh]) -> Result<()> {
    match format {
        MeshFormat::Stl => {
            let mut all = Mesh::default();
            for m in meshes {
                all.append(&m.mesh);
            }
            all.write_stl_ascii(w, "rsg4ometry")
        }
        MeshFormat::Obj => write_obj(w, meshes),
        MeshFormat::Ply => write_ply(w, meshes),
        MeshFormat::Vtk => write_vtk(w, meshes),
    }
}

#[cfg(test)]
mod format_tests {
    use super::*;

    #[test]
    fn mesh_format_names_and_extensions() {
        assert_eq!(MeshFormat::from_name("STL"), Some(MeshFormat::Stl));
        assert_eq!(MeshFormat::from_name("vtk"), Some(MeshFormat::Vtk));
        assert_eq!(MeshFormat::from_name("gdml"), None);
        assert_eq!(MeshFormat::from_path("a/b.Obj"), Some(MeshFormat::Obj));
        assert_eq!(MeshFormat::from_path("c.ply"), Some(MeshFormat::Ply));
        assert_eq!(MeshFormat::from_path("noext"), None);
        assert_eq!(MeshFormat::from_path("d.dat"), None);
    }
}

#[cfg(test)]
mod crack_tests {
    use super::*;
    use crate::math::v3;

    /// A 1 m cube far from the origin whose top face ends 5 nm short
    /// of its sides (as BSP booleans leave where planes meet at a shallow
    /// angle): beyond the vertex welding, within the crack closing.
    #[test]
    fn closes_cracks_between_faces() {
        let o = v3(-3.0e4, 5.0e3, 6.0e5);
        let s = 1000.0;
        let c = |x: f64, y: f64, z: f64| o + v3(x, y, z) * s;
        let d = v3(5.0e-6, 0.0, 0.0);
        let cube = Csg::from_loops(vec![
            vec![c(0.0, 0.0, 0.0), c(0.0, 0.0, 1.0), c(0.0, 1.0, 1.0), c(0.0, 1.0, 0.0)],
            vec![c(1.0, 0.0, 0.0), c(1.0, 1.0, 0.0), c(1.0, 1.0, 1.0), c(1.0, 0.0, 1.0)],
            vec![c(0.0, 0.0, 0.0), c(1.0, 0.0, 0.0), c(1.0, 0.0, 1.0), c(0.0, 0.0, 1.0)],
            vec![c(0.0, 1.0, 0.0), c(0.0, 1.0, 1.0), c(1.0, 1.0, 1.0), c(1.0, 1.0, 0.0)],
            vec![c(0.0, 0.0, 0.0), c(0.0, 1.0, 0.0), c(1.0, 1.0, 0.0), c(1.0, 0.0, 0.0)],
            vec![c(0.0, 0.0, 1.0) + d, c(1.0, 0.0, 1.0) - d, c(1.0, 1.0, 1.0) - d, c(0.0, 1.0, 1.0) + d],
        ]);
        let m = Mesh::from_csg(&cube);
        assert!(m.is_closed() && m.is_watertight());
        assert!((m.volume() - 1.0e9).abs() < 1.0);
        // a real opening (a missing face) is left open
        let open = Csg { polygons: cube.polygons[..5].to_vec() };
        let open = Mesh::from_csg(&open);
        assert!(!open.is_closed() && !open.is_watertight());
    }

    /// Two cubes sharing an edge: no gaps, so watertight (inside, volume
    /// and point tests are right), but the shared edge has four triangles,
    /// so not closed in the 2-manifold sense.
    #[test]
    fn watertight_allows_non_manifold_edges() {
        let cube = |o: Vec3| {
            let c = |x: f64, y: f64, z: f64| o + v3(x, y, z);
            Csg::from_loops(vec![
                vec![c(0.0, 0.0, 0.0), c(0.0, 0.0, 1.0), c(0.0, 1.0, 1.0), c(0.0, 1.0, 0.0)],
                vec![c(1.0, 0.0, 0.0), c(1.0, 1.0, 0.0), c(1.0, 1.0, 1.0), c(1.0, 0.0, 1.0)],
                vec![c(0.0, 0.0, 0.0), c(1.0, 0.0, 0.0), c(1.0, 0.0, 1.0), c(0.0, 0.0, 1.0)],
                vec![c(0.0, 1.0, 0.0), c(0.0, 1.0, 1.0), c(1.0, 1.0, 1.0), c(1.0, 1.0, 0.0)],
                vec![c(0.0, 0.0, 0.0), c(0.0, 1.0, 0.0), c(1.0, 1.0, 0.0), c(1.0, 0.0, 0.0)],
                vec![c(0.0, 0.0, 1.0), c(1.0, 0.0, 1.0), c(1.0, 1.0, 1.0), c(0.0, 1.0, 1.0)],
            ])
        };
        let one = Mesh::from_csg(&cube(v3(0.0, 0.0, 0.0)));
        assert!(one.is_closed() && one.is_watertight());
        // the second cube touches the first along the edge x = 1, y = 1
        let mut two = one.clone();
        two.append(&Mesh::from_csg(&cube(v3(1.0, 1.0, 0.0))));
        let two = Mesh::from_csg(&two.to_csg());
        assert!(two.is_watertight() && !two.is_closed());
        assert!((two.volume() - 2.0).abs() < 1e-12);
        assert!(two.contains(v3(0.5, 0.5, 0.5)) && two.contains(v3(1.5, 1.5, 0.5)) && !two.contains(v3(1.5, 0.5, 0.5)));
        let info = two.info();
        assert!(info.watertight && !info.closed);
    }
}
