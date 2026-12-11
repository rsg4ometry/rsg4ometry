//! General quadric surfaces `Q(x) = xᵀAx + b·x + c` (FLUKA `QUA`, MCNP
//! `GQ`/`SQ`): affine transformation, classification into shapes that
//! have an exact Geant4 equivalent, and meshing of the region `Q < 0`
//! inside a box (marching tetrahedra) for everything else.

use crate::math::{v3, Aabb, Affine, Mat3, Vec3};
use crate::mesh::Mesh;
use std::collections::HashMap;

/// `Q(x) = xᵀ A x + b·x + c`, with `A` symmetric. Inside is `Q < 0`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Quadric {
    pub a: Mat3,
    pub b: Vec3,
    pub c: f64,
}

/// Shapes a quadric can be identified as.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum QuadricShape {
    /// Interior of an ellipsoid: frame columns are the axes.
    Ellipsoid { centre: Vec3, frame: Mat3, semi: Vec3 },
    /// Interior of an elliptic cylinder along `frame` column 2 through `point`.
    EllipticCylinder { point: Vec3, frame: Mat3, semi_x: f64, semi_y: f64 },
    /// Half space `n·x < w` (degenerate quadric).
    HalfSpace { normal: Vec3, w: f64 },
    /// Inside of a double cone `(u/kx)² + (v/ky)² < w²` in the frame
    /// (columns u, v, w) with origin at `apex`.
    Cone { apex: Vec3, frame: Mat3, kx: f64, ky: f64 },
    /// Inside of a one-sheet hyperboloid `(u/a)² + (v/b)² - (w/c)² < 1`.
    Hyperboloid { centre: Vec3, frame: Mat3, a: f64, b: f64, c: f64 },
    /// Inside of an elliptic paraboloid `(u/ka)² + (v/kb)² < w`, with
    /// the vertex at `vertex`.
    Paraboloid { vertex: Vec3, frame: Mat3, ka: f64, kb: f64 },
    /// Anything else (hyperboloids, cones, paraboloids, complements...).
    Other,
}

impl Quadric {
    /// From the FLUKA `QUA` coefficient order
    /// `Axx Ayy Azz Axy Axz Ayz Ax Ay Az A0`, where `Axy` multiplies `xy`.
    #[allow(clippy::too_many_arguments)]
    pub fn from_coefficients(axx: f64, ayy: f64, azz: f64, axy: f64, axz: f64, ayz: f64, ax: f64, ay: f64, az: f64, a0: f64) -> Self {
        Quadric {
            a: Mat3 { m: [[axx, axy / 2.0, axz / 2.0], [axy / 2.0, ayy, ayz / 2.0], [axz / 2.0, ayz / 2.0, azz]] },
            b: v3(ax, ay, az),
            c: a0,
        }
    }

    /// Coefficients in the FLUKA `QUA` order.
    pub fn coefficients(&self) -> [f64; 10] {
        let m = self.a.m;
        [m[0][0], m[1][1], m[2][2], 2.0 * m[0][1], 2.0 * m[0][2], 2.0 * m[1][2], self.b.x, self.b.y, self.b.z, self.c]
    }

    pub fn value(&self, p: Vec3) -> f64 {
        p.dot(self.a * p) + self.b.dot(p) + self.c
    }

    pub fn gradient(&self, p: Vec3) -> Vec3 {
        self.a * p * 2.0 + self.b
    }

    /// The quadric in coordinates after applying `t` to space, i.e. the
    /// returned `Q'` satisfies `Q'(t(x)) = Q(x)`.
    pub fn transformed(&self, t: &Affine) -> Quadric {
        let mi = t.m.inverse();
        let a2 = mi.transpose() * self.a * mi;
        // Q'(y) = (Mi(y - t))ᵀ A Mi(y - t) + b·Mi(y - t) + c
        let bt = mi.transpose() * self.b;
        let b2 = bt - a2 * t.t * 2.0;
        let c2 = t.t.dot(a2 * t.t) - bt.dot(t.t) + self.c;
        Quadric { a: symmetrize(a2), b: b2, c: c2 }
    }

    /// Multiply all coefficients by `s` (> 0 keeps the inside).
    pub fn scaled(&self, s: f64) -> Quadric {
        Quadric { a: mat_scale(&self.a, s), b: self.b * s, c: self.c * s }
    }

    /// Identify the quadric.
    pub fn classify(&self) -> QuadricShape {
        let (vals, vecs) = jacobi_eigen(&self.a);
        let scale = vals.iter().fold(0.0f64, |m, v| m.max(v.abs())).max(self.b.length()).max(self.c.abs());
        if scale == 0.0 {
            return QuadricShape::Other;
        }
        let tol = 1e-10 * scale;
        let lmax = vals.iter().fold(0.0f64, |m, v| m.max(v.abs()));
        let ltol = 1e-9 * lmax.max(1e-300);
        let nzero = vals.iter().filter(|v| v.abs() <= ltol).count();
        if lmax <= tol {
            // linear: b·x + c < 0
            let l = self.b.length();
            if l <= tol {
                return QuadricShape::Other;
            }
            return QuadricShape::HalfSpace { normal: self.b / l, w: -self.c / l };
        }
        // coordinates u = Vᵀ x  (columns of V are eigenvectors)
        let bu = vecs.transpose() * self.b;
        if nzero == 0 {
            // centre: A x0 = -b/2
            let x0 = self.a.inverse() * (self.b * -0.5);
            let k = self.c + self.b.dot(x0) * 0.5;
            if vals.iter().all(|v| *v > 0.0) && k < 0.0 {
                let semi = v3((-k / vals[0]).sqrt(), (-k / vals[1]).sqrt(), (-k / vals[2]).sqrt());
                let frame = right_handed(vecs);
                return QuadricShape::Ellipsoid { centre: x0, frame, semi };
            }
            // double cone: two positive eigenvalues, one negative, k = 0
            let npos = vals.iter().filter(|v| **v > 0.0).count();
            if npos == 2 && k.abs() <= 1e-9 * lmax * x0.dot(x0).max(1.0) {
                let ineg = (0..3).find(|i| vals[*i] < 0.0).unwrap();
                let (i1, i2) = match ineg {
                    0 => (1, 2),
                    1 => (2, 0),
                    _ => (0, 1),
                };
                let (e1, e2) = (vecs.col(i1), vecs.col(i2));
                let ln = -vals[ineg];
                return QuadricShape::Cone {
                    apex: x0,
                    frame: Mat3::from_cols(e1, e2, e1.cross(e2)),
                    kx: (ln / vals[i1]).sqrt(),
                    ky: (ln / vals[i2]).sqrt(),
                };
            }
            // hyperboloid of one sheet: (u/a)² + (v/b)² - (w/c)² < 1
            if npos == 2 && k < 0.0 {
                let ineg = (0..3).find(|i| vals[*i] < 0.0).unwrap();
                let (i1, i2) = match ineg {
                    0 => (1, 2),
                    1 => (2, 0),
                    _ => (0, 1),
                };
                let (e1, e2) = (vecs.col(i1), vecs.col(i2));
                return QuadricShape::Hyperboloid {
                    centre: x0,
                    frame: Mat3::from_cols(e1, e2, e1.cross(e2)),
                    a: (-k / vals[i1]).sqrt(),
                    b: (-k / vals[i2]).sqrt(),
                    c: (-k / -vals[ineg]).sqrt(),
                };
            }
            if vals.iter().all(|v| *v < 0.0) && k > 0.0 {
                // exterior of an ellipsoid
                return QuadricShape::Other;
            }
            return QuadricShape::Other;
        }
        if nzero == 1 {
            let iz = (0..3).find(|i| vals[*i].abs() <= ltol).unwrap();
            let (i1, i2) = match iz {
                0 => (1, 2),
                1 => (2, 0),
                _ => (0, 1),
            };
            let (l1, l2) = (vals[i1], vals[i2]);
            if bu[iz].abs() > 1e-9 * scale.max(1.0) {
                // elliptic paraboloid l1 u² + l2 v² + β w + ... < 0
                if !(l1 > 0.0 && l2 > 0.0) {
                    return QuadricShape::Other;
                }
                let beta = bu[iz];
                let u1 = -bu[i1] / (2.0 * l1);
                let u2 = -bu[i2] / (2.0 * l2);
                // l1 (u-u1)² + l2 (v-u2)² + β (w - w0) < 0
                let w0 = -(self.c - l1 * u1 * u1 - l2 * u2 * u2) / beta;
                let (e1, mut e2) = (vecs.col(i1), vecs.col(i2));
                let mut e3 = e1.cross(e2);
                // orient the axis so that the inside opens towards +w
                let sgn = if beta * vecs.col(iz).dot(e3) > 0.0 { -1.0 } else { 1.0 };
                if sgn < 0.0 {
                    e3 = -e3;
                    e2 = -e2;
                }
                let vertex = e1 * u1 + vecs.col(i2) * u2 + vecs.col(iz) * w0;
                return QuadricShape::Paraboloid {
                    vertex,
                    frame: Mat3::from_cols(e1, e2, e3),
                    // inside: (u/ka)² + (v/kb)² < w   (w ≥ 0 along the axis)
                    ka: (beta.abs() / l1).sqrt(),
                    kb: (beta.abs() / l2).sqrt(),
                };
            }
            if !(l1 > 0.0 && l2 > 0.0) {
                return QuadricShape::Other;
            }
            // complete the square in u1, u2
            let u1 = -bu[i1] / (2.0 * l1);
            let u2 = -bu[i2] / (2.0 * l2);
            let k = self.c - l1 * u1 * u1 - l2 * u2 * u2;
            if k >= 0.0 {
                return QuadricShape::Other;
            }
            let e1 = vecs.col(i1);
            let e2 = vecs.col(i2);
            let e3 = e1.cross(e2);
            let point = e1 * u1 + e2 * u2;
            return QuadricShape::EllipticCylinder {
                point,
                frame: Mat3::from_cols(e1, e2, e3),
                semi_x: (-k / l1).sqrt(),
                semi_y: (-k / l2).sqrt(),
            };
        }
        QuadricShape::Other
    }

    /// Closed triangle mesh of `{Q < 0} ∩ box`, by marching tetrahedra on
    /// an `n³` grid.
    pub fn mesh_in_box(&self, bx: &Aabb, n: usize) -> Mesh {
        let n = n.max(4);
        let size = bx.size();
        let step = v3(size.x / n as f64, size.y / n as f64, size.z / n as f64);
        // grid one cell larger than the box on every side
        let origin = bx.min - step;
        let np = n + 3; // points per axis
        let idx = |i: usize, j: usize, k: usize| (k * np + j) * np + i;
        let pos = |i: usize, j: usize, k: usize| origin + v3(step.x * i as f64, step.y * j as f64, step.z * k as f64);
        let centre = bx.centre();
        let half = size * 0.5;
        let field = |p: Vec3| -> f64 {
            let g = self.gradient(p).length().max(1e-12);
            let q = self.value(p) / g;
            let d = p - centre;
            let bsdf = (d.x.abs() - half.x).max(d.y.abs() - half.y).max(d.z.abs() - half.z);
            q.max(bsdf)
        };
        let mut values = vec![0.0; np * np * np];
        for k in 0..np {
            for j in 0..np {
                for i in 0..np {
                    let mut f = field(pos(i, j, k));
                    if f == 0.0 {
                        f = 1e-12; // avoid degenerate crossings
                    }
                    values[idx(i, j, k)] = f;
                }
            }
        }
        let mut mesh = Mesh { vertices: Vec::new(), triangles: Vec::new() };
        let mut edge_vertex: HashMap<VKey, usize> = HashMap::new();
        let perms = [[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]];
        for k in 0..np - 1 {
            for j in 0..np - 1 {
                for i in 0..np - 1 {
                    let corner = |bits: [usize; 3]| idx(i + bits[0], j + bits[1], k + bits[2]);
                    for perm in &perms {
                        let mut b = [0usize; 3];
                        let mut tet = [0usize; 4];
                        tet[0] = corner(b);
                        b[perm[0]] = 1;
                        tet[1] = corner(b);
                        b[perm[1]] = 1;
                        tet[2] = corner(b);
                        b[perm[2]] = 1;
                        tet[3] = corner(b);
                        march_tet(&tet, &values, &|g| {
                            let i = g % np;
                            let j = (g / np) % np;
                            let k = g / (np * np);
                            pos(i, j, k)
                        }, &mut mesh, &mut edge_vertex);
                    }
                }
            }
        }
        mesh
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Hash)]
enum VKey {
    Node(usize),
    Edge(usize, usize),
}

fn march_tet(
    tet: &[usize; 4],
    values: &[f64],
    pos: &dyn Fn(usize) -> Vec3,
    mesh: &mut Mesh,
    cache: &mut HashMap<VKey, usize>,
) {
    let inside: Vec<usize> = tet.iter().copied().filter(|g| values[*g] < 0.0).collect();
    let outside: Vec<usize> = tet.iter().copied().filter(|g| values[*g] >= 0.0).collect();
    if inside.is_empty() || outside.is_empty() {
        return;
    }
    // crossing point on edge (a inside, b outside); returns (vertex id, edge midpoint)
    let mut vert = |a: usize, b: usize| -> (usize, Vec3) {
        let (fa, fb) = (values[a], values[b]);
        let mut t = fa / (fa - fb);
        const SNAP: f64 = 1e-6;
        let key = if t < SNAP {
            t = 0.0;
            VKey::Node(a)
        } else if t > 1.0 - SNAP {
            t = 1.0;
            VKey::Node(b)
        } else {
            VKey::Edge(a.min(b), a.max(b))
        };
        let mid = (pos(a) + pos(b)) * 0.5;
        if let Some(v) = cache.get(&key) {
            return (*v, mid);
        }
        let p = pos(a).lerp(pos(b), t);
        mesh.vertices.push(p);
        let id = mesh.vertices.len() - 1;
        cache.insert(key, id);
        (id, mid)
    };
    let cin = inside.iter().fold(Vec3::ZERO, |s, g| s + pos(*g)) / inside.len() as f64;
    let cout = outside.iter().fold(Vec3::ZERO, |s, g| s + pos(*g)) / outside.len() as f64;
    let dir = cout - cin;
    let mut tris: Vec<[(usize, Vec3); 3]> = Vec::new();
    match inside.len() {
        1 => {
            let a = inside[0];
            tris.push([vert(a, outside[0]), vert(a, outside[1]), vert(a, outside[2])]);
        }
        3 => {
            let a = outside[0];
            tris.push([vert(inside[0], a), vert(inside[1], a), vert(inside[2], a)]);
        }
        _ => {
            let (i0, i1) = (inside[0], inside[1]);
            let (o0, o1) = (outside[0], outside[1]);
            let p00 = vert(i0, o0);
            let p01 = vert(i0, o1);
            let p11 = vert(i1, o1);
            let p10 = vert(i1, o0);
            tris.push([p00, p01, p11]);
            tris.push([p00, p11, p10]);
        }
    }
    for t in tris {
        let mut ids = [t[0].0, t[1].0, t[2].0];
        if ids[0] == ids[1] || ids[1] == ids[2] || ids[0] == ids[2] {
            continue; // collapsed onto a grid node
        }
        // orientation from the (never degenerate) edge midpoints
        let n = (t[1].1 - t[0].1).cross(t[2].1 - t[0].1);
        if n.dot(dir) < 0.0 {
            ids.swap(1, 2);
        }
        mesh.triangles.push(ids);
    }
}

fn symmetrize(a: Mat3) -> Mat3 {
    let mut m = a.m;
    for i in 0..3 {
        for j in i + 1..3 {
            let v = 0.5 * (m[i][j] + m[j][i]);
            m[i][j] = v;
            m[j][i] = v;
        }
    }
    Mat3 { m }
}

fn mat_scale(a: &Mat3, s: f64) -> Mat3 {
    let mut m = a.m;
    for row in &mut m {
        for v in row.iter_mut() {
            *v *= s;
        }
    }
    Mat3 { m }
}

fn right_handed(m: Mat3) -> Mat3 {
    if m.det() < 0.0 {
        Mat3::from_cols(m.col(0), m.col(1), -m.col(2))
    } else {
        m
    }
}

/// Eigen-decomposition of a symmetric 3x3 matrix (cyclic Jacobi).
/// Returns eigenvalues and a matrix whose columns are the eigenvectors.
#[allow(clippy::needless_range_loop)]
pub fn jacobi_eigen(a: &Mat3) -> ([f64; 3], Mat3) {
    let mut m = symmetrize(*a).m;
    let mut v = Mat3::IDENTITY.m;
    for _sweep in 0..64 {
        let off = m[0][1].abs() + m[0][2].abs() + m[1][2].abs();
        let diag = m[0][0].abs() + m[1][1].abs() + m[2][2].abs();
        if off <= 1e-15 * diag.max(1e-300) || off == 0.0 {
            break;
        }
        for (p, q) in [(0usize, 1usize), (0, 2), (1, 2)] {
            if m[p][q].abs() < 1e-300 {
                continue;
            }
            let theta = (m[q][q] - m[p][p]) / (2.0 * m[p][q]);
            let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
            let t = if theta == 0.0 { 1.0 } else { t };
            let c = 1.0 / (t * t + 1.0).sqrt();
            let s = t * c;
            // rotate rows/cols p,q
            for k in 0..3 {
                let mkp = m[k][p];
                let mkq = m[k][q];
                m[k][p] = c * mkp - s * mkq;
                m[k][q] = s * mkp + c * mkq;
            }
            for k in 0..3 {
                let mpk = m[p][k];
                let mqk = m[q][k];
                m[p][k] = c * mpk - s * mqk;
                m[q][k] = s * mpk + c * mqk;
            }
            for row in &mut v {
                let vp = row[p];
                let vq = row[q];
                row[p] = c * vp - s * vq;
                row[q] = s * vp + c * vq;
            }
        }
    }
    ([m[0][0], m[1][1], m[2][2]], Mat3 { m: v })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn classify_shapes() {
        // sphere r=2 at (1,0,0): x²+y²+z² - 2x + 1 - 4
        let q = Quadric::from_coefficients(1.0, 1.0, 1.0, 0.0, 0.0, 0.0, -2.0, 0.0, 0.0, -3.0);
        match q.classify() {
            QuadricShape::Ellipsoid { centre, semi, .. } => {
                assert!((centre - v3(1.0, 0.0, 0.0)).length() < 1e-9);
                assert!((semi - v3(2.0, 2.0, 2.0)).length() < 1e-9);
            }
            s => panic!("{s:?}"),
        }
        // rotated cylinder
        let cyl = Quadric::from_coefficients(1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -9.0);
        let t = Affine::new(Mat3::rot_x(0.4) * Mat3::rot_y(0.3), v3(1.0, 2.0, 3.0));
        let c2 = cyl.transformed(&t);
        assert!(c2.value(t.apply(v3(3.0, 0.0, 7.0))).abs() < 1e-9);
        match c2.classify() {
            QuadricShape::EllipticCylinder { point, frame, semi_x, semi_y } => {
                assert!((semi_x - 3.0).abs() < 1e-9 && (semi_y - 3.0).abs() < 1e-9);
                // axis direction is the transformed z axis
                let ax = t.m * v3(0.0, 0.0, 1.0);
                assert!(frame.col(2).cross(ax).length() < 1e-9);
                // point lies on the axis
                let d = point - t.t;
                assert!(d.cross(ax).length() < 1e-9);
            }
            s => panic!("{s:?}"),
        }
    }

    #[test]
    fn marching_tets_volume() {
        let q = Quadric::from_coefficients(1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -100.0);
        let m = q.mesh_in_box(&Aabb::new(v3(-20.0, -20.0, -20.0), v3(20.0, 20.0, 20.0)), 40);
        assert!(m.is_closed());
        let v = m.volume();
        let exact = 4.0 / 3.0 * std::f64::consts::PI * 1000.0;
        assert!((v - exact).abs() / exact < 0.03, "{v} vs {exact}");
        // clipped by the box: half-space-ish paraboloid z > x² + y² - 50 inside |z|<10
        let p = Quadric::from_coefficients(1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -1.0, -50.0);
        let m = p.mesh_in_box(&Aabb::new(v3(-20.0, -20.0, -10.0), v3(20.0, 20.0, 10.0)), 40);
        assert!(m.is_closed());
        // exact: ∫_{-10}^{10} π(50+z) dz = π*1000
        let exact = std::f64::consts::PI * 1000.0;
        assert!((m.volume() - exact).abs() / exact < 0.03, "{}", m.volume());
    }
}
