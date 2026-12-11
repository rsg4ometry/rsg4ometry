//! FLUKA bodies (pyg4ometry `fluka.body`). All lengths in mm.

use super::{EX, EY, EZ};
use crate::convert::mesh_to_tessellated;
use crate::error::{Error, Result};
use crate::math::{v3, Aabb, Affine, Mat3, Vec3};
use crate::mesh::Mesh;
use crate::quadric::{Quadric, QuadricShape};
use crate::registry::Registry;
use crate::solid::{RZPoint, Solid, SolidKind};
use std::f64::consts::PI;

/// A FLUKA body. "Inside" is the region selected by `+body`.
#[derive(Clone, Debug, PartialEq)]
pub enum Body {
    /// Axis-aligned box.
    Rpp { min: Vec3, max: Vec3 },
    /// General box: corner `v`, three perpendicular edges.
    Box { v: Vec3, h1: Vec3, h2: Vec3, h3: Vec3 },
    Sph { centre: Vec3, r: f64 },
    /// Right circular cylinder: base centre `v`, axis vector `h`.
    Rcc { v: Vec3, h: Vec3, r: f64 },
    /// Right elliptical cylinder; `r1`, `r2` are the semi-axis vectors.
    Rec { v: Vec3, h: Vec3, r1: Vec3, r2: Vec3 },
    /// Truncated right cone: radius `r1` at `v`, `r2` at `v + h`.
    Trc { v: Vec3, h: Vec3, r1: f64, r2: f64 },
    /// Ellipsoid of revolution: foci and full major-axis length.
    Ell { f1: Vec3, f2: Vec3, length: f64 },
    /// Right-angle wedge (`WED`; `raw` marks the `RAW` alias).
    Wed { v: Vec3, h1: Vec3, h2: Vec3, h3: Vec3, raw: bool },
    /// Arbitrary convex polyhedron: 8 vertices and 6 face numbers.
    Arb { vertices: [Vec3; 8], faces: [f64; 6] },
    /// Half space z < `z`.
    Xyp { z: f64 },
    /// Half space y < `y`.
    Xzp { y: f64 },
    /// Half space x < `x`.
    Yzp { x: f64 },
    /// Half space n·(x - p) < 0.
    Pla { normal: Vec3, point: Vec3 },
    /// Infinite circular cylinder parallel to x through (y, z).
    Xcc { y: f64, z: f64, r: f64 },
    /// Parallel to y through (z, x).
    Ycc { z: f64, x: f64, r: f64 },
    /// Parallel to z through (x, y).
    Zcc { x: f64, y: f64, r: f64 },
    /// Infinite elliptical cylinder parallel to x.
    Xec { y: f64, z: f64, ly: f64, lz: f64 },
    Yec { z: f64, x: f64, lz: f64, lx: f64 },
    Zec { x: f64, y: f64, lx: f64, ly: f64 },
    /// Generic quadric (mm units), inside `Q < 0`.
    Qua(Quadric),
    /// Elliptical torus (not a FLUKA body; used for MCNP `TX/TY/TZ`):
    /// `a` major radius, `b` semi-axis along the axis, `c` radial semi-axis.
    Torus { centre: Vec3, axis: Vec3, a: f64, b: f64, c: f64 },
}

fn perp_frame(h: Vec3) -> Mat3 {
    Mat3::frame_z(h)
}

/// Columns e1, e2, e3 → right-handed frame (swapping e1/e2 if needed);
/// returns the frame and whether a swap happened.
fn frame3(e1: Vec3, e2: Vec3, e3: Vec3) -> (Mat3, bool) {
    let (a, b, c) = (e1.normalized(), e2.normalized(), e3.normalized());
    if a.cross(b).dot(c) >= 0.0 {
        (Mat3::frame_xy(a, b), false)
    } else {
        (Mat3::frame_xy(b, a), true)
    }
}

impl Body {
    /// FLUKA keyword.
    pub fn type_name(&self) -> &'static str {
        match self {
            Body::Rpp { .. } => "RPP",
            Body::Box { .. } => "BOX",
            Body::Sph { .. } => "SPH",
            Body::Rcc { .. } => "RCC",
            Body::Rec { .. } => "REC",
            Body::Trc { .. } => "TRC",
            Body::Ell { .. } => "ELL",
            Body::Wed { raw: false, .. } => "WED",
            Body::Wed { raw: true, .. } => "RAW",
            Body::Arb { .. } => "ARB",
            Body::Xyp { .. } => "XYP",
            Body::Xzp { .. } => "XZP",
            Body::Yzp { .. } => "YZP",
            Body::Pla { .. } => "PLA",
            Body::Xcc { .. } => "XCC",
            Body::Ycc { .. } => "YCC",
            Body::Zcc { .. } => "ZCC",
            Body::Xec { .. } => "XEC",
            Body::Yec { .. } => "YEC",
            Body::Zec { .. } => "ZEC",
            Body::Qua(_) => "QUA",
            Body::Torus { .. } => "TORUS",
        }
    }

    /// Build from a FLUKA keyword and its parameters in **cm**.
    pub fn from_fluka(kind: &str, p: &[f64]) -> Result<Body> {
        let need = |n: usize| -> Result<()> {
            if p.len() < n {
                Err(Error::Invalid(format!("FLUKA body {kind} needs {n} parameters, got {}", p.len())))
            } else {
                Ok(())
            }
        };
        let mm = |i: usize| p[i] * 10.0;
        let vec = |i: usize| v3(p[i] * 10.0, p[i + 1] * 10.0, p[i + 2] * 10.0);
        Ok(match kind {
            "RPP" => {
                need(6)?;
                Body::Rpp { min: v3(mm(0), mm(2), mm(4)), max: v3(mm(1), mm(3), mm(5)) }
            }
            "BOX" => {
                need(12)?;
                Body::Box { v: vec(0), h1: vec(3), h2: vec(6), h3: vec(9) }
            }
            "SPH" => {
                need(4)?;
                Body::Sph { centre: vec(0), r: mm(3) }
            }
            "RCC" => {
                need(7)?;
                Body::Rcc { v: vec(0), h: vec(3), r: mm(6) }
            }
            "REC" => {
                need(12)?;
                Body::Rec { v: vec(0), h: vec(3), r1: vec(6), r2: vec(9) }
            }
            "TRC" => {
                need(8)?;
                Body::Trc { v: vec(0), h: vec(3), r1: mm(6), r2: mm(7) }
            }
            "ELL" => {
                need(7)?;
                Body::Ell { f1: vec(0), f2: vec(3), length: mm(6) }
            }
            "WED" | "RAW" => {
                need(12)?;
                Body::Wed { v: vec(0), h1: vec(3), h2: vec(6), h3: vec(9), raw: kind == "RAW" }
            }
            "ARB" => {
                need(30)?;
                let mut vertices = [Vec3::ZERO; 8];
                for (i, v) in vertices.iter_mut().enumerate() {
                    *v = vec(3 * i);
                }
                let mut faces = [0.0; 6];
                faces.copy_from_slice(&p[24..30]);
                Body::Arb { vertices, faces }
            }
            "XYP" => {
                need(1)?;
                Body::Xyp { z: mm(0) }
            }
            "XZP" => {
                need(1)?;
                Body::Xzp { y: mm(0) }
            }
            "YZP" => {
                need(1)?;
                Body::Yzp { x: mm(0) }
            }
            "PLA" => {
                need(6)?;
                Body::Pla { normal: v3(p[0], p[1], p[2]), point: vec(3) }
            }
            "XCC" => {
                need(3)?;
                Body::Xcc { y: mm(0), z: mm(1), r: mm(2) }
            }
            "YCC" => {
                need(3)?;
                Body::Ycc { z: mm(0), x: mm(1), r: mm(2) }
            }
            "ZCC" => {
                need(3)?;
                Body::Zcc { x: mm(0), y: mm(1), r: mm(2) }
            }
            "XEC" => {
                need(4)?;
                Body::Xec { y: mm(0), z: mm(1), ly: mm(2), lz: mm(3) }
            }
            "YEC" => {
                need(4)?;
                Body::Yec { z: mm(0), x: mm(1), lz: mm(2), lx: mm(3) }
            }
            "ZEC" => {
                need(4)?;
                Body::Zec { x: mm(0), y: mm(1), lx: mm(2), ly: mm(3) }
            }
            "QUA" => {
                need(10)?;
                // coefficients refer to cm coordinates: x_cm = x_mm / 10
                Body::Qua(Quadric::from_coefficients(
                    p[0] / 100.0,
                    p[1] / 100.0,
                    p[2] / 100.0,
                    p[3] / 100.0,
                    p[4] / 100.0,
                    p[5] / 100.0,
                    p[6] / 10.0,
                    p[7] / 10.0,
                    p[8] / 10.0,
                    p[9],
                ))
            }
            _ => return Err(Error::Unsupported(format!("FLUKA body type `{kind}`"))),
        })
    }

    /// Parameters in **cm** in FLUKA order.
    pub fn fluka_parameters(&self) -> Result<Vec<f64>> {
        let c = |x: f64| x / 10.0;
        let cv = |v: &Vec3| [v.x / 10.0, v.y / 10.0, v.z / 10.0];
        let mut out = Vec::new();
        match self {
            Body::Rpp { min, max } => out.extend([c(min.x), c(max.x), c(min.y), c(max.y), c(min.z), c(max.z)]),
            Body::Box { v, h1, h2, h3 } | Body::Wed { v, h1, h2, h3, .. } => {
                for x in [v, h1, h2, h3] {
                    out.extend(cv(x));
                }
            }
            Body::Sph { centre, r } => {
                out.extend(cv(centre));
                out.push(c(*r));
            }
            Body::Rcc { v, h, r } => {
                out.extend(cv(v));
                out.extend(cv(h));
                out.push(c(*r));
            }
            Body::Rec { v, h, r1, r2 } => {
                for x in [v, h, r1, r2] {
                    out.extend(cv(x));
                }
            }
            Body::Trc { v, h, r1, r2 } => {
                out.extend(cv(v));
                out.extend(cv(h));
                out.extend([c(*r1), c(*r2)]);
            }
            Body::Ell { f1, f2, length } => {
                out.extend(cv(f1));
                out.extend(cv(f2));
                out.push(c(*length));
            }
            Body::Arb { vertices, faces } => {
                for v in vertices {
                    out.extend(cv(v));
                }
                out.extend(faces);
            }
            Body::Xyp { z } => out.push(c(*z)),
            Body::Xzp { y } => out.push(c(*y)),
            Body::Yzp { x } => out.push(c(*x)),
            Body::Pla { normal, point } => {
                out.extend([normal.x, normal.y, normal.z]);
                out.extend(cv(point));
            }
            Body::Xcc { y, z, r } => out.extend([c(*y), c(*z), c(*r)]),
            Body::Ycc { z, x, r } => out.extend([c(*z), c(*x), c(*r)]),
            Body::Zcc { x, y, r } => out.extend([c(*x), c(*y), c(*r)]),
            Body::Xec { y, z, ly, lz } => out.extend([c(*y), c(*z), c(*ly), c(*lz)]),
            Body::Yec { z, x, lz, lx } => out.extend([c(*z), c(*x), c(*lz), c(*lx)]),
            Body::Zec { x, y, lx, ly } => out.extend([c(*x), c(*y), c(*lx), c(*ly)]),
            Body::Qua(q) => {
                let k = q.coefficients();
                out.extend(k[..6].iter().map(|v| v * 100.0));
                out.extend(k[6..9].iter().map(|v| v * 10.0));
                out.push(k[9]);
            }
            Body::Torus { .. } => return Err(Error::Unsupported("torus bodies cannot be written to FLUKA".into())),
        }
        Ok(out)
    }

    /// True for half spaces, infinite cylinders and (non-ellipsoid) quadrics.
    pub fn is_infinite(&self) -> bool {
        match self {
            Body::Xyp { .. }
            | Body::Xzp { .. }
            | Body::Yzp { .. }
            | Body::Pla { .. }
            | Body::Xcc { .. }
            | Body::Ycc { .. }
            | Body::Zcc { .. }
            | Body::Xec { .. }
            | Body::Yec { .. }
            | Body::Zec { .. } => true,
            Body::Qua(q) => !matches!(q.classify(), QuadricShape::Ellipsoid { .. }),
            _ => false,
        }
    }

    /// Plane representation (unit normal, point) of half-space bodies.
    pub fn as_plane(&self) -> Option<(Vec3, Vec3)> {
        match self {
            Body::Xyp { z } => Some((EZ, v3(0.0, 0.0, *z))),
            Body::Xzp { y } => Some((EY, v3(0.0, *y, 0.0))),
            Body::Yzp { x } => Some((EX, v3(*x, 0.0, 0.0))),
            Body::Pla { normal, point } => {
                let n = normal.normalized();
                // closest point to the origin
                Some((n, n * n.dot(*point)))
            }
            Body::Qua(q) => match q.classify() {
                QuadricShape::HalfSpace { normal, w } => Some((normal, normal * w)),
                _ => None,
            },
            _ => None,
        }
    }

    /// Bounding box of finite bodies.
    pub fn finite_aabb(&self) -> Option<Aabb> {
        let pts: Vec<Vec3> = match self {
            Body::Rpp { min, max } => vec![*min, *max],
            Body::Box { v, h1, h2, h3 } => {
                let mut p = Vec::new();
                for i in 0..8 {
                    let mut q = *v;
                    if i & 1 != 0 {
                        q += *h1;
                    }
                    if i & 2 != 0 {
                        q += *h2;
                    }
                    if i & 4 != 0 {
                        q += *h3;
                    }
                    p.push(q);
                }
                p
            }
            Body::Wed { v, h1, h2, h3, .. } => vec![*v, *v + *h1, *v + *h2, *v + *h3, *v + *h1 + *h3, *v + *h2 + *h3],
            Body::Sph { centre, r } => vec![*centre - v3(*r, *r, *r), *centre + v3(*r, *r, *r)],
            Body::Rcc { v, h, r } => disc_box(*v, *h, *r, *r),
            Body::Trc { v, h, r1, r2 } => disc_box(*v, *h, *r1, *r2),
            Body::Rec { v, h, r1, r2 } => {
                let m = r1.length().max(r2.length());
                disc_box(*v, *h, m, m)
            }
            Body::Ell { f1, f2, length } => {
                let a = length / 2.0;
                let c = (*f1 + *f2) * 0.5;
                vec![c - v3(a, a, a), c + v3(a, a, a)]
            }
            Body::Arb { vertices, .. } => vertices.to_vec(),
            Body::Torus { centre, a, b, c, .. } => {
                let r = a + b.max(*c);
                vec![*centre - v3(r, r, r), *centre + v3(r, r, r)]
            }
            Body::Qua(q) => match q.classify() {
                QuadricShape::Ellipsoid { centre, frame, semi } => {
                    let m = semi.x.max(semi.y).max(semi.z);
                    let _ = frame;
                    vec![centre - v3(m, m, m), centre + v3(m, m, m)]
                }
                _ => return None,
            },
            _ => return None,
        };
        Aabb::from_points(pts)
    }

    /// Point classification (`+body`).
    pub fn contains(&self, p: Vec3) -> bool {
        match self {
            Body::Rpp { min, max } => p.x > min.x && p.x < max.x && p.y > min.y && p.y < max.y && p.z > min.z && p.z < max.z,
            Body::Box { v, h1, h2, h3 } => {
                let d = p - *v;
                [h1, h2, h3].iter().all(|h| {
                    let t = d.dot(**h) / h.dot(**h);
                    t > 0.0 && t < 1.0
                })
            }
            Body::Wed { v, h1, h2, h3, .. } => {
                let d = p - *v;
                let a = d.dot(*h1) / h1.dot(*h1);
                let b = d.dot(*h2) / h2.dot(*h2);
                let c = d.dot(*h3) / h3.dot(*h3);
                a > 0.0 && b > 0.0 && a + b < 1.0 && c > 0.0 && c < 1.0
            }
            Body::Sph { centre, r } => (p - *centre).length() < *r,
            Body::Rcc { v, h, r } => {
                let (t, rho) = axial(p, *v, *h);
                t > 0.0 && t < 1.0 && rho.length() < *r
            }
            Body::Trc { v, h, r1, r2 } => {
                let (t, rho) = axial(p, *v, *h);
                t > 0.0 && t < 1.0 && rho.length() < r1 + t * (r2 - r1)
            }
            Body::Rec { v, h, r1, r2 } => {
                let (t, rho) = axial(p, *v, *h);
                let a = rho.dot(*r1) / r1.dot(*r1);
                let b = rho.dot(*r2) / r2.dot(*r2);
                t > 0.0 && t < 1.0 && a * a + b * b < 1.0
            }
            Body::Ell { f1, f2, length } => (p - *f1).length() + (p - *f2).length() < *length,
            Body::Arb { .. } => self.arb_planes().iter().all(|(n, q)| n.dot(p - *q) < 0.0),
            Body::Xyp { z } => p.z < *z,
            Body::Xzp { y } => p.y < *y,
            Body::Yzp { x } => p.x < *x,
            Body::Pla { normal, point } => normal.dot(p - *point) < 0.0,
            Body::Xcc { y, z, r } => (p.y - y).powi(2) + (p.z - z).powi(2) < r * r,
            Body::Ycc { z, x, r } => (p.z - z).powi(2) + (p.x - x).powi(2) < r * r,
            Body::Zcc { x, y, r } => (p.x - x).powi(2) + (p.y - y).powi(2) < r * r,
            Body::Xec { y, z, ly, lz } => ((p.y - y) / ly).powi(2) + ((p.z - z) / lz).powi(2) < 1.0,
            Body::Yec { z, x, lz, lx } => ((p.z - z) / lz).powi(2) + ((p.x - x) / lx).powi(2) < 1.0,
            Body::Zec { x, y, lx, ly } => ((p.x - x) / lx).powi(2) + ((p.y - y) / ly).powi(2) < 1.0,
            Body::Qua(q) => q.value(p) < 0.0,
            Body::Torus { centre, axis, a, b, c } => {
                let d = p - *centre;
                let ax = axis.normalized();
                let h = d.dot(ax);
                let rho = (d - ax * h).length();
                ((rho - a) / c).powi(2) + (h / b).powi(2) < 1.0
            }
        }
    }

    /// Outward face planes (normal, point) of an ARB.
    pub fn arb_planes(&self) -> Vec<(Vec3, Vec3)> {
        let Body::Arb { vertices, faces } = self else { return Vec::new() };
        let polys = arb_faces(vertices, faces);
        let used: Vec<usize> = {
            let mut u: Vec<usize> = polys.iter().flatten().copied().collect();
            u.sort();
            u.dedup();
            u
        };
        let centroid = used.iter().fold(Vec3::ZERO, |s, i| s + vertices[*i]) / used.len().max(1) as f64;
        let mut out = Vec::new();
        for f in polys {
            let pts: Vec<Vec3> = f.iter().map(|i| vertices[*i]).collect();
            let mut n = Vec3::ZERO;
            for i in 0..pts.len() {
                n += pts[i].cross(pts[(i + 1) % pts.len()]);
            }
            if n.length() < 1e-14 {
                continue;
            }
            let mut n = n.normalized();
            let c = pts.iter().fold(Vec3::ZERO, |s, p| s + *p) / pts.len() as f64;
            if n.dot(centroid - c) > 0.0 {
                n = -n;
            }
            out.push((n, c));
        }
        out
    }

    /// The body after transforming space by `t` (expansion, translation,
    /// roto-translation are all baked into the parameters).
    pub fn transformed(&self, t: &Affine) -> Result<Body> {
        if t.is_identity(0.0) {
            return Ok(self.clone());
        }
        let lin = |v: &Vec3| t.m * *v;
        let pt = |v: &Vec3| t.apply(*v);
        let scale = t.m.similarity_scale();
        let s = || scale.ok_or_else(|| Error::Unsupported("non-similarity transform of a FLUKA body".into()));
        let pure_translation = t.m.is_identity(1e-14);
        Ok(match self {
            Body::Rpp { min, max } => {
                if pure_translation {
                    Body::Rpp { min: pt(min), max: pt(max) }
                } else {
                    let d = *max - *min;
                    Body::Box { v: pt(min), h1: lin(&v3(d.x, 0.0, 0.0)), h2: lin(&v3(0.0, d.y, 0.0)), h3: lin(&v3(0.0, 0.0, d.z)) }
                }
            }
            Body::Box { v, h1, h2, h3 } => Body::Box { v: pt(v), h1: lin(h1), h2: lin(h2), h3: lin(h3) },
            Body::Wed { v, h1, h2, h3, raw } => Body::Wed { v: pt(v), h1: lin(h1), h2: lin(h2), h3: lin(h3), raw: *raw },
            Body::Sph { centre, r } => Body::Sph { centre: pt(centre), r: r * s()? },
            Body::Rcc { v, h, r } => Body::Rcc { v: pt(v), h: lin(h), r: r * s()? },
            Body::Trc { v, h, r1, r2 } => {
                let k = s()?;
                Body::Trc { v: pt(v), h: lin(h), r1: r1 * k, r2: r2 * k }
            }
            Body::Rec { v, h, r1, r2 } => Body::Rec { v: pt(v), h: lin(h), r1: lin(r1), r2: lin(r2) },
            Body::Ell { f1, f2, length } => Body::Ell { f1: pt(f1), f2: pt(f2), length: length * s()? },
            Body::Arb { vertices, faces } => {
                let mut v = *vertices;
                v.iter_mut().for_each(|x| *x = t.apply(*x));
                Body::Arb { vertices: v, faces: *faces }
            }
            Body::Xyp { .. } | Body::Xzp { .. } | Body::Yzp { .. } | Body::Pla { .. } => {
                let (n, p) = self.as_plane().unwrap();
                if pure_translation {
                    let p2 = pt(&p);
                    match self {
                        Body::Xyp { .. } => Body::Xyp { z: p2.z },
                        Body::Xzp { .. } => Body::Xzp { y: p2.y },
                        Body::Yzp { .. } => Body::Yzp { x: p2.x },
                        _ => Body::Pla { normal: n, point: p2 },
                    }
                } else {
                    let n2 = (t.m.inverse().transpose() * n).normalized();
                    Body::Pla { normal: n2, point: pt(&p) }
                }
            }
            Body::Xcc { y, z, r } if pure_translation => Body::Xcc { y: y + t.t.y, z: z + t.t.z, r: *r },
            Body::Ycc { z, x, r } if pure_translation => Body::Ycc { z: z + t.t.z, x: x + t.t.x, r: *r },
            Body::Zcc { x, y, r } if pure_translation => Body::Zcc { x: x + t.t.x, y: y + t.t.y, r: *r },
            Body::Xec { y, z, ly, lz } if pure_translation => Body::Xec { y: y + t.t.y, z: z + t.t.z, ly: *ly, lz: *lz },
            Body::Yec { z, x, lz, lx } if pure_translation => Body::Yec { z: z + t.t.z, x: x + t.t.x, lz: *lz, lx: *lx },
            Body::Zec { x, y, lx, ly } if pure_translation => Body::Zec { x: x + t.t.x, y: y + t.t.y, lx: *lx, ly: *ly },
            Body::Xcc { .. } | Body::Ycc { .. } | Body::Zcc { .. } | Body::Xec { .. } | Body::Yec { .. } | Body::Zec { .. } => {
                Body::Qua(self.to_quadric().unwrap().transformed(t))
            }
            Body::Qua(q) => Body::Qua(q.transformed(t)),
            Body::Torus { centre, axis, a, b, c } => {
                let k = s()?;
                Body::Torus { centre: pt(centre), axis: lin(axis).normalized(), a: a * k, b: b * k, c: c * k }
            }
        })
    }

    /// Quadric form of cylinders, spheres and half spaces.
    pub fn to_quadric(&self) -> Option<Quadric> {
        let q = |axx, ayy, azz, ax, ay, az, a0| Quadric::from_coefficients(axx, ayy, azz, 0.0, 0.0, 0.0, ax, ay, az, a0);
        Some(match self {
            Body::Xcc { y, z, r } => q(0.0, 1.0, 1.0, 0.0, -2.0 * y, -2.0 * z, y * y + z * z - r * r),
            Body::Ycc { z, x, r } => q(1.0, 0.0, 1.0, -2.0 * x, 0.0, -2.0 * z, x * x + z * z - r * r),
            Body::Zcc { x, y, r } => q(1.0, 1.0, 0.0, -2.0 * x, -2.0 * y, 0.0, x * x + y * y - r * r),
            Body::Xec { y, z, ly, lz } => {
                let (a, b) = (1.0 / (ly * ly), 1.0 / (lz * lz));
                q(0.0, a, b, 0.0, -2.0 * a * y, -2.0 * b * z, a * y * y + b * z * z - 1.0)
            }
            Body::Yec { z, x, lz, lx } => {
                let (a, b) = (1.0 / (lx * lx), 1.0 / (lz * lz));
                q(a, 0.0, b, -2.0 * a * x, 0.0, -2.0 * b * z, a * x * x + b * z * z - 1.0)
            }
            Body::Zec { x, y, lx, ly } => {
                let (a, b) = (1.0 / (lx * lx), 1.0 / (ly * ly));
                q(a, b, 0.0, -2.0 * a * x, -2.0 * b * y, 0.0, a * x * x + b * y * y - 1.0)
            }
            Body::Sph { centre: c, r } => q(1.0, 1.0, 1.0, -2.0 * c.x, -2.0 * c.y, -2.0 * c.z, c.dot(*c) - r * r),
            Body::Qua(qq) => *qq,
            _ => {
                let (n, p) = self.as_plane()?;
                q(0.0, 0.0, 0.0, n.x, n.y, n.z, -n.dot(p))
            }
        })
    }

    /// The body grown (`d > 0`) or shrunk (`d < 0`) by `d` mm (length safety).
    pub fn grown(&self, d: f64) -> Body {
        if d == 0.0 {
            return self.clone();
        }
        let dv = v3(d, d, d);
        match self {
            Body::Rpp { min, max } => Body::Rpp { min: *min - dv, max: *max + dv },
            Body::Box { v, h1, h2, h3 } => {
                let (u1, u2, u3) = (h1.normalized(), h2.normalized(), h3.normalized());
                Body::Box { v: *v - (u1 + u2 + u3) * d, h1: *h1 + u1 * 2.0 * d, h2: *h2 + u2 * 2.0 * d, h3: *h3 + u3 * 2.0 * d }
            }
            Body::Wed { v, h1, h2, h3, raw } => {
                let (u1, u2, u3) = (h1.normalized(), h2.normalized(), h3.normalized());
                Body::Wed {
                    v: *v - (u1 + u2 + u3) * d,
                    h1: *h1 + u1 * 2.0 * d,
                    h2: *h2 + u2 * 2.0 * d,
                    h3: *h3 + u3 * 2.0 * d,
                    raw: *raw,
                }
            }
            Body::Sph { centre, r } => Body::Sph { centre: *centre, r: r + d },
            Body::Rcc { v, h, r } => {
                let u = h.normalized();
                Body::Rcc { v: *v - u * d, h: *h + u * 2.0 * d, r: r + d }
            }
            Body::Trc { v, h, r1, r2 } => {
                let u = h.normalized();
                Body::Trc { v: *v - u * d, h: *h + u * 2.0 * d, r1: r1 + d, r2: r2 + d }
            }
            Body::Rec { v, h, r1, r2 } => {
                let u = h.normalized();
                Body::Rec { v: *v - u * d, h: *h + u * 2.0 * d, r1: *r1 + r1.normalized() * d, r2: *r2 + r2.normalized() * d }
            }
            Body::Ell { f1, f2, length } => Body::Ell { f1: *f1, f2: *f2, length: length + 2.0 * d },
            Body::Arb { vertices, faces } => {
                let c = vertices.iter().fold(Vec3::ZERO, |s, v| s + *v) / 8.0;
                let mut v = *vertices;
                v.iter_mut().for_each(|x| *x = *x + (*x - c).normalized() * d);
                Body::Arb { vertices: v, faces: *faces }
            }
            Body::Xyp { z } => Body::Xyp { z: z + d },
            Body::Xzp { y } => Body::Xzp { y: y + d },
            Body::Yzp { x } => Body::Yzp { x: x + d },
            Body::Pla { normal, point } => Body::Pla { normal: *normal, point: *point + normal.normalized() * d },
            Body::Xcc { y, z, r } => Body::Xcc { y: *y, z: *z, r: r + d },
            Body::Ycc { z, x, r } => Body::Ycc { z: *z, x: *x, r: r + d },
            Body::Zcc { x, y, r } => Body::Zcc { x: *x, y: *y, r: r + d },
            Body::Xec { y, z, ly, lz } => Body::Xec { y: *y, z: *z, ly: ly + d, lz: lz + d },
            Body::Yec { z, x, lz, lx } => Body::Yec { z: *z, x: *x, lz: lz + d, lx: lx + d },
            Body::Zec { x, y, lx, ly } => Body::Zec { x: *x, y: *y, lx: lx + d, ly: ly + d },
            Body::Qua(q) => Body::Qua(*q),
            Body::Torus { centre, axis, a, b, c } => Body::Torus { centre: *centre, axis: *axis, a: *a, b: b + d, c: c + d },
        }
    }

    /// Add a Geant4 solid named `name` representing this body to `reg`
    /// and return its frame (solid coordinates → world). Infinite bodies
    /// are made finite so that they cover `aabb` (or a cube of side
    /// `infinity` around the origin if `aabb` is `None`).
    pub fn to_geant4(&self, name: &str, reg: &mut Registry, aabb: Option<&Aabb>, infinity: f64, quadric_resolution: usize) -> Result<Affine> {
        // size of finite representations of infinite bodies
        let (centre, length) = match aabb {
            Some(b) => (b.centre(), (2.2 * b.diagonal()).max(1e-3)),
            None => (Vec3::ZERO, infinity),
        };
        let add = |reg: &mut Registry, s: Solid| reg.add_solid(s);
        match self {
            Body::Rpp { min, max } => {
                let d = *max - *min;
                add(reg, Solid::box_(name, d.x, d.y, d.z))?;
                Ok(Affine::translation((*min + *max) * 0.5))
            }
            Body::Box { v, h1, h2, h3 } => {
                let (m, swapped) = frame3(*h1, *h2, *h3);
                let (a, b) = if swapped { (h2.length(), h1.length()) } else { (h1.length(), h2.length()) };
                add(reg, Solid::box_(name, a, b, h3.length()))?;
                Ok(Affine::new(m, *v + (*h1 + *h2 + *h3) * 0.5))
            }
            Body::Sph { centre, r } => {
                add(reg, Solid::orb(name, *r))?;
                Ok(Affine::translation(*centre))
            }
            Body::Rcc { v, h, r } => {
                add(reg, Solid::tubs(name, 0.0, *r, h.length(), 0.0, "2*pi"))?;
                Ok(Affine::new(perp_frame(*h), *v + *h * 0.5))
            }
            Body::Trc { v, h, r1, r2 } => {
                add(reg, Solid::cons(name, 0.0, *r1, 0.0, *r2, h.length(), 0.0, "2*pi"))?;
                Ok(Affine::new(perp_frame(*h), *v + *h * 0.5))
            }
            Body::Rec { v, h, r1, r2 } => {
                let (m, swapped) = frame3(*r1, *r2, *h);
                let (a, b) = if swapped { (r2.length(), r1.length()) } else { (r1.length(), r2.length()) };
                add(reg, Solid::new(name, SolidKind::EllipticalTube { dx: a.into(), dy: b.into(), dz: (h.length() / 2.0).into() }))?;
                Ok(Affine::new(m, *v + *h * 0.5))
            }
            Body::Ell { f1, f2, length } => {
                let a = length / 2.0;
                let c = (*f2 - *f1).length() / 2.0;
                if c >= a {
                    return Err(Error::Invalid(format!("ELL `{name}`: major axis shorter than focal distance")));
                }
                let b = (a * a - c * c).sqrt();
                add(
                    reg,
                    Solid::new(
                        name,
                        SolidKind::Ellipsoid { ax: b.into(), by: b.into(), cz: a.into(), zcut1: 0.0.into(), zcut2: 0.0.into() },
                    ),
                )?;
                let axis = if c > 0.0 { *f2 - *f1 } else { EZ };
                Ok(Affine::new(perp_frame(axis), (*f1 + *f2) * 0.5))
            }
            Body::Wed { v, h1, h2, h3, .. } => {
                let (m, swapped) = frame3(*h1, *h2, *h3);
                let (a, b) = if swapped { (h2.length(), h1.length()) } else { (h1.length(), h2.length()) };
                // clockwise polygon
                add(reg, Solid::extruded(name, &[[0.0, 0.0], [0.0, b], [a, 0.0]], &[(0.0, 0.0, 0.0, 1.0), (h3.length(), 0.0, 0.0, 1.0)]))?;
                Ok(Affine::new(m, *v))
            }
            Body::Arb { vertices, faces } => {
                let mut mesh = Mesh { vertices: vertices.to_vec(), triangles: Vec::new() };
                let planes = self.arb_planes();
                for f in arb_faces(vertices, faces) {
                    if f.len() < 3 {
                        continue;
                    }
                    let pts: Vec<Vec3> = f.iter().map(|i| vertices[*i]).collect();
                    let c = pts.iter().fold(Vec3::ZERO, |s, p| s + *p) / pts.len() as f64;
                    let mut n = Vec3::ZERO;
                    for i in 0..pts.len() {
                        n += pts[i].cross(pts[(i + 1) % pts.len()]);
                    }
                    // outward normal of this face from the plane list
                    let outward = planes.iter().find(|(_, q)| (*q - c).length() < 1e-9).map(|(n, _)| *n).unwrap_or(n);
                    let mut idx = f.clone();
                    if n.dot(outward) < 0.0 {
                        idx.reverse();
                    }
                    for k in 1..idx.len() - 1 {
                        mesh.triangles.push([idx[0], idx[k], idx[k + 1]]);
                    }
                }
                // drop unused vertices
                let mesh = compact(mesh);
                mesh_to_tessellated(reg, &mesh, name)?;
                Ok(Affine::IDENTITY)
            }
            Body::Xyp { .. } | Body::Xzp { .. } | Body::Yzp { .. } | Body::Pla { .. } => {
                let (n, p) = self.as_plane().unwrap();
                // thickness along the normal: from the plane down past the
                // far side of the box to cover
                let thickness = match aabb {
                    Some(b) => (b.diagonal() - n.dot(b.centre() - p)).max(1e-3 * b.diagonal().max(1.0)),
                    None => length,
                };
                add(reg, Solid::box_(name, length, length, thickness))?;
                let q = centre - n * n.dot(centre - p);
                Ok(Affine::new(perp_frame(n), q - n * (thickness / 2.0)))
            }
            Body::Xcc { y, z, r } => infinite_cylinder(reg, name, v3(0.0, *y, *z), EX, *r, *r, centre, length),
            Body::Ycc { z, x, r } => infinite_cylinder(reg, name, v3(*x, 0.0, *z), EY, *r, *r, centre, length),
            Body::Zcc { x, y, r } => infinite_cylinder(reg, name, v3(*x, *y, 0.0), EZ, *r, *r, centre, length),
            Body::Xec { y, z, ly, lz } => infinite_cylinder(reg, name, v3(0.0, *y, *z), EX, *ly, *lz, centre, length),
            Body::Yec { z, x, lz, lx } => infinite_cylinder(reg, name, v3(*x, 0.0, *z), EY, *lz, *lx, centre, length),
            Body::Zec { x, y, lx, ly } => infinite_cylinder(reg, name, v3(*x, *y, 0.0), EZ, *lx, *ly, centre, length),
            Body::Qua(q) => match q.classify() {
                QuadricShape::Ellipsoid { centre: c, frame, semi } => {
                    add(
                        reg,
                        Solid::new(
                            name,
                            SolidKind::Ellipsoid { ax: semi.x.into(), by: semi.y.into(), cz: semi.z.into(), zcut1: 0.0.into(), zcut2: 0.0.into() },
                        ),
                    )?;
                    Ok(Affine::new(frame, c))
                }
                QuadricShape::EllipticCylinder { point, frame, semi_x, semi_y } => {
                    let axis = frame.col(2);
                    let c = point + axis * axis.dot(centre - point);
                    if (semi_x - semi_y).abs() <= 1e-9 * semi_x.max(semi_y) {
                        add(reg, Solid::tubs(name, 0.0, semi_x, length, 0.0, "2*pi"))?;
                    } else {
                        add(reg, Solid::new(name, SolidKind::EllipticalTube { dx: semi_x.into(), dy: semi_y.into(), dz: (length / 2.0).into() }))?;
                    }
                    Ok(Affine::new(frame, c))
                }
                QuadricShape::Cone { apex, frame, kx, ky } => {
                    // two elliptical cones with their apex at `apex`, long
                    // enough to cover the bounding box
                    let l = match aabb {
                        Some(b) => 2.0 * (b.diagonal() + (b.centre() - apex).length()),
                        None => length,
                    };
                    let nappe = format!("{name}_nappe");
                    add(reg, Solid::new(&nappe, SolidKind::EllipticalCone { dx: kx.into(), dy: ky.into(), zmax: (l / 2.0).into(), zcut: (l / 2.0).into() }))?;
                    let (e1, e2, e3) = (frame.col(0), frame.col(1), frame.col(2));
                    let up = Mat3::from_cols(e1, -e2, -e3);
                    let a = crate::convert::PlacedSolid { solid: nappe.clone(), frame: Affine::new(up, apex - up * v3(0.0, 0.0, l / 2.0)) };
                    let b = crate::convert::PlacedSolid { solid: nappe, frame: Affine::new(frame, apex - frame * v3(0.0, 0.0, l / 2.0)) };
                    let u = crate::convert::boolean_solid(reg, name, crate::solid::BoolOp::Union, &a, &b)?;
                    Ok(u.frame)
                }
                QuadricShape::Hyperboloid { centre: c0, frame, a, b, c } => {
                    let l = match aabb {
                        Some(bx) => 2.0 * axial_reach(bx, c0, frame.col(2)).1 * 1.01 + 1e-3,
                        None => length,
                    };
                    let hype = Solid::new(
                        if (a - b).abs() <= 1e-9 * a.max(b) { name.to_string() } else { format!("{name}_base") }.as_str(),
                        SolidKind::Hype { rmin: 0.0.into(), rmax: a.into(), inst: 0.0.into(), outst: (a / c).atan().into(), z: l.into() },
                    );
                    scaled_if_needed(reg, name, hype, b / a)?;
                    Ok(Affine::new(frame, c0))
                }
                QuadricShape::Paraboloid { vertex, frame, ka, kb } => {
                    let dz = match aabb {
                        Some(bx) => 0.5 * axial_reach(bx, vertex, frame.col(2)).0.max(1e-3) * 1.01,
                        None => length,
                    };
                    let rhi = ka * (2.0 * dz).sqrt();
                    let par = Solid::new(
                        if (ka - kb).abs() <= 1e-9 * ka.max(kb) { name.to_string() } else { format!("{name}_base") }.as_str(),
                        SolidKind::Paraboloid { rlo: 0.0.into(), rhi: rhi.into(), dz: dz.into() },
                    );
                    scaled_if_needed(reg, name, par, kb / ka)?;
                    Ok(Affine::new(frame, vertex + frame.col(2) * dz))
                }
                QuadricShape::HalfSpace { normal, w } => Body::Pla { normal, point: normal * w }.to_geant4(name, reg, aabb, infinity, quadric_resolution),
                QuadricShape::Other => {
                    let bx = match aabb {
                        Some(b) => b.expanded(1e-3 * b.diagonal().max(1.0)),
                        None => Aabb::new(v3(-infinity, -infinity, -infinity) * 0.5, v3(infinity, infinity, infinity) * 0.5),
                    };
                    let mesh = q.mesh_in_box(&bx, quadric_resolution);
                    if mesh.triangles.is_empty() {
                        return Err(Error::Invalid(format!("quadric `{name}` is empty inside its bounding box")));
                    }
                    mesh_to_tessellated(reg, &mesh, name)?;
                    Ok(Affine::IDENTITY)
                }
            },
            Body::Torus { centre, axis, a, b, c } => {
                if (b - c).abs() <= 1e-12 * b.max(*c) {
                    add(reg, Solid::torus(name, 0.0, *c, *a, 0.0, "2*pi"))?;
                } else {
                    let n = 64;
                    let rz = (0..n)
                        .map(|i| {
                            let t = -2.0 * PI * i as f64 / n as f64;
                            RZPoint { r: (a + c * t.cos()).into(), z: (b * t.sin()).into() }
                        })
                        .collect();
                    add(reg, Solid::new(name, SolidKind::GenericPolycone { startphi: 0.0.into(), deltaphi: "2*pi".into(), rz }))?;
                }
                Ok(Affine::new(perp_frame(*axis), *centre))
            }
        }
    }
}

/// Largest signed and absolute projection of the box corners onto the
/// axis through `p`.
fn axial_reach(b: &Aabb, p: Vec3, axis: Vec3) -> (f64, f64) {
    let mut m: f64 = f64::MIN;
    let mut a: f64 = 0.0;
    for c in b.corners() {
        let d = (c - p).dot(axis);
        m = m.max(d);
        a = a.max(d.abs());
    }
    (m, a)
}

/// Add `base`; if `sy` differs from 1, add a scaled solid `name` that
/// stretches it along y.
fn scaled_if_needed(reg: &mut Registry, name: &str, base: Solid, sy: f64) -> Result<()> {
    let base_name = base.name.clone();
    reg.add_solid(base)?;
    if base_name != name {
        let sc = format!("{name}_scale");
        reg.add_scale(&sc, 1.0, sy, 1.0)?;
        reg.add_solid(Solid::new(name, SolidKind::Scaled { solid: base_name, scale: crate::define::VecRef::Ref(sc) }))?;
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn infinite_cylinder(reg: &mut Registry, name: &str, point: Vec3, axis: Vec3, a: f64, b: f64, centre: Vec3, length: f64) -> Result<Affine> {
    // frame with z along the axis; first axis is the next coordinate axis
    // (XCC: y, z, x; YCC: z, x, y; ZCC: x, y, z) as in the FLUKA parameter order
    let m = if axis == EX {
        Mat3::from_cols(EY, EZ, EX)
    } else if axis == EY {
        Mat3::from_cols(EZ, EX, EY)
    } else {
        Mat3::IDENTITY
    };
    let c = point + axis * axis.dot(centre - point);
    if a == b {
        reg.add_solid(Solid::tubs(name, 0.0, a, length, 0.0, "2*pi"))?;
    } else {
        reg.add_solid(Solid::new(name, SolidKind::EllipticalTube { dx: a.into(), dy: b.into(), dz: (length / 2.0).into() }))?;
    }
    Ok(Affine::new(m, c))
}

fn axial(p: Vec3, v: Vec3, h: Vec3) -> (f64, Vec3) {
    let d = p - v;
    let t = d.dot(h) / h.dot(h);
    (t, d - h * t)
}

fn disc_box(v: Vec3, h: Vec3, r1: f64, r2: f64) -> Vec<Vec3> {
    let mut pts = Vec::new();
    for (c, r) in [(v, r1), (v + h, r2)] {
        pts.push(c - v3(r, r, r));
        pts.push(c + v3(r, r, r));
    }
    pts
}

/// Face vertex index lists (0-based) of an ARB from its face numbers.
pub(crate) fn arb_faces(vertices: &[Vec3; 8], faces: &[f64; 6]) -> Vec<Vec<usize>> {
    let mut out = Vec::new();
    for f in faces {
        if *f == 0.0 {
            continue;
        }
        let digits = format!("{}", f.abs().round() as i64);
        let mut idx: Vec<usize> = Vec::new();
        for ch in digits.chars() {
            let d = ch.to_digit(10).unwrap_or(0) as usize;
            if d == 0 || d > 8 {
                continue;
            }
            if !idx.contains(&(d - 1)) {
                idx.push(d - 1);
            }
        }
        // remove repeated coincident vertices
        idx.dedup_by(|a, b| (vertices[*a] - vertices[*b]).length() < 1e-12);
        if idx.len() >= 3 {
            out.push(idx);
        }
    }
    out
}

fn compact(mesh: Mesh) -> Mesh {
    let mut map = vec![usize::MAX; mesh.vertices.len()];
    let mut out = Mesh { vertices: Vec::new(), triangles: Vec::new() };
    for t in &mesh.triangles {
        let mut nt = [0; 3];
        for k in 0..3 {
            if map[t[k]] == usize::MAX {
                out.vertices.push(mesh.vertices[t[k]]);
                map[t[k]] = out.vertices.len() - 1;
            }
            nt[k] = map[t[k]];
        }
        out.triangles.push(nt);
    }
    out
}
