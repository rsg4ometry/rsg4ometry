//! STEP geometry: placements, curves and surfaces (ISO 10303-42 subset).

use super::parser::{Param, StepFile};
use crate::error::{Error, Result};
use crate::math::{v3, Affine, Mat3, Vec3};
use std::f64::consts::PI;

const TAU: f64 = 2.0 * PI;

/// Orthonormal placement.
#[derive(Clone, Copy, Debug)]
pub struct Frame {
    pub o: Vec3,
    pub x: Vec3,
    pub y: Vec3,
    pub z: Vec3,
}

impl Frame {
    pub fn affine(&self) -> Affine {
        Affine::new(Mat3::from_cols(self.x, self.y, self.z), self.o)
    }
    /// Local coordinates of a point.
    pub fn local(&self, p: Vec3) -> Vec3 {
        let q = p - self.o;
        v3(q.dot(self.x), q.dot(self.y), q.dot(self.z))
    }
}

fn bad(id: u64, what: &str) -> Error {
    Error::Invalid(format!("STEP #{id}: {what}"))
}

/// Geometry reader with a length scale (file units → mm).
pub struct Geo<'a> {
    pub f: &'a StepFile,
    pub scale: f64,
}

impl<'a> Geo<'a> {
    fn ent(&self, id: u64) -> Result<&'a super::parser::Entity> {
        self.f.get(id)
    }

    pub fn reals(&self, p: &Param, id: u64) -> Result<Vec<f64>> {
        p.as_list().ok_or_else(|| bad(id, "expected a list of numbers"))?.iter().map(|x| x.as_f64().ok_or_else(|| bad(id, "expected a number"))).collect()
    }

    pub fn point(&self, id: u64) -> Result<Vec3> {
        let e = self.ent(id)?;
        match e.name() {
            "CARTESIAN_POINT" => {
                let c = self.reals(&e.args()[1], id)?;
                Ok(v3(c[0], *c.get(1).unwrap_or(&0.0), *c.get(2).unwrap_or(&0.0)) * self.scale)
            }
            "VERTEX_POINT" => self.point(e.args()[1].as_ref().ok_or_else(|| bad(id, "vertex without point"))?),
            n => Err(bad(id, &format!("expected a point, found {n}"))),
        }
    }

    pub fn direction(&self, id: u64) -> Result<Vec3> {
        let e = self.ent(id)?;
        match e.name() {
            "DIRECTION" => {
                let c = self.reals(&e.args()[1], id)?;
                let d = v3(c[0], *c.get(1).unwrap_or(&0.0), *c.get(2).unwrap_or(&0.0));
                Ok(d.normalized())
            }
            "VECTOR" => self.direction(e.args()[1].as_ref().ok_or_else(|| bad(id, "bad vector"))?),
            n => Err(bad(id, &format!("expected a direction, found {n}"))),
        }
    }

    /// VECTOR with magnitude (scaled).
    pub fn vector(&self, id: u64) -> Result<Vec3> {
        let e = self.ent(id)?;
        let d = self.direction(e.args()[1].as_ref().ok_or_else(|| bad(id, "bad vector"))?)?;
        let m = e.args()[2].as_f64().ok_or_else(|| bad(id, "bad vector magnitude"))?;
        Ok(d * m * self.scale)
    }

    pub fn frame(&self, id: u64) -> Result<Frame> {
        let e = self.ent(id)?;
        let a = e.args();
        match e.name() {
            "AXIS2_PLACEMENT_3D" => {
                let o = self.point(a[1].as_ref().ok_or_else(|| bad(id, "placement without location"))?)?;
                let z = match a.get(2).and_then(|p| p.as_ref()) {
                    Some(r) => self.direction(r)?,
                    None => v3(0.0, 0.0, 1.0),
                };
                let xr = match a.get(3).and_then(|p| p.as_ref()) {
                    Some(r) => self.direction(r)?,
                    None => {
                        if z.x.abs() < 0.9 {
                            v3(1.0, 0.0, 0.0)
                        } else {
                            v3(0.0, 1.0, 0.0)
                        }
                    }
                };
                let x = (xr - z * z.dot(xr)).normalized();
                Ok(Frame { o, x, y: z.cross(x), z })
            }
            "AXIS1_PLACEMENT" => {
                let o = self.point(a[1].as_ref().ok_or_else(|| bad(id, "placement without location"))?)?;
                let z = match a.get(2).and_then(|p| p.as_ref()) {
                    Some(r) => self.direction(r)?,
                    None => v3(0.0, 0.0, 1.0),
                };
                let m = Mat3::frame_z(z);
                Ok(Frame { o, x: m.col(0), y: m.col(1), z })
            }
            n => Err(bad(id, &format!("expected a placement, found {n}"))),
        }
    }

    /// Transform of `CARTESIAN_TRANSFORMATION_OPERATOR_3D` or placement.
    pub fn transformation(&self, id: u64) -> Result<Affine> {
        let e = self.ent(id)?;
        if e.name().starts_with("AXIS2_PLACEMENT") {
            return Ok(self.frame(id)?.affine());
        }
        let a = e.part("CARTESIAN_TRANSFORMATION_OPERATOR").or_else(|| e.part("CARTESIAN_TRANSFORMATION_OPERATOR_3D")).unwrap_or(e.args());
        // (name, description, dim) axis1, axis2, origin, scale, [axis3]
        let get = |k: usize| a.get(k).and_then(|p| p.as_ref());
        let n = a.len();
        let (a1, a2, o, s, a3) = if n >= 8 { (get(3), get(4), get(5), a.get(6), get(7)) } else { (get(0), get(1), get(2), a.get(3), get(4)) };
        let o = self.point(o.ok_or_else(|| bad(id, "transformation without origin"))?)?;
        let x = a1.map(|r| self.direction(r)).transpose()?.unwrap_or(v3(1.0, 0.0, 0.0));
        let y0 = a2.map(|r| self.direction(r)).transpose()?.unwrap_or(v3(0.0, 1.0, 0.0));
        let z = a3.map(|r| self.direction(r)).transpose()?.unwrap_or_else(|| x.cross(y0).normalized());
        let y = z.cross(x);
        let k = s.and_then(|p| p.as_f64()).unwrap_or(1.0);
        Ok(Affine::new(Mat3::from_cols(x * k, y * k, z * k), o))
    }

    // ---------------------------------------------------------------- curves

    pub fn curve(&self, id: u64) -> Result<Curve> {
        let e = self.ent(id)?;
        let a = e.args();
        if e.is("B_SPLINE_CURVE") || e.name() == "B_SPLINE_CURVE_WITH_KNOTS" || e.name() == "QUASI_UNIFORM_CURVE" || e.name() == "UNIFORM_CURVE" {
            return Ok(Curve::Nurbs(self.nurbs_curve(id)?));
        }
        Ok(match e.name() {
            "LINE" => {
                let p = self.point(a[1].as_ref().ok_or_else(|| bad(id, "line point"))?)?;
                let d = self.direction(a[2].as_ref().ok_or_else(|| bad(id, "line vector"))?)?;
                Curve::Line { p, d }
            }
            "CIRCLE" => {
                let f = self.frame(a[1].as_ref().ok_or_else(|| bad(id, "circle placement"))?)?;
                Curve::Circle { f, r: a[2].as_f64().ok_or_else(|| bad(id, "circle radius"))? * self.scale }
            }
            "ELLIPSE" => {
                let f = self.frame(a[1].as_ref().ok_or_else(|| bad(id, "ellipse placement"))?)?;
                Curve::Ellipse { f, a: a[2].as_f64().unwrap_or(0.0) * self.scale, b: a[3].as_f64().unwrap_or(0.0) * self.scale }
            }
            "POLYLINE" => {
                let pts = a[1].as_list().ok_or_else(|| bad(id, "polyline points"))?.iter().map(|p| self.point(p.as_ref().unwrap_or(0))).collect::<Result<_>>()?;
                Curve::Polyline(pts)
            }
            "SURFACE_CURVE" | "SEAM_CURVE" | "INTERSECTION_CURVE" => self.curve(a[1].as_ref().ok_or_else(|| bad(id, "surface curve"))?)?,
            "TRIMMED_CURVE" => self.curve(a[1].as_ref().ok_or_else(|| bad(id, "trimmed curve basis"))?)?,
            n => return Err(Error::Unsupported(format!("STEP curve {n} (#{id})"))),
        })
    }

    fn nurbs_curve(&self, id: u64) -> Result<Nurbs> {
        let e = self.ent(id)?;
        let base = e.part("B_SPLINE_CURVE").unwrap_or(e.args());
        // simple: (name, degree, points, form, closed, self_int, mults, knots, spec)
        // complex: B_SPLINE_CURVE(degree, points, form, closed, self_int)
        let off = if e.parts.len() == 1 { 1 } else { 0 };
        let degree = base[off].as_i64().ok_or_else(|| bad(id, "B-spline degree"))? as usize;
        let ctrl: Vec<Vec3> = base[off + 1].as_list().ok_or_else(|| bad(id, "B-spline points"))?.iter().map(|p| self.point(p.as_ref().unwrap_or(0))).collect::<Result<_>>()?;
        let kp = e.part("B_SPLINE_CURVE_WITH_KNOTS").ok_or_else(|| bad(id, "B-spline without knots"))?;
        let ko = if e.parts.len() == 1 { 6 } else { 0 };
        let mults: Vec<usize> = self.reals(&kp[ko], id)?.into_iter().map(|x| x as usize).collect();
        let kv = self.reals(&kp[ko + 1], id)?;
        let mut knots = Vec::new();
        for (m, k) in mults.iter().zip(&kv) {
            for _ in 0..*m {
                knots.push(*k);
            }
        }
        let weights = match e.part("RATIONAL_B_SPLINE_CURVE") {
            Some(w) => self.reals(&w[0], id)?,
            None => vec![1.0; ctrl.len()],
        };
        if knots.len() != ctrl.len() + degree + 1 {
            return Err(bad(id, "inconsistent B-spline knots"));
        }
        Ok(Nurbs { degree, ctrl, weights, knots })
    }

    // -------------------------------------------------------------- surfaces

    pub fn surface(&self, id: u64) -> Result<Surface> {
        let e = self.ent(id)?;
        let a = e.args();
        if e.is("B_SPLINE_SURFACE") || e.name() == "B_SPLINE_SURFACE_WITH_KNOTS" {
            return Ok(Surface::Nurbs(Box::new(self.nurbs_surface(id)?)));
        }
        let fr = |k: usize| -> Result<Frame> { self.frame(a[k].as_ref().ok_or_else(|| bad(id, "surface placement"))?) };
        let num = |k: usize| -> Result<f64> { a[k].as_f64().ok_or_else(|| bad(id, "surface parameter")) };
        Ok(match e.name() {
            "PLANE" => Surface::Plane(fr(1)?),
            "CYLINDRICAL_SURFACE" => Surface::Cylinder { f: fr(1)?, r: num(2)? * self.scale },
            "CONICAL_SURFACE" => Surface::Cone { f: fr(1)?, r: num(2)? * self.scale, tan: num(3)?.tan() },
            "SPHERICAL_SURFACE" => Surface::Sphere { f: fr(1)?, r: num(2)? * self.scale },
            "TOROIDAL_SURFACE" | "DEGENERATE_TOROIDAL_SURFACE" => Surface::Torus { f: fr(1)?, big: num(2)? * self.scale, r: num(3)? * self.scale },
            "SURFACE_OF_REVOLUTION" => {
                let c = self.curve(a[1].as_ref().ok_or_else(|| bad(id, "revolved curve"))?)?;
                let ax = self.frame(a[2].as_ref().ok_or_else(|| bad(id, "revolution axis"))?)?;
                Surface::Revolution { curve: Box::new(c), axis: ax }
            }
            "SURFACE_OF_LINEAR_EXTRUSION" => {
                let c = self.curve(a[1].as_ref().ok_or_else(|| bad(id, "extruded curve"))?)?;
                let d = self.vector(a[2].as_ref().ok_or_else(|| bad(id, "extrusion vector"))?)?;
                Surface::Extrusion { curve: Box::new(c), d }
            }
            n => return Err(Error::Unsupported(format!("STEP surface {n} (#{id})"))),
        })
    }

    fn nurbs_surface(&self, id: u64) -> Result<NurbsSurface> {
        let e = self.ent(id)?;
        let base = e.part("B_SPLINE_SURFACE").unwrap_or(e.args());
        let off = if e.parts.len() == 1 { 1 } else { 0 };
        let du = base[off].as_i64().ok_or_else(|| bad(id, "degree"))? as usize;
        let dv = base[off + 1].as_i64().ok_or_else(|| bad(id, "degree"))? as usize;
        let rows = base[off + 2].as_list().ok_or_else(|| bad(id, "control points"))?;
        let mut ctrl = Vec::new();
        for r in rows {
            let row: Vec<Vec3> = r.as_list().ok_or_else(|| bad(id, "control points"))?.iter().map(|p| self.point(p.as_ref().unwrap_or(0))).collect::<Result<_>>()?;
            ctrl.push(row);
        }
        let kp = e.part("B_SPLINE_SURFACE_WITH_KNOTS").ok_or_else(|| bad(id, "B-spline surface without knots"))?;
        let ko = if e.parts.len() == 1 { 8 } else { 0 };
        let expand = |m: &Param, k: &Param| -> Result<Vec<f64>> {
            let m = self.reals(m, id)?;
            let k = self.reals(k, id)?;
            let mut out = Vec::new();
            for (mm, kk) in m.iter().zip(&k) {
                for _ in 0..*mm as usize {
                    out.push(*kk);
                }
            }
            Ok(out)
        };
        let ku = expand(&kp[ko], &kp[ko + 2])?;
        let kv = expand(&kp[ko + 1], &kp[ko + 3])?;
        let weights = match e.part("RATIONAL_B_SPLINE_SURFACE") {
            Some(w) => w[0].as_list().ok_or_else(|| bad(id, "weights"))?.iter().map(|r| self.reals(r, id)).collect::<Result<_>>()?,
            None => ctrl.iter().map(|r| vec![1.0; r.len()]).collect(),
        };
        let nu = ctrl.len();
        let nv = ctrl.first().map_or(0, |r| r.len());
        if ku.len() != nu + du + 1 || kv.len() != nv + dv + 1 {
            return Err(bad(id, "inconsistent B-spline surface knots"));
        }
        let flag = |k: usize| base.get(off + k).and_then(|p| p.as_bool()).unwrap_or(false);
        let (u_closed, v_closed) = (flag(4), flag(5));
        Ok(NurbsSurface { du, dv, ctrl, weights, ku, kv, u_closed, v_closed })
    }
}

// ------------------------------------------------------------------- NURBS

#[derive(Clone, Debug)]
pub struct Nurbs {
    pub degree: usize,
    pub ctrl: Vec<Vec3>,
    pub weights: Vec<f64>,
    pub knots: Vec<f64>,
}

/// Index of the knot span containing `t`.
fn span(knots: &[f64], degree: usize, n: usize, t: f64) -> usize {
    if t >= knots[n] {
        return n - 1;
    }
    if t <= knots[degree] {
        return degree;
    }
    let mut lo = degree;
    let mut hi = n;
    while hi - lo > 1 {
        let mid = (lo + hi) / 2;
        if t < knots[mid] {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    lo
}

/// B-spline basis functions N_{s-p..s, p}(t).
fn basis(knots: &[f64], p: usize, s: usize, t: f64) -> Vec<f64> {
    let mut n = vec![0.0; p + 1];
    let mut left = vec![0.0; p + 1];
    let mut right = vec![0.0; p + 1];
    n[0] = 1.0;
    for j in 1..=p {
        left[j] = t - knots[s + 1 - j];
        right[j] = knots[s + j] - t;
        let mut saved = 0.0;
        for r in 0..j {
            let den = right[r + 1] + left[j - r];
            let tmp = if den == 0.0 { 0.0 } else { n[r] / den };
            n[r] = saved + right[r + 1] * tmp;
            saved = left[j - r] * tmp;
        }
        n[j] = saved;
    }
    n
}

impl Nurbs {
    pub fn domain(&self) -> (f64, f64) {
        (self.knots[self.degree], self.knots[self.ctrl.len()])
    }
    pub fn eval(&self, t: f64) -> Vec3 {
        let (a, b) = self.domain();
        let t = t.clamp(a, b);
        let s = span(&self.knots, self.degree, self.ctrl.len(), t);
        let n = basis(&self.knots, self.degree, s, t);
        let (mut p, mut w) = (Vec3::ZERO, 0.0);
        for (j, nj) in n.iter().enumerate() {
            let i = s - self.degree + j;
            p += self.ctrl[i] * (nj * self.weights[i]);
            w += nj * self.weights[i];
        }
        p * (1.0 / w)
    }
    /// Number of distinct knot spans.
    pub fn spans(&self) -> usize {
        let (a, b) = self.domain();
        let mut k: Vec<f64> = self.knots.iter().copied().filter(|x| *x >= a && *x <= b).collect();
        k.dedup();
        k.len().saturating_sub(1).max(1)
    }
}

#[derive(Clone, Debug)]
pub struct NurbsSurface {
    pub du: usize,
    pub dv: usize,
    pub ctrl: Vec<Vec<Vec3>>,
    pub weights: Vec<Vec<f64>>,
    pub ku: Vec<f64>,
    pub kv: Vec<f64>,
    pub u_closed: bool,
    pub v_closed: bool,
}

impl NurbsSurface {
    /// Number of distinct knot spans in u and v.
    pub fn spans(&self) -> (usize, usize) {
        let count = |k: &[f64], a: f64, b: f64| {
            let mut x: Vec<f64> = k.iter().copied().filter(|t| *t >= a && *t <= b).collect();
            x.dedup();
            x.len().saturating_sub(1).max(1)
        };
        let (u0, u1, v0, v1) = self.domain();
        (count(&self.ku, u0, u1), count(&self.kv, v0, v1))
    }
    pub fn domain(&self) -> (f64, f64, f64, f64) {
        (self.ku[self.du], self.ku[self.ctrl.len()], self.kv[self.dv], self.kv[self.ctrl[0].len()])
    }
    pub fn eval(&self, u: f64, v: f64) -> Vec3 {
        let (u0, u1, v0, v1) = self.domain();
        let (u, v) = (u.clamp(u0, u1), v.clamp(v0, v1));
        let nu = self.ctrl.len();
        let nv = self.ctrl[0].len();
        let su = span(&self.ku, self.du, nu, u);
        let sv = span(&self.kv, self.dv, nv, v);
        let bu = basis(&self.ku, self.du, su, u);
        let bv = basis(&self.kv, self.dv, sv, v);
        let (mut p, mut w) = (Vec3::ZERO, 0.0);
        for (a, na) in bu.iter().enumerate() {
            let i = su - self.du + a;
            for (b, nb) in bv.iter().enumerate() {
                let j = sv - self.dv + b;
                let ww = na * nb * self.weights[i][j];
                p += self.ctrl[i][j] * ww;
                w += ww;
            }
        }
        p * (1.0 / w)
    }
}

// ------------------------------------------------------------------ curves

#[derive(Clone, Debug)]
pub enum Curve {
    Line { p: Vec3, d: Vec3 },
    Circle { f: Frame, r: f64 },
    Ellipse { f: Frame, a: f64, b: f64 },
    Nurbs(Nurbs),
    Polyline(Vec<Vec3>),
}

impl Curve {
    pub fn eval(&self, t: f64) -> Vec3 {
        match self {
            Curve::Line { p, d } => *p + *d * t,
            Curve::Circle { f, r } => f.o + (f.x * t.cos() + f.y * t.sin()) * *r,
            Curve::Ellipse { f, a, b } => f.o + f.x * (a * t.cos()) + f.y * (b * t.sin()),
            Curve::Nurbs(n) => n.eval(t),
            Curve::Polyline(p) => {
                let n = p.len() - 1;
                let t = t.clamp(0.0, n as f64);
                let i = (t.floor() as usize).min(n - 1);
                p[i] + (p[i + 1] - p[i]) * (t - i as f64)
            }
        }
    }

    pub fn period(&self) -> Option<f64> {
        match self {
            Curve::Circle { .. } | Curve::Ellipse { .. } => Some(TAU),
            _ => None,
        }
    }

    pub fn domain(&self) -> (f64, f64) {
        match self {
            Curve::Line { .. } => (f64::NEG_INFINITY, f64::INFINITY),
            Curve::Circle { .. } | Curve::Ellipse { .. } => (0.0, TAU),
            Curve::Nurbs(n) => n.domain(),
            Curve::Polyline(p) => (0.0, (p.len() - 1) as f64),
        }
    }

    /// Parameter of the point of the curve closest to `p`.
    pub fn param(&self, p: Vec3) -> f64 {
        match self {
            Curve::Line { p: o, d } => (p - *o).dot(*d),
            Curve::Circle { f, .. } => {
                let q = p - f.o;
                q.dot(f.y).atan2(q.dot(f.x)).rem_euclid(TAU)
            }
            Curve::Ellipse { f, a, b } => {
                let q = p - f.o;
                (q.dot(f.y) / b).atan2(q.dot(f.x) / a).rem_euclid(TAU)
            }
            Curve::Nurbs(_) | Curve::Polyline(_) => {
                let (a, b) = self.domain();
                let n = 64 * match self {
                    Curve::Nurbs(n) => n.spans(),
                    Curve::Polyline(p) => p.len(),
                    _ => 1,
                };
                let mut best = (f64::MAX, a);
                for i in 0..=n {
                    let t = a + (b - a) * i as f64 / n as f64;
                    let d = (self.eval(t) - p).length();
                    if d < best.0 {
                        best = (d, t);
                    }
                }
                // golden-section refinement around the best sample
                let h = (b - a) / n as f64;
                let (mut lo, mut hi) = ((best.1 - h).max(a), (best.1 + h).min(b));
                for _ in 0..60 {
                    let m1 = lo + (hi - lo) * 0.382;
                    let m2 = lo + (hi - lo) * 0.618;
                    if (self.eval(m1) - p).length() < (self.eval(m2) - p).length() {
                        hi = m2;
                    } else {
                        lo = m1;
                    }
                }
                0.5 * (lo + hi)
            }
        }
    }
}

// ---------------------------------------------------------------- surfaces

#[derive(Clone, Debug)]
pub enum Surface {
    Plane(Frame),
    Cylinder { f: Frame, r: f64 },
    /// Radius `r + v tan` at height `v`.
    Cone { f: Frame, r: f64, tan: f64 },
    Sphere { f: Frame, r: f64 },
    Torus { f: Frame, big: f64, r: f64 },
    Nurbs(Box<NurbsSurface>),
    /// `u`: angle about `axis.z`, `v`: curve parameter.
    Revolution { curve: Box<Curve>, axis: Frame },
    /// `u`: curve parameter, `v`: along `d`.
    Extrusion { curve: Box<Curve>, d: Vec3 },
}

impl Surface {
    pub fn eval(&self, u: f64, v: f64) -> Vec3 {
        match self {
            Surface::Plane(f) => f.o + f.x * u + f.y * v,
            Surface::Cylinder { f, r } => f.o + (f.x * u.cos() + f.y * u.sin()) * *r + f.z * v,
            Surface::Cone { f, r, tan } => f.o + (f.x * u.cos() + f.y * u.sin()) * (r + v * tan) + f.z * v,
            Surface::Sphere { f, r } => {
                let c = if (v.abs() - PI / 2.0).abs() < 1e-12 { 0.0 } else { v.cos() };
                f.o + (f.x * u.cos() + f.y * u.sin()) * (r * c) + f.z * (r * v.sin())
            }
            Surface::Torus { f, big, r } => f.o + (f.x * u.cos() + f.y * u.sin()) * (big + r * v.cos()) + f.z * (r * v.sin()),
            Surface::Nurbs(n) => n.eval(u, v),
            Surface::Revolution { curve, axis } => {
                let p = curve.eval(v);
                let q = axis.local(p);
                let (c, s) = (u.cos(), u.sin());
                axis.o + axis.x * (q.x * c - q.y * s) + axis.y * (q.x * s + q.y * c) + axis.z * q.z
            }
            Surface::Extrusion { curve, d } => curve.eval(u) + *d * v,
        }
    }

    /// Periods in u and v (for closed surfaces).
    pub fn periods(&self) -> (Option<f64>, Option<f64>) {
        match self {
            Surface::Cylinder { .. } | Surface::Cone { .. } | Surface::Sphere { .. } | Surface::Revolution { .. } => (Some(TAU), None),
            Surface::Torus { .. } => (Some(TAU), Some(TAU)),
            Surface::Extrusion { curve, .. } => (curve.period(), None),
            Surface::Nurbs(n) => {
                let (u0, u1, v0, v1) = n.domain();
                (n.u_closed.then_some(u1 - u0), n.v_closed.then_some(v1 - v0))
            }
            _ => (None, None),
        }
    }

    /// Characteristic scales of u and v (mm per parameter unit).
    pub fn metric(&self) -> (f64, f64) {
        match self {
            Surface::Plane(_) => (1.0, 1.0),
            Surface::Cylinder { r, .. } => (*r, 1.0),
            Surface::Cone { r, .. } => (r.abs().max(1e-3), 1.0),
            Surface::Sphere { r, .. } => (*r, *r),
            Surface::Torus { big, r, .. } => (big + r, *r),
            _ => {
                // estimate from finite differences over the domain
                let (u0, u1, v0, v1) = self.sample_domain();
                let (um, vm) = ((u0 + u1) / 2.0, (v0 + v1) / 2.0);
                let hu = (u1 - u0) * 1e-3;
                let hv = (v1 - v0) * 1e-3;
                let su = (self.eval(um + hu, vm) - self.eval(um - hu, vm)).length() / (2.0 * hu);
                let sv = (self.eval(um, vm + hv) - self.eval(um, vm - hv)).length() / (2.0 * hv);
                (su.max(1e-9), sv.max(1e-9))
            }
        }
    }

    /// Parameter range used for sampling (finite).
    pub fn sample_domain(&self) -> (f64, f64, f64, f64) {
        match self {
            Surface::Nurbs(n) => n.domain(),
            Surface::Revolution { curve, .. } => {
                let (a, b) = curve.domain();
                (0.0, TAU, a, b)
            }
            Surface::Extrusion { curve, .. } => {
                let (a, b) = curve.domain();
                (a, b, 0.0, 1.0)
            }
            Surface::Sphere { .. } => (0.0, TAU, -PI / 2.0, PI / 2.0),
            Surface::Torus { .. } => (0.0, TAU, 0.0, TAU),
            _ => (0.0, TAU, -1.0, 1.0),
        }
    }

    /// v of a degenerate edge (pole/apex) where u is undefined.
    pub fn is_pole(&self, v: f64) -> bool {
        match self {
            Surface::Sphere { .. } => (v.abs() - PI / 2.0).abs() < 1e-9,
            Surface::Cone { r, tan, .. } => (r + v * tan).abs() < 1e-9 * r.abs().max(1.0),
            _ => false,
        }
    }

    /// Like [`Surface::inverse`], starting the iterative search (free-form
    /// surfaces) from `hint` when it converges there.
    pub fn inverse_hint(&self, p: Vec3, hint: Option<(f64, f64)>) -> (f64, f64) {
        match (self, hint) {
            (Surface::Nurbs(_) | Surface::Extrusion { .. }, Some((u, v))) => {
                let (u, v) = self.gauss_newton(p, u, v);
                let scale = {
                    let (a, b) = self.metric();
                    a.max(b)
                };
                if (self.eval(u, v) - p).length() < 1e-6 * scale.max(1.0) {
                    (u, v)
                } else {
                    self.inverse(p)
                }
            }
            _ => self.inverse(p),
        }
    }

    /// Parameters of the point of the surface closest to `p`.
    pub fn inverse(&self, p: Vec3) -> (f64, f64) {
        match self {
            Surface::Plane(f) => {
                let q = p - f.o;
                (q.dot(f.x), q.dot(f.y))
            }
            Surface::Cylinder { f, .. } | Surface::Cone { f, .. } => {
                let q = f.local(p);
                (q.y.atan2(q.x), q.z)
            }
            Surface::Sphere { f, .. } => {
                let q = f.local(p);
                let rho = (q.x * q.x + q.y * q.y).sqrt();
                (q.y.atan2(q.x), q.z.atan2(rho))
            }
            Surface::Torus { f, big, .. } => {
                let q = f.local(p);
                let rho = (q.x * q.x + q.y * q.y).sqrt() - big;
                (q.y.atan2(q.x), q.z.atan2(rho))
            }
            Surface::Revolution { curve, axis } => {
                let q = axis.local(p);
                let u = q.y.atan2(q.x);
                // rotate back into the plane of the generating curve at u = 0
                let p0 = curve.eval(curve.domain().0);
                let q0 = axis.local(p0);
                let phi0 = q0.y.atan2(q0.x);
                let rho = (q.x * q.x + q.y * q.y).sqrt();
                let back = axis.o + (axis.x * phi0.cos() + axis.y * phi0.sin()) * rho + axis.z * q.z;
                (u - phi0, curve.param(back))
            }
            _ => self.newton_inverse(p),
        }
    }

    fn newton_inverse(&self, p: Vec3) -> (f64, f64) {
        let (u0, u1, v0, v1) = self.sample_domain();
        let (nu, nv) = match self {
            Surface::Nurbs(n) => {
                let (a, b) = n.spans();
                ((4 * a).clamp(24, 400), (4 * b).clamp(24, 400))
            }
            _ => (24, 24),
        };
        let mut best = (f64::MAX, u0, v0);
        for i in 0..=nu {
            for j in 0..=nv {
                let u = u0 + (u1 - u0) * i as f64 / nu as f64;
                let v = v0 + (v1 - v0) * j as f64 / nv as f64;
                let d = (self.eval(u, v) - p).length();
                if d < best.0 {
                    best = (d, u, v);
                }
            }
        }
        self.gauss_newton(p, best.1, best.2)
    }

    fn gauss_newton(&self, p: Vec3, mut u: f64, mut v: f64) -> (f64, f64) {
        let (u0, u1, v0, v1) = self.sample_domain();
        let (pu, pv) = self.periods();
        let hu = (u1 - u0) * 1e-7;
        let hv = (v1 - v0) * 1e-7;
        for _ in 0..50 {
            let s = self.eval(u, v);
            let su = (self.eval(u + hu, v) - self.eval(u - hu, v)) * (0.5 / hu);
            let sv = (self.eval(u, v + hv) - self.eval(u, v - hv)) * (0.5 / hv);
            let r = s - p;
            let (a, b, c) = (su.dot(su), su.dot(sv), sv.dot(sv));
            let (g1, g2) = (su.dot(r), sv.dot(r));
            let det = a * c - b * b;
            if det.abs() < 1e-30 {
                break;
            }
            let du = (c * g1 - b * g2) / det;
            let dv = (a * g2 - b * g1) / det;
            u -= du;
            v -= dv;
            // periodic directions wrap, others clamp
            u = match pu {
                Some(per) => u0 + (u - u0).rem_euclid(per),
                None => u.clamp(u0, u1),
            };
            v = match pv {
                Some(per) => v0 + (v - v0).rem_euclid(per),
                None => v.clamp(v0, v1),
            };
            if du.abs() < 1e-12 * (u1 - u0) && dv.abs() < 1e-12 * (v1 - v0) {
                break;
            }
        }
        (u, v)
    }
}
