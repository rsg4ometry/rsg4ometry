//! Small linear-algebra toolkit: vectors, 3x3 matrices and affine
//! transforms, plus the Geant4/GDML rotation conventions
//! (pyg4ometry's `transformation` module).

use std::ops::{Add, AddAssign, Div, Index, Mul, Neg, Sub};

#[derive(Clone, Copy, Debug, PartialEq, Default)]
pub struct Vec3 {
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

pub const fn v3(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3 { x, y, z }
}

impl Vec3 {
    pub const ZERO: Vec3 = v3(0.0, 0.0, 0.0);
    pub fn new(x: f64, y: f64, z: f64) -> Self {
        v3(x, y, z)
    }
    pub fn dot(self, o: Vec3) -> f64 {
        self.x * o.x + self.y * o.y + self.z * o.z
    }
    pub fn cross(self, o: Vec3) -> Vec3 {
        v3(self.y * o.z - self.z * o.y, self.z * o.x - self.x * o.z, self.x * o.y - self.y * o.x)
    }
    pub fn length(self) -> f64 {
        self.dot(self).sqrt()
    }
    pub fn normalized(self) -> Vec3 {
        let l = self.length();
        if l > 0.0 { self / l } else { self }
    }
    pub fn lerp(self, o: Vec3, t: f64) -> Vec3 {
        self + (o - self) * t
    }
    pub fn min(self, o: Vec3) -> Vec3 {
        v3(self.x.min(o.x), self.y.min(o.y), self.z.min(o.z))
    }
    pub fn max(self, o: Vec3) -> Vec3 {
        v3(self.x.max(o.x), self.y.max(o.y), self.z.max(o.z))
    }
    pub fn mul_elem(self, o: Vec3) -> Vec3 {
        v3(self.x * o.x, self.y * o.y, self.z * o.z)
    }
    pub fn to_array(self) -> [f64; 3] {
        [self.x, self.y, self.z]
    }
}

impl Add for Vec3 {
    type Output = Vec3;
    fn add(self, o: Vec3) -> Vec3 {
        v3(self.x + o.x, self.y + o.y, self.z + o.z)
    }
}
impl AddAssign for Vec3 {
    fn add_assign(&mut self, o: Vec3) {
        *self = *self + o;
    }
}
impl Sub for Vec3 {
    type Output = Vec3;
    fn sub(self, o: Vec3) -> Vec3 {
        v3(self.x - o.x, self.y - o.y, self.z - o.z)
    }
}
impl Mul<f64> for Vec3 {
    type Output = Vec3;
    fn mul(self, s: f64) -> Vec3 {
        v3(self.x * s, self.y * s, self.z * s)
    }
}
impl Div<f64> for Vec3 {
    type Output = Vec3;
    fn div(self, s: f64) -> Vec3 {
        v3(self.x / s, self.y / s, self.z / s)
    }
}
impl Neg for Vec3 {
    type Output = Vec3;
    fn neg(self) -> Vec3 {
        v3(-self.x, -self.y, -self.z)
    }
}
impl Index<usize> for Vec3 {
    type Output = f64;
    fn index(&self, i: usize) -> &f64 {
        match i {
            0 => &self.x,
            1 => &self.y,
            _ => &self.z,
        }
    }
}

/// Row-major 3x3 matrix.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Mat3 {
    pub m: [[f64; 3]; 3],
}

impl Default for Mat3 {
    fn default() -> Self {
        Mat3::IDENTITY
    }
}

impl Mat3 {
    pub const IDENTITY: Mat3 = Mat3 { m: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]] };

    /// Active rotation about x.
    pub fn rot_x(a: f64) -> Mat3 {
        let (s, c) = a.sin_cos();
        Mat3 { m: [[1.0, 0.0, 0.0], [0.0, c, -s], [0.0, s, c]] }
    }
    pub fn rot_y(a: f64) -> Mat3 {
        let (s, c) = a.sin_cos();
        Mat3 { m: [[c, 0.0, s], [0.0, 1.0, 0.0], [-s, 0.0, c]] }
    }
    pub fn rot_z(a: f64) -> Mat3 {
        let (s, c) = a.sin_cos();
        Mat3 { m: [[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]] }
    }
    pub fn scale(s: Vec3) -> Mat3 {
        Mat3 { m: [[s.x, 0.0, 0.0], [0.0, s.y, 0.0], [0.0, 0.0, s.z]] }
    }
    /// Rotation by `angle` about `axis` (active).
    pub fn axis_angle(axis: Vec3, angle: f64) -> Mat3 {
        let a = axis.normalized();
        let (s, c) = angle.sin_cos();
        let t = 1.0 - c;
        Mat3 {
            m: [
                [t * a.x * a.x + c, t * a.x * a.y - s * a.z, t * a.x * a.z + s * a.y],
                [t * a.x * a.y + s * a.z, t * a.y * a.y + c, t * a.y * a.z - s * a.x],
                [t * a.x * a.z - s * a.y, t * a.y * a.z + s * a.x, t * a.z * a.z + c],
            ],
        }
    }

    /// The matrix CLHEP builds with `rotateX(x); rotateY(y); rotateZ(z)`,
    /// i.e. `Rz * Ry * Rx` (what pyg4ometry calls `tbxyz2matrix` inverse).
    pub fn tbxyz(r: Vec3) -> Mat3 {
        Mat3::rot_z(r.z) * Mat3::rot_y(r.y) * Mat3::rot_x(r.x)
    }

    /// Matrix applied to daughter points for a GDML `<rotation>` value:
    /// Geant4 uses the inverse of [`Mat3::tbxyz`] when placing volumes and
    /// boolean operands.
    pub fn from_gdml_rotation(r: Vec3) -> Mat3 {
        Mat3::tbxyz(r).transpose()
    }

    /// Inverse of [`Mat3::from_gdml_rotation`] for a pure rotation.
    pub fn to_gdml_rotation(&self) -> Vec3 {
        let a = self.transpose(); // Rz*Ry*Rx
        let m = a.m;
        if m[2][0].abs() < 1.0 - 1e-12 {
            let y = -m[2][0].asin();
            let x = m[2][1].atan2(m[2][2]);
            let z = m[1][0].atan2(m[0][0]);
            v3(x, y, z)
        } else {
            // gimbal lock: set x = 0
            let y = if m[2][0] < 0.0 { std::f64::consts::FRAC_PI_2 } else { -std::f64::consts::FRAC_PI_2 };
            let z = (-m[0][1]).atan2(m[1][1]);
            v3(0.0, y, z)
        }
    }

    pub fn transpose(&self) -> Mat3 {
        let m = self.m;
        Mat3 { m: [[m[0][0], m[1][0], m[2][0]], [m[0][1], m[1][1], m[2][1]], [m[0][2], m[1][2], m[2][2]]] }
    }
    pub fn det(&self) -> f64 {
        let m = self.m;
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    }
    pub fn inverse(&self) -> Mat3 {
        let m = self.m;
        let d = self.det();
        let c = |a: usize, b: usize, cc: usize, dd: usize| m[a][b] * m[cc][dd] - m[a][dd] * m[cc][b];
        let inv = [
            [c(1, 1, 2, 2), -c(0, 1, 2, 2), c(0, 1, 1, 2)],
            [-c(1, 0, 2, 2), c(0, 0, 2, 2), -c(0, 0, 1, 2)],
            [c(1, 0, 2, 1), -c(0, 0, 2, 1), c(0, 0, 1, 1)],
        ];
        let mut out = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                out[i][j] = inv[i][j] / d;
            }
        }
        Mat3 { m: out }
    }
}

impl Mul for Mat3 {
    type Output = Mat3;
    fn mul(self, o: Mat3) -> Mat3 {
        let mut r = [[0.0; 3]; 3];
        for (i, row) in r.iter_mut().enumerate() {
            for (j, v) in row.iter_mut().enumerate() {
                *v = (0..3).map(|k| self.m[i][k] * o.m[k][j]).sum();
            }
        }
        Mat3 { m: r }
    }
}

impl Mul<Vec3> for Mat3 {
    type Output = Vec3;
    fn mul(self, v: Vec3) -> Vec3 {
        let m = self.m;
        v3(
            m[0][0] * v.x + m[0][1] * v.y + m[0][2] * v.z,
            m[1][0] * v.x + m[1][1] * v.y + m[1][2] * v.z,
            m[2][0] * v.x + m[2][1] * v.y + m[2][2] * v.z,
        )
    }
}

/// Affine transform `p -> m * p + t`.
#[derive(Clone, Copy, Debug, PartialEq, Default)]
pub struct Affine {
    pub m: Mat3,
    pub t: Vec3,
}

impl Affine {
    pub const IDENTITY: Affine = Affine { m: Mat3::IDENTITY, t: Vec3::ZERO };

    pub fn new(m: Mat3, t: Vec3) -> Self {
        Affine { m, t }
    }
    pub fn translation(t: Vec3) -> Self {
        Affine { m: Mat3::IDENTITY, t }
    }
    /// Placement transform as built by Geant4 from GDML position,
    /// rotation and scale values (internal units).
    pub fn from_gdml(pos: Vec3, rot: Vec3, scale: Vec3) -> Self {
        Affine { m: Mat3::from_gdml_rotation(rot) * Mat3::scale(scale), t: pos }
    }
    pub fn apply(&self, p: Vec3) -> Vec3 {
        self.m * p + self.t
    }
    /// `self ∘ other`: apply `other` first, then `self`.
    pub fn compose(&self, other: &Affine) -> Affine {
        Affine { m: self.m * other.m, t: self.m * other.t + self.t }
    }
    pub fn inverse(&self) -> Affine {
        let mi = self.m.inverse();
        Affine { m: mi, t: -(mi * self.t) }
    }
    pub fn is_reflection(&self) -> bool {
        self.m.det() < 0.0
    }
}

impl Mat3 {
    /// Matrix whose columns are `a`, `b`, `c`.
    pub fn from_cols(a: Vec3, b: Vec3, c: Vec3) -> Mat3 {
        Mat3 { m: [[a.x, b.x, c.x], [a.y, b.y, c.y], [a.z, b.z, c.z]] }
    }
    /// Column `j`.
    pub fn col(&self, j: usize) -> Vec3 {
        v3(self.m[0][j], self.m[1][j], self.m[2][j])
    }
    /// A right-handed orthonormal frame whose third column is `axis`.
    pub fn frame_z(axis: Vec3) -> Mat3 {
        let z = axis.normalized();
        let helper = if z.x.abs() < 0.9 { v3(1.0, 0.0, 0.0) } else { v3(0.0, 1.0, 0.0) };
        let x = (helper - z * helper.dot(z)).normalized();
        let y = z.cross(x);
        Mat3::from_cols(x, y, z)
    }
    /// Right-handed orthonormal frame from (approximately) orthogonal
    /// axis directions `a`, `b`, `c` (Gram-Schmidt on `a`, `b`; `c` only
    /// fixes the handedness, which must be right-handed).
    pub fn frame_xy(a: Vec3, b: Vec3) -> Mat3 {
        let x = a.normalized();
        let y = (b - x * b.dot(x)).normalized();
        Mat3::from_cols(x, y, x.cross(y))
    }
    /// Is the matrix a rotation (orthonormal, det +1) up to a uniform
    /// scale factor? Returns the scale factor if so.
    #[allow(clippy::needless_range_loop)]
    pub fn similarity_scale(&self) -> Option<f64> {
        let mt = self.transpose() * *self;
        let s2 = (mt.m[0][0] + mt.m[1][1] + mt.m[2][2]) / 3.0;
        if s2 <= 0.0 {
            return None;
        }
        for i in 0..3 {
            for j in 0..3 {
                let e = if i == j { s2 } else { 0.0 };
                if (mt.m[i][j] - e).abs() > 1e-9 * s2 {
                    return None;
                }
            }
        }
        if self.det() <= 0.0 {
            return None;
        }
        Some(s2.sqrt())
    }
    pub fn is_identity(&self, tol: f64) -> bool {
        (0..3).all(|i| (0..3).all(|j| (self.m[i][j] - if i == j { 1.0 } else { 0.0 }).abs() <= tol))
    }
}

impl Affine {
    pub fn is_identity(&self, tol: f64) -> bool {
        self.m.is_identity(tol) && self.t.length() <= tol
    }
    /// Apply only the linear part (for direction vectors).
    pub fn apply_vector(&self, v: Vec3) -> Vec3 {
        self.m * v
    }
}

/// Axis-aligned bounding box.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Aabb {
    pub min: Vec3,
    pub max: Vec3,
}

impl Aabb {
    pub fn new(min: Vec3, max: Vec3) -> Aabb {
        Aabb { min, max }
    }
    /// Bounding box of a set of points (None if empty).
    pub fn from_points(pts: impl IntoIterator<Item = Vec3>) -> Option<Aabb> {
        let mut it = pts.into_iter();
        let first = it.next()?;
        let mut b = Aabb { min: first, max: first };
        for p in it {
            b.min = b.min.min(p);
            b.max = b.max.max(p);
        }
        Some(b)
    }
    pub fn centre(&self) -> Vec3 {
        (self.min + self.max) * 0.5
    }
    pub fn size(&self) -> Vec3 {
        self.max - self.min
    }
    /// Length of the diagonal.
    pub fn diagonal(&self) -> f64 {
        self.size().length()
    }
    pub fn union(&self, o: &Aabb) -> Aabb {
        Aabb { min: self.min.min(o.min), max: self.max.max(o.max) }
    }
    /// Intersection, or None if disjoint.
    pub fn intersection(&self, o: &Aabb) -> Option<Aabb> {
        let min = self.min.max(o.min);
        let max = self.max.min(o.max);
        if min.x > max.x || min.y > max.y || min.z > max.z {
            None
        } else {
            Some(Aabb { min, max })
        }
    }
    pub fn overlaps(&self, o: &Aabb) -> bool {
        self.intersection(o).is_some()
    }
    pub fn expanded(&self, d: f64) -> Aabb {
        let e = v3(d, d, d);
        Aabb { min: self.min - e, max: self.max + e }
    }
    pub fn corners(&self) -> [Vec3; 8] {
        let (a, b) = (self.min, self.max);
        [
            v3(a.x, a.y, a.z),
            v3(b.x, a.y, a.z),
            v3(a.x, b.y, a.z),
            v3(b.x, b.y, a.z),
            v3(a.x, a.y, b.z),
            v3(b.x, a.y, b.z),
            v3(a.x, b.y, b.z),
            v3(b.x, b.y, b.z),
        ]
    }
    /// Bounding box of this box after an affine transform.
    pub fn transformed(&self, t: &Affine) -> Aabb {
        Aabb::from_points(self.corners().iter().map(|p| t.apply(*p))).unwrap()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn gdml_rotation_roundtrip() {
        let r = v3(0.3, -0.7, 1.9);
        let m = Mat3::from_gdml_rotation(r);
        let back = m.to_gdml_rotation();
        assert!((back - r).length() < 1e-12);
        let id = m * m.inverse();
        assert!((id.m[0][0] - 1.0).abs() < 1e-12 && id.m[0][1].abs() < 1e-12);
    }
}
