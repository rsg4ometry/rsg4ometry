//! Rotation utilities (pyg4ometry `transformation`).
//!
//! Matrices are [`Mat3`] (row-major), angles in radians. "Tait-Bryan xyz"
//! angles `(x, y, z)` denote the matrix `Rz·Ry·Rx`.

use crate::math::{v3, Mat3, Vec3};

pub fn rad2deg(rad: f64) -> f64 {
    rad.to_degrees()
}

pub fn deg2rad(deg: f64) -> f64 {
    deg * (std::f64::consts::PI / 180.0)
}

pub fn grad2rad(grad: f64) -> f64 {
    std::f64::consts::PI * (grad / 200.0)
}

/// `Rz·Ry·Rx` (pyg4ometry `tbxyz2matrix`).
pub fn tbxyz2matrix(a: [f64; 3]) -> Mat3 {
    Mat3::rot_z(a[2]) * Mat3::rot_y(a[1]) * Mat3::rot_x(a[0])
}

/// `Rx·Ry·Rz` (pyg4ometry `tbzyx2matrix`).
pub fn tbzyx2matrix(a: [f64; 3]) -> Mat3 {
    Mat3::rot_x(a[0]) * Mat3::rot_y(a[1]) * Mat3::rot_z(a[2])
}

/// Rotation matrix to (unit axis, angle in [0, π]).
pub fn matrix2axisangle(m: &Mat3) -> (Vec3, f64) {
    let m = &m.m;
    let trace = m[0][0] + m[1][1] + m[2][2];
    let ang = ((trace - 1.0) / 2.0).clamp(-1.0, 1.0).acos();
    let axis = if ang == 0.0 {
        v3(0.0, 0.0, 1.0)
    } else if ang < std::f64::consts::PI - 1e-12 {
        v3(m[2][1] - m[1][2], m[0][2] - m[2][0], m[1][0] - m[0][1]) * (1.0 / (2.0 * ang.sin().abs()))
    } else {
        let a = if m[0][0] >= m[1][1] && m[0][0] >= m[2][2] {
            v3(m[0][0] + 1.0, m[0][1], m[0][2])
        } else if m[1][1] >= m[0][0] && m[1][1] >= m[2][2] {
            v3(m[1][0], m[1][1] + 1.0, m[1][2])
        } else {
            v3(m[2][0], m[2][1], m[2][2] + 1.0)
        };
        a.normalized()
    };
    (axis, ang)
}

/// Axis (need not be normalised) and angle to rotation matrix (active,
/// right-handed).
pub fn axisangle2matrix(axis: Vec3, angle: f64) -> Mat3 {
    Mat3::axis_angle(axis, angle)
}

/// Tait-Bryan xyz angles to axis-angle.
pub fn tbxyz2axisangle(a: [f64; 3]) -> (Vec3, f64) {
    matrix2axisangle(&tbxyz2matrix(a))
}

/// Rotation matrix to Tait-Bryan xyz angles (inverse of [`tbxyz2matrix`]).
pub fn matrix2tbxyz(m: &Mat3) -> [f64; 3] {
    let m = &m.m;
    let a31 = m[2][0].clamp(-1.0, 1.0);
    if a31.abs() < 1.0 - 1e-15 {
        [m[2][1].atan2(m[2][2]), (-a31).asin(), m[1][0].atan2(m[0][0])]
    } else if a31 < 0.0 {
        [m[0][1].atan2(m[0][2]), std::f64::consts::FRAC_PI_2, 0.0]
    } else {
        [(-m[0][1]).atan2(-m[0][2]), -std::f64::consts::FRAC_PI_2, 0.0]
    }
}

pub fn axisangle2tbxyz(axis: Vec3, angle: f64) -> [f64; 3] {
    matrix2tbxyz(&axisangle2matrix(axis, angle))
}

/// Angles of the inverse rotation.
pub fn reverse(a: [f64; 3]) -> [f64; 3] {
    matrix2tbxyz(&tbxyz2matrix(a).transpose())
}

pub fn are_parallel(a: Vec3, b: Vec3, tolerance: f64) -> bool {
    a.dot(b) / (a.length() * b.length()) > 1.0 - tolerance
}

pub fn are_anti_parallel(a: Vec3, b: Vec3, tolerance: f64) -> bool {
    a.dot(b) / (a.length() * b.length()) < -1.0 + tolerance
}

/// Rotation taking the direction `from` to the direction `to`.
pub fn matrix_from(from: Vec3, to: Vec3) -> Mat3 {
    if are_parallel(from, to, 1e-10) {
        return Mat3::IDENTITY;
    }
    if are_anti_parallel(from, to, 1e-10) {
        // rotate by π about an axis perpendicular to `from`
        let f = from.normalized();
        let helper = if f.x.abs() < 0.9 { v3(1.0, 0.0, 0.0) } else { v3(0.0, 1.0, 0.0) };
        return Mat3::axis_angle(f.cross(helper), std::f64::consts::PI);
    }
    let axis = from.cross(to);
    let angle = (from.dot(to) / (from.length() * to.length())).clamp(-1.0, 1.0).acos();
    Mat3::axis_angle(axis, angle)
}

/// Rotation taking `v1` to `v2` and, as far as possible, `e1` to `e2`.
pub fn two_fold_orientation(v1: Vec3, v2: Vec3, e1: Vec3, e2: Vec3) -> Mat3 {
    let m1 = matrix_from(v1, v2);
    let m2 = matrix_from(m1 * e1, e2);
    m2 * m1
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn round_trips() {
        for a in [[0.1, 0.2, 0.3], [-1.0, 0.5, 2.0], [0.0, 0.0, 0.0]] {
            let b = matrix2tbxyz(&tbxyz2matrix(a));
            for k in 0..3 {
                assert!((a[k] - b[k]).abs() < 1e-12);
            }
            let r = reverse(a);
            let p = tbxyz2matrix(r) * tbxyz2matrix(a);
            assert!(p.is_identity(1e-12));
        }
        let (ax, an) = tbxyz2axisangle([0.0, 0.0, 1.0]);
        assert!((ax - v3(0.0, 0.0, 1.0)).length() < 1e-12 && (an - 1.0).abs() < 1e-12);
        let m = axisangle2matrix(v3(1.0, 2.0, 3.0), 2.0);
        let (ax, an) = matrix2axisangle(&m);
        assert!((ax - v3(1.0, 2.0, 3.0).normalized()).length() < 1e-12 && (an - 2.0).abs() < 1e-12);
        // half turn
        let (ax, an) = matrix2axisangle(&axisangle2matrix(v3(0.0, 1.0, 0.0), std::f64::consts::PI));
        assert!((ax.y.abs() - 1.0).abs() < 1e-12 && (an - std::f64::consts::PI).abs() < 1e-12);
    }

    #[test]
    fn from_to() {
        for (a, b) in [
            (v3(0.0, 0.0, 1.0), v3(0.0, 1.0, 0.0)),
            (v3(1.0, 2.0, 3.0), v3(-3.0, 0.5, 1.0)),
            (v3(1.0, 0.0, 0.0), v3(-2.0, 0.0, 0.0)),
            (v3(0.0, 0.0, 1.0), v3(0.0, 0.0, -1.0)),
            (v3(1.0, 1.0, 1.0), v3(2.0, 2.0, 2.0)),
        ] {
            let m = matrix_from(a, b);
            assert!(are_parallel(m * a, b, 1e-10), "{a:?} {b:?}");
            assert!((m.transpose() * m).is_identity(1e-12));
            assert!((m.det() - 1.0).abs() < 1e-12);
        }
        let m = two_fold_orientation(v3(0.0, 0.0, 1.0), v3(1.0, 0.0, 0.0), v3(1.0, 0.0, 0.0), v3(0.0, 1.0, 0.0));
        assert!((m * v3(0.0, 0.0, 1.0) - v3(1.0, 0.0, 0.0)).length() < 1e-12);
        assert!((m * v3(1.0, 0.0, 0.0) - v3(0.0, 1.0, 0.0)).length() < 1e-12);
    }
}
