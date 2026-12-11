//! Ports of pyg4ometry's `tests/pycgal`: `test_2d_boolean.py` (CGAL
//! polygon booleans, here [`rsg4ometry::polygon2d`]) and
//! `test_cgal_mesh_reflection.py` (orientation of a reflected mesh).

use rsg4ometry::math::{v3, Affine, Mat3, Vec3};
use rsg4ometry::mesh::{Csg, Mesh};
use rsg4ometry::polygon2d::{self, PolygonWithHoles};

fn square(sx: f64, sy: f64, ox: f64, oy: f64) -> PolygonWithHoles {
    PolygonWithHoles::new(&[[ox, oy], [ox, sy + oy], [sx + ox, sy + oy], [sx + ox, oy]])
}

fn area(ps: &[PolygonWithHoles]) -> f64 {
    ps.iter().map(|p| p.area()).sum()
}

#[test]
fn polygon_2_union() {
    let r = polygon2d::union(&[square(1.0, 1.0, 0.0, 0.0)], &[square(1.0, 1.0, 0.5, 0.5)]);
    assert_eq!(r.len(), 1);
    assert!((area(&r) - 1.75).abs() < 1e-9, "{r:?}");
    assert!(r[0].contains([1.25, 1.25]) && r[0].contains([0.25, 0.25]) && !r[0].contains([1.25, 0.25]));
}

#[test]
fn polygon_2_intersection() {
    let r = polygon2d::intersection(&[square(1.0, 1.0, 0.0, 0.0)], &[square(1.0, 1.0, 0.5, 0.5)]);
    assert_eq!(r.len(), 1);
    assert!((area(&r) - 0.25).abs() < 1e-9, "{r:?}");
    assert!(r[0].contains([0.75, 0.75]) && !r[0].contains([0.25, 0.25]));
}

#[test]
fn polygon_2_difference() {
    let r = polygon2d::difference(&[square(1.0, 1.0, 0.0, 0.0)], &[square(1.0, 1.0, 0.5, 0.5)]);
    assert_eq!(r.len(), 1);
    assert!((area(&r) - 0.75).abs() < 1e-9, "{r:?}");
    assert!(r[0].contains([0.25, 0.25]) && !r[0].contains([0.75, 0.75]));
}

#[test]
fn polygon_2_difference_hole() {
    // a 5 x 5 square with a 2 x 2 hole ...
    let r = polygon2d::difference(&[square(5.0, 5.0, 0.0, 0.0)], &[square(2.0, 2.0, 1.0, 1.0)]);
    assert_eq!(r.len(), 1);
    assert_eq!(r[0].holes.len(), 1, "{r:?}");
    assert!((area(&r) - 21.0).abs() < 1e-9);
    assert!(!r[0].contains([2.0, 2.0]));
    // ... cut by a strip through the hole: no hole left, one piece
    let r = polygon2d::difference(&r[..1], &[square(1.0, 10.0, 2.0, -3.0)]);
    assert!(!r.is_empty());
    assert!(r.iter().all(|p| p.holes.is_empty()), "{r:?}");
    assert!((area(&r) - (21.0 - 5.0 + 2.0)).abs() < 1e-9, "{}", area(&r));
    assert!(r.iter().any(|p| p.contains([0.5, 0.5])) && r.iter().any(|p| p.contains([4.5, 4.5])));
    assert!(!r.iter().any(|p| p.contains([2.5, 4.5])));
}

/// A cube of side 1 centred at (1, 1, 1), as `CSG.cube([1, 1, 1], [1, 1, 1])`.
fn cube() -> Mesh {
    let (lo, hi) = (v3(0.5, 0.5, 0.5), v3(1.5, 1.5, 1.5));
    let c = |x: bool, y: bool, z: bool| v3(if x { hi.x } else { lo.x }, if y { hi.y } else { lo.y }, if z { hi.z } else { lo.z });
    let faces: [[Vec3; 4]; 6] = [
        [c(false, false, false), c(false, false, true), c(false, true, true), c(false, true, false)],
        [c(true, false, false), c(true, true, false), c(true, true, true), c(true, false, true)],
        [c(false, false, false), c(true, false, false), c(true, false, true), c(false, false, true)],
        [c(false, true, false), c(false, true, true), c(true, true, true), c(true, true, false)],
        [c(false, false, false), c(false, true, false), c(true, true, false), c(true, false, false)],
        [c(false, false, true), c(true, false, true), c(true, true, true), c(false, true, true)],
    ];
    Mesh::from_csg(&Csg::from_loops(faces.iter().map(|f| f.to_vec()).collect()))
}

/// Outward oriented: closed with positive signed volume.
fn outward(m: &Mesh) -> bool {
    m.is_closed() && m.volume() > 0.0
}

#[test]
fn cgal_box_reflection() {
    let c = cube();
    assert!(outward(&c));
    assert!((c.volume() - 1.0).abs() < 1e-12);
    // scaling the vertices by -1 turns the faces inward ...
    let mut s = c.clone();
    s.vertices.iter_mut().for_each(|v| *v = -*v);
    assert!(!outward(&s));
    // ... and reversing the face orientations turns them outward again
    s.triangles.iter_mut().for_each(|t| t.swap(1, 2));
    assert!(outward(&s));
    // Mesh::transformed does both for a reflection
    let t = Affine { m: Mat3::scale(v3(-1.0, -1.0, -1.0)), t: Vec3::default() };
    assert!(t.is_reflection());
    let r = c.transformed(&t);
    assert!(outward(&r));
    assert_eq!(r.bounding_box(), s.bounding_box());
}
