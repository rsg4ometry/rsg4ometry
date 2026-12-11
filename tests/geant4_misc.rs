//! Ports of pyg4ometry's `tests/geant4/test_geant4.py` (TwoVector,
//! transformations, meshes, exceptions), `test_box.py`,
//! `test_overlap_copl.py` and `test_PhysicalVolumeExtent.py`.
//! The VTK visualisation tests and the FreeCAD import test have no
//! equivalent (no interactive viewer; STEP support is built in).

mod common;
use common::*;
use rsg4ometry::analysis::{self, OverlapKind, OverlapOptions};
use rsg4ometry::math::Mat3;
use rsg4ometry::solid::TwoVector;
use rsg4ometry::transformation as tr;
use rsg4ometry::*;
use std::f64::consts::PI;

// ---------- TwoVector ----------

#[test]
fn two_vector_t001_constructor() {
    let v = TwoVector::new(1.0, 2.0);
    assert_eq!((v.x, v.y), (1.0, 2.0));
}

#[test]
fn two_vector_t002_repr() {
    assert_eq!(TwoVector::new(1.0, 2.0).to_string(), "[1, 2]");
}

#[test]
fn two_vector_t003_get_item() {
    let v = TwoVector::new(1.0, 2.0);
    assert_eq!(v[0], 1.0);
    assert_eq!(v[1], 2.0);
    assert_eq!(v.get(2), None);
    assert!(std::panic::catch_unwind(|| v[2]).is_err());
}

#[test]
fn two_vector_t004_add() {
    let (v1, v2) = (TwoVector::new(1.0, 2.0), TwoVector::new(3.0, 4.0));
    assert_eq!(v1 + v2, TwoVector::new(4.0, 6.0));
    assert_eq!(v1 + 5.0, TwoVector::new(6.0, 7.0));
    assert_eq!(v1 + 6.0, TwoVector::new(7.0, 8.0));
    // adding a string is a compile error in Rust
}

#[test]
fn two_vector_t005_sub() {
    let (v1, v2) = (TwoVector::new(1.0, 2.0), TwoVector::new(3.0, 4.0));
    assert_eq!(v1 - v2, TwoVector::new(-2.0, -2.0));
    assert_eq!(v1 - 5.0, TwoVector::new(-4.0, -3.0));
    assert_eq!(v1 - 6.0, TwoVector::new(-5.0, -4.0));
}

#[test]
fn two_vector_t006_mul() {
    assert_eq!(TwoVector::new(1.0, 2.0) * 5.0, TwoVector::new(5.0, 10.0));
}

// ---------- transformation ----------

fn close3(a: Vec3, b: [f64; 3]) {
    assert!((a.x - b[0]).abs() < 1e-9 && (a.y - b[1]).abs() < 1e-9 && (a.z - b[2]).abs() < 1e-9, "{a:?} vs {b:?}");
}

#[test]
fn rad2deg_deg2rad() {
    assert_eq!(tr::rad2deg(PI), 180.0);
    assert_eq!(tr::deg2rad(180.0), PI);
}

#[test]
fn tbxyz2axisangle_xyz() {
    for (i, axis) in [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]].into_iter().enumerate() {
        let mut a = [0.0; 3];
        a[i] = PI / 2.0;
        let (ax, ang) = tr::tbxyz2axisangle(a);
        close3(ax, axis);
        assert!((ang - 1.5707963267948966).abs() < 1e-12);
    }
}

fn m(rows: [[f64; 3]; 3]) -> Mat3 {
    Mat3 { m: rows }
}

#[test]
fn matrix2axisangle_xyz() {
    let (c, s) = (0.5f64.cos(), 0.5f64.sin());
    for (mat, axis) in [
        (m([[1.0, 0.0, 0.0], [0.0, c, -s], [0.0, s, c]]), [1.0, 0.0, 0.0]),
        (m([[c, 0.0, -s], [0.0, 1.0, 0.0], [s, 0.0, c]]), [0.0, -1.0, 0.0]),
        (m([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]]), [0.0, 0.0, 1.0]),
    ] {
        let (ax, ang) = tr::matrix2axisangle(&mat);
        close3(ax, axis);
        assert!((ang - 0.5).abs() < 1e-9);
    }
}

#[test]
fn axisangle2matrix_and_back() {
    for axis in [Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0), Vec3::new(0.0, 0.0, 1.0)] {
        let mat = tr::axisangle2matrix(axis, PI / 2.0);
        assert!((mat.det() - 1.0).abs() < 1e-12);
        let (ax, ang) = tr::matrix2axisangle(&mat);
        close3(ax, axis.to_array());
        assert!((ang - PI / 2.0).abs() < 1e-12);
    }
}

#[test]
fn matrix2tbxyz_tbxyz2matrix() {
    let a = [0.1, -0.4, 1.2];
    let b = tr::matrix2tbxyz(&tr::tbxyz2matrix(a));
    close3(Vec3::new(b[0], b[1], b[2]), a);
}

#[test]
fn matrix_from_to() {
    let mat = tr::matrix_from(Vec3::new(0.0, 0.0, 1.0), Vec3::new(0.0, 1.0, 0.0));
    close3(mat * Vec3::new(0.0, 0.0, 1.0), [0.0, 1.0, 0.0]);
}

// ---------- mesh ----------

fn box_registry() -> Registry {
    let mut r = Registry::new();
    r.add_solid(Solid::box_("s1", 10, 10, 10)).unwrap();
    r.add_solid(Solid::box_("s2", 10, 10, 10)).unwrap();
    r.ensure_nist_material("G4_Galactic");
    r.add_logical_volume(LogicalVolume::new("l1", "s1", "G4_Galactic")).unwrap();
    r
}

#[test]
fn get_local_mesh_and_remesh() {
    let r = box_registry();
    let m = mesh::Mesher::new(&r);
    let a = m.solid("s1").unwrap();
    let b = mesh::Mesher::new(&r).solid("s1").unwrap();
    assert!((a.volume() - 1000.0).abs() < 1e-9);
    assert_eq!(a.volume(), b.volume());
}

// ---------- exceptions ----------

#[test]
fn null_mesh_intersection_subtraction() {
    let mut r = box_registry();
    // identical boxes: the subtraction is empty (pyg4ometry raises
    // NullMeshError), the intersection is the box
    r.add_solid(Solid::intersection("inter", "s1", "s2", Placement::new())).unwrap();
    r.add_solid(Solid::subtraction("subtra", "s1", "s2", Placement::new())).unwrap();
    r.add_solid(Solid::intersection("apart", "s1", "s2", Placement::new().with_position(20, 0, 0, "mm"))).unwrap();
    let m = mesh::Mesher::new(&r);
    assert!((m.solid("inter").unwrap().volume() - 1000.0).abs() < 1e-9);
    assert!(m.solid("subtra").unwrap().is_empty());
    assert!(m.solid("apart").unwrap().is_empty());
    let i = mesh::Mesh::from_csg(&m.solid("apart").unwrap()).info();
    assert!(i.null);
}

#[test]
fn identical_name_error() {
    let mut r = box_registry();
    let e = r.add_solid(Solid::box_("s1", 1, 1, 1)).unwrap_err();
    assert!(matches!(e, Error::Duplicate { kind: "solid", .. }), "{e}");
    assert_eq!(e.to_string(), "duplicate solid name `s1`");
}

// ---------- test_box.py ----------

#[test]
fn simple_box() {
    for write_nist in [false, true] {
        let mut r = Registry::new();
        for (n, v) in [("wx", "100"), ("wy", "100"), ("wz", "100"), ("bx", "10"), ("by", "10"), ("bz", "10")] {
            r.add_constant(n, v).unwrap();
        }
        let (wm, bm) = if write_nist {
            (r.add_nist_material("G4_Galactic").unwrap(), r.add_nist_material("G4_Au").unwrap())
        } else {
            r.ensure_nist_material("G4_Galactic");
            r.ensure_nist_material("G4_Au");
            ("G4_Galactic".to_string(), "G4_Au".to_string())
        };
        r.add_solid(Solid::box_("ws", "wx", "wy", "wz")).unwrap();
        r.add_solid(Solid::box_("bs", "bx", "by", "bz")).unwrap();
        for p in ["pX", "pY", "pZ"] {
            assert_param(&r, "bs", p, 10.0);
        }
        r.add_solid(Solid::box_("bs2", "bx", "by", "bz").with_units("cm", "rad")).unwrap();
        for p in ["pX", "pY", "pZ"] {
            assert_param(&r, "bs2", p, 100.0);
        }
        r.add_logical_volume(LogicalVolume::new("wl", "ws", &wm)).unwrap();
        r.add_logical_volume(LogicalVolume::new("bl", "bs", &bm)).unwrap();
        r.pv([0.0; 3], [0.0; 3], "bl", "b_pv1", "wl");
        r.set_world("wl");
        assert!(r.solids["bs"].describe(&r).contains("bs"));
        let (lo, hi) = analysis::lv_extent(&r, "wl", true).unwrap().unwrap();
        close3(lo, [-50.0; 3]);
        close3(hi, [50.0; 3]);
        let (lo, hi) = analysis::lv_extent(&r, "wl", false).unwrap().unwrap();
        close3(lo, [-5.0; 3]);
        close3(hi, [5.0; 3]);
        check_gdml(&r, &format!("simple_box_{write_nist}.gdml"), None);
    }
}

// ---------- test_overlap_copl.py ----------

#[test]
fn overlap_copl() {
    let mut r = Registry::new();
    let (wx, bx) = (75.0, 10.0);
    for (n, v) in [("wx", "75"), ("wy", "25"), ("wz", "25"), ("bx", "10")] {
        r.add_constant(n, v).unwrap();
    }
    r.add_position("b1pos", "-bx", 0, 0, "mm").unwrap();
    r.add_position("b2pos", 0, 0, 0, "mm").unwrap();
    r.add_position("b3pos", "bx", 0, 0, "mm").unwrap();
    r.ensure_nist_material("G4_Galactic");
    r.ensure_nist_material("G4_Fe");
    r.add_solid(Solid::box_("ws", "1.5*wx", "4*wy", "2.5*wz")).unwrap();
    r.add_solid(Solid::box_("bs", "1.0*bx", "1.0*bx", "1.0*bx")).unwrap();
    r.add_logical_volume(LogicalVolume::new("wl", "ws", "G4_Galactic")).unwrap();
    r.add_logical_volume(LogicalVolume::new("bl", "bs", "G4_Fe")).unwrap();
    let q = 3.14159 / 4.0;
    let placements: [([f64; 3], [f64; 3]); 14] = [
        ([0.0; 3], [-1.5 * wx / 2.0 + bx / 2.0, 0.0, 0.0]),
        ([0.0; 3], [-wx / 4.0 + bx / 2.0, -2.0 * bx, 0.0]),
        ([0.0; 3], [-wx / 4.0 + bx / 2.0 + bx / 2.0, -2.0 * bx + bx / 2.0, bx]),
        ([0.0; 3], [wx / 4.0 - bx / 2.0, -2.0 * bx, 0.0]),
        ([0.0; 3], [wx / 4.0 - bx / 2.0, -2.0 * bx + bx / 2.0, bx]),
        ([0.0; 3], [wx / 2.0 - bx / 2.0, -2.0 * bx, 0.0]),
        ([0.0, 0.0, q], [wx / 2.0 - bx / 2.0, -2.0 * bx + 2.0 * bx / 4.0, bx]),
        ([0.0; 3], [-wx / 4.0 + bx / 2.0, 2.0 * bx, 0.0]),
        ([0.0; 3], [-wx / 4.0 + bx / 2.0 + bx / 2.0, 2.0 * bx + bx / 2.0, 0.0]),
        ([0.0; 3], [wx / 4.0 - bx / 2.0, 2.0 * bx, 0.0]),
        ([0.0; 3], [wx / 4.0 - bx / 2.0, 2.0 * bx + bx / 2.0, 0.0]),
        ([0.0; 3], [wx / 2.0 - bx / 2.0, 2.0 * bx, 0.0]),
        ([0.0, 0.0, q], [wx / 2.0 - bx / 2.0, 2.0 * bx + 2.0 * bx / 4.0, 0.0]),
        ([0.0; 3], [1.5 * wx / 2.0 - bx / 4.0, 0.0, 0.0]),
    ];
    for (i, (rot, pos)) in placements.iter().enumerate() {
        r.pv(*rot, *pos, "bl", &format!("b_pv{}", i + 1), "wl");
    }
    r.set_world("wl");
    let o = analysis::check_overlaps(&r, "wl", true, &OverlapOptions { coplanar: true, ..Default::default() }).unwrap();
    let pair = |k: &OverlapKind| match k {
        OverlapKind::Daughters { a, b } => ("volume", a.clone(), b.clone()),
        OverlapKind::CoplanarDaughters { a, b } => ("coplanar", a.clone(), b.clone()),
        OverlapKind::Protrusion { daughter } => ("protrusion", daughter.clone(), String::new()),
        OverlapKind::CoplanarMother { daughter } => ("coplanar_mother", daughter.clone(), String::new()),
    };
    let mut found: Vec<_> = o.iter().map(|x| pair(&x.kind)).collect();
    found.sort();
    let s = |a: &'static str, b: &str, c: &str| (a, b.to_string(), c.to_string());
    let mut expected = vec![
        // stacked boxes sharing (part of) a face
        s("coplanar", "b_pv2", "b_pv3"),
        s("coplanar", "b_pv4", "b_pv5"),
        s("coplanar", "b_pv6", "b_pv7"),
        // box against the world's -x face
        s("coplanar_mother", "b_pv1", ""),
        // box sticking out of the world's +x face
        s("protrusion", "b_pv14", ""),
        // overlapping pairs
        s("volume", "b_pv10", "b_pv11"),
        s("volume", "b_pv12", "b_pv13"),
        s("volume", "b_pv8", "b_pv9"),
    ];
    expected.sort();
    assert_eq!(found, expected);
    // extents as computed by the Python fixture
    let (lo, hi) = analysis::lv_extent(&r, "wl", true).unwrap().unwrap();
    close3(lo, [-56.25, -50.0, -31.25]);
    assert!((hi.x - 58.75).abs() < 1e-9 && (hi.y - 50.0).abs() < 1e-9);
}

// ---------- test_PhysicalVolumeExtent.py ----------

#[test]
fn pv_extent_matches_placed_mesh() {
    for scale in [None, Some([-1.0, 1.0, 1.0])] {
        let mut r = Registry::new();
        r.ensure_nist_material("G4_Galactic");
        r.ensure_nist_material("G4_Cu");
        r.add_solid(Solid::box_("ws", 1000, 1000, 1000)).unwrap();
        r.add_solid(Solid::box_("bs", 100, 20, 10)).unwrap();
        r.add_logical_volume(LogicalVolume::new("wl", "ws", "G4_Galactic")).unwrap();
        r.add_logical_volume(LogicalVolume::new("bl", "bs", "G4_Cu")).unwrap();
        r.pv_full([0.3, 0.5, 0.7], [10.0, 20.0, 30.0], "bl", "bp", "wl", 0, scale);
        let pv = &r.logical_volumes["wl"].daughters[0];
        let m = mesh::Mesher::new(&r);
        let (mlo, mhi) = r.daughter_mesh(&m, pv).unwrap().unwrap().bounding_box().unwrap();
        let (lo, hi) = analysis::pv_extent(&r, pv).unwrap().unwrap();
        assert!((lo - mlo).length() < 1e-9 && (hi - mhi).length() < 1e-9, "{scale:?}: {lo:?} {hi:?} vs {mlo:?} {mhi:?}");
    }
}
