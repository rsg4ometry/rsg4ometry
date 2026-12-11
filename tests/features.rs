//! Ports of pyg4ometry's feature extraction tests (`tests/features`).

mod common;
use rsg4ometry::features::*;
use rsg4ometry::math::v3;
use rsg4ometry::mesh::{Mesh, Mesher};
use rsg4ometry::*;

/// `T720_featureExtract.py`: features of a CAD part, written to and read
/// back from a `.dat` file.
#[test]
fn feature_extract_t720() {
    let Some(stl) = common::testdata_file("stl/ST0372507_01_a.stl") else { return };
    let dir = common::tmpdir("features_t720");
    let out = dir.join("T720_featureExtract.dat");
    let fd = extract(&stl, &ExtractOptions::default(), Some(&out)).unwrap();
    assert!(!fd.features.is_empty());
    let back = FeatureData::read_file(&out).unwrap();
    assert_eq!(back.features.len(), fd.features.len());
    assert!(back.cutters.is_empty());
    for (a, b) in fd.features.iter().zip(&back.features) {
        assert_eq!(a, b);
        assert!((a.plane.normal.length() - 1.0).abs() < 1e-9);
        assert!(a.circumference > 0.0);
    }
    // the coordinate systems of the original test, used as cutters
    let cs1 = CoordinateSystem::new(v3(0.0, 0.0, 0.0), v3(1.0, 0.0, 0.0), v3(0.0, 1.0, 0.0));
    let cs2 = CoordinateSystem::new(v3(0.0, 0.0, 20.0), v3(1.0, 0.0, 0.0), v3(0.0, 1.0, 0.0));
    let fd = extract(&stl, &ExtractOptions { planes: vec![cs1, cs2], ..Default::default() }, Some(&out)).unwrap();
    let back = FeatureData::read_file(&out).unwrap();
    assert_eq!(back.cutters.len(), 2);
    assert_eq!(back, fd);
}

/// `T721_featureExtract_cutTubs.py`: the end faces of a cut tube (a bent
/// beam pipe segment) give a coordinate system at the bending centre, and
/// planes rotated about it cut the pipe into inner and outer rings.
#[test]
fn feature_extract_t721_cut_tubs() {
    let (r1, r2, theta, rho) = (7.0f64, 9.0, 0.1f64, 500.0);
    let d = (theta / 2.0).sin() * rho * 2.0;
    let h = std::f64::consts::FRAC_PI_2 - theta / 2.0;
    let mut reg = Registry::new();
    let kind = SolidKind::CutTubs {
        rmin: r1.into(),
        rmax: r2.into(),
        z: d.into(),
        startphi: 0.into(),
        deltaphi: "2*pi".into(),
        low_x: h.cos().into(),
        low_y: 0.into(),
        low_z: (-h.sin()).into(),
        high_x: h.cos().into(),
        high_y: 0.into(),
        high_z: h.sin().into(),
    };
    reg.add_solid(Solid::new("t1", kind)).unwrap();
    let dir = common::tmpdir("features_t721");
    let stl = dir.join("cutTubs.stl");
    let mesh = Mesh::from_csg(&Mesher::new(&reg).solid("t1").unwrap());
    mesh.write_stl_file(&stl, true).unwrap();
    let dat = dir.join("cutTubs.dat");
    let opts = ExtractOptions { angle: 46.0, ..Default::default() };
    extract(&stl, &opts, Some(&dat)).unwrap();
    let fd = FeatureData::read_file(&dat).unwrap();

    // four planar loops: inner and outer edge of each cut face
    assert_eq!(fd.features.len(), 4);
    for f in &fd.features {
        assert!(f.plane_quality < 1e-4, "{}", f.plane_quality);
        assert!((f.centre.z.abs() - d / 2.0).abs() < 1e-3, "{:?}", f.centre);
    }
    // one plane from each end
    let lo = fd.features.iter().find(|f| f.centre.z < 0.0).unwrap().plane;
    let hi = fd.features.iter().find(|f| f.centre.z > 0.0).unwrap().plane;
    let angle = lo.angle_between(&hi);
    assert!((angle.min(std::f64::consts::PI - angle) - theta).abs() < 1e-6, "{angle}");

    let cs = CoordinateSystem::from_planes(&lo, &hi, &Plane::new(v3(0.0, 0.0, 0.0), v3(0.0, 1.0, 0.0)));
    // the end planes meet at the bending centre
    let centre = rho * (theta / 2.0).cos();
    assert!((cs.origin - v3(centre, 0.0, 0.0)).length() < 1e-3, "{:?}", cs.origin);
    assert!(cs.e2.y.abs() > 1.0 - 1e-9);
    assert!((cs.dist - (cs.origin - lo.point).length()).abs() < 1e-9);
    assert!((cs.rot.det() - 1.0).abs() < 1e-9);
    // e1 lies in the first end plane, so plane() is that end plane
    assert!(cs.plane(0.0, 0.0, 0.0).normal.cross(lo.normal).length() < 1e-6);

    // planes rotated into the pipe cut it in two rings (16-gon perimeters)
    let ring = |r: f64| 32.0 * r * (std::f64::consts::PI / 16.0).sin();
    let sign = if cut(&mesh, &cs.coordinate_system(0.0, 0.01, 0.0).plane(0.0, 0.0, 0.0)).is_empty() { -1.0 } else { 1.0 };
    let planes: Vec<CoordinateSystem> = (1..=4).map(|i| cs.coordinate_system(0.0, sign * 0.01 * i as f64, 0.0)).collect();
    let fd = extract(&stl, &ExtractOptions { planes, ..opts }, Some(&dat)).unwrap();
    assert_eq!(FeatureData::read_file(&dat).unwrap(), fd);
    assert_eq!(fd.cutters.len(), 4);
    for c in &fd.cutters {
        assert_eq!(c.features.len(), 2);
        let mut circ: Vec<f64> = c.features.iter().map(|f| f.circumference).collect();
        circ.sort_by(f64::total_cmp);
        assert!((circ[0] / ring(r1) - 1.0).abs() < 2e-3, "{circ:?}");
        assert!((circ[1] / ring(r2) - 1.0).abs() < 2e-3, "{circ:?}");
        assert!(c.info.plane_quality < 1e-6);
    }
}

#[test]
fn feature_geometry() {
    // plane-plane and line-plane intersection
    let p1 = Plane::new(v3(0.0, 0.0, 1.0), v3(0.0, 0.0, 1.0));
    let p2 = Plane::new(v3(2.0, 0.0, 0.0), v3(1.0, 0.0, 0.0));
    let l = p1.intersect_plane(&p2);
    assert!((l.point - v3(2.0, 0.0, 1.0)).length() < 1e-12);
    assert!(l.dir.cross(v3(0.0, 1.0, 0.0)).length() < 1e-12);
    let p3 = Plane::new(v3(0.0, 5.0, 0.0), v3(0.0, 1.0, 0.0));
    assert!((p3.intersect_line(&l) - v3(2.0, 5.0, 1.0)).length() < 1e-12);
    assert!((p1.angle_between(&p2) - std::f64::consts::FRAC_PI_2).abs() < 1e-12);

    // feature edges of a cube: its 12 edges, one connected set
    let mut reg = Registry::new();
    reg.add_solid(Solid::box_("b", 2, 2, 2)).unwrap();
    let m = Mesh::from_csg(&Mesher::new(&reg).solid("b").unwrap());
    let e = feature_edges(&m, 89.0);
    let total: f64 = e.iter().map(|s| (s[1] - s[0]).length()).sum();
    assert!((total - 24.0).abs() < 1e-9, "{total}");
    assert_eq!(connected_segments(&e).len(), 1);
    // a section through the middle is a 2x2 square
    let s = cut(&m, &Plane::new(v3(0.0, 0.0, 0.3), v3(0.0, 0.0, 1.0)));
    let info = edge_information(&s);
    assert!((info.circumference - 8.0).abs() < 1e-9, "{}", info.circumference);
    assert!(info.plane_quality < 1e-12);
    assert!((info.plane.point - v3(0.0, 0.0, 0.3)).length() < 1e-12);
    assert!((info.range - v3(2.0, 2.0, 0.0)).length() < 1e-12);

    // rotated coordinate systems
    let cs = CoordinateSystem::default();
    let r = cs.coordinate_system(0.0, 0.0, std::f64::consts::FRAC_PI_2);
    assert!((r.e1 - v3(0.0, 1.0, 0.0)).length() < 1e-12);
    assert!((r.e2 - v3(-1.0, 0.0, 0.0)).length() < 1e-12);
    assert!((cs.plane(std::f64::consts::FRAC_PI_2, 0.0, 0.0).normal - v3(0.0, -1.0, 0.0)).length() < 1e-12);
}
