//! Ports of pyg4ometry's `tests/geant4/test_geant4solids.py` structure
//! tests T101–T116: placement hierarchies, overlap checks, assemblies,
//! replicas, parameterised volumes and reflections.

mod common;
use common::*;
use rsg4ometry::analysis::{self, OverlapKind, OverlapOptions};
use rsg4ometry::*;

fn world(r: &mut Registry, w: [&str; 3], unit: &str) {
    for (n, v) in ["wx", "wy", "wz"].iter().zip(w) {
        r.add_constant(n, v).unwrap();
    }
    r.add_solid(Solid::box_("ws", "wx", "wy", "wz").with_units(unit, "rad")).unwrap();
    r.ensure_nist_material("G4_Galactic");
    r.ensure_nist_material("G4_Fe");
    r.add_logical_volume(LogicalVolume::new("wl", "ws", "G4_Galactic")).unwrap();
    r.set_world("wl");
}

/// Placement with expressions; the position is named `<pv>_pos` as
/// pyg4ometry writes it.
fn place(r: &mut Registry, mother: &str, pv: &str, lv: &str, pos: [&str; 3], rot: Option<[&str; 3]>) {
    let mut p = Placement::new();
    if pos.iter().any(|x| *x != "0") {
        p.position = Some(VecRef::Inline { name: Some(format!("{pv}_pos")), v: Vector::new(pos[0], pos[1], pos[2], "mm") });
    }
    if let Some(rt) = rot {
        p.rotation = Some(VecRef::Inline { name: Some(format!("{pv}_rot")), v: Vector::new(rt[0], rt[1], rt[2], "rad") });
    }
    r.add_daughter(mother, PhysicalVolume::new(pv, lv, p)).unwrap();
}

fn volume_overlaps(o: &[analysis::Overlap]) -> usize {
    o.iter().filter(|x| matches!(x.kind, OverlapKind::Daughters { .. } | OverlapKind::Protrusion { .. })).count()
}

fn coplanar_overlaps(o: &[analysis::Overlap]) -> usize {
    o.iter().filter(|x| matches!(x.kind, OverlapKind::CoplanarDaughters { .. })).count()
}

fn bx_positions(r: &mut Registry) {
    r.add_position("b1pos", "-bx", 0, 0, "mm").unwrap();
    r.add_position("b2pos", 0, 0, 0, "mm").unwrap();
    r.add_position("b3pos", "bx", 0, 0, "mm").unwrap();
}

/// `T101_physical_logical`: three levels of touching boxes.
#[test]
fn t101_physical_logical() {
    let mut r = Registry::new();
    world(&mut r, ["100", "100", "100"], "mm");
    r.add_constant("bx", "10").unwrap();
    bx_positions(&mut r);
    for (n, x, y, z) in [("r1pos", "0", "-bx", "0"), ("r2pos", "0", "0", "0"), ("r3pos", "0", "bx", "0")]
        .into_iter()
        .chain([("l1pos", "0", "0", "-bx"), ("l2pos", "0", "0", "0"), ("l3pos", "0", "0", "bx")])
    {
        r.add_position(n, x, y, z, "mm").unwrap();
    }
    r.add_solid(Solid::box_("bs", "bx", "bx", "bx")).unwrap();
    r.add_solid(Solid::box_("rs", "3*bx", "bx", "bx")).unwrap();
    r.add_solid(Solid::box_("ls", "3*bx", "3*bx", "bx")).unwrap();
    r.add_solid(Solid::box_("cs", "3*bx", "3*bx", "3*bx")).unwrap();
    r.add_logical_volume(LogicalVolume::new("bl", "bs", "G4_Fe")).unwrap();
    for (lv, s) in [("rl", "rs"), ("ll", "ls"), ("cl", "cs")] {
        r.add_logical_volume(LogicalVolume::new(lv, s, "G4_Galactic")).unwrap();
    }
    place(&mut r, "rl", "b_pv1", "bl", ["-bx", "0", "0"], None);
    place(&mut r, "rl", "b_pv2", "bl", ["0", "0", "0"], None);
    place(&mut r, "rl", "b_pv3", "bl", ["bx", "0", "0"], None);
    place(&mut r, "ll", "r_pv1", "rl", ["0", "-bx", "0"], None);
    place(&mut r, "ll", "r_pv2", "rl", ["0", "0", "0"], None);
    place(&mut r, "ll", "r_pv3", "rl", ["0", "bx", "0"], None);
    place(&mut r, "cl", "l_pv1", "ll", ["0", "0", "-bx"], None);
    place(&mut r, "cl", "l_pv2", "ll", ["0", "0", "0"], None);
    place(&mut r, "cl", "l_pv3", "ll", ["0", "0", "bx"], None);
    place(&mut r, "wl", "c_pv1", "cl", ["0", "0", "0"], None);

    let o = analysis::check_overlaps(&r, "wl", true, &OverlapOptions::default()).unwrap();
    assert_eq!(volume_overlaps(&o), 0, "{o:#?}");
    // the boxes tile their mothers: neighbours share faces
    assert!(coplanar_overlaps(&o) > 0);
    check_gdml(&r, "T101_physical_logical.gdml", Some("T101_physical_logical.gdml"));

    let (lo, hi) = analysis::lv_extent(&r, "wl", true).unwrap().unwrap();
    assert!((lo.x + 50.0).abs() < 1e-9 && (hi.x - 50.0).abs() < 1e-9);
    let (lo, hi) = analysis::lv_extent(&r, "wl", false).unwrap().unwrap();
    assert!((lo.x + 15.0).abs() < 1e-9 && (hi.z - 15.0).abs() < 1e-9, "{lo:?} {hi:?}");
}

/// `T102_overlap_none`: separated boxes, no overlaps at all.
#[test]
fn t102_overlap_none() {
    let mut r = Registry::new();
    world(&mut r, ["100", "100", "100"], "mm");
    r.add_constant("bx", "10").unwrap();
    bx_positions(&mut r);
    r.add_solid(Solid::box_("bs", "0.9*bx", "0.9*bx", "0.9*bx")).unwrap();
    r.add_solid(Solid::box_("rs", "3*bx", "bx", "bx")).unwrap();
    r.add_logical_volume(LogicalVolume::new("bl", "bs", "G4_Fe")).unwrap();
    r.add_logical_volume(LogicalVolume::new("rl", "rs", "G4_Galactic")).unwrap();
    place(&mut r, "rl", "b_pv1", "bl", ["-bx", "0", "0"], None);
    place(&mut r, "rl", "b_pv2", "bl", ["0", "0", "0"], None);
    place(&mut r, "rl", "b_pv3", "bl", ["bx", "0", "0"], None);
    place(&mut r, "wl", "r_pv1", "rl", ["0", "0", "0"], None);
    let o = analysis::check_overlaps(&r, "wl", true, &OverlapOptions::default()).unwrap();
    assert!(o.is_empty(), "{o:#?}");
    check_gdml(&r, "T102_overlap_none.gdml", Some("T102_overlap_none.gdml"));
    let (lo, hi) = analysis::lv_extent(&r, "wl", false).unwrap().unwrap();
    assert!((lo.x + 15.0).abs() < 1e-9 && (hi.y - 5.0).abs() < 1e-9);
}

/// `T103_overlap_copl`: boxes touching in various coplanar ways.
#[test]
fn t103_overlap_copl() {
    let mut r = Registry::new();
    world(&mut r, ["75", "25", "25"], "mm");
    r.solids.get_mut("ws").unwrap().kind = SolidKind::Box { x: "1.5*wx".into(), y: "4*wy".into(), z: "2.5*wz".into() };
    r.add_constant("bx", "10").unwrap();
    bx_positions(&mut r);
    r.add_solid(Solid::box_("bs", "bx", "bx", "bx")).unwrap();
    r.add_logical_volume(LogicalVolume::new("bl", "bs", "G4_Fe")).unwrap();
    let rot = Some(["0", "0", "3.14159/4"]);
    let pl: [(&str, [&str; 3], Option<[&str; 3]>); 14] = [
        ("b_pv1", ["-1.5*wx/2+bx/2", "0", "0"], None),
        ("b_pv2", ["-wx/4+bx/2", "-2*bx", "0"], None),
        ("b_pv3", ["-wx/4+bx/2+bx/2", "-2*bx+bx/2", "bx"], None),
        ("b_pv4", ["wx/4-bx/2", "-2*bx", "0"], None),
        ("b_pv5", ["wx/4-bx/2", "-2*bx+bx/2", "bx"], None),
        ("b_pv6", ["wx/2-bx/2", "-2*bx", "0"], None),
        ("b_pv7", ["wx/2-bx/2", "-2*bx+2*bx/4", "bx"], rot),
        ("b_pv8", ["-wx/4+bx/2", "2*bx", "0"], None),
        ("b_pv9", ["-wx/4+bx/2+bx/2", "2*bx+bx/2", "0"], None),
        ("b_pv10", ["wx/4-bx/2", "2*bx", "0"], None),
        ("b_pv11", ["wx/4-bx/2", "2*bx+bx/2", "0"], None),
        ("b_pv12", ["wx/2-bx/2", "2*bx", "0"], None),
        ("b_pv13", ["wx/2-bx/2", "2*bx+2*bx/4", "0"], rot),
        ("b_pv14", ["1.5*wx/2-bx/4", "0", "0"], None),
    ];
    for (n, p, rt) in pl {
        place(&mut r, "wl", n, "bl", p, rt);
    }
    let o = analysis::check_overlaps(&r, "wl", true, &OverlapOptions::default()).unwrap();
    let has = |k: &dyn Fn(&OverlapKind) -> bool| o.iter().any(|x| k(&x.kind));
    fn pair(a: &'static str, b: &'static str) -> impl Fn(&OverlapKind) -> bool {
        move |k: &OverlapKind| match k {
            OverlapKind::Daughters { a: x, b: y } | OverlapKind::CoplanarDaughters { a: x, b: y } => (x == a && y == b) || (x == b && y == a),
            _ => false,
        }
    }
    // b_pv1 touches the world's -x face: coplanar with the mother, inside
    assert!(!has(&|k| matches!(k, OverlapKind::Protrusion { daughter } if daughter == "b_pv1")));
    // b_pv14 sticks out of the world by bx/4
    assert!(has(&|k| matches!(k, OverlapKind::Protrusion { daughter } if daughter == "b_pv14")), "{o:#?}");
    // b_pv2 / b_pv3 share part of a face (bx above), b_pv8 / b_pv9 overlap
    assert!(has(&pair("b_pv2", "b_pv3")), "{o:#?}");
    assert!(has(&pair("b_pv8", "b_pv9")), "{o:#?}");
    assert!(coplanar_overlaps(&o) > 0);
    check_gdml(&r, "T103_overlap_copl.gdml", Some("T103_overlap_copl.gdml"));
}

/// `T103_overlap_copl_simple`: two boxes sharing a face, one rotated.
#[test]
fn t103_overlap_copl_simple() {
    let mut r = Registry::new();
    world(&mut r, ["100", "100", "100"], "mm");
    r.add_constant("bx", "25").unwrap();
    r.add_solid(Solid::box_("bs", "bx", "bx", "bx")).unwrap();
    r.add_logical_volume(LogicalVolume::new("bl", "bs", "G4_Fe")).unwrap();
    place(&mut r, "wl", "b_pv1", "bl", ["0", "0", "0"], None);
    place(&mut r, "wl", "b_pv2", "bl", ["0", "bx", "0"], Some(["0", "0.3", "0"]));
    let o = analysis::check_overlaps(&r, "wl", true, &OverlapOptions::default()).unwrap();
    assert_eq!(volume_overlaps(&o), 0, "{o:#?}");
    assert_eq!(coplanar_overlaps(&o), 1, "{o:#?}");
    check_gdml(&r, "T103_overlap_copl_simple.gdml", Some("T103_overlap_copl_simple.gdml"));
}

/// `T104_overlap_volu`: boxes 10 % longer than their pitch overlap.
#[test]
fn t104_overlap_volu() {
    let mut r = Registry::new();
    world(&mut r, ["100", "100", "100"], "mm");
    r.add_constant("bx", "10").unwrap();
    bx_positions(&mut r);
    for (n, f) in [("bs1", "0.9"), ("bs2", "0.8"), ("bs3", "0.7")] {
        r.add_solid(Solid::box_(n, "1.1*bx", format!("{f}*bx").as_str(), format!("{f}*bx").as_str())).unwrap();
    }
    r.add_solid(Solid::box_("rs", "3*bx", "2*bx", "2*bx")).unwrap();
    for (lv, s) in [("bl1", "bs1"), ("bl2", "bs2"), ("bl3", "bs3")] {
        r.add_logical_volume(LogicalVolume::new(lv, s, "G4_Fe")).unwrap();
    }
    r.add_logical_volume(LogicalVolume::new("rl", "rs", "G4_Galactic")).unwrap();
    place(&mut r, "rl", "b_pv1", "bl1", ["-bx", "0", "0"], None);
    place(&mut r, "rl", "b_pv2", "bl2", ["0", "0", "0"], None);
    place(&mut r, "rl", "b_pv3", "bl3", ["bx", "0", "0"], None);
    place(&mut r, "wl", "r_pv1", "rl", ["3*bx", "0", "0"], None);
    let p = Placement { position: Some(VecRef::Inline { name: Some("r_pv2_pos".into()), v: Vector::new("-3*bx", 0, 0, "mm") }), ..Default::default() };
    r.add_daughter("wl", PhysicalVolume::new("r_pv2", "rl", p).with_copy_number(1)).unwrap();

    let o = analysis::check_overlaps(&r, "wl", true, &OverlapOptions::default()).unwrap();
    let d: Vec<_> = o.iter().filter(|x| matches!(x.kind, OverlapKind::Daughters { .. })).collect();
    // b_pv1/b_pv2 and b_pv2/b_pv3 overlap by 0.1 bx in x (checked once per
    // logical volume); the outer rl volumes touch the ends of b_pv1/b_pv3
    assert_eq!(d.len(), 2, "{o:#?}");
    for x in &d {
        // overlap 1 mm x (0.8 or 0.7 bx)^2
        assert!((x.volume - 64.0).abs() < 1e-6 || (x.volume - 49.0).abs() < 1e-6, "{x:?}");
    }
    // the daughters stick out of rl at its ends by 0.05 bx
    assert!(o.iter().any(|x| matches!(&x.kind, OverlapKind::Protrusion { daughter } if daughter == "b_pv1")), "{o:#?}");
    check_gdml(&r, "T104_overlap_volu.gdml", Some("T104_overlap_volu.gdml"));
}

/// `T105_assembly`: two rotated tubes in an assembly.
#[test]
fn t105_assembly() {
    let mut r = Registry::new();
    world(&mut r, ["2", "2", "2"], "m");
    r.add_constant("HALPPI", "pi/2.").unwrap();
    r.add_constant("TWOPI", "2*pi").unwrap();
    r.add_position("centre", 0, 0, 0, "m").unwrap();
    r.add_rotation("identity", 0, 0, 0, "rad").unwrap();
    r.add_rotation("alignSurfX", 0, "HALPPI", 0, "rad").unwrap();
    r.add_rotation("alignSurfY", "HALPPI", 0, 0, "rad").unwrap();
    r.add_solid(Solid::tubs("ts", 0.1075, 0.1875, 0.1875, 0, "TWOPI").with_units("m", "rad")).unwrap();
    r.add_assembly(AssemblyVolume::new("wa")).unwrap();
    r.add_logical_volume(LogicalVolume::new("tl", "ts", "G4_Fe")).unwrap();
    for (pv, z, rot) in [("t_pv1", 500, "alignSurfX"), ("t_pv2", -500, "alignSurfY")] {
        let p = Placement {
            position: Some(VecRef::Inline { name: Some(format!("{pv}_pos")), v: Vector::new(0, 0, z, "mm") }),
            rotation: Some(VecRef::Ref(rot.into())),
            ..Default::default()
        };
        r.add_daughter("wa", PhysicalVolume::new(pv, "tl", p)).unwrap();
    }
    r.add_daughter("wl", PhysicalVolume::new("a_pv1", "wa", Placement::new())).unwrap();
    check_gdml(&r, "T105_assembly.gdml", Some("T105_assembly.gdml"));
    let o = analysis::check_overlaps(&r, "wl", true, &OverlapOptions::default()).unwrap();
    assert!(o.is_empty(), "{o:#?}");
    // tube rotated about y: its axis along x, radius 187.5 mm
    let (lo, hi) = analysis::lv_extent(&r, "wl", false).unwrap().unwrap();
    assert!((hi.z - (500.0 + 187.5)).abs() < 1e-6, "{hi:?}");
    assert!((lo.z + 500.0 + 187.5).abs() < 1e-6, "{lo:?}");
    // t_pv1 (rotated about y) has its axis along x: half length 93.75;
    // t_pv2 (rotated about x) keeps its full radius in x
    assert!((hi.x - 187.5).abs() < 1e-6, "{hi:?}");
    let t1 = analysis::flatten(&r, "wl", None).unwrap().into_iter().find(|p| p.path.ends_with("t_pv1")).unwrap();
    let (lo1, hi1) = t1.mesh(&mesh::Mesher::new(&r)).unwrap().bounding_box().unwrap();
    assert!((hi1.x - 93.75).abs() < 1e-6 && (lo1.x + 93.75).abs() < 1e-6, "{lo1:?} {hi1:?}");
}

fn replica_xyz(axis: Axis, m: [&str; 3], out: &str) {
    let mut r = Registry::new();
    world(&mut r, ["1000", "1000", "1000"], "mm");
    for (n, v) in [("bx", "100"), ("by", "100"), ("bz", "100"), ("mbx", m[0]), ("mby", m[1]), ("mbz", m[2])] {
        r.add_constant(n, v).unwrap();
    }
    r.add_solid(Solid::box_("bs", "bx", "by", "bz")).unwrap();
    r.add_solid(Solid::box_("mbs", "mbx", "mby", "mbz")).unwrap();
    r.add_logical_volume(LogicalVolume::new("bl", "bs", "G4_Fe")).unwrap();
    r.add_logical_volume(LogicalVolume::new("ml", "mbs", "G4_Galactic")).unwrap();
    r.add_daughter("ml", PhysicalVolume::replica("mbl", "bl", axis, 8, 100, 0, "mm")).unwrap();
    place(&mut r, "wl", "ml_pv1", "ml", ["0", "0", "0"], None);
    check_gdml(&r, out, Some(out));
    // eight copies tile the mother exactly
    let pl = analysis::flatten(&r, "wl", None).unwrap();
    let copies: Vec<_> = pl.iter().filter(|p| p.logical == "bl").collect();
    assert_eq!(copies.len(), 8);
    let (lo, hi) = analysis::lv_extent(&r, "ml", false).unwrap().unwrap();
    let ext = hi - lo;
    let i = match axis {
        Axis::X => ext.x,
        Axis::Y => ext.y,
        _ => ext.z,
    };
    assert!((i - 800.0).abs() < 1e-9, "{ext:?}");
    let o = analysis::check_overlaps(&r, "wl", true, &OverlapOptions { coplanar: false, ..Default::default() }).unwrap();
    assert!(o.is_empty(), "{o:#?}");
}

/// `T106_replica_x`, `T107_replica_y`, `T108_replica_z`
#[test]
fn t106_108_replica_xyz() {
    replica_xyz(Axis::X, ["800", "100", "100"], "T106_replica_x.gdml");
    replica_xyz(Axis::Y, ["100", "800", "100"], "T107_replica_y.gdml");
    replica_xyz(Axis::Z, ["100", "100", "800"], "T108_replica_z.gdml");
}

/// `T109_replica_phi`
#[test]
fn t109_replica_phi() {
    let mut r = Registry::new();
    world(&mut r, ["1000", "1000", "1000"], "mm");
    for (n, v) in [("bx", "100"), ("by", "100"), ("bz", "100"), ("rmin", "100"), ("rmax", "200"), ("z", "800"), ("mtdphi", "2*pi"), ("tdphi", "2*pi/8.0")]
    {
        r.add_constant(n, v).unwrap();
    }
    r.add_solid(Solid::tubs("ts", "rmin", "rmax", "z", 0, "tdphi")).unwrap();
    r.add_solid(Solid::tubs("mts", "rmin", "rmax", "z", 0, "mtdphi")).unwrap();
    r.add_logical_volume(LogicalVolume::new("tl", "ts", "G4_Fe")).unwrap();
    r.add_logical_volume(LogicalVolume::new("ml", "mts", "G4_Galactic")).unwrap();
    r.add_daughter("ml", PhysicalVolume::replica("mtl", "tl", Axis::Phi, 8, "tdphi", 0, "rad")).unwrap();
    place(&mut r, "wl", "ml_pv1", "ml", ["0", "0", "0"], None);
    check_gdml(&r, "T109_replica_phi.gdml", Some("T109_replica_phi.gdml"));
    let pl = analysis::flatten(&r, "wl", None).unwrap();
    assert_eq!(pl.iter().filter(|p| p.logical == "tl").count(), 8);
    let (lo, hi) = analysis::lv_extent(&r, "ml", false).unwrap().unwrap();
    assert!((hi.x - 200.0).abs() < 1e-6 && (lo.y + 200.0).abs() < 1e-6, "{lo:?} {hi:?}");
}

/// `T110_replica_rho`
#[test]
fn t110_replica_rho() {
    let mut r = Registry::new();
    world(&mut r, ["1000", "1000", "1000"], "mm");
    for (n, v) in [
        ("bx", "100"),
        ("by", "100"),
        ("bz", "100"),
        ("rmin", "100"),
        ("rmax", "200"),
        ("z", "800"),
        ("mtdphi", "2*pi"),
        ("tdphi", "2*pi"),
        ("nreplicas", "8"),
        ("tdR", "rmax/nreplicas"),
    ] {
        r.add_constant(n, v).unwrap();
    }
    r.add_solid(Solid::tubs("ts", 0, "rmax", "z", 0, "tdphi")).unwrap();
    r.add_solid(Solid::tubs("mts", 0, "rmax", "z", 0, "mtdphi")).unwrap();
    r.add_logical_volume(LogicalVolume::new("tl", "ts", "G4_Fe")).unwrap();
    r.add_logical_volume(LogicalVolume::new("ml", "mts", "G4_Galactic")).unwrap();
    r.add_daughter("ml", PhysicalVolume::replica("mtl", "tl", Axis::Rho, "nreplicas", "tdR", 0, "mm")).unwrap();
    place(&mut r, "wl", "ml_pv1", "ml", ["0", "0", "0"], None);
    check_gdml(&r, "T110_replica_rho.gdml", Some("T110_replica_rho.gdml"));
    let pl = analysis::flatten(&r, "wl", None).unwrap();
    assert_eq!(pl.iter().filter(|p| p.logical == "tl").count(), 8);
    // rings of 25 mm: the outermost reaches rmax
    let (_, hi) = analysis::lv_extent(&r, "ml", false).unwrap().unwrap();
    assert!((hi.x - 200.0).abs() < 1e-6, "{hi:?}");
}

fn parameterised(tube: bool) -> Registry {
    let mut r = Registry::new();
    world(&mut r, ["1000", "1000", "1000"], "mm");
    for n in ["bx", "by", "bz"] {
        r.add_constant(n, "10").unwrap();
    }
    r.add_solid(Solid::box_("bs", "20*bx", "20*by", "20*bz")).unwrap();
    r.add_logical_volume(LogicalVolume::new("bl1", "bs", "G4_Fe")).unwrap();
    let pv_name = if tube {
        for (n, v) in [("pRMin", "5"), ("pRMax", "25"), ("pDz", "50"), ("pSPhi", "0"), ("pDPhi", "2*pi")] {
            r.add_constant(n, v).unwrap();
        }
        r.add_solid(Solid::tubs("tsp", "pRMin", "pRMax", "pDz", "pSPhi", "pDPhi")).unwrap();
        r.add_logical_volume(LogicalVolume::new("tl2", "tsp", "G4_Fe")).unwrap();
        "tl2"
    } else {
        r.add_solid(Solid::box_("bsp", "bx", "by", "bz")).unwrap();
        r.add_logical_volume(LogicalVolume::new("bl2", "bsp", "G4_Fe")).unwrap();
        "bl2"
    };
    place(&mut r, "wl", "b_pv1", "bl1", ["0", "0", "0"], None);
    let boxes = [
        ("0.8", "0.8", "0.4"),
        ("0.85", "0.85", "0.5"),
        ("0.9", "0.9", "0.6"),
        ("0.95", "0.95", "0.7"),
        ("1.00", "1.00", "0.8"),
        ("1.05", "1.05", "0.9"),
        ("1.05", "1.05", "1.0"),
        ("1.15", "1.15", "1.1"),
        ("1.2", "1.2", "1.2"),
    ];
    let mut params = Vec::new();
    for i in 0..9 {
        let k = i + 1;
        r.add_position(&format!("bp{k}"), 0.0, 0.0, format!("{}*bx", 2 * i as i64 - 8).as_str(), "mm").unwrap();
        r.add_rotation(&format!("br{k}"), 0.0, 0.0, -0.4 + 0.1 * i as f64, "rad").unwrap();
        let dims = if tube {
            let rmin = format!("{:.1}", 0.1 * k as f64);
            let rmax = format!("{:.1}", 1.0 + 0.2 * i as f64);
            let dphi = format!("2*pi*{:.1}", 0.1 * k as f64);
            ParamDims::new(
                "tube_dimensions",
                &[("InR", &rmin), ("OutR", &rmax), ("hz", "2.5"), ("StartPhi", "0"), ("DeltaPhi", &dphi), ("lunit", "mm"), ("aunit", "rad")],
            )
        } else {
            let (x, y, z) = boxes[i];
            let (x, y, z) = (format!("bx*{x}"), format!("by*{y}"), format!("bz*{z}"));
            ParamDims::new("box_dimensions", &[("x", &x), ("y", &y), ("z", &z), ("lunit", "mm")])
        };
        params.push(Parameter {
            number: k,
            position: Some(VecRef::Ref(format!("bp{k}"))),
            rotation: Some(VecRef::Ref(format!("br{k}"))),
            dims: Some(dims),
        });
    }
    let name = if tube { "ptv" } else { "pbv" };
    r.add_daughter("bl1", PhysicalVolume { name: name.into(), volume: pv_name.into(), kind: PvKind::Parameterised { ncopies: 9, params } })
        .unwrap();
    r
}

/// `T111_parameterised_box`, `T112_parameterised_tube`,
/// `T113_parameterised_cone` (the latter uses box dimensions too).
#[test]
fn t111_113_parameterised() {
    let r = parameterised(false);
    check_gdml(&r, "T111_parameterised_box.gdml", Some("T111_parameterised_box.gdml"));
    let pl = analysis::flatten(&r, "wl", None).unwrap();
    assert_eq!(pl.iter().filter(|p| p.logical == "bl2").count(), 9);
    // the last copy is 12 mm high at z = 80
    let (lo, hi) = analysis::lv_extent(&r, "bl1", false).unwrap().unwrap();
    assert!((hi.z - 86.0).abs() < 1e-9 && (lo.z + 82.0).abs() < 1e-9, "{lo:?} {hi:?}");

    let r = parameterised(true);
    check_gdml(&r, "T112_parameterised_tube.gdml", Some("T112_parameterised_tube.gdml"));
    let pl = analysis::flatten(&r, "wl", None).unwrap();
    assert_eq!(pl.iter().filter(|p| p.logical == "tl2").count(), 9);
    let (lo, hi) = analysis::lv_extent(&r, "bl1", false).unwrap().unwrap();
    // hz is the full length (Geant4 halves it)
    assert!((hi.z - 81.25).abs() < 1e-9 && (lo.z + 81.25).abs() < 1e-9, "{lo:?} {hi:?}");

    // T113 builds the same registry as T111 (no reference file)
    let r = parameterised(false);
    check_gdml(&r, "T113_parameterised_cone.gdml", Some("T111_parameterised_box.gdml"));
}

/// `T114`–`T116`: reflected placements (scale -1 along x, y or z).
#[test]
fn t114_116_physical_reflection() {
    for (k, scale) in [("x", [-1.0, 1.0, 1.0]), ("y", [1.0, -1.0, 1.0]), ("z", [1.0, 1.0, -1.0])] {
        let mut r = Registry::new();
        world(&mut r, ["100", "100", "100"], "mm");
        for (n, v) in [
            ("bx", "10"),
            ("by", "10"),
            ("bz", "10"),
            ("rmin", "2.0"),
            ("rmax", "10.0"),
            ("rtor", "40.0"),
            ("sphi", "0.05*pi/2.0"),
            ("dphi", "0.9*pi/2.0"),
        ] {
            r.add_constant(n, v).unwrap();
        }
        let tk = SolidKind::Torus { rmin: "rmin".into(), rmax: "rmax".into(), rtor: "rtor".into(), startphi: "sphi".into(), deltaphi: "dphi".into() };
        r.add_solid(Solid::new("ts", tk).with_mesh_resolution(20, 20)).unwrap();
        r.add_solid(Solid::box_("bs", "bx", "by", "bz")).unwrap();
        let t = transform("us", [0.1.into(), 0.2.into(), 0.3.into()], "rad", ["bx/2".into(), "by/2".into(), "bz/2".into()], "mm");
        r.add_solid(Solid::union("us", "bs", "bs", t)).unwrap();
        r.add_logical_volume(LogicalVolume::new("tl", "ts", "G4_Fe")).unwrap();
        r.add_logical_volume(LogicalVolume::new("ul", "us", "G4_Fe")).unwrap();
        r.pv([0.0; 3], [20.0, 20.0, 20.0], "tl", "t_pv1", "wl");
        r.pv_full([0.0; 3], [20.0, 20.0, 20.0], "tl", "t_pv2", "wl", 0, Some(scale));
        r.pv([0.0; 3], [20.0, 10.0, 60.0], "ul", "u_pv1", "wl");
        r.pv_full([0.0; 3], [20.0, 10.0, 60.0], "ul", "u_pv2", "wl", 0, Some(scale));
        let back = check_gdml(&r, &format!("T11x_physical_reflection_{k}.gdml"), None);
        // the reflected copy keeps its scale through GDML
        let lv = &back.logical_volumes["wl"];
        let s = lv.daughters[1].placement().unwrap().scale.as_ref().map(|v| back.eval_vecref(v).unwrap()).unwrap();
        assert_eq!([s.x, s.y, s.z], scale);
        // reflected meshes: same volume, mirrored about the placement point
        let pl = analysis::flatten(&back, "wl", None).unwrap();
        let m = mesh::Mesher::new(&back);
        let t1 = pl.iter().find(|p| p.path.ends_with("t_pv1")).unwrap().mesh(&m).unwrap();
        let t2 = pl.iter().find(|p| p.path.ends_with("t_pv2")).unwrap().mesh(&m).unwrap();
        assert!((t1.volume().abs() - t2.volume().abs()).abs() < 1e-6 * t1.volume().abs());
        let (a, b) = (t1.bounding_box().unwrap(), t2.bounding_box().unwrap());
        let c = Vec3::new(20.0, 20.0, 20.0);
        let mirror = |v: Vec3| Vec3::new(c.x + scale[0] * (v.x - c.x), c.y + scale[1] * (v.y - c.y), c.z + scale[2] * (v.z - c.z));
        let (m0, m1) = (mirror(a.0), mirror(a.1));
        let (lo, hi) = (m0.min(m1), m0.max(m1));
        assert!((lo - b.0).length() < 1e-6 && (hi - b.1).length() < 1e-6, "{k}: {lo:?} {hi:?} vs {b:?}");
    }
}
