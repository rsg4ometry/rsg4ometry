//! Ports of pyg4ometry's `tests/geant4/test_geant4solids.py`: the T0xx
//! solid tests. Each builds the same registry as the Python test, checks
//! the evaluated parameters with units (`evaluateParameterWithUnits`),
//! writes GDML and compares it numerically with pyg4ometry's reference
//! file, and checks the mesh.

#[macro_use]
mod common;
use common::*;
use rsg4ometry::*;
use std::f64::consts::PI;

fn new_reg() -> Registry {
    let mut r = Registry::new();
    std_world(&mut r);
    r
}

fn add(reg: &mut Registry, name: &str, k: SolidKind, lunit: &str, aunit: &str) -> String {
    reg.add_solid(Solid::new(name, k).with_units(lunit, aunit)).unwrap();
    name.to_string()
}

/// `test_PythonGeant_Plane`, `test_PythonGeant_Wedge`: pyg4ometry's
/// internal half-space solids used by its FLUKA converter. rsg4ometry's
/// converter uses exact bodies instead; the equivalent is a large box
/// whose face is the plane, and a tube segment for the wedge.
#[test]
fn t_plane_and_wedge() {
    let mut r = Registry::new();
    r.add_solid(Solid::box_("plane", 2000, 2000, 1000)).unwrap();
    r.add_solid(Solid::tubs("wedge", 0, 1000, 10000, 0, 1.5 * PI)).unwrap();
    assert!(r.solids["plane"].describe(&r).starts_with("Box : name=plane"));
    check_mesh(&r, "wedge");
}

/// `T000_SolidBase`: names can be changed.
#[test]
fn t000_solid_base() {
    let mut s = Solid::box_("oldname", 1, 1, 1);
    assert_eq!(s.name, "oldname");
    s.name = "newname".into();
    assert_eq!(s.name, "newname");
    // as pyg4ometry, no restriction on the characters
    s.name = "newname!".into();
    s.name = "1newname".into();
    assert_eq!(s.name, "1newname");
}

/// `T001_Box`
#[test]
fn t001_box() {
    let mut r = new_reg();
    for (n, v) in [("bx", "10"), ("by", "10"), ("bz", "10")] {
        c(&mut r, n, v);
    }
    r.add_solid(Solid::box_("bs", "bx", "by", "bz")).unwrap();
    for p in ["pX", "pY", "pZ"] {
        assert_param(&r, "bs", p, 10.0);
    }
    r.add_solid(Solid::box_("bs2", "bx", "by", "bz").with_units("cm", "rad")).unwrap();
    for p in ["pX", "pY", "pZ"] {
        assert_param(&r, "bs2", p, 100.0);
    }
    place_in_world(&mut r, "bs", "G4_Au", "bl", "b_pv1");
    check_gdml(&r, "T001_Box.gdml", Some("T001_Box.gdml"));
    assert_eq!(r.solids["bs"].describe(&r), "Box : name=bs x=10.0 y=10.0 z=10.0");

    // mesh info as pyg4ometry's compareMeshInfo
    let i = check_mesh(&r, "bs");
    assert!(i.triangle);
    assert!((i.volume - 1000.0).abs() < 1e-5);
    assert!((i.area - 600.0).abs() < 1e-5);
    assert_eq!(i.number_faces, 12);
    assert_eq!(i.number_vertices, 8);
    assert!((i.min_edge - 10.0).abs() < 1e-5);
    assert!((i.max_edge - 14.142135623730951).abs() < 1e-5);
    assert!((i.min_angle - 45.0).abs() < 1e-5);
    assert!((i.max_angle - 90.0).abs() < 1e-5);

    // extent of the world, with and without its own solid
    let (lo, hi) = analysis::extent(&r, "wl", true).unwrap();
    assert!((lo.x + 50.0).abs() < 1e-9 && (hi.z - 50.0).abs() < 1e-9);
    let (lo, hi) = analysis::extent(&r, "bl", false).unwrap();
    assert!((lo.x + 5.0).abs() < 1e-9 && (hi.x - 5.0).abs() < 1e-9);
}

/// `T002_Tubs`
#[test]
fn t002_tubs() {
    let mut r = new_reg();
    for (n, v) in [
        ("trmin", "2.5"),
        ("trmax", "10.0"),
        ("tz", "50"),
        ("startphi", "0"),
        ("deltaphi", "1.5*pi"),
        ("startphi_deg", "0"),
        ("deltaphi_deg", "270"),
    ] {
        c(&mut r, n, v);
    }
    let k = |sp: &str, dp: &str| kind!(Tubs { rmin: "trmin", rmax: "trmax", z: "tz", startphi: sp, deltaphi: dp });
    r.add_solid(Solid::new("ts", k("startphi", "deltaphi")).with_mesh_resolution(16, 16)).unwrap();
    r.add_solid(Solid::new("ts2", k("startphi_deg", "deltaphi_deg")).with_units("cm", "deg").with_mesh_resolution(16, 16)).unwrap();
    for (s, f) in [("ts", 1.0), ("ts2", 10.0)] {
        assert_param(&r, s, "pRMin", 2.5 * f);
        assert_param(&r, s, "pRMax", 10.0 * f);
        assert_param(&r, s, "pDz", 50.0 * f);
        assert_param(&r, s, "pSPhi", 0.0);
        assert_param(&r, s, "pDPhi", 1.5 * PI);
        assert_param(&r, s, "nslice", 16.0);
        r.solids[s].check_parameters(&r).unwrap();
    }
    place_in_world(&mut r, "ts", "G4_Au", "tl", "t_pv1");
    check_gdml(&r, "T002_Tubs.gdml", Some("T002_Tubs.gdml"));
    let i = check_mesh(&r, "ts");
    let exact = 0.75 * PI * (100.0 - 6.25) * 50.0;
    assert!((i.volume / exact - 1.0).abs() < 0.04, "{}", i.volume);
}

fn cut_tubs(normal: bool) -> Registry {
    let mut r = new_reg();
    for (n, v) in [("trmin", "2.5"), ("trmax", "10.0"), ("tz", "50"), ("startphi", "0"), ("deltaphi", "1.5*pi")] {
        c(&mut r, n, v);
    }
    let (lo, hi) = if normal { (["-1", "-1", "-1"], ["1", "1", "1"]) } else { (["0", "0", "-1"], ["0", "0", "1"]) };
    for (i, n) in ["ctlowx", "ctlowy", "ctlowz"].iter().enumerate() {
        c(&mut r, n, lo[i]);
    }
    for (i, n) in ["cthighx", "cthighy", "cthighz"].iter().enumerate() {
        c(&mut r, n, hi[i]);
    }
    c(&mut r, "startphi_deg", "0");
    c(&mut r, "deltaphi_deg", "270");
    let k = |sp: &str, dp: &str| {
        kind!(CutTubs {
            rmin: "trmin",
            rmax: "trmax",
            z: "tz",
            startphi: sp,
            deltaphi: dp,
            low_x: "ctlowx",
            low_y: "ctlowy",
            low_z: "ctlowz",
            high_x: "cthighx",
            high_y: "cthighy",
            high_z: "cthighz"
        })
    };
    add(&mut r, "ts", k("startphi", "deltaphi"), "mm", "rad");
    add(&mut r, "ts2", k("startphi_deg", "deltaphi_deg"), "cm", "deg");
    let lo: Vec<f64> = lo.iter().map(|s| s.parse().unwrap()).collect();
    let hi: Vec<f64> = hi.iter().map(|s| s.parse().unwrap()).collect();
    for (s, f) in [("ts", 1.0), ("ts2", 10.0)] {
        assert_param(&r, s, "pRMin", 2.5 * f);
        assert_param(&r, s, "pRMax", 10.0 * f);
        assert_param(&r, s, "pDz", 50.0 * f);
        assert_param(&r, s, "pSPhi", 0.0);
        assert_param(&r, s, "pDPhi", 1.5 * PI);
        // the cut normals are directions: no length unit
        assert_param_list(&r, s, "pLowNorm", &lo);
        assert_param_list(&r, s, "pHighNorm", &hi);
    }
    place_in_world(&mut r, "ts", "G4_Au", "ctl", "ct_pv1");
    r
}

/// `T003_CutTubs` (normal and flat ends), `T0031` (numbers), `T0032`
/// (strings), `T0034` (define tree).
#[test]
fn t003_cut_tubs() {
    let r = cut_tubs(true);
    check_gdml(&r, "T003_CutTubs.gdml", Some("T003_CutTubs.gdml"));
    check_mesh(&r, "ts");
    let r = cut_tubs(false);
    check_gdml(&r, "T003_CutTubs_flat_ends.gdml", Some("T003_CutTubs_flat_ends.gdml"));
    let i = check_mesh(&r, "ts");
    // flat ends: a tube segment
    let exact = 0.75 * PI * (100.0 - 6.25) * 50.0;
    assert!((i.volume / exact - 1.0).abs() < 0.04, "{}", i.volume);

    // T0031 numbers / T0032 strings: evaluated values instead of defines
    for (as_str, out) in [(false, "T0031_CutTubs_numbers.gdml"), (true, "T0032_CutTubs_string.gdml")] {
        let mut r = Registry::new();
        for n in ["wx", "wy", "wz"] {
            c(&mut r, n, "100");
        }
        let v = |x: f64| if as_str { Expr::from(format!("{x:?}").as_str()) } else { Expr::from(x) };
        let w = v(100.0);
        r.add_solid(Solid::new("ws", SolidKind::Box { x: w.clone(), y: w.clone(), z: w })).unwrap();
        let k = SolidKind::CutTubs {
            rmin: v(2.5),
            rmax: v(10.0),
            z: v(50.0),
            startphi: v(0.0),
            deltaphi: v(1.5 * 3.1415926),
            low_x: v(-1.0),
            low_y: v(-1.0),
            low_z: v(-1.0),
            high_x: v(1.0),
            high_y: v(1.0),
            high_z: v(1.0),
        };
        r.add_solid(Solid::new("ts", k)).unwrap();
        r.ensure_nist_material("G4_Galactic");
        r.add_logical_volume(LogicalVolume::new("wl", "ws", "G4_Galactic")).unwrap();
        r.set_world("wl");
        place_in_world(&mut r, "ts", "G4_Fe", "ctl", "ct_pv1");
        // pyg4ometry used its own pi = 3.1415926 here; the reference has
        // 1.5*pi with full precision, so compare with a looser tolerance
        let back = check_gdml(&r, out, None);
        if let Some(td) = testdata() {
            let refreg = gdml::read_file(td.join("gdml").join(out)).unwrap();
            let d = compare::registries_numerically(&refreg, &back, 1e-6);
            assert!(d.iter().all(|x| x.contains("deltaphi")), "{d:#?}");
        }
        check_mesh(&r, "ts");
    }

    // T0033 expressions (`100.0*cc`): no reference file
    let mut r = Registry::new();
    c(&mut r, "cc", "1");
    r.add_solid(Solid::box_("ws", "100.0*cc", "100.0*cc", "100.0*cc")).unwrap();
    let k = kind!(CutTubs {
        rmin: "2.5*cc",
        rmax: "10.0*cc",
        z: "50.0*cc",
        startphi: "0.0*cc",
        deltaphi: "4.71238898038469*cc",
        low_x: "-1.0*cc",
        low_y: "-1.0*cc",
        low_z: "-1.0*cc",
        high_x: "1.0*cc",
        high_y: "1.0*cc",
        high_z: "1.0*cc"
    });
    r.add_solid(Solid::new("ts", k)).unwrap();
    r.ensure_nist_material("G4_Galactic");
    r.add_logical_volume(LogicalVolume::new("wl", "ws", "G4_Galactic")).unwrap();
    r.set_world("wl");
    place_in_world(&mut r, "ts", "G4_Fe", "ctl", "ct_pv1");
    check_gdml(&r, "T0033_CutTubs_expression.gdml", None);
    assert_param(&r, "ts", "pDz", 50.0);

    // T0034 define tree: normals as expressions of angle constants
    let mut r = new_reg();
    for (n, v) in [
        ("trmin", "2.5"),
        ("trmax", "10.0"),
        ("tz", "50"),
        ("startphi", "0"),
        ("deltaphi", "1.5*pi"),
        ("ctlowtheta", "30/360*pi"),
        ("ctlowphi", "40/360*pi"),
        ("cthightheta", "50/360*pi"),
        ("cthighphi", "60/360*pi"),
    ] {
        c(&mut r, n, v);
    }
    let k = kind!(CutTubs {
        rmin: "trmin",
        rmax: "trmax",
        z: "tz",
        startphi: "startphi",
        deltaphi: "deltaphi",
        low_x: "(sin(ctlowtheta)) * (cos(ctlowphi))",
        low_y: "(sin(ctlowtheta)) * (sin(ctlowphi))",
        low_z: "-(cos(ctlowtheta))",
        high_x: "(sin(cthightheta)) * (cos(cthighphi))",
        high_y: "(sin(cthightheta)) * (sin(cthighphi))",
        high_z: "cos(cthightheta)"
    });
    r.add_solid(Solid::new("ts", k)).unwrap();
    place_in_world(&mut r, "ts", "G4_Fe", "ctl", "ct_pv1");
    check_gdml(&r, "T0034_CutTubs_DefineTree.gdml", Some("T0034_CutTubs_DefineTree.gdml"));
    let (t, p) = (30.0 / 360.0 * PI, 40.0 / 360.0 * PI);
    assert_param_list(&r, "ts", "pLowNorm", &[t.sin() * p.cos(), t.sin() * p.sin(), -t.cos()]);
    check_mesh(&r, "ts");
}

#[derive(Clone, Copy, PartialEq)]
enum ConsType {
    Normal,
    R1minGtR1max,
    R2minGtR2max,
    DphiGt2pi,
    DphiEq2pi,
    ConeUp,
    InnerCylinder,
}

fn cons(t: ConsType) -> Registry {
    let mut r = new_reg();
    let mut v = vec![("crmin1", "6"), ("crmax1", "20"), ("crmin2", "5"), ("crmax2", "10"), ("cz", "100"), ("cdp", "1.5*pi"), ("cdp_deg", "270")];
    let mut set = |k: &str, x: &'static str| v.iter_mut().find(|p| p.0 == k).unwrap().1 = x;
    match t {
        ConsType::R1minGtR1max => set("crmin1", "21"),
        ConsType::R2minGtR2max => set("crmin2", "11"),
        ConsType::DphiGt2pi => {
            set("cdp", "3*pi");
            set("cdp_deg", "540");
        }
        ConsType::DphiEq2pi => {
            set("cdp", "6.283185307179586");
            set("cdp_deg", "360");
        }
        ConsType::ConeUp => {
            set("crmin1", "5");
            set("crmax1", "10");
            set("crmin2", "6");
            set("crmax2", "20");
        }
        ConsType::InnerCylinder => {
            set("crmin1", "5");
            set("crmin2", "5");
        }
        ConsType::Normal => {}
    }
    for (n, x) in v {
        c(&mut r, n, x);
    }
    let k = |dp: &str| kind!(Cons { rmin1: "crmin1", rmax1: "crmax1", rmin2: "crmin2", rmax2: "crmax2", z: "cz", startphi: 0.0, deltaphi: dp });
    r.add_solid(Solid::new("cs", k("cdp")).with_mesh_resolution(10, 10)).unwrap();
    r.add_solid(Solid::new("cs2", k("cdp_deg")).with_units("cm", "deg").with_mesh_resolution(10, 10)).unwrap();
    place_in_world(&mut r, "cs", "G4_Fe", "cl", "c_pv1");
    r
}

/// `T004_Cons` and its variants; invalid parameters are rejected.
#[test]
fn t004_cons() {
    for t in [ConsType::R1minGtR1max, ConsType::R2minGtR2max, ConsType::DphiGt2pi] {
        let r = cons(t);
        assert!(r.solids["cs"].check_parameters(&r).is_err());
    }
    for (t, f) in [
        (ConsType::DphiEq2pi, "T004_Cons_dphi_eq_2pi.gdml"),
        (ConsType::ConeUp, "T004_Cons_cone_up.gdml"),
        (ConsType::InnerCylinder, "T004_Cons_inner_cylinder.gdml"),
        (ConsType::Normal, "T004_Cons.gdml"),
    ] {
        let r = cons(t);
        for s in ["cs", "cs2"] {
            r.solids[s].check_parameters(&r).unwrap();
        }
        assert_param(&r, "cs2", "pRmin1", 10.0 * r.value_of("crmin1").unwrap());
        assert_param(&r, "cs2", "pDPhi", r.value_of("cdp").unwrap());
        assert_param(&r, "cs", "nslice", 10.0);
        check_gdml(&r, f, Some(f));
        check_mesh(&r, "cs");
    }
}

/// `T005_Para`
#[test]
fn t005_para() {
    let mut r = new_reg();
    for (n, v) in [
        ("px", "10"),
        ("py", "20"),
        ("pz", "30"),
        ("pAlpha", "0.2"),
        ("pTheta", "0.3"),
        ("pPhi", "0.4"),
        ("pAlpha_deg", "0.2/pi*180"),
        ("pTheta_deg", "0.3/pi*180"),
        ("pPhi_deg", "0.4/pi*180"),
    ] {
        c(&mut r, n, v);
    }
    add(&mut r, "ps", kind!(Para { x: "px", y: "py", z: "pz", alpha: "pAlpha", theta: "pTheta", phi: "pPhi" }), "mm", "rad");
    add(&mut r, "ps2", kind!(Para { x: "px", y: "py", z: "pz", alpha: "pAlpha_deg", theta: "pTheta_deg", phi: "pPhi_deg" }), "cm", "deg");
    for (s, f) in [("ps", 1.0), ("ps2", 10.0)] {
        assert_param(&r, s, "pX", 10.0 * f);
        assert_param(&r, s, "pY", 20.0 * f);
        assert_param(&r, s, "pZ", 30.0 * f);
        assert_param(&r, s, "pAlpha", 0.2);
        assert_param(&r, s, "pTheta", 0.3);
        assert_param(&r, s, "pPhi", 0.4);
    }
    place_in_world(&mut r, "ps", "G4_Fe", "pl", "p_pv1");
    check_gdml(&r, "T005_Para.gdml", Some("T005_Para.gdml"));
    let i = check_mesh(&r, "ps");
    assert!((i.volume - 6000.0).abs() < 1e-6, "{}", i.volume);
}

/// `T006_Trd`
#[test]
fn t006_trd() {
    let mut r = new_reg();
    for (n, v) in [("tx1", "20"), ("ty1", "25"), ("tx2", "5"), ("ty2", "7.5"), ("tz", "10.0")] {
        c(&mut r, n, v);
    }
    let k = || kind!(Trd { x1: "tx1", x2: "tx2", y1: "ty1", y2: "ty2", z: "tz" });
    add(&mut r, "ts", k(), "mm", "rad");
    add(&mut r, "ts2", k(), "cm", "rad");
    for (s, f) in [("ts", 1.0), ("ts2", 10.0)] {
        for (p, v) in [("pX1", 20.0), ("pX2", 5.0), ("pY1", 25.0), ("pY2", 7.5), ("pZ", 10.0)] {
            assert_param(&r, s, p, v * f);
        }
    }
    place_in_world(&mut r, "ts", "G4_Fe", "tl", "t_pv1");
    check_gdml(&r, "T006_Trd.gdml", Some("T006_Trd.gdml"));
    let i = check_mesh(&r, "ts");
    // prismatoid volume h/6 (A1 + 4 Am + A2)
    let exact = 10.0 / 6.0 * (20.0 * 25.0 + 4.0 * 12.5 * 16.25 + 5.0 * 7.5);
    assert!((i.volume - exact).abs() < 1e-6, "{} {exact}", i.volume);
}

/// `T007_Trap`
#[test]
fn t007_trap() {
    let mut r = new_reg();
    for (n, v) in [
        ("tx1", "5"),
        ("tx2", "5"),
        ("tx3", "10"),
        ("tx4", "10"),
        ("ty1", "5"),
        ("ty2", "7.5"),
        ("tz", "10.0"),
        ("ttheta", "0.6"),
        ("tphi", "0.0"),
        ("talp1", "0.0"),
        ("talp2", "0.0"),
        ("ttheta_deg", "0.6/pi*180"),
        ("tphi_deg", "0.0"),
        ("talp1_deg", "0.0"),
        ("talp2_deg", "0.0"),
    ] {
        c(&mut r, n, v);
    }
    let k = |th: &str, ph: &str, a1: &str, a2: &str| {
        kind!(Trap { z: "tz", theta: th, phi: ph, y1: "ty1", x1: "tx1", x2: "tx2", alpha1: a1, y2: "ty2", x3: "tx3", x4: "tx4", alpha2: a2 })
    };
    add(&mut r, "ts", k("ttheta", "tphi", "talp1", "talp2"), "mm", "rad");
    add(&mut r, "ts2", k("ttheta_deg", "tphi_deg", "talp1_deg", "talp2_deg"), "cm", "deg");
    for (s, f) in [("ts", 1.0), ("ts2", 10.0)] {
        for (p, v) in [("pDz", 10.0), ("pDy1", 5.0), ("pDx1", 5.0), ("pDx2", 5.0), ("pDy2", 7.5), ("pDx3", 10.0), ("pDx4", 10.0)] {
            assert_param(&r, s, p, v * f);
        }
        assert_param(&r, s, "pTheta", 0.6);
        assert_param(&r, s, "pDPhi", 0.0);
        assert_param(&r, s, "pAlp1", 0.0);
        assert_param(&r, s, "pAlp2", 0.0);
    }
    place_in_world(&mut r, "ts", "G4_Fe", "tl", "t_pv1");
    check_gdml(&r, "T007_Trap.gdml", Some("T007_Trap.gdml"));
    check_mesh(&r, "ts");
}

/// `T008_Sphere`
#[test]
fn t008_sphere() {
    let mut r = new_reg();
    for (n, v) in [
        ("rmin", "8"),
        ("rmax", "10"),
        ("sphi", "0"),
        ("dphi", "1.75*pi"),
        ("stheta", "0"),
        ("dtheta", "0.75*pi"),
        ("sphi_deg", "0"),
        ("dphi_deg", "315"),
        ("stheta_deg", "0"),
        ("dtheta_deg", "135"),
    ] {
        c(&mut r, n, v);
    }
    let k = |sp: &str, dp: &str, st: &str, dt: &str| {
        kind!(Sphere { rmin: "rmin", rmax: "rmax", startphi: sp, deltaphi: dp, starttheta: st, deltatheta: dt })
    };
    r.add_solid(Solid::new("ss", k("sphi", "dphi", "stheta", "dtheta")).with_mesh_resolution(16, 16)).unwrap();
    r.add_solid(
        Solid::new("ss2", k("sphi_deg", "dphi_deg", "stheta_deg", "dtheta_deg")).with_units("cm", "deg").with_mesh_resolution(16, 16),
    )
    .unwrap();
    for (s, f) in [("ss", 1.0), ("ss2", 10.0)] {
        assert_param(&r, s, "pRmin", 8.0 * f);
        assert_param(&r, s, "pRmax", 10.0 * f);
        assert_param(&r, s, "pSPhi", 0.0);
        assert_param(&r, s, "pDPhi", 1.75 * PI);
        assert_param(&r, s, "pSTheta", 0.0);
        assert_param(&r, s, "pDTheta", 0.75 * PI);
        r.solids[s].check_parameters(&r).unwrap();
    }
    place_in_world(&mut r, "ss", "G4_Au", "sl", "s_pv1");
    check_gdml(&r, "T008_Sphere.gdml", Some("T008_Sphere.gdml"));
    let i = check_mesh(&r, "ss");
    let exact = (1000.0 - 512.0) / 3.0 * 1.75 * PI * (1.0 - (0.75 * PI).cos());
    assert!((i.volume / exact - 1.0).abs() < 0.05, "{} {exact}", i.volume);
}

/// `T009_Orb`
#[test]
fn t009_orb() {
    let mut r = new_reg();
    c(&mut r, "rmax", "10");
    r.add_solid(Solid::orb("os", "rmax").with_mesh_resolution(16, 16)).unwrap();
    r.add_solid(Solid::orb("os2", "rmax").with_units("cm", "rad").with_mesh_resolution(16, 16)).unwrap();
    assert_param(&r, "os", "pRMax", 10.0);
    assert_param(&r, "os2", "pRMax", 100.0);
    place_in_world(&mut r, "os", "G4_Fe", "ol", "o_pv1");
    check_gdml(&r, "T009_Orb.gdml", Some("T009_Orb.gdml"));
    let i = check_mesh(&r, "os");
    assert!((i.volume / (4.0 / 3.0 * PI * 1000.0) - 1.0).abs() < 0.05, "{}", i.volume);
}

/// `T010_Torus`
#[test]
fn t010_torus() {
    let mut r = new_reg();
    for (n, v) in [
        ("rmin", "8.0"),
        ("rmax", "10.0"),
        ("rtor", "40.0"),
        ("sphi", "0"),
        ("sphi2s", "0.3*pi"),
        ("dphi", "1.5*pi"),
        ("sphi_deg", "0"),
        ("sphi2s_deg", "54"),
        ("dphi_deg", "270"),
    ] {
        c(&mut r, n, v);
    }
    let k = |sp: &str, dp: &str| kind!(Torus { rmin: "rmin", rmax: "rmax", rtor: "rtor", startphi: sp, deltaphi: dp });
    r.add_solid(Solid::new("ts1", k("sphi", "dphi")).with_mesh_resolution(16, 16)).unwrap();
    r.add_solid(Solid::new("ts2", k("sphi2s", "dphi")).with_mesh_resolution(16, 16)).unwrap();
    r.add_solid(Solid::new("ts3", k("sphi_deg", "dphi_deg")).with_units("cm", "deg").with_mesh_resolution(16, 16)).unwrap();
    for (s, f, sp) in [("ts1", 1.0, 0.0), ("ts2", 1.0, 0.3 * PI), ("ts3", 10.0, 0.0)] {
        assert_param(&r, s, "pRmin", 8.0 * f);
        assert_param(&r, s, "pRmax", 10.0 * f);
        assert_param(&r, s, "pRtor", 40.0 * f);
        assert_param(&r, s, "pSPhi", sp);
        assert_param(&r, s, "pDPhi", 1.5 * PI);
        assert_param(&r, s, "nslice", 16.0);
        assert_param(&r, s, "nstack", 16.0);
    }
    place_in_world(&mut r, "ts1", "G4_Fe", "tl1", "t1_pv1");
    r.add_logical_volume(LogicalVolume::new("tl2", "ts2", "G4_Fe")).unwrap();
    let p = Placement { position: Some(VecRef::Inline { name: Some("t2_pv1_pos".into()), v: Vector::new(0, 0, "rmax*2+5", "mm") }), ..Default::default() };
    r.add_daughter("wl", PhysicalVolume::new("t2_pv1", "tl2", p)).unwrap();
    check_gdml(&r, "T010_Torus.gdml", Some("T010_Torus.gdml"));
    check_mesh(&r, "ts1");
    check_mesh(&r, "ts2");
}

/// `T011_Polycone`
#[test]
fn t011_polycone() {
    let mut r = new_reg();
    for (n, v) in [
        ("sphi", "0"),
        ("dphi", "1.5*pi"),
        ("prmin1", "1"),
        ("prmax1", "9"),
        ("z1", "-10"),
        ("prmin2", "5"),
        ("prmax2", "9"),
        ("z2", "0"),
        ("prmin3", "3"),
        ("prmax3", "5"),
        ("z3", "10"),
        ("sphi_deg", "0"),
        ("dphi_deg", "270"),
    ] {
        c(&mut r, n, v);
    }
    let planes = || (1..=3).map(|i| ZPlane::new(format!("prmin{i}").as_str(), format!("prmax{i}").as_str(), format!("z{i}").as_str())).collect();
    r.add_solid(Solid::polycone("ps", "sphi", "dphi", planes()).with_mesh_resolution(16, 16)).unwrap();
    r.add_solid(Solid::polycone("ps2", "sphi_deg", "dphi_deg", planes()).with_units("cm", "deg").with_mesh_resolution(16, 16)).unwrap();
    for (s, f) in [("ps", 1.0), ("ps2", 10.0)] {
        assert_param(&r, s, "pSPhi", 0.0);
        assert_param(&r, s, "pDPhi", 1.5 * PI);
        assert_param_list(&r, s, "pZpl", &[-10.0 * f, 0.0, 10.0 * f]);
        assert_param_list(&r, s, "pRMin", &[f, 5.0 * f, 3.0 * f]);
        assert_param_list(&r, s, "pRMax", &[9.0 * f, 9.0 * f, 5.0 * f]);
    }
    place_in_world(&mut r, "ps", "G4_Fe", "pl", "p_pv1");
    check_gdml(&r, "T011_Polycone.gdml", Some("T011_Polycone.gdml"));
    check_mesh(&r, "ps");
}

fn generic_polycone(two_planes: bool) -> Registry {
    let mut r = new_reg();
    let pts = [("5", "-10"), ("7.5", "-10"), ("10", "0"), ("20", "-5"), ("7.5", "10"), ("5", "10"), ("2", "5")];
    c(&mut r, "sphi", "1");
    c(&mut r, "dphi", "4");
    for (i, (pr, pz)) in pts.iter().enumerate() {
        c(&mut r, &format!("pr{}", i + 1), pr);
        c(&mut r, &format!("z{}", i + 1), pz);
    }
    c(&mut r, "sphi_deg", "1/pi*180");
    c(&mut r, "dphi_deg", "4/pi*180");
    let n = if two_planes { 2 } else { 7 };
    let rz = || (1..=n).map(|i| RZPoint { r: format!("pr{i}").as_str().into(), z: format!("z{i}").as_str().into() }).collect::<Vec<_>>();
    r.add_solid(Solid::new("ps", SolidKind::GenericPolycone { startphi: "sphi".into(), deltaphi: "dphi".into(), rz: rz() })).unwrap();
    r.add_solid(
        Solid::new("ps2", SolidKind::GenericPolycone { startphi: "sphi_deg".into(), deltaphi: "dphi_deg".into(), rz: rz() }).with_units("cm", "deg"),
    )
    .unwrap();
    place_in_world(&mut r, "ps", "G4_Fe", "pl", "p_pv1");
    r
}

/// `T012_GenericPolycone`; two points only is rejected.
#[test]
fn t012_generic_polycone() {
    let r = generic_polycone(false);
    for (s, f) in [("ps", 1.0), ("ps2", 10.0)] {
        assert_param(&r, s, "pSPhi", 1.0);
        assert_param(&r, s, "pDPhi", 4.0);
        assert_param_list(&r, s, "pR", &[5.0, 7.5, 10.0, 20.0, 7.5, 5.0, 2.0].map(|x| x * f));
        assert_param_list(&r, s, "pZ", &[-10.0, -10.0, 0.0, -5.0, 10.0, 10.0, 5.0].map(|x| x * f));
        r.solids[s].check_parameters(&r).unwrap();
    }
    check_gdml(&r, "T012_GenericPolycone.gdml", Some("T012_GenericPolycone.gdml"));
    check_mesh(&r, "ps");
    let r = generic_polycone(true);
    assert!(r.solids["ps"].check_parameters(&r).is_err());
}

fn consts(r: &mut Registry, v: &[(&str, &str)]) {
    for (n, x) in v {
        c(r, n, x);
    }
}

/// `T013_Polyhedra`
#[test]
fn t013_polyhedra() {
    let mut r = new_reg();
    consts(
        &mut r,
        &[
            ("sphi", "1"),
            ("dphi", "4"),
            ("pnsid", "4"),
            ("prmin1", "1"),
            ("prmax1", "9"),
            ("z1", "-10"),
            ("prmin2", "3"),
            ("prmax2", "5"),
            ("z2", "12"),
            ("sphi_deg", "1/pi*180"),
            ("dphi_deg", "4/pi*180"),
        ],
    );
    let planes = || vec![ZPlane::new("prmin1", "prmax1", "z1"), ZPlane::new("prmin2", "prmax2", "z2")];
    r.add_solid(Solid::polyhedra("ps", "sphi", "dphi", "pnsid", planes())).unwrap();
    r.add_solid(Solid::polyhedra("ps2", "sphi_deg", "dphi_deg", "pnsid", planes()).with_units("cm", "deg")).unwrap();
    for (s, f) in [("ps", 1.0), ("ps2", 10.0)] {
        assert_param(&r, s, "pSPhi", 1.0);
        assert_param(&r, s, "pDPhi", 4.0);
        assert_param(&r, s, "numSide", 4.0);
        assert_param(&r, s, "numZPlanes", 2.0);
        assert_param_list(&r, s, "zPlane", &[-10.0 * f, 12.0 * f]);
        assert_param_list(&r, s, "rInner", &[f, 3.0 * f]);
        assert_param_list(&r, s, "rOuter", &[9.0 * f, 5.0 * f]);
    }
    place_in_world(&mut r, "ps", "G4_Fe", "pl", "p_pv1");
    check_gdml(&r, "T013_Polyhedra.gdml", Some("T013_Polyhedra.gdml"));
    check_mesh(&r, "ps");
}

fn generic_polyhedra(two_planes: bool) -> Registry {
    let mut r = new_reg();
    consts(
        &mut r,
        &[
            ("pi", "3.1415926"),
            ("sphi", "1"),
            ("dphi", "4"),
            ("pnsid", "4"),
            ("pr1", "1"),
            ("pz1", "-10"),
            ("pr2", "2"),
            ("pz2", "0"),
            ("pr3", "1"),
            ("pz3", "10"),
            ("sphi_deg", "1/pi*180"),
            ("dphi_deg", "4/pi*180"),
        ],
    );
    let n = if two_planes { 2 } else { 3 };
    let rz = || (1..=n).map(|i| RZPoint { r: format!("pr{i}").as_str().into(), z: format!("pz{i}").as_str().into() }).collect::<Vec<_>>();
    let k = |sp: &str, dp: &str| SolidKind::GenericPolyhedra { startphi: sp.into(), deltaphi: dp.into(), numsides: "pnsid".into(), rz: rz() };
    add(&mut r, "ps", k("sphi", "dphi"), "mm", "rad");
    add(&mut r, "ps2", k("sphi_deg", "dphi_deg"), "cm", "deg");
    place_in_world(&mut r, "ps", "G4_Fe", "pl", "p_pv1");
    r
}

/// `T014_GenericPolyhedra`; two points only is rejected.
#[test]
fn t014_generic_polyhedra() {
    let r = generic_polyhedra(false);
    for (s, f) in [("ps", 1.0), ("ps2", 10.0)] {
        // degree constants use the registry's pi = 3.1415926
        assert!((r.solids[s].parameter_f64(&r, "pSPhi").unwrap() - 1.0).abs() < 1e-6);
        assert!((r.solids[s].parameter_f64(&r, "pDPhi").unwrap() - 4.0).abs() < 1e-6);
        assert_param(&r, s, "numSide", 4.0);
        assert_param_list(&r, s, "pZ", &[-10.0 * f, 0.0, 10.0 * f]);
        assert_param_list(&r, s, "pR", &[f, 2.0 * f, f]);
    }
    check_gdml(&r, "T014_GenericPolyhedra.gdml", Some("T014_GenericPolyhedra.gdml"));
    check_mesh(&r, "ps");
    let r = generic_polyhedra(true);
    assert_param_list(&r, "ps", "pZ", &[-10.0, 0.0]);
    assert!(r.solids["ps"].check_parameters(&r).is_err());
}

/// `T015_EllipticalTube`
#[test]
fn t015_elliptical_tube() {
    let mut r = new_reg();
    consts(&mut r, &[("ex", "10"), ("ey", "25"), ("ez", "20")]);
    let k = || kind!(EllipticalTube { dx: "ex", dy: "ey", dz: "ez" });
    r.add_solid(Solid::new("es", k()).with_mesh_resolution(30, 16)).unwrap();
    r.add_solid(Solid::new("es2", k()).with_units("cm", "rad").with_mesh_resolution(30, 16)).unwrap();
    for (s, f) in [("es", 1.0), ("es2", 10.0)] {
        assert_param(&r, s, "pDx", 10.0 * f);
        assert_param(&r, s, "pDy", 25.0 * f);
        assert_param(&r, s, "pDz", 20.0 * f);
    }
    place_in_world(&mut r, "es", "G4_Fe", "el", "e_pv1");
    check_gdml(&r, "T015_EllipticalTube.gdml", Some("T015_EllipticalTube.gdml"));
    let i = check_mesh(&r, "es");
    let exact = PI * 10.0 * 25.0 * 40.0;
    assert!((i.volume / exact - 1.0).abs() < 0.01, "{}", i.volume);
}

/// `T016_Ellipsoid`
#[test]
fn t016_ellipsoid() {
    let mut r = new_reg();
    consts(&mut r, &[("eax", "10"), ("eby", "15"), ("ecz", "20"), ("ebc", "-15"), ("etc", "15")]);
    let k = || kind!(Ellipsoid { ax: "eax", by: "eby", cz: "ecz", zcut1: "ebc", zcut2: "etc" });
    r.add_solid(Solid::new("es", k()).with_mesh_resolution(25, 25)).unwrap();
    r.add_solid(Solid::new("es2", k()).with_units("cm", "rad").with_mesh_resolution(25, 25)).unwrap();
    for (s, f) in [("es", 1.0), ("es2", 10.0)] {
        assert_param(&r, s, "pxSemiAxis", 10.0 * f);
        assert_param(&r, s, "pySemiAxis", 15.0 * f);
        assert_param(&r, s, "pzSemiAxis", 20.0 * f);
        assert_param(&r, s, "pzBottomCut", -15.0 * f);
        assert_param(&r, s, "pzTopCut", 15.0 * f);
    }
    place_in_world(&mut r, "es", "G4_Fe", "el", "e_pv1");
    check_gdml(&r, "T016_Ellipsoid.gdml", Some("T016_Ellipsoid.gdml"));
    let i = check_mesh(&r, "es");
    // pi a b (z - z^3 / 3c^2) between the cuts
    let f = |z: f64| z - z * z * z / (3.0 * 400.0);
    let exact = PI * 150.0 * (f(15.0) - f(-15.0));
    assert!((i.volume / exact - 1.0).abs() < 0.03, "{} {exact}", i.volume);
}

fn elliptical_cone(zcut: &str) -> Registry {
    let mut r = new_reg();
    consts(&mut r, &[("eax", "0.5"), ("eby", "1"), ("ecz", "40"), ("ebc", zcut)]);
    r.add_solid(Solid::box_("boxxx", 500, 500, 500)).unwrap();
    let k = || kind!(EllipticalCone { dx: "eax", dy: "eby", zmax: "ecz", zcut: "ebc" });
    r.add_solid(Solid::new("es", k()).with_mesh_resolution(16, 16)).unwrap();
    r.add_solid(Solid::new("es2", k()).with_units("cm", "rad").with_mesh_resolution(16, 16)).unwrap();
    r.add_solid(Solid::union("myunion", "boxxx", "es", Placement::new())).unwrap();
    place_in_world(&mut r, "es", "G4_Fe", "el", "e_pv1");
    r
}

/// `T017_EllipticalCone` (and with the z cut out of range).
#[test]
fn t017_elliptical_cone() {
    for (zcut, f) in [("20", "T017_EllipticalCone.gdml"), ("30", "T017_EllipticalCone_zcut_outofrange.gdml")] {
        let r = elliptical_cone(zcut);
        let z: f64 = zcut.parse().unwrap();
        for (s, u) in [("es", 1.0), ("es2", 10.0)] {
            assert_param(&r, s, "pxSemiAxis", 0.5 * u);
            assert_param(&r, s, "pySemiAxis", u);
            assert_param(&r, s, "zMax", 40.0 * u);
            assert_param(&r, s, "pzTopCut", z * u);
        }
        check_gdml(&r, f, Some(f));
        let i = check_mesh(&r, "es");
        // the section at height z is an ellipse of semi-axes dx (h - z), dy (h - z)
        let g = |z: f64| -(40.0 - z).powi(3) / 3.0;
        let exact = PI * 0.5 * (g(z) - g(-z));
        assert!((i.volume / exact - 1.0).abs() < 0.03, "{} {exact}", i.volume);
        check_mesh(&r, "myunion");
    }
}

/// `T018_Paraboloid`
#[test]
fn t018_paraboloid() {
    let mut r = new_reg();
    consts(&mut r, &[("prlo", "2"), ("prhi", "15"), ("pz", "50")]);
    let k = || kind!(Paraboloid { rlo: "prlo", rhi: "prhi", dz: "pz" });
    r.add_solid(Solid::new("ps", k()).with_mesh_resolution(16, 16)).unwrap();
    r.add_solid(Solid::new("ps2", k()).with_units("cm", "rad").with_mesh_resolution(16, 16)).unwrap();
    for (s, f) in [("ps", 1.0), ("ps2", 10.0)] {
        assert_param(&r, s, "pDz", 50.0 * f);
        assert_param(&r, s, "pR1", 2.0 * f);
        assert_param(&r, s, "pR2", 15.0 * f);
    }
    place_in_world(&mut r, "ps", "G4_Fe", "pl", "p_pv1");
    check_gdml(&r, "T018_Paraboloid.gdml", Some("T018_Paraboloid.gdml"));
    let i = check_mesh(&r, "ps");
    // r^2 linear in z: volume = pi (r1^2 + r2^2) / 2 * 2dz
    let exact = PI * (4.0 + 225.0) / 2.0 * 100.0;
    assert!((i.volume / exact - 1.0).abs() < 0.04, "{} {exact}", i.volume);
}

fn hype(rmin: &str, rmax: &str) -> Registry {
    let mut r = new_reg();
    consts(
        &mut r,
        &[
            ("pi", "3.1415926"),
            ("hrmin", rmin),
            ("hrmax", rmax),
            ("hz", "50.0"),
            ("hinst", "0.7"),
            ("houtst", "0.7"),
            ("hinst_deg", "0.7/pi*180"),
            ("houtst_deg", "0.7/pi*180"),
        ],
    );
    let k = || kind!(Hype { rmin: "hrmin", rmax: "hrmax", inst: "hinst", outst: "houtst", z: "hz" });
    r.add_solid(Solid::new("hs", k()).with_mesh_resolution(16, 16)).unwrap();
    r.add_solid(Solid::new("hs2", k()).with_units("cm", "rad").with_mesh_resolution(16, 16)).unwrap();
    place_in_world(&mut r, "hs", "G4_Fe", "hl", "h_pv1");
    r
}

/// `T019_Hyperboloid` (normal, rmin = 0; rmin > rmax rejected).
#[test]
fn t019_hyperboloid() {
    for (rmin, f) in [("20", "T019_Hyperboloid.gdml"), ("0", "T019_Hyperboloid_rmin_eq_zero.gdml")] {
        let r = hype(rmin, "30.0");
        let rm: f64 = rmin.parse().unwrap();
        for (s, u) in [("hs", 1.0), ("hs2", 10.0)] {
            assert_param(&r, s, "innerRadius", rm * u);
            assert_param(&r, s, "outerRadius", 30.0 * u);
            assert_param(&r, s, "innerStereo", 0.7);
            assert_param(&r, s, "outerStereo", 0.7);
            assert_param(&r, s, "lenZ", 50.0 * u);
        }
        check_gdml(&r, f, Some(f));
        check_mesh(&r, "hs");
    }
    let r = hype("2", "1");
    assert!(r.solids["hs"].check_parameters(&r).is_err());
}

/// `T020_Tet`
#[test]
fn t020_tet() {
    let mut r = new_reg();
    let v = [("10", "10", "0"), ("-10", "10", "0"), ("-10", "-10", "0"), ("0", "0", "10")];
    for (i, p) in v.iter().enumerate() {
        r.add_position(&format!("v{}", i + 1), p.0, p.1, p.2, "mm").unwrap();
    }
    // pyg4ometry writes a copy of the vertices per solid
    for s in ["ts", "ts2"] {
        for (i, p) in v.iter().enumerate() {
            r.add_position(&format!("{s}_v{}", i + 1), p.0, p.1, p.2, "").unwrap();
        }
        let vs = std::array::from_fn(|i| format!("{s}_v{}", i + 1));
        let lunit = if s == "ts" { "mm" } else { "cm" };
        r.add_solid(Solid::new(s, SolidKind::Tet { vertices: vs }).with_units(lunit, "rad")).unwrap();
    }
    for (s, f) in [("ts", 1.0), ("ts2", 10.0)] {
        assert_param_list(&r, s, "anchor", &[10.0 * f, 10.0 * f, 0.0]);
        assert_param_list(&r, s, "p2", &[-10.0 * f, 10.0 * f, 0.0]);
        assert_param_list(&r, s, "p3", &[-10.0 * f, -10.0 * f, 0.0]);
        assert_param_list(&r, s, "p4", &[0.0, 0.0, 10.0 * f]);
    }
    place_in_world(&mut r, "ts", "G4_Fe", "tl", "t_pv1");
    check_gdml(&r, "T020_Tet.gdml", Some("T020_Tet.gdml"));
    let i = check_mesh(&r, "ts");
    // base triangle area 200, height 10
    assert!((i.volume - 2000.0 / 3.0).abs() < 1e-9, "{}", i.volume);
}

/// `T021_ExtrudedSolid`
#[test]
fn t021_extruded_solid() {
    let mut r = Registry::new();
    consts(&mut r, &[("wx", "150"), ("wy", "150"), ("wz", "150")]);
    r.add_solid(Solid::box_("ws", "wx", "wy", "wz")).unwrap();
    r.ensure_nist_material("G4_Galactic");
    r.add_logical_volume(LogicalVolume::new("wl", "ws", "G4_Galactic")).unwrap();
    r.set_world("wl");
    let poly = [(-20, -20), (-20, 20), (20, 20), (20, 10), (-10, 10), (-10, -10), (20, -10), (20, -20)];
    for (i, (x, y)) in poly.iter().enumerate() {
        c(&mut r, &format!("p{}x", i + 1), &x.to_string());
        c(&mut r, &format!("p{}y", i + 1), &y.to_string());
    }
    let sl = [(-20, 5, 5, 1), (0, -5, -5, 1), (20, 0, 0, 2)];
    for (i, s) in sl.iter().enumerate() {
        let k = i + 1;
        c(&mut r, &format!("z{k}"), &s.0.to_string());
        c(&mut r, &format!("x{k}"), &s.1.to_string());
        c(&mut r, &format!("y{k}"), &s.2.to_string());
        c(&mut r, &format!("s{k}"), &s.3.to_string());
    }
    let k = || SolidKind::ExtrudedSolid {
        polygon: (1..=8).map(|i| [format!("p{i}x").as_str().into(), format!("p{i}y").as_str().into()]).collect(),
        sections: (1..=3)
            .map(|i| XtruSection {
                z_order: i - 1,
                z: format!("z{i}").as_str().into(),
                x_offset: format!("x{i}").as_str().into(),
                y_offset: format!("y{i}").as_str().into(),
                scale: format!("s{i}").as_str().into(),
            })
            .collect(),
    };
    add(&mut r, "xs", k(), "mm", "rad");
    add(&mut r, "xs2", k(), "cm", "rad");
    for (s, f) in [("xs", 1.0), ("xs2", 10.0)] {
        let p: Vec<f64> = poly.iter().flat_map(|(x, y)| [*x as f64 * f, *y as f64 * f]).collect();
        assert_param_list(&r, s, "pPolygon", &p);
        let z: Vec<f64> = sl.iter().flat_map(|s| [s.0 as f64 * f, s.1 as f64 * f, s.2 as f64 * f, s.3 as f64]).collect();
        assert_param_list(&r, s, "pZslices", &z);
    }
    place_in_world(&mut r, "xs", "G4_Fe", "xl", "x_pv1");
    check_gdml(&r, "T021_ExtrudedSolid.gdml", Some("T021_ExtrudedSolid.gdml"));
    let i = check_mesh(&r, "xs");
    // polygon area 40*40 - 30*20 = 1000; scale 1 for z in -20..0, 1..2
    // linearly for z in 0..20 (area factor integral 20 * 7/3)
    assert!((i.volume - 1000.0 * 20.0 - 1000.0 * 20.0 * 7.0 / 3.0).abs() < 1e-6, "{}", i.volume);
}

/// `T022_TwistedBox`
#[test]
fn t022_twisted_box() {
    let mut r = new_reg();
    consts(&mut r, &[("bx", "10"), ("by", "20"), ("bz", "30"), ("bt", "1.0"), ("bt_deg", "1.0/pi*180")]);
    add(&mut r, "ts", kind!(TwistedBox { twist: "bt", x: "bx", y: "by", z: "bz" }), "mm", "rad");
    add(&mut r, "ts2", kind!(TwistedBox { twist: "bt_deg", x: "bx", y: "by", z: "bz" }), "cm", "deg");
    for (s, f) in [("ts", 1.0), ("ts2", 10.0)] {
        assert_param(&r, s, "twistedAngle", 1.0);
        assert_param(&r, s, "pDx", 10.0 * f);
        assert_param(&r, s, "pDy", 20.0 * f);
        assert_param(&r, s, "pDz", 30.0 * f);
        r.solids[s].check_parameters(&r).unwrap();
    }
    place_in_world(&mut r, "ts", "G4_Fe", "tl", "t_pv1");
    check_gdml(&r, "T022_TwistedBox.gdml", Some("T022_TwistedBox.gdml"));
    let i = check_mesh(&r, "ts");
    assert!((i.volume / 6000.0 - 1.0).abs() < 0.02, "{}", i.volume);
}

/// `T023_TwistedTrap`
#[test]
fn t023_twisted_trap() {
    let mut r = new_reg();
    consts(
        &mut r,
        &[
            ("tptwist", "1.0"),
            ("tx1", "5"),
            ("tx2", "5"),
            ("tx3", "10"),
            ("tx4", "10"),
            ("ty1", "5"),
            ("ty2", "7.5"),
            ("tz", "10.0"),
            ("ttheta", "0.6"),
            ("tphi", "0.0"),
            ("talp", "0.0"),
            ("tptwist_deg", "1.0/pi*180"),
            ("ttheta_deg", "0.6/pi*180"),
            ("tphi_deg", "0.0/pi*180"),
            ("talp_deg", "0.0/pi*180"),
        ],
    );
    let k = |tw: &str, th: &str, ph: &str, al: &str| {
        kind!(TwistedTrap { twist: tw, z: "tz", theta: th, phi: ph, y1: "ty1", x1: "tx1", x2: "tx2", y2: "ty2", x3: "tx3", x4: "tx4", alpha: al })
    };
    add(&mut r, "ts", k("tptwist", "ttheta", "tphi", "talp"), "mm", "rad");
    add(&mut r, "ts2", k("tptwist_deg", "ttheta_deg", "tphi_deg", "talp_deg"), "cm", "deg");
    for (s, f) in [("ts", 1.0), ("ts2", 10.0)] {
        assert_param(&r, s, "twistedAngle", 1.0);
        assert_param(&r, s, "pTheta", 0.6);
        assert_param(&r, s, "pDPhi", 0.0);
        assert_param(&r, s, "pAlp", 0.0);
        for (p, v) in [("pDz", 10.0), ("pDy1", 5.0), ("pDx1", 5.0), ("pDx2", 5.0), ("pDy2", 7.5), ("pDx3", 10.0), ("pDx4", 10.0)] {
            assert_param(&r, s, p, v * f);
        }
    }
    place_in_world(&mut r, "ts", "G4_Fe", "tl", "t_pv1");
    check_gdml(&r, "T023_TwistedTrap.gdml", Some("T023_TwistedTrap.gdml"));
    check_mesh(&r, "ts");
}

/// `T024_TwistedTrd`: pyg4ometry's constructor takes half lengths.
#[test]
fn t024_twisted_trd() {
    let mut r = new_reg();
    consts(&mut r, &[("tptwist", "1.0"), ("tx1", "20"), ("ty1", "25"), ("tx2", "5"), ("ty2", "7.5"), ("tz", "10.0"), ("tptwist_deg", "1.0/pi*180")]);
    let k = |tw: &str| kind!(TwistedTrd { twist: tw, x1: "2*tx1", x2: "2*tx2", y1: "2*ty1", y2: "2*ty2", z: "2*tz" });
    add(&mut r, "ts", k("tptwist"), "mm", "rad");
    add(&mut r, "ts2", k("tptwist_deg"), "cm", "deg");
    for (s, f) in [("ts", 1.0), ("ts2", 10.0)] {
        assert_param(&r, s, "twistedAngle", 1.0);
        for (p, v) in [("pDx1", 20.0), ("pDx2", 5.0), ("pDy1", 25.0), ("pDy2", 7.5), ("pDz", 10.0)] {
            assert_param(&r, s, p, v * f);
        }
    }
    place_in_world(&mut r, "ts", "G4_Fe", "tl", "t_pv1");
    check_gdml(&r, "T024_TwistedTrd.gdml", Some("T024_TwistedTrd.gdml"));
    check_mesh(&r, "ts");
}

/// `T025_TwistedTubs`
#[test]
fn t025_twisted_tubs() {
    let mut r = new_reg();
    consts(
        &mut r,
        &[("tptwist", "1.0"), ("trmin", "2.5"), ("trmax", "10.0"), ("tz", "50"), ("phi", "1.5*pi"), ("tptwist_deg", "1.0/pi*180"), ("tphi_deg", "1.5*180")],
    );
    let k = |ph: &str, tw: &str| kind!(TwistedTubs { endinnerrad: "trmin", endouterrad: "trmax", zlen: "tz", phi: ph, twist: tw });
    add(&mut r, "ts", k("phi", "tptwist"), "mm", "rad");
    add(&mut r, "ts2", k("tphi_deg", "tptwist_deg"), "cm", "deg");
    for (s, f) in [("ts", 1.0), ("ts2", 10.0)] {
        assert_param(&r, s, "endinnerrad", 2.5 * f);
        assert_param(&r, s, "endouterrad", 10.0 * f);
        assert_param(&r, s, "zlen", 50.0 * f);
        assert_param(&r, s, "phi", 1.5 * PI);
        assert_param(&r, s, "twistedangle", 1.0);
    }
    place_in_world(&mut r, "ts", "G4_Fe", "tl", "t_pv1");
    check_gdml(&r, "T025_TwistedTubs.gdml", Some("T025_TwistedTubs.gdml"));
    check_mesh(&r, "ts");
}

/// `T026_GenericTrap`
#[test]
fn t026_generic_trap() {
    let mut r = new_reg();
    let v = [(10, 10), (20, 30), (30, 30), (40, 10), (20, 20), (20, 40), (40, 40), (40, 20)];
    for (i, (x, y)) in v.iter().enumerate() {
        c(&mut r, &format!("v{}x", i + 1), &x.to_string());
        c(&mut r, &format!("v{}y", i + 1), &y.to_string());
    }
    c(&mut r, "z", "30");
    let k = || {
        kind!(GenericTrap {
            v1x: "v1x",
            v1y: "v1y",
            v2x: "v2x",
            v2y: "v2y",
            v3x: "v3x",
            v3y: "v3y",
            v4x: "v4x",
            v4y: "v4y",
            v5x: "v5x",
            v5y: "v5y",
            v6x: "v6x",
            v6y: "v6y",
            v7x: "v7x",
            v7y: "v7y",
            v8x: "v8x",
            v8y: "v8y",
            dz: "z"
        })
    };
    add(&mut r, "ts", k(), "mm", "rad");
    add(&mut r, "ts2", k(), "cm", "rad");
    for (s, f) in [("ts", 1.0), ("ts2", 10.0)] {
        for (i, (x, y)) in v.iter().enumerate() {
            assert_param(&r, s, &format!("v{}x", i + 1), *x as f64 * f);
            assert_param(&r, s, &format!("v{}y", i + 1), *y as f64 * f);
        }
        assert_param(&r, s, "dz", 30.0 * f);
    }
    place_in_world(&mut r, "ts", "G4_Fe", "tl", "t_pv1");
    check_gdml(&r, "T026_GenericTrap.gdml", Some("T026_GenericTrap.gdml"));
    check_mesh(&r, "ts");
}

fn e(x: impl Into<Expr>) -> Expr {
    x.into()
}

fn boxes_reg() -> Registry {
    let mut r = new_reg();
    consts(&mut r, &[("bx", "10"), ("by", "10"), ("bz", "10")]);
    r.add_solid(Solid::box_("bs", "bx", "by", "bz")).unwrap();
    r
}

fn rot_deg() -> [Expr; 3] {
    [e(0.1 / PI * 180.0), e(0.2 / PI * 180.0), e(0.3 / PI * 180.0)]
}

fn rot_rad() -> [Expr; 3] {
    [e(0.1), e(0.2), e(0.3)]
}

fn assert_tra2(r: &Registry, s: &str, rot: [f64; 3], pos: [f64; 3]) {
    let p = r.solids[s].parameter(r, "tra2").unwrap();
    let ParamValue::List(l) = p else { panic!() };
    for (a, b) in l[0].to_vec().iter().zip(rot) {
        assert!((a - b).abs() < 1e-12, "{s} rotation {:?}", l[0]);
    }
    for (a, b) in l[1].to_vec().iter().zip(pos) {
        assert!((a - b).abs() < 1e-9, "{s} position {:?}", l[1]);
    }
}

/// `T028_Union` (overlapping and disjoint).
#[test]
fn t028_union() {
    for disjoint in [false, true] {
        let mut r = boxes_reg();
        let half = || [e("bx/2"), e("by/2"), e("bz/2")];
        let twice = || [e("bx*2"), e("by*2"), e("bz*2")];
        let pos = if disjoint { twice() } else { half() };
        r.add_solid(Solid::union("us", "bs", "bs", transform("us", rot_rad(), "rad", pos.clone(), "mm"))).unwrap();
        r.add_solid(Solid::union("us2", "bs", "bs", transform("us2", rot_deg(), "deg", pos, "cm"))).unwrap();
        let d = if disjoint { 20.0 } else { 5.0 };
        assert_tra2(&r, "us", [0.1, 0.2, 0.3], [d; 3]);
        assert_tra2(&r, "us2", [0.1, 0.2, 0.3], [10.0 * d; 3]);
        place_in_world(&mut r, "us", "G4_Fe", "ul", "u_pv1");
        if !disjoint {
            check_gdml(&r, "T028_Union.gdml", Some("T028_Union.gdml"));
        } else {
            check_gdml(&r, "T028_Union_disjoint.gdml", None);
        }
        let i = check_mesh(&r, "us");
        if disjoint {
            assert!((i.volume - 2000.0).abs() < 1e-6, "{}", i.volume);
        } else {
            assert!(i.volume > 1000.0 && i.volume < 2000.0, "{}", i.volume);
        }
    }
}

/// `T029_Subtraction` (and the null-mesh case: a box minus a larger one).
#[test]
fn t029_subtraction() {
    let mut r = boxes_reg();
    r.add_solid(Solid::box_("bs1", "2*bx", "2*by", "2*bz")).unwrap();
    r.add_solid(Solid::subtraction("ss", "bs", "bs", transform("ss", rot_rad(), "rad", [e("bx/2"), e("by/2"), e("bz/2")], "mm"))).unwrap();
    r.add_solid(Solid::subtraction("ss2", "bs", "bs", transform("ss2", rot_deg(), "deg", [e("bx/20"), e("by/20"), e("bz/20")], "cm"))).unwrap();
    assert_tra2(&r, "ss", [0.1, 0.2, 0.3], [5.0; 3]);
    assert_tra2(&r, "ss2", [0.1, 0.2, 0.3], [5.0; 3]);
    place_in_world(&mut r, "ss", "G4_Fe", "ul", "s_pv1");
    check_gdml(&r, "T029_Subtraction.gdml", Some("T029_Subtraction.gdml"));
    let i = check_mesh(&r, "ss");
    assert!(i.volume > 0.0 && i.volume < 1000.0);

    // nullMesh
    let mut r = boxes_reg();
    r.add_solid(Solid::box_("bs1", "2*bx", "2*by", "2*bz")).unwrap();
    r.add_solid(Solid::subtraction("ss", "bs", "bs1", Placement::new())).unwrap();
    place_in_world(&mut r, "ss", "G4_Fe", "ul", "s_pv1");
    check_gdml(&r, "T029_Subtraction_null.gdml", None);
    let m = mesh::Mesh::from_csg(&mesh::Mesher::new(&r).solid("ss").unwrap());
    assert!(m.info().null);
}

/// `T030_Intersection` (and non-intersecting: a null mesh).
#[test]
fn t030_intersection() {
    let mut r = boxes_reg();
    let half = || [e("bx/2"), e("by/2"), e("bz/2")];
    r.add_solid(Solid::intersection("ns", "bs", "bs", transform("ns", rot_rad(), "rad", half(), "mm"))).unwrap();
    r.add_solid(Solid::intersection("ns2", "bs", "bs", transform("ns2", rot_deg(), "deg", half(), "cm"))).unwrap();
    assert_tra2(&r, "ns", [0.1, 0.2, 0.3], [5.0; 3]);
    assert_tra2(&r, "ns2", [0.1, 0.2, 0.3], [50.0; 3]);
    place_in_world(&mut r, "ns", "G4_Fe", "nl", "i_pv1");
    check_gdml(&r, "T030_Intersection.gdml", Some("T030_Intersection.gdml"));
    let i = check_mesh(&r, "ns");
    assert!(i.volume > 0.0 && i.volume < 1000.0);

    let mut r = boxes_reg();
    r.add_solid(Solid::intersection("ns", "bs", "bs", transform("ns", rot_rad(), "rad", [e("bx*2"), e("by*2"), e("bz*22")], "mm"))).unwrap();
    assert_tra2(&r, "ns", [0.1, 0.2, 0.3], [20.0, 20.0, 220.0]);
    let m = mesh::Mesh::from_csg(&mesh::Mesher::new(&r).solid("ns").unwrap());
    assert!(m.info().null);
}

/// `T031_MultiUnion`: 15 randomly placed boxes (Python's `random` with
/// seed 1234567890).
#[test]
fn t031_multi_union() {
    let mut r = Registry::new();
    consts(&mut r, &[("wx", "100"), ("wy", "100"), ("wz", "100"), ("bx", "10"), ("by", "10"), ("bz", "10")]);
    r.add_solid(Solid::box_("ws", "wx", "wy", "wz").with_units("cm", "rad")).unwrap();
    r.ensure_nist_material("G4_Galactic");
    r.add_logical_volume(LogicalVolume::new("wl", "ws", "G4_Galactic")).unwrap();
    r.set_world("wl");
    r.add_solid(Solid::box_("bs", "bx", "by", "bz").with_units("cm", "rad")).unwrap();
    let mut rng = PyRandom::new(1234567890);
    let mut nodes = Vec::new();
    let mut expected = Vec::new();
    for i in 0..15 {
        let rr = 2.0 * 10.0 * rng.uniform(0.0, 1.0);
        let t = PI * rng.uniform(0.0, 1.0);
        let p = 2.0 * PI * rng.uniform(0.0, 1.0);
        let (x, y, z) = (rr * t.sin() * p.cos(), rr * t.sin() * p.sin(), rr * t.cos());
        let n = format!("mu-node-{}", i + 1);
        let placement = Placement {
            position: Some(VecRef::Inline { name: Some(format!("{n}-position")), v: Vector::new(x, y, z, "cm") }),
            rotation: Some(VecRef::Inline { name: Some(format!("{n}-rotation")), v: Vector::new(0.0, t, p, "rad") }),
            ..Default::default()
        };
        nodes.push(MultiUnionNode { name: n, solid: "bs".into(), placement });
        expected.push([[0.0, t, p], [10.0 * x, 10.0 * y, 10.0 * z]]);
    }
    r.add_solid(Solid::new("mu", SolidKind::MultiUnion { nodes })).unwrap();
    let ParamValue::List(tr) = r.solids["mu"].parameter(&r, "transformations").unwrap() else { panic!() };
    for (i, ex) in expected.iter().enumerate() {
        let ParamValue::List(rp) = &tr[i] else { panic!() };
        for j in 0..2 {
            let v = rp[j].to_vec();
            for k in 0..3 {
                assert!((v[k] - ex[j][k]).abs() < 1e-6, "node {i}: {v:?} {:?}", ex[j]);
            }
        }
    }
    place_in_world(&mut r, "mu", "G4_Fe", "ml", "m_pv1");
    check_gdml(&r, "T031_MultiUnion.gdml", Some("T031_MultiUnion.gdml"));
    check_mesh(&r, "mu");
}

/// `T032_Scaled`
#[test]
fn t032_scaled() {
    let mut r = Registry::new();
    consts(&mut r, &[("wx", "200"), ("wy", "200"), ("wz", "200"), ("bx", "10"), ("by", "10"), ("bz", "10")]);
    r.add_solid(Solid::box_("ws", "wx", "wy", "wz")).unwrap();
    r.ensure_nist_material("G4_Galactic");
    r.add_logical_volume(LogicalVolume::new("wl", "ws", "G4_Galactic")).unwrap();
    r.set_world("wl");
    r.add_solid(Solid::box_("bs", "bx", "by", "bz")).unwrap();
    r.add_solid(Solid::scaled("bsScaled", "bs", 1, 2, 3)).unwrap();
    assert_param(&r, "bsScaled", "pX", 1.0);
    assert_param(&r, "bsScaled", "pY", 2.0);
    assert_param(&r, "bsScaled", "pZ", 3.0);
    place_in_world(&mut r, "bs", "G4_Fe", "bl", "b_pv1");
    r.add_logical_volume(LogicalVolume::new("blScaled", "bsScaled", "G4_Fe")).unwrap();
    let p = Placement { position: Some(VecRef::Inline { name: Some("bscaled_pv1_pos".into()), v: Vector::new(0, 0, 50, "mm") }), ..Default::default() };
    r.add_daughter("wl", PhysicalVolume::new("bscaled_pv1", "blScaled", p)).unwrap();
    check_gdml(&r, "T032_Scaled.gdml", Some("T032_Scaled.gdml"));
    let i = check_mesh(&r, "bsScaled");
    assert!((i.volume - 6000.0).abs() < 1e-6);
}

/// `T033_TessellatedSolid` (`createTessellatedSolid` from two squares).
#[test]
fn t033_tessellated_solid() {
    let mut r = Registry::new();
    consts(&mut r, &[("wx", "5000"), ("wy", "5000"), ("wz", "5000")]);
    r.add_solid(Solid::box_("ws", "wx", "wy", "wz")).unwrap();
    r.ensure_nist_material("G4_Galactic");
    r.add_logical_volume(LogicalVolume::new("wl", "ws", "G4_Galactic")).unwrap();
    r.set_world("wl");
    let sq = |h: f64, z: f64| vec![Vec3::new(-h, h, z), Vec3::new(h, h, z), Vec3::new(h, -h, z), Vec3::new(-h, -h, z)];
    convert::create_tessellated_solid(&mut r, "test", &[sq(500.0, 0.0), sq(1000.0, 2000.0)]).unwrap();
    let SolidKind::Tessellated { facets } = &r.solids["test"].kind else { panic!() };
    assert_eq!(facets.len(), 12);
    place_in_world(&mut r, "test", "G4_Fe", "tess_l", "tess_p");
    check_gdml(&r, "T033_TessellatedSolid.gdml", Some("T033_TessellatedSolid.gdml"));
    let i = check_mesh(&r, "test");
    // frustum: h/3 (A1 + A2 + sqrt(A1 A2))
    let exact = 2000.0 / 3.0 * (1e6 + 4e6 + 2e6);
    assert!((i.volume - exact).abs() < 1e-3, "{} {exact}", i.volume);
}
