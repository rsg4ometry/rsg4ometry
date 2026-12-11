//! Ports of pyg4ometry's registry merging tests T400–T434
//! (`Registry.addVolumeRecursive`, assembly conversion and collapsing).
//!
//! pyg4ometry renames every merged object that clashes by name, even
//! identical defines (`bx` → `bx_1`), whereas rsg4ometry reuses identical
//! defines and materials. The merged geometry is therefore compared with
//! pyg4ometry's reference by walking the volume hierarchy
//! ([`compare::geometry`]) with the name tests switched off.

mod common;
use common::*;
use rsg4ometry::analysis::{self, OverlapOptions};
use rsg4ometry::compare::{self, Tests};
use rsg4ometry::*;

/// Geometry comparison ignoring names (daughters matched in order).
fn assert_same_geometry(reference: &Registry, other: &Registry, what: &str) {
    let mut t = Tests::default();
    for n in ["names", "namesIgnorePointer", "testDaughtersByName"] {
        t.set(n, false).unwrap();
    }
    let rw = reference.world_volume().unwrap();
    let ow = other.world_volume().unwrap();
    let res = compare::geometry(reference, rw, other, ow, &t, false).unwrap();
    assert_eq!(res.n_failed(), 0, "{what}:\n{}", res.report(&[compare::TestResult::Failed]));
}

/// World `wl` (box `ws` of `wx0` mm) and `addVolumeRecursive` of each
/// source registry's world, placed as `<pv>` at the given x.
fn merged(size: &str, sources: &[(&Registry, &str, f64)]) -> Registry {
    let mut r = Registry::new();
    for n in ["wx0", "wy0", "wz0"] {
        r.add_constant(n, size).unwrap();
    }
    r.ensure_nist_material("G4_Galactic");
    r.add_solid(Solid::box_("ws", "wx0", "wy0", "wz0")).unwrap();
    r.add_logical_volume(LogicalVolume::new("wl", "ws", "G4_Galactic")).unwrap();
    r.set_world("wl");
    for (src, pv, x) in sources {
        let lv = r.add_volume_recursive(src, src.world_volume().unwrap()).unwrap();
        r.pv([0.0; 3], [*x, 0.0, 0.0], &lv, pv, "wl");
    }
    r
}

/// T400's `MakeGeometry(size, lowOxygen)`: an "air" box placed reflected
/// in a world; the materials differ between calls but share names.
fn make_geometry(size: f64, low_oxygen: bool) -> Registry {
    let mut r = Registry::new();
    for n in ["wx", "wy", "wz"] {
        r.add_constant(n, size).unwrap();
    }
    for n in ["bx", "by", "bz"] {
        r.add_constant(n, size / 5.0).unwrap();
    }
    r.ensure_nist_material("G4_Galactic");
    let (an, fo) = if low_oxygen { (15.01, 0.05) } else { (14.01, 0.3) };
    r.add_element(Element::simple("oxygen", "O", 8, 16.0)).unwrap();
    r.add_element(Element::simple("nitrogen", "N", 7, an)).unwrap();
    r.add_material(Material::mass_fractions("air", 1.290e-3, &[("nitrogen", 1.0 - fo), ("oxygen", fo)])).unwrap();
    r.add_solid(Solid::box_("ws", "wx", "wy", "wz")).unwrap();
    r.add_solid(Solid::box_("bs", "bx", "by", "bz")).unwrap();
    r.add_logical_volume(LogicalVolume::new("wl", "ws", "G4_Galactic")).unwrap();
    r.add_logical_volume(LogicalVolume::new("bl", "bs", "air")).unwrap();
    r.add_scale("sca_reflection", 1, 1, -1).unwrap();
    let p = Placement { scale: Some(VecRef::Ref("sca_reflection".into())), ..Default::default() };
    r.add_daughter("wl", PhysicalVolume::new("b_pv1", "bl", p)).unwrap();
    r.set_world("wl");
    r
}

/// `T400_MergeRegistry`: three geometries with clashing names; the two
/// "air" materials differ and must both survive.
#[test]
fn t400_merge_registry() {
    let (r1, r2, r3) = (make_geometry(50.0, false), make_geometry(70.0, true), make_geometry(100.0, true));
    let r = merged("400", &[(&r1, "l1_pv", -50.0), (&r2, "l2_pv", 50.0), (&r3, "l3_pv", 150.0)]);
    // three world boxes of different sizes, plus the new world
    assert_eq!(r.logical_volumes.len(), 1 + 3 * 2);
    // the clashing materials are all kept, renamed (as in pyg4ometry,
    // which also keeps three: air, air_0, air_1)
    let airs: Vec<_> = r.materials.keys().filter(|k| k.starts_with("air")).collect();
    assert_eq!(airs.len(), 3, "{airs:?}");
    let n_a: Vec<f64> = r
        .elements
        .values()
        .filter(|e| e.name.starts_with("nitrogen"))
        .map(|e| match &e.kind {
            ElementKind::Simple { a, .. } => r.eval(&a.value).unwrap(),
            _ => panic!(),
        })
        .collect();
    assert_eq!(n_a.len(), 3);
    assert_eq!(n_a.iter().filter(|a| (**a - 15.01).abs() < 1e-12).count(), 2);
    // extents follow the placed worlds: -50-25 .. 150+50
    let (lo, hi) = analysis::lv_extent(&r, "wl", false).unwrap().unwrap();
    assert!((lo.x + 75.0).abs() < 1e-9 && (hi.x - 200.0).abs() < 1e-9, "{lo:?} {hi:?}");
    let back = check_gdml(&r, "T400_MergeRegistry.gdml", None);
    if let Some(f) = testdata_file("gdml/T400_MergeRegistry.gdml") {
        assert_same_geometry(&gdml::read_file(f).unwrap(), &back, "T400");
    }
}

/// T001's registry, as `T001_Box.Test()` returns it.
fn t001_box() -> Registry {
    let mut r = Registry::new();
    for n in ["wx", "wy", "wz"] {
        r.add_constant(n, "100").unwrap();
    }
    for n in ["bx", "by", "bz"] {
        r.add_constant(n, "10").unwrap();
    }
    r.ensure_nist_material("G4_Galactic");
    r.ensure_nist_material("G4_Au");
    r.add_solid(Solid::box_("ws", "wx", "wy", "wz")).unwrap();
    r.add_solid(Solid::box_("bs", "bx", "by", "bz")).unwrap();
    r.add_logical_volume(LogicalVolume::new("wl", "ws", "G4_Galactic")).unwrap();
    r.add_logical_volume(LogicalVolume::new("bl", "bs", "G4_Au")).unwrap();
    r.pv([0.0; 3], [0.0; 3], "bl", "b_pv1", "wl");
    r.set_world("wl");
    r
}

/// `T401_MergeRegistry_Box`, self-contained.
#[test]
fn t401_merge_registry_box() {
    let (a, b) = (t001_box(), t001_box());
    let r = merged("200", &[(&a, "l1_pv", -50.0), (&b, "l2_pv", 50.0)]);
    // both copies kept, with renamed solids and volumes
    assert_eq!(r.logical_volumes.len(), 5);
    assert_eq!(r.solids.len(), 5);
    for n in ["ws", "ws_1", "ws_2", "bs", "bs_1"] {
        assert!(r.solids.contains_key(n), "{n}: {:?}", r.solids.keys().collect::<Vec<_>>());
    }
    let back = check_gdml(&r, "T401_MergeRegistry_Box.gdml", None);
    if let Some(f) = testdata_file("gdml/T401_MergeRegistry_Box.gdml") {
        assert_same_geometry(&gdml::read_file(f).unwrap(), &back, "T401");
    }
}

/// `T402`–`T431`: T001's box and a T0xx geometry merged into one world
/// (the T0xx sources are read from pyg4ometry's reference files).
#[test]
fn t402_431_merge_registry_solids() {
    let cases = [
        ("T002_Tubs", "T402_MergeRegistry_Tubs"),
        ("T003_CutTubs", "T403_MergeRegistry_CutTubs"),
        ("T004_Cons", "T404_MergeRegistry_Cons"),
        ("T005_Para", "T405_MergeRegistry_Para"),
        ("T006_Trd", "T406_MergeRegistry_Trd"),
        ("T007_Trap", "T407_MergeRegistry_Trap"),
        ("T008_Sphere", "T408_MergeRegistry_Sphere"),
        ("T009_Orb", "T409_MergeRegistry_Orb"),
        ("T010_Torus", "T410_MergeRegistry_Torus"),
        ("T011_Polycone", "T411_MergeRegistry_Polycone"),
        ("T012_GenericPolycone", "T412_MergeRegistry_GenericPolycone"),
        ("T013_Polyhedra", "T413_MergeRegistry_Polyhedra"),
        ("T014_GenericPolyhedra", "T414_MergeRegistry_GenericPolyhedra"),
        ("T015_EllipticalTube", "T415_MergeRegistry_EllipticalTube"),
        ("T016_Ellipsoid", "T416_MergeRegistry_Ellipsoid"),
        ("T017_EllipticalCone", "T417_MergeRegistry_EllipticalCone"),
        // upstream T418 merges T011_Polycone (not the paraboloid)
        ("T011_Polycone", "T418_MergeRegistry_Paraboloid"),
        ("T019_Hyperboloid", "T419_MergeRegistry_Hyperboloid"),
        ("T020_Tet", "T420_MergeRegistry_Tet"),
        ("T021_ExtrudedSolid", "T421_MergeRegistry_ExtrudedSolid"),
        ("T022_TwistedBox", "T422_MergeRegistry_TwistedBox"),
        ("T023_TwistedTrap", "T423_MergeRegistry_TwistedTrap"),
        ("T024_TwistedTrd", "T424_MergeRegistry_TwistedTrd"),
        ("T025_TwistedTubs", "T425_MergeRegistry_TwistedTubs"),
        ("T026_GenericTrap", "T426_MergeRegistry_GenericTrap"),
        ("T028_Union", "T428_MergeRegistry_Union"),
        ("T029_Subtraction", "T429_MergeRegistry_Subtraction"),
        ("T030_Intersection", "T430_MergeRegistry_Intersection"),
    ];
    let Some(td) = testdata() else {
        eprintln!("skipping: pyg4ometry test data not available");
        return;
    };
    for (src, out) in cases {
        let a = t001_box();
        let b = gdml::read_file(td.join("gdml").join(format!("{src}.gdml"))).unwrap();
        let r = merged("200", &[(&a, "l1_pv", -50.0), (&b, "l2_pv", 50.0)]);
        let back = check_gdml(&r, &format!("{out}.gdml"), None);
        let reference = gdml::read_file(td.join("gdml").join(format!("{out}.gdml"))).unwrap();
        // the same volumes and (used) solids as pyg4ometry's merge
        assert_eq!(r.logical_volumes.len(), reference.logical_volumes.len(), "{out}");
        let used = |reg: &Registry| reg.logical_volumes.values().map(|l| l.solid.clone()).collect::<std::collections::HashSet<_>>().len();
        assert_eq!(used(&r), used(&reference), "{out}");
        assert_same_geometry(&reference, &back, out);
    }
}

/// `T432_MergeRegistry_Box_AssemblyConversion`: T001's world turned into
/// assemblies, placed twice.
#[test]
fn t432_merge_registry_assembly_conversion() {
    let mut a = t001_box();
    let mut b = t001_box();
    let av1 = a.assembly_from_logical_volume("wl").unwrap();
    let av2 = b.assembly_from_logical_volume("wl").unwrap();
    assert_eq!(av1, "assembly_wl");
    assert_eq!(a.assemblies[&av1].daughters.len(), 1);

    let mut r = Registry::new();
    for n in ["wx0", "wy0", "wz0"] {
        r.add_constant(n, "200").unwrap();
    }
    r.ensure_nist_material("G4_Galactic");
    r.add_solid(Solid::box_("ws", "wx0", "wy0", "wz0")).unwrap();
    r.add_logical_volume(LogicalVolume::new("world", "ws", "G4_Galactic")).unwrap();
    r.set_world("world");
    let n1 = r.add_volume_recursive(&a, &av1).unwrap();
    r.pv([0.0; 3], [-25.0, 0.0, 0.0], &n1, "av1_pv", "world");
    let n2 = r.add_volume_recursive(&b, &av2).unwrap();
    r.pv([0.0; 3], [25.0, 0.0, 0.0], &n2, "av2_pv", "world");
    assert_eq!(r.assemblies.len(), 2);
    // the world boxes of the sources are gone: only the boxes remain
    let o = analysis::check_overlaps(&r, "world", true, &OverlapOptions::default()).unwrap();
    assert!(o.is_empty(), "{o:#?}");
    let (lo, hi) = analysis::lv_extent(&r, "world", false).unwrap().unwrap();
    assert!((lo.x + 30.0).abs() < 1e-9 && (hi.x - 30.0).abs() < 1e-9, "{lo:?} {hi:?}");
    let back = check_gdml(&r, "T432_MergeRegistry_Box_AssemblyConversion.gdml", None);
    if let Some(f) = testdata_file("gdml/T432_MergeRegistry_Box_AssemblyConversion.gdml") {
        assert_same_geometry(&gdml::read_file(f).unwrap(), &back, "T432");
    }
}

/// `T433_MergeRegistry_Scale`: reflected placements survive merging.
#[test]
fn t433_merge_registry_scale() {
    let mut r0 = Registry::new();
    r0.add_scale("sca_reflection", 1, 1, -1).unwrap();
    r0.ensure_nist_material("G4_Galactic");
    r0.ensure_nist_material("G4_Fe");
    r0.add_solid(Solid::box_("world_solid", 200, 200, 200)).unwrap();
    r0.add_logical_volume(LogicalVolume::new("world_lv", "world_solid", "G4_Galactic")).unwrap();
    r0.add_solid(Solid::box_("box_solid", 10, 20, 50)).unwrap();
    r0.add_logical_volume(LogicalVolume::new("box_lv", "box_solid", "G4_Fe")).unwrap();
    r0.pv([0.0; 3], [50.0, 0.0, 0.0], "box_lv", "box_pv1", "world_lv");
    for (n, y) in [("box_pv2", 0.0), ("box_pv3", -50.0)] {
        let p = Placement::new().with_position(-50.0, y, 0.0, "mm");
        let p = Placement { scale: Some(VecRef::Ref("sca_reflection".into())), ..p };
        r0.add_daughter("world_lv", PhysicalVolume::new(n, "box_lv", p)).unwrap();
    }

    let mut r1 = Registry::new();
    r1.add_volume_recursive(&r0, "world_lv").unwrap();
    r1.ensure_nist_material("G4_Galactic");
    r1.add_solid(Solid::box_("bigger_world", 100, 100, 100)).unwrap();
    r1.add_logical_volume(LogicalVolume::new("bigger_world_lv", "bigger_world", "G4_Galactic")).unwrap();
    r1.set_world("bigger_world_lv");
    r1.pv([0.0; 3], [0.0; 3], "world_lv", "smaller_world_pv", "bigger_world_lv");
    // the scale define came along and is still used by two placements
    assert!(r1.defines.contains_key("sca_reflection"));
    let scaled = r1.logical_volumes["world_lv"].daughters.iter().filter(|d| d.placement().is_some_and(|p| p.scale.is_some())).count();
    assert_eq!(scaled, 2);
    let back = check_gdml(&r1, "T433_MergeRegistry_Scale.gdml", None);
    if let Some(f) = testdata_file("gdml/T433_MergeRegistry_Scale.gdml") {
        assert_same_geometry(&gdml::read_file(f).unwrap(), &back, "T433");
    }
}

/// T434's `MakeGeometry`: an assembly of four rotated boxes placed five
/// times along z.
fn assembly_geometry() -> Registry {
    let mut r = Registry::new();
    for (n, v) in [("wx", 250), ("wy", 250), ("wz", 250), ("bx", 40), ("by", 20), ("bz", 1)] {
        r.add_constant(n, v).unwrap();
    }
    r.ensure_nist_material("G4_Galactic");
    r.ensure_nist_material("G4_Si");
    r.add_solid(Solid::box_("ws", "wx", "wy", "wz")).unwrap();
    r.add_solid(Solid::box_("bs", "bx", "by", "bz")).unwrap();
    r.add_logical_volume(LogicalVolume::new("bl", "bs", "G4_Si")).unwrap();
    r.add_assembly(AssemblyVolume::new("al")).unwrap();
    let d = std::f64::consts::PI / 180.0;
    for (i, (rz, x, y)) in [(0.0, 0.0, -35.0), (90.0, 35.0, 0.0), (180.0, 0.0, 35.0), (270.0, -35.0, 0.0)].iter().enumerate() {
        r.pv([0.0, 0.0, rz * d], [*x, *y, 0.0], "bl", &format!("b_pv{}", i + 1), "al");
    }
    r.add_logical_volume(LogicalVolume::new("wl", "ws", "G4_Galactic")).unwrap();
    for (i, z) in [-100.0, -50.0, 0.0, 50.0, 100.0].iter().enumerate() {
        r.pv([0.0; 3], [0.0, 0.0, *z], "al", &format!("a_pv{}", i + 1), "wl");
    }
    r.set_world("wl");
    r
}

/// `T434_MergeRegistry_CollapseAssembly`
#[test]
fn t434_merge_registry_collapse_assembly() {
    let r0 = assembly_geometry();
    let mut r1 = Registry::new();
    let wl = r1.add_volume_recursive_with(&r0, "wl", true).unwrap();
    r1.set_world(&wl);
    assert!(r1.assemblies.is_empty());
    let lv = &r1.logical_volumes["wl"];
    assert_eq!(lv.daughters.len(), 20);
    for i in 1..=4 {
        for j in 1..=3 {
            let name = format!("a_pv{i}_b_pv{j}");
            let pv = lv.daughters.iter().find(|d| d.name == name).unwrap_or_else(|| panic!("{name}"));
            let p = pv.placement().unwrap();
            let rot = r1.eval_vecref(p.rotation.as_ref().unwrap()).unwrap();
            let pos = r1.eval_vecref(p.position.as_ref().unwrap()).unwrap();
            // same rotation matrix as (j - 1) * 90 deg about z
            let want = Mat3::from_gdml_rotation(Vec3::new(0.0, 0.0, (j - 1) as f64 * std::f64::consts::FRAC_PI_2));
            let got = Mat3::from_gdml_rotation(rot);
            for (a, b) in want.m.iter().flatten().zip(got.m.iter().flatten()) {
                assert!((a - b).abs() < 1e-9, "{name}: {rot:?}");
            }
            assert!((pos.z - (i as f64 - 3.0) * 50.0).abs() < 1e-9, "{name}: {pos:?}");
        }
    }
    let o = analysis::check_overlaps(&r1, "wl", true, &OverlapOptions { coplanar: false, ..Default::default() }).unwrap();
    assert!(o.is_empty(), "{o:#?}");
    // the collapsed geometry is the same as the original
    assert_same_geometry_meshes(&r0, &r1);
    let back = check_gdml(&r1, "T434_MergeRegistry_CollapseAssembly.gdml", None);
    if let Some(f) = testdata_file("gdml/T434_MergeRegistry_CollapseAssembly.gdml") {
        assert_same_geometry(&gdml::read_file(f).unwrap(), &back, "T434");
    }
}

/// Every placed solid of `a` has a coincident one in `b` (bounding boxes).
fn assert_same_geometry_meshes(a: &Registry, b: &Registry) {
    let boxes = |r: &Registry| {
        let m = mesh::Mesher::new(r);
        analysis::flatten(r, r.world_volume().unwrap(), None)
            .unwrap()
            .iter()
            .skip(1)
            .filter_map(|p| p.mesh(&m).unwrap().bounding_box())
            .collect::<Vec<_>>()
    };
    let (ba, bb) = (boxes(a), boxes(b));
    assert_eq!(ba.len(), bb.len());
    for x in &ba {
        assert!(bb.iter().any(|y| (x.0 - y.0).length() < 1e-9 && (x.1 - y.1).length() < 1e-9), "{x:?}");
    }
}

/// `T431_MergeRegistry_MultiUnion`. pyg4ometry's reference is wrong: its
/// merged multi-union nodes refer to T001's 10 mm box `bs` instead of
/// T031's (renamed) 10 cm box, because multi-union node solids are not
/// renamed when merging. Here the merged multi-union must keep T031's
/// shape.
#[test]
fn t431_merge_registry_multi_union() {
    let Some(f) = testdata_file("gdml/T031_MultiUnion.gdml") else { return };
    let a = t001_box();
    let b = gdml::read_file(f).unwrap();
    let r = merged("200", &[(&a, "l1_pv", -50.0), (&b, "l2_pv", 50.0)]);
    let back = check_gdml(&r, "T431_MergeRegistry_MultiUnion.gdml", None);
    let SolidKind::MultiUnion { nodes } = &back.solids["mu"].kind else { panic!() };
    for n in nodes {
        assert_ne!(n.solid, "bs", "node {} uses T001's box", n.name);
        assert_eq!(back.solids[&n.solid].lunit, "cm");
    }
    let v = |reg: &Registry| analysis::solid_volume(reg, "mu", Default::default()).unwrap();
    assert!((v(&back) / v(&b) - 1.0).abs() < 1e-9);
}
