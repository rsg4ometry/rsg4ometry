//! Ports of pyg4ometry's comparison tests (`tests/compare/*.py` and
//! `tests/geant4/T70x_Comparison*.py`).

mod common;
use common::Build;
use rsg4ometry::compare::{self, Comparator, TestResult, Tests};
use rsg4ometry::*;

const TWO_PI: &str = "2*pi";

/// `tests/compare/ComparisonAssemblyVolume.py`
#[test]
fn comparison_assembly_volume() {
    let tests = Tests::default();

    // predefined materials
    let mut r = Registry::new();
    r.nist("G4_Galactic");
    {
        let mut c = Comparator::new(&r, &r, &tests);
        assert_eq!(c.materials("G4_Galactic", "G4_Galactic", "").unwrap().len(), 0);
    }

    // reference: an assembly of a box (z=100) and a tube (z=50)
    let build = |reg: &mut Registry, a_mat: &str, b_mat: &str| {
        reg.nist(a_mat);
        reg.nist(b_mat);
        reg.put_solid(Solid::box_("a_a_solid", 50, 40, 30));
        reg.put_solid(Solid::tubs("a_b_solid", 0, 12, 30, 0, TWO_PI));
        reg.lv("a_a_solid", a_mat, "a_a_lv");
        reg.lv("a_b_solid", b_mat, "a_b_lv");
        reg.assembly("a_assembly");
    };
    build(&mut r, "G4_Cu", "G4_Cu");
    r.pv([0.0; 3], [0.0, 0.0, 100.0], "a_a_lv", "a_a_pv1", "a_assembly");
    r.pv([0.0; 3], [0.0, 0.0, 50.0], "a_b_lv", "a_b_pv1", "a_assembly");

    let cmp = |a: &Registry, b: &Registry, t: &Tests| Comparator::new(a, b, t).assembly_volumes("a_assembly", "a_assembly", false).unwrap();

    // with itself
    assert_eq!(cmp(&r, &r, &tests).len(), 0);

    // missing daughter: nDaughters and missingDaughter
    let mut r2 = Registry::new();
    build(&mut r2, "G4_Cu", "G4_Cu");
    r2.pv([0.0; 3], [0.0, 0.0, 100.0], "a_a_lv", "a_a_pv1", "a_assembly");
    let c = cmp(&r, &r2, &tests);
    assert_eq!(c.len(), 2, "{c}");
    assert_eq!(c.result, TestResult::Failed);

    // extra daughter
    let mut r3 = Registry::new();
    build(&mut r3, "G4_Cu", "G4_Cu");
    r3.pv([0.0; 3], [0.0, 0.0, 100.0], "a_a_lv", "a_a_pv1", "a_assembly");
    r3.pv([0.0; 3], [0.0, 0.0, 50.0], "a_b_lv", "a_b_pv1", "a_assembly");
    r3.pv([0.0; 3], [0.0, 0.0, 0.0], "a_b_lv", "a_b_pv2", "a_assembly");
    let c = cmp(&r, &r3, &tests);
    assert_eq!(c.len(), 2, "{c}");

    // different daughter by name: both missing and extra
    let mut r4 = Registry::new();
    build(&mut r4, "G4_Cu", "G4_Cu");
    r4.pv([0.0; 3], [0.0, 0.0, 100.0], "a_a_lv", "a_aaaa_pv1", "a_assembly");
    r4.pv([0.0; 3], [0.0, 0.0, 50.0], "a_b_lv", "a_b_pv1", "a_assembly");
    let c = cmp(&r, &r4, &tests);
    assert_eq!(c.len(), 2, "{c}");

    // different position: position + bounding box min + max
    let mut r5 = Registry::new();
    build(&mut r5, "G4_Cu", "G4_Cu");
    r5.pv([0.0; 3], [0.0, 0.0, -100.0], "a_a_lv", "a_a_pv1", "a_assembly");
    r5.pv([0.0; 3], [0.0, 0.0, 50.0], "a_b_lv", "a_b_pv1", "a_assembly");
    let c = cmp(&r, &r5, &tests);
    assert_eq!(c.len(), 3, "{c}");
    assert!(c.tests.contains_key("position"));

    // different material of a daughter lv
    let mut r6 = Registry::new();
    build(&mut r6, "G4_Cu", "G4_Fe");
    r6.pv([0.0; 3], [0.0, 0.0, 100.0], "a_a_lv", "a_a_pv1", "a_assembly");
    r6.pv([0.0; 3], [0.0, 0.0, 50.0], "a_b_lv", "a_b_pv1", "a_assembly");
    let c = cmp(&r, &r6, &tests);
    assert_eq!(c.len(), 3, "{c}"); // materialName, materialNameIgnorePointer, materialNameNIST
    for k in ["materialName", "materialNameIgnorePointer", "materialNameNIST"] {
        assert!(c.tests.contains_key(k), "{k}");
    }

    // same shape made from an intersection: volume and area agree
    let mut r7 = Registry::new();
    build(&mut r7, "G4_Cu", "G4_Fe");
    r7.put_solid(Solid::box_("c_a_solidA", 80, 40, 30));
    r7.put_solid(Solid::box_("c_a_solidB", 50, 90, 30));
    r7.put_solid(Solid::intersection("c_a_solid", "c_a_solidA", "c_a_solidB", Placement::new()));
    r7.lv("c_a_solid", "G4_Cu", "c_a_lv");
    r7.pv([0.0; 3], [0.0, 0.0, 100.0], "c_a_lv", "a_a_pv1", "a_assembly");
    r7.pv([0.0; 3], [0.0, 0.0, 50.0], "a_b_lv", "a_b_pv1", "a_assembly");
    let only = Tests::only(&["shapeVolume", "shapeArea"]).unwrap();
    assert_eq!(only.len(), 2);
    let c = cmp(&r, &r7, &only);
    assert_eq!(c.len(), 0, "{c}");
}

/// `tests/compare/ComparisonLogicalVolume.py`
#[test]
fn comparison_logical_volume() {
    let mut r1 = Registry::new();
    let mut r2 = Registry::new();
    let mut tests = Tests::default();
    r1.nist("G4_Galactic");
    r1.nist("G4_Cu");
    r2.nist("G4_Galactic");
    r2.nist("G4_Cu");
    r1.put_solid(Solid::tubs("ts", 0, 50, 100, 0, TWO_PI));
    r1.lv("ts", "G4_Cu", "tl1_lv");
    r2.put_solid(Solid::tubs("ts", 0, 50, 100, 0, TWO_PI));
    r2.lv("ts", "G4_Cu", "tl1_lv");
    r2.lv("ts", "G4_Galactic", "tl1b_lv");

    let lvs = |a: &Registry, an: &str, b: &Registry, bn: &str, t: &Tests, rec: bool| {
        Comparator::new(a, b, t).logical_volumes(an, bn, rec).unwrap()
    };
    // same lvs
    assert_eq!(lvs(&r1, "tl1_lv", &r1, "tl1_lv", &tests, false).len(), 0);
    // same lvs, different registry
    assert_eq!(lvs(&r1, "tl1_lv", &r2, "tl1_lv", &tests, false).len(), 0);
    // different material
    assert!(!lvs(&r1, "tl1_lv", &r2, "tl1b_lv", &tests, false).is_empty());

    r1.put_solid(Solid::box_("mb1", 1, 2, 3));
    r1.lv("mb1", "G4_Galactic", "mb1_lv");
    r1.pv([0.0, 0.1, 0.0], [-1.0, 0.0, -10.0], "mb1_lv", "mb1_pv1", "tl1_lv");
    r1.pv([0.0, -0.1, 0.0], [5.0, 0.0, 10.0], "mb1_lv", "mb1_pv2", "tl1_lv");
    r1.pv_full([0.1, -0.1, 3.14159265], [-5.0, 0.0, 30.0], "mb1_lv", "mb1_pv3", "tl1_lv", 3, Some([1.0, 1.0, -1.0]));
    // same daughters
    assert_eq!(lvs(&r1, "tl1_lv", &r1, "tl1_lv", &tests, true).len(), 0);

    // the same again in r2, with "pointers" appended to the names
    r2.put_solid(Solid::box_("mb1", 1, 2, 3));
    r2.lv("mb1", "G4_Galactic", "mb1_lv0x1234567");
    r2.pv([0.0, 0.1, 0.0], [-1.0, 0.0, -10.0], "mb1_lv0x1234567", "mb1_pv10x1234567", "tl1_lv");
    r2.pv([0.0, -0.1, 0.0], [5.0, 0.0, 10.0], "mb1_lv0x1234567", "mb1_pv20x1234567", "tl1_lv");
    // rotation of -pi vs pi is equivalent
    r2.pv_full([0.1, -0.1, -3.14159265], [-5.0, 0.0, 30.0], "mb1_lv0x1234567", "mb1_pv30x1234567", "tl1_lv", 3, Some([1.0, 1.0, -1.0]));
    tests.names = false;
    let c = lvs(&r1, "tl1_lv", &r2, "tl1_lv", &tests, true);
    assert_eq!(c.len(), 0, "{c}");

    // extra placement in the second
    r2.pv([0.0; 3], [-5.0, 0.0, 40.0], "mb1_lv0x1234567", "mb1_pv4", "tl1_lv");
    let c = lvs(&r1, "tl1_lv", &r2, "tl1_lv", &tests, true);
    assert!(!c.is_empty());
    assert!(c.tests.contains_key("extraDaughter"));

    // different copy number
    r1.pv_full([0.0; 3], [0.0, 10.0, 40.0], "mb1_lv", "mb1_pv5", "tl1_lv", 2, None);
    r2.pv_full([0.0; 3], [0.0, 10.0, 40.0], "mb1_lv0x1234567", "mb1_pv5", "tl1_lv", 3, None);
    let c = lvs(&r1, "tl1_lv", &r2, "tl1_lv", &tests, true);
    assert!(!c.get("copyNumber").is_empty());

    // different scale
    r1.pv_full([0.0; 3], [0.0, -10.0, 40.0], "mb1_lv", "mb1_pv6", "tl1_lv", 0, Some([1.0, 1.0, 1.0]));
    r2.pv_full([0.0; 3], [0.0, -10.0, 40.0], "mb1_lv0x1234567", "mb1_pv6", "tl1_lv", 0, Some([1.0, 1.0, -1.0]));
    let c = lvs(&r1, "tl1_lv", &r2, "tl1_lv", &tests, true);
    assert!(!c.get("scale").is_empty());

    // equivalent volume and area, different solids
    let mut r3 = Registry::new();
    r3.nist("G4_Cu");
    r3.put_solid(Solid::box_("box_a", 10, 20, 50));
    r3.lv("box_a", "G4_Cu", "boxA_lv");
    r3.put_solid(Solid::box_("box_b_a", 10, 30, 100));
    r3.put_solid(Solid::box_("box_b_b", 10, 20, 50));
    r3.put_solid(Solid::intersection("box_b", "box_b_a", "box_b_b", Placement::new()));
    r3.lv("box_b", "G4_Cu", "boxB_lv");
    let only = Tests::only(&["shapeVolume", "shapeArea"]).unwrap();
    assert_eq!(lvs(&r3, "boxA_lv", &r3, "boxB_lv", &only, false).len(), 0);

    // change one solid: both checks fail
    if let SolidKind::Box { y, .. } = &mut r3.solids.get_mut("box_b_b").unwrap().kind {
        *y = 12.into();
    }
    let c = lvs(&r3, "boxA_lv", &r3, "boxB_lv", &only, false);
    assert_eq!(c.len(), 2, "{c}");
}

/// `tests/compare/ComparisonSolid.py` (= `geant4/T701_ComparisonSolid.py`)
#[test]
fn comparison_solid() {
    let mut r = Registry::new();
    let tests = Tests::default();
    r.put_solid(Solid::box_("box1", 100, 80, 60));
    r.add_constant("wx", 10).unwrap();
    r.put_solid(Solid::box_("box2", "1*wx", "0.8*wx", "0.6*wx").with_units("cm", "rad"));

    let c = Comparator::new(&r, &r, &tests);
    assert_eq!(c.solids("box1", "box1", "").unwrap().len(), 0);
    assert_eq!(c.solids("box2", "box2", "").unwrap().len(), 0);
    // equivalent but differently named: the 2 name tests
    assert_eq!(c.solids("box1", "box2", "").unwrap().len(), 2);

    let mut no_name = Tests::default();
    no_name.names = false;
    let c2 = Comparator::new(&r, &r, &no_name).include_all_test_results(true);
    assert!(!c2.solids("box1", "box2", "maintest").unwrap().is_empty());

    // solids with list parameters
    r.add_constant("p1x", "-20").unwrap();
    r.add_constant("p1y", "-20").unwrap();
    let xtru = |name: &str, poly: &[[&str; 2]], sec: &[(f64, f64, f64, f64)]| {
        Solid::new(
            name,
            SolidKind::ExtrudedSolid {
                polygon: poly.iter().map(|p| [Expr::from(p[0]), Expr::from(p[1])]).collect(),
                sections: sec
                    .iter()
                    .enumerate()
                    .map(|(i, s)| XtruSection { z_order: i as i32, z: s.0.into(), x_offset: s.1.into(), y_offset: s.2.into(), scale: s.3.into() })
                    .collect(),
            },
        )
    };
    let poly = [["p1x", "p1y"], ["-20", "20"], ["20", "20"], ["20", "10"], ["-10", "10"], ["-10", "10"], ["20", "-10"], ["20", "-20"]];
    let slices = [(-20.0, 5.0, 5.0, 1.0), (0.0, -5.0, -5.0, 1.0), (20.0, 0.0, 0.0, 2.0)];
    r.put_solid(xtru("xs", &poly, &slices));
    let mut poly2 = poly;
    poly2[2] = ["30", "20"];
    let mut slices2 = slices;
    slices2[0].1 = 6.0;
    r.put_solid(xtru("xs2", &poly2, &slices2));
    let poly3 = [["-2", "-2"], ["-2", "2"], ["2", "2"], ["2", "1"], ["-1", "1"], ["-1", "1"], ["2", "-1"], ["2", "-2"]];
    let slices3 = [(-2.0, 0.5, 0.5, 1.0), (0.0, -0.5, -0.5, 1.0), (2.0, 0.0, 0.0, 2.0)];
    r.put_solid(xtru("xs3", &poly3, &slices3).with_units("cm", "rad"));

    let c = Comparator::new(&r, &r, &tests);
    // complex solid vs box
    assert!(!c.solids("box1", "xs", "").unwrap().is_empty());
    assert_eq!(c.solids("xs", "xs", "").unwrap().len(), 0);
    // one number deep inside is different
    let x = c.solids("xs", "xs2", "").unwrap();
    assert!(!x.get("solidExactParameter").is_empty(), "{x}");
    // same in different units: only the names differ
    let x = c.solids("xs", "xs3", "").unwrap();
    assert_eq!(x.len(), 2, "{x}");
}

/// `tests/compare/ComparisonReplicaVolume.py`
#[test]
fn comparison_replica_volume() {
    let build = |n: i64, axis: Axis| {
        let mut r = Registry::new();
        r.nist("G4_Galactic");
        r.nist("G4_Fe");
        r.put_solid(Solid::box_("bs", 100, 100, 100));
        r.put_solid(Solid::box_("mbs", 800, 100, 100));
        r.lv("bs", "G4_Fe", "bl");
        r.lv("mbs", "G4_Galactic", "ml");
        r.add_daughter("ml", PhysicalVolume::replica("mbl", "bl", axis, n, 100, 0, "mm")).unwrap();
        r
    };
    let tests = Tests::default();
    let r1 = build(8, Axis::X);
    let rv = |r: &Registry| r.logical_volumes["ml"].daughters[0].clone();
    let cmp = |a: &Registry, b: &Registry| Comparator::new(a, b, &tests).replica_volumes("ml", &rv(a), "ml", &rv(b), true).unwrap();
    assert_eq!(cmp(&r1, &r1).len(), 0);
    // different number of replicas
    let c = cmp(&r1, &build(7, Axis::X));
    assert_eq!(c.len(), 1, "{c}");
    assert!(c.tests.contains_key("replicaNReplicas"));
    // different axis
    let c = cmp(&r1, &build(8, Axis::Y));
    assert_eq!(c.len(), 1, "{c}");
    assert!(c.tests.contains_key("replicaAxis"));
}

/// `tests/compare/ComparisonDivisionVolume.py` and
/// `tests/compare/ComparisonParameterisedVolume.py`: both scripts so far
/// only compare two predefined materials ("TBC" in pyg4ometry).
#[test]
fn comparison_division_and_parameterised_volume() {
    let mut r = Registry::new();
    r.nist("G4_Galactic");
    let tests = Tests::default();
    let c = Comparator::new(&r, &r, &tests).materials("G4_Galactic", "G4_Galactic", "").unwrap();
    assert_eq!(c.len(), 0, "{c}");
}

/// `tests/geant4/T700_ComparisonMaterial.py`
#[test]
fn comparison_material() {
    let mut r = Registry::new();
    let tests = Tests::default();
    r.nist("G4_Galactic");
    r.nist("G4_Fe");
    r.add_material(Material::single_element("iron", 26.0, 55.8452, 7.874)).unwrap();
    r.add_element(Element::simple("nitrogen", "N", 7, 14.01)).unwrap();
    r.add_element(Element::simple("oxygen", "O", 8, 16.0)).unwrap();
    r.add_element(Element::simple("argon", "Ar", 18, 40.0)).unwrap();
    r.add_element(Element::simple("hydrogen", "H", 1, 1.01)).unwrap();
    r.add_material(Material::mass_fractions("air", 1.290e-3, &[("nitrogen", 0.7), ("oxygen", 0.3)])).unwrap();
    r.add_material(Material::mass_fractions("air2", 1.291e-3, &[("nitrogen", 0.7), ("oxygen", 0.3)])).unwrap();
    r.add_material(Material::mass_fractions("air3", 1.291e-3, &[("nitrogen", 0.701), ("oxygen", 0.299)])).unwrap();
    r.add_material(Material::mass_fractions("air4", 1.291e-3, &[("nitrogen", 0.7), ("oxygen", 0.299), ("argon", 0.001)])).unwrap();
    r.add_material(Material::n_atoms("water", 1.0, &[("hydrogen", 2.0), ("oxygen", 1.0)])).unwrap();
    r.add_material(Material::n_atoms("water2", 1.0, &[("hydrogen", 3.0), ("oxygen", 1.0)])).unwrap();

    let m = |a: &str, b: &str, t: &Tests| Comparator::new(&r, &r, t).materials(a, b, "").unwrap();
    assert_eq!(m("G4_Galactic", "G4_Galactic", &tests).len(), 0);
    assert!(!m("G4_Galactic", "G4_Fe", &tests).is_empty());
    assert!(!m("G4_Galactic", "iron", &tests).is_empty());
    assert_eq!(m("iron", "iron", &tests).len(), 0);
    assert_eq!(m("air", "air", &tests).len(), 0);
    assert!(!m("air", "iron", &tests).is_empty());
    // different density
    assert!(!m("air", "air2", &tests).get("materialDensity").is_empty());
    // different mass fraction
    assert!(!m("air2", "air3", &tests).get("materialComponentMassFraction").is_empty());
    // different number of components
    assert!(!m("air3", "air4", &tests).get("materialNComponents").is_empty());
    assert_eq!(m("water", "water", &tests).len(), 0);
    // natoms vs mass fraction
    assert!(!m("air3", "water", &tests).get("materialComponentType").is_empty());
    let mut t2 = Tests::default();
    t2.material_composition_type = false;
    let c = m("air3", "water", &t2);
    assert!(c.get("materialComponentType").is_empty());
    assert!(!c.is_empty()); // names, density
    // n atoms difference
    assert!(!m("water", "water2", &tests).get("materialComponentNAtoms").is_empty());
}

/// `compare.gdmlFiles` / `compare.geometry` on whole files.
#[test]
fn comparison_gdml_files() {
    let f = common::data("full.gdml");
    let tests = Tests::default();
    let c = compare::gdml_files(&f, &f, &tests, false).unwrap();
    assert_eq!(c.len(), 0, "{c}");
    let c = compare::gdml_files(&f, &f, &tests, true).unwrap();
    assert!(!c.is_empty());
    assert_eq!(c.result, TestResult::Passed);
    assert_eq!(c.n_failed(), 0);

    // modify a placement in a copy
    let r = gdml::read_file(&f).unwrap();
    let mut o = r.clone();
    let w = o.world_volume().unwrap().to_string();
    let lv = o.logical_volumes.get_mut(&w).unwrap();
    let PvKind::Placement { placement, .. } = &mut lv.daughters[0].kind else { panic!() };
    placement.position = Some(VecRef::inline(1, 2, 3, "m"));
    let c = compare::geometry(&r, &w, &o, &w, &tests, false).unwrap();
    assert!(!c.get("position").is_empty(), "{c}");
    assert_eq!(c.result, TestResult::Failed);
}

#[test]
fn tests_selection() {
    let mut t = Tests::default();
    assert_eq!(t.len(), 14);
    assert!(Tests::only(&["nDaughters"]).unwrap().n_daughters);
    assert_eq!(Tests::only(&["nDaughters", "shapeArea"]).unwrap().len(), 2);
    assert!(t.set("notATest", false).is_err());
    t.set("names", false).unwrap();
    assert!(!t.names);
    assert_eq!(compare::strip_pointer("abc0x1234567def0x12"), "abcdef0x12");
    assert_eq!(TestResult::NotTested | TestResult::NotTested, TestResult::NotTested);
    assert_eq!(TestResult::NotTested | TestResult::Passed, TestResult::Passed);
    assert_eq!(TestResult::Failed | TestResult::Passed, TestResult::Failed);
}
