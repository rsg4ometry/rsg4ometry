//! Ports of pyg4ometry's smaller FLUKA test files:
//! `test_FlukaBoxRotation.py`, `test_FlukaEllipticalTubeSize.py`,
//! `test_FlukaLengthSafety.py`, `test_FlukaMaterialOrder.py` and
//! `test_FlukaMinimiseSolids.py`. Bodies are built in mm, as with
//! pyg4ometry's Python API.

mod common;
use common::{place_in_world, std_world};
use rsg4ometry::fluka::{self, Body, FlukaMaterial, FlukaRegistry, FractionType, Region, Zone};
use rsg4ometry::material::MaterialKind;
use rsg4ometry::math::v3;
use rsg4ometry::*;

fn splat(v: f64) -> Vec3 {
    Vec3::new(v, v, v)
}

const LENGTH_SAFETY: f64 = 1e-6;

fn approx(a: Vec3, b: Vec3, tol: f64) -> bool {
    (a - b).length() <= tol
}

fn add_region(f: &mut FlukaRegistry, name: &str, bodies: &[(&str, Body)], material: &str) {
    let mut z = Zone::new();
    for (n, b) in bodies {
        f.add_body(n, b.clone()).unwrap();
        z = z.plus(n);
    }
    f.add_region(Region::new(name).with_zone(z)).unwrap();
    f.assign_material(material, name);
}

/// Extent of the converted regions (the world's daughters).
fn converted_extent(f: &FlukaRegistry) -> (Vec3, Vec3) {
    let g = fluka::to_geant4(f, &Default::default()).unwrap().model;
    analysis::lv_extent(&g, g.world.as_ref().unwrap(), false).unwrap().unwrap()
}

// ---------- test_FlukaBoxRotation.py ----------

#[test]
fn box_rotated_edges_geant4_extent() {
    // a 10 x 2 x 1 box turned 30 deg about z: the converted solid covers
    // the turned box, not an axis-aligned one
    for left_handed in [false, true] {
        let (c, s) = ((30f64).to_radians().cos(), (30f64).to_radians().sin());
        let v = if left_handed { v3(0.0, 0.0, 1.0) } else { Vec3::ZERO };
        let (e1, e2) = (v3(10.0 * c, 10.0 * s, 0.0), v3(-2.0 * s, 2.0 * c, 0.0));
        let e3 = if left_handed { v3(0.0, 0.0, -1.0) } else { v3(0.0, 0.0, 1.0) };
        let mut f = FlukaRegistry::new();
        add_region(&mut f, "REG", &[("B", Body::Box { v, h1: e1, h2: e2, h3: e3 })], "COPPER");
        let (lo, hi) = converted_extent(&f);
        let corners: Vec<Vec3> = (0..8).map(|k| v + e1 * (k & 1) as f64 + e2 * ((k >> 1) & 1) as f64 + e3 * ((k >> 2) & 1) as f64).collect();
        let clo = corners.iter().fold(Vec3::new(f64::MAX, f64::MAX, f64::MAX), |a, p| a.min(*p));
        let chi = corners.iter().fold(Vec3::new(f64::MIN, f64::MIN, f64::MIN), |a, p| a.max(*p));
        // tolerance for the length safety of the conversion
        assert!(approx(lo, clo, 1e-5) && approx(hi, chi, 1e-5), "left handed {left_handed}: {lo:?} {hi:?} vs {clo:?} {chi:?}");
    }
}

#[test]
fn box_rotation_is_proper() {
    // left-handed edges still give a rotation, not a reflection
    let b = Body::Box { v: Vec3::ZERO, h1: v3(0.0, 0.0, 10.0), h2: v3(0.0, 10.0, 0.0), h3: v3(10.0, 0.0, 0.0) };
    let mut reg = Registry::new();
    let frame = b.to_geant4("B", &mut reg, None, 1e4, 48).unwrap();
    assert!((frame.m.det() - 1.0).abs() < 1e-12);
    // the placed box solid covers the 10 mm cube from the origin
    let m = mesh::Mesher::new(&reg).solid("B").unwrap();
    let (lo, hi) = mesh::Mesh::from_csg(&m).transformed(&frame).bounding_box().unwrap();
    assert!(approx(lo, Vec3::ZERO, 1e-9) && approx(hi, splat(10.0), 1e-9), "{lo:?} {hi:?}");
}

// ---------- test_FlukaEllipticalTubeSize.py ----------

#[test]
fn infinite_elliptical_cylinder_geant4_size() {
    // the Geant4 solid takes semi-axes: the converted size matches the
    // FLUKA semi-axes, not twice them
    for (body, transverse) in [
        (Body::Xec { y: 0.0, z: 0.0, ly: 10.0, lz: 5.0 }, (1, 2)),
        (Body::Yec { z: 0.0, x: 0.0, lz: 10.0, lx: 5.0 }, (2, 0)),
        (Body::Zec { x: 0.0, y: 0.0, lx: 10.0, ly: 5.0 }, (0, 1)),
    ] {
        let mut reg = Registry::new();
        let frame = body.to_geant4("EC", &mut reg, None, 1e4, 48).unwrap();
        let m = mesh::Mesh::from_csg(&mesh::Mesher::new(&reg).solid("EC").unwrap());
        let (_, hi) = m.transformed(&math::Affine::new(frame.m, Vec3::ZERO)).bounding_box().unwrap();
        let hi = hi.to_array();
        assert!((hi[transverse.0] - 10.0).abs() < 1e-9 && (hi[transverse.1] - 5.0).abs() < 1e-9, "{}: {hi:?}", body.type_name());
    }
}

fn rec() -> Body {
    Body::Rec { v: Vec3::ZERO, h: v3(0.0, 0.0, 20.0), r1: v3(10.0, 0.0, 0.0), r2: v3(0.0, 5.0, 0.0) }
}

#[test]
fn rec_geant4_size() {
    let mut reg = Registry::new();
    let frame = rec().to_geant4("R", &mut reg, None, 1e4, 48).unwrap();
    let m = mesh::Mesh::from_csg(&mesh::Mesher::new(&reg).solid("R").unwrap());
    let (lo, hi) = m.bounding_box().unwrap();
    assert!(approx(lo, v3(-10.0, -5.0, -10.0), 1e-9) && approx(hi, v3(10.0, 5.0, 10.0), 1e-9), "{lo:?} {hi:?}");
    assert!(approx(frame.t, v3(0.0, 0.0, 10.0), 1e-12));
}

#[test]
fn rec_region_geant4_extent() {
    let mut f = FlukaRegistry::new();
    add_region(&mut f, "REG", &[("R", rec())], "COPPER");
    let (lo, hi) = converted_extent(&f);
    assert!(approx(lo, v3(-10.0, -5.0, 0.0), 1e-5) && approx(hi, v3(10.0, 5.0, 20.0), 1e-5), "{lo:?} {hi:?}");
}

#[test]
fn geant4_elliptical_tube_to_fluka_rec() {
    // semi-axes 10 and 25 mm, half length 20 mm: a REC with semi-axes 1
    // and 2.5 cm, 4 cm high, centred on the origin
    let mut reg = Registry::new();
    std_world(&mut reg);
    reg.add_solid(Solid::new("es", solid::SolidKind::EllipticalTube { dx: 10.0.into(), dy: 25.0.into(), dz: 20.0.into() })).unwrap();
    place_in_world(&mut reg, "es", "G4_Fe", "el", "ep");
    let f = fluka::from_geant4(&reg, &Default::default()).unwrap().model;
    let recs: Vec<_> = f.bodies.values().filter_map(|b| match b.body {
        Body::Rec { v, h, r1, r2 } => Some((v, h, r1, r2)),
        _ => None,
    }).collect();
    assert_eq!(recs.len(), 1);
    let (v, h, r1, r2) = recs[0];
    let (a, b) = (r1.length().min(r2.length()), r1.length().max(r2.length()));
    assert!((a - 10.0).abs() < 1e-9 && (b - 25.0).abs() < 1e-9 && (h.length() - 40.0).abs() < 1e-9);
    assert!(approx(v + h * 0.5, Vec3::ZERO, 1e-9));
}

// ---------- test_FlukaLengthSafety.py ----------

#[test]
fn rpp_length_safety_scales_about_its_centre() {
    // every face moves outwards (expanded) or inwards (shrunk) by the
    // safety: the box changes size but does not move
    let (min, max) = (v3(-10.0, -30.0, -50.0), v3(20.0, 40.0, 60.0));
    let rpp = Body::Rpp { min, max };
    for sign in [1.0, -1.0] {
        let Body::Rpp { min: lo, max: hi } = rpp.grown(sign * LENGTH_SAFETY) else { panic!() };
        assert!(approx(lo, min - splat(sign * LENGTH_SAFETY), 1e-12));
        assert!(approx(hi, max + splat(sign * LENGTH_SAFETY), 1e-12));
    }
}

// ---------- test_FlukaMaterialOrder.py ----------

fn box_region(f: &mut FlukaRegistry, material: &str, name: &str) {
    add_region(f, name, &[(&format!("{name}BOX"), Body::Rpp { min: Vec3::ZERO, max: splat(10.0) })], material);
}

fn components(g: &Registry, lv: &str) -> Vec<String> {
    let m = &g.materials[&g.logical_volumes[lv].material];
    match &m.kind {
        MaterialKind::Mixture(c) => c.iter().map(|c| c.reference.clone()).collect(),
        k => panic!("{lv}: {k:?}"),
    }
}

fn deuter() -> FlukaMaterial {
    FlukaMaterial::Element { name: "DEUTER".into(), z: 1.0, atomic_mass: None, density: 0.169, mass_number: Some(2.0) }
}

#[test]
fn redefined_builtin_compound_of_later_element() {
    // WATER redefined from a user element and a builtin one
    let mut f = FlukaRegistry::new();
    f.add_material(deuter());
    f.add_material(FlukaMaterial::Compound { name: "WATER".into(), density: 1.1, fractions: vec![("DEUTER".into(), 2.0), ("OXYGEN".into(), 1.0)], fraction_type: FractionType::Atomic });
    box_region(&mut f, "WATER", "REG");
    let g = fluka::to_geant4(&f, &Default::default()).unwrap().model;
    assert_eq!(components(&g, "REG_lv").len(), 2);
    assert!((g.material_density(&g.logical_volumes["REG_lv"].material).unwrap() - 1.1).abs() < 1e-12);
}

#[test]
fn redefined_builtin_compound_of_later_element_from_file() {
    let text = "TITLE
Heavy water
FREE
GEOBEGIN, , , , , , , COMBNAME
0 0
RPP BOX 0 1 0 1 0 1
END
REG 5 +BOX
END
GEOEND
MATERIAL, 1., 2.014, 0.169, , , 2., DEUTER
MATERIAL, , , 1.1, , , , WATER
COMPOUND, 2.0, DEUTER, 1.0, OXYGEN, , , WATER
ASSIGNMA, WATER, REG
STOP
";
    let f = fluka::read_str(text).unwrap();
    let g = fluka::to_geant4(&f, &Default::default()).unwrap().model;
    assert_eq!(components(&g, "REG_lv").len(), 2);
}

#[test]
fn redefined_builtin_compound_of_later_compound() {
    let mut f = FlukaRegistry::new();
    f.add_material(deuter());
    f.add_material(FlukaMaterial::Compound { name: "HEAVYH2O".into(), density: 1.1, fractions: vec![("DEUTER".into(), 2.0), ("OXYGEN".into(), 1.0)], fraction_type: FractionType::Atomic });
    f.add_material(FlukaMaterial::Compound { name: "WATER".into(), density: 1.05, fractions: vec![("HEAVYH2O".into(), 1.0)], fraction_type: FractionType::Mass });
    box_region(&mut f, "WATER", "REG");
    let g = fluka::to_geant4(&f, &Default::default()).unwrap().model;
    assert_eq!(components(&g, "REG_lv").len(), 1);
}

#[test]
fn redefined_builtin_used_by_earlier_compound() {
    // a compound of the builtin CARBON, then CARBON redefined: the
    // compound part and a region using CARBON both get the redefinition
    let mut f = FlukaRegistry::new();
    f.add_material(FlukaMaterial::Compound { name: "MIX".into(), density: 1.5, fractions: vec![("CARBON".into(), 1.0), ("OXYGEN".into(), 1.0)], fraction_type: FractionType::Mass });
    f.add_material(FlukaMaterial::Element { name: "CARBON".into(), z: 6.0, atomic_mass: None, density: 2.0, mass_number: None });
    box_region(&mut f, "MIX", "MIXREG");
    box_region(&mut f, "CARBON", "CREG");
    let g = fluka::to_geant4(&f, &Default::default()).unwrap().model;
    let carbon = &g.logical_volumes["CREG_lv"].material;
    // the user material (rsg4ometry names it `CARBON_mat`), not G4_C
    assert!(carbon.starts_with("CARBON"), "{carbon}");
    assert!((g.material_density(carbon).unwrap() - 2.0).abs() < 1e-12);
    assert!(components(&g, "MIXREG_lv").contains(carbon));
}

// ---------- test_FlukaMinimiseSolids.py ----------

#[test]
fn body_only_in_null_region_with_several_regions() {
    // a null region (intersection of disjoint boxes) is dropped and its
    // bodies, used by no converted region, are harmless
    let rpp = |x0: f64, x1: f64| Body::Rpp { min: v3(x0, -10.0, -10.0), max: v3(x1, 10.0, 10.0) };
    let mut f = FlukaRegistry::new();
    add_region(&mut f, "REG1", &[("BOX1", rpp(-10.0, 0.0))], "COPPER");
    add_region(&mut f, "REG2", &[("BOX2", rpp(0.0, 10.0))], "COPPER");
    add_region(&mut f, "NULLREG", &[("NULLA", rpp(20.0, 30.0)), ("NULLB", rpp(40.0, 50.0))], "COPPER");
    let g = fluka::to_geant4(&f, &fluka::FlukaToG4Options { minimise: true, ..Default::default() }).unwrap().model;
    let mut d: Vec<_> = g.logical_volumes[g.world.as_ref().unwrap()].daughters.iter().map(|p| p.volume.clone()).collect();
    d.sort();
    assert_eq!(d, ["REG1_lv", "REG2_lv"]);
}

#[test]
fn world_encloses_regions_far_from_origin() {
    // a region about 100 m from the origin
    let mut f = FlukaRegistry::new();
    add_region(&mut f, "FARREG", &[("FAR", Body::Rpp { min: v3(0.0, -200.0, 100000.0), max: v3(100.0, 0.0, 101000.0) })], "COPPER");
    let g = fluka::to_geant4(&f, &Default::default()).unwrap().model;
    let (lo, hi) = analysis::lv_extent(&g, g.world.as_ref().unwrap(), true).unwrap().unwrap();
    assert!(lo.x < 0.0 && lo.y < -200.0 && lo.z < 100000.0, "{lo:?}");
    assert!(hi.x > 100.0 && hi.y > 0.0 && hi.z > 101000.0, "{hi:?}");
}
