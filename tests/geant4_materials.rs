//! Ports of pyg4ometry's material tests T201–T205
//! (`tests/geant4/T201_Materials.py` ... `T205_NIST_Material.py`).

mod common;
use common::*;
use rsg4ometry::*;

/// World `wl` (box `ws` of `w` mm, material `wm`) holding box `bs`
/// (`bx`=`by`=`bz`=10) of material `bm` as `b_pv1`.
fn box_in_world(r: &mut Registry, w: &str, wm: &str, bm: &str) {
    for n in ["wx", "wy", "wz"] {
        r.add_constant(n, w).unwrap();
    }
    for n in ["bx", "by", "bz"] {
        r.add_constant(n, "10").unwrap();
    }
    r.add_solid(Solid::box_("ws", "wx", "wy", "wz")).unwrap();
    r.add_solid(Solid::box_("bs", "bx", "by", "bz")).unwrap();
    for m in [wm, bm] {
        if m.starts_with("G4_") {
            r.ensure_nist_material(m);
        }
    }
    r.add_logical_volume(LogicalVolume::new("wl", "ws", wm)).unwrap();
    r.add_logical_volume(LogicalVolume::new("bl", "bs", bm)).unwrap();
    r.add_daughter("wl", PhysicalVolume::new("b_pv1", "bl", Placement::new())).unwrap();
    r.set_world("wl");
}

fn air(r: &mut Registry, n: &str, o: &str) {
    r.add_element(Element::simple(n, "N", 7, 14.01)).unwrap();
    r.add_element(Element::simple(o, "O", 8, 16.0)).unwrap();
}

/// `T201_Materials`: predefined, single element, compound by mass
/// fraction and by atoms, mixture of materials, isotopes, plus pressure /
/// temperature and state.
#[test]
fn t201_materials() {
    // MaterialPredefined
    let mut r = Registry::new();
    box_in_world(&mut r, "100", "G4_Galactic", "G4_Fe");
    check_gdml(&r, "T201_MaterialPredefined.gdml", Some("T201_MaterialPredefined.gdml"));
    // a predefined name must be a NIST material
    assert!(nist::lookup("G4_Fe").is_some());
    assert!(nist::lookup("G4_NotAMaterial").is_none());

    // MaterialSingleElement
    let mut r = Registry::new();
    r.add_material(Material::single_element("galactic", 1.0, 1.008, 1e-25)).unwrap();
    r.add_material(Material::single_element("iron", 26.0, 55.8452, 7.874)).unwrap();
    box_in_world(&mut r, "100", "galactic", "iron");
    check_gdml(&r, "T201_MaterialSingleElement.gdml", Some("T201_MaterialSingleElement.gdml"));
    assert!((r.material_density("iron").unwrap() - 7.874).abs() < 1e-12);

    // MaterialCompoundMassFraction
    let mut r = Registry::new();
    air(&mut r, "nitrogen", "oxygen");
    r.add_material(Material::mass_fractions("air", 1.290e-3, &[("nitrogen", 0.7), ("oxygen", 0.3)])).unwrap();
    r.add_material(Material::single_element("iron", 26.0, 55.8452, 7.874)).unwrap();
    box_in_world(&mut r, "100", "air", "iron");
    check_gdml(&r, "T201_MaterialCompoundMassFraction.gdml", Some("T201_MaterialCompoundMassFraction.gdml"));

    // MaterialCompoundAtoms
    let mut r = Registry::new();
    r.add_element(Element::simple("hydrogen", "H", 1, 1.01)).unwrap();
    r.add_element(Element::simple("oxygen", "O", 8, 16.0)).unwrap();
    r.add_material(Material::n_atoms("water", 1.0, &[("hydrogen", 2.0), ("oxygen", 1.0)])).unwrap();
    box_in_world(&mut r, "100", "G4_Galactic", "water");
    check_gdml(&r, "T201_MaterialCompoundNumberAtoms.gdml", Some("T201_MaterialCompoundNumberAtoms.gdml"));

    // MaterialMixture
    let mut r = Registry::new();
    r.ensure_nist_material("G4_Cu");
    r.ensure_nist_material("G4_Zn");
    r.add_material(Material::mass_fractions("YellowBrass_C26800", 8.14, &[("G4_Cu", 0.67), ("G4_Zn", 0.33)])).unwrap();
    box_in_world(&mut r, "100", "G4_Galactic", "YellowBrass_C26800");
    check_gdml(&r, "T201_MaterialMixture.gdml", Some("T201_MaterialMixture.gdml"));

    // MaterialIsotopes
    let mut r = Registry::new();
    r.add_isotope(Isotope::new("U235", 92, 235, 235.044)).unwrap();
    r.add_isotope(Isotope::new("U238", 92, 238, 238.051)).unwrap();
    r.add_element(Element::from_isotopes("uranium", "U", vec![("U235".into(), 0.00716.into()), ("U238".into(), 0.99284.into())])).unwrap();
    r.add_material(Material::mass_fractions("natural_uranium", 19.1, &[("uranium", 1.0)])).unwrap();
    box_in_world(&mut r, "100", "G4_Galactic", "natural_uranium");
    check_gdml(&r, "T201_MaterialIsotopes.gdml", Some("T201_MaterialIsotopes.gdml"));

    // MaterialPressureTemperature
    let mut r = Registry::new();
    air(&mut r, "nitrogen", "oxygen");
    let mut a = Material::mass_fractions("air", 1.290e-3, &[("nitrogen", 0.7), ("oxygen", 0.3)]);
    a.pressure = Some(Quantity::new(1100, "pascal"));
    a.temperature = Some(Quantity::new(293.15, "K"));
    r.add_material(a).unwrap();
    r.add_material(Material::single_element("iron", 26.0, 55.8452, 7.874)).unwrap();
    box_in_world(&mut r, "100", "air", "iron");
    let back = check_gdml(&r, "T201_MaterialPressureTemperature.gdml", None);
    let m = &back.materials["air"];
    let t = m.temperature.as_ref().unwrap();
    assert_eq!((back.eval(&t.value).unwrap(), t.unit.as_str()), (293.15, "K"));
    let p = m.pressure.as_ref().unwrap();
    assert_eq!((back.eval(&p.value).unwrap(), p.unit.as_str()), (1100.0, "pascal"));

    // MaterialState
    let mut r = Registry::new();
    air(&mut r, "nitrogen", "oxygen");
    let mut a = Material::mass_fractions("air", 1.290e-3, &[("nitrogen", 0.7), ("oxygen", 0.3)]);
    a.state = Some("liquid".into());
    r.add_material(a).unwrap();
    r.add_material(Material::single_element("iron", 26.0, 55.8452, 7.874)).unwrap();
    box_in_world(&mut r, "100", "air", "iron");
    let back = check_gdml(&r, "T201_MaterialState.gdml", None);
    assert_eq!(back.materials["air"].state.as_deref(), Some("liquid"));
}

/// `T202_OpticalSurface`: material properties, skin and border surfaces.
#[test]
fn t202_optical_surface() {
    let mut r = Registry::new();
    for (n, v) in [("wx", "150"), ("wy", "150"), ("wz", "150"), ("ox", "100"), ("oy", "100"), ("oz", "100"), ("tx", "50"), ("ty", "50"), ("tz", "50")]
        .into_iter()
        .chain([("bx", "10"), ("by", "10"), ("bz", "10")])
    {
        r.add_constant(n, v).unwrap();
    }
    r.ensure_nist_material("G4_Galactic");
    r.add_element(Element::simple("Nitrogen", "N", 7, 14.01)).unwrap();
    r.add_element(Element::simple("Hydrogen", "H", 1, 1.01)).unwrap();
    r.add_element(Element::simple("Oxygen", "O", 8, 16.0)).unwrap();
    let energies = [2.034e-03, 2.068e-03, 2.103e-03, 2.139e-03];
    // addVecProperty: matrix <material>_<property>, energies in eV
    let vec_prop = |r: &mut Registry, m: &mut Material, p: &str, vals: [f64; 4], vunit: &str| {
        let name = format!("{}_{p}", m.name);
        let mut v = Vec::new();
        for (e, x) in energies.iter().zip(vals) {
            v.push(Expr::from(format!("{e}*eV").as_str()));
            v.push(if vunit.is_empty() { Expr::from(x) } else { Expr::from(format!("{x}*{vunit}").as_str()) });
        }
        r.add_matrix(&name, 2, v).unwrap();
        m.add_property(p, &name);
    };
    let mut air = Material::mass_fractions("Air", 1.290e-3, &[("Nitrogen", 0.7), ("Oxygen", 0.3)]);
    vec_prop(&mut r, &mut air, "RINDEX", [1.0, 1.0, 1.0, 1.0], "");
    let mut water = Material::mass_fractions("Water", 1.0, &[("Hydrogen", 0.112), ("Oxygen", 0.888)]);
    vec_prop(&mut r, &mut water, "RINDEX", [1.3435, 1.344, 1.3445, 1.345], "");
    vec_prop(&mut r, &mut water, "ABSLENGTH", [3448.0, 4082.0, 6329.0, 9174.0], "m");
    // addConstProperty
    r.add_matrix("Water_YIELDRATIO", 1, vec![0.8.into()]).unwrap();
    water.add_property("YIELDRATIO", "Water_YIELDRATIO");
    r.add_material(air).unwrap();
    r.add_material(water).unwrap();

    r.add_solid(Solid::box_("ws", "wx", "wy", "wz")).unwrap();
    r.add_solid(Solid::box_("bigbox", "ox", "oy", "oz")).unwrap();
    r.add_solid(Solid::box_("tank", "tx", "ty", "tz")).unwrap();
    r.add_solid(Solid::box_("bubble", "bx", "by", "bz")).unwrap();
    r.add_optical_surface(OpticalSurface::new("AirSurface", "0", "0", "1", 1.0)).unwrap();
    r.add_optical_surface(OpticalSurface::new("WaterSurface", "1", "3", "1", 0.0)).unwrap();
    r.add_logical_volume(LogicalVolume::new("wl", "ws", "G4_Galactic")).unwrap();
    r.add_logical_volume(LogicalVolume::new("bigbox_logical", "bigbox", "G4_Galactic")).unwrap();
    r.add_logical_volume(LogicalVolume::new("tank_logical", "tank", "Water")).unwrap();
    r.add_logical_volume(LogicalVolume::new("bubble_logical", "bubble", "Air")).unwrap();
    r.pv([0.0; 3], [0.0; 3], "bigbox_logical", "bigbox_pv", "wl");
    r.pv([0.0; 3], [0.0; 3], "tank_logical", "tank_pv1", "bigbox_logical");
    r.pv([0.0; 3], [0.0, 2.5, 0.0], "bubble_logical", "bubble_pv1", "tank_logical");
    r.add_skin_surface(SkinSurface { name: "AirSurface".into(), surface_property: "AirSurface".into(), volume: "bubble_logical".into() });
    r.add_border_surface(BorderSurface {
        name: "WaterSurface".into(),
        surface_property: "WaterSurface".into(),
        pv1: "bubble_pv1".into(),
        pv2: "bigbox_pv".into(),
    });
    r.set_world("wl");
    let back = check_gdml(&r, "T202_Optical.gdml", Some("T202_Optical.gdml"));
    assert_eq!(back.skin_surfaces.len(), 1);
    assert_eq!(back.border_surfaces.len(), 1);
    assert_eq!(back.materials["Water"].properties.len(), 3);
}

/// `T203_MaterialsRegistry`: every kind of material in one registry,
/// including a mixture of mixtures.
#[test]
fn t203_materials_registry() {
    let mut r = Registry::new();
    r.ensure_nist_material("G4_Fe");
    r.add_material(Material::single_element("iron", 26.0, 55.8452, 7.874)).unwrap();
    air(&mut r, "nitrogen", "oxygen");
    r.add_material(Material::mass_fractions("air", 1.290e-3, &[("nitrogen", 0.7), ("oxygen", 0.3)])).unwrap();
    r.add_element(Element::simple("hydrogen", "H", 1, 1.01)).unwrap();
    r.add_material(Material::n_atoms("water", 1.0, &[("hydrogen", 2.0), ("oxygen", 1.0)])).unwrap();
    r.ensure_nist_material("G4_Cu");
    r.ensure_nist_material("G4_Zn");
    r.add_material(Material::mass_fractions("YellowBrass_C26800", 8.14, &[("G4_Cu", 0.67), ("G4_Zn", 0.33)])).unwrap();
    r.add_isotope(Isotope::new("U235", 92, 235, 235.044)).unwrap();
    r.add_isotope(Isotope::new("U238", 92, 238, 238.051)).unwrap();
    r.add_element(Element::from_isotopes("uranium", "U", vec![("U235".into(), 0.00716.into()), ("U238".into(), 0.99284.into())])).unwrap();
    r.add_material(Material::mass_fractions("natural_uranium", 19.1, &[("uranium", 1.0)])).unwrap();
    r.add_material(Material::mass_fractions("RadioactiveBrass", 8.14, &[("YellowBrass_C26800", 0.99), ("natural_uranium", 0.01)])).unwrap();
    nist_world(&mut r, "G4_Fe");
    let placed = [
        ("iron", [0.0, 40.0, 0.0]),
        ("water", [0.0, 0.0, 40.0]),
        ("YellowBrass_C26800", [20.0, 20.0, 20.0]),
        ("natural_uranium", [-20.0, -20.0, -20.0]),
        ("RadioactiveBrass", [-40.0, 0.0, 0.0]),
    ];
    for (i, (m, p)) in placed.iter().enumerate() {
        let lv = format!("bl{}", i + 2);
        r.add_logical_volume(LogicalVolume::new(&lv, "bs", m)).unwrap();
        r.pv([0.0; 3], *p, &lv, &format!("b_pv{}", i + 2), "wl");
    }
    // dependency order: components before the materials using them
    let order = r.ordered_materials();
    assert!(!order.is_empty());
    let pos = |n: &str| order.iter().position(|m| *m == n).unwrap();
    assert!(pos("YellowBrass_C26800") < pos("RadioactiveBrass"));
    assert!(pos("natural_uranium") < pos("RadioactiveBrass"));
    check_gdml(&r, "T203_MaterialsRegistry.gdml", Some("T203_MaterialsRegistry.gdml"));
}

/// World of 500 mm with a 10 mm box `bs` in `bl1` at x = 40 (T204, T205).
fn nist_world(r: &mut Registry, bm: &str) {
    for n in ["wx", "wy", "wz"] {
        r.add_constant(n, "500").unwrap();
    }
    r.ensure_nist_material("G4_Galactic");
    r.add_solid(Solid::box_("ws", "wx", "wy", "wz")).unwrap();
    r.add_solid(Solid::box_("bs", 10, 10, 10)).unwrap();
    r.add_logical_volume(LogicalVolume::new("wl", "ws", "G4_Galactic")).unwrap();
    r.add_logical_volume(LogicalVolume::new("bl1", "bs", bm)).unwrap();
    r.pv([0.0; 3], [40.0, 0.0, 0.0], "bl1", "b_pv1", "wl");
    r.set_world("wl");
}

/// `T204_NIST_Element`: an element expanded from the NIST database.
#[test]
fn t204_nist_element() {
    let mut r = Registry::new();
    let m = r.add_nist_material("G4_H").unwrap();
    assert_eq!(m, "Material_G4_H");
    nist_world(&mut r, "Material_G4_H");
    assert!(!r.ordered_materials().is_empty());
    assert_eq!(r.isotopes.len(), 2);
    assert_eq!(r.materials["Material_G4_H"].state.as_deref(), Some("gas"));
    check_gdml(&r, "T204_NIST_Element.gdml", Some("T204_NIST_Element.gdml"));
}

/// `T205_NIST_Material`: a compound expanded from the NIST database.
#[test]
fn t205_nist_material() {
    let mut r = Registry::new();
    let m = r.add_nist_material("G4_CONCRETE").unwrap();
    assert_eq!(m, "G4_CONCRETE");
    nist_world(&mut r, "G4_CONCRETE");
    let MaterialKind::Mixture(c) = &r.materials["G4_CONCRETE"].kind else { panic!() };
    assert_eq!(c.len(), 10);
    let sum: f64 = c.iter().map(|x| r.eval(&x.amount).unwrap()).sum();
    assert!((sum - 1.0).abs() < 1e-5, "{sum}");
    // single-isotope elements become simple elements (Na)
    assert!(r.elements.contains_key("G4_Na"));
    check_gdml(&r, "T205_NIST_Material.gdml", Some("T205_NIST_Element.gdml"));
    // expanding again reuses the definitions
    r.add_nist_material("G4_CONCRETE").unwrap();
    r.add_nist_material("G4_WATER").unwrap();
    assert!(r.elements.contains_key("G4_H"));
}
