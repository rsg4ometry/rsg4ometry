use rsg4ometry::analysis::{self, OverlapKind, OverlapOptions};
use rsg4ometry::mesh::MeshOptions;
use rsg4ometry::*;
use std::path::Path;

fn data(name: &str) -> std::path::PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data").join(name)
}

fn scratch(name: &str) -> std::path::PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR"));
    d.join(name)
}

#[test]
fn read_full_file() {
    let r = gdml::read_file(data("full.gdml")).unwrap();
    assert_eq!(r.world.as_deref(), Some("world_lv"));
    assert_eq!(r.value_of("wsize").unwrap(), 2000.0);
    assert_eq!(r.value_of("thick").unwrap(), 10.0);
    assert_eq!(r.value_of("half").unwrap(), 5.0);
    // external file merged with renaming of clashing names
    assert!(r.logical_volumes.contains_key("sub_world"));
    assert!(r.logical_volumes.contains_key("box_lv_1"));
    assert!(r.solids.contains_key("box_s_1"));
    assert!(r.defines.contains_key("bsize_1"));
    assert_eq!(r.solids["box_s_1"].kind.simple_gdml().unwrap().1[0].1.as_str(), "bsize_1");
    // NIST materials referenced only by name are registered
    assert!(r.materials["G4_Pb"].is_nist());
    assert_eq!(r.skin_surfaces.len(), 1);
    assert_eq!(r.border_surfaces.len(), 1);
    assert_eq!(r.user_info[0].children.len(), 1);
    let st = r.stats();
    assert_eq!(st.solid_types["Box"], 8);
}

#[test]
fn roundtrip() {
    let r1 = gdml::read_file(data("full.gdml")).unwrap();
    let s1 = gdml::write_string(&r1).unwrap();
    let out = scratch("roundtrip.gdml");
    std::fs::write(&out, &s1).unwrap();
    let r2 = gdml::read_file(&out).unwrap();
    assert_eq!(r1.defines.len(), r2.defines.len());
    assert_eq!(r1.solids, r2.solids);
    for (k, m) in &r1.materials {
        assert_eq!(Some(m), r2.materials.get(k), "material {k}");
    }
    assert_eq!(r1.elements, r2.elements);
    assert_eq!(r1.isotopes, r2.isotopes);
    assert_eq!(r1.optical_surfaces, r2.optical_surfaces);
    assert_eq!(r1.skin_surfaces, r2.skin_surfaces);
    assert_eq!(r1.border_surfaces, r2.border_surfaces);
    assert_eq!(r1.user_info, r2.user_info);
    assert_eq!(r1.logical_volumes.len(), r2.logical_volumes.len());
    for (k, lv) in &r1.logical_volumes {
        let lv2 = &r2.logical_volumes[k];
        assert_eq!(lv.solid, lv2.solid);
        assert_eq!(lv.material, lv2.material);
        assert_eq!(lv.auxiliary, lv2.auxiliary);
        assert_eq!(lv.daughters.len(), lv2.daughters.len());
        for (a, b) in lv.daughters.iter().zip(&lv2.daughters) {
            assert_eq!(a.volume, b.volume);
            if matches!(a.kind, PvKind::Placement { .. }) {
                assert_eq!(a, b);
            }
        }
    }
    // writing again is stable
    assert_eq!(s1, gdml::write_string(&r2).unwrap());
}

#[test]
fn flatten_and_export() {
    let r = gdml::read_file(data("full.gdml")).unwrap();
    let placed = analysis::flatten(&r, "world_lv", None).unwrap();
    let count = |lv: &str| placed.iter().filter(|p| p.logical == lv).count();
    assert_eq!(count("slice_lv"), 10);
    assert_eq!(count("sector_lv"), 4);
    assert_eq!(count("pbox_lv"), 2);
    assert_eq!(count("tet_lv"), 2); // via assembly
    assert_eq!(count("box_lv_1"), 1); // via external file
    let opts = MeshOptions { nslice: 16, nstack: 8 };
    let meshes = analysis::scene_meshes(&r, "world_lv", None, true, opts).unwrap();
    assert_eq!(meshes.len(), placed.len() - 1);
    for ext in ["obj", "vtk", "ply", "stl"] {
        let p = scratch(&format!("scene.{ext}"));
        mesh::write_meshes(&p, &meshes).unwrap();
        assert!(std::fs::metadata(&p).unwrap().len() > 1000);
    }
    // STL round trip through a tessellated solid
    let p = scratch("scene.stl");
    let r2 = convert::stl_to_registry(&p, "scene", "G4_Fe", 10.0).unwrap();
    let v_stl = analysis::solid_volume(&r2, "scene_solid", opts).unwrap();
    let v_sum: f64 = meshes.iter().map(|m| m.mesh.volume()).sum();
    assert!((v_stl - v_sum).abs() / v_sum < 1e-5, "{v_stl} vs {v_sum}");
    gdml::write_file(&r2, scratch("stl.gdml")).unwrap();
    gdml::read_file(scratch("stl.gdml")).unwrap();
}

#[test]
fn replica_division_param_geometry() {
    let r = gdml::read_file(data("full.gdml")).unwrap();
    let placed = analysis::flatten(&r, "slab_lv", None).unwrap();
    let xs: Vec<f64> = placed.iter().skip(1).map(|p| p.transform.t.x).collect();
    assert_eq!(xs.len(), 10);
    assert!((xs[0] + 90.0).abs() < 1e-9 && (xs[9] - 90.0).abs() < 1e-9);
    // division of a full tube in 4 phi sectors: total volume preserved
    let m = mesh::Mesher::new(&r);
    let sectors = analysis::flatten(&r, "ring_lv", None).unwrap();
    let v: f64 = sectors.iter().skip(1).map(|p| p.mesh(&m).unwrap().volume()).sum();
    let full = m.solid("ring_s").unwrap().volume();
    assert!((v - full).abs() / full < 1e-9, "{v} vs {full}");
    // parameterised copies get their own dimensions
    let ps = analysis::flatten(&r, "pmother_lv", None).unwrap();
    assert!((ps[1].mesh(&m).unwrap().volume() - 6000.0).abs() < 1e-6);
    assert!((ps[2].mesh(&m).unwrap().volume() - 6000.0).abs() < 1e-6);
    assert_eq!(ps[2].transform.t.x, 50.0);
}

#[test]
fn no_overlaps_in_full_file() {
    let r = gdml::read_file(data("full.gdml")).unwrap();
    let o = analysis::check_overlaps(&r, "world_lv", true, &OverlapOptions::default()).unwrap();
    assert!(o.is_empty(), "{:?}", o);
}

#[test]
fn overlaps_detected() {
    let mut r = Registry::new();
    r.add_material(Material::nist("G4_AIR")).unwrap();
    r.add_material(Material::nist("G4_Fe")).unwrap();
    r.add_solid(Solid::box_("world", 100, 100, 100)).unwrap();
    r.add_solid(Solid::box_("b", 20, 20, 20)).unwrap();
    r.add_solid(Solid::tubs("t", 0, 10, 20, 0, 2.0 * std::f64::consts::PI)).unwrap();
    r.add_logical_volume(LogicalVolume::new("b_lv", "b", "G4_Fe")).unwrap();
    r.add_logical_volume(LogicalVolume::new("t_lv", "t", "G4_Fe")).unwrap();
    let mut w = LogicalVolume::new("w_lv", "world", "G4_AIR");
    w.add_daughter(PhysicalVolume::new("b1", "b_lv", Placement::new()));
    w.add_daughter(PhysicalVolume::new("b2", "b_lv", Placement::new().with_position(15, 0, 0, "mm")));
    // touching, not overlapping
    w.add_daughter(PhysicalVolume::new("b3", "b_lv", Placement::new().with_position(0, 20, 0, "mm")));
    // protruding from the world
    w.add_daughter(PhysicalVolume::new("t1", "t_lv", Placement::new().with_position(0, -45, 0, "mm").with_rotation(90, 0, 0, "deg")));
    r.add_logical_volume(w).unwrap();
    r.set_world("w_lv");
    let o = analysis::check_overlaps(&r, "w_lv", true, &OverlapOptions::default()).unwrap();
    assert_eq!(o.len(), 4, "{o:?}"); // b1-b2 volume, b1-b3 & b2-b3 coplanar, t1 protrusion
    assert!(o.iter().any(|x| matches!(&x.kind, OverlapKind::CoplanarDaughters { a, b } if a == "b1" && b == "b3") && (x.volume - 400.0).abs() < 1e-6));
    assert!(o.iter().any(|x| matches!(&x.kind, OverlapKind::Daughters { a, b } if a == "b1" && b == "b2") && (x.volume - 5.0 * 400.0).abs() < 1e-6));
    assert!(o.iter().any(|x| matches!(&x.kind, OverlapKind::Protrusion { daughter } if daughter == "t1")));

    // mass: one iron box inside air world: 8 cm3 * 7.874 g/cm3
    let mut r2 = r.clone();
    r2.logical_volume_mut("w_lv").unwrap().daughters.truncate(1);
    let m = analysis::mass(&r2, "w_lv", MeshOptions::default()).unwrap();
    let expected = 8.0 * 7.874e-3 + (1000.0 - 8.0) * 0.00120479e-3;
    assert!((m - expected).abs() / expected < 1e-9, "{m} vs {expected}");
    let (lo, hi) = analysis::extent(&r, "w_lv", true).unwrap();
    assert_eq!((lo.x, hi.x), (-50.0, 50.0));
    assert!(lo.y < -50.0); // the protruding cylinder
}

#[test]
fn build_programmatically_and_merge() {
    let mut a = Registry::new();
    a.add_constant("size", 50).unwrap();
    a.add_material(Material::mass_fractions("Steel", 7.9, &[("G4_Fe", 0.98), ("G4_C", 0.02)])).unwrap();
    a.add_solid(Solid::box_("box", "size", "size", "size")).unwrap();
    a.add_logical_volume(LogicalVolume::new("box_lv", "box", "Steel")).unwrap();

    let mut b = Registry::new();
    b.add_constant("size", 500).unwrap();
    b.add_material(Material::nist("G4_AIR")).unwrap();
    b.add_solid(Solid::box_("box", "size", "size", "size")).unwrap();
    let mut w = LogicalVolume::new("world", "box", "G4_AIR");
    let name = b.add_volume_recursive(&a, "box_lv").unwrap();
    w.add_daughter(PhysicalVolume::new("pv", &name, Placement::new()));
    b.add_logical_volume(w).unwrap();
    b.set_world("world");
    assert_eq!(b.solids["box_1"].kind.simple_gdml().unwrap().1[0].1.as_str(), "size_1");
    assert_eq!(b.value_of("size_1").unwrap(), 50.0);
    let s = gdml::write_string(&b).unwrap();
    let b2 = gdml::read_str(&s, Path::new(".")).unwrap();
    assert!(analysis::check_overlaps(&b2, "world", true, &Default::default()).unwrap().is_empty());
    let m = analysis::mass(&b2, "box_lv", MeshOptions::default()).unwrap();
    assert!((m - 125.0 * 7.9e-3).abs() < 1e-9);
}

#[test]
fn entities_and_loops() {
    let dir = scratch("entity_test");
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::write(
        dir.join("mats.xml"),
        r#"<?xml version="1.0"?><materials><material name="M" Z="13"><D value="2.7"/><atom value="26.98"/></material></materials>"#,
    )
    .unwrap();
    let main = r#"<?xml version="1.0"?>
<!DOCTYPE gdml [ <!ENTITY materials SYSTEM "mats.xml"> ]>
<gdml>
  <define>
    <variable name="i" value="0"/>
    <constant name="num" value="2"/>
    <loop for="i" from="0" to="num" step="1">
      <constant name="c[i]" value="10*(i+1)"/>
    </loop>
  </define>
  &materials;
  <solids>
    <box name="w" x="1000" y="1000" z="1000"/>
    <loop for="i" from="0" to="num" step="1">
      <box name="b[i]" x="c_0" y="c_1" z="c_2"/>
    </loop>
  </solids>
  <structure>
    <loop for="i" from="0" to="num" step="1">
      <volume name="lv[i]"><materialref ref="M"/><solidref ref="b[i]"/></volume>
    </loop>
    <volume name="world"><materialref ref="G4_AIR"/><solidref ref="w"/>
      <loop for="i" from="0" to="num" step="1">
        <physvol name="pv[i]"><volumeref ref="lv[i]"/><position name="p[i]" x="100*i-100" y="0" z="0"/></physvol>
      </loop>
    </volume>
  </structure>
  <setup name="Default" version="1.0"><world ref="world"/></setup>
</gdml>"#;
    std::fs::write(dir.join("main.gdml"), main).unwrap();
    let r = gdml::read_file(dir.join("main.gdml")).unwrap();
    assert_eq!(r.value_of("c_2").unwrap(), 30.0);
    assert!(r.materials.contains_key("M"));
    assert_eq!(r.solids.len(), 4);
    let w = r.logical_volume("world").unwrap();
    assert_eq!(w.daughters.len(), 3);
    assert_eq!(w.daughters[2].name, "pv_2");
    assert_eq!(w.daughters[2].volume, "lv_2");
    let placed = analysis::flatten(&r, "world", None).unwrap();
    assert_eq!(placed[3].transform.t.x, 100.0);
    assert!(analysis::check_overlaps(&r, "world", true, &Default::default()).unwrap().is_empty());
}
