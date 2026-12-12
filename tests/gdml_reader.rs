//! Port of pyg4ometry's `tests/gdml/test_Reader.py`: every test GDML
//! file is read, the world's extent computed, the registry written and
//! read back, and the round trip compared numerically. (pyg4ometry also
//! loads the written file in Geant4 when a Geant4 test executable is
//! available; that step has no equivalent here.)

mod common;
use common::*;
use rsg4ometry::*;

/// pyg4ometry's `pyg4ometryLoadWriteTest`, plus a numerical comparison
/// of the written file with the one read.
fn load_write(rel: &str) -> Option<Registry> {
    let path = testdata_file(rel)?;
    let r = gdml::read_file(&path).unwrap_or_else(|e| panic!("{rel}: {e}"));
    let world = r.world.clone().unwrap_or_else(|| panic!("{rel}: no world volume"));
    let (lo, hi) = analysis::lv_extent(&r, &world, true).unwrap().unwrap_or_else(|| panic!("{rel}: empty world"));
    assert!(lo.x <= hi.x && lo.y <= hi.y && lo.z <= hi.z, "{rel}: {lo:?} {hi:?}");
    let name = rel.replace('/', "_").replace(".gdml", "_processed.gdml");
    // a directory per test: several tests round-trip the same file, and
    // in parallel they would write and read it at the same time
    let test = std::thread::current().name().unwrap_or("main").replace("::", "_");
    let out = tmpdir(&format!("gdml_reader_{test}_{}", name.trim_end_matches(".gdml"))).join(name);
    gdml::write_file(&r, &out).unwrap();
    let back = gdml::read_file(&out).unwrap_or_else(|e| panic!("{rel} (written): {e}"));
    let d = compare::registries_numerically(&r, &back, 1e-9);
    assert!(d.is_empty(), "{rel}: round trip differs: {d:#?}");
    Some(back)
}

macro_rules! load_tests {
    ($($name:ident: $path:literal;)*) => {$(
        #[test]
        fn $name() {
            load_write($path);
        }
    )*};
}

load_tests! {
    gdml_load_001_boxload: "gdml/001_box.gdml";
    gdml_load_002_tubeload: "gdml/002_tubs.gdml";
    gdml_load_003_cuttubeload: "gdml/003_cut_tubs.gdml";
    gdml_load_004_coneload: "gdml/004_cons.gdml";
    gdml_load_005_paraload: "gdml/005_para.gdml";
    gdml_load_006_trdload: "gdml/006_trd.gdml";
    gdml_load_007_trapload: "gdml/007_trap.gdml";
    gdml_load_008_sphereload: "gdml/008_sphere.gdml";
    gdml_load_009_orbload: "gdml/009_orb.gdml";
    gdml_load_010_torusload: "gdml/010_torus.gdml";
    gdml_load_011_polyconeload: "gdml/011_polycone.gdml";
    gdml_load_012_genericpolyconeload: "gdml/012_generic_polycone.gdml";
    gdml_load_013_polyhedraload: "gdml/013_polyhedra.gdml";
    gdml_load_014_genericpolyhedraload: "gdml/014_generic_polyhedra.gdml";
    gdml_load_015_eltubeload: "gdml/015_eltube.gdml";
    gdml_load_016_ellipsoidload: "gdml/016_ellipsoid.gdml";
    gdml_load_017_elconeload: "gdml/017_elcone.gdml";
    gdml_load_018_paraboloidload: "gdml/018_paraboloid.gdml";
    gdml_load_019_hypeload: "gdml/019_hype.gdml";
    gdml_load_020_tetload: "gdml/020_tet.gdml";
    gdml_load_021_extrudedsolid: "gdml/021_xtru.gdml";
    gdml_load_022_twistedbox: "gdml/022_twisted_box.gdml";
    gdml_load_023_twistedtrap: "gdml/023_twisted_trap.gdml";
    gdml_load_024_twistedtrd: "gdml/024_twisted_trd.gdml";
    gdml_load_025_twistedtubs: "gdml/025_twisted_tube.gdml";
    gdml_load_026_generictrap: "gdml/026_generic_trap.gdml";
    gdml_load_027_tessellatedsolid: "gdml/027_tesselated.gdml";
    gdml_load_028_unionload: "gdml/028_union.gdml";
    gdml_load_029_subtractionload: "gdml/029_subtraction.gdml";
    gdml_load_030_intersetionload: "gdml/030_intersection.gdml";
    gdml_load_031_multiunionload: "gdml/031_multiUnion.gdml";
    gdml_load_032_scaledload: "gdml/032_scaled.gdml";
    gdml_load_106_replicavolume_x: "gdml/106_replica_x.gdml";
    gdml_load_107_replicavolume_y: "gdml/107_replica_y.gdml";
    gdml_load_108_replicavolume_z: "gdml/108_replica_z.gdml";
    gdml_load_109_replicavolume_phi: "gdml/109_replica_phi.gdml";
    gdml_load_110_replicavolume_rho: "gdml/110_replica_rho.gdml";
    gdml_load_111_parameterisedvolume_box: "gdml/111_parameterised_box.gdml";
    gdml_load_112_parameterisedvolume_tube: "gdml/112_parameterised_tube.gdml";
    gdml_load_113_parameterisedvolume_cone: "gdml/113_parameterised_cone.gdml";
    gdml_load_114_parameterisedvolume_orb: "gdml/114_parameterised_orb.gdml";
    gdml_load_115_parameterisedvolume_sphere: "gdml/115_parameterised_sphere.gdml";
    gdml_load_116_parameterisedvolume_torus: "gdml/116_parameterised_torus.gdml";
    gdml_load_117_parameterisedvolume_hype: "gdml/117_parameterised_hype.gdml";
    gdml_load_118_parameterisedvolume_para: "gdml/118_parameterised_para.gdml";
    gdml_load_119_parameterisedvolume_trd: "gdml/119_parameterised_trd.gdml";
    gdml_load_120_parameterisedvolume_trap: "gdml/120_parameterised_trap.gdml";
    gdml_load_121_parameterisedvolume_polycone: "gdml/121_parameterised_polycone.gdml";
    gdml_load_122_parameterisedvolume_polyhedron: "gdml/122_parameterised_polyhedron.gdml";
    gdml_load_123_parameterisedvolume_ellipsoid: "gdml/123_parameterised_ellipsoid.gdml";
    gdml_load_124_divisionvolume_box_x: "gdml/124_division_box_x.gdml";
    gdml_load_125_divisionvolume_box_y: "gdml/125_division_box_y.gdml";
    gdml_load_126_divisionvolume_box_z: "gdml/126_division_box_z.gdml";
    gdml_load_127_divisionvolume_tubs_rho: "gdml/127_division_tubs_rho.gdml";
    gdml_load_128_divisionvolume_tubs_phi: "gdml/128_division_tubs_phi.gdml";
    gdml_load_129_divisionvolume_tubs_z: "gdml/129_division_tubs_z.gdml";
    gdml_load_130_divisionvolume_cons_rho: "gdml/130_division_cons_rho.gdml";
    gdml_load_131_divisionvolume_cons_phi: "gdml/131_division_cons_phi.gdml";
    gdml_load_132_divisionvolume_cons_z: "gdml/132_division_cons_z.gdml";
    gdml_load_133_divisionvolume_trd_x: "gdml/133_division_trd_x.gdml";
    gdml_load_134_divisionvolume_trd_y: "gdml/134_division_trd_y.gdml";
    gdml_load_135_divisionvolume_trd_z: "gdml/135_division_trd_z.gdml";
    gdml_load_136_divisionvolume_para_x: "gdml/136_division_para_x.gdml";
    gdml_load_137_divisionvolume_para_y: "gdml/137_division_para_y.gdml";
    gdml_load_138_divisionvolume_para_z: "gdml/138_division_para_z.gdml";
    gdml_load_139_divisionvolume_polycone_rho: "gdml/139_division_polycone_rho.gdml";
    gdml_load_140_divisionvolume_polycone_phi: "gdml/140_division_polycone_phi.gdml";
    gdml_load_141_divisionvolume_polycone_z: "gdml/141_division_polycone_z.gdml";
    gdml_load_142_divisionvolume_polyhedra_rho: "gdml/142_division_polyhedra_rho.gdml";
    gdml_load_143_divisionvolume_polyhedra_phi: "gdml/143_division_polyhedra_phi.gdml";
    gdml_load_144_divisionvolume_polyhedra_z: "gdml/144_division_polyhedra_z.gdml";
    gdml_load_150_opticalsurfaces: "gdml/150_opticalsurfaces.gdml";
    gdml_load_201_materials: "gdml/201_materials.gdml";
    gdml_load_auxiliary: "gdml/202_auxiliary.gdml";
    gdml_load_301_quantity: "gdml/301_quantity.gdml";
    gdml_load_302_variable: "gdml/302_variable.gdml";
    gdml_load_303_matrix: "gdml/303_matrix.gdml";
    gdml_load_304_scale: "gdml/304_scale.gdml";
    gdml_load_305_unrecogniseddefine: "gdml/305_unrecognised_define.gdml";
    gdml_load_chargeexhangemc: "gdml/ChargeExchangeMC/lht.gdml";
    gdml_load_g01assembly: "gdml/G01/assembly.gdml";
    gdml_load_g01auxiliary: "gdml/G01/auxiliary.gdml";
    gdml_load_g01axes: "gdml/G01/axes.gdml";
    gdml_load_g01divisionvol: "gdml/G01/divisionvol.gdml";
    gdml_load_g01mat_nist: "gdml/G01/mat_nist.gdml";
    gdml_load_g01multiunion: "gdml/G01/multiUnion.gdml";
    gdml_load_g01ptube: "gdml/G01/pTube.gdml";
    gdml_load_g01parameterized: "gdml/G01/parameterized.gdml";
    gdml_load_g01replicated: "gdml/G01/replicated.gdml";
    gdml_load_g01scale: "gdml/G01/scale.gdml";
    gdml_load_g01solids: "gdml/G01/solids.gdml";
    gdml_load_g01tess: "gdml/G01/tess.gdml";
    gdml_load_g02test: "gdml/G02/test.gdml";
    gdml_load_g04auxiliary: "gdml/G04/auxiliary.gdml";
    gdml_load_par02fulldetector: "gdml/Par02/Par02FullDetector.gdml";
    gdml_load_bdsim_colour: "gdml/CompoundExamples/bdsim/vkickers-coloured.gdml";
}

/// `test_GdmlLoad_Entity`: the materials come from an external entity
/// file next to the GDML file.
#[test]
fn gdml_load_entity() {
    let Some(src) = testdata_file("gdml/203_entity.gdml") else { return };
    let d = tmpdir("gdml_entity");
    std::fs::copy(&src, d.join("203_entity.gdml")).unwrap();
    std::fs::write(
        d.join("203_materials.xml"),
        r#"<materials>
  <element name="Nitrogen_e" formula="N" Z="7."><atom value="14.01"/></element>
  <element name="Oxygen_e" formula="O" Z="8."><atom value="16.0"/></element>
  <material name="Air_163514448" state="gas">
   <D value="1.290" unit="mg/cm3"/>
   <fraction n="0.7" ref="Nitrogen_e"/>
   <fraction n="0.3" ref="Oxygen_e"/>
  </material>
 </materials>"#,
    )
    .unwrap();
    let r = gdml::read_file(d.join("203_entity.gdml")).unwrap();
    assert!(r.materials.contains_key("Air_163514448"));
    assert_eq!(r.logical_volumes["World_163515704"].material, "Air_163514448");
    let back = gdml::read_str(&gdml::write_string(&r).unwrap(), &d).unwrap();
    assert!(compare::registries_numerically(&r, &back, 1e-9).is_empty());
}

/// `test_GdmlLoad_300_MalformedGdml` (disabled upstream: pyg4ometry's
/// reader should raise on the unclosed `</define`).
#[test]
fn gdml_load_300_malformed() {
    let Some(p) = testdata_file("gdml/300_malformed.gdml") else { return };
    assert!(gdml::read_file(p).is_err());
}

/// `test_GdmlLoad_306_Tubs_Bad_Pi` (disabled upstream): a hand written
/// `deltaphi` of 6.283187, just above 2 pi, loads as a full tube.
#[test]
fn gdml_load_306_tubs_bad_pi() {
    let Some(r) = load_write("gdml/306_tubs_hand_written_bad_pi.gdml") else { return };
    let (name, _) = r.solids.iter().find(|(_, s)| matches!(s.kind, SolidKind::Tubs { .. })).unwrap();
    let i = check_mesh(&r, name);
    let full = analysis::solid_volume(&r, name, Default::default()).unwrap();
    assert!((i.volume - full).abs() < 1e-9 * full);
}

/// `test_GdmlLoad_BDSIM_colour_force_visible`: the BDSIM colour
/// auxiliary information is kept on the logical volumes (pyg4ometry turns
/// it into visualisation options).
#[test]
fn gdml_load_bdsim_colour_force_visible() {
    let Some(r) = load_write("gdml/CompoundExamples/bdsim/vkickers-coloured.gdml") else { return };
    let world = r.world.clone().unwrap();
    let d = &r.logical_volumes[&world].daughters[0];
    let lv = r.logical_volumes.get(&d.volume).map(|l| l.auxiliary.clone()).unwrap_or_default();
    let coloured = r.logical_volumes.values().filter(|l| l.auxiliary.iter().any(|a| a.auxtype == "bds_vrgba")).count();
    assert_eq!(coloured, 39 + 6 + 7 + 18);
    assert!(lv.iter().all(|a| a.auxtype == "bds_vrgba"));
}
