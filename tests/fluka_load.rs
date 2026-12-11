//! Port of pyg4ometry's `tests/fluka/test_FlukaLoad.py`: every FLUKA
//! test input is read, converted to Geant4 and written as GDML (which is
//! read back and compared). Every converted region must have a non-empty
//! mesh. Quadric bounding boxes are in mm, as in pyg4ometry.

mod common;
use common::*;
use rsg4ometry::fluka::{self, FlukaRegistry, FlukaToG4Options};
use rsg4ometry::math::Aabb;
use rsg4ometry::*;

/// pyg4ometry's `flairLoadWriteTest`.
pub fn flair_load_write(file: &str, aabbs: &[(&str, [f64; 3], [f64; 3])]) -> Option<(FlukaRegistry, Registry)> {
    let path = testdata_file(&format!("fluka/{file}"))?;
    let freg = fluka::read_file(&path).unwrap_or_else(|e| panic!("{file}: {e}"));
    let mut opts = FlukaToG4Options::default();
    for (r, lo, hi) in aabbs {
        let v = |v: [f64; 3]| Vec3::new(v[0], v[1], v[2]);
        opts.quadric_aabbs.insert(r.to_string(), Aabb::new(v(*lo), v(*hi)));
    }
    let c = fluka::to_geant4(&freg, &opts).unwrap_or_else(|e| panic!("{file}: {e}"));
    let g = c.model;
    let world = g.world.clone().unwrap();
    let m = mesh::Mesher::new(&g);
    for (n, lv) in &g.logical_volumes {
        if *n != world {
            let v = m.solid(&lv.solid).unwrap_or_else(|e| panic!("{file}: {n}: {e}")).volume();
            assert!(v > 0.0, "{file}: region volume {n} = {v}");
        }
    }
    let text = gdml::write_string(&g).unwrap();
    let back = gdml::read_str(&text, &tmpdir("fluka_load")).unwrap();
    let d = compare::registries_numerically(&g, &back, 1e-9);
    assert!(d.is_empty(), "{file}: {d:#?}");
    Some((freg, g))
}

macro_rules! load_tests {
    ($($name:ident: $file:literal, $aabbs:expr, $solid:expr;)*) => {$(
        #[test]
        fn $name() {
            let solid: Option<&str> = $solid;
            if let Some((_, g)) = flair_load_write($file, $aabbs) {
                // preprocessor tests: the selected branch decides the solid
                // (pyg4ometry's `bb1_s` is rsg4ometry's `body_bb1_s`)
                if let Some(t) = solid {
                    assert_eq!(g.solids["body_bb1_s"].type_name(), t, "{}", $file);
                }
            }
        }
    )*};
}

load_tests! {
    fluka_load_t001_rpp: "001_RPP.inp", &[], None;
    fluka_load_t002_box: "002_BOX.inp", &[], None;
    fluka_load_t003_sph: "003_SPH.inp", &[], None;
    fluka_load_t004_rcc: "004_RCC.inp", &[], None;
    fluka_load_t005_rec: "005_REC.inp", &[], None;
    fluka_load_t006_trc: "006_TRC.inp", &[], None;
    fluka_load_t007_ell: "007_ELL.inp", &[], None;
    fluka_load_t009_arb: "009_ARB.inp", &[], None;
    fluka_load_t009_arb_cube_anticlockwise: "009_ARB_cube_anticlockwise.inp", &[], None;
    fluka_load_t009_arb_cube_clockwise: "009_ARB_cube_clockwise.inp", &[], None;
    fluka_load_t011_xyp: "011_XYP.inp", &[], None;
    fluka_load_t012_xzp: "012_XZP.inp", &[], None;
    fluka_load_t013_yzp: "013_YZP.inp", &[], None;
    fluka_load_t014_pla: "014_PLA.inp", &[], None;
    fluka_load_t015_xcc: "015_XCC.inp", &[], None;
    fluka_load_t016_ycc: "016_YCC.inp", &[], None;
    fluka_load_t017_zcc: "017_ZCC.inp", &[], None;
    fluka_load_t018_xec: "018_XEC.inp", &[], None;
    fluka_load_t019_yec: "019_YEC.inp", &[], None;
    fluka_load_t020_zec: "020_ZEC.inp", &[], None;
    fluka_load_t021_qua: "021_QUA.inp", &[("QUA_REG", [-150.0, 100.0, 0.0], [150.0, 200.0, 1000.0]), ("blackhol", [-150.0, 100.0, 0.0], [150.0, 200.0, 1000.0])], None;
    fluka_load_t050_rpp_translate: "050_RPP_Translate.inp", &[], None;
    fluka_load_t051_rpp_expansion: "051_RPP_Expansion.inp", &[], None;
    fluka_load_t052_rpp_rotdefi: "052_RPP_RotDefi.inp", &[], None;
    fluka_load_t053_rpp_rotdefi2: "053_RPP_RotDefi2.inp", &[], None;
    fluka_load_t054_rpp_translateexpansionrotdefi: "054_RPP_TranslateExpansionRotDefi.inp", &[], None;
    fluka_load_t100_multiple: "100_Multiple.inp", &[], None;
    fluka_load_t101_intersection: "101_Intersection.inp", &[], None;
    fluka_load_t102_difference: "102_Difference.inp", &[], None;
    fluka_load_t103_union: "103_Union.inp", &[], None;
    fluka_load_t104_union: "104_shift_cylinders.inp", &[], None;
    fluka_load_t301_rpp_transform: "301_RPP_transform.inp", &[], None;
    fluka_load_t302_box_transform: "302_BOX_transform.inp", &[], None;
    fluka_load_t303_sph_transform: "303_SPH_transform.inp", &[], None;
    fluka_load_t304_rcc_transform: "304_RCC_transform.inp", &[], None;
    fluka_load_t305_rec_transform: "305_REC_transform.inp", &[], None;
    fluka_load_t306_trc_transform: "306_TRC_transform.inp", &[], None;
    fluka_load_t307_ell_transform: "307_ELL_transform.inp", &[], None;
    fluka_load_t308_raw_transform: "308_RAW_transform.inp", &[], None;
    fluka_load_t308_wed_transform: "308_WED_transform.inp", &[], None;
    fluka_load_t309_arb_transform: "309_ARB_transform.inp", &[], None;
    fluka_load_t310_xyp_transform: "310_XYP_transform.inp", &[], None;
    fluka_load_t310_xzp_transform: "310_XZP_transform.inp", &[], None;
    fluka_load_t310_yzp_transform: "310_YZP_transform.inp", &[], None;
    fluka_load_t311_pla_transform: "311_PLA_transform.inp", &[], None;
    fluka_load_t312_xcc_transform: "312_XCC_transform.inp", &[], None;
    fluka_load_t312_ycc_transform: "312_YCC_transform.inp", &[], None;
    fluka_load_t312_zcc_transform: "312_ZCC_transform.inp", &[], None;
    fluka_load_t313_xec_transform: "313_XEC_transform.inp", &[], None;
    fluka_load_t313_yec_transform: "313_YEC_transform.inp", &[], None;
    fluka_load_t313_zec_transform: "313_ZEC_transform.inp", &[], None;
    fluka_load_t314_qua_transform: "314_QUA_transform.inp", &[("QUA_REG", [-190.0, 40.0, 0.0], [50.0, 200.0, 1000.0]), ("blackhol", [-190.0, 40.0, 0.0], [50.0, 200.0, 1000.0])], None;
    fluka_load_t320_cube_from_halfspaces_transform: "320_cube_from_halfspaces_transform.inp", &[], None;
    fluka_load_t321_cube_from_plas_transform: "321_cube_from_plas_transform.inp", &[], None;
    fluka_load_t514_qua_expansion: "514_QUA_expansion.inp", &[("QUA_REG", [-70.0, 50.0, 0.0], [70.0, 100.0, 500.0]), ("blackhol", [-190.0, 40.0, 0.0], [50.0, 200.0, 1000.0])], None;
    fluka_load_t514_qua_translation: "514_QUA_translation.inp", &[("QUA_REG", [-150.0, 100.0, -1000.0], [150.0, 200.0, 0.0]), ("blackhol", [-190.0, 40.0, 0.0], [50.0, 200.0, 1000.0])], None;
    fluka_load_t514_qua_rototranslation: "514_QUA_rototranslation.inp", &[("QUA_REG", [-190.0, 40.0, 0.0], [50.0, 200.0, 1000.0]), ("blackhol", [-190.0, 40.0, 0.0], [50.0, 200.0, 1000.0])], None;
    fluka_load_t514_qua_coplanar: "514_QUA_coplanar.inp", &[("OUTER", [-200.0, 0.0, 0.0], [200.0, 200.0, 1100.0]), ("INNER", [-100.0, 50.0, 250.0], [100.0, 150.0, 850.0]), ("blackhol", [-190.0, 40.0, 0.0], [50.0, 200.0, 1000.0])], None;
    fluka_load_t601_filter_redundant_halfspaces: "601_filter_redundant_halfspaces.inp", &[], None;
    fluka_load_t701_lattice: "701_LATTICE.inp", &[], None;
    fluka_load_t702_lattice: "702_LATTICE.inp", &[], None;
    fluka_load_t703_lattice: "703_LATTICE.inp", &[], None;
    fluka_load_t801_nested_expansion: "801_nested_expansion.inp", &[], None;
    fluka_load_t802_nested_translation: "802_nested_translation.inp", &[], None;
    fluka_load_t803_nested_transform: "803_nested_transform.inp", &[], None;
    fluka_load_t804_recursive_transform: "804_recursive_transform.inp", &[], None;
    fluka_load_t805_inverse_transform: "805_inverse_transform.inp", &[], None;
    fluka_load_t806_combined_translat_transform: "806_combined_translat_transform.inp", &[], None;
    fluka_load_t901_preprocessor_if: "901_preprocessor_if.inp", &[], Some("Cons");
    fluka_load_t902_preprocessor_elif: "902_preprocessor_elif.inp", &[], Some("Box");
    fluka_load_t903_preprocessor_else: "903_preprocessor_else.inp", &[], Some("Tubs");
    fluka_load_t904_preprocessor_include: "904_preprocessor_include.inp", &[], None;
    fluka_load_t905_preprocessor_nested_if: "905_preprocessor_nested_if.inp", &[], Some("Cons");
    fluka_load_t906_preprocessor_nested_elif: "906_preprocessor_nested_elif.inp", &[], Some("Box");
    fluka_load_t907_preprocessor_nested_else: "907_preprocessor_nested_else.inp", &[], Some("Box");
    fluka_load_t908_preprocessor_define: "908_preprocessor_define.inp", &[], None;
    fluka_load_tex_geometry: "ex-geometry.inp", &[], None;
    fluka_load_tex_scoring: "ex_Scoring.inp", &[], None;
    fluka_load_texample_running: "example_running.inp", &[], None;
    fluka_load_texample_score: "example_score.inp", &[], None;
    fluka_load_tmanualsimplefilefixed: "manualSimpleFileFixed.inp", &[], None;
    fluka_load_tmanualsimplefilefree: "manualSimpleFileFree.inp", &[], None;
}

/// `test_FlairLoad_dot_in_names`: names generated from accelerator
/// element names contain dots.
#[test]
fn fluka_load_dot_in_names() {
    let Some((freg, _)) = flair_load_write("200_dot_in_name.inp", &[]) else { return };
    for b in ["tcr.h.ca", "tcrm.c2."] {
        assert!(freg.bodies.contains_key(b), "{b}");
    }
    for r in ["tcr.reg", "tcrm.c2."] {
        assert!(freg.regions.contains_key(r), "{r}");
    }
}
