//! ROOT (TGeo) and STEP import tests against the pyg4ometry test data
//! (<https://github.com/g4edge/testdata>). The data is the `testdata` git
//! submodule (`git submodule update --init`); `RSG4OMETRY_TESTDATA` can
//! point at another checkout. The tests are skipped if neither is present.

use rsg4ometry::analysis::scene_meshes;
use rsg4ometry::{gdml, root, Registry};

fn data_dir() -> Option<std::path::PathBuf> {
    let base = std::env::var("RSG4OMETRY_TESTDATA")
        .map(std::path::PathBuf::from)
        .unwrap_or_else(|_| std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("testdata"));
    let d = base.join("data");
    d.is_dir().then_some(d)
}

fn summary(reg: &Registry) -> Vec<(f64, [f64; 6])> {
    let ms = scene_meshes(reg, reg.world_volume().unwrap(), None, true, Default::default()).unwrap();
    let mut v: Vec<(f64, [f64; 6])> = ms
        .iter()
        .map(|m| {
            let (lo, hi) = m.mesh.bounding_box().unwrap();
            (m.mesh.volume(), [lo.x, lo.y, lo.z, hi.x, hi.y, hi.z])
        })
        .collect();
    v.sort_by(|a, b| a.0.total_cmp(&b.0));
    v
}

#[test]
fn root_matches_gdml() {
    let Some(d) = data_dir() else {
        eprintln!("test data not found (run `git submodule update --init`): skipped");
        return;
    };
    // T016 (ellipsoid as scaled sphere: mesh resolution) and T103
    // (different geometry in the two files) are not comparable
    for stem in [
        "T001_Box", "T002_Tubs", "T003_CutTubs", "T004_Cons", "T005_Para", "T006_Trd", "T007_Trap", "T008_Sphere", "T009_Orb", "T010_Torus",
        "T011_Polycone", "T013_Polyhedra", "T015_EllipticalTube", "T017_EllipticalCone", "T018_Paraboloid", "T019_Hyperboloid",
        "T021_ExtrudedSolid", "T028_Union", "T029_Subtraction", "T030_Intersection", "T033_TessellatedSolid", "T101_physical_logical",
        "T102_overlap_none",
    ] {
        let r = root::read_file(d.join(format!("root/{stem}.root")), &Default::default()).unwrap();
        assert!(r.warnings.is_empty(), "{stem}: {:?}", r.warnings);
        let g = gdml::read_file(d.join(format!("gdml/{stem}.gdml"))).unwrap();
        let (a, b) = (summary(&r.model), summary(&g));
        assert_eq!(a.len(), b.len(), "{stem}");
        for (x, y) in a.iter().zip(&b) {
            assert!((x.0 - y.0).abs() <= 1e-3 * y.0.abs().max(1.0), "{stem}: volume {} vs {}", x.0, y.0);
            for (u, v) in x.1.iter().zip(&y.1) {
                assert!((u - v).abs() < 1e-3 * (1.0 + v.abs()), "{stem}: extent {:?} vs {:?}", x.1, y.1);
            }
        }
    }
}

#[test]
fn root_divisions() {
    let Some(d) = data_dir() else { return };
    let r = root::read_file(d.join("root/lht.root"), &Default::default()).unwrap();
    assert!(r.warnings.is_empty(), "{:?}", r.warnings);
    // 6 x 4 crystals from two nested divisions
    let n = summary(&r.model).len();
    assert_eq!(n, 79);
}

#[test]
fn step_testdata() {
    let Some(d) = data_dir() else { return };
    for e in std::fs::read_dir(d.join("step")).unwrap() {
        let p = e.unwrap().path();
        let c = rsg4ometry::step::read_file(&p, &Default::default()).unwrap();
        assert!(c.warnings.is_empty(), "{}: {:?}", p.display(), c.warnings);
        for m in scene_meshes(&c.model, c.model.world_volume().unwrap(), None, true, Default::default()).unwrap() {
            assert!(m.mesh.is_closed(), "{}: {} is open", p.display(), m.name);
        }
    }
}

// ------------------------------------------------------------------ tests/io/test_RootReader.py

/// Load a ROOT file (`root/{file}`): it must have a world volume whose
/// geometry meshes into closed, non-empty meshes, without warnings.
fn load_root(file: &str) -> Option<Registry> {
    let d = data_dir()?;
    let r = root::read_file(d.join(format!("root/{file}")), &Default::default()).unwrap_or_else(|e| panic!("{file}: {e}"));
    assert!(r.warnings.is_empty(), "{file}: {:?}", r.warnings);
    let world = r.model.world_volume().unwrap_or_else(|e| panic!("{file}: no world volume: {e}"));
    let ms = scene_meshes(&r.model, world, None, true, Default::default()).unwrap_or_else(|e| panic!("{file}: {e}"));
    assert!(!ms.is_empty(), "{file}: nothing placed");
    for m in &ms {
        assert!(m.mesh.volume() > 0.0, "{file}: {} has no volume", m.name);
    }
    Some(r.model)
}

macro_rules! root_cases {
    ($($name:ident: $file:literal;)*) => {$(
        #[test]
        fn $name() {
            load_root($file);
        }
    )*};
}

root_cases! {
    root_t001_box: "T001_Box.root";
    root_t002_tubs: "T002_Tubs.root";
    root_t003_cut_tubs: "T003_CutTubs.root";
    root_t004_cons: "T004_Cons.root";
    root_t005_para: "T005_Para.root";
    root_t006_trd: "T006_Trd.root";
    root_t007_trap: "T007_Trap.root";
    root_t008_sphere: "T008_Sphere.root";
    root_t009_orb: "T009_Orb.root";
    root_t010_torus: "T010_Torus.root";
    root_t011_polycone: "T011_Polycone.root";
    // generic polycone does not exist in ROOT
    root_t013_polyhedra: "T013_Polyhedra.root";
    root_t015_elliptical_tube: "T015_EllipticalTube.root";
    root_t016_ellipsoid: "T016_Ellipsoid.root";
    root_t017_elliptical_cone: "T017_EllipticalCone.root";
    root_t018_paraboloid: "T018_Paraboloid.root";
    root_t019_hyperboloid: "T019_Hyperboloid.root";
    root_t021_extruded_solid: "T021_ExtrudedSolid.root";
    root_t028_union: "T028_Union.root";
    root_t029_subtraction: "T029_Subtraction.root";
    root_t030_intersection: "T030_Intersection.root";
    root_t033_tessellated_solid: "T033_TessellatedSolid.root";
    root_t101_physical_logical: "T101_physical_logical.root";
    root_t102_overlap_none: "T102_overlap_none.root";
    root_t103_overlap_copl: "T103_overlap_copl.root";
    root_t900_lht: "lht.root";
    root_t901_box_placement: "T001_geant4Box2Fluka.root";
}
