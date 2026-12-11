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
