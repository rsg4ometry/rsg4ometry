//! Port of pyg4ometry's `tests/fluka/test_Fluka.py` and its `T*.py`
//! scripts.
//!
//! Each pyg4ometry script builds a FLUKA model with the Python API,
//! converts it to Geant4 and compares the written input file with a
//! reference file in the test data. pyg4ometry's writer keeps
//! roto-translations (`$start_transform`) but drops `expansion=` and
//! `translation=` body transforms, so the reference files hold the
//! untransformed bodies. The port therefore:
//!
//! * reads every reference file, converts it with the script's options
//!   (length safety, world size) and checks every region meshes to a
//!   closed, non-empty solid (and, for the `coplanar` scripts, that the
//!   regions do not overlap), then writes the model and checks the round
//!   trip;
//! * applies the scripts' expansions and translations to the reference
//!   bodies (`Body::transformed`), checking point containment against the
//!   untransformed body and the converted volume / extent;
//! * rebuilds the body, region, half-space, material and filtering
//!   scripts with the Rust API and compares them with the references.

mod common;
use common::*;
use rsg4ometry::analysis::{self, OverlapKind, OverlapOptions};
use rsg4ometry::fluka::{self, Body, FlukaMaterial, FlukaRegistry, FlukaToG4Options, FractionType, Region, RotAxis, RotDefi, Zone};
use rsg4ometry::math::{Affine, Mat3};
use rsg4ometry::*;

/// Body transform of a script (`Transform(expansion=…)` or
/// `Transform(translation=…)`, lengths in cm).
#[derive(Clone, Copy, Debug)]
enum Tr {
    Expand(f64),
    Translate([f64; 3]),
}

impl Tr {
    fn affine(self) -> Affine {
        match self {
            Tr::Expand(f) => Affine::new(Mat3::scale(Vec3::new(f, f, f)), Vec3::ZERO),
            Tr::Translate(t) => Affine::new(Mat3::IDENTITY, Vec3::new(t[0], t[1], t[2]) * 10.0),
        }
    }
}

fn options(length_safety: bool, world: Option<[f64; 3]>) -> FlukaToG4Options {
    FlukaToG4Options {
        length_safety: if length_safety { 1e-6 } else { 0.0 },
        world_dimensions: world.map(|w| Vec3::new(w[0], w[1], w[2])),
        ..Default::default()
    }
}

fn reference(file: &str) -> Option<FlukaRegistry> {
    let p = testdata_file(&format!("fluka/{file}"))?;
    Some(fluka::read_file(&p).unwrap_or_else(|e| panic!("{file}: {e}")))
}

/// Convert and check every region: non-empty and closed. Returns the
/// Geant4 registry and the region volumes (mm3).
fn convert(freg: &FlukaRegistry, opts: &FlukaToG4Options, what: &str) -> (Registry, Vec<(String, f64)>) {
    let c = fluka::to_geant4(freg, opts).unwrap_or_else(|e| panic!("{what}: {e}"));
    let g = c.model;
    let world = g.world.clone().unwrap();
    let m = mesh::Mesher::new(&g);
    let mut vols = vec![];
    for (n, lv) in &g.logical_volumes {
        if *n == world {
            continue;
        }
        let mm = mesh::Mesh::from_csg(&m.solid(&lv.solid).unwrap_or_else(|e| panic!("{what}: {n}: {e}")));
        let i = mm.info();
        assert!(!i.null && i.volume > 0.0, "{what}: region {n} is empty");
        // watertight and consistently oriented: every directed edge is
        // matched by its reverse (tangent surfaces, as in T105, leave
        // non-manifold edges shared by four triangles)
        let (open, _nonmanifold) = edge_defects(&mm);
        assert!(open == 0, "{what}: region {n} mesh has {open} open edges");
        vols.push((n.clone(), i.volume));
    }
    assert!(!vols.is_empty(), "{what}: no regions converted");
    (g, vols)
}

/// (unbalanced directed edges, edges used by more than two triangles)
fn edge_defects(m: &mesh::Mesh) -> (usize, usize) {
    let mut e = std::collections::HashMap::<(usize, usize), i32>::new();
    for t in &m.triangles {
        for k in 0..3 {
            *e.entry((t[k], t[(k + 1) % 3])).or_default() += 1;
        }
    }
    let open = e.iter().filter(|&(&(a, b), &n)| e.get(&(b, a)).copied().unwrap_or(0) != n).count();
    let multi = e.iter().filter(|&(&(a, b), &n)| a < b && n + e.get(&(b, a)).copied().unwrap_or(0) > 2).count();
    (open, multi)
}

/// The FLUKA models agree: same bodies (type and parameters), regions
/// (zones) and material assignments.
fn assert_same_fluka(a: &FlukaRegistry, b: &FlukaRegistry, what: &str) {
    let names = |r: &FlukaRegistry| r.bodies.keys().cloned().collect::<Vec<_>>();
    assert_eq!(names(a), names(b), "{what}: bodies");
    for (n, x) in &a.bodies {
        let y = &b.bodies[n];
        assert_eq!(x.body.type_name(), y.body.type_name(), "{what}: body {n}");
        let (p, q) = (x.body.fluka_parameters().unwrap(), y.body.fluka_parameters().unwrap());
        assert_eq!(p.len(), q.len(), "{what}: body {n}");
        for (u, v) in p.iter().zip(&q) {
            assert!((u - v).abs() <= 1e-9 * (1.0 + u.abs()), "{what}: body {n}: {p:?} vs {q:?}");
        }
    }
    let regions = |r: &FlukaRegistry| r.regions.iter().map(|(n, r)| (n.clone(), r.zones.iter().map(|z| z.to_fluka()).collect::<Vec<_>>())).collect::<Vec<_>>();
    assert_eq!(regions(a), regions(b), "{what}: regions");
    assert_eq!(a.assignments, b.assignments, "{what}: material assignments");
    assert_eq!(a.lattices.keys().collect::<Vec<_>>(), b.lattices.keys().collect::<Vec<_>>(), "{what}: lattices");
}

/// Write the model and read it back.
fn round_trip(freg: &FlukaRegistry, what: &str) {
    let text = fluka::write_string(freg).unwrap();
    let back = fluka::read_str(&text).unwrap_or_else(|e| panic!("{what}: written file: {e}\n{text}"));
    assert_same_fluka(freg, &back, what);
    for (n, r) in &freg.rotdefis {
        let (a, b) = (fluka::rotdefi_affine(r), fluka::rotdefi_affine(&back.rotdefis[n]));
        assert!((a.t - b.t).length() < 1e-9 && (a.m * Vec3::new(1.0, 2.0, 3.0) - b.m * Vec3::new(1.0, 2.0, 3.0)).length() < 1e-9, "{what}: ROT-DEFI {n}");
    }
}

/// Deterministic sample points in the box `[-s, s]^3`.
fn samples(s: f64) -> impl Iterator<Item = Vec3> {
    let mut x = 0x2545F4914F6CDD1Du64;
    std::iter::repeat_with(move || {
        let mut next = || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            (x as f64 / u64::MAX as f64) * 2.0 - 1.0
        };
        Vec3::new(next() * s, next() * s, next() * s)
    })
    .take(4000)
}

fn check_transformed(freg: &FlukaRegistry, opts: &FlukaToG4Options, bodies: &[&str], tr: Tr, what: &str) {
    let t = tr.affine();
    let inv = t.inverse();
    let mut moved = freg.clone();
    for b in bodies {
        let nb = moved.bodies.get_mut(*b).unwrap_or_else(|| panic!("{what}: no body {b}"));
        let orig = nb.body.clone();
        nb.body = orig.transformed(&t).unwrap();
        // the transformed body contains p exactly when the original
        // contains the back-transformed point
        for p in samples(3000.0) {
            let q = inv.apply(p);
            if (orig.contains(q)) != nb.body.contains(p) {
                // ignore points on the surface (to rounding)
                let near = [-1e-6, 1e-6].iter().any(|d| orig.grown(*d).contains(q) != orig.contains(q));
                assert!(near, "{what}: {b}: containment of {p:?} differs");
            }
        }
    }
    let (_, before) = convert(freg, opts, what);
    let (g, after) = convert(&moved, opts, what);
    // regions made only of transformed finite bodies scale / move with them
    for (r, region) in &freg.regions {
        let all_moved = region.bodies().iter().all(|b| bodies.contains(&b.as_str()));
        let finite = region.bodies().iter().all(|b| !freg.bodies[b].body.is_infinite());
        if !(all_moved && finite) {
            continue;
        }
        let lv = format!("{r}_lv");
        let v0 = before.iter().find(|x| x.0 == lv).unwrap().1;
        let v1 = after.iter().find(|x| x.0 == lv).unwrap().1;
        let expected = match tr {
            Tr::Expand(f) => v0 * f.powi(3),
            Tr::Translate(_) => v0,
        };
        assert!((v1 / expected - 1.0).abs() < 1e-6, "{what}: {r}: volume {v1}, expected {expected}");
        if let Tr::Translate(d) = tr {
            let m = mesh::Mesher::new(&g);
            let world = g.world.clone().unwrap();
            let pv = g.logical_volumes[&world].daughters.iter().find(|p| p.volume == lv).unwrap();
            let (lo, _) = g.daughter_mesh(&m, pv).unwrap().unwrap().bounding_box().unwrap();
            let (rlo, _) = analysis_bb(freg, opts, &lv);
            let shift = lo - rlo;
            assert!((shift - Vec3::new(d[0], d[1], d[2]) * 10.0).length() < 1e-6, "{what}: {r}: moved by {shift:?}");
        }
    }
}

/// Bounding box of a converted region, placed in the world.
fn analysis_bb(freg: &FlukaRegistry, opts: &FlukaToG4Options, lv: &str) -> (Vec3, Vec3) {
    let g = fluka::to_geant4(freg, opts).unwrap().model;
    let m = mesh::Mesher::new(&g);
    let world = g.world.clone().unwrap();
    let pv = g.logical_volumes[&world].daughters.iter().find(|p| p.volume == lv).unwrap();
    g.daughter_mesh(&m, pv).unwrap().unwrap().bounding_box().unwrap()
}

fn run_script(file: &str, length_safety: bool, world: Option<[f64; 3]>, coplanar: bool, tr: Option<(&[&str], Tr)>) {
    let Some(freg) = reference(file) else { return };
    let opts = options(length_safety, world);
    let (g, _) = convert(&freg, &opts, file);
    if coplanar {
        // neighbouring regions touch but must not overlap
        let world = g.world.clone().unwrap();
        let o = analysis::check_overlaps(&g, &world, false, &OverlapOptions { coplanar: false, ..Default::default() }).unwrap();
        let bad: Vec<_> = o.iter().filter(|x| matches!(x.kind, OverlapKind::Daughters { .. })).collect();
        assert!(bad.is_empty(), "{file}: {bad:#?}");
    }
    round_trip(&freg, file);
    if let Some((bodies, t)) = tr {
        check_transformed(&freg, &opts, bodies, t, file);
    }
}

macro_rules! script_tests {
    ($($name:ident: $file:literal, ls=$ls:expr, min=$min:expr, world=$world:expr, coplanar=$cop:expr, tr=$tr:expr;)*) => {$(
        #[test]
        fn $name() {
            let _minimise: bool = $min; // pyg4ometry's default, as rsg4ometry's
            run_script($file, $ls, $world, $cop, $tr);
        }
    )*};
}

script_tests! {
    t001_rpp: "T001_RPP.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t002_box: "T002_BOX.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t003_sph: "T003_SPH.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t004_rcc: "T004_RCC.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t005_rec: "T005_REC.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t006_trc: "T006_TRC.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t007_ell: "T007_ELL.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t008_raw: "T008_RAW.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t008_wed: "T008_WED.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t009_arb: "T009_ARB.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t010_xyp: "T010_XYP.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t010_xzp: "T010_XZP.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t010_yzp: "T010_YZP.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t011_pla: "T011_PLA.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t012_xcc: "T012_XCC.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t012_ycc: "T012_YCC.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t012_zcc: "T012_ZCC.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t013_xec: "T013_XEC.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t013_yec: "T013_YEC.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t013_zec: "T013_ZEC.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t014_qua: "T014_QUA.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t051_expansion: "T051_expansion.inp", ls=false, min=false, world=None, coplanar=false, tr=Some((&["RPP_BODY"], Tr::Expand(2.0)));
    t052_translation: "T052_translation.inp", ls=false, min=false, world=None, coplanar=false, tr=Some((&["RPP_BODY"], Tr::Translate([-10.0, -10.0, -10.0])));
    t090_lattice: "T090_lattice.inp", ls=false, min=false, world=Some([100.0, 100.0, 100.0]), coplanar=false, tr=None;
    t101_region_one_body: "T101_region_one_body.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t102_region_intersection_two_bodies: "T102_region_intersection_two_bodies.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t103_region_subtraction_two_bodies: "T103_region_subtraction_two_bodies.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t103_region_subtraction_two_bodies_rcc: "T103_region_subtraction_two_bodies_RCC.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t104_region_union_two_zones: "T104_region_union_two_zones.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t104_region_union_two_zones_2: "T104_region_union_two_zones_2.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t105_region_subzone_subtraction: "T105_region_subzone_subtraction.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t106_region_subzone_subtraction_with_union: "T106_region_subzone_subtraction_with_union.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t107_region_union_with_reused_bodies: "T107_region_union_with_reused_bodies.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t201_rpp_coplanar: "T201_RPP_coplanar.inp", ls=true, min=false, world=None, coplanar=true, tr=None;
    t202_box_coplanar: "T202_BOX_coplanar.inp", ls=true, min=false, world=None, coplanar=true, tr=None;
    t203_sph_coplanar: "T203_SPH_coplanar.inp", ls=true, min=false, world=None, coplanar=true, tr=None;
    t204_rcc_coplanar: "T204_RCC_coplanar.inp", ls=true, min=false, world=None, coplanar=true, tr=None;
    t205_rec_coplanar: "T205_REC_coplanar.inp", ls=true, min=false, world=None, coplanar=true, tr=None;
    t206_trc_coplanar: "T206_TRC_coplanar.inp", ls=true, min=false, world=None, coplanar=true, tr=None;
    t207_ell_coplanar: "T207_ELL_coplanar.inp", ls=false, min=false, world=None, coplanar=true, tr=None;
    t208_raw_coplanar: "T208_RAW_coplanar.inp", ls=true, min=false, world=None, coplanar=true, tr=None;
    t208_wed_coplanar: "T208_WED_coplanar.inp", ls=true, min=false, world=None, coplanar=true, tr=None;
    t210_pla_coplanar: "T210_PLA_coplanar.inp", ls=true, min=false, world=None, coplanar=true, tr=None;
    t210_xyp_coplanar: "T210_XYP_coplanar.inp", ls=true, min=false, world=None, coplanar=true, tr=None;
    t210_xzp_coplanar: "T210_ZXP_coplanar.inp", ls=true, min=false, world=None, coplanar=true, tr=None;
    t210_yzp_coplanar: "T210_YZP_coplanar.inp", ls=true, min=false, world=None, coplanar=true, tr=None;
    t212_xcc_coplanar: "T212_XCC_coplanar.inp", ls=true, min=false, world=None, coplanar=true, tr=None;
    t212_ycc_coplanar: "T212_YCC_coplanar.inp", ls=true, min=false, world=None, coplanar=true, tr=None;
    t212_zcc_coplanar: "T212_ZCC_coplanar.inp", ls=true, min=false, world=None, coplanar=true, tr=None;
    t213_xec_coplanar: "T213_XEC_coplanar.inp", ls=true, min=false, world=None, coplanar=true, tr=None;
    t213_yec_coplanar: "T213_YEC_coplanar.inp", ls=true, min=false, world=None, coplanar=true, tr=None;
    t213_zec_coplanar: "T213_ZEC_coplanar.inp", ls=true, min=false, world=None, coplanar=true, tr=None;
    t214_qua_coplanar: "T214_QUA_coplanar.inp", ls=false, min=false, world=None, coplanar=true, tr=None;
    t401_rpp_expansion: "T401_RPP_expansion.inp", ls=false, min=false, world=None, coplanar=false, tr=Some((&["RPP_BODY"], Tr::Expand(2.0)));
    t402_box_expansion: "T402_BOX_expansion.inp", ls=false, min=false, world=None, coplanar=false, tr=Some((&["BOX_BODY"], Tr::Expand(2.0)));
    t403_sph_expansion: "T403_SPH_expansion.inp", ls=false, min=false, world=None, coplanar=false, tr=Some((&["SPH_BODY"], Tr::Expand(2.0)));
    t404_rcc_expansion: "T404_RCC_expansion.inp", ls=false, min=false, world=None, coplanar=false, tr=Some((&["RCC_BODY"], Tr::Expand(2.0)));
    t405_rec_expansion: "T404_REC_expansion.inp", ls=false, min=false, world=None, coplanar=false, tr=Some((&["REC_BODY"], Tr::Expand(2.0)));
    t406_trc_expansion: "T406_TRC_expansion.inp", ls=false, min=false, world=None, coplanar=false, tr=Some((&["TRC_BODY"], Tr::Expand(2.0)));
    t407_ell_expansion: "T407_ELL_expansion.inp", ls=false, min=false, world=None, coplanar=false, tr=Some((&["ELL_BODY"], Tr::Expand(2.0)));
    t408_raw_expansion: "T408_RAW_expansion.inp", ls=false, min=false, world=None, coplanar=false, tr=Some((&["RAW_BODY"], Tr::Expand(2.0)));
    t408_wed_expansion: "T408_WED_expansion.inp", ls=false, min=false, world=None, coplanar=false, tr=Some((&["WED_BODY"], Tr::Expand(2.0)));
    t409_arb_expansion: "T409_ARB_expansion.inp", ls=false, min=false, world=None, coplanar=false, tr=Some((&["ARB_BODY"], Tr::Expand(0.5)));
    t410_xyp_expansion: "T410_XYP_expansion.inp", ls=false, min=false, world=None, coplanar=false, tr=Some((&["XYP_BODY"], Tr::Expand(2.0)));
    t410_xzp_expansion: "T410_XZP_expansion.inp", ls=false, min=false, world=None, coplanar=false, tr=Some((&["XZP_BODY"], Tr::Expand(2.0)));
    t410_yzp_expansion: "T410_YZP_expansion.inp", ls=false, min=false, world=None, coplanar=false, tr=Some((&["YZP_BODY"], Tr::Expand(2.0)));
    t411_pla_expansion: "T411_PLA_expansion.inp", ls=false, min=false, world=None, coplanar=false, tr=Some((&["PLA1_BODY"], Tr::Expand(2.0)));
    t412_xcc_expansion: "T412_XCC_expansion.inp", ls=false, min=false, world=None, coplanar=false, tr=Some((&["XCC_BODY"], Tr::Expand(2.0)));
    t412_ycc_expansion: "T412_YCC_expansion.inp", ls=false, min=false, world=None, coplanar=false, tr=Some((&["YCC_BODY"], Tr::Expand(2.0)));
    t412_zcc_expansion: "T412_ZCC_expansion.inp", ls=false, min=false, world=None, coplanar=false, tr=Some((&["ZCC_BODY"], Tr::Expand(2.0)));
    t413_xec_expansion: "T413_XEC_expansion.inp", ls=false, min=false, world=None, coplanar=false, tr=Some((&["XEC_BODY"], Tr::Expand(2.0)));
    t413_yec_expansion: "T413_YEC_expansion.inp", ls=false, min=false, world=None, coplanar=false, tr=Some((&["YEC_BODY"], Tr::Expand(2.0)));
    t413_zec_expansion: "T413_ZEC_expansion.inp", ls=false, min=false, world=None, coplanar=false, tr=Some((&["ZEC_BODY"], Tr::Expand(2.0)));
    t414_qua_expansion: "T414_QUA_expansion.inp", ls=false, min=false, world=None, coplanar=false, tr=Some((&["parab", "end1", "end2", "end3"], Tr::Expand(0.5)));
    t501_rpp_translation: "T501_RPP_translation.inp", ls=false, min=false, world=None, coplanar=false, tr=Some((&["RPP_BODY"], Tr::Translate([-20.0, -20.0, -20.0])));
    t502_box_translation: "T502_BOX_translation.inp", ls=false, min=false, world=None, coplanar=false, tr=Some((&["BOX_BODY"], Tr::Translate([-20.0, -20.0, -20.0])));
    t503_sph_translation: "T503_SPH_translation.inp", ls=false, min=false, world=None, coplanar=false, tr=Some((&["SPH_BODY"], Tr::Translate([-20.0, -20.0, -20.0])));
    t504_rcc_translation: "T504_RCC_translation.inp", ls=false, min=false, world=None, coplanar=false, tr=Some((&["RCC_BODY"], Tr::Translate([-20.0, -20.0, -20.0])));
    t505_rec_translation: "T505_REC_translation.inp", ls=false, min=false, world=None, coplanar=false, tr=Some((&["REC_BODY"], Tr::Translate([-20.0, -20.0, -20.0])));
    t506_trc_translation: "T506_TRC_translation.inp", ls=false, min=false, world=None, coplanar=false, tr=Some((&["TRC_BODY"], Tr::Translate([-20.0, -20.0, -20.0])));
    t507_ell_translation: "T507_ELL_translation.inp", ls=false, min=false, world=None, coplanar=false, tr=Some((&["ELL_BODY"], Tr::Translate([-20.0, -20.0, 20.0])));
    t508_raw_translation: "T508_RAW_translation.inp", ls=false, min=false, world=None, coplanar=false, tr=Some((&["RAW1_BODY", "RAW2_BODY"], Tr::Translate([-20.0, -20.0, -20.0])));
    t508_wed_translation: "T508_WED_translation.inp", ls=false, min=false, world=None, coplanar=false, tr=Some((&["WED1_BODY", "WED2_BODY"], Tr::Translate([-20.0, -20.0, -20.0])));
    t509_arb_translation: "T509_ARB_translation.inp", ls=false, min=false, world=None, coplanar=false, tr=Some((&["ARB_BODY"], Tr::Translate([10.0, 10.0, 10.0])));
    t510_xyp_translation: "T510_XYP_translation.inp", ls=false, min=false, world=None, coplanar=false, tr=Some((&["XZP_BODY"], Tr::Translate([0.0, -20.0, 0.0])));
    t510_xzp_translation: "T510_XZP_translation.inp", ls=false, min=false, world=None, coplanar=false, tr=Some((&["XZP_BODY"], Tr::Translate([0.0, -20.0, 0.0])));
    t510_yzp_translation: "T510_YZP_translation.inp", ls=false, min=false, world=None, coplanar=false, tr=Some((&["YZP_BODY"], Tr::Translate([-20.0, 0.0, 0.0])));
    t511_pla_translation: "T511_PLA_translation.inp", ls=false, min=false, world=None, coplanar=false, tr=Some((&["PLA1_BODY"], Tr::Translate([-20.0, -20.0, -20.0])));
    t512_xcc_translation: "T512_XCC_translation.inp", ls=false, min=false, world=None, coplanar=false, tr=Some((&["XCC_BODY"], Tr::Translate([-20.0, -20.0, -20.0])));
    t512_ycc_translation: "T512_YCC_translation.inp", ls=false, min=false, world=None, coplanar=false, tr=Some((&["YCC_BODY"], Tr::Translate([-20.0, -20.0, -20.0])));
    t512_zcc_translation: "T512_ZCC_translation.inp", ls=false, min=false, world=None, coplanar=false, tr=Some((&["ZCC_BODY"], Tr::Translate([-20.0, -20.0, -20.0])));
    t513_xec_translation: "T513_XEC_translation.inp", ls=false, min=false, world=None, coplanar=false, tr=Some((&["XEC_BODY"], Tr::Translate([-20.0, -20.0, -20.0])));
    t513_yec_translation: "T513_YEC_translation.inp", ls=false, min=false, world=None, coplanar=false, tr=Some((&["YEC_BODY"], Tr::Translate([-20.0, -20.0, -20.0])));
    t513_zec_translation: "T513_ZEC_translation.inp", ls=false, min=false, world=None, coplanar=false, tr=Some((&["ZEC_BODY"], Tr::Translate([-20.0, -20.0, -20.0])));
    t514_qua_translation: "T514_QUA_translation.inp", ls=false, min=false, world=None, coplanar=false, tr=Some((&["parab", "end1", "end2", "end3"], Tr::Translate([0.0, 0.0, -1000.0])));
    t601_rpp_rototranslation: "T601_RPP_rototranslation.inp", ls=false, min=false, world=Some([100.0, 100.0, 100.0]), coplanar=false, tr=None;
    t602_box_rototranslation: "T602_BOX_rototranslation.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t603_sph_rototranslation: "T603_SPH_rototranslation.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t604_rcc_rototranslation: "T604_RCC_rototranslation.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t605_rec_rototranslation: "T605_REC_rototranslation.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t606_trc_rototranslation: "T606_TRC_rototranslation.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t607_ell_rototranslation: "T607_ELL_rototranslation.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t608_raw_rototranslation: "T608_RAW_rototranslation.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t608_wed_rototranslation: "T608_WED_rototranslation.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t609_arb_rototranslation: "T609_ARB_rototranslation.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t610_xyp_rototranslation: "T610_XYP_rototranslation.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t610_xzp_rototranslation: "T610_XZP_rototranslation.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t610_yzp_rototranslation: "T610_YZP_rototranslation.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t611_pla_rototranslation: "T610_PLA_rototranslation.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t612_xcc_rototranslation: "T612_XCC_rototranslation.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t612_ycc_rototranslation: "T612_YCC_rototranslation.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t612_zcc_rototranslation: "T612_ZCC_rototranslation.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t613_xec_rototranslation: "T613_XEC_rototranslation.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t613_yec_rototranslation: "T613_YEC_rototranslation.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t613_zec_rototranslation: "T613_ZEC_rototranslation.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t614_qua_rototranslation: "T614_QUA_rototranslation.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t710_xyp_xzp_yzp_minimisation: "T710_XYP_ZXP_YZP_minimiation.inp", ls=true, min=true, world=None, coplanar=false, tr=None;
    t711_pla_minimisation: "T711_PLA_minimisation.inp", ls=true, min=true, world=None, coplanar=false, tr=None;
    t712_xcc_minimisation: "T712_XCC_minimisation.inp", ls=true, min=true, world=None, coplanar=false, tr=None;
    t712_ycc_minimisation: "T713_YCC_minimisation.inp", ls=true, min=true, world=None, coplanar=false, tr=None;
    t712_zcc_minimisation: "T713_ZCC_minimisation.inp", ls=true, min=true, world=None, coplanar=false, tr=None;
    t713_xec_minimisation: "T713_XEC_minimisation.inp", ls=true, min=true, world=None, coplanar=false, tr=None;
    t713_yec_minimisation: "T713_YEC_minimisation.inp", ls=true, min=true, world=None, coplanar=false, tr=None;
    t713_zec_minimisation: "T713_ZEC_minimisation.inp", ls=true, min=true, world=None, coplanar=false, tr=None;
    t801_filter_redundant_halfspaces: "T801_filter_redundant_halfspace.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t803_material_element: "T803_material_element.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t901_cube_from_xyp_xzp_yzp: "T901_cube_from_XYP_ZXP_YZP.inp", ls=false, min=false, world=None, coplanar=false, tr=None;
    t902_cube_from_six_plas: "T902_cube_from_six_PLAs.inp", ls=true, min=false, world=None, coplanar=false, tr=None;
}

// ---------- T209: the reference misses ARB_BODY2 ----------

/// `T209_ARB_coplanar`: the inner ARB (expanded by 0.5 and moved by 5 cm)
/// is never added to pyg4ometry's registry, so the reference file uses an
/// undefined body. The geometry is rebuilt here instead.
#[test]
fn t209_arb_coplanar() {
    if let Some(p) = testdata_file("fluka/T209_ARB_coplanar.inp") {
        let e = fluka::read_file(p).unwrap_err();
        assert!(e.to_string().contains("ARB_BODY2"), "{e}");
    }
    let mut f = FlukaRegistry::new();
    let arb = arb_body();
    let inner = arb.transformed(&Affine::new(Mat3::scale(Vec3::new(0.5, 0.5, 0.5)), Vec3::new(50.0, 50.0, 50.0))).unwrap();
    f.add_body("ARB_BODY", arb).unwrap();
    f.add_body("ARB_BODY2", inner).unwrap();
    f.add_region(Region::new("ARB_REG").with_zone(Zone::new().plus("ARB_BODY").minus("ARB_BODY2"))).unwrap();
    f.add_region(Region::new("ARB_REG2").with_zone(Zone::new().plus("ARB_BODY2"))).unwrap();
    f.assign_material("COPPER", "ARB_REG");
    f.assign_material("COPPER", "ARB_REG2");
    let (g, vols) = convert(&f, &options(false, None), "T209");
    // a 20 x 20 cm trapezoid prism (20 x 15 cm2 face) and its half size copy
    let full = 150.0 * 20.0 * 200.0 * 10.0;
    let v = |n: &str| vols.iter().find(|x| x.0 == n).unwrap().1;
    assert!((v("ARB_REG2_lv") / (full / 8.0) - 1.0).abs() < 1e-9);
    assert!((v("ARB_REG_lv") / (full * 7.0 / 8.0) - 1.0).abs() < 1e-9);
    let world = g.world.clone().unwrap();
    let o = analysis::check_overlaps(&g, &world, false, &OverlapOptions { coplanar: true, ..Default::default() }).unwrap();
    assert!(o.iter().all(|x| !matches!(x.kind, OverlapKind::Daughters { .. })), "{o:#?}");
    round_trip(&f, "T209");
}

fn arb_body() -> Body {
    let v = [[0., 0., 0.], [20., 0., 0.], [10., 20., 0.], [0., 20., 0.], [0., 0., 20.], [20., 0., 20.], [10., 20., 20.], [0., 20., 20.]];
    let mut p: Vec<f64> = v.iter().flatten().copied().collect();
    p.extend([4321.0, 5678.0, 2376.0, 1584.0, 3487.0, 1265.0]);
    Body::from_fluka("ARB", &p).unwrap()
}

// ---------- the scripts rebuilt with the Rust API ----------

/// Bodies in FLUKA units (cm), as pyg4ometry's Python API.
fn body(f: &mut FlukaRegistry, name: &str, kind: &str, p: &[f64]) {
    f.add_body(name, Body::from_fluka(kind, p).unwrap()).unwrap();
}

fn region(f: &mut FlukaRegistry, name: &str, zones: Vec<Zone>, material: &str) {
    let mut r = Region::new(name);
    for z in zones {
        r = r.with_zone(z);
    }
    f.add_region(r).unwrap();
    f.assign_material(material, name);
}

/// Build with `build`, compare with the reference, convert.
fn rebuilt(file: &str, build: impl Fn(&mut FlukaRegistry)) -> FlukaRegistry {
    let mut f = FlukaRegistry::new();
    build(&mut f);
    if let Some(r) = reference(file) {
        assert_same_fluka(&r, &f, file);
    }
    convert(&f, &options(false, None), file);
    f
}

fn one_body(file: &str, name: &str, kind: &str, p: &[f64], reg: &str) {
    rebuilt(file, |f| {
        body(f, name, kind, p);
        region(f, reg, vec![Zone::new().plus(name)], "COPPER");
    });
}

#[test]
fn rebuilt_t001_to_t007_single_bodies() {
    one_body("T001_RPP.inp", "RPP_BODY", "RPP", &[0., 10., 0., 10., 0., 10.], "RPP_REG");
    one_body("T002_BOX.inp", "BOX_BODY", "BOX", &[0., 0., 0., 20., 0., 0., 0., 20., 0., 0., 0., 20.], "BOX_REG");
    one_body("T003_SPH.inp", "SPH_BODY", "SPH", &[10., 10., 10., 10.], "SPH_REG");
    one_body("T004_RCC.inp", "RCC_BODY", "RCC", &[0., 0., 0., 5., 5., 5., 2.5], "RCC_REG");
    // REC: semi-major axis perpendicular to the direction and the
    // semi-minor axis, twice as long
    let (d, minor) = (Vec3::new(3.0, 3.0, 3.0), Vec3::new(0.5, -1.0, 0.5));
    let major = d.cross(minor).normalized() * (2.0 * minor.length());
    let mut p = vec![0., 0., 0., 3., 3., 3.];
    p.extend(minor.to_array());
    p.extend(major.to_array());
    let f = rebuilt("T005_REC.inp", |f| {
        body(f, "REC_BODY", "REC", &p);
        region(f, "REC_REG", vec![Zone::new().plus("REC_BODY")], "COPPER");
    });
    // pi a b h
    let (_, v) = convert(&f, &options(false, None), "T005");
    let exact = std::f64::consts::PI * minor.length() * major.length() * d.length() * 1000.0;
    assert!((v[0].1 / exact - 1.0).abs() < 0.03, "{} vs {exact}", v[0].1);
    one_body("T006_TRC.inp", "TRC_BODY", "TRC", &[0., 0., 0., 5., 5., 5., 5., 2.], "TRC_REG");
    one_body("T007_ELL.inp", "ELL_BODY", "ELL", &[20., 5., 0., 20., 15., 0., 20.], "ELL_REG");
}

#[test]
fn rebuilt_t008_raw_wed() {
    for (file, kind, b1, b2, reg) in [
        ("T008_RAW.inp", "RAW", "RAW1_BODY", "RAW2_BODY", "RAW_REG"),
        ("T008_WED.inp", "WED", "WED1_BODY", "WED2_BODY", "WED_REG"),
    ] {
        // RAW: vertex, two transverse sides, length; WED: vertex, side,
        // length, side (the same wedges)
        let (p1, p2): (Vec<f64>, Vec<f64>) = if kind == "RAW" {
            (vec![20., 20., 20., -20., 0., 0., 0., 0., -20., 0., -20., 0.], vec![0., 0., 0., 20., 0., 0., 0., 0., 20., 0., 20., 0.])
        } else {
            (vec![20., 20., 20., -20., 0., 0., 0., 0., -20., 0., -20., 0.], vec![0., 0., 0., 20., 0., 0., 0., 0., 20., 0., 20., 0.])
        };
        let f = rebuilt(file, |f| {
            body(f, b1, kind, &p1);
            body(f, b2, kind, &p2);
            region(f, reg, vec![Zone::new().plus(b1), Zone::new().plus(b2)], "COPPER");
        });
        // two half cubes of 20 cm make the cube
        let (_, v) = convert(&f, &options(false, None), file);
        assert!((v[0].1 / 8.0e6 - 1.0).abs() < 1e-9, "{file}: {}", v[0].1);
    }
}

#[test]
fn rebuilt_t009_arb() {
    let f = rebuilt("T009_ARB.inp", |f| {
        f.add_body("ARB_BODY", arb_body()).unwrap();
        region(f, "ARB_REG", vec![Zone::new().plus("ARB_BODY")], "COPPER");
    });
    let (_, v) = convert(&f, &options(false, None), "T009");
    assert!((v[0].1 / 6.0e6 - 1.0).abs() < 1e-9, "{}", v[0].1);
}

#[test]
fn rebuilt_t010_t011_half_spaces() {
    for (file, kind, name) in [("T010_XYP.inp", "XYP", "XYP_BODY"), ("T010_XZP.inp", "XZP", "XZP_BODY"), ("T010_YZP.inp", "YZP", "YZP_BODY")] {
        one_body(file, name, kind, &[20.0], "REG_INF");
    }
    one_body("T011_PLA.inp", "PLA1_BODY", "PLA", &[1., 1., 1., 0., 0., 0.], "REG_INF");
}

#[test]
fn rebuilt_t012_t013_cylinders() {
    for (file, kind, p, planes) in [
        ("T012_XCC.inp", "XCC", vec![0., 0., 20.], ("YZP", "YZP1_BODY", "YZP2_BODY")),
        ("T012_YCC.inp", "YCC", vec![0., 0., 20.], ("XZP", "XZP1_BODY", "XZP2_BODY")),
        ("T012_ZCC.inp", "ZCC", vec![0., 0., 20.], ("XYP", "XYP1_BODY", "XYP2_BODY")),
        ("T013_XEC.inp", "XEC", vec![0., 0., 20., 10.], ("YZP", "YZP1_BODY", "YZP2_BODY")),
        ("T013_YEC.inp", "YEC", vec![0., 0., 20., 10.], ("XZP", "XZP1_BODY", "XZP2_BODY")),
        ("T013_ZEC.inp", "ZEC", vec![0., 0., 20., 10.], ("XYP", "XYP1_BODY", "XYP2_BODY")),
    ] {
        let name = format!("{kind}_BODY");
        let f = rebuilt(file, |f| {
            body(f, &name, kind, &p);
            body(f, planes.1, planes.0, &[20.0]);
            body(f, planes.2, planes.0, &[0.0]);
            region(f, "REG_INF", vec![Zone::new().plus(&name).plus(planes.1).minus(planes.2)], "COPPER");
        });
        // 20 cm long (elliptical) cylinder
        let area = if p.len() == 3 { std::f64::consts::PI * 400.0 } else { std::f64::consts::PI * 200.0 };
        let (_, v) = convert(&f, &options(false, None), file);
        assert!((v[0].1 / (area * 20.0 * 1000.0) - 1.0).abs() < 0.03, "{file}: {}", v[0].1);
    }
}

#[test]
fn rebuilt_t014_qua() {
    let mut f = FlukaRegistry::new();
    body(&mut f, "parab", "QUA", &[0.006, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, -200.]);
    body(&mut f, "end1", "XYP", &[1000.]);
    body(&mut f, "end2", "XYP", &[0.]);
    body(&mut f, "end3", "XZP", &[100.]);
    region(&mut f, "QUA_REG", vec![Zone::new().plus("parab").plus("end1").minus("end2").minus("end3")], "COPPER");
    if let Some(r) = reference("T014_QUA.inp") {
        assert_same_fluka(&r, &f, "T014");
    }
    // the script's bounding box (mm) does not enclose the region (cm
    // reference), so use the automatic one: y < 200 - 0.006 x^2, y > 100
    let (_, v) = convert(&f, &options(false, None), "T014");
    let x0 = (100.0f64 / 0.006).sqrt();
    let exact = (2.0 * 100.0 * x0 - 2.0 * 0.006 * x0.powi(3) / 3.0) * 1000.0 * 1000.0;
    assert!((v[0].1 / exact - 1.0).abs() < 0.02, "{} vs {exact}", v[0].1);
}

#[test]
fn rebuilt_t101_to_t107_regions() {
    let rpp1 = |f: &mut FlukaRegistry| body(f, "RPP_BODY1", "RPP", &[0., 10., 0., 10., 0., 10.]);
    let rpp2 = |f: &mut FlukaRegistry| body(f, "RPP_BODY2", "RPP", &[5., 15., 0., 10., 0., 10.]);
    one_body("T101_region_one_body.inp", "RPP_BODY", "RPP", &[0., 10., 0., 10., 0., 10.], "RPP_REG");
    let check = |f: &FlukaRegistry, file: &str, exact: f64| {
        let (_, v) = convert(f, &options(false, None), file);
        assert!((v[0].1 / exact - 1.0).abs() < 1e-6, "{file}: {} vs {exact}", v[0].1);
    };
    let f = rebuilt("T102_region_intersection_two_bodies.inp", |f| {
        rpp1(f);
        rpp2(f);
        region(f, "RPP_REG", vec![Zone::new().plus("RPP_BODY1").plus("RPP_BODY2")], "COPPER");
    });
    check(&f, "T102", 0.5e6);
    let f = rebuilt("T103_region_subtraction_two_bodies.inp", |f| {
        rpp1(f);
        rpp2(f);
        region(f, "RPP_REG", vec![Zone::new().plus("RPP_BODY1").minus("RPP_BODY2")], "COPPER");
    });
    check(&f, "T103", 0.5e6);
    rebuilt("T103_region_subtraction_two_bodies_RCC.inp", |f| {
        body(f, "RCC1_BODY", "RCC", &[0., 0., 0., 5., 5., 5., 2.5]);
        body(f, "RCC2_BODY", "RCC", &[-1., -1., -1., 6., 6., 6., 1.25]);
        region(f, "RCC_REG", vec![Zone::new().plus("RCC1_BODY").minus("RCC2_BODY")], "COPPER");
    });
    let f = rebuilt("T104_region_union_two_zones.inp", |f| {
        rpp1(f);
        rpp2(f);
        region(f, "RPP_REG", vec![Zone::new().plus("RPP_BODY1"), Zone::new().plus("RPP_BODY2")], "COPPER");
    });
    check(&f, "T104", 1.5e6);
    rebuilt("T104_region_union_two_zones_2.inp", |f| {
        body(f, "TRC_BODY", "TRC", &[0., 0., 0., 5., 5., 5., 5., 2.]);
        body(f, "TRC2_BODY", "TRC", &[4., 4., 4., 5., 5., 5., 5., 2.]);
        region(f, "TRC_REG", vec![Zone::new().plus("TRC_BODY"), Zone::new().plus("TRC2_BODY")], "COPPER");
    });
    // 40 cm cube minus (20 cm square column minus its inscribed cylinder)
    let sub = |f: &mut FlukaRegistry, b1: &str, b2: &str| {
        body(f, b1, "RPP", &[-20., 20., -20., 20., -20., 20.]);
        body(f, b2, "RPP", &[-10., 10., -10., 10., -30., 30.]);
        body(f, "ZCC_BODY", "ZCC", &[0., 0., 10.]);
    };
    let f = rebuilt("T105_region_subzone_subtraction.inp", |f| {
        sub(f, "RPP_BODY", "RPP2_BODY");
        region(f, "RPP_REG", vec![Zone::new().plus("RPP_BODY").minus_sub(vec![Zone::new().plus("RPP2_BODY").minus("ZCC_BODY")])], "COPPER");
    });
    let corners = (400.0 - std::f64::consts::PI * 100.0) * 40.0 * 1000.0;
    // (the 16-sided polygonal cylinder is ~2.5% smaller in section)
    let (_, v) = convert(&f, &options(false, None), "T105");
    assert!((v[0].1 / (64.0e6 - corners) - 1.0).abs() < 1e-2, "{}", v[0].1);
    rebuilt("T106_region_subzone_subtraction_with_union.inp", |f| {
        body(f, "RPP_BODY1", "RPP", &[-20., 20., -20., 20., -20., 20.]);
        body(f, "RPP2_BODY2", "RPP", &[-10., 10., -10., 10., -30., 30.]);
        body(f, "RPP_BODY3", "RPP", &[0., 20., -20., 20., -20., 20.]);
        body(f, "ZCC_BODY", "ZCC", &[0., 0., 10.]);
        region(
            f,
            "RPP_REG",
            vec![Zone::new().plus("RPP_BODY1").minus_sub(vec![Zone::new().plus("RPP2_BODY2").minus("ZCC_BODY")]), Zone::new().plus("RPP_BODY3")],
            "COPPER",
        );
    });
    rebuilt("T107_region_union_with_reused_bodies.inp", |f| {
        body(f, "RPP_BODY", "RPP", &[0., 20., 0., 20., 0., 20.]);
        body(f, "RCC_BODY", "RCC", &[0., 0., 20., 0., 20., 0., 10.]);
        region(f, "REG_INF", vec![Zone::new().plus("RPP_BODY"), Zone::new().plus("RCC_BODY").minus("RPP_BODY")], "COPPER");
    });
}

/// `T801_filter_redundant_halfspaces`: half spaces far from the box are
/// dropped from the converted zone.
#[test]
fn rebuilt_t801_filter_redundant_halfspaces() {
    let far = 10000.0;
    let f = rebuilt("T801_filter_redundant_halfspace.inp", |f| {
        body(f, "RPP_BODY", "RPP", &[0., 10., 0., 10., 0., 10.]);
        body(f, "XZP", "XZP", &[far]);
        body(f, "XZPsub", "XZP", &[-far]);
        body(f, "YZP", "YZP", &[far]);
        body(f, "YZPsub", "YZP", &[-far]);
        body(f, "XYP", "XYP", &[far]);
        body(f, "XYPsub", "XYP", &[-far]);
        body(f, "PLA", "PLA", &[1., 1., 1., far, far, far]);
        body(f, "PLAsub", "PLA", &[1., 1., 1., -far, -far, -far]);
        body(f, "PLAint", "PLA", &[1., 1., 1., 3., 3., 3.]);
        let z = Zone::new().plus("RPP_BODY").plus("XYP").plus("XZP").plus("YZP").plus("PLA").plus("PLAint");
        let z = z.minus("XZPsub").minus("YZPsub").minus("XYPsub").minus("PLAsub");
        region(f, "RPP_REG", vec![z], "COPPER");
    });
    assert_eq!(f.regions["RPP_REG"].bodies().len(), 10);
    let g = fluka::to_geant4(&f, &options(false, None)).unwrap().model;
    // pyg4ometry keeps 4 solids (world, rpp, PLAint and their
    // intersection); rsg4ometry also keeps its zone / clip solids, but
    // likewise only the two bodies that cut the box
    let bodies: Vec<_> = g.solids.keys().filter(|n| n.starts_with("body_")).cloned().collect();
    assert_eq!(bodies, ["body_RPP_BODY", "body_PLAint"]);
    // the corner of the cube below x + y + z = 9 cm: 1000 - (9^3 / 6 cm3 ... )
    let (_, v) = convert(&f, &options(false, None), "T801");
    let exact = 9.0f64.powi(3) / 6.0 * 1000.0;
    assert!((v[0].1 / exact - 1.0).abs() < 1e-6, "{} vs {exact}", v[0].1);
}

#[test]
fn rebuilt_t803_material_element() {
    let f = rebuilt("T803_material_element.inp", |f| {
        f.add_material(FlukaMaterial::Element { name: "FRANCIUM".into(), z: 87.0, atomic_mass: None, density: 2.48, mass_number: None });
        body(f, "RPP_BODY", "RPP", &[0., 10., 0., 10., 0., 10.]);
        region(f, "RPP_REG", vec![Zone::new().plus("RPP_BODY")], "FRANCIUM");
    });
    let r = reference("T803_material_element.inp");
    if let Some(r) = r {
        assert_eq!(r.materials["FRANCIUM"], f.materials["FRANCIUM"]);
    }
    let text = fluka::write_string(&f).unwrap();
    let card = text.lines().find(|l| l.contains("MATERIAL") && l.contains("FRANCIUM")).unwrap();
    assert!(card.contains("87") && card.contains("2.48"), "{card}");
    let g = fluka::to_geant4(&f, &options(false, None)).unwrap().model;
    let lv = &g.logical_volumes["RPP_REG_lv"];
    assert!((g.material_density(&lv.material).unwrap() - 2.48).abs() < 1e-12);
}

#[test]
fn t804_to_t806_compound_materials() {
    // not run by pyg4ometry's test_Fluka.py (no reference files)
    for (ft, z, d, fr) in [(FractionType::Mass, (87.0, 99.0), (2.48, 8.84), (2.0, 3.0)), (FractionType::Volume, (87.0, 99.0), (2.0, 8.0), (1.0, 1.0)), (FractionType::Atomic, (50.0, 100.0), (2.0, 8.0), (0.5, 0.5))] {
        let mut f = FlukaRegistry::new();
        f.add_material(FlukaMaterial::Element { name: "FRANCIUM".into(), z: z.0, atomic_mass: None, density: d.0, mass_number: None });
        f.add_material(FlukaMaterial::Element { name: "EINSTEIN".into(), z: z.1, atomic_mass: None, density: d.1, mass_number: None });
        f.add_material(FlukaMaterial::Compound { name: "Fr2Es3".into(), density: 7.5, fractions: vec![("FRANCIUM".into(), fr.0), ("EINSTEIN".into(), fr.1)], fraction_type: ft });
        body(&mut f, "RPP_BODY", "RPP", &[0., 10., 0., 10., 0., 10.]);
        region(&mut f, "RPP_REG", vec![Zone::new().plus("RPP_BODY")], "Fr2Es3");
        let back = fluka::read_str(&fluka::write_string(&f).unwrap()).unwrap();
        assert_eq!(back.materials["Fr2Es3"], f.materials["Fr2Es3"], "{ft:?}");
        let g = fluka::to_geant4(&f, &options(false, None)).unwrap().model;
        assert!((g.material_density(&g.logical_volumes["RPP_REG_lv"].material).unwrap() - 7.5).abs() < 1e-12);
    }
}

#[test]
fn rebuilt_t901_t902_cubes_from_half_spaces() {
    let f = rebuilt("T901_cube_from_XYP_ZXP_YZP.inp", |f| {
        for (k, n) in [("XYP", "XYP"), ("XZP", "XZP"), ("YZP", "YZP")] {
            body(f, &format!("{n}1_BODY"), k, &[0.0]);
            body(f, &format!("{n}2_BODY"), k, &[20.0]);
        }
        // pyg4ometry's Zone writes the intersections, then the subtractions
        let z = Zone::new().plus("XYP2_BODY").plus("XZP2_BODY").plus("YZP2_BODY").minus("XYP1_BODY").minus("XZP1_BODY").minus("YZP1_BODY");
        region(f, "REG_INF", vec![z], "COPPER");
    });
    let (_, v) = convert(&f, &options(false, None), "T901");
    assert!((v[0].1 / 8.0e6 - 1.0).abs() < 1e-9);
    let f = rebuilt("T902_cube_from_six_PLAs.inp", |f| {
        body(f, "PLA_A1_BODY", "PLA", &[0., 0., 20., 0., 0., 20.]);
        body(f, "PLA_A2_BODY", "PLA", &[0., 0., 20., 0., 0., 0.]);
        body(f, "PLA_B1_BODY", "PLA", &[0., 20., 0., 0., 20., 0.]);
        body(f, "PLA_B2_BODY", "PLA", &[0., 20., 0., 0., 0., 0.]);
        body(f, "PLA_C1_BODY", "PLA", &[20., 0., 0., 20., 0., 0.]);
        body(f, "PLA_C2_BODY", "PLA", &[20., 0., 0., 0., 0., 0.]);
        let z = Zone::new().plus("PLA_A1_BODY").plus("PLA_B1_BODY").plus("PLA_C1_BODY").minus("PLA_A2_BODY").minus("PLA_B2_BODY").minus("PLA_C2_BODY");
        region(f, "REG_INF1", vec![z], "IRON");
    });
    let (_, v) = convert(&f, &options(true, None), "T902");
    assert!((v[0].1 / 8.0e6 - 1.0).abs() < 1e-5);
}

/// `T601_RPP_rototranslation` rebuilt: `rotoTranslationFromTra2` gives
/// the reference's ROT-DEFI cards.
#[test]
fn rebuilt_t601_rototranslation() {
    let q = std::f64::consts::FRAC_PI_4;
    let cards = fluka::rotdefis_from_tra2("rppTRF", [q, q, q], Vec3::new(0.0, 0.0, 20.0));
    assert_eq!(cards.len(), 4);
    assert_eq!(cards.iter().map(|c| c.axis).collect::<Vec<_>>(), [RotAxis::X, RotAxis::Y, RotAxis::Z, RotAxis::Z]);
    assert!(cards[..3].iter().all(|c| (c.azimuth + 45.0).abs() < 1e-12 && c.polar == 0.0));
    // pyg4ometry's RotoTranslation.toCard writes the axis code (1, 2, 3)
    // as WHAT(1), which FLUKA, pyg4ometry's own reader and rsg4ometry read
    // as transformation index 1, 2, 3 about z: the reference holds the
    // cards with that encoding
    if let Some(r) = reference("T601_RPP_rototranslation.inp") {
        let refc = &r.rotdefis["rppTRF"];
        assert_eq!(refc.len(), cards.len());
        for (k, (a, b)) in cards.iter().zip(refc).enumerate() {
            assert_eq!((a.polar, a.azimuth, a.translation), (b.polar, b.azimuth, b.translation));
            if k < 3 {
                assert_eq!(b.index, Some(k as i32 + 1), "pyg4ometry axis code");
            }
        }
    }
    // rsg4ometry writes the axis in WHAT(1) so that it reads back
    let mut f = FlukaRegistry::new();
    for c in &cards {
        f.add_rotdefi(c.clone());
    }
    body(&mut f, "RPP_BODY", "RPP", &[0., 10., 0., 10., 0., 10.]);
    region(&mut f, "RPP_REG", vec![Zone::new().plus("RPP_BODY")], "COPPER");
    let back = fluka::read_str(&fluka::write_string(&f).unwrap()).unwrap();
    let (a, b) = (fluka::rotdefi_affine(&cards), fluka::rotdefi_affine(&back.rotdefis["rppTRF"]));
    for p in samples(100.0).take(20) {
        assert!((a.apply(p) - b.apply(p)).length() < 1e-9);
    }
}

// ---------- registry and roto-translation store tests ----------

#[test]
fn empty_registry() {
    // pyg4ometry raises ValueError (or converts nothing)
    let f = FlukaRegistry::new();
    match fluka::to_geant4(&f, &Default::default()) {
        Err(_) => {}
        Ok(c) => assert_eq!(c.model.logical_volumes.len(), 1),
    }
}

fn random_tra2(name: &str, k: u64) -> Vec<RotDefi> {
    let a = (k as f64 * 0.37).fract() * std::f64::consts::PI;
    fluka::rotdefis_from_tra2(name, [a, a, a], Vec3::new(0.0, 0.0, 20.0))
}

#[test]
fn rototranslation_store() {
    let mut f = FlukaRegistry::new();
    assert!(f.rotdefis.is_empty());
    for c in random_tra2("rppTRF", 1) {
        c.validate().unwrap();
        f.add_rotdefi(c);
    }
    assert_eq!(f.rotdefis.len(), 1);
    assert_eq!(f.rotdefis["rppTRF"].len(), 4);
    f.transform("rppTRF").unwrap();
    f.transform("-rppTRF").unwrap();
    assert!(f.transform("asdasd").is_err());
    f.rotdefis.shift_remove("rppTRF");
    assert!(f.rotdefis.is_empty());
    // several transformations keep their order
    for (k, n) in ["rtrans1", "rtrans2", "rtrans3"].iter().enumerate() {
        for c in random_tra2(n, k as u64) {
            f.add_rotdefi(c);
        }
    }
    f.rotdefis.shift_remove("rtrans1");
    assert_eq!(f.rotdefis.keys().collect::<Vec<_>>(), ["rtrans2", "rtrans3"]);
    // angles out of range are rejected
    assert!(RotDefi::new("bad", RotAxis::X, 200.0, 0.0, Vec3::ZERO).validate().is_err());
    assert!(RotDefi::new("bad", RotAxis::X, 0.0, -190.0, Vec3::ZERO).validate().is_err());
}
