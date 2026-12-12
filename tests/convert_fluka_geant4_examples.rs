//! Port of pyg4ometry's `tests/convert/test_fluka2Geant4Examples.py`:
//! FLUKA example inputs convert to Geant4, write as GDML (with a BDSIM
//! gmad tester) that reads back with the same daughters of the world,
//! and the overlap check of the converted geometry. pyg4ometry expects no
//! overlaps (and marks these tests slow); the inputs do overlap, so here
//! the tests expect exactly the overlaps the FLUKA regions have, each
//! confirmed by sampling the regions themselves.

mod common;
use common::*;
use rsg4ometry::analysis::{self, OverlapOptions};
use rsg4ometry::*;

const EXAMPLES: [&str; 2] = ["fluka/TCC2-TDC85_tunnels_3.inp", "fluka/TCC2-TDC85_tunnels_T4.inp"];

fn daughter_names(reg: &Registry) -> Vec<String> {
    let world = reg.world.clone().unwrap();
    let mut v: Vec<String> = reg.logical_volumes[&world].daughters.iter().map(|pv| pv.volume.clone()).collect();
    v.sort();
    v
}

fn convert_example(rel: &str) -> Option<Registry> {
    let p = testdata_file(rel)?;
    let f = fluka::read_file(&p).unwrap_or_else(|e| panic!("{rel}: {e}"));
    let g = fluka::to_geant4(&f, &Default::default()).unwrap_or_else(|e| panic!("{rel}: {e}")).model;
    assert!(!daughter_names(&g).is_empty(), "{rel}: empty world");
    Some(g)
}

fn example_gdml(rel: &str) {
    let Some(g) = convert_example(rel) else { return };
    let stem = std::path::Path::new(rel).file_stem().unwrap().to_str().unwrap().to_string();
    let dir = tmpdir(&format!("fluka2geant4_{stem}"));
    let gdml_name = format!("{stem}.gdml");
    gdml::write_file(&g, dir.join(&gdml_name)).unwrap();
    gdml::write_gmad_tester(&g, dir.join(format!("{stem}.gmad")), &gdml_name).unwrap();
    let gmad = std::fs::read_to_string(dir.join(format!("{stem}.gmad"))).unwrap();
    assert!(gmad.contains(&format!("geometry=\"gdml:{gdml_name}\"")), "{gmad}");
    // the converted geometry must be valid GDML
    let reread = gdml::read_file(dir.join(&gdml_name)).unwrap_or_else(|e| panic!("{rel}: written GDML: {e}"));
    assert_eq!(daughter_names(&reread), daughter_names(&g));
}

/// Check the overlaps of a converted example: exactly the `expected`
/// pairs of regions (physical volumes `<region>_pv`) overlap, and each
/// overlap is genuine, with a point inside both FLUKA regions (sampled in
/// the bounding box of the meshes' intersection, with a fixed seed).
/// Returns the overlaps.
fn example_overlaps(rel: &str, expected: &[(&str, &str)]) -> Vec<analysis::Overlap> {
    let Some(p) = testdata_file(rel) else { return Vec::new() };
    let f = fluka::read_file(&p).unwrap();
    let g = fluka::to_geant4(&f, &Default::default()).unwrap().model;
    let world = g.world.clone().unwrap();
    let overlaps = analysis::check_overlaps(&g, &world, true, &OverlapOptions::default()).unwrap();
    let pair = |o: &analysis::Overlap| match &o.kind {
        analysis::OverlapKind::Daughters { a, b } => (a.trim_end_matches("_pv").to_string(), b.trim_end_matches("_pv").to_string()),
        k => panic!("{rel}: unexpected {k:?}"),
    };
    let mut found: Vec<(String, String)> = overlaps.iter().map(pair).collect();
    found.sort();
    let mut want: Vec<(String, String)> = expected.iter().map(|(a, b)| (a.to_string(), b.to_string())).collect();
    want.sort();
    assert_eq!(found, want, "{rel}");

    let m = mesh::Mesher::new(&g);
    let placed = analysis::flatten(&g, &world, Some(1)).unwrap();
    let region_mesh = |r: &str| placed.iter().find(|p| p.path.ends_with(&format!("/{r}_pv"))).unwrap().mesh(&m).unwrap();
    let mut seed = 0x9e3779b97f4a7c15u64;
    let mut rnd = move || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        seed as f64 / u64::MAX as f64
    };
    for (a, b) in &found {
        let (lo, hi) = region_mesh(a).intersect(&region_mesh(b)).bounding_box().unwrap();
        let inside_both = (0..400_000).any(|_| {
            let q = math::v3(lo.x + (hi.x - lo.x) * rnd(), lo.y + (hi.y - lo.y) * rnd(), lo.z + (hi.z - lo.z) * rnd());
            f.region_contains(a, q).unwrap() && f.region_contains(b, q).unwrap()
        });
        assert!(inside_both, "{rel}: {a} and {b} reported overlapping, but no sampled point is in both FLUKA regions");
    }
    overlaps
}

#[test]
fn fluka2geant4_example_gdml_tunnels_3() {
    example_gdml(EXAMPLES[0]);
}

#[test]
fn fluka2geant4_example_gdml_tunnels_t4() {
    example_gdml(EXAMPLES[1]);
}

#[test]
fn fluka2geant4_example_overlaps_tunnels_3() {
    example_overlaps(
        EXAMPLES[0],
        &[
            ("VOID_EXT", "XXRSOIL"),
            ("XXRC8A1", "XXRC8A2"),
            ("XXRC8A1", "XXRCT3C3"),
            ("XXRC8A2", "XXRCC2A"),
            ("XXRC8A2", "XXRCC2C"),
            ("XXRC8A2", "XXRCC2O0"),
            ("XXRC8A2", "XXRCT3C1"),
            ("XXRC8A2", "XXRCT3C3"),
            ("XXRC8A2", "XXRCT3O0"),
            ("XXRC8C1", "XXRCT3C3"),
            ("XXRC8C1", "XXRCT3O0"),
            ("XXRC8O0", "XXRCT3C3"),
            ("XXRCT3C3", "XXRCC2C"),
            ("XXRCT3C3", "XXRCC2O0"),
            ("XXRCT3C3", "XXRCT3C1"),
            ("XXRCT3C3", "XXRCT3O0"),
            ("XXRCT3O0", "XXRCT3C1"),
            ("XXRDPA", "XXRC8A2"),
            ("XXRDPA", "XXRCT3C3"),
            ("XXRDPA", "XXRCT3O0"),
            ("XXRDPA", "XXRTMA"),
            ("XXROAIR", "XXRC8A1"),
            ("XXROAIR", "XXRCT3C1"),
            ("XXROAIR", "XXRCT3C3"),
            ("XXROAIR", "XXRRC"),
            ("XXROAIR", "XXRT85O0"),
            ("XXRSOIL", "XXRC8A2"),
            ("XXRSOIL", "XXRCT3C3"),
            ("XXRSOIL", "XXRCT3O0"),
            ("XXRSOIL", "XXRDPA"),
            ("XXRSOIL", "XXRLR"),
            ("XXRSOIL", "XXRTMA"),
            ("XXRT85DP", "XXRC8A2"),
            ("XXRT85DP", "XXRCT3C3"),
            ("XXRT85O0", "XXRT85CA"),
            ("XXRTMA", "XXRC8A1"),
            ("XXRTMA", "XXRC8A2"),
            ("XXRTMA", "XXRCC2C"),
            ("XXRTMA", "XXRCC2O0"),
            ("XXRTMA", "XXRCT3C1"),
            ("XXRTMA", "XXRCT3C3"),
            ("XXRTMA", "XXRCT3O0"),
            ("XXRTMA", "XXRT85DP"),
        ],
    );
}

/// Regression too: of the 11 overlaps once reported for tunnels_T4, 9 were
/// artefacts of the mesh booleans (a coplanar face left over far from the
/// origin, pieces leaked through cracks in region meshes) with no point
/// inside both FLUKA regions.
#[test]
fn fluka2geant4_example_overlaps_tunnels_t4() {
    let overlaps = example_overlaps(EXAMPLES[1], &[("XXROAIR", "XXRCT3C1"), ("XXROAIR", "XXRCT3O0")]);
    // volumes as sampled from the FLUKA regions: 6.7e7 and 9.8e7 mm3
    for o in &overlaps {
        let v = if format!("{:?}", o.kind).contains("XXRCT3C1") { 6.75e7 } else { 9.80e7 };
        assert!((o.volume - v).abs() < 0.05 * v, "{o:?}");
    }
}

/// Regression: the region meshes of tunnels_T4 were cracked (BSP booleans
/// where planes meet at a shallow angle, sliver planes tilted by
/// transforms, T-junction repair tearing across nm slivers), and
/// booleans leaked through the cracks: XXRT85A1 and XXRTMA, disjoint in
/// FLUKA, intersected in 1.3e9 mm3. Every region mesh is now watertight
/// and the leak is gone.
#[test]
fn fluka2geant4_example_region_meshes_watertight_tunnels_t4() {
    let Some(g) = convert_example(EXAMPLES[1]) else { return };
    let world = g.world.clone().unwrap();
    let m = mesh::Mesher::new(&g);
    let placed = analysis::flatten(&g, &world, Some(1)).unwrap();
    let mut csg = std::collections::HashMap::new();
    for p in placed.iter().filter(|p| p.depth == 1) {
        let c = p.mesh(&m).unwrap();
        let me = mesh::Mesh::from_csg(&c);
        assert!(me.is_watertight(), "{} is not watertight", p.path);
        // the soil's parts touch along lines: watertight, not 2-manifold
        if p.path.ends_with("/XXRSOIL_pv") {
            assert!(!me.is_closed());
        }
        csg.insert(p.path.rsplit('/').next().unwrap().to_string(), c);
    }
    let v = csg["XXRT85A1_pv"].intersect(&csg["XXRTMA_pv"]).volume();
    assert!(v.abs() < 1.0, "{v}");
}
