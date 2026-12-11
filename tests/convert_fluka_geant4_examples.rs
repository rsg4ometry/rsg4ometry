//! Port of pyg4ometry's `tests/convert/test_fluka2Geant4Examples.py`:
//! FLUKA example inputs convert to Geant4, write as GDML (with a BDSIM
//! gmad tester) that reads back with the same daughters of the world,
//! and the converted geometry has no overlaps (ignored: see the reason
//! on the tests; run with `cargo test -- --ignored`).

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

fn example_overlaps(rel: &str) {
    let Some(g) = convert_example(rel) else { return };
    let world = g.world.clone().unwrap();
    let overlaps = analysis::check_overlaps(&g, &world, true, &OverlapOptions::default()).unwrap();
    assert!(overlaps.is_empty(), "{rel}: {} overlaps: {:?}", overlaps.len(), overlaps.iter().take(5).collect::<Vec<_>>());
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
#[ignore = "slow (as in pyg4ometry); fails: the inputs overlap as read (e.g. XXVst3g outside XXVvoid, XXVrc3 outside XXVsoil)"]
fn fluka2geant4_example_overlaps_tunnels_3() {
    example_overlaps(EXAMPLES[0]);
}

#[test]
#[ignore = "slow (as in pyg4ometry); fails: the inputs overlap as read (e.g. XXVst3g outside XXVvoid, XXVrc3 outside XXVsoil)"]
fn fluka2geant4_example_overlaps_tunnels_t4() {
    example_overlaps(EXAMPLES[1]);
}

/// Regression: of the 11 overlaps once reported for tunnels_T4, 9 were
/// artefacts of the mesh booleans (a coplanar face left over far from the
/// origin, pieces leaked through cracks in region meshes) with no point
/// inside both FLUKA regions. Only the two genuine overlaps, confirmed by
/// sampling the FLUKA regions, remain.
#[test]
fn fluka2geant4_example_overlaps_tunnels_t4_genuine_only() {
    let Some(g) = convert_example(EXAMPLES[1]) else { return };
    let world = g.world.clone().unwrap();
    let opts = OverlapOptions { coplanar: false, ..Default::default() };
    let overlaps = analysis::check_overlaps(&g, &world, false, &opts).unwrap();
    let mut pairs: Vec<String> = overlaps
        .iter()
        .map(|o| match &o.kind {
            analysis::OverlapKind::Daughters { a, b } => format!("{a} {b}"),
            k => format!("{k:?}"),
        })
        .collect();
    pairs.sort();
    assert_eq!(pairs, ["XXROAIR_pv XXRCT3C1_pv", "XXROAIR_pv XXRCT3O0_pv"], "{overlaps:?}");
    // volumes as sampled from the FLUKA regions: 6.7e7 and 9.8e7 mm3
    for o in &overlaps {
        let v = if format!("{:?}", o.kind).contains("XXRCT3C1") { 6.75e7 } else { 9.80e7 };
        assert!((o.volume - v).abs() < 0.05 * v, "{o:?}");
    }
}
