//! Port of pyg4ometry's `tests/stl/test_stl_load.py`: STL files (ASCII
//! and binary) load as tessellated solids, and meshes write to STL.

mod common;
use common::*;
use rsg4ometry::mesh::{Mesh, Mesher};
use rsg4ometry::solid::SolidKind;
use rsg4ometry::*;

/// Load an STL file as a tessellated solid; its facets must match the
/// triangles of the file and the solid must mesh to the same extent.
fn load_stl(rel: &str) {
    let Some(p) = testdata_file(rel) else { return };
    let mesh = Mesh::read_stl_file(&p).unwrap_or_else(|e| panic!("{rel}: {e}"));
    assert!(!mesh.triangles.is_empty(), "{rel}: no triangles");
    let reg = convert::stl_to_registry(&p, "stl", "G4_Fe", 1.0).unwrap_or_else(|e| panic!("{rel}: {e}"));
    let solid = &reg.solids["stl_solid"];
    let SolidKind::Tessellated { facets } = &solid.kind else { panic!("{rel}: {:?}", solid.kind) };
    // degenerate triangles of the file may be dropped
    assert!(facets.len() <= mesh.triangles.len() && facets.len() * 100 >= mesh.triangles.len() * 99, "{rel}: {} facets of {} triangles", facets.len(), mesh.triangles.len());
    let m = Mesher::new(&reg).solid("stl_solid").unwrap();
    let (lo, hi) = m.bounding_box().unwrap();
    let (mlo, mhi) = mesh.bounding_box().unwrap();
    assert!((lo - mlo).length() < 1e-6 * (mhi - mlo).length() && (hi - mhi).length() < 1e-6 * (mhi - mlo).length(), "{rel}: extent");
}

#[test]
fn stl_load_dog() {
    load_stl("stl/dog.stl");
}

#[test]
fn stl_load_dragon() {
    load_stl("stl/dragon.stl");
}

/// robot.stl is in binary format
#[test]
fn stl_load_robot() {
    if let Some(p) = testdata_file("stl/robot.stl") {
        assert!(!std::fs::read(p).unwrap().starts_with(b"solid "), "robot.stl should be binary");
    }
    load_stl("stl/robot.stl");
}

#[test]
fn stl_load_teapot() {
    load_stl("stl/utah_teapot.stl");
}

/// The mesh of the box of `gdml/001_box.gdml` written as ASCII and binary
/// STL and read back.
#[test]
fn stl_write_t001_box() {
    let Some(p) = testdata_file("gdml/001_box.gdml") else { return };
    let reg = gdml::read_file(p).unwrap();
    let world = reg.world.clone().unwrap();
    let lv = &reg.logical_volumes[&world].daughters[0].volume;
    let mesh = Mesh::from_csg(&Mesher::new(&reg).solid(&reg.logical_volumes[lv].solid).unwrap());
    let dir = tmpdir("stl_write_t001_box");
    for binary in [false, true] {
        let out = dir.join(if binary { "T001_Box_binary.stl" } else { "T001_Box.stl" });
        mesh.write_stl_file(&out, binary).unwrap();
        let back = Mesh::read_stl_file(&out).unwrap();
        assert_eq!(back.triangles.len(), mesh.triangles.len());
        assert!((back.volume() - mesh.volume()).abs() < 1e-6 * mesh.volume());
        assert!(back.is_closed());
    }
}
