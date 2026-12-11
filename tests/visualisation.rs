//! Ports of pyg4ometry's `tests/visualisation` (`test_Visualisation.py`,
//! `test_Convert.py`). pyg4ometry builds VTK pipelines and USD stages;
//! rsg4ometry builds a [`Scene`] of coloured meshes and exports it, so the
//! tests check the scenes and the exported files.

mod common;
use common::*;
use rsg4ometry::analysis::{self, OverlapOptions};
use rsg4ometry::features::Plane;
use rsg4ometry::math::v3;
use rsg4ometry::visualisation::{self, ColourBy, Scene, SceneOptions};
use rsg4ometry::*;

fn load(rel: &str) -> Option<Registry> {
    let p = testdata_file(rel)?;
    Some(gdml::read_file(p).unwrap_or_else(|e| panic!("{rel}: {e}")))
}

fn scene(reg: &Registry, colour_by: ColourBy) -> Scene {
    let world = reg.world.clone().unwrap();
    Scene::from_registry(reg, &world, &SceneOptions { colour_by, ..Default::default() }).unwrap()
}

fn count(text: &str, pat: &str) -> usize {
    text.matches(pat).count()
}

/// The glTF JSON must be well formed enough to hold one mesh per scene
/// mesh, a buffer of the declared length and min/max per accessor.
fn check_gltf(text: &str, n_meshes: usize) {
    assert!(text.starts_with("{\"asset\":{\"version\":\"2.0\""), "{}", &text[..80.min(text.len())]);
    assert_eq!(count(text, "\"primitives\""), n_meshes);
    let len: usize = text.split("\"byteLength\":").last().unwrap().split(|c: char| !c.is_ascii_digit()).next().unwrap().parse().unwrap();
    let b64 = text.split("base64,").nth(1).unwrap().split('"').next().unwrap();
    assert_eq!(b64.len(), len.div_ceil(3) * 4);
    assert_eq!(text.matches('{').count(), text.matches('}').count());
}

/// `test_VtkViewer`: overlaps, colours, cutters and the 3D exports.
#[test]
fn vtk_viewer() {
    let Some(reg) = load("gdml/T104_overlap_volu.gdml") else { return };
    let world = reg.world.clone().unwrap();
    let overlaps = analysis::check_overlaps(&reg, &world, true, &OverlapOptions::default()).unwrap();
    assert!(!overlaps.is_empty());
    let mut s = scene(&reg, ColourBy::Random(1));
    let volumes = s.meshes.len();
    let added = s.add_overlaps(&reg, &world, &overlaps, Default::default()).unwrap();
    assert!(added > 0);
    assert!(s.meshes.iter().filter(|m| m.overlap).all(|m| m.colour == [1.0, 0.0, 0.0] && m.mesh.volume() > 0.0));
    // cutters along the three axes, through the first volume
    let (lo, hi) = s.meshes[0].mesh.bounding_box().unwrap();
    let c = (lo + hi) * 0.5;
    for n in [v3(1.0, 0.0, 0.0), v3(0.0, 1.0, 0.0), v3(0.0, 0.0, 1.0)] {
        let cut = s.cut(&Plane { point: c, normal: n });
        assert!(!cut.is_empty());
    }
    // exports
    let dir = tmpdir("vtk_viewer");
    for f in ["test.obj", "temp.vrml", "temp.gltf", "temp.vtp"] {
        s.write(dir.join(f)).unwrap();
    }
    let obj = std::fs::read_to_string(dir.join("test.obj")).unwrap();
    assert_eq!(obj.lines().filter(|l| l.starts_with("o ")).count(), volumes + added);
    let vrml = std::fs::read_to_string(dir.join("temp.vrml")).unwrap();
    assert!(vrml.starts_with("#VRML V2.0 utf8"));
    assert_eq!(count(&vrml, "Shape {"), volumes + added);
    check_gltf(&std::fs::read_to_string(dir.join("temp.gltf")).unwrap(), volumes + added);
    let vtp = std::fs::read_to_string(dir.join("temp.vtp")).unwrap();
    assert_eq!(count(&vtp, "<Piece "), volumes + added);
}

/// Replicas, divisions and parameterised volumes give one mesh per copy.
#[test]
fn vtk_viewer_replica_division_param() {
    for rel in ["gdml/T106_replica_x.gdml", "gdml/124_division_box_x.gdml", "gdml/T111_parameterised_box.gdml"] {
        let Some(reg) = load(rel) else { return };
        let s = scene(&reg, ColourBy::Material);
        let world = reg.world.clone().unwrap();
        assert_eq!(s.meshes.len(), analysis::flatten(&reg, &world, None).unwrap().len() - 1, "{rel}");
        assert!(s.meshes.len() > 2, "{rel}: copies expected");
        assert!(s.meshes.iter().all(|m| m.mesh.is_closed()), "{rel}");
    }
}

#[test]
fn vtk_viewer_add_solid() {
    let Some(reg) = load("gdml/T001_Box.gdml") else { return };
    let mut s = Scene::new();
    s.add_solid(&reg, "bs", Default::default()).unwrap();
    assert_eq!(s.meshes.len(), 1);
    let (lo, hi) = s.bounding_box().unwrap();
    assert!((lo + hi).length() < 1e-9, "centred at the origin");
}

#[test]
fn vtk_viewer_add_boolean_solid_recursive() {
    let Some(reg) = load("gdml/T028_Union.gdml") else { return };
    let mut s = Scene::new();
    s.add_boolean_solid_recursive(&reg, "us", Default::default()).unwrap();
    // the union and its two operands
    assert_eq!(s.meshes.len(), 3);
    assert_eq!(s.meshes[0].opacity, 1.0);
    assert!(s.meshes[1..].iter().all(|m| m.opacity < 1.0));
    let union = s.meshes[0].mesh.volume();
    assert!(s.meshes[1..].iter().all(|m| m.mesh.volume() <= union + 1e-6));
}

/// Colours per volume, per material and set on logical volumes (hex and
/// normalised RGB).
#[test]
fn vtk_viewer_coloured() {
    let Some(reg) = load("gdml/T104_overlap_volu.gdml") else { return };
    let by_volume = scene(&reg, ColourBy::Volume);
    let by_material = scene(&reg, ColourBy::Material);
    for (a, b) in by_volume.meshes.iter().zip(&by_volume.meshes) {
        if a.logical == b.logical {
            assert_eq!(a.colour, b.colour);
        }
    }
    for a in &by_material.meshes {
        for b in &by_material.meshes {
            if a.material == b.material {
                assert_eq!(a.colour, b.colour);
            }
        }
    }
    let Some(mut reg) = load("gdml/CompoundExamples/bdsim/vkickers.gdml") else { return };
    let yellow = visualisation::parse_colour("f5ee2f").unwrap();
    visualisation::set_colour(&mut reg, "m3_coil_lv0x7fc499f68a00", yellow).unwrap();
    visualisation::set_colour(&mut reg, "m6_yoke_lv0x7fc49c0168c0", [0.9607843137254902, 0.9333333333333333, 0.1843137254901961]).unwrap();
    let s = scene(&reg, ColourBy::Volume);
    for lv in ["m3_coil_lv0x7fc499f68a00", "m6_yoke_lv0x7fc49c0168c0"] {
        let ms: Vec<_> = s.meshes.iter().filter(|m| m.logical == lv).collect();
        assert!(!ms.is_empty(), "{lv}");
        for m in ms {
            assert!(m.colour.iter().zip(&yellow).all(|(a, b)| (a - b).abs() < 1e-9), "{lv}: {:?}", m.colour);
        }
    }
    // the colour survives writing and reading GDML
    let back = gdml::read_str(&gdml::write_string(&reg).unwrap(), std::path::Path::new(".")).unwrap();
    assert_eq!(visualisation::lv_colour(&back.logical_volumes["m3_coil_lv0x7fc499f68a00"]).map(|c| c.map(|x| (x * 255.0).round())), Some(yellow.map(|x| (x * 255.0).round())));
}

/// `test_VtkViewerNewAppend`: a cutter exported as poly data lines and the
/// scene as glTF; `test_VtkViewerColoured(Material)NewAppend`.
#[test]
fn vtk_viewer_new_append() {
    let Some(reg) = load("gdml/T001_Box.gdml") else { return };
    let s = scene(&reg, ColourBy::Material);
    let dir = tmpdir("vtk_viewer_new_append");
    let cut = s.cut(&Plane { point: v3(0.0, 0.0, 0.0), normal: v3(0.0, 0.0, 1.0) });
    assert_eq!(cut.len(), 1);
    // a box cut through its centre: a square of 4 sides (in pieces)
    let length: f64 = cut[0].1.iter().map(|g| (g[1] - g[0]).length()).sum();
    let (lo, hi) = s.bounding_box().unwrap();
    assert!((length - 2.0 * ((hi.x - lo.x) + (hi.y - lo.y))).abs() < 1e-6, "{length}");
    visualisation::write_cut_vtp(dir.join("cutter.vtp"), &cut).unwrap();
    let vtp = std::fs::read_to_string(dir.join("cutter.vtp")).unwrap();
    assert!(vtp.contains(&format!("NumberOfLines=\"{}\"", cut[0].1.len())));
    s.write(dir.join("test.gltf")).unwrap();
    check_gltf(&std::fs::read_to_string(dir.join("test.gltf")).unwrap(), 1);
    // binary glTF
    let glb = s.glb(1.0);
    assert_eq!(&glb[..4], b"glTF");
    assert_eq!(u32::from_le_bytes(glb[8..12].try_into().unwrap()) as usize, glb.len());
    for by in [ColourBy::Volume, ColourBy::Material] {
        assert_eq!(scene(&reg, by).meshes.len(), 1);
    }
}

/// `test_UsdViewer` and `test_UsdViewer_stage`: units, up axis, default
/// prim, a single root and polyhedral (unsubdivided) meshes.
#[test]
fn usd_viewer_stage() {
    let Some(reg) = load("gdml/001_box.gdml") else { return };
    let s = scene(&reg, ColourBy::Material);
    let dir = tmpdir("usd_viewer_stage");
    s.write(dir.join("stage.usd")).unwrap();
    let usd = std::fs::read_to_string(dir.join("stage.usd")).unwrap();
    assert!(usd.starts_with("#usda 1.0"));
    assert!(usd.contains("metersPerUnit = 1") && usd.contains("upAxis = \"Z\"") && usd.contains("defaultPrim = \"World\""));
    let roots = usd.lines().filter(|l| l.starts_with("def ")).count();
    assert_eq!(roots, 1, "one root prim");
    let meshes = count(&usd, "def Mesh ");
    assert_eq!(meshes, s.meshes.len());
    assert_eq!(count(&usd, "subdivisionScheme = \"none\""), meshes);
    assert_eq!(usd.matches('{').count(), usd.matches('}').count());
    // lht: a larger hierarchy
    let Some(lht) = load("gdml/ChargeExchangeMC/lht.gdml") else { return };
    let s = scene(&lht, ColourBy::Material);
    s.write(dir.join("temp.usd")).unwrap();
    assert_eq!(count(&std::fs::read_to_string(dir.join("temp.usd")).unwrap(), "def Mesh "), s.meshes.len());
}

/// `test_UsdViewer_usdz`: a zip package whose first file is the layer,
/// with no loose layer left behind.
#[test]
fn usd_viewer_usdz() {
    let Some(reg) = load("gdml/001_box.gdml") else { return };
    let s = scene(&reg, ColourBy::Material);
    let dir = tmpdir("usd_viewer_usdz");
    let out = dir.join("package.usdz");
    s.write(&out).unwrap();
    assert!(!out.with_extension("usdc").exists() && !out.with_extension("usda").exists());
    let z = std::fs::read(&out).unwrap();
    assert_eq!(&z[..4], &[0x50, 0x4b, 0x03, 0x04], "zip local header");
    let name_len = u16::from_le_bytes([z[26], z[27]]) as usize;
    let extra_len = u16::from_le_bytes([z[28], z[29]]) as usize;
    let name = std::str::from_utf8(&z[30..30 + name_len]).unwrap();
    assert!(name.ends_with(".usda"), "{name}");
    let data_start = 30 + name_len + extra_len;
    assert_eq!(data_start % 64, 0, "USDZ data must be 64-byte aligned");
    assert_eq!(u16::from_le_bytes([z[8], z[9]]), 0, "stored, not compressed");
    let size = u32::from_le_bytes(z[18..22].try_into().unwrap()) as usize;
    assert_eq!(&z[data_start..data_start + size], s.usda().as_bytes());
    assert_eq!(&z[z.len() - 22..z.len() - 18], &[0x50, 0x4b, 0x05, 0x06], "end of central directory");
}

/// `test_UsdViewer_mergeByMaterial`: fewer meshes, the same faces in the
/// same places.
#[test]
fn usd_viewer_merge_by_material() {
    let Some(reg) = load("gdml/ChargeExchangeMC/lht.gdml") else { return };
    let plain = scene(&reg, ColourBy::Material);
    let merged = plain.merged_by_material();
    assert!(merged.meshes.len() < plain.meshes.len());
    let faces = |s: &Scene| s.meshes.iter().map(|m| m.mesh.triangles.len()).sum::<usize>();
    assert_eq!(faces(&merged), faces(&plain));
    let (a, b) = (plain.bounding_box().unwrap(), merged.bounding_box().unwrap());
    assert!((a.0 - b.0).length() < 1e-9 && (a.1 - b.1).length() < 1e-9);
    let usd = merged.usda();
    assert_eq!(count(&usd, "def Mesh "), merged.meshes.len());
}

/// `test_RenderWriter`: one mesh per logical volume and the instances.
#[test]
fn render_writer() {
    let Some(reg) = load("gdml/ChargeExchangeMC/lht.gdml") else { return };
    let world = reg.world.clone().unwrap();
    let dir = tmpdir("render_writer");
    visualisation::write_render(&reg, &world, &dir, Default::default()).unwrap();
    let inst = std::fs::read_to_string(dir.join("instances.json")).unwrap();
    let placed = analysis::flatten(&reg, &world, None).unwrap();
    assert_eq!(count(&inst, "\"path\":"), placed.len() - 1);
    let lvs: std::collections::HashSet<&str> = placed[1..].iter().map(|p| p.logical.as_str()).collect();
    let objs = std::fs::read_dir(&dir).unwrap().filter(|e| e.as_ref().unwrap().path().extension().is_some_and(|x| x == "obj")).count();
    assert_eq!(objs, lvs.len());
}

/// `test_Convert.py`: mesh data as arrays (`vtkPolyDataToNumpy`), via a
/// written file and back, and transformations as rotation + translation
/// (`vtkTransformation2PyG4`).
#[test]
fn convert_poly_data_and_transformation() {
    let mut r = Registry::new();
    r.nist("G4_Galactic");
    r.nist("G4_Au");
    r.put_solid(Solid::box_("ws", 100, 100, 100));
    r.put_solid(Solid::box_("bs", 10, 10, 10));
    r.put_solid(Solid::box_("bs2", 10, 10, 10).with_units("cm", "rad"));
    r.lv("ws", "G4_Galactic", "wl");
    r.lv("bs", "G4_Au", "bl");
    r.add_daughter("wl", volume::PhysicalVolume::new("b_pv1", "bl", define::Placement::new())).unwrap();
    r.set_world("wl");
    let s = Scene::from_registry(&r, "wl", &SceneOptions::default()).unwrap();
    let bl = s.meshes.iter().find(|m| m.logical == "bl").unwrap();
    let points: Vec<[f64; 3]> = bl.mesh.vertices.iter().map(|v| [v.x, v.y, v.z]).collect();
    assert_eq!(points.len(), 8);
    assert!(points.iter().all(|p| p.iter().all(|c| (c.abs() - 5.0).abs() < 1e-12)));
    let dir = tmpdir("convert_poly_data");
    s.write(dir.join("temp.vtk")).unwrap();
    let back = std::fs::read_to_string(dir.join("temp.vtk")).unwrap();
    assert!(back.contains("POINTS"));
    // identity transformation
    let t = math::Affine::IDENTITY;
    assert_eq!(t.m.to_gdml_rotation(), v3(0.0, 0.0, 0.0));
    assert_eq!(t.t, v3(0.0, 0.0, 0.0));
}
