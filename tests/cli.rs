//! Port of pyg4ometry's `tests/cli/test_cli.py`: the pyg4ometry-style
//! command line ([`rsg4ometry::cli::main`], what `rsg4ometry -i ...`
//! runs). Where pyg4ometry raises (help, missing input, unknown formats,
//! options not implemented) [`cli::main`] returns the matching
//! [`CliError`]. Differences: USD output is implemented here (pyg4ometry
//! raises `NotImplementedError`), STEP input works on Linux, ROOT input
//! needs no ROOT installation, and `-v` writes nothing (no viewer window).

mod common;
use common::*;
use rsg4ometry::cli::{self, CliError};

fn run(args: &[String]) -> Result<(), CliError> {
    cli::main(args)
}

/// Path of a test data file as a string; `None` skips the test.
fn data(rel: &str) -> Option<String> {
    testdata_file(rel).map(|p| p.to_string_lossy().into_owned())
}

fn check_gltf(path: &std::path::Path) -> String {
    let text = std::fs::read_to_string(path).unwrap();
    assert!(text.starts_with("{\"asset\":{\"version\":\"2.0\""), "{}", path.display());
    assert!(text.contains("\"primitives\""));
    text
}

/// Largest coordinate (`"max":[x,y,z]`) of the glTF positions.
fn gltf_max(text: &str) -> f64 {
    text.split("\"max\":[")
        .skip(1)
        .flat_map(|s| s.split(']').next().unwrap().split(',').map(|x| x.parse::<f64>().unwrap()).collect::<Vec<_>>())
        .fold(0.0, f64::max)
}

#[test]
fn cli_testing() {
    let args: Vec<String> = vec!["--help".to_string()];
    let r = run(&args);
    assert!(matches!(r, Err(CliError::Help)), "{r:?}");
}

#[test]
fn cli_help_short() {
    let args: Vec<String> = vec!["-h".to_string()];
    let r = run(&args);
    assert!(matches!(r, Err(CliError::Help)), "{r:?}");
}

#[test]
fn cli_help_long() {
    let args: Vec<String> = vec!["--help".to_string()];
    let r = run(&args);
    assert!(matches!(r, Err(CliError::Help)), "{r:?}");
}

#[test]
fn cli_no_input() {
    let args: Vec<String> = vec![];
    let r = run(&args);
    assert!(matches!(r, Err(CliError::Exit(1))), "{r:?}");
}

#[test]
fn cli_analysis_short() {
    let Some(box_) = data("gdml/001_box.gdml") else { return };
    let args: Vec<String> = vec!["-i".to_string(), box_.clone(), "-a".to_string()];
    let r = run(&args);
    if let Err(e) = r {
        panic!("{e}");
    }
}

#[test]
fn cli_analysis_long() {
    let Some(box_) = data("gdml/001_box.gdml") else { return };
    let args: Vec<String> = vec!["-i".to_string(), box_.clone(), "--analysis".to_string()];
    let r = run(&args);
    if let Err(e) = r {
        panic!("{e}");
    }
}

#[test]
fn cli_bounding_short() {
    let Some(box_) = data("gdml/001_box.gdml") else { return };
    let args: Vec<String> = vec!["-i".to_string(), box_.clone(), "-b".to_string()];
    let r = run(&args);
    if let Err(e) = r {
        panic!("{e}");
    }
}

#[test]
fn cli_bounding_long() {
    let Some(box_) = data("gdml/001_box.gdml") else { return };
    let args: Vec<String> = vec!["-i".to_string(), box_.clone(), "--bounding".to_string()];
    let r = run(&args);
    if let Err(e) = r {
        panic!("{e}");
    }
}

#[test]
fn cli_checkoverlaps_short() {
    let Some(box_) = data("gdml/001_box.gdml") else { return };
    let args: Vec<String> = vec!["-i".to_string(), box_.clone(), "-c".to_string()];
    let r = run(&args);
    if let Err(e) = r {
        panic!("{e}");
    }
}

#[test]
fn cli_checkoverlaps_long() {
    let Some(box_) = data("gdml/001_box.gdml") else { return };
    let args: Vec<String> = vec!["-i".to_string(), box_.clone(), "--checkoverlaps".to_string()];
    let r = run(&args);
    if let Err(e) = r {
        panic!("{e}");
    }
}

#[test]
fn cli_clip_short() {
    let Some(vk) = data("gdml/CompoundExamples/bdsim/vkickers.gdml") else { return };
    let args: Vec<String> = vec!["-i".to_string(), vk.clone(), "-C".to_string(), "50,70,200".to_string()];
    let r = run(&args);
    if let Err(e) = r {
        panic!("{e}");
    }
}

#[test]
fn cli_clip_long() {
    let Some(vk) = data("gdml/CompoundExamples/bdsim/vkickers.gdml") else { return };
    let args: Vec<String> = vec!["-i".to_string(), vk.clone(), "--clip".to_string(), "50,70,200".to_string()];
    let r = run(&args);
    if let Err(e) = r {
        panic!("{e}");
    }
}

#[test]
fn cli_clip_short_rot_tra() {
    let Some(vk) = data("gdml/CompoundExamples/bdsim/vkickers.gdml") else { return };
    let args: Vec<String> = vec!["-i".to_string(), vk.clone(), "-C".to_string(), "50,70,200".to_string(), "-r".to_string(), "0,pi/6,0".to_string(), "-t".to_string(), "0,0,100".to_string(), "-V".to_string()];
    let r = run(&args);
    if let Err(e) = r {
        panic!("{e}");
    }
}

#[test]
fn cli_clip_short_rot_tra_long() {
    let Some(vk) = data("gdml/CompoundExamples/bdsim/vkickers.gdml") else { return };
    let args: Vec<String> = vec!["-i".to_string(), vk.clone(), "-C".to_string(), "50,70,200".to_string(), "--rotation".to_string(), "0.001,-pi/6,0.0002".to_string(), "--translation".to_string(), "0,-20,-100".to_string(), "-V".to_string()];
    let r = run(&args);
    if let Err(e) = r {
        panic!("{e}");
    }
}

#[test]
fn cli_compare_short() {
    let Some(box_) = data("gdml/001_box.gdml") else { return };
    let args: Vec<String> = vec!["-i".to_string(), box_.clone(), "-d".to_string(), box_.clone()];
    let r = run(&args);
    if let Err(e) = r {
        panic!("{e}");
    }
}

#[test]
fn cli_compare_long() {
    let Some(box_) = data("gdml/001_box.gdml") else { return };
    let args: Vec<String> = vec!["-i".to_string(), box_.clone(), "--compare".to_string(), box_.clone()];
    let r = run(&args);
    if let Err(e) = r {
        panic!("{e}");
    }
}

#[test]
fn cli_append_short() {
    let Some(box_) = data("gdml/001_box.gdml") else { return };
    let args: Vec<String> = vec!["-i".to_string(), box_.clone(), "-e".to_string(), box_.clone()];
    let r = run(&args);
    if let Err(e) = r {
        panic!("{e}");
    }
}

#[test]
fn cli_append_long() {
    let Some(box_) = data("gdml/001_box.gdml") else { return };
    let args: Vec<String> = vec!["-i".to_string(), box_.clone(), "--append".to_string(), box_.clone()];
    let r = run(&args);
    if let Err(e) = r {
        panic!("{e}");
    }
}

#[test]
fn cli_feature_extract_short() {
    let Some(box_) = data("gdml/001_box.gdml") else { return };
    let args: Vec<String> = vec!["-i".to_string(), box_.clone(), "-f".to_string(), "0".to_string()];
    let r = run(&args);
    assert!(matches!(r, Err(CliError::NotImplemented(_))), "{r:?}");
}

#[test]
fn cli_feature_extract_long() {
    let Some(box_) = data("gdml/001_box.gdml") else { return };
    let args: Vec<String> = vec!["-i".to_string(), box_.clone(), "--feature".to_string(), "0".to_string()];
    let r = run(&args);
    assert!(matches!(r, Err(CliError::NotImplemented(_))), "{r:?}");
}

#[test]
fn cli_load_root() {
    let Some(root) = data("root/T001_Box.root") else { return };
    let args: Vec<String> = vec!["-i".to_string(), root.clone()];
    let r = run(&args);
    if let Err(e) = r {
        panic!("{e}");
    }
}

#[test]
fn cli_load_bad_file_type() {
    let Some(frag) = data("fluka/preprocessor_fragment.geom") else { return };
    let args: Vec<String> = vec!["-i".to_string(), frag.clone()];
    let r = run(&args);
    let e = r.unwrap_err();
    assert!(matches!(e, CliError::UnknownFormat(_)), "{e:?}");
    assert!(e.to_string().contains("unknown format:"), "{e}");
}

#[test]
fn cli_load_file_not_found() {
    let args: Vec<String> = vec!["-i".to_string(), "bananas.gdml".to_string()];
    let r = run(&args);
    let e = r.unwrap_err();
    assert!(matches!(e, CliError::NotFound(_)), "{e:?}");
    assert!(e.to_string().contains("input file"), "{e}");
}

#[test]
fn cli_load_fluka() {
    let Some(fluka) = data("fluka/T001_RPP.inp") else { return };
    let args: Vec<String> = vec!["-i".to_string(), fluka.clone()];
    let r = run(&args);
    if let Err(e) = r {
        panic!("{e}");
    }
}

#[test]
fn cli_load_stl() {
    let Some(stl) = data("stl/dog.stl") else { return };
    let args: Vec<String> = vec!["-i".to_string(), stl.clone()];
    let r = run(&args);
    if let Err(e) = r {
        panic!("{e}");
    }
}

#[test]
fn cli_load_stp() {
    let Some(stp) = data("step/1_BasicSolids_Bodies.step") else { return };
    let args: Vec<String> = vec!["-i".to_string(), stp.clone()];
    let r = run(&args);
    if let Err(e) = r {
        panic!("{e}");
    }
}

#[test]
fn cli_load_g4edgetestdata() {
    let args: Vec<String> = vec!["-i".to_string(), "g4edgetestdata/gdml/001_box.gdml".to_string()];
    let r = run(&args);
    if let Err(e) = r {
        panic!("{e}");
    }
}

#[test]
fn cli_info_short() {
    let Some(box_) = data("gdml/001_box.gdml") else { return };
    let args: Vec<String> = vec!["-i".to_string(), box_.clone(), "-I".to_string(), "reg".to_string()];
    let r = run(&args);
    if let Err(e) = r {
        panic!("{e}");
    }
}

#[test]
fn cli_info_long() {
    let Some(box_) = data("gdml/001_box.gdml") else { return };
    let args: Vec<String> = vec!["-i".to_string(), box_.clone(), "--info".to_string(), "reg".to_string()];
    let r = run(&args);
    if let Err(e) = r {
        panic!("{e}");
    }
}

#[test]
fn cli_info_long_tree() {
    let Some(box_) = data("gdml/001_box.gdml") else { return };
    let args: Vec<String> = vec!["-i".to_string(), box_.clone(), "--info".to_string(), "tree".to_string()];
    let r = run(&args);
    if let Err(e) = r {
        panic!("{e}");
    }
}

#[test]
fn cli_info_long_instances() {
    let Some(box_) = data("gdml/001_box.gdml") else { return };
    let args: Vec<String> = vec!["-i".to_string(), box_.clone(), "--info".to_string(), "instances".to_string()];
    let r = run(&args);
    if let Err(e) = r {
        panic!("{e}");
    }
}

#[test]
fn cli_logical_short() {
    let Some(vk) = data("gdml/CompoundExamples/bdsim/vkickers.gdml") else { return };
    let args: Vec<String> = vec!["-i".to_string(), vk.clone(), "-l".to_string(), "m1_centre_container_lv0x7fc499f3bce0".to_string()];
    let r = run(&args);
    if let Err(e) = r {
        panic!("{e}");
    }
}

#[test]
fn cli_logical_long() {
    let Some(vk) = data("gdml/CompoundExamples/bdsim/vkickers.gdml") else { return };
    let args: Vec<String> = vec!["-i".to_string(), vk.clone(), "--logical".to_string(), "m1_centre_container_lv0x7fc499f3bce0".to_string()];
    let r = run(&args);
    if let Err(e) = r {
        panic!("{e}");
    }
}

#[test]
fn cli_materials_short() {
    let Some(box_) = data("gdml/001_box.gdml") else { return };
    let args: Vec<String> = vec!["-i".to_string(), box_.clone(), "-m".to_string(), "Fe".to_string()];
    let r = run(&args);
    assert!(matches!(r, Err(CliError::NotImplemented(_))), "{r:?}");
}

#[test]
fn cli_materials_long() {
    let Some(box_) = data("gdml/001_box.gdml") else { return };
    let args: Vec<String> = vec!["-i".to_string(), box_.clone(), "--material".to_string(), "Fe".to_string()];
    let r = run(&args);
    assert!(matches!(r, Err(CliError::NotImplemented(_))), "{r:?}");
}

#[test]
fn cli_nullmesh_exception_short() {
    let Some(vk) = data("gdml/CompoundExamples/bdsim/vkickers.gdml") else { return };
    let args: Vec<String> = vec!["-i".to_string(), vk.clone(), "-n".to_string()];
    let r = run(&args);
    if let Err(e) = r {
        panic!("{e}");
    }
}

#[test]
fn cli_nullmesh_exception_long() {
    let Some(vk) = data("gdml/CompoundExamples/bdsim/vkickers.gdml") else { return };
    let args: Vec<String> = vec!["-i".to_string(), vk.clone(), "--nullmesh".to_string()];
    let r = run(&args);
    if let Err(e) = r {
        panic!("{e}");
    }
}

#[test]
fn cli_output_short_gl() {
    let Some(box_) = data("gdml/001_box.gdml") else { return };
    let dir = tmpdir("cli_output_short_gl");
    let out = |f: &str| dir.join(f).to_string_lossy().into_owned();
    let args: Vec<String> = vec!["-i".to_string(), box_.clone(), "-o".to_string(), out("o.gl")];
    let r = run(&args);
    if let Err(e) = r {
        panic!("{e}");
    }
    check_gltf(&dir.join("o.gl"));
}

#[test]
fn cli_output_short_html() {
    let Some(box_) = data("gdml/001_box.gdml") else { return };
    let dir = tmpdir("cli_output_short_html");
    let out = |f: &str| dir.join(f).to_string_lossy().into_owned();
    let args: Vec<String> = vec!["-i".to_string(), box_.clone(), "-o".to_string(), out("o.html")];
    let r = run(&args);
    if let Err(e) = r {
        panic!("{e}");
    }
    let text = std::fs::read_to_string(dir.join("o.html")).unwrap();
    assert!(text.contains("<!DOCTYPE html>") && text.contains("\"primitives\""));
}

#[test]
fn cli_output_short_gdml() {
    let Some(box_) = data("gdml/001_box.gdml") else { return };
    let dir = tmpdir("cli_output_short_gdml");
    let out = |f: &str| dir.join(f).to_string_lossy().into_owned();
    let args: Vec<String> = vec!["-i".to_string(), box_.clone(), "-o".to_string(), out("o.gdml")];
    let r = run(&args);
    if let Err(e) = r {
        panic!("{e}");
    }
    let back = rsg4ometry::gdml::read_file(dir.join("o.gdml")).unwrap();
    let orig = rsg4ometry::gdml::read_file(&box_).unwrap();
    assert_eq!(back.logical_volumes.len(), orig.logical_volumes.len());
}

#[test]
fn cli_output_long_gdml() {
    let Some(box_) = data("gdml/001_box.gdml") else { return };
    let dir = tmpdir("cli_output_long_gdml");
    let out = |f: &str| dir.join(f).to_string_lossy().into_owned();
    let args: Vec<String> = vec!["-i".to_string(), box_.clone(), "--output".to_string(), out("o.gdml")];
    let r = run(&args);
    if let Err(e) = r {
        panic!("{e}");
    }
    let back = rsg4ometry::gdml::read_file(dir.join("o.gdml")).unwrap();
    let orig = rsg4ometry::gdml::read_file(&box_).unwrap();
    assert_eq!(back.logical_volumes.len(), orig.logical_volumes.len());
}

#[test]
fn cli_output_short_inp() {
    let Some(box_) = data("gdml/001_box.gdml") else { return };
    let dir = tmpdir("cli_output_short_inp");
    let out = |f: &str| dir.join(f).to_string_lossy().into_owned();
    let args: Vec<String> = vec!["-i".to_string(), box_.clone(), "-o".to_string(), out("o.inp")];
    let r = run(&args);
    if let Err(e) = r {
        panic!("{e}");
    }
    let f = rsg4ometry::fluka::read_file(dir.join("o.inp")).unwrap();
    assert!(!f.regions.is_empty());
}

#[test]
fn cli_output_short_usd() {
    let Some(box_) = data("gdml/001_box.gdml") else { return };
    let dir = tmpdir("cli_output_short_usd");
    let out = |f: &str| dir.join(f).to_string_lossy().into_owned();
    let args: Vec<String> = vec!["-i".to_string(), box_.clone(), "-o".to_string(), out("o.usd")];
    let r = run(&args);
    if let Err(e) = r {
        panic!("{e}");
    }
    let text = std::fs::read_to_string(dir.join("o.usd")).unwrap();
    assert!(text.starts_with("#usda 1.0") && text.contains("def Mesh "));
}

#[test]
fn cli_output_short_wrong() {
    let Some(box_) = data("gdml/001_box.gdml") else { return };
    let dir = tmpdir("cli_output_short_wrong");
    let out = |f: &str| dir.join(f).to_string_lossy().into_owned();
    let args: Vec<String> = vec!["-i".to_string(), box_.clone(), "-o".to_string(), out("o.rarara")];
    let r = run(&args);
    let e = r.unwrap_err();
    assert!(matches!(e, CliError::UnknownFormat(_)), "{e:?}");
    assert!(e.to_string().contains("unknown format:"), "{e}");
}

#[test]
fn cli_planecutter_short() {
    let Some(box_) = data("gdml/001_box.gdml") else { return };
    let dir = tmpdir("cli_planecutter_short");
    let out = |f: &str| dir.join(f).to_string_lossy().into_owned();
    let args: Vec<String> = vec!["-i".to_string(), box_.clone(), "-p".to_string(), "0,0,0,0,1,0".to_string(), "-P".to_string(), out("o.vtkp"), "-V".to_string()];
    let r = run(&args);
    if let Err(e) = r {
        panic!("{e}");
    }
    let text = std::fs::read_to_string(dir.join("o.vtkp")).unwrap();
    assert!(text.contains("NumberOfLines=\"") && !text.contains("NumberOfLines=\"0\""));
}

#[test]
fn cli_planecutter_long() {
    let Some(box_) = data("gdml/001_box.gdml") else { return };
    let dir = tmpdir("cli_planecutter_long");
    let out = |f: &str| dir.join(f).to_string_lossy().into_owned();
    let args: Vec<String> = vec!["-i".to_string(), box_.clone(), "--planeCutter".to_string(), "0,0,0,0,1,0".to_string(), "-P".to_string(), out("o.vtkp")];
    let r = run(&args);
    if let Err(e) = r {
        panic!("{e}");
    }
    let text = std::fs::read_to_string(dir.join("o.vtkp")).unwrap();
    assert!(text.contains("NumberOfLines=\"") && !text.contains("NumberOfLines=\"0\""));
}

#[test]
fn cli_planecutter_long2() {
    let Some(box_) = data("gdml/001_box.gdml") else { return };
    let dir = tmpdir("cli_planecutter_long2");
    let out = |f: &str| dir.join(f).to_string_lossy().into_owned();
    let args: Vec<String> = vec!["-i".to_string(), box_.clone(), "--planeCutter".to_string(), "0,0,0,0,1,0".to_string(), "--planeCutterOutput".to_string(), out("box_cut.vtkp")];
    let r = run(&args);
    if let Err(e) = r {
        panic!("{e}");
    }
    let text = std::fs::read_to_string(dir.join("box_cut.vtkp")).unwrap();
    assert!(text.contains("NumberOfLines=\"") && !text.contains("NumberOfLines=\"0\""));
}

#[test]
fn cli_planecutter_short_wrong() {
    let Some(box_) = data("gdml/001_box.gdml") else { return };
    let args: Vec<String> = vec!["-i".to_string(), box_.clone(), "-p".to_string(), "0,0,0,0,1,0".to_string(), "-V".to_string()];
    let r = run(&args);
    let e = r.unwrap_err();
    assert!(matches!(e, CliError::Usage(_)), "{e:?}");
    assert!(e.to_string().contains("must specify -P or --planeCutterOutput file"), "{e}");
}

#[test]
fn cli_solid_substitution_short_gdml() {
    let Some(box_) = data("gdml/001_box.gdml") else { return };
    let args: Vec<String> = vec!["-i".to_string(), box_.clone(), "-s".to_string(), "Box,px=10,py=20,pz=30".to_string(), "-x".to_string(), "box1Vol".to_string()];
    let r = run(&args);
    assert!(matches!(r, Err(CliError::NotImplemented(_))), "{r:?}");
}

#[test]
fn cli_solid_substitution_long_gdml() {
    let Some(box_) = data("gdml/001_box.gdml") else { return };
    let args: Vec<String> = vec!["-i".to_string(), box_.clone(), "--solid".to_string(), "Box,px=10,py=20,pz=30".to_string(), "-x".to_string(), "box1Vol".to_string(), "-V".to_string()];
    let r = run(&args);
    assert!(matches!(r, Err(CliError::NotImplemented(_))), "{r:?}");
}

#[test]
fn cli_gltf_scale_short() {
    let Some(box_) = data("gdml/001_box.gdml") else { return };
    let dir = tmpdir("cli_gltf_scale_short");
    let out = |f: &str| dir.join(f).to_string_lossy().into_owned();
    let args: Vec<String> = vec!["-i".to_string(), box_.clone(), "-S".to_string(), "1000.0".to_string(), "-o".to_string(), out("o_scaled.gl")];
    let r = run(&args);
    if let Err(e) = r {
        panic!("{e}");
    }
    let scaled = gltf_max(&check_gltf(&dir.join("o_scaled.gl")));
    let plain_args: Vec<String> = vec!["-i".to_string(), box_.clone(), "-o".to_string(), out("plain.gl")];
    run(&plain_args).unwrap();
    let plain = gltf_max(&check_gltf(&dir.join("plain.gl")));
    assert!(plain > 0.0 && (scaled - 1000.0 * plain).abs() <= 1e-3 * scaled.abs(), "{scaled} vs {plain}");
}

#[test]
fn cli_gltf_scale_long() {
    let Some(box_) = data("gdml/001_box.gdml") else { return };
    let dir = tmpdir("cli_gltf_scale_long");
    let out = |f: &str| dir.join(f).to_string_lossy().into_owned();
    let args: Vec<String> = vec!["-i".to_string(), box_.clone(), "--gltfScale".to_string(), "1000.0".to_string(), "-o".to_string(), out("o_scaled.gl")];
    let r = run(&args);
    if let Err(e) = r {
        panic!("{e}");
    }
    let scaled = gltf_max(&check_gltf(&dir.join("o_scaled.gl")));
    let plain_args: Vec<String> = vec!["-i".to_string(), box_.clone(), "-o".to_string(), out("plain.gl")];
    run(&plain_args).unwrap();
    let plain = gltf_max(&check_gltf(&dir.join("plain.gl")));
    assert!(plain > 0.0 && (scaled - 1000.0 * plain).abs() <= 1e-3 * scaled.abs(), "{scaled} vs {plain}");
}

#[test]
fn cli_view_short() {
    let Some(box_) = data("gdml/001_box.gdml") else { return };
    let args: Vec<String> = vec!["-i".to_string(), box_.clone(), "-v".to_string()];
    let r = run(&args);
    if let Err(e) = r {
        panic!("{e}");
    }
}

#[test]
fn cli_view_long() {
    let Some(box_) = data("gdml/001_box.gdml") else { return };
    let args: Vec<String> = vec!["-i".to_string(), box_.clone(), "--view".to_string()];
    let r = run(&args);
    if let Err(e) = r {
        panic!("{e}");
    }
}

#[test]
fn cli_citation_short() {
    let args: Vec<String> = vec!["-z".to_string()];
    let r = run(&args);
    assert!(matches!(r, Err(CliError::Exit(0))), "{r:?}");
}

#[test]
fn cli_citation_long() {
    let args: Vec<String> = vec!["--citation".to_string()];
    let r = run(&args);
    assert!(matches!(r, Err(CliError::Exit(0))), "{r:?}");
}
