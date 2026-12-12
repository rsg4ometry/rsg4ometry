//! Port of pyg4ometry's `tests/cli/test_cli.py`: the pyg4ometry-style
//! command line ([`rsg4ometry::cli::main`], what `rsg4ometry -i ...`
//! runs). Where pyg4ometry raises (help, missing input, unknown formats,
//! options not implemented) [`cli::main`] returns the matching
//! [`CliError`]. Differences: USD output, material substitution (`-m`) and
//! feature extraction (`-f`, `-F`) are implemented here (pyg4ometry raises
//! `NotImplementedError`); solid substitution (`-s`) takes `TYPE,attr=value`
//! with GDML attribute names instead of Python constructor code; STEP input
//! works on Linux, ROOT input needs no ROOT installation, and `-v` writes
//! nothing (no viewer window).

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
fn cli_version() {
    let args: Vec<String> = vec!["--version".to_string()];
    let r = run(&args);
    assert!(matches!(r, Err(CliError::Exit(0))), "{r:?}");
    assert_eq!(rsg4ometry::VERSION, env!("CARGO_PKG_VERSION"));
}

/// What the installed tool prints: the version from Cargo.toml, on
/// standard output, and success.
#[test]
fn cli_version_binary() {
    let out = std::process::Command::new(env!("CARGO_BIN_EXE_rsg4ometry")).arg("--version").output().unwrap();
    assert!(out.status.success(), "{out:?}");
    assert_eq!(String::from_utf8_lossy(&out.stdout), format!("rsg4ometry {}\n", env!("CARGO_PKG_VERSION")));
    assert!(out.stderr.is_empty(), "{out:?}");
}

/// `tree --depth N` shows N levels below the world (0: the world alone).
/// lht.gdml is 4 levels deep.
#[test]
fn tree_depth() {
    let Some(lht) = data("gdml/ChargeExchangeMC/lht.gdml") else { return };
    let tree = |depth: Option<usize>| {
        let mut c = std::process::Command::new(env!("CARGO_BIN_EXE_rsg4ometry"));
        c.args(["tree", &lht]);
        if let Some(d) = depth {
            c.args(["--depth", &d.to_string()]);
        }
        let out = c.output().unwrap();
        assert!(out.status.success(), "{out:?}");
        String::from_utf8(out.stdout).unwrap()
    };
    // deepest level shown: two spaces of indent per level
    let deepest = |t: &str| t.lines().map(|l| (l.len() - l.trim_start().len()) / 2).max().unwrap();
    let all = tree(None);
    assert_eq!(deepest(&all), 4);
    assert_eq!(tree(Some(0)).lines().count(), 1);
    for n in 1..=4 {
        assert_eq!(deepest(&tree(Some(n))), n, "--depth {n}");
    }
    assert_eq!(tree(Some(4)), all);
    assert_eq!(tree(Some(5)), all);
}

/// `convert --to` chooses the mesh format whatever the extension; without
/// it the extension does, and an unknown one writes nothing.
#[test]
fn convert_to_mesh_formats() {
    let Some(box_) = data("gdml/001_box.gdml") else { return };
    let dir = tmpdir("convert_to_mesh_formats");
    let convert = |out: &std::path::Path, to: Option<&str>| {
        let mut c = std::process::Command::new(env!("CARGO_BIN_EXE_rsg4ometry"));
        c.args(["convert", &box_, &out.to_string_lossy()]);
        if let Some(t) = to {
            c.args(["--to", t]);
        }
        c.output().unwrap()
    };
    for (to, start) in [("stl", "solid rsg4ometry"), ("obj", "# rsg4ometry"), ("ply", "ply\n"), ("vtk", "# vtk DataFile")] {
        let out = dir.join(format!("{to}.dat"));
        let r = convert(&out, Some(to));
        assert!(r.status.success(), "--to {to}: {r:?}");
        let text = std::fs::read_to_string(&out).unwrap();
        assert!(text.starts_with(start), "--to {to}: {}", &text[..text.len().min(40)]);
    }
    // the extension alone
    let out = dir.join("box.ply");
    assert!(convert(&out, None).status.success());
    assert!(std::fs::read_to_string(&out).unwrap().starts_with("ply\n"));
    // `--to mesh` is the extension's format: `.dat` is none
    let out = dir.join("mesh.dat");
    let r = convert(&out, Some("mesh"));
    assert_eq!(r.status.code(), Some(2), "{r:?}");
    assert!(!out.exists(), "no empty file is left behind");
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

/// Overlaps fail the run with exit status 1, as the `check` subcommand
/// does (pyg4ometry exits with 0), but only after the other steps: the
/// output is still written.
#[test]
fn cli_checkoverlaps_found() {
    let Some(par02) = data("gdml/Par02/Par02FullDetector.gdml") else { return };
    let out = tmpdir("cli_checkoverlaps_found").join("par02.gdml");
    let args: Vec<String> = vec!["-i".into(), par02.clone(), "-c".into(), "-o".into(), out.to_string_lossy().into_owned()];
    let r = run(&args);
    assert!(matches!(r, Err(CliError::Exit(1))), "{r:?}");
    assert!(out.exists(), "-o still writes when -c finds overlaps");

    // the installed tool's exit status
    let st = std::process::Command::new(env!("CARGO_BIN_EXE_rsg4ometry")).args(["-i", &par02, "-c"]).output().unwrap();
    assert_eq!(st.status.code(), Some(1), "{st:?}");
    assert!(String::from_utf8_lossy(&st.stdout).contains("2 overlap(s) found"), "{st:?}");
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

fn args(a: &[&str]) -> Vec<String> {
    a.iter().map(|s| s.to_string()).collect()
}

fn usage_error(a: &[&str], expect: &str) {
    match run(&args(a)) {
        Err(e @ CliError::Usage(_)) => assert!(e.to_string().contains(expect), "{e}"),
        r => panic!("{a:?}: expected a usage error, got {r:?}"),
    }
}

/// Feature extraction (pyg4ometry raises `NotImplementedError`): the two
/// end circles of a full tube (made with `-s`), as selected by plane
/// quality and circumference, written with `-F`.
#[test]
fn cli_feature_extract_short() {
    let Some(tubs) = data("gdml/002_tubs.gdml") else { return };
    let dir = tmpdir("cli_feature_extract_short");
    let dat = dir.join("features.dat");
    let d = dat.to_string_lossy().into_owned();
    run(&args(&["-i", &tubs, "-s", "tube,rmax=10,z=50", "-x", "tube1Vol", "-f", "0.1,10", "-F", &d])).unwrap();
    let fd = rsg4ometry::features::FeatureData::read_file(&dat).unwrap();
    assert_eq!(fd.features.len(), 2);
    for f in &fd.features {
        assert!(f.plane_quality < 1e-9 && (f.centre.z.abs() - 25.0).abs() < 1e-9 && f.plane.normal.z.abs() > 1.0 - 1e-12, "{f:?}");
        // an inscribed polygon of the 10 mm circle
        assert!(f.circumference > 0.99 * 20.0 * std::f64::consts::PI && f.circumference < 20.0 * std::f64::consts::PI);
    }
    // a circumference above theirs selects nothing
    run(&args(&["-i", &tubs, "-s", "tube,rmax=10,z=50", "-x", "tube1Vol", "-f", "0.1,100", "-F", &d])).unwrap();
    assert!(rsg4ometry::features::FeatureData::read_file(&dat).unwrap().features.is_empty());
}

/// `-F` alone writes all features: the 3/4 tube's edges form one loop.
#[test]
fn cli_feature_extract_long() {
    let Some(tubs) = data("gdml/002_tubs.gdml") else { return };
    let dir = tmpdir("cli_feature_extract_long");
    let dat = dir.join("features.dat");
    run(&args(&["-i", &tubs, "--featureExtractOutput", &dat.to_string_lossy()])).unwrap();
    let fd = rsg4ometry::features::FeatureData::read_file(&dat).unwrap();
    assert_eq!(fd.features.len(), 1);
    assert!(fd.features[0].plane_quality > 1.0);
    usage_error(&["-i", &tubs, "--feature", "0"], "needs 2 comma-separated values");
}

fn written(dir: &std::path::Path, a: &[&str]) -> rsg4ometry::Registry {
    let out = dir.join("out.gdml");
    let mut a = args(a);
    a.extend(["-o".to_string(), out.to_string_lossy().into_owned()]);
    run(&a).unwrap();
    rsg4ometry::gdml::read_file(&out).unwrap()
}

/// Material substitution (pyg4ometry raises `NotImplementedError`): by
/// dictionary or for the `-x` volume; NIST names with or without `G4_`.
#[test]
fn cli_materials_short() {
    let Some(box_) = data("gdml/001_box.gdml") else { return };
    let dir = tmpdir("cli_materials_short");
    let r = written(&dir, &["-i", &box_, "-m", "Fe", "-x", "box1Vol"]);
    assert_eq!(r.logical_volume("box1Vol").unwrap().material, "G4_Fe");
    assert_eq!(r.logical_volume("World").unwrap().material, "Air");
    // the mass now uses iron's density (7.874 g/cm3); the box is 1 m3
    let m = rsg4ometry::analysis::mass(&r, "box1Vol", Default::default()).unwrap();
    let v = rsg4ometry::mesh::Mesher::new(&r).solid(&r.logical_volume("box1Vol").unwrap().solid).unwrap().volume() * 1e-3;
    assert!((m - 7.874 * v * 1e-3).abs() < 1e-6 * m, "{m} {v}");
    usage_error(&["-i", &box_, "-m", "Fe"], "the LV with -x");
    usage_error(&["-i", &box_, "-m", "Unobtainium", "-x", "box1Vol"], "no material `Unobtainium`");
}

#[test]
fn cli_materials_long() {
    let Some(box_) = data("gdml/001_box.gdml") else { return };
    let dir = tmpdir("cli_materials_long");
    let r = written(&dir, &["-i", &box_, "--material", r#"{"box1Vol":"G4_Pb", "World": "G4_Galactic"}"#]);
    assert_eq!(r.logical_volume("box1Vol").unwrap().material, "G4_Pb");
    assert_eq!(r.logical_volume("World").unwrap().material, "G4_Galactic");
    // unquoted, and a material of the file
    let r = written(&dir, &["-i", &box_, "--material", "World:Air,box1Vol:Air"]);
    assert_eq!(r.logical_volume("box1Vol").unwrap().material, "Air");
    usage_error(&["-i", &box_, "--material", r#"{"box1Vol"}"#], "is not");
    assert!(matches!(run(&args(&["-i", &box_, "-m", "{\"nope\":\"G4_Fe\"}"])), Err(CliError::Geometry(_))));
}

/// Solid substitution: `TYPE,attr=value` with the GDML type or the
/// pyg4ometry class name, placed with `-r` / `-t` (the daughters are
/// re-expressed relative to it, as pyg4ometry's `replaceSolid`).
#[test]
fn cli_solid_substitution_short_gdml() {
    let Some(box_) = data("gdml/001_box.gdml") else { return };
    let dir = tmpdir("cli_solid_substitution_short_gdml");
    let r = written(&dir, &["-i", &box_, "-s", "Box,x=10,y=20,z=30", "-x", "box1Vol"]);
    let s = r.solid(&r.logical_volume("box1Vol").unwrap().solid).unwrap();
    assert_eq!(s.type_name(), "Box");
    let v = rsg4ometry::mesh::Mesher::new(&r).solid(&s.name).unwrap().volume();
    assert!((v - 6000.0).abs() < 1e-6, "{v}");
    usage_error(&["-i", &box_, "-s", "Box,px=10,py=20,pz=30", "-x", "box1Vol"], "box has no attribute `px`; it has x, y, z");
    usage_error(&["-i", &box_, "-s", "Blob,x=1", "-x", "box1Vol"], "unknown solid type `Blob`");
    usage_error(&["-i", &box_, "-s", "box,x=1"], "must specify the LV with -x");
    usage_error(&["-i", &box_, "-s", "box,x=1+", "-x", "box1Vol"], "--solid");
    usage_error(&["-i", &box_, "-x", "box1Vol"], "-x is used with -s or -m");
}

#[test]
fn cli_solid_substitution_long_gdml() {
    let Some(tubs) = data("gdml/002_tubs.gdml") else { return };
    let dir = tmpdir("cli_solid_substitution_long_gdml");
    // a daughter to see the placement: the world gets a sphere, rotated
    // and moved; the daughter moves the other way relative to it
    let r = written(&dir, &[
        "-i", &tubs, "--solid", "Sphere,name=ball,rmax=2*wbx,lunit=mm", "--exchange", "World",
        "-r", "0,0,pi/2", "-t", "1,2,3", "-V",
    ]);
    let w = r.logical_volume("World").unwrap();
    assert_eq!(w.solid, "ball");
    assert_eq!(r.solid("ball").unwrap().type_name(), "Sphere");
    let d = &w.daughters[0];
    let t = r.placement_transform(d.placement().unwrap()).unwrap();
    let expect = rsg4ometry::math::Affine::from_gdml(
        rsg4ometry::math::v3(1.0, 2.0, 3.0),
        rsg4ometry::math::v3(0.0, 0.0, std::f64::consts::FRAC_PI_2),
        rsg4ometry::math::v3(1.0, 1.0, 1.0),
    )
    .inverse();
    assert!((t.t - expect.t).length() < 1e-9, "{t:?}");
    assert!((t.m * rsg4ometry::math::v3(1.0, 0.0, 0.0) - expect.m * rsg4ometry::math::v3(1.0, 0.0, 0.0)).length() < 1e-12);
}
