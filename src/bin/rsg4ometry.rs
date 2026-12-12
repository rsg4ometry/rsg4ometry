//! Command line front-end for rsg4ometry.

use rsg4ometry::analysis::{self, OverlapOptions};
use rsg4ometry::mesh::MeshOptions;
use rsg4ometry::{convert, gdml, Registry, Result};
use std::path::Path;
use std::process::ExitCode;

const USAGE: &str = "\
rsg4ometry - GDML geometry toolkit

USAGE:
  rsg4ometry -i <in> [options]   (pyg4ometry-style options, see -h)
  rsg4ometry --version
  rsg4ometry info     <in>
  rsg4ometry check    <in> [--volume LV] [--no-recursive] [--nslice N]
  rsg4ometry convert  <in> <out> [--with-world] [--nslice N] [--nstack N] [--volume LV] [--to FORMAT]
  rsg4ometry mass     <in> [--volume LV]
  rsg4ometry extent   <in> [--volume LV]
  rsg4ometry tree     <in> [--depth N]

INPUT formats (by extension, or --format FORMAT):
  gdml (.gdml)   fluka (.inp)   mcnp (.mcnp, .i)   step (.step, .stp)
  root (.root, TGeo)   stl (.stl)
OUTPUT formats of `convert` (by extension, or --to FORMAT):
  gdml   fluka (.inp)   mcnp (.mcnp, .i)   step (faceted, .step, .stp)
  meshes: stl obj ply vtk (.stl .obj .ply .vtk)
OPTIONS for STEP input:
  --material NAME   material of all bodies (default G4_Galactic)
  --tolerance MM    chord tolerance of the tessellation (default 0.05)
";

fn flag(args: &[String], name: &str) -> Option<String> {
    args.iter().position(|a| a == name).and_then(|i| args.get(i + 1).cloned())
}

fn ext_format(path: &str) -> &'static str {
    let lower = path.to_ascii_lowercase();
    let ext = Path::new(&lower).extension().and_then(|e| e.to_str()).unwrap_or("").to_string();
    match ext.as_str() {
        "inp" => "fluka",
        "mcnp" | "i" => "mcnp",
        "step" | "stp" => "step",
        "root" => "root",
        "stl" => "stl",
        "obj" => "obj",
        "ply" => "ply",
        "vtk" => "vtk",
        _ => "gdml",
    }
}

fn warn_all(w: &[String]) {
    for w in w {
        eprintln!("warning: {w}");
    }
}

fn load(path: &str, args: &[String]) -> Result<Registry> {
    let format = flag(args, "--format").unwrap_or_else(|| ext_format(path).to_string());
    match format.as_str() {
        "fluka" => {
            let f = rsg4ometry::fluka::read_file(path)?;
            let c = rsg4ometry::fluka::to_geant4(&f, &Default::default())?;
            warn_all(&c.warnings);
            Ok(c.model)
        }
        "mcnp" => {
            let m = rsg4ometry::mcnp::read_file(path)?;
            let c = rsg4ometry::mcnp::to_geant4(&m, &Default::default())?;
            warn_all(&c.warnings);
            Ok(c.model)
        }
        "step" => {
            let mut o = rsg4ometry::step::StepOptions::default();
            if let Some(m) = flag(args, "--material") {
                o.material = m;
            }
            if let Some(t) = flag(args, "--tolerance").and_then(|s| s.parse().ok()) {
                o.tess.chord_tolerance = t;
            }
            let c = rsg4ometry::step::read_file(path, &o)?;
            warn_all(&c.warnings);
            Ok(c.model)
        }
        "root" => {
            let c = rsg4ometry::root::read_file(path, &Default::default())?;
            warn_all(&c.warnings);
            Ok(c.model)
        }
        "stl" => {
            let stem = Path::new(path).file_stem().and_then(|s| s.to_str()).unwrap_or("stl");
            convert::stl_to_registry(path, stem, "G4_Galactic", 10.0)
        }
        "gdml" => gdml::read_file(path),
        f => Err(rsg4ometry::Error::Unsupported(format!("input format `{f}`"))),
    }
}

fn mesh_opts(args: &[String]) -> MeshOptions {
    let mut o = MeshOptions::default();
    if let Some(n) = flag(args, "--nslice").and_then(|s| s.parse().ok()) {
        o.nslice = n;
    }
    if let Some(n) = flag(args, "--nstack").and_then(|s| s.parse().ok()) {
        o.nstack = n;
    }
    o
}

fn print_tree(reg: &Registry, name: &str, indent: usize, max: usize) {
    if indent >= max {
        return;
    }
    let Ok(ds) = reg.daughters(name) else { return };
    for d in ds {
        let kind = match &d.kind {
            rsg4ometry::PvKind::Placement { .. } => "",
            rsg4ometry::PvKind::Replica { .. } => " [replica]",
            rsg4ometry::PvKind::Division { .. } => " [division]",
            rsg4ometry::PvKind::Parameterised { .. } => " [parameterised]",
        };
        println!("{}{} -> {}{}", "  ".repeat(indent + 1), d.name, d.volume, kind);
        print_tree(reg, &d.volume, indent + 1, max);
    }
}

fn run(args: &[String]) -> Result<bool> {
    let cmd = args.first().map(String::as_str).unwrap_or("");
    let Some(input) = args.get(1) else {
        eprint!("{USAGE}");
        return Ok(false);
    };
    let reg = load(input, args)?;
    let volume = || -> Result<String> {
        match flag(args, "--volume") {
            Some(v) => Ok(v),
            None => Ok(reg.world_volume()?.to_string()),
        }
    };
    match cmd {
        "info" => {
            println!("world: {}", reg.world.as_deref().unwrap_or("<none>"));
            print!("{}", reg.stats());
        }
        "tree" => {
            let depth = flag(args, "--depth").and_then(|s| s.parse().ok()).unwrap_or(usize::MAX);
            let w = reg.world_volume()?;
            println!("{w}");
            print_tree(&reg, w, 0, depth);
        }
        "check" => {
            let opts = OverlapOptions { mesh: mesh_opts(args), ..Default::default() };
            let recursive = !args.iter().any(|a| a == "--no-recursive");
            let o = analysis::check_overlaps(&reg, &volume()?, recursive, &opts)?;
            for x in &o {
                println!("{x}");
            }
            println!("{} overlap(s) found", o.len());
            return Ok(o.is_empty());
        }
        "mass" => {
            let v = volume()?;
            println!("{v}: {:.6} kg", analysis::mass(&reg, &v, mesh_opts(args))?);
        }
        "extent" => {
            let v = volume()?;
            let (lo, hi) = analysis::extent(&reg, &v, true)?;
            println!("{v}: min ({:.4}, {:.4}, {:.4}) mm  max ({:.4}, {:.4}, {:.4}) mm", lo.x, lo.y, lo.z, hi.x, hi.y, hi.z);
        }
        "convert" => {
            let Some(out) = args.get(2) else {
                eprint!("{USAGE}");
                return Ok(false);
            };
            let to = flag(args, "--to").unwrap_or_else(|| ext_format(out).to_string());
            match to.as_str() {
                "gdml" => gdml::write_file(&reg, out)?,
                "fluka" | "mcnp" => {
                    let o = rsg4ometry::fluka::G4ToFlukaOptions { volume: flag(args, "--volume"), mesh: mesh_opts(args), ..Default::default() };
                    if to == "fluka" {
                        let c = rsg4ometry::fluka::from_geant4(&reg, &o)?;
                        warn_all(&c.warnings);
                        rsg4ometry::fluka::write_file(&c.model, out)?;
                    } else {
                        let c = rsg4ometry::mcnp::from_geant4(&reg, &o)?;
                        warn_all(&c.warnings);
                        rsg4ometry::mcnp::write_file(&c.model, out)?;
                    }
                }
                "step" => rsg4ometry::step::write_file(&reg, out, mesh_opts(args))?,
                "stl" | "obj" | "ply" | "vtk" | "mesh" => {
                    let skip_world = !args.iter().any(|a| a == "--with-world");
                    // `mesh`: the format of the extension
                    let m = match rsg4ometry::mesh::MeshFormat::from_name(&to) {
                        Some(f) => convert::registry_to_mesh_file_as(&reg, out, f, skip_world, mesh_opts(args))?,
                        None => convert::registry_to_mesh_file(&reg, out, skip_world, mesh_opts(args))?,
                    };
                    println!("wrote {} meshes to {out}", m.len());
                }
                "root" => return Err(rsg4ometry::Error::Unsupported("writing ROOT files".into())),
                f => return Err(rsg4ometry::Error::Unsupported(format!("output format `{f}`"))),
            }
        }
        _ => {
            eprint!("{USAGE}");
            return Ok(false);
        }
    }
    Ok(true)
}

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    // pyg4ometry-style options (`-i FILE ...`)
    if args.first().is_some_and(|a| a.starts_with('-')) {
        use rsg4ometry::cli::{self, CliError};
        return match cli::main(&args) {
            Ok(()) => ExitCode::SUCCESS,
            Err(CliError::Help) => {
                print!("{}", cli::USAGE);
                ExitCode::SUCCESS
            }
            Err(CliError::Exit(c)) => ExitCode::from(c as u8),
            Err(e) => {
                eprintln!("{e}");
                ExitCode::from(2)
            }
        };
    }
    match run(&args) {
        Ok(true) => ExitCode::SUCCESS,
        Ok(false) => ExitCode::from(1),
        Err(e) => {
            eprintln!("error: {e}");
            ExitCode::from(2)
        }
    }
}
