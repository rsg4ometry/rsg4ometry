//! Command line front-end for rsg4ometry.

use rsg4ometry::analysis::{self, OverlapOptions};
use rsg4ometry::mesh::MeshOptions;
use rsg4ometry::{convert, gdml, Registry, Result};
use std::path::Path;
use std::process::ExitCode;

const USAGE: &str = "\
rsg4ometry - GDML geometry toolkit

USAGE:
  rsg4ometry info     <file.gdml>
  rsg4ometry check    <file.gdml> [--volume LV] [--no-recursive] [--nslice N]
  rsg4ometry convert  <in.gdml|in.stl> <out.{gdml,stl,obj,ply,vtk}> [--with-world] [--nslice N] [--nstack N]
  rsg4ometry mass     <file.gdml> [--volume LV]
  rsg4ometry extent   <file.gdml> [--volume LV]
  rsg4ometry tree     <file.gdml> [--depth N]
";

fn flag(args: &[String], name: &str) -> Option<String> {
    args.iter().position(|a| a == name).and_then(|i| args.get(i + 1).cloned())
}

fn load(path: &str) -> Result<Registry> {
    if path.to_ascii_lowercase().ends_with(".stl") {
        let stem = Path::new(path).file_stem().and_then(|s| s.to_str()).unwrap_or("stl");
        convert::stl_to_registry(path, stem, "G4_Galactic", 10.0)
    } else {
        gdml::read_file(path)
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
    if indent > max {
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
    let reg = load(input)?;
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
            if out.to_ascii_lowercase().ends_with(".gdml") {
                gdml::write_file(&reg, out)?;
            } else {
                let skip_world = !args.iter().any(|a| a == "--with-world");
                let m = convert::registry_to_mesh_file(&reg, out, skip_world, mesh_opts(args))?;
                println!("wrote {} meshes to {out}", m.len());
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
    match run(&args) {
        Ok(true) => ExitCode::SUCCESS,
        Ok(false) => ExitCode::from(1),
        Err(e) => {
            eprintln!("error: {e}");
            ExitCode::from(2)
        }
    }
}
