//! Read every GDML file under a directory, write it back, re-read the
//! output, compare, and mesh the full world. Prints one line per file.
//!
//! cargo run --release --example sweep -- <dir> [--no-mesh]

use rsg4ometry::{analysis, gdml, mesh::MeshOptions};
use std::path::{Path, PathBuf};

fn collect(d: &Path, out: &mut Vec<PathBuf>) {
    let Ok(rd) = std::fs::read_dir(d) else { return };
    for e in rd.flatten() {
        let p = e.path();
        if p.is_dir() {
            collect(&p, out);
        } else if p.extension().is_some_and(|e| e == "gdml") {
            out.push(p);
        }
    }
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let dir = PathBuf::from(&args[0]);
    let do_mesh = !args.iter().any(|a| a == "--no-mesh");
    let mut files = Vec::new();
    collect(&dir, &mut files);
    files.sort();
    let (mut ok, mut fail) = (0, 0);
    for f in &files {
        let res = (|| -> Result<String, String> {
            let r = gdml::read_file(f).map_err(|e| format!("read: {e}"))?;
            let s = gdml::write_string(&r).map_err(|e| format!("write: {e}"))?;
            let r2 = gdml::read_str(&s, f.parent().unwrap()).map_err(|e| format!("reread: {e}"))?;
            let s2 = gdml::write_string(&r2).map_err(|e| format!("rewrite: {e}"))?;
            if s != s2 || r.logical_volumes.len() != r2.logical_volumes.len() || r.solids.len() != r2.solids.len() {
                return Err("roundtrip mismatch".into());
            }
            let mut info = format!("{} solids, {} lvs", r.solids.len(), r.logical_volumes.len());
            if do_mesh
                && let Some(w) = &r.world {
                    let m = analysis::scene_meshes(&r, w, None, false, MeshOptions { nslice: 16, nstack: 8 })
                        .map_err(|e| format!("mesh: {e}"))?;
                    let tris: usize = m.iter().map(|m| m.mesh.triangles.len()).sum();
                    info += &format!(", {} placed, {} triangles", m.len(), tris);
                }
            Ok(info)
        })();
        match res {
            Ok(i) => {
                ok += 1;
                println!("OK   {} ({i})", f.display());
            }
            Err(e) => {
                fail += 1;
                println!("FAIL {}: {e}", f.display());
            }
        }
    }
    println!("{ok} ok, {fail} failed");
}
