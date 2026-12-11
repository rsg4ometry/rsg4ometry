//! Geant4 → FLUKA validation: convert GDML files, write and re-read the
//! FLUKA input, then compare which volume contains random points.
use rsg4ometry::analysis::flatten;
use rsg4ometry::fluka;
use rsg4ometry::mesh::{Mesh, MeshOptions, Mesher};
use rsg4ometry::math::v3;
use std::path::Path;

fn check(path: &Path, out: Option<&Path>) -> Result<String, String> {
    let reg = rsg4ometry::gdml::read_file(path).map_err(|e| format!("read: {e}"))?;
    let c = fluka::from_geant4(&reg, &Default::default()).map_err(|e| format!("convert: {e}"))?;
    let text = fluka::write_string(&c.model).map_err(|e| format!("write: {e}"))?;
    if let Some(o) = out {
        std::fs::write(o.join(path.file_stem().unwrap()).with_extension("inp"), &text).ok();
    }
    let f = fluka::read_str(&text).map_err(|e| format!("re-read: {e}"))?;
    // map region -> path
    let paths: std::collections::HashMap<String, String> = c
        .model
        .regions
        .values()
        .map(|r| (r.name.clone(), r.comment.split(" (").next().unwrap_or("").to_string()))
        .collect();
    let world = reg.world_volume().map_err(|e| e.to_string())?;
    let pvs = flatten(&reg, world, None).map_err(|e| e.to_string())?;
    let m = Mesher::with_options(&reg, MeshOptions { nslice: 64, nstack: 64 });
    let meshes: Vec<(String, usize, Mesh)> = pvs
        .iter()
        .map(|p| Ok((p.path.clone(), p.depth, Mesh::from_csg(&p.mesh(&m)?))))
        .collect::<Result<_, rsg4ometry::Error>>()
        .map_err(|e| e.to_string())?;
    let (lo, hi) = meshes[0].2.bounding_box().ok_or("empty world")?;
    let mut s = 0x9e3779b97f4a7c15u64;
    let mut rnd = || {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        (s >> 11) as f64 / (1u64 << 53) as f64
    };
    let n = 3000;
    let (mut bad, mut multi) = (0, 0);
    let mut first = None;
    for _ in 0..n {
        let d = hi - lo;
        let p = lo + v3(d.x * rnd(), d.y * rnd(), d.z * rnd());
        let g4 = meshes.iter().filter(|m| m.2.contains(p)).max_by_key(|m| m.1).map(|m| m.0.clone());
        let regs = f.regions_at(p);
        let fl: Vec<String> = regs.iter().filter(|r| **r != "BLKHOLE").map(|r| paths.get(*r).cloned().unwrap_or_default()).collect();
        if regs.len() > 1 {
            multi += 1;
        }
        let ok = match (&g4, fl.as_slice()) {
            (None, []) => true,
            (Some(a), [b]) => a == b,
            _ => false,
        };
        if !ok {
            bad += 1;
            if first.is_none() {
                first = Some(format!("{p:?}: g4 {g4:?} fluka {fl:?}"));
            }
        }
    }
    Ok(format!(
        "{} regions, {} bodies, {} warnings, mismatch {:.2}% (overlaps {}){}",
        c.model.regions.len(),
        c.model.bodies.len(),
        c.warnings.len(),
        100.0 * bad as f64 / n as f64,
        multi,
        first.map(|f| format!("\n     first: {f}")).unwrap_or_default()
    ))
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let input = Path::new(&args[0]);
    let out = args.get(1).map(Path::new);
    let mut files: Vec<_> = if input.is_dir() {
        std::fs::read_dir(input).unwrap().filter_map(|e| e.ok()).map(|e| e.path()).filter(|p| p.extension().is_some_and(|x| x == "gdml")).collect()
    } else {
        vec![input.to_path_buf()]
    };
    files.sort();
    for f in files {
        let t = std::time::Instant::now();
        match check(&f, out) {
            Ok(s) => println!("OK   {} ({:.2}s) {s}", f.display(), t.elapsed().as_secs_f64()),
            Err(e) => println!("FAIL {}: {e}", f.display()),
        }
    }
}
