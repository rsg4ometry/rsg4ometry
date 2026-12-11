//! Check FLUKA → Geant4 conversion of FLUKA input files by sampling
//! points: each region's containment must match its converted volume.
//! usage: fluka_check <file.inp|dir> [outdir]
use rsg4ometry::analysis::flatten;
use rsg4ometry::fluka;
use rsg4ometry::math::{v3, Aabb};
use rsg4ometry::mesh::{Mesh, MeshOptions, Mesher};
use std::path::{Path, PathBuf};

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
}

fn check(path: &Path, out: Option<&Path>) -> Result<String, String> {
    let freg = fluka::read_file(path).map_err(|e| format!("read: {e}"))?;
    let mut o = fluka::FlukaToG4Options::default();
    if let Ok(s) = std::env::var("SAFETY") { o.length_safety = s.parse().unwrap(); }
    let conv = fluka::to_geant4(&freg, &o).map_err(|e| format!("convert: {e}"))?;
    let greg = conv.model;
    let text = rsg4ometry::gdml::write_string(&greg).map_err(|e| format!("write: {e}"))?;
    if let Some(o) = out {
        std::fs::write(o.join(path.file_stem().unwrap()).with_extension("gdml"), &text).unwrap();
    }
    let greg = rsg4ometry::gdml::read_str(&text, Path::new(".")).map_err(|e| format!("reread: {e}"))?;
    let ns: usize = std::env::var("NSLICE").ok().and_then(|s| s.parse().ok()).unwrap_or(64);
    let opts = MeshOptions { nslice: ns, nstack: ns };
    let mesher = Mesher::with_options(&greg, opts);
    let pvs = flatten(&greg, "world_lv", Some(1)).map_err(|e| e.to_string())?;
    let mut worst = 0.0f64;
    let mut rng = Rng(0x9e3779b97f4a7c15);
    let mut nreg = 0;
    for pv in pvs.iter().filter(|p| p.depth == 1) {
        let region = pv.logical.trim_end_matches("_lv");
        if pv.path.contains("_lattice_") {
            continue;
        }
        if std::env::var("TRACE").is_ok() { eprintln!("region {region} ..."); }
        let csg = pv.mesh(&mesher).map_err(|e| format!("mesh {region}: {e}"))?;
        let mesh = Mesh::from_csg(&csg);
        let Some((lo, hi)) = mesh.bounding_box() else { return Err(format!("region {region}: empty mesh")) };
        let b = Aabb::new(lo, hi);
        let finite = freg.regions[region].zones.iter().all(|z| {
            z.items.iter().any(|(plus, it)| *plus && matches!(it, fluka::ZoneItem::Body(b) if !freg.bodies[b].body.is_infinite()))
        });
        let n = 3000;
        let mut bad = 0;
        let mut inside = 0;
        for _ in 0..n {
            let s = b.size();
            let p = b.min + v3(s.x * rng.next(), s.y * rng.next(), s.z * rng.next());
            let f = freg.region_contains(region, p).unwrap();
            let g = mesh.contains(p);
            if f {
                inside += 1;
            }
            if f != g && (finite || g) {
                bad += 1;
            }
        }
        let frac = bad as f64 / n as f64;
        worst = worst.max(frac);
        nreg += 1;
        if frac > 0.01 {
            eprintln!("  region {region}: {bad}/{n} mismatches ({inside} inside)");
        }
    }
    Ok(format!("{nreg} regions, worst mismatch {:.4}% {}", worst * 100.0, if conv.warnings.is_empty() { String::new() } else { format!("[{} warnings]", conv.warnings.len()) }))
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let p = PathBuf::from(&args[1]);
    let out = args.get(2).map(PathBuf::from);
    if let Some(o) = &out {
        std::fs::create_dir_all(o).unwrap();
    }
    let files: Vec<PathBuf> = if p.is_dir() {
        let mut v: Vec<PathBuf> = std::fs::read_dir(&p).unwrap().map(|e| e.unwrap().path()).filter(|f| f.extension().is_some_and(|e| e == "inp")).collect();
        v.sort();
        v
    } else {
        vec![p]
    };
    let (mut ok, mut fail) = (0, 0);
    for f in files {
        let t = std::time::Instant::now();
        match check(&f, out.as_deref()) {
            Ok(s) => {
                ok += 1;
                println!("OK   {} ({:.2}s) {s}", f.file_name().unwrap().to_string_lossy(), t.elapsed().as_secs_f64());
            }
            Err(e) => {
                fail += 1;
                println!("FAIL {}: {e}", f.file_name().unwrap().to_string_lossy());
            }
        }
    }
    println!("{ok} ok, {fail} failed");
}
