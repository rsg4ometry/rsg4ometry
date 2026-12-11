//! Geant4 → FLUKA → MCNP text → MCNP model → FLUKA: compare the regions
//! containing random points before and after the MCNP round trip.
use rsg4ometry::math::v3;
use rsg4ometry::{fluka, mcnp};
use std::path::Path;

fn check(path: &Path, out: Option<&Path>) -> Result<String, String> {
    let reg = rsg4ometry::gdml::read_file(path).map_err(|e| format!("read: {e}"))?;
    let f1 = fluka::from_geant4(&reg, &Default::default()).map_err(|e| format!("g4→fluka: {e}"))?.model;
    let m = mcnp::from_fluka(&f1).map_err(|e| format!("fluka→mcnp: {e}"))?.model;
    let text = mcnp::write_string(&m).map_err(|e| e.to_string())?;
    if let Some(o) = out {
        std::fs::write(o.join(path.file_stem().unwrap()).with_extension("mcnp"), &text).ok();
    }
    let m2 = mcnp::read_str(&text).map_err(|e| format!("re-read: {e}"))?;
    let f2 = mcnp::to_fluka(&m2).map_err(|e| format!("mcnp→fluka: {e}"))?.model;
    // f2 region "C<n>" ↔ cell n ↔ f1 region (cell comment)
    let name_of = |r: &str| -> String {
        let n: i64 = r.trim_start_matches('C').parse().unwrap_or(-1);
        m2.cells.get(&n).map(|c| c.comment.clone()).unwrap_or_default()
    };
    let blk = f1.bodies.values().next().unwrap().body.finite_aabb().unwrap();
    let mut s = 0x2545F4914F6CDD1Du64;
    let mut rnd = || {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        (s >> 11) as f64 / (1u64 << 53) as f64
    };
    let n = 3000;
    let mut bad = 0;
    let mut first = None;
    for _ in 0..n {
        let d = blk.max - blk.min;
        let p = blk.min + v3(d.x * rnd(), d.y * rnd(), d.z * rnd()) ;
        let a: Vec<String> = f1.regions_at(p).iter().map(|s| s.to_string()).collect();
        let b: Vec<String> = f2.regions_at(p).iter().map(|r| name_of(r)).collect();
        if a != b {
            bad += 1;
            first.get_or_insert(format!("{p:?}: {a:?} vs {b:?}"));
        }
        let ma: Vec<_> = a.iter().map(|r| f1.material_of(r).unwrap_or("").to_string()).collect();
        let _ = ma;
    }
    Ok(format!(
        "{} cells, {} surfaces, {} materials, mismatch {:.2}%{}",
        m2.cells.len(),
        m2.surfaces.len(),
        m2.materials.len(),
        100.0 * bad as f64 / n as f64,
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
    let (mut ok, mut fail) = (0, 0);
    for f in files {
        match check(&f, out) {
            Ok(s) => {
                ok += 1;
                println!("OK   {} {s}", f.file_name().unwrap().to_string_lossy())
            }
            Err(e) => {
                fail += 1;
                println!("FAIL {}: {e}", f.file_name().unwrap().to_string_lossy())
            }
        }
    }
    println!("{ok} ok, {fail} failed");
}
