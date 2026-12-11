//! Read STEP files and report bodies, volumes and closedness.
use rsg4ometry::step::{read_file, StepOptions};
use std::time::Instant;

fn main() {
    for path in std::env::args().skip(1) {
        let t = Instant::now();
        match read_file(&path, &StepOptions::default()) {
            Ok(c) => {
                let reg = c.model;
                let mut tot = 0.0;
                let mut open = 0;
                let mut nt = 0;
                for lv in reg.logical_volumes.values() {
                    if let Ok(m) = rsg4ometry::mesh::Mesher::with_options(&reg, Default::default()).solid(&lv.solid).map(|c| rsg4ometry::mesh::Mesh::from_csg(&c))
                        && lv.name != reg.world_volume().unwrap() {
                            tot += m.volume();
                            nt += m.triangles.len();
                            if !m.is_closed() {
                                open += 1;
                                println!("   open: {}", lv.name);
                            }
                        }
                }
                println!(
                    "OK {path}: {} lvs, {} assemblies, vol(sum of lvs) {:.6e} mm3, {nt} tris, {open} open, {:.2}s",
                    reg.logical_volumes.len() - 1,
                    reg.assemblies.len(),
                    tot,
                    t.elapsed().as_secs_f64()
                );
                for w in c.warnings.iter().take(10) {
                    println!("   warn: {w}");
                }
                if let Ok(dir) = std::env::var("OUT") {
                    let name = std::path::Path::new(&path).file_stem().unwrap().to_string_lossy().to_string();
                    rsg4ometry::gdml::write_file(&reg, format!("{dir}/{name}.gdml")).unwrap();
                }
            }
            Err(e) => println!("FAIL {path}: {e}"),
        }
    }
}
