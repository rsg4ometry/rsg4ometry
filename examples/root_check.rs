//! Convert ROOT TGeo files and compare with GDML files of the same stem.
use rsg4ometry::analysis::scene_meshes;
fn summary(reg: &rsg4ometry::Registry) -> rsg4ometry::Result<Vec<(f64, [f64; 6])>> {
    let ms = scene_meshes(reg, reg.world_volume()?, None, true, Default::default())?;
    let mut v: Vec<(f64, [f64; 6])> = ms
        .iter()
        .map(|m| {
            let (lo, hi) = m.mesh.bounding_box().unwrap_or_default();
            (m.mesh.volume(), [lo.x, lo.y, lo.z, hi.x, hi.y, hi.z])
        })
        .collect();
    v.sort_by(|a, b| a.0.total_cmp(&b.0));
    Ok(v)
}
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let gdml_dir = &a[1];
    for path in &a[2..] {
        let stem = std::path::Path::new(path).file_stem().unwrap().to_string_lossy().to_string();
        let c = match rsg4ometry::root::read_file(path, &Default::default()) {
            Ok(c) => c,
            Err(e) => {
                println!("FAIL {stem}: {e}");
                continue;
            }
        };
        for w in &c.warnings {
            println!("   warn: {w}");
        }
        let s1 = summary(&c.model);
        let g = format!("{gdml_dir}/{stem}.gdml");
        let s2 = rsg4ometry::gdml::read_file(&g).and_then(|r| summary(&r));
        match (s1, s2) {
            (Ok(x), Ok(y)) => {
                let same = x.len() == y.len()
                    && x.iter().zip(&y).all(|(p, q)| (p.0 - q.0).abs() <= 1e-3 * q.0.abs().max(1.0) && p.1.iter().zip(&q.1).all(|(u, v)| (u - v).abs() < 1e-3 * (1.0 + v.abs())));
                println!("{} {stem}: {} meshes, vols {:?}", if same { "OK" } else { "DIFF" }, x.len(), x.iter().map(|p| (p.0 * 1000.0).round() / 1000.0).collect::<Vec<_>>());
                if !same {
                    println!("     gdml: {:?}", y.iter().map(|p| ((p.0 * 1000.0).round() / 1000.0, p.1)).collect::<Vec<_>>());
                    println!("     root: {:?}", x.iter().map(|p| ((p.0 * 1000.0).round() / 1000.0, p.1)).collect::<Vec<_>>());
                }
            }
            (Ok(x), Err(e)) => println!("NOREF {stem}: {} meshes ({e})", x.len()),
            (Err(e), _) => println!("FAIL {stem}: mesh {e}"),
        }
        if let Ok(dir) = std::env::var("OUT") {
            rsg4ometry::gdml::write_file(&c.model, format!("{dir}/{stem}.gdml")).unwrap();
        }
    }
}
