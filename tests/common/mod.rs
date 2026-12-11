//! Helpers shared by the integration tests ported from pyg4ometry.
#![allow(dead_code)]

use rsg4ometry::*;
use std::path::{Path, PathBuf};

/// The pyg4ometry test data (`testdata` submodule or
/// `RSG4OMETRY_TESTDATA`), if available.
pub fn testdata() -> Option<PathBuf> {
    let base = std::env::var("RSG4OMETRY_TESTDATA")
        .map(PathBuf::from)
        .unwrap_or_else(|_| Path::new(env!("CARGO_MANIFEST_DIR")).join("testdata"));
    let d = base.join("data");
    d.is_dir().then_some(d)
}

/// Path of a file in the test data; `None` (test skipped) if the data
/// is not checked out.
pub fn testdata_file(rel: &str) -> Option<PathBuf> {
    match testdata() {
        Some(d) => Some(d.join(rel)),
        None => {
            eprintln!("test data not found (git submodule update --init): skipped");
            None
        }
    }
}

/// Fresh scratch directory for one test.
pub fn tmpdir(name: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join(name);
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// Files of the crate's own test data directory (`tests/data`).
pub fn data(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data").join(name)
}

/// pyg4ometry-style construction helpers.
pub trait Build {
    fn put_solid(&mut self, s: Solid) -> String;
    fn nist(&mut self, name: &str) -> String;
    fn lv(&mut self, solid: &str, material: &str, name: &str) -> String;
    fn assembly(&mut self, name: &str) -> String;
    /// `PhysicalVolume(rotation, position, lv, name, mother)` (mm, rad).
    fn pv(&mut self, rot: [f64; 3], pos: [f64; 3], volume: &str, name: &str, mother: &str) -> String;
    fn pv_full(&mut self, rot: [f64; 3], pos: [f64; 3], volume: &str, name: &str, mother: &str, copy: i64, scale: Option<[f64; 3]>)
    -> String;
}

impl Build for Registry {
    fn put_solid(&mut self, s: Solid) -> String {
        let n = s.name.clone();
        self.add_solid(s).unwrap();
        n
    }
    fn nist(&mut self, name: &str) -> String {
        self.ensure_nist_material(name);
        name.to_string()
    }
    fn lv(&mut self, solid: &str, material: &str, name: &str) -> String {
        self.add_logical_volume(LogicalVolume::new(name, solid, material)).unwrap();
        name.to_string()
    }
    fn assembly(&mut self, name: &str) -> String {
        self.add_assembly(AssemblyVolume::new(name)).unwrap();
        name.to_string()
    }
    fn pv(&mut self, rot: [f64; 3], pos: [f64; 3], volume: &str, name: &str, mother: &str) -> String {
        self.pv_full(rot, pos, volume, name, mother, 0, None)
    }
    fn pv_full(&mut self, rot: [f64; 3], pos: [f64; 3], volume: &str, name: &str, mother: &str, copy: i64, scale: Option<[f64; 3]>)
    -> String {
        let mut p = Placement::new().with_rotation(rot[0], rot[1], rot[2], "rad").with_position(pos[0], pos[1], pos[2], "mm");
        if let Some(s) = scale {
            p = p.with_scale(s[0], s[1], s[2]);
        }
        self.add_daughter(mother, PhysicalVolume::new(name, volume, p).with_copy_number(copy)).unwrap();
        name.to_string()
    }
}

/// Build a [`SolidKind`] whose fields are expressions:
/// `kind!(Tubs { rmin: "trmin", rmax: 10, ... })`.
#[macro_export]
macro_rules! kind {
    ($V:ident { $($f:ident : $v:expr),* $(,)? }) => {
        rsg4ometry::SolidKind::$V { $($f: rsg4ometry::Expr::from($v)),* }
    };
}

/// Add a constant, returning its name.
pub fn c(reg: &mut Registry, name: &str, v: &str) -> String {
    reg.add_constant(name, v).unwrap();
    name.to_string()
}

/// The world most pyg4ometry tests use: constants `wx`, `wy`, `wz` = 100,
/// box `ws`, G4_Galactic logical volume `wl`, set as world.
pub fn std_world(reg: &mut Registry) {
    for n in ["wx", "wy", "wz"] {
        reg.add_constant(n, "100").unwrap();
    }
    reg.add_solid(Solid::box_("ws", "wx", "wy", "wz")).unwrap();
    reg.ensure_nist_material("G4_Galactic");
    reg.add_logical_volume(LogicalVolume::new("wl", "ws", "G4_Galactic")).unwrap();
    reg.set_world("wl");
}

/// Logical volume `lv` of `solid` and `material`, placed unrotated at the
/// origin of `wl` as `pv`.
pub fn place_in_world(reg: &mut Registry, solid: &str, material: &str, lv: &str, pv: &str) {
    reg.ensure_nist_material(material);
    reg.add_logical_volume(LogicalVolume::new(lv, solid, material)).unwrap();
    reg.add_daughter("wl", PhysicalVolume::new(pv, lv, Placement::new())).unwrap();
}

/// Write the registry to GDML, read it back and check that nothing changed;
/// then (if the test data is available) check it is numerically equal to
/// pyg4ometry's reference file (`compareGdmlNumericallyWithAssert`).
pub fn check_gdml(reg: &Registry, out_name: &str, reference: Option<&str>) -> Registry {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join("gdml_out");
    std::fs::create_dir_all(&dir).unwrap();
    let out = dir.join(out_name);
    gdml::write_file(reg, &out).unwrap();
    let back = gdml::read_file(&out).unwrap();
    let d = compare::registries_numerically(reg, &back, 1e-9);
    assert!(d.is_empty(), "{out_name}: write/read round trip differs: {d:#?}");
    if let (Some(r), Some(td)) = (reference, testdata()) {
        let refreg = gdml::read_file(td.join("gdml").join(r)).unwrap();
        let d = compare::registries_numerically(&refreg, &back, 1e-6);
        assert!(d.is_empty(), "{out_name} vs reference {r}: {d:#?}");
    }
    back
}

/// pyg4ometry's mesh validity checks: non-empty, closed, outward facing,
/// not self-intersecting.
pub fn check_mesh(reg: &Registry, solid: &str) -> mesh::MeshInfo {
    let m = mesh::Mesh::from_csg(&mesh::Mesher::new(reg).solid(solid).unwrap());
    let i = m.info();
    assert!(!i.null, "{solid}: null mesh");
    assert!(i.closed, "{solid}: mesh not closed");
    assert!(i.outward, "{solid}: mesh not outward ({})", i.volume);
    assert!(!i.self_intersect, "{solid}: mesh self-intersects");
    i
}

/// Assert an evaluated scalar parameter.
pub fn assert_param(reg: &Registry, solid: &str, name: &str, expected: f64) {
    let v = reg.solids[solid].parameter_f64(reg, name).unwrap();
    assert!((v - expected).abs() <= 1e-9 * (1.0 + expected.abs()), "{solid}.{name} = {v}, expected {expected}");
}

/// Assert an evaluated list parameter.
pub fn assert_param_list(reg: &Registry, solid: &str, name: &str, expected: &[f64]) {
    let v = reg.solids[solid].parameter(reg, name).unwrap().to_vec();
    assert_eq!(v.len(), expected.len(), "{solid}.{name} = {v:?}");
    for (a, b) in v.iter().zip(expected) {
        assert!((a - b).abs() <= 1e-9 * (1.0 + b.abs()), "{solid}.{name} = {v:?}, expected {expected:?}");
    }
}

/// Python's `random` module (MT19937 with `init_by_array` seeding), so
/// tests that use `random.seed(n)` produce the same numbers.
pub struct PyRandom {
    mt: [u32; 624],
    i: usize,
}

impl PyRandom {
    pub fn new(seed: u64) -> Self {
        let mut key: Vec<u32> = Vec::new();
        let mut s = seed;
        loop {
            key.push(s as u32);
            s >>= 32;
            if s == 0 {
                break;
            }
        }
        let mut mt = [0u32; 624];
        mt[0] = 19650218;
        for i in 1..624 {
            mt[i] = 1812433253u32.wrapping_mul(mt[i - 1] ^ (mt[i - 1] >> 30)).wrapping_add(i as u32);
        }
        let (mut i, mut j) = (1usize, 0usize);
        for _ in 0..624.max(key.len()) {
            mt[i] = (mt[i] ^ (mt[i - 1] ^ (mt[i - 1] >> 30)).wrapping_mul(1664525)).wrapping_add(key[j]).wrapping_add(j as u32);
            i += 1;
            j += 1;
            if i >= 624 {
                mt[0] = mt[623];
                i = 1;
            }
            if j >= key.len() {
                j = 0;
            }
        }
        for _ in 0..623 {
            mt[i] = (mt[i] ^ (mt[i - 1] ^ (mt[i - 1] >> 30)).wrapping_mul(1566083941)).wrapping_sub(i as u32);
            i += 1;
            if i >= 624 {
                mt[0] = mt[623];
                i = 1;
            }
        }
        mt[0] = 0x8000_0000;
        PyRandom { mt, i: 624 }
    }

    fn next_u32(&mut self) -> u32 {
        if self.i >= 624 {
            for k in 0..624 {
                let y = (self.mt[k] & 0x8000_0000) | (self.mt[(k + 1) % 624] & 0x7fff_ffff);
                let mut v = self.mt[(k + 397) % 624] ^ (y >> 1);
                if y & 1 != 0 {
                    v ^= 0x9908_b0df;
                }
                self.mt[k] = v;
            }
            self.i = 0;
        }
        let mut y = self.mt[self.i];
        self.i += 1;
        y ^= y >> 11;
        y ^= (y << 7) & 0x9d2c_5680;
        y ^= (y << 15) & 0xefc6_0000;
        y ^ (y >> 18)
    }

    /// `random.random()`
    pub fn random(&mut self) -> f64 {
        let a = (self.next_u32() >> 5) as f64;
        let b = (self.next_u32() >> 6) as f64;
        (a * 67108864.0 + b) / 9007199254740992.0
    }

    /// `random.uniform(a, b)`
    pub fn uniform(&mut self, a: f64, b: f64) -> f64 {
        a + (b - a) * self.random()
    }
}

/// Inline placement of a boolean's second solid (or a node): rotation
/// and position with units, named `<name>_rotation` / `<name>_translation`.
pub fn transform(name: &str, rot: [Expr; 3], aunit: &str, pos: [Expr; 3], lunit: &str) -> Placement {
    let [rx, ry, rz] = rot;
    let [px, py, pz] = pos;
    Placement {
        rotation: Some(VecRef::Inline { name: Some(format!("{name}_rotation")), v: Vector::new(rx, ry, rz, aunit) }),
        position: Some(VecRef::Inline { name: Some(format!("{name}_translation")), v: Vector::new(px, py, pz, lunit) }),
        ..Default::default()
    }
}
