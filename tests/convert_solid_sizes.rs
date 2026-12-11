//! Port of pyg4ometry's `tests/convert/test_SolidSizes.py`: half-lengths
//! and radii of solids are taken the same way (as in Geant4) by the
//! mesher and by the conversion to FLUKA.

use rsg4ometry::fluka::{self, FlukaRegistry};
use rsg4ometry::math::{v3, Vec3};
use rsg4ometry::mesh::{Mesh, Mesher};
use rsg4ometry::*;

/// A registry with solid `s` (GDML element `solid`) as material G4_Fe in
/// a G4_Galactic world box of side 2 m.
fn registry(solid: &str) -> Registry {
    let text = format!(
        r#"<?xml version="1.0"?>
<gdml><define/><materials/><solids>
<box name="ws" x="2000" y="2000" z="2000" lunit="mm"/>
{solid}
</solids><structure>
<volume name="sl"><materialref ref="G4_Fe"/><solidref ref="s"/></volume>
<volume name="wl"><materialref ref="G4_Galactic"/><solidref ref="ws"/><physvol name="s_pv"><volumeref ref="sl"/></physvol></volume>
</structure><setup name="Default" version="1.0"><world ref="wl"/></setup></gdml>"#
    );
    gdml::read_str(&text, std::path::Path::new(".")).unwrap()
}

fn mesh(r: &Registry) -> Mesh {
    Mesh::from_csg(&Mesher::new(r).solid("s").unwrap())
}

/// The FLUKA conversion of `r`.
fn to_fluka(r: &Registry) -> FlukaRegistry {
    fluka::from_geant4(r, &Default::default()).unwrap().model
}

/// Whether a point (mm) is in a region of the solid (material G4_Fe).
fn inside(f: &FlukaRegistry, p: Vec3) -> bool {
    f.regions.keys().filter(|n| f.material_of(n).is_some_and(|m| m.contains("IRON") || m.contains("Fe"))).any(|n| f.region_contains(n, p).unwrap())
}

fn approx(a: f64, b: f64, rel: f64) -> bool {
    (a - b).abs() <= rel * b.abs().max(1.0)
}

/// As in Geant4 and GDML, dz is a half-length: the paraboloid spans -dz
/// to +dz with radius rlo at -dz and rhi at +dz.
#[test]
fn paraboloid_mesh_half_length() {
    let m = mesh(&registry(r#"<paraboloid name="s" rlo="5" rhi="20" dz="10" lunit="mm"/>"#));
    let (lo, hi) = m.bounding_box().unwrap();
    assert!(approx(lo.z, -10.0, 1e-9) && approx(hi.z, 10.0, 1e-9), "{lo:?} {hi:?}");
    assert!(approx(hi.x, 20.0, 1e-3), "{hi:?}");
    let bottom = m.vertices.iter().filter(|v| (v.z + 10.0).abs() < 1e-9).map(|v| v.x.hypot(v.y)).fold(0.0, f64::max);
    assert!(approx(bottom, 5.0, 1e-3), "{bottom}");
}

/// The end planes of the converted region are at ±dz (dz = 100 mm).
#[test]
fn paraboloid_to_fluka_half_length() {
    let f = to_fluka(&registry(r#"<paraboloid name="s" rlo="50" rhi="200" dz="100" lunit="mm"/>"#));
    for z in [-99.0, 99.0] {
        assert!(inside(&f, v3(0.0, 0.0, z)), "z = {z}");
    }
    for z in [-101.0, 101.0] {
        assert!(!inside(&f, v3(0.0, 0.0, z)), "z = {z}");
    }
    // radius rhi at +dz, rlo at -dz
    assert!(inside(&f, v3(195.0, 0.0, 99.9)) && !inside(&f, v3(205.0, 0.0, 99.9)));
    assert!(inside(&f, v3(0.0, 48.0, -99.9)) && !inside(&f, v3(0.0, 52.0, -99.9)));
}

/// The top face of the generic trap mesh is at the top vertices. Bottom
/// 10 x 10 mm, top 20 x 20 mm, dz a half-length of 15 mm.
#[test]
fn generic_trap_mesh_reaches_top_face() {
    let m = mesh(&registry(
        r#"<arb8 name="s" v1x="-5" v1y="-5" v2x="-5" v2y="5" v3x="5" v3y="5" v4x="5" v4y="-5" v5x="-10" v5y="-10" v6x="-10" v6y="10" v7x="10" v7y="10" v8x="10" v8y="-10" dz="15" lunit="mm"/>"#,
    ));
    let max_abs = |z: f64| m.vertices.iter().filter(|v| (v.z - z).abs() < 1e-9).map(|v| v.x.abs().max(v.y.abs())).fold(0.0, f64::max);
    assert!(approx(max_abs(15.0), 10.0, 1e-9), "top {}", max_abs(15.0));
    assert!(approx(max_abs(-15.0), 5.0, 1e-9), "bottom {}", max_abs(-15.0));
    // frustum of square cross-section, h / 3 (A1 + A2 + sqrt(A1 A2))
    assert!(approx(m.volume(), 30.0 / 3.0 * (100.0 + 400.0 + 200.0), 1e-6), "{}", m.volume());
}

/// Radii up to 80 mm and z up to 300 mm give a region reaching 80 mm in
/// radius (at the corners of the hexagon) and 300 mm in z.
#[test]
fn generic_polyhedra_to_fluka_size() {
    let f = to_fluka(&registry(
        r#"<genericPolyhedra name="s" startphi="0" deltaphi="360" numsides="6" aunit="deg" lunit="mm">
<rzpoint r="20" z="0"/><rzpoint r="80" z="0"/><rzpoint r="80" z="300"/><rzpoint r="20" z="300"/></genericPolyhedra>"#,
    ));
    // corner at phi = 0, side centre at phi = 30 deg (80 cos 30 = 69.3)
    assert!(inside(&f, v3(79.0, 0.0, 150.0)) && !inside(&f, v3(81.0, 0.0, 150.0)));
    let c = (30f64).to_radians();
    assert!(inside(&f, v3(68.0 * c.cos(), 68.0 * c.sin(), 150.0)) && !inside(&f, v3(70.5 * c.cos(), 70.5 * c.sin(), 150.0)));
    assert!(inside(&f, v3(50.0, 0.0, 299.0)) && !inside(&f, v3(50.0, 0.0, 301.0)));
    assert!(inside(&f, v3(50.0, 0.0, 1.0)) && !inside(&f, v3(50.0, 0.0, -1.0)));
    assert!(!inside(&f, v3(10.0, 0.0, 150.0)));
}
