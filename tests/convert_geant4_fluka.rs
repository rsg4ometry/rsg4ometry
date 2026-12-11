//! Port of pyg4ometry's `tests/convert/test_geant42Fluka.py` (scripts
//! `tests/convert/T*.py`) and `tests/analysis/test_flukaAnalysis.py`.
//!
//! pyg4ometry compares the text of its FLUKA output with reference input
//! files. rsg4ometry names and lays out bodies differently (and always
//! bakes placements into the bodies), so the port compares geometry
//! instead: at sample points around the geometry the material of the
//! Geant4 model (meshed, deepest volume containing the point) must agree
//! with the material of the FLUKA region containing the point, both for
//! rsg4ometry's conversion and for pyg4ometry's reference file (plain or
//! `_baked`, `_cuts`). The Geant4 models are the reference GDML files of
//! the test data where they exist (with the cut / uncut solid swapped in
//! for the other variant) and are rebuilt from the scripts otherwise.

mod common;
use common::*;
use rsg4ometry::fluka::{self, FlukaRegistry};
use rsg4ometry::mesh::MeshOptions;
use rsg4ometry::*;
use std::collections::HashMap;

// ------------------------------------------------------------------ sampling

/// Deterministic points uniformly in a box.
fn points(lo: Vec3, hi: Vec3, n: usize) -> Vec<Vec3> {
    let mut x = 0x9E3779B97F4A7C15u64;
    let mut next = move || {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        x as f64 / u64::MAX as f64
    };
    (0..n).map(|_| Vec3::new(lo.x + (hi.x - lo.x) * next(), lo.y + (hi.y - lo.y) * next(), lo.z + (hi.z - lo.z) * next())).collect()
}

/// Materials of the Geant4 model at the points (deepest volume).
fn g4_labels(g: &Registry, pts: &[Vec3]) -> Vec<String> {
    let world = g.world.clone().unwrap();
    let world_material = g.logical_volumes[&world].material.clone();
    let opts = MeshOptions { nslice: 64, nstack: 32 };
    let meshes: Vec<_> = analysis::scene_meshes(g, &world, None, true, opts)
        .unwrap()
        .into_iter()
        .filter_map(|m| m.mesh.bounding_box().map(|bb| (bb, m)))
        .collect();
    pts.iter()
        .map(|p| {
            meshes
                .iter()
                .rev()
                .find(|((lo, hi), m)| p.x >= lo.x && p.y >= lo.y && p.z >= lo.z && p.x <= hi.x && p.y <= hi.y && p.z <= hi.z && m.mesh.contains(*p))
                .map(|(_, m)| m.material.clone())
                .unwrap_or_else(|| world_material.clone())
        })
        .collect()
}

/// Materials of the FLUKA model at the points ("none" outside all
/// regions); also counts points in more than one region.
fn fluka_labels(f: &FlukaRegistry, pts: &[Vec3]) -> (Vec<String>, usize) {
    let mut multiple = 0;
    let labels = pts
        .iter()
        .map(|p| {
            let inside = |b: &str| f.bodies[b].body.contains(*p);
            let hits: Vec<&String> = f.regions.iter().filter(|(_, r)| r.zones.iter().any(|z| z.contains(&inside))).map(|(n, _)| n).collect();
            if hits.len() > 1 {
                multiple += 1;
            }
            match hits.first() {
                Some(r) => f.assignments.get(*r).cloned().unwrap_or_else(|| format!("unassigned {r}")),
                None => "none".into(),
            }
        })
        .collect();
    (labels, multiple)
}

/// Number of points whose labels disagree under the best one-to-one map
/// between the two label sets (material names differ between the models).
fn disagreements(a: &[String], b: &[String]) -> (usize, Vec<((String, String), usize)>) {
    let mut counts: HashMap<(String, String), usize> = HashMap::new();
    for (x, y) in a.iter().zip(b) {
        *counts.entry((x.clone(), y.clone())).or_default() += 1;
    }
    let mut pairs: Vec<_> = counts.into_iter().collect();
    pairs.sort_by(|x, y| y.1.cmp(&x.1).then(x.0.cmp(&y.0)));
    let (mut used_a, mut used_b) = (vec![], vec![]);
    let mut agree = 0;
    for ((x, y), n) in &pairs {
        if !used_a.contains(x) && !used_b.contains(y) {
            used_a.push(x.clone());
            used_b.push(y.clone());
            agree += n;
        }
    }
    (a.len() - agree, pairs)
}

/// Sample points around the placed volumes (their extent plus 10%,
/// within the world).
fn sample_points(g: &Registry, n: usize) -> Vec<Vec3> {
    let world = g.world.clone().unwrap();
    let (wlo, whi) = analysis::lv_extent(g, &world, true).unwrap().unwrap();
    let (lo, hi) = analysis::lv_extent(g, &world, false).unwrap().unwrap_or((wlo, whi));
    let m = (hi - lo) * 0.1;
    points((lo - m).max(wlo), (hi + m).min(whi), n)
}

/// Check rsg4ometry's conversion of `g` (and its write / read round
/// trip) and, if available, pyg4ometry's reference conversion `reference`
/// against the Geant4 model. Returns rsg4ometry's FLUKA model.
fn check(what: &str, g: &Registry, reference: Option<&str>, tol: f64) -> FlukaRegistry {
    check_against(what, g, reference, None, tol)
}

/// As [`check`], but pyg4ometry's reference is compared with
/// `reference_model` (the Geant4 model as pyg4ometry's converter reads
/// it, see [`pyg4_booleans`], [`pyg4_polyhedra`] and [`unreflected`])
/// instead of with `g`.
fn check_against(what: &str, g: &Registry, reference: Option<&str>, reference_model: Option<&Registry>, tol: f64) -> FlukaRegistry {
    let ours = fluka::from_geant4(g, &Default::default()).unwrap_or_else(|e| panic!("{what}: {e}")).model;
    let text = fluka::write_string(&ours).unwrap();
    let back = fluka::read_str(&text).unwrap_or_else(|e| panic!("{what}: written file: {e}"));
    assert_eq!(back.regions.len(), ours.regions.len(), "{what}: regions after writing");
    let pts = sample_points(g, 3000);
    let g4 = g4_labels(g, &pts);
    let ref_g4 = reference_model.map(|m| g4_labels(m, &pts));
    let assert_agrees = |name: &str, f: &FlukaRegistry, tol: f64| {
        let (labels, multiple) = fluka_labels(f, &pts);
        let expected = if name.starts_with("pyg4ometry") { ref_g4.as_ref().unwrap_or(&g4) } else { &g4 };
        let (bad, pairs) = disagreements(expected, &labels);
        assert!(multiple <= pts.len() / 1000, "{what}: {name}: {multiple} points in several regions");
        assert!(bad as f64 <= tol * pts.len() as f64, "{what}: {name}: {bad} of {} sample points disagree: {pairs:?}", pts.len());
    };
    assert_agrees("rsg4ometry", &ours, tol);
    assert_agrees("rsg4ometry written and read", &back, tol);
    if let Some(r) = reference.and_then(|r| testdata_file(&format!("convert/{r}"))) {
        let f = fluka::read_file(&r).unwrap_or_else(|e| panic!("{what}: reference: {e}"));
        assert_agrees("pyg4ometry reference", &f, tol);
    }
    ours
}

// ------------------------------------------------------------------ pyg4ometry's readings

/// `g` with the rotations of boolean operands and multi-union nodes
/// inverted. Geant4 places a boolean operand like a daughter volume (the
/// GDML reader uses the inverse of the rotation for both); pyg4ometry's
/// FLUKA converter applies the operand rotation the other way round, so
/// its references for rotated booleans (T028 to T031) match this model.
fn pyg4_booleans(g: &Registry) -> Registry {
    let mut out = g.clone();
    let invert = |p: &mut rsg4ometry::define::Placement| {
        if let Some(r) = &p.rotation {
            let r = g.eval_vecref(r).unwrap();
            let i = rsg4ometry::math::Mat3::from_gdml_rotation(r).transpose().to_gdml_rotation();
            p.rotation = Some(rsg4ometry::define::VecRef::inline(i.x, i.y, i.z, "rad"));
        }
    };
    for s in out.solids.values_mut() {
        match &mut s.kind {
            solid::SolidKind::Boolean { placement, first_placement, .. } => {
                invert(placement);
                invert(first_placement);
            }
            solid::SolidKind::MultiUnion { nodes } => nodes.iter_mut().for_each(|n| invert(&mut n.placement)),
            _ => {}
        }
    }
    out
}

/// `g` with the `zplane` radii of polyhedra multiplied by
/// `cos(deltaphi / numsides / 2)`. Geant4 takes the radii as distances to
/// the sides; pyg4ometry's FLUKA converter takes them as distances to the
/// corners, so its reference for T013 matches these smaller polyhedra.
fn pyg4_polyhedra(g: &Registry) -> Registry {
    let mut out = g.clone();
    for s in out.solids.values_mut() {
        let angle = if s.aunit == "deg" { PI / 180.0 } else { 1.0 };
        if let solid::SolidKind::Polyhedra { deltaphi, numsides, zplanes, .. } = &mut s.kind {
            let c = (0.5 * g.eval(deltaphi).unwrap() * angle / g.eval(numsides).unwrap()).cos();
            for z in zplanes {
                z.rmin = (g.eval(&z.rmin).unwrap() * c).into();
                z.rmax = (g.eval(&z.rmax).unwrap() * c).into();
            }
        }
    }
    out
}

/// `g` with the scales (reflections) of its placements dropped: FLUKA's
/// `ROT-DEFI` cannot reflect and pyg4ometry's converter, unless it bakes
/// the transforms into the bodies, leaves the reflection out (T202).
fn unreflected(g: &Registry) -> Registry {
    let mut out = g.clone();
    for lv in out.logical_volumes.values_mut() {
        for pv in &mut lv.daughters {
            if let volume::PvKind::Placement { placement, .. } = &mut pv.kind {
                placement.scale = None;
            }
        }
    }
    out
}

// ------------------------------------------------------------------ models

/// A script's model from the reference GDML of the test data. The GDML
/// files were written by an older version of most scripts: the solids
/// are the same (except where `edit` replaces one, as `(element start,
/// new element)`), but the solid was placed unrotated at the origin of a
/// world of another size. `world` (side, mm) and `placement` (rotation,
/// position) restore the script's.
fn script_gdml(stem: &str, world: Option<f64>, placement: Option<([f64; 3], [f64; 3])>, edit: Option<(&str, &str)>) -> Option<Registry> {
    let p = testdata_file(&format!("convert/{stem}.gdml"))?;
    let mut text = std::fs::read_to_string(p).unwrap();
    let mut replace = |start: &str, new: &str| {
        let i = text.find(start).unwrap_or_else(|| panic!("{stem}: no {start}"));
        let j = i + text[i..].find("/>").unwrap() + 2;
        text.replace_range(i..j, new);
    };
    if let Some((start, new)) = edit {
        replace(start, new);
    }
    if let Some(w) = world {
        replace(r#"<box name="ws""#, &format!(r#"<box name="ws" x="{w}" y="{w}" z="{w}" lunit="mm"/>"#));
    }
    if let Some((rot, pos)) = placement {
        let i = text.find("</physvol>").unwrap();
        let start = text[..i].rfind("<physvol").unwrap();
        assert!(!text[start..i].contains("<position"), "{stem}: already placed");
        text.insert_str(
            i,
            &format!(
                r#"<position name="script_pos" x="{}" y="{}" z="{}" unit="mm"/><rotation name="script_rot" x="{}" y="{}" z="{}" unit="rad"/>"#,
                pos[0], pos[1], pos[2], rot[0], rot[1], rot[2]
            ),
        );
    }
    Some(gdml::read_str(&text, std::path::Path::new(".")).unwrap_or_else(|e| panic!("{stem}: {e}")))
}

/// A GDML model: a world box `ws` (side `world` in `unit`) of
/// G4_Galactic holding `daughters`; `volumes` are the other logical
/// volumes (in dependency order).
fn model(world: f64, unit: &str, solids: &str, volumes: &str, daughters: &str) -> Registry {
    let text = format!(
        r#"<?xml version="1.0"?>
<gdml>
<define/>
<materials/>
<solids>
<box name="ws" x="{world}" y="{world}" z="{world}" lunit="{unit}"/>
{solids}
</solids>
<structure>
{volumes}
<volume name="wl"><materialref ref="G4_Galactic"/><solidref ref="ws"/>
{daughters}
</volume>
</structure>
<setup name="Default" version="1.0"><world ref="wl"/></setup>
</gdml>"#
    );
    gdml::read_str(&text, std::path::Path::new(".")).unwrap_or_else(|e| panic!("{e}\n{text}"))
}

fn volume(name: &str, solid: &str, material: &str, daughters: &str) -> String {
    format!(r#"<volume name="{name}"><materialref ref="{material}"/><solidref ref="{solid}"/>{daughters}</volume>"#)
}

fn physvol(name: &str, lv: &str, rot: [f64; 3], pos: [f64; 3], unit: &str) -> String {
    format!(
        r#"<physvol name="{name}"><volumeref ref="{lv}"/><position name="{name}_pos" x="{}" y="{}" z="{}" unit="{unit}"/><rotation name="{name}_rot" x="{}" y="{}" z="{}" unit="rad"/></physvol>"#,
        pos[0], pos[1], pos[2], rot[0], rot[1], rot[2]
    )
}

const PI: f64 = std::f64::consts::PI;
const TOL: f64 = 0.01;

macro_rules! gdml_cases {
    ($($name:ident: $stem:literal, $world:expr, $placement:expr, $edit:expr, $reference:literal $(, $reading:ident)?;)*) => {$(
        #[test]
        fn $name() {
            let Some(g) = script_gdml($stem, $world, $placement, $edit) else { return };
            let reading: Option<Registry> = None $(.or(Some($reading(&g))))?;
            check_against(stringify!($name), &g, Some($reference), reading.as_ref(), TOL);
        }
    )*};
}

/// The placement of most scripts: turned by 45 degrees about x, moved
/// along y.
const fn turned(y: f64) -> Option<([f64; 3], [f64; 3])> {
    Some(([PI / 4.0, 0.0, 0.0], [0.0, y, 0.0]))
}

const T006_SCRIPT: Option<(&str, &str)> = Some((r#"<trd name="ts""#, r#"<trd name="ts" x1="75" x2="25" y1="50" y2="75" z="75" lunit="mm"/>"#));

const T002_CUTS: Option<(&str, &str)> =
    Some((r#"<tube name="ts""#, r#"<tube name="ts" rmin="2.5" rmax="10" z="50" startphi="0" deltaphi="1.5*pi" lunit="mm" aunit="rad"/>"#));
const T003_UNCUT: Option<(&str, &str)> = Some((
    r#"<cutTube name="ts""#,
    r#"<cutTube name="ts" z="50" rmin="0" rmax="10" startphi="0" deltaphi="2*pi" lowX="0" lowY="0" lowZ="-1" highX="0" highY="0" highZ="1" lunit="mm" aunit="rad"/>"#,
));
const T004_UNCUT: Option<(&str, &str)> =
    Some((r#"<cone name="cs""#, r#"<cone name="cs" rmin1="0" rmax1="20" rmin2="0" rmax2="10" z="100" startphi="0" deltaphi="2*pi" lunit="mm" aunit="rad"/>"#));
const T008_UNCUT: Option<(&str, &str)> =
    Some((r#"<sphere name="ss""#, r#"<sphere name="ss" rmin="0" rmax="10" startphi="0" deltaphi="2*pi" starttheta="0" deltatheta="pi" lunit="mm" aunit="rad"/>"#));
const T010_UNCUT: Option<(&str, &str)> =
    Some((r#"<torus name="ts""#, r#"<torus name="ts" rmin="0" rmax="10" rtor="40" startphi="0" deltaphi="2*pi" lunit="mm" aunit="rad"/>"#));

gdml_cases! {
    t001_box: "T001_geant4Box2Fluka", None, None, None, "T001_geant4Box2Fluka.inp";
    t001_box_baked: "T001_geant4Box2Fluka", None, None, None, "T001_geant4Box2Fluka_baked.inp";
    t002_tubs: "T002_geant4Tubs2Fluka", None, None, None, "T002_geant4Tubs2Fluka.inp";
    t002_tubs_baked: "T002_geant4Tubs2Fluka", None, None, None, "T002_geant4Tubs2Fluka_baked.inp";
    t002_tubs_cuts: "T002_geant4Tubs2Fluka", None, None, T002_CUTS, "T002_geant4Tubs2Fluka_cuts.inp";
    t002_tubs_cuts_baked: "T002_geant4Tubs2Fluka", None, None, T002_CUTS, "T002_geant4Tubs2Fluka_cuts_baked.inp";
    t003_cuttubs: "T003_geant4CutTubs2Fluka", Some(200.0), turned(25.0), T003_UNCUT, "T003_geant4CutTubs2Fluka.inp";
    t003_cuttubs_cuts: "T003_geant4CutTubs2Fluka", Some(200.0), turned(25.0), None, "T003_geant4CutTubs2Fluka_cuts.inp";
    t003_cuttubs_baked: "T003_geant4CutTubs2Fluka", Some(200.0), turned(25.0), T003_UNCUT, "T003_geant4CutTubs2Fluka_baked.inp";
    t003_cuttubs_cuts_baked: "T003_geant4CutTubs2Fluka", Some(200.0), turned(25.0), None, "T003_geant4CutTubs2Fluka_cuts_baked.inp";
    t004_cons: "T004_geant4Cons2Fluka", Some(200.0), turned(25.0), T004_UNCUT, "T004_geant4Cons2Fluka.inp";
    t004_cons_cuts: "T004_geant4Cons2Fluka", Some(200.0), turned(25.0), None, "T004_geant4Cons2Fluka_cuts.inp";
    t004_cons_baked: "T004_geant4Cons2Fluka", Some(200.0), turned(25.0), T004_UNCUT, "T004_geant4Cons2Fluka_baked.inp";
    t004_cons_cuts_baked: "T004_geant4Cons2Fluka", Some(200.0), turned(25.0), None, "T004_geant4Cons2Fluka_cuts_baked.inp";
    t006_trd: "T006_geant4Trd2Fluka", Some(200.0), turned(25.0), T006_SCRIPT, "T006_geant4Trd2Fluka.inp";
    t006_trd_baked: "T006_geant4Trd2Fluka", Some(200.0), turned(25.0), T006_SCRIPT, "T006_geant4Trd2Fluka_baked.inp";
    t007_trap: "T007_geant4Trap2Fluka", Some(100.0), turned(25.0), None, "T007_geant4Trap2Fluka.inp";
    t007_trap_baked: "T007_geant4Trap2Fluka", Some(100.0), turned(25.0), None, "T007_geant4Trap2Fluka_baked.inp";
    t008_sphere: "T008_geant4Sphere2Fluka", Some(100.0), turned(20.0), T008_UNCUT, "T008_geant4Sphere2Fluka.inp";
    t008_sphere_cuts: "T008_geant4Sphere2Fluka", Some(100.0), turned(20.0), None, "T008_geant4Sphere2Fluka_cuts.inp";
    t008_sphere_baked: "T008_geant4Sphere2Fluka", Some(100.0), turned(20.0), T008_UNCUT, "T008_geant4Sphere2Fluka_baked.inp";
    t008_sphere_cuts_baked: "T008_geant4Sphere2Fluka", Some(100.0), turned(20.0), None, "T008_geant4Sphere2Fluka_cuts_baked.inp";
    t009_orb: "T009_geant4Orb2Fluka", Some(100.0), Some(([0.0; 3], [0.0, 15.0, 0.0])), None, "T009_geant4Orb2Fluka.inp";
    t009_orb_baked: "T009_geant4Orb2Fluka", Some(100.0), Some(([0.0; 3], [0.0, 15.0, 0.0])), None, "T009_geant4Orb2Fluka_baked.inp";
    t010_torus: "T010_geant4Torus2Fluka", Some(200.0), turned(25.0), T010_UNCUT, "T010_geant4Torus2Fluka.inp";
    t010_torus_cuts: "T010_geant4Torus2Fluka", Some(200.0), turned(25.0), None, "T010_geant4Torus2Fluka_cuts.inp";
    t010_torus_baked: "T010_geant4Torus2Fluka", Some(200.0), turned(25.0), T010_UNCUT, "T010_geant4Torus2Fluka_baked.inp";
    t010_torus_cuts_baked: "T010_geant4Torus2Fluka", Some(200.0), turned(25.0), None, "T010_geant4Torus2Fluka_cuts_baked.inp";
    t011_polycone: "T011_geant4Polycone2Fluka", Some(100.0), turned(10.0), None, "T011_geant4Polycone2Fluka.inp";
    t011_polycone_baked: "T011_geant4Polycone2Fluka", Some(100.0), turned(10.0), None, "T011_geant4Polycone2Fluka_baked.inp";
    t012_generic_polycone: "T012_geant4GenericPolycone2Fluka", Some(100.0), turned(20.0), None, "T012_geant4GenericPolycone2Fluka.inp";
    t012_generic_polycone_baked: "T012_geant4GenericPolycone2Fluka", Some(100.0), turned(20.0), None, "T012_geant4GenericPolycone2Fluka_baked.inp";
    t013_polyhedra: "T013_geant4Polyhedra2Fluka", Some(100.0), None, None, "T013_geant4Polyhedra2Fluka.inp", pyg4_polyhedra;
    t013_polyhedra_baked: "T013_geant4Polyhedra2Fluka", Some(100.0), None, None, "T013_geant4Polyhedra2Fluka_baked.inp", pyg4_polyhedra;
    t014_generic_polyhedra: "T014_geant4GenericPolyhedra2Fluka", Some(100.0), None, None, "T014_geant4GenericPolyhedra2Fluka.inp";
    t014_generic_polyhedra_baked: "T014_geant4GenericPolyhedra2Fluka", Some(100.0), None, None, "T014_geant4GenericPolyhedra2Fluka_baked.inp";
    t015_elliptical_tube: "T015_geant4EllipticalTube2Fluka", Some(100.0), turned(15.0), None, "T015_geant4EllipticalTube2Fluka.inp";
    t015_elliptical_tube_baked: "T015_geant4EllipticalTube2Fluka", Some(100.0), turned(15.0), None, "T015_geant4EllipticalTube2Fluka_baked.inp";
    t016_ellipsoid: "T016_geant4Ellipsoid2Fluka", Some(100.0), turned(10.0), None, "T016_geant4Ellipsoid2Fluka.inp";
    t016_ellipsoid_baked: "T016_geant4Ellipsoid2Fluka", Some(100.0), turned(10.0), None, "T016_geant4Ellipsoid2Fluka_baked.inp";
    t017_elliptical_cone: "T017_geant4EllipticalCone2Fluka", Some(200.0), turned(15.0), None, "T017_geant4EllipticalCone2Fluka.inp";
    t017_elliptical_cone_baked: "T017_geant4EllipticalCone2Fluka", Some(200.0), turned(15.0), None, "T017_geant4EllipticalCone2Fluka_baked.inp";
    t018_paraboloid: "T018_geant4Paraboloid2Fluka", Some(200.0), turned(25.0), None, "T018_geant4Paraboloid2Fluka.inp";
    t018_paraboloid_baked: "T018_geant4Paraboloid2Fluka", Some(200.0), turned(25.0), None, "T018_geant4Paraboloid2Fluka_baked.inp";
    t019_hyperboloid: "T019_geant4Hyperboloid2Fluka", Some(200.0), turned(25.0), None, "T019_geant4Hyperboloid2Fluka.inp";
    t019_hyperboloid_baked: "T019_geant4Hyperboloid2Fluka", Some(200.0), turned(25.0), None, "T019_geant4Hyperboloid2Fluka_baked.inp";
    t020_tet: "T020_geant4Tet2Fluka", Some(100.0), turned(20.0), None, "T020_geant4Tet2Fluka.inp";
    t020_tet_baked: "T020_geant4Tet2Fluka", Some(100.0), turned(20.0), None, "T020_geant4Tet2Fluka_baked.inp";
    t021_extruded_solid: "T021_geant4ExtrudedSolid2Fluka", Some(150.0), turned(15.0), None, "T021_geant4ExtrudedSolid2Fluka.inp";
    t021_extruded_solid_baked: "T021_geant4ExtrudedSolid2Fluka", Some(150.0), turned(15.0), None, "T021_geant4ExtrudedSolid2Fluka_baked.inp";
    t028_union: "T028_geant4Union2Fluka", Some(100.0), None, None, "T028_geant4Union2Fluka.inp", pyg4_booleans;
    t105_assembly: "T105_geant4Assembly2Fluka", None, None, None, "T105_geant4Assembly2Fluka.inp";
    t106_replica_x: "T106_geant4ReplicaX2Fluka", None, None, None, "T106_geant4ReplicaX2Fluka.inp";
    t107_replica_y: "T107_geant4ReplicaY2Fluka", None, None, None, "T107_geant4ReplicaY2Fluka.inp";
    t108_replica_z: "T108_geant4ReplicaZ2Fluka", None, None, None, "T108_geant4ReplicaZ2Fluka.inp";
    t109_replica_phi: "T109_geant4ReplicaPhi2Fluka", None, None, None, "T109_geant4ReplicaPhi2Fluka.inp";
    t110_replica_rho: "T110_geant4ReplicaRho2Fluka", None, None, None, "T110_geant4ReplicaRho2Fluka.inp";
    t200_extruded_intersection: "T200_extrudedIntersection", None, None, None, "T200_extrudedIntersection.inp";
    t201_extruded_subtraction: "T201_extrudedSubtraction", None, None, None, "T201_extrudedSubtraction.inp";
    t202_extruded_reflection: "T202_extrudedReflection", None, None, None, "T202_extrudedReflection.inp", unreflected;
    t202_extruded_reflection_baked: "T202_extrudedReflection", None, None, None, "T202_extrudedReflection_baked.inp";
}

// ------------------------------------------------------------------ scripts without GDML

/// T005: the reference GDML holds another geometry (an array of paras).
fn t005_model() -> Registry {
    model(
        200.0,
        "mm",
        r#"<para name="ps" x="50" y="75" z="100" alpha="0.4" theta="0.0" phi="0.0" lunit="mm" aunit="rad"/>"#,
        &volume("pl", "ps", "G4_Fe", ""),
        &physvol("pl", "pl", [PI / 4.0, 0.0, 0.0], [0.0, 25.0, 0.0], "mm"),
    )
}

#[test]
fn t005_para() {
    check("t005", &t005_model(), Some("T005_geant4Para2Fluka.inp"), TOL);
}

#[test]
fn t005_para_baked() {
    check("t005_baked", &t005_model(), Some("T005_geant4Para2Fluka_baked.inp"), TOL);
}

fn t026_model() -> Registry {
    model(
        100.0,
        "mm",
        r#"<arb8 name="ts" v1x="10" v1y="10" v2x="20" v2y="30" v3x="30" v3y="30" v4x="40" v4y="10" v5x="20" v5y="20" v6x="20" v6y="40" v7x="40" v7y="40" v8x="40" v8y="20" dz="30" lunit="mm"/>"#,
        &volume("tl", "ts", "G4_Fe", ""),
        &physvol("t_pv1", "tl", [PI / 4.0, 0.0, 0.0], [0.0, -20.0, 0.0], "mm"),
    )
}

#[test]
fn t026_generic_trap() {
    check("t026", &t026_model(), Some("T026_geant4GenericTrap2Fluka.inp"), TOL);
}

#[test]
fn t026_generic_trap_baked() {
    check("t026_baked", &t026_model(), Some("T026_geant4GenericTrap2Fluka_baked.inp"), TOL);
}

fn boolean_model(kind: &str, name: &str, lv: &str, pv: &str) -> Registry {
    let solids = format!(
        r#"<box name="bs" x="10" y="10" z="10" lunit="mm"/>
<{kind} name="{name}"><first ref="bs"/><second ref="bs"/><position name="{name}_pos" x="5" y="5" z="5" unit="mm"/><rotation name="{name}_rot" x="0.1" y="0.2" z="0.3" unit="rad"/></{kind}>"#
    );
    model(100.0, "mm", &solids, &volume(lv, name, "G4_Fe", ""), &physvol(pv, lv, [0.0; 3], [0.0; 3], "mm"))
}

#[test]
fn t029_subtraction() {
    let g = boolean_model("subtraction", "us", "ul", "s_pv1");
    check_against("t029", &g, Some("T029_geant4Subtraction2Fluka.inp"), Some(&pyg4_booleans(&g)), TOL);
}

#[test]
fn t030_intersection() {
    let g = boolean_model("intersection", "ns", "nl", "i_pv1");
    check_against("t030", &g, Some("T030_geant4Intersection2Fluka.inp"), Some(&pyg4_booleans(&g)), TOL);
}

/// The 15 box placements of T031 (rotation y, z in rad; position in cm),
/// drawn with Python's `random.seed(1234567890)` as the script does.
const T031_NODES: [[f64; 5]; 15] = [
    [1.9952261288001525, 2.7867255331413823, -15.734367737572809, 5.830432888413498, -7.582765001907052],
    [2.804452151917835, 5.0776313277117175, 1.906669736793571, -4.986063394857942, -15.229208081654402],
    [0.26375056413394027, 0.8704356426839113, 0.8565745306924235, 1.0162169986209888, 4.921709878790846],
    [0.11981174277537876, 2.32323679410968, -0.7053251229111587, 0.753419396184076, 8.57266193574776],
    [0.9543031337579967, 1.8625041414292298, -4.511786940716831, 15.025584837115092, 11.117207783008999],
    [0.2886734341046467, 2.1940106714530305, -2.7915931113005654, 3.883832584653253, 16.106097261369335],
    [1.9985314829039675, 2.6619163723005608, -13.768373766562055, 7.162300536300482, -7.0752438325914815],
    [0.5728433323371845, 5.152748008309632, 4.1754333873095835, -8.86091519015969, 15.186979806422002],
    [2.547287274958221, 0.13310633309356093, 10.643903424952185, 1.425197796828932, -15.890424331455716],
    [2.583854857477256, 4.787742697808992, 0.18288031794073958, -2.4223628303606515, -3.894271153784977],
    [2.582302810959104, 4.927830229502798, 0.675744357403464, -3.0878812183705864, -5.049767168611475],
    [0.36981750612657116, 0.6658705400042205, 3.5171765801270607, 2.7629344884174603, 11.53768525707958],
    [1.9911650622254844, 2.433994504987996, -8.442503598268132, 7.221387874850916, -4.966178709915504],
    [0.5225687172314819, 2.352955366479764, -1.184901732290781, 1.1926027905003094, 2.918790894188322],
    [0.2170859255103413, 1.5629872980620294, 0.010128955809303845, 1.297056300329468, 5.880877658078222],
];

#[test]
fn t031_multi_union() {
    let nodes: String = T031_NODES
        .iter()
        .enumerate()
        .map(|(i, n)| {
            format!(
                r#"<multiUnionNode name="node{i}"><solid ref="bs"/><position name="mu_pos{i}" x="{}" y="{}" z="{}" unit="cm"/><rotation name="mu_rot{i}" x="0" y="{}" z="{}" unit="rad"/></multiUnionNode>"#,
                n[2], n[3], n[4], n[0], n[1]
            )
        })
        .collect();
    let solids = format!(r#"<box name="bs" x="10" y="10" z="10" lunit="cm"/><multiUnion name="mu">{nodes}</multiUnion>"#);
    let g = model(100.0, "cm", &solids, &volume("ml", "mu", "G4_Au", ""), &physvol("m_pv1", "ml", [0.0; 3], [0.0; 3], "mm"));
    check_against("t031", &g, Some("T031_geant4MultiUnion2Fluka.inp"), Some(&pyg4_booleans(&g)), TOL);
}

/// T203: pyg4ometry's reference (unbaked, so without the reflections, see
/// [`unreflected`]) has overlapping regions, so only rsg4ometry's
/// conversion is checked.
#[test]
fn t203_extruded_reflection_rotation() {
    let Some(g) = script_gdml("T203_extrudedReflectionRotation", None, None, None) else { return };
    check("t203_extruded_reflection_rotation", &g, None, TOL);
}

#[test]
fn t101_physical_logical() {
    let q = PI / 4.0;
    let b1 = [
        physvol("b2_pv1", "b2l", [0.0, 0.0, q], [0.0, 15.0, 0.0], "mm"),
        physvol("b2_pv2", "b2l", [0.0; 3], [0.0, -15.0, 0.0], "mm"),
    ]
    .concat();
    let volumes = [volume("b2l", "b2s", "G4_Fe", ""), volume("b1l", "b1s", "G4_Li", &b1)].join("\n");
    let world = [
        physvol("b1_pv1", "b1l", [0.0; 3], [0.0, 0.0, -300.0], "mm"),
        physvol("b1_pv2", "b1l", [q, 0.0, 0.0], [0.0, 0.0, -100.0], "mm"),
        physvol("b1_pv3", "b1l", [0.0, q, 0.0], [0.0, 0.0, 100.0], "mm"),
        physvol("b1_pv4", "b1l", [0.0, 0.0, q], [0.0, 0.0, 300.0], "mm"),
    ]
    .concat();
    let g = model(
        1000.0,
        "mm",
        r#"<box name="b1s" x="50" y="75" z="100" lunit="mm"/><box name="b2s" x="5" y="10" z="15" lunit="mm"/>"#,
        &volumes,
        &world,
    );
    let f = check("t101", &g, None, TOL);
    // a region per placed volume, the world and the black hole
    assert_eq!(f.regions.len(), 1 + 4 + 8 + 1, "{:?}", f.regions.keys().collect::<Vec<_>>());
}

/// The "Many" scripts: `lv` placed 125 times on a 5 x 5 x 5 grid with
/// spacing 200 mm and random rotations (unseeded in pyg4ometry, so the
/// references hold another draw: they are only checked to read and to
/// have the same number of regions).
fn many(what: &str, solids: &str, volumes: &str, lv: &str, reference: &str, regions_per_placement: usize) {
    let mut x = 12345u64;
    let mut rnd = move || {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        (x as f64 / u64::MAX as f64) * 2.0 * PI
    };
    let mut d = String::new();
    for i in 0..5 {
        for j in 0..5 {
            for k in 0..5 {
                let rot = [rnd(), rnd(), rnd()];
                let pos = [200.0 * (i as f64 - 2.0), 200.0 * (j as f64 - 2.0), 200.0 * (k as f64 - 2.0)];
                d += &physvol(&format!("b_pv_{i}_{j}_{k}"), lv, rot, pos, "mm");
            }
        }
    }
    let g = model(1000.0, "mm", solids, volumes, &d);
    let f = check(what, &g, None, TOL);
    if let Some(p) = testdata_file(&format!("convert/{reference}")) {
        let r = fluka::read_file(&p).unwrap();
        assert_eq!(r.regions.len(), f.regions.len(), "{what}: regions");
        assert_eq!(f.regions.len(), 2 + 125 * regions_per_placement);
    }
}

#[test]
fn t300_many_box() {
    many("t300", r#"<box name="bs" x="40" y="40" z="40" lunit="mm"/>"#, &volume("bl", "bs", "G4_Au", ""), "bl", "T300_ManyBox.inp", 1);
}

#[test]
fn t301_many_tubs() {
    let solids = r#"<tube name="ts" rmin="0" rmax="51" z="51" startphi="0" deltaphi="2*pi" lunit="mm" aunit="rad"/>
<tube name="ts2" rmin="25" rmax="50" z="50" startphi="0" deltaphi="3*pi/2" lunit="mm" aunit="rad"/>"#;
    let volumes = [volume("bl2", "ts2", "G4_Au", ""), volume("bl", "ts", "G4_Au", &physvol("b2_pv", "bl2", [0.0; 3], [0.0; 3], "mm"))].join("\n");
    many("t301", solids, &volumes, "bl", "T301_ManyTubs.inp", 2);
}

#[test]
fn t304_many_cons() {
    let solids = r#"<cone name="cs" rmin1="0" rmax1="20" rmin2="0" rmax2="10" z="50" startphi="0" deltaphi="2*pi" lunit="mm" aunit="rad"/>"#;
    many("t304", solids, &volume("bl", "cs", "G4_Au", ""), "bl", "T304_ManyCons.inp", 1);
}

#[test]
fn t315_many_elliptical_tube() {
    let solids = r#"<eltube name="es" dx="20" dy="20" dz="50" lunit="mm"/>"#;
    many("t315", solids, &volume("etl", "es", "G4_Au", ""), "etl", "T315_ManyEllipticalTube.inp", 1);
}

#[test]
fn t320_many_tet() {
    let solids = r#"<tet name="ts" vertex1="v1" vertex2="v2" vertex3="v3" vertex4="v4" lunit="mm"/>"#;
    // the tet vertices are GDML positions; define them through the solid
    // section's preceding define block
    let g_solids = solids.to_string();
    let text_defines = r#"<position name="v1" x="20" y="20" z="0" unit="mm"/><position name="v2" x="-20" y="20" z="0" unit="mm"/><position name="v3" x="-20" y="-20" z="0" unit="mm"/><position name="v4" x="0" y="0" z="20" unit="mm"/>"#;
    let mut x = 777u64;
    let mut rnd = move || {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        (x as f64 / u64::MAX as f64) * 2.0 * PI
    };
    let mut d = String::new();
    for i in 0..5 {
        for j in 0..5 {
            for k in 0..5 {
                d += &physvol(&format!("b_pv_{i}_{j}_{k}"), "tl", [rnd(), rnd(), rnd()], [200.0 * (i as f64 - 2.0), 200.0 * (j as f64 - 2.0), 200.0 * (k as f64 - 2.0)], "mm");
            }
        }
    }
    let text = format!(
        r#"<?xml version="1.0"?>
<gdml><define>{text_defines}</define><materials/>
<solids><box name="ws" x="1000" y="1000" z="1000" lunit="mm"/>{g_solids}</solids>
<structure>{}<volume name="wl"><materialref ref="G4_Galactic"/><solidref ref="ws"/>{d}</volume></structure>
<setup name="Default" version="1.0"><world ref="wl"/></setup></gdml>"#,
        volume("tl", "ts", "G4_Au", "")
    );
    let g = gdml::read_str(&text, std::path::Path::new(".")).unwrap();
    let f = check("t320", &g, None, TOL);
    if let Some(p) = testdata_file("convert/T320_ManyTet.inp") {
        assert_eq!(fluka::read_file(&p).unwrap().regions.len(), f.regions.len());
    }
}

#[test]
fn t326_many_generic_trap() {
    let solids = r#"<arb8 name="gt" v1x="-30" v1y="-20" v2x="-20" v2y="20" v3x="20" v3y="20" v4x="30" v4y="-20" v5x="-30" v5y="-20" v6x="-20" v6y="20" v7x="20" v7y="20" v8x="30" v8y="-20" dz="20" lunit="mm"/>"#;
    many("t326", solids, &volume("gl", "gt", "G4_Au", ""), "gl", "T326_ManyGenericTrap.inp", 1);
}

#[test]
fn t326_many_generic_trap_wed() {
    let solids = r#"<arb8 name="gt" v1x="-30" v1y="-30" v2x="-30" v2y="30" v3x="30" v3y="30" v4x="30" v4y="-30" v5x="-30" v5y="-30" v6x="-30" v6y="-30" v7x="30" v7y="-30" v8x="30" v8y="-30" dz="20" lunit="mm"/>"#;
    many("t326_wed", solids, &volume("gl", "gt", "G4_Au", ""), "gl", "T326_ManyGenericTrap_Wed.inp", 1);
}

// ------------------------------------------------------------------ T400 extruder

fn t400_extruder() -> fluka::Extruder {
    let mut e = fluka::Extruder::new("Magnet", 500.0);
    e.add_region("outer", &[[-100.0, -100.0], [-100.0, 100.0], [100.0, 100.0], [100.0, -100.0]], "G4_Au").unwrap();
    e.set_boundary("outer");
    e.add_region("pole", &[[-50.0, -50.0], [-50.0, 50.0], [50.0, 50.0], [50.0, -50.0]], "G4_Fe").unwrap();
    e
}

#[test]
fn t400_extruder_geant4() {
    let e = t400_extruder();
    // convex pieces cover each region exactly
    let d = e.decompositions().unwrap();
    let area = |pieces: &Vec<Vec<[f64; 2]>>| pieces.iter().map(|p| polygon2d::signed_area(p)).sum::<f64>();
    assert!(d.values().flatten().all(|p| polygon2d::is_convex(p)));
    assert!((area(&d["outer"]) - (200.0 * 200.0 - 100.0 * 100.0)).abs() < 1e-6);
    assert!((area(&d["pole"]) - 100.0 * 100.0).abs() < 1e-6);
    // as Geant4 geometry, converted to FLUKA by rsg4ometry
    let mut g = Registry::new();
    std_world(&mut g);
    g.solids.get_mut("ws").unwrap().kind = solid::SolidKind::Box { x: 1000.0.into(), y: 1000.0.into(), z: 1000.0.into() };
    let lv = e.add_to_geant4(&mut g).unwrap();
    g.add_daughter("wl", PhysicalVolume::new("el_pv1", &lv, Placement::new())).unwrap();
    let f = check("t400", &g, None, TOL);
    // card helpers of the script
    let mut f = f;
    f.add_defaults("PRECISIO");
    f.add_beam_energy(10.0, "ELECTRON");
    f.add_beam_pos(0.0, 0.0, 0.0, 0.0, 0.0);
    f.add_usrbin(&fluka::UsrBin::new("bin1"));
    f.add_usrbin(&fluka::UsrBin::new("bin2"));
    f.add_low_mat_all_materials();
    f.add_randomiz(1.0, 54217137.0);
    f.add_start(100.0, None, None, None);
    let back = fluka::read_str(&fluka::write_string(&f).unwrap()).unwrap();
    assert_eq!(back.regions.len(), f.regions.len());
}

#[test]
fn t400_extruder_fluka() {
    // the extruder written directly as FLUKA regions of convex pieces
    let e = t400_extruder();
    let mut f = FlukaRegistry::new();
    let names = e.add_to_fluka(&mut f, &math::Affine::IDENTITY).unwrap();
    assert_eq!(names, ["Magnet_pole", "Magnet_outer"]);
    let pts = points(Vec3::new(-120.0, -120.0, -300.0), Vec3::new(120.0, 120.0, 300.0), 4000);
    let (labels, multiple) = fluka_labels(&f, &pts);
    assert_eq!(multiple, 0);
    for (p, l) in pts.iter().zip(&labels) {
        let expected = if p.z.abs() >= 250.0 || p.x.abs() >= 100.0 || p.y.abs() >= 100.0 {
            "none"
        } else if p.x.abs() < 50.0 && p.y.abs() < 50.0 {
            "G4_Fe"
        } else {
            "G4_Au"
        };
        assert_eq!(l, expected, "{p:?}");
    }
}

// ------------------------------------------------------------------ T401 run cards

#[test]
fn t401_fluka_run() {
    let (q_len, d_len, b_len) = (250.0, 5000.0, 2000.0);
    let mut s = b_len / 2.0;
    let mut d = physvol("bp1", "bm", [0.0; 3], [0.0, 0.0, s], "mm");
    s += b_len / 2.0 + q_len / 2.0;
    d += &physvol("qp1", "ql", [0.0; 3], [0.0, 0.0, s], "mm");
    s += q_len / 2.0 + b_len / 2.0;
    d += &physvol("bp2", "bm", [0.0; 3], [0.0, 0.0, s], "mm");
    s += d_len / 2.0 + b_len / 2.0;
    d += &physvol("dp1", "dm", [0.0; 3], [0.0, 0.0, s], "mm");
    s += d_len / 2.0 + b_len / 2.0;
    d += &physvol("bp3", "bm", [0.0; 3], [0.0, 0.0, s], "mm");
    let solids = r#"<box name="qs" x="750" y="750" z="250" lunit="mm"/><box name="ds" x="500" y="500" z="5000" lunit="mm"/>
<tube name="bs" rmin="20" rmax="25" z="2000" startphi="0" deltaphi="2*pi" lunit="mm" aunit="rad"/>"#;
    let volumes = [volume("ql", "qs", "G4_Galactic", ""), volume("dm", "ds", "G4_Galactic", ""), volume("bm", "bs", "G4_Fe", "")].join("\n");
    let mut g = model(5000.0, "mm", solids, &volumes, &d);
    // the world is 5 x 5 x 50 m
    g.solids.get_mut("ws").unwrap().kind = solid::SolidKind::Box { x: 5000.0.into(), y: 5000.0.into(), z: 50000.0.into() };
    let mut f = check("t401", &g, None, TOL);
    f.add_defaults("PRECISIO");
    f.add_beam_energy(1.0, "ELECTRON");
    f.add_beam_pos(0.0, 0.0, 0.0, 0.0, 0.0);
    f.add_usrbin(&fluka::UsrBin::new("bin1"));
    f.add_usrbin(&fluka::UsrBin::new("bin2"));
    // boundary crossings between the world and the quadrupole regions
    let region_of = |f: &FlukaRegistry, p: Vec3| {
        let inside = |b: &str| f.bodies[b].body.contains(p);
        f.regions.iter().find(|(_, r)| r.zones.iter().any(|z| z.contains(&inside))).map(|(n, _)| n.clone()).unwrap()
    };
    let world_region = region_of(&f, Vec3::new(2000.0, 2000.0, 0.0));
    let quad_region = region_of(&f, Vec3::new(300.0, 300.0, b_len + q_len / 2.0));
    assert_ne!(world_region, quad_region);
    f.add_usrbdx(&fluka::UsrBdx {
        name: "qp1_all_part".into(),
        binning: 1,
        scoring_direction: 0,
        scoring_type: 1,
        particle: "ALL-PART".into(),
        region1: world_region.clone(),
        region2: quad_region.clone(),
        area: 1.0,
        lun: -22.0,
        max_ke: Some(1.0),
        min_ke: Some(0.1),
        n_ke_bins: Some(100.0),
        max_solid_angle: Some(4.0 * 3.14159),
        min_solid_angle: Some(0.0),
        n_solid_angle_bins: Some(100.0),
    });
    f.add_low_mat_all_materials();
    f.add_usrdump(100.0, 23.0, -1.0);
    f.add_randomiz(1.0, 54217137.0);
    f.add_start(1000.0, None, None, None);
    let text = fluka::write_string(&f).unwrap();
    let back = fluka::read_str(&text).unwrap();
    let keys = |f: &FlukaRegistry| f.pre_cards.iter().chain(&f.cards).map(|c| c.keyword.clone()).collect::<Vec<_>>();
    for k in ["DEFAULTS", "BEAM", "BEAMPOS", "USRBIN", "USRBDX", "USERDUMP", "RANDOMIZ", "START"] {
        assert!(keys(&back).contains(&k.to_string()), "{k} missing:\n{text}");
    }
    let bdx = back.cards.iter().find(|c| c.keyword == "USRBDX").unwrap();
    assert_eq!(bdx.what_f64(1), Some(101.0));
    assert_eq!(bdx.what(4), Some(world_region.as_str()));
    assert_eq!(bdx.what(5), Some(quad_region.as_str()));
    assert_eq!(bdx.sdum.as_deref(), Some("qp1_all_part"));
    // a flair project for the input
    let dir = tmpdir("t401");
    let extent = analysis::lv_extent(&g, "wl", true).unwrap();
    fluka::Flair::new("T401_flukaRun.inp", extent).write(dir.join("T401_flukaRun.flair")).unwrap();
    let flair = std::fs::read_to_string(dir.join("T401_flukaRun.flair")).unwrap();
    assert!(flair.contains("Input: T401_flukaRun.inp"));
}

// ------------------------------------------------------------------ pyg4ometry T001 card format

#[test]
fn run_cards_match_pyg4ometry_reference() {
    // the run cards of T001_geant4Box2Fluka.inp, made with the same calls
    let Some(p) = testdata_file("convert/T001_geant4Box2Fluka.inp") else { return };
    let r = fluka::read_file(&p).unwrap();
    let mut f = FlukaRegistry::new();
    f.add_defaults("PRECISIO");
    f.add_beam_energy(10.0, "ELECTRON");
    f.add_beam_pos(0.0, 0.0, 0.0, 0.0, 0.0);
    f.add_usrbin(&fluka::UsrBin::new("bin1"));
    f.add_usrbin(&fluka::UsrBin::new("bin2"));
    f.add_randomiz(1.0, 54217137.0);
    f.add_start(100.0, None, None, None);
    let values = |c: &fluka::Card| (c.keyword.clone(), (1..=6).map(|i| c.what_f64(i).or_else(|| c.what(i).map(|_| f64::NAN))).collect::<Vec<_>>(), c.sdum.clone());
    let same = |a: &(String, Vec<Option<f64>>, Option<String>), b: &(String, Vec<Option<f64>>, Option<String>)| {
        a.0 == b.0 && a.2.as_deref().unwrap_or("") == b.2.as_deref().unwrap_or("") && a.1.iter().zip(&b.1).all(|(x, y)| match (x, y) {
            (Some(x), Some(y)) => x == y || (x.is_nan() && y.is_nan()),
            (None, None) => true,
            _ => false,
        })
    };
    let ours: Vec<_> = f.pre_cards.iter().chain(&f.cards).map(values).collect();
    let theirs: Vec<_> = r.pre_cards.iter().chain(&r.cards).filter(|c| c.keyword != "LOW-MAT").map(values).collect();
    assert_eq!(ours.len(), theirs.len(), "{ours:?}\n{theirs:?}");
    for (a, b) in ours.iter().zip(&theirs) {
        assert!(same(a, b), "{a:?} vs {b:?}");
    }
    // LOW-MAT identifiers of the reference's isotopes
    for (z, a) in [(1, 1), (1, 2), (3, 6), (3, 7)] {
        assert_eq!(fluka::find_low_energy_neutron_data(z, a, 296), Some((z, a, 296)));
    }
}

// ------------------------------------------------------------------ analysis/T001_simple_dump

#[test]
fn analysis_t001_simple_dump() {
    let volumes = [volume("tl", "dt", "G4_C", ""), volume("bl", "db", "G4_Fe", &physvol("tl1", "tl", [0.0; 3], [0.0, 0.0, 100.0], "mm"))].join("\n");
    let g = model(
        1000.0,
        "mm",
        r#"<box name="db" x="700" y="700" z="700" lunit="mm"/><tube name="dt" rmin="0" rmax="100" z="500" startphi="0" deltaphi="2*pi" lunit="mm" aunit="rad"/>"#,
        &volumes,
        &physvol("bl1", "bl", [0.0; 3], [0.0; 3], "mm"),
    );
    let mut f = check("simple_dump", &g, None, TOL);
    f.add_defaults("PRECISIO");
    f.add_beam_energy(100.0, "ELECTRON");
    f.add_beam_pos(0.0, 0.0, 0.0, 0.0, 0.0);
    let mut b = fluka::UsrBin::new("bin1");
    b.max = [100.0; 3];
    b.min = [-100.0; 3];
    b.nbins = [100.0; 3];
    f.add_usrbin(&b);
    f.add_low_mat_all_materials();
    f.add_randomiz(1.0, 54217137.0);
    f.add_start(1000.0, None, None, None);
    let dir = tmpdir("simple_dump");
    fluka::write_file(&f, dir.join("T001_simple_dump.inp")).unwrap();
    gdml::write_file(&g, dir.join("T001_simple_dump.gdml")).unwrap();
    fluka::Flair::new("T001_simple_dump.inp", analysis::lv_extent(&g, "wl", true).unwrap()).write(dir.join("T001_simple_dump.flair")).unwrap();
    let back = fluka::read_file(dir.join("T001_simple_dump.inp")).unwrap();
    let usrbin: Vec<_> = back.cards.iter().filter(|c| c.keyword == "USRBIN").collect();
    assert_eq!(usrbin.len(), 2);
    assert_eq!(usrbin[0].what_f64(4), Some(100.0));
    assert_eq!(usrbin[1].what_f64(6), Some(100.0));
}
