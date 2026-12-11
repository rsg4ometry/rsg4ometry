//! Ports of pyg4ometry's logical-volume editing tests T600–T609
//! (tessellation, reflection, culling, solid replacement and clipping).
//!
//! pyg4ometry's references for the clipping tests (T606–T609) are
//! geometrically wrong (clipped daughters protrude from the clipping box,
//! see `rsg4ometry::edit`), so the clipping results are checked for their
//! geometric properties instead.

mod common;
use common::*;
use rsg4ometry::analysis::{self, OverlapOptions};
use rsg4ometry::edit::{self, Containment};
use rsg4ometry::*;
use std::f64::consts::PI;

/// `T600_LVTessellated`: a cut tube made tessellated in place.
#[test]
fn t600_lv_tessellated() {
    let mut r = Registry::new();
    for (n, v) in [
        ("wx", "150"),
        ("wy", "150"),
        ("wz", "150"),
        ("trmin", "2.5"),
        ("trmax", "10.0"),
        ("tz", "110"),
        ("startphi", "0"),
        ("deltaphi", "1.5*pi"),
        ("ctlowx", "-1"),
        ("ctlowy", "-1"),
        ("ctlowz", "-1"),
        ("cthighx", "1"),
        ("cthighy", "1"),
        ("cthighz", "1"),
    ] {
        r.add_constant(n, v).unwrap();
    }
    r.ensure_nist_material("G4_Galactic");
    r.ensure_nist_material("G4_W");
    r.add_solid(Solid::box_("ws", "wx", "wy", "wz")).unwrap();
    let k = SolidKind::CutTubs {
        rmin: "trmin".into(),
        rmax: "trmax".into(),
        z: "tz".into(),
        startphi: "startphi".into(),
        deltaphi: "deltaphi".into(),
        low_x: "ctlowx".into(),
        low_y: "ctlowy".into(),
        low_z: "ctlowz".into(),
        high_x: "cthighx".into(),
        high_y: "cthighy".into(),
        high_z: "cthighz".into(),
    };
    r.add_solid(Solid::new("ts", k)).unwrap();
    r.add_logical_volume(LogicalVolume::new("wl", "ws", "G4_Galactic")).unwrap();
    r.add_logical_volume(LogicalVolume::new("ctl", "ts", "G4_W")).unwrap();
    let v_before = analysis::solid_volume(&r, "ts", Default::default()).unwrap();
    let t = r.make_solid_tessellated("ctl").unwrap();
    assert_eq!(t, "ts_asTesselated");
    assert_eq!(r.logical_volumes["ctl"].solid, t);
    assert!(matches!(r.solids[&t].kind, SolidKind::Tessellated { .. }));
    r.pv([3.14 / 2.0, 0.0, 0.0], [0.0; 3], "ctl", "ct_pv1", "wl");
    r.set_world("wl");
    let back = check_gdml(&r, "T600_LVTessellated.gdml", None);
    let v_after = analysis::solid_volume(&back, &t, Default::default()).unwrap();
    assert!((v_after / v_before - 1.0).abs() < 1e-9, "{v_before} {v_after}");
    check_mesh(&back, &t);
    let o = analysis::check_overlaps(&back, "wl", true, &OverlapOptions::default()).unwrap();
    assert!(o.is_empty(), "{o:#?}");
}

/// `T601_reflect`
#[test]
fn t601_reflect() {
    let mut r = Registry::new();
    for (n, v) in [("wx", "100"), ("wy", "100"), ("wz", "100"), ("bx", "10")] {
        r.add_constant(n, v).unwrap();
    }
    r.add_position("b1pos", "-bx", 0, 0, "mm").unwrap();
    r.add_position("b2pos", 0, 0, 0, "mm").unwrap();
    r.add_position("b3pos", "bx", 0, 0, "mm").unwrap();
    r.ensure_nist_material("G4_Galactic");
    r.ensure_nist_material("G4_Fe");
    r.add_solid(Solid::box_("ws", "wx", "wy", "wz")).unwrap();
    r.add_solid(Solid::box_("bs1", "1.1*bx", "0.9*bx", "0.9*bx")).unwrap();
    r.add_logical_volume(LogicalVolume::new("wl", "ws", "G4_Galactic")).unwrap();
    r.add_logical_volume(LogicalVolume::new("bl1", "bs1", "G4_Fe")).unwrap();
    for (n, x, copy) in [("b_pv1", "-bx", 0), ("b_pv2", "bx", 1)] {
        let p = Placement { position: Some(VecRef::Inline { name: Some(format!("{n}_pos")), v: Vector::new(x, 0, 0, "mm") }), ..Default::default() };
        r.add_daughter("wl", PhysicalVolume::new(n, "bl1", p).with_copy_number(copy)).unwrap();
    }
    r.set_world("wl");
    // the two boxes (11 mm long, 20 mm apart) do not overlap
    let o = analysis::check_overlaps(&r, "wl", true, &OverlapOptions::default()).unwrap();
    assert!(o.is_empty(), "{o:#?}");
    assert!(r.solids["bs1"].describe(&r).starts_with("Box : name=bs1"));
    check_gdml(&r, "T601_reflect.gdml", Some("T601_reflect.gdml"));
    let (lo, hi) = analysis::lv_extent(&r, "wl", false).unwrap().unwrap();
    assert!((lo.x + 15.5).abs() < 1e-9 && (hi.x - 15.5).abs() < 1e-9);
}

/// The 4 x 4 grid of 200 mm tungsten boxes in a 1 m box used by T602–T609
/// (`ddpv_<i><j>` in `dlv`, placed in a 3 m world); daughters rotated by
/// `rot`.
fn grid(rot: [f64; 3]) -> Registry {
    let mut r = Registry::new();
    r.ensure_nist_material("G4_Galactic");
    r.ensure_nist_material("G4_W");
    r.add_solid(Solid::box_("ws", 3, 3, 3).with_units("m", "rad")).unwrap();
    r.add_solid(Solid::box_("ds", 1, 1, 1).with_units("m", "rad")).unwrap();
    r.add_solid(Solid::box_("dds", 0.2, 0.2, 0.2).with_units("m", "rad")).unwrap();
    r.add_logical_volume(LogicalVolume::new("wl", "ws", "G4_Galactic")).unwrap();
    r.add_logical_volume(LogicalVolume::new("dlv", "ds", "G4_Galactic")).unwrap();
    r.add_logical_volume(LogicalVolume::new("ddlv", "dds", "G4_W")).unwrap();
    let dx = 1000.0 / 4.0;
    let x0 = -500.0 + 0.5 * dx;
    for xi in 0..4 {
        for yi in 0..4 {
            r.pv(rot, [x0 + xi as f64 * dx, x0 + yi as f64 * dx, 0.0], "ddlv", &format!("ddpv_{xi}{yi}"), "dlv");
        }
    }
    r.pv([0.0; 3], [0.0; 3], "dlv", "dlv_pv", "wl");
    r.set_world("wl");
    r
}

/// `T602_lv_cull_daughters`: a 500 mm box keeps the middle 4 of 16
/// (the others are culled only if entirely outside: the 12 around them
/// cross the box, so pyg4ometry's own expectation of 4 holds only for
/// the strictly inside ones).
#[test]
fn t602_lv_cull_daughters() {
    let mut r = grid([0.0; 3]);
    r.add_solid(Solid::box_("clipper", 500, 500, 500)).unwrap();
    let c = r.classify_daughters("dlv", "clipper", &Affine::IDENTITY).unwrap();
    // boxes centred at ±125 (inside: ±225 < 250) and ±375 (outside:
    // 275 > 250)
    assert_eq!(c.iter().filter(|x| **x == Some(Containment::Inside)).count(), 4);
    assert_eq!(c.iter().filter(|x| **x == Some(Containment::Outside)).count(), 12);
    let removed = r.cull_daughters_outside_solid("dlv", "clipper", Vec3::default(), Vec3::default()).unwrap();
    assert_eq!(removed, 12);
    assert_eq!(r.logical_volumes["dlv"].daughters.len(), 4);
    check_gdml(&r, "T602_lv_cull_daughters.gdml", None);
}

/// `T603_lv_change_solid_and_trim`: an 800 mm box: all 16 kept, the
/// outer 12 trimmed by intersection.
#[test]
fn t603_lv_change_solid_and_trim() {
    let mut r = grid([0.0; 3]);
    r.add_solid(Solid::box_("clipper", 800, 800, 800)).unwrap();
    r.change_solid_and_trim_geometry("dlv", "clipper", Vec3::default(), Vec3::default()).unwrap();
    let dlv = &r.logical_volumes["dlv"];
    assert_eq!(dlv.solid, "clipper");
    assert_eq!(dlv.daughters.len(), 16);
    let trimmed: Vec<_> = dlv.daughters.iter().filter(|d| d.volume != "ddlv").collect();
    assert_eq!(trimmed.len(), 12);
    assert_trimmed_inside(&r, "dlv", 400.0);
    check_gdml(&r, "T603_lv_change_solid_and_trim.gdml", None);
    // nothing protrudes from the new solid any more
    let o = analysis::check_overlaps(&r, "dlv", false, &OverlapOptions { coplanar: false, ..Default::default() }).unwrap();
    assert!(o.is_empty(), "{o:#?}");
}

/// `T604_lv_change_solid_and_trim_rot`: the same with a rotated new
/// solid; daughters are re-expressed in its frame.
#[test]
fn t604_lv_change_solid_and_trim_rot() {
    let mut r = grid([0.0; 3]);
    r.add_solid(Solid::box_("clipper", 800, 800, 800)).unwrap();
    let rot = Vec3::new(0.0, 0.0, PI / 8.0);
    let before = world_meshes(&r);
    r.change_solid_and_trim_geometry("dlv", "clipper", rot, Vec3::default()).unwrap();
    assert_trimmed_inside(&r, "dlv", 400.0);
    let o = analysis::check_overlaps(&r, "dlv", false, &OverlapOptions { coplanar: false, ..Default::default() }).unwrap();
    assert!(o.is_empty(), "{o:#?}");
    // the daughters that were entirely inside did not move in the world:
    // re-placing dlv with the same rotation restores the old positions
    let p = Placement::new().with_rotation(rot.x, rot.y, rot.z, "rad");
    r.logical_volume_mut("wl").unwrap().daughters[0] = PhysicalVolume::new("dlv_pv", "dlv", p);
    let after = world_meshes(&r);
    for (n, bb) in &after {
        if let Some((_, b0)) = before.iter().find(|(m, _)| m == n)
            && r.logical_volumes["dlv"].daughters.iter().any(|d| n.ends_with(&d.name) && d.volume == "ddlv")
        {
            assert!((bb.0 - b0.0).length() < 1e-6 && (bb.1 - b0.1).length() < 1e-6, "{n}: {bb:?} vs {b0:?}");
        }
    }
}

/// `T605_LvChangeSolid`: `replaceSolid` with a rotated box.
#[test]
fn t605_lv_change_solid() {
    let mut r = grid([0.0; 3]);
    r.add_solid(Solid::box_("clipper", 800, 800, 800)).unwrap();
    let rotation = Vec3::new(0.0, PI / 4.0, PI / 4.0);
    // (the Python test also computes the inverse rotation, unused)
    r.replace_solid("dlv", "clipper", rotation, Vec3::default()).unwrap();
    assert_eq!(r.logical_volumes["dlv"].solid, "clipper");
    assert_eq!(r.logical_volumes["dlv"].daughters.len(), 16);
    let back = check_gdml(&r, "T605_LvChangeSolid.gdml", None);
    if let Some(f) = testdata_file("gdml/T605_LvChangeSolid.gdml") {
        let reference = gdml::read_file(f).unwrap();
        let d = compare::registries_numerically(&reference, &back, 1e-6);
        // only the names of the (inline) placement defines may differ
        assert!(d.is_empty(), "{d:#?}");
    }
}

/// Bounding boxes of everything placed in the world, by path.
fn world_meshes(r: &Registry) -> Vec<(String, (Vec3, Vec3))> {
    let m = mesh::Mesher::new(r);
    analysis::flatten(r, "wl", None).unwrap().iter().skip(2).map(|p| (p.path.clone(), p.mesh(&m).unwrap().bounding_box().unwrap())).collect()
}

/// Every daughter of `lv` lies within the cube of half size `h` (in
/// `lv`'s frame, up to mesh tolerance).
fn assert_trimmed_inside(r: &Registry, lv: &str, h: f64) {
    let m = mesh::Mesher::new(r);
    for pv in r.daughters(lv).unwrap() {
        let c = r.daughter_mesh(&m, pv).unwrap().unwrap();
        let (lo, hi) = c.bounding_box().unwrap();
        for v in [lo, hi] {
            assert!(v.x.abs() <= h + 1e-6 && v.y.abs() <= h + 1e-6 && v.z.abs() <= h + 1e-6, "{}: {lo:?} {hi:?}", pv.name);
        }
    }
}

/// Grid with daughters rotated by (0.1, 0.2, 0.3), each holding a 150 mm
/// box `dddpv` (T608), optionally via an assembly `ddlv` (T609).
fn recursive_grid(assembly: bool) -> Registry {
    let mut r = Registry::new();
    r.ensure_nist_material("G4_Galactic");
    r.ensure_nist_material("G4_W");
    r.add_solid(Solid::box_("ws", 3000, 3000, 3000)).unwrap();
    r.add_solid(Solid::box_("ds", 1000, 1000, 1000)).unwrap();
    r.add_solid(Solid::box_("dds", 200, 200, 200)).unwrap();
    r.add_solid(Solid::box_("ddds", 150, 150, 150)).unwrap();
    r.add_logical_volume(LogicalVolume::new("wl", "ws", "G4_Galactic")).unwrap();
    r.add_logical_volume(LogicalVolume::new("dlv", "ds", "G4_Galactic")).unwrap();
    if assembly {
        r.add_assembly(AssemblyVolume::new("ddlv")).unwrap();
    } else {
        r.add_logical_volume(LogicalVolume::new("ddlv", "dds", "G4_W")).unwrap();
    }
    r.add_logical_volume(LogicalVolume::new("dddlv", "ddds", "G4_W")).unwrap();
    r.pv([0.0; 3], [0.0; 3], "dddlv", "dddpv", "ddlv");
    let dx = 250.0;
    let x0 = -500.0 + 0.5 * dx;
    for xi in 0..4 {
        for yi in 0..4 {
            r.pv([0.1, 0.2, 0.3], [x0 + xi as f64 * dx, x0 + yi as f64 * dx, 0.0], "ddlv", &format!("ddpv_{xi}{yi}"), "dlv");
        }
    }
    r.pv([0.0; 3], [0.0; 3], "dlv", "dlv_pv", "wl");
    r.set_world("wl");
    r
}

/// Volume of `mesh ∩ box(h)` summed over the leaves (volumes without
/// daughters) placed below `root`.
fn clipped_volume(r: &Registry, root: &str, h: f64) -> f64 {
    let mut tmp = r.clone();
    tmp.add_solid(Solid::box_("tmp_cube", 2.0 * h, 2.0 * h, 2.0 * h)).unwrap();
    let m = mesh::Mesher::new(&tmp);
    let cube = m.solid("tmp_cube").unwrap();
    analysis::flatten(&tmp, root, None)
        .unwrap()
        .iter()
        .skip(1)
        .filter(|p| tmp.logical_volumes[&p.logical].daughters.is_empty())
        .map(|p| p.mesh(&m).unwrap().intersect(&cube).volume())
        .sum()
}

fn check_clipped(r: &Registry, before: &Registry, h_inner: f64) {
    // everything placed below dlv lies within the clipping box (the
    // largest region: half size 400 mm)
    let m = mesh::Mesher::new(r);
    for p in analysis::flatten(r, "dlv", None).unwrap().iter().skip(1) {
        let (lo, hi) = p.mesh(&m).unwrap().bounding_box().unwrap();
        for v in [lo, hi] {
            assert!(v.x.abs() <= 400.0 + 1e-6 && v.y.abs() <= 400.0 + 1e-6, "{}: {lo:?} {hi:?}", p.path);
        }
    }
    // and nothing that was inside the innermost region was lost
    let (a, b) = (clipped_volume(before, "dlv", h_inner), clipped_volume(r, "dlv", h_inner));
    assert!((a - b).abs() < 1e-6 * a, "{a} {b}");
}

/// `T606_LvClipSolid`: clip the rotated grid to nested boxes 800/750/700.
#[test]
fn t606_lv_clip_solid() {
    let mut r = grid([0.1, 0.2, 0.3]);
    let before = r.clone();
    let depth = r.lv_depth("dlv").unwrap();
    assert_eq!(depth, 2);
    let boxes = edit::nested_boxes(&mut r, "clipper", [800.0; 3], "mm", [50.0; 3], depth).unwrap();
    assert_eq!(boxes, ["clipper_0", "clipper_1", "clipper_2"]);
    r.clip_geometry("dlv", &boxes, Vec3::default(), Vec3::default()).unwrap();
    let dlv = &r.logical_volumes["dlv"];
    // rotated boxes at ±375 reach 375 + ~130: all 16 cross 800 (±400)?
    // no: the inner four lie inside, the other twelve are clipped
    assert_eq!(dlv.daughters.len(), 16);
    assert_eq!(dlv.daughters.iter().filter(|d| d.volume == "ddlv").count(), 4);
    for d in dlv.daughters.iter().filter(|d| d.volume != "ddlv") {
        assert_eq!(d.volume, format!("{}_n_1", d.name));
        let SolidKind::Boolean { op: BoolOp::Intersection, first, second, .. } = &r.solids[&r.logical_volumes[&d.volume].solid].kind else { panic!() };
        assert_eq!((first.as_str(), second.as_str()), ("dds", "clipper_1"));
    }
    check_clipped(&r, &before, 375.0);
    let back = check_gdml(&r, "T606_LvClipSolid.gdml", None);
    assert_eq!(back.logical_volumes.len(), r.logical_volumes.len());
}

/// `T607_LvChangeAndClipSolid`: replace the solid by a rotated, shifted
/// box, then clip to it.
#[test]
fn t607_lv_change_and_clip_solid() {
    let mut r = grid([0.1, 0.2, 0.3]);
    let depth = r.lv_depth("dlv").unwrap();
    let boxes = edit::nested_boxes(&mut r, "clipper", [800.0; 3], "mm", [50.0; 3], depth).unwrap();
    let rotation = Vec3::new(0.0, PI / 4.0, PI / 4.0);
    let position = Vec3::new(400.0, 400.0, 0.0);
    r.replace_solid("dlv", &boxes[0], rotation, position).unwrap();
    let before = r.clone();
    r.clip_geometry("dlv", &boxes, Vec3::default(), Vec3::default()).unwrap();
    assert_eq!(r.logical_volumes["dlv"].solid, "clipper_0");
    check_clipped(&r, &before, 350.0);
    // nothing protrudes from the (new) mother
    let o = analysis::check_overlaps(&r, "dlv", false, &OverlapOptions { coplanar: false, ..Default::default() }).unwrap();
    assert!(o.iter().all(|x| !matches!(x.kind, analysis::OverlapKind::Protrusion { .. })), "{o:#?}");
    check_gdml(&r, "T607_LvChangeAndClipSolid.gdml", None);
}

/// `T608_LvClipSolidRecursive` / `T609_..Assembly`: clipping recurses
/// into the daughters' daughters (an assembly level in T609).
#[test]
fn t608_609_lv_clip_solid_recursive() {
    for assembly in [false, true] {
        let mut r = recursive_grid(assembly);
        let before = r.clone();
        let depth = r.lv_depth("dlv").unwrap();
        assert_eq!(depth, 3);
        let boxes = edit::nested_boxes(&mut r, "clipper", [800.0; 3], "mm", [50.0; 3], depth).unwrap();
        r.clip_geometry("dlv", &boxes, Vec3::default(), Vec3::default()).unwrap();
        check_clipped(&r, &before, 350.0);
        let dlv = &r.logical_volumes["dlv"];
        assert_eq!(dlv.daughters.len(), 16);
        // clipped copies hold renamed, clipped copies of dddpv
        let copies: Vec<_> = dlv.daughters.iter().filter(|d| d.volume != "ddlv").collect();
        assert!(!copies.is_empty());
        for d in &copies {
            let inner = r.daughters(&d.volume).unwrap();
            assert!(inner.len() <= 1);
            for i in inner {
                assert!(i.name.starts_with(&format!("{}_", d.volume)), "{}", i.name);
            }
        }
        if assembly {
            assert!(copies.iter().all(|d| r.assemblies.contains_key(&d.volume)));
        }
        let name = if assembly { "T609_LvClipSolidRecursiveAssembly.gdml" } else { "T608_LvClipSolidRecursive.gdml" };
        check_gdml(&r, name, None);
    }
}
