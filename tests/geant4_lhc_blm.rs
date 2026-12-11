//! Port of pyg4ometry's `tests/geant4/test_lhc_blm_model.py`: the LHC
//! beam loss monitor ionisation chamber (61 electrodes, spacers and
//! support rods in nitrogen inside a steel tank), with colour auxiliary
//! information. The fixture builds the model, checks the world for
//! overlaps and writes GDML.

mod common;
use common::*;
use rsg4ometry::analysis::{self, OverlapOptions};
use rsg4ometry::volume::Auxiliary;
use rsg4ometry::*;
use std::f64::consts::PI;

fn colour(name: &str) -> (f64, f64, f64, f64) {
    match name {
        "none" => (0.0, 0.0, 0.0, 0.0),
        "steel" => (224.0, 223.0, 219.0, 1.0),
        "steel-lowalpha" => (224.0, 223.0, 219.0, 0.2),
        "aluminium" => (100.0, 140.0, 152.0, 1.0),
        "iron" => (104.0, 126.0, 139.0, 1.0),
        "aluminium_oxide" => (217.0, 185.0, 155.0, 1.0),
        "nitrogen" => (102.0, 153.0, 83.0, 0.005),
        _ => (128.0, 128.0, 128.0, 1.0),
    }
}

fn assign_colour(r: &mut Registry, lv: &str, c: &str) {
    let (red, g, b, a) = colour(c);
    let v = format!("1 {} {} {} {}", red / 255.0, g / 255.0, b / 255.0, a);
    r.logical_volume_mut(lv).unwrap().auxiliary.push(Auxiliary::new("bds_vrgba", &v));
}

/// Tube `name` (full length `z`) with the model's mesh resolution.
fn tube(r: &mut Registry, name: &str, rmin: impl Into<Expr>, rmax: impl Into<Expr>, z: impl Into<Expr>, n_slice: usize) {
    r.add_solid(Solid::tubs(name, rmin, rmax, z, "zero", "twopi").with_mesh_resolution(n_slice, 16)).unwrap();
}

fn place(r: &mut Registry, rot: [f64; 3], pos: [f64; 3], lv: &str, name: &str, mother: &str) {
    r.pv(rot, pos, lv, name, mother);
}

fn lhc_blm(n_slice: usize) -> Registry {
    let mut r = Registry::new();
    r.add_constant("zero", "0").unwrap();
    r.add_constant("twopi", "2*pi").unwrap();
    r.add_constant("safety", "1e-08").unwrap();

    let (world_x, world_y, world_z) = (90.0, 90.0, 490.0);
    let blm_len = 489.0;
    let blm_rad = 88.9 / 2.0;
    let safety = 1.0e-3;
    let (endcap_s_rad, endcap_s_len) = (blm_rad, 6.0);
    let (endcap_e_rad, endcap_e_len) = (blm_rad, 8.0);
    let tank_len = blm_len - endcap_s_len - endcap_e_len;
    let tank_r_out = blm_rad;
    let tank_r_in = tank_r_out - 2.0;
    let (spacer_notch_w, spacer_notch_h) = (10.0, 2.0);
    let (spacer_r_out, spacer_r_in) = (7.0 / 2.0, 4.0 / 2.0);
    let (spacer_a_l, spacer_a_notch_l) = (12.0, 5.0);
    let rod_r = spacer_r_in;
    let rod_l = spacer_a_l;
    let electrode_l = 0.5;
    let ele_rad = 75.0 / 2.0;
    let ele_cut_rad = 8.5;
    let ele_cut_pos = 63.0 / 2.0;
    let ins_l = 12.0;
    let ins_rad = 84.0 / 2.0;
    let ins_hole_rad = 19.0 / 2.0;
    let ins_cut_rad = 20.0;
    let ins_cut_pos = 56.0;
    let ins_cut_angles: Vec<f64> = [30.0f64, 150.0, 210.0, 330.0].iter().map(|a| a.to_radians()).collect();
    let active_gas_r = 38.25;
    let active_gas_l = 31.0 * electrode_l + 31.0 * spacer_a_l;
    let active_gas_zpos = -tank_len / 2.0 + active_gas_l / 2.0 + 55.0 + electrode_l;

    // materials
    r.add_element(Element::simple("nitrogen", "N", 7, 14.0)).unwrap();
    r.add_element(Element::simple("aluminium", "Al", 13, 27.0)).unwrap();
    r.add_element(Element::simple("oxygen", "O", 8, 16.0)).unwrap();
    r.add_material(Material::n_atoms("BLM_Nitrogen", 0.0012506, &[("nitrogen", 2.0)])).unwrap();
    r.add_material(Material::n_atoms("BLM_Nitrogen_Active", 0.0012506, &[("nitrogen", 2.0)])).unwrap();
    r.add_material(Material::n_atoms("Al203", 3.98, &[("aluminium", 2.0), ("oxygen", 3.0)])).unwrap();
    for m in ["G4_Galactic", "G4_STAINLESS-STEEL", "G4_Al"] {
        r.ensure_nist_material(m);
    }

    // world
    r.add_constant("wx", &world_x.to_string()).unwrap();
    r.add_constant("wy", &world_y.to_string()).unwrap();
    r.add_constant("wz", &(world_z + 2.0).to_string()).unwrap();
    r.add_solid(Solid::box_("world_solid", "wx", "wy", "wz")).unwrap();
    r.add_logical_volume(LogicalVolume::new("world_lv", "world_solid", "G4_Galactic")).unwrap();

    // gas
    r.add_constant("gas_len", &(blm_len + safety + 2.0).to_string()).unwrap();
    r.add_constant("gas_r", &(blm_rad + safety).to_string()).unwrap();
    tube(&mut r, "gas_volume", "zero", "gas_r", "gas_len", n_slice);
    r.add_logical_volume(LogicalVolume::new("gas_lv", "gas_volume", "BLM_Nitrogen")).unwrap();
    assign_colour(&mut r, "gas_lv", "nitrogen");
    place(&mut r, [0.0; 3], [0.0; 3], "gas_lv", "gas_pv1", "world_lv");

    let active_gas_len = active_gas_l + safety;
    r.add_constant("active_gas_len", &active_gas_len.to_string()).unwrap();
    r.add_constant("active_gas_r", &(active_gas_r + safety).to_string()).unwrap();
    tube(&mut r, "active_gas_volume", "zero", "active_gas_r", "active_gas_len", n_slice);
    r.add_logical_volume(LogicalVolume::new("active_gas_lv", "active_gas_volume", "BLM_Nitrogen_Active")).unwrap();
    assign_colour(&mut r, "active_gas_lv", "nitrogen");
    place(&mut r, [0.0; 3], [0.0, 0.0, active_gas_zpos], "active_gas_lv", "active_gas_pv1", "gas_lv");

    // tank and end caps
    r.add_constant("tank_len", &(tank_len + safety).to_string()).unwrap();
    r.add_constant("tank_r_in", &(tank_r_in + safety).to_string()).unwrap();
    r.add_constant("tank_r_out", &(tank_r_out - safety).to_string()).unwrap();
    tube(&mut r, "tank", "tank_r_in", "tank_r_out", "tank_len", n_slice);
    r.add_logical_volume(LogicalVolume::new("tank_lv", "tank", "G4_STAINLESS-STEEL")).unwrap();
    assign_colour(&mut r, "tank_lv", "steel-lowalpha");
    place(&mut r, [0.0; 3], [0.0; 3], "tank_lv", "tank_pv1", "gas_lv");

    for (tag, len, rad, z) in [
        ("s", endcap_s_len, endcap_s_rad, -tank_len / 2.0 - endcap_s_len / 2.0),
        ("e", endcap_e_len, endcap_e_rad, tank_len / 2.0 + endcap_e_len / 2.0),
    ] {
        r.add_constant(&format!("encap_{tag}_len"), &(len - safety).to_string()).unwrap();
        r.add_constant(&format!("encap_{tag}_radius"), &(rad - safety).to_string()).unwrap();
        tube(&mut r, &format!("endcap_{tag}"), "zero", format!("encap_{tag}_radius").as_str(), format!("encap_{tag}_len").as_str(), n_slice);
        let lv = format!("endcap_{tag}_lv");
        r.add_logical_volume(LogicalVolume::new(&lv, &format!("endcap_{tag}"), "G4_STAINLESS-STEEL")).unwrap();
        assign_colour(&mut r, &lv, "steel");
        place(&mut r, [0.0; 3], [0.0, 0.0, z], &lv, &format!("endcap_{tag}_pv1"), "gas_lv");
    }

    // insulators
    r.add_constant("insulator_len", &(ins_l - safety).to_string()).unwrap();
    r.add_constant("insulator_radius", &(ins_rad - safety).to_string()).unwrap();
    r.add_constant("insulator_cut_r", &(ins_cut_rad - safety).to_string()).unwrap();
    r.add_constant("insulator_hole_r", &(ins_hole_rad - safety).to_string()).unwrap();
    tube(&mut r, "insulator_base", "zero", "insulator_radius", ins_l, n_slice);
    tube(&mut r, "insulator_cut", "zero", "insulator_cut_r", ins_l + 3.0, n_slice);
    tube(&mut r, "insulator_hole", "zero", "insulator_hole_r", ins_l + 3.0, n_slice);
    let mut interim = "insulator_base".to_string();
    for (i, a) in ins_cut_angles.iter().enumerate() {
        let name = format!("insulator_interim_{i}");
        let p = Placement::new().with_rotation(0, 0, 0, "rad").with_position(ins_cut_pos * a.sin(), ins_cut_pos * a.cos(), -0.5, "mm");
        r.add_solid(Solid::subtraction(&name, &interim, "insulator_cut", p)).unwrap();
        interim = name;
    }
    let p = Placement::new().with_rotation(0, 0, 0, "rad").with_position(0, 0, -0.5, "mm");
    r.add_solid(Solid::subtraction("insulator_solid", &interim, "insulator_hole", p)).unwrap();
    r.add_logical_volume(LogicalVolume::new("insulator_lv", "insulator_solid", "Al203")).unwrap();
    assign_colour(&mut r, "insulator_lv", "aluminium_oxide");
    let z1 = -tank_len / 2.0 + ins_l / 2.0 + 43.0 - safety;
    let z2 = -tank_len / 2.0 + ins_l / 2.0 + 43.0 + 31.0 * electrode_l + 32.0 * spacer_a_l + safety;
    place(&mut r, [0.0; 3], [0.0, 0.0, z1], "insulator_lv", "insulator_pv1", "gas_lv");
    place(&mut r, [0.0; 3], [0.0, 0.0, z2], "insulator_lv", "insulator_pv2", "gas_lv");

    // electrodes
    tube(&mut r, "electrode_base", "zero", ele_rad, format!("{electrode_l} - safety").as_str(), n_slice);
    tube(&mut r, "electrode_cut", "zero", ele_cut_rad, electrode_l + 1.0, n_slice);
    let mut electrode = "electrode_base".to_string();
    for (i, deg) in [0.0f64, 120.0, 240.0].iter().enumerate() {
        let a = deg.to_radians();
        let name = format!("electrode_interim_{i}");
        let p = Placement::new().with_rotation(0, 0, 0, "rad").with_position(ele_cut_pos * a.sin(), ele_cut_pos * a.cos(), 0, "mm");
        r.add_solid(Solid::subtraction(&name, &electrode, "electrode_cut", p)).unwrap();
        electrode = name;
    }
    r.add_logical_volume(LogicalVolume::new("electrode_lv", &electrode, "G4_Al")).unwrap();
    assign_colour(&mut r, "electrode_lv", "aluminium");

    // spacers and support rods
    r.add_solid(Solid::tubs("spacer_a_base", spacer_r_in + safety, spacer_r_out - safety, spacer_a_l, 0, 2.0 * PI).with_mesh_resolution(n_slice, 16)).unwrap();
    r.add_solid(Solid::box_("spacer_a_notch", spacer_notch_w, spacer_notch_h, spacer_a_notch_l)).unwrap();
    let p1 = Placement::new().with_rotation(0, 0, 0, "rad").with_position(0, 0, spacer_a_l / 2.0 - spacer_a_notch_l / 2.0, "mm");
    r.add_solid(Solid::subtraction("spacer_a_interim", "spacer_a_base", "spacer_a_notch", p1)).unwrap();
    let p2 = Placement::new().with_rotation(0, 0, PI / 2.0, "rad").with_position(0, 0, -spacer_a_l / 2.0 + spacer_a_notch_l / 2.0, "mm");
    r.add_solid(Solid::subtraction("spacer_a_solid", "spacer_a_interim", "spacer_a_notch", p2)).unwrap();
    r.add_logical_volume(LogicalVolume::new("spacer_a_lv", "spacer_a_solid", "G4_Al")).unwrap();
    assign_colour(&mut r, "spacer_a_lv", "aluminium");
    r.add_solid(Solid::tubs("support_rod", "zero", rod_r - safety, rod_l - safety, 0, 2.0 * PI).with_mesh_resolution(n_slice, 16)).unwrap();
    r.add_logical_volume(LogicalVolume::new("support_rod_lv", "support_rod", "G4_STAINLESS-STEEL")).unwrap();
    assign_colour(&mut r, "support_rod_lv", "iron");

    let step = 120f64.to_radians();
    for i in 0..31 {
        for j in 0..3 {
            let a = j as f64 * step + step / 2.0;
            let z = -active_gas_len / 2.0 + i as f64 * (spacer_a_l + electrode_l) + spacer_a_l / 2.0;
            let pos = [ele_cut_pos * a.sin(), ele_cut_pos * a.cos(), z];
            place(&mut r, [0.0; 3], pos, "spacer_a_lv", &format!("spacer_pv_1_{i}_{j}"), "active_gas_lv");
            place(&mut r, [0.0; 3], pos, "support_rod_lv", &format!("support_rod_pv_1_{i}_{j}"), "active_gas_lv");
        }
        if i == 30 {
            continue;
        }
        let z = -active_gas_len / 2.0 + i as f64 * (spacer_a_l + electrode_l) + spacer_a_l + electrode_l / 2.0;
        place(&mut r, [0.0; 3], [0.0, 0.0, z], "electrode_lv", &format!("electrode_pv_1_{i}"), "active_gas_lv");
    }
    let offset = 5.8;
    let start_angle = PI / 3.0;
    for i in 0..31 {
        if i < 30 {
            for j in 0..3 {
                let a = start_angle + j as f64 * step + step / 2.0;
                let z = -active_gas_len / 2.0 + offset + i as f64 * (spacer_a_l + electrode_l) + spacer_a_l / 2.0 + electrode_l;
                let pos = [ele_cut_pos * a.sin(), ele_cut_pos * a.cos(), z];
                place(&mut r, [0.0; 3], pos, "spacer_a_lv", &format!("spacer_pv_2_{i}_{j}"), "active_gas_lv");
                place(&mut r, [0.0; 3], pos, "support_rod_lv", &format!("support_rod_pv_2_{i}_{j}"), "active_gas_lv");
            }
        }
        let z = -active_gas_len / 2.0 + i as f64 * (spacer_a_l + electrode_l) + electrode_l / 2.0 + offset;
        place(&mut r, [0.0, 0.0, start_angle], [0.0, 0.0, z], "electrode_lv", &format!("electrode_pv_2_{i}"), "active_gas_lv");
    }
    r.set_world("world_lv");
    r
}

#[test]
fn test_lhc_blm() {
    let r = lhc_blm(16);
    let d = &r.logical_volumes["active_gas_lv"].daughters;
    assert_eq!(d.iter().filter(|p| p.volume == "electrode_lv").count(), 61);
    assert_eq!(d.iter().filter(|p| p.volume == "spacer_a_lv").count(), 93 + 90);
    assert_eq!(d.iter().filter(|p| p.volume == "support_rod_lv").count(), 93 + 90);
    // world_lv.checkOverlaps() (not recursive)
    let o = analysis::check_overlaps(&r, "world_lv", false, &OverlapOptions::default()).unwrap();
    assert!(o.is_empty(), "{o:#?}");
    // the gas volume's own daughters: the model's active gas (z up to
    // 205.5 mm) reaches 0.5 mm into the second insulator (from 205.0 mm),
    // a ring of ~pi (38.25^2 - 9.5^2) 0.5 mm3 less the insulator cut-outs
    // (pyg4ometry only logs overlaps here); the tank ends touch the caps
    let o = analysis::check_overlaps(&r, "gas_lv", false, &OverlapOptions::default()).unwrap();
    let kinds: Vec<_> = o.iter().map(|x| &x.kind).collect();
    assert_eq!(
        kinds,
        [
            &analysis::OverlapKind::Daughters { a: "active_gas_pv1".into(), b: "insulator_pv2".into() },
            &analysis::OverlapKind::CoplanarDaughters { a: "tank_pv1".into(), b: "endcap_s_pv1".into() },
            &analysis::OverlapKind::CoplanarDaughters { a: "tank_pv1".into(), b: "endcap_e_pv1".into() },
        ]
    );
    let ring = PI * (38.25f64.powi(2) - 9.5f64.powi(2)) * 0.5;
    assert!(o[0].volume > 0.8 * ring && o[0].volume < ring, "{}", o[0].volume);
    // the electrode cut-outs leave the spacers clear, and the electrodes
    // weigh what three 8.5 mm cut-outs of a 75 mm disc weigh
    let v = analysis::solid_volume(&r, "electrode_interim_2", Default::default()).unwrap();
    let expected = PI * (37.5f64.powi(2) - 3.0 * 8.5f64.powi(2)) * (0.5 - 1e-8);
    assert!((v / expected - 1.0).abs() < 0.03, "{v} vs {expected}");
    let back = check_gdml(&r, "blm_model.gdml", None);
    assert_eq!(back.logical_volumes["gas_lv"].auxiliary[0].auxtype, "bds_vrgba");
}
