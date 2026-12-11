//! Build a small detector programmatically, check it, compute its mass,
//! and write GDML plus a VTK mesh for viewing in ParaView.
//!
//! cargo run --release --example build_geometry

use rsg4ometry::analysis::{self, OverlapOptions};
use rsg4ometry::mesh::MeshOptions;
use rsg4ometry::*;
use std::f64::consts::PI;

fn main() -> Result<()> {
    let mut reg = Registry::new();

    // symbolic parameters, as pyg4ometry's gdml.Constant
    reg.add_constant("world_size", "2*m")?;
    reg.add_constant("plate_t", "5*mm")?;
    reg.add_constant("n_plates", 10)?;

    // materials: NIST and a user mixture
    reg.add_material(Material::nist("G4_AIR"))?;
    reg.add_material(Material::nist("G4_Pb"))?;
    reg.add_material(Material::n_atoms("Scint", 1.032, &[("G4_C", 9.0), ("G4_H", 10.0)]))?;

    // solids
    reg.add_solid(Solid::box_("world_s", "world_size", "world_size", "world_size"))?;
    reg.add_solid(Solid::box_("calo_s", 500, 500, "2*n_plates*plate_t"))?;
    reg.add_solid(Solid::box_("abs_s", 490, 490, "plate_t"))?;
    reg.add_solid(Solid::tubs("abs_pipe_s", 0, 32, 100, 0, 2.0 * PI))?;
    reg.add_solid(Solid::tubs("pipe_s", 0, 30, 1200, 0, 2.0 * PI))?;
    reg.add_solid(Solid::subtraction("calo_hole_s", "calo_s", "pipe_s", Placement::new()))?;
    reg.add_solid(Solid::subtraction("abs_hole_s", "abs_s", "abs_pipe_s", Placement::new()))?;

    // volumes
    let mut calo = LogicalVolume::new("calo_lv", "calo_hole_s", "Scint");
    reg.add_logical_volume(LogicalVolume::new("abs_lv", "abs_hole_s", "G4_Pb"))?;
    for i in 0..10 {
        let z = format!("-n_plates*plate_t + plate_t*(2*{i}+1)");
        calo.add_daughter(PhysicalVolume::new(&format!("abs_{i}"), "abs_lv", Placement::new().with_position(0, 0, z, "mm")).with_copy_number(i));
    }
    reg.add_logical_volume(calo)?;

    let mut world = LogicalVolume::new("world_lv", "world_s", "G4_AIR");
    world.add_daughter(PhysicalVolume::new("calo_pv", "calo_lv", Placement::new().with_rotation(0, 0, 45, "deg")));
    reg.add_logical_volume(world)?;
    reg.set_world("world_lv");

    // analysis
    let overlaps = analysis::check_overlaps(&reg, "world_lv", true, &OverlapOptions::default())?;
    println!("overlaps: {}", overlaps.len());
    for o in &overlaps {
        println!("  {o}");
    }
    println!("calorimeter mass: {:.3} kg", analysis::mass(&reg, "calo_lv", MeshOptions::default())?);
    println!("{}", reg.stats());

    gdml::write_file(&reg, "calo.gdml")?;
    convert::registry_to_mesh_file(&reg, "calo.vtk", true, MeshOptions::default())?;
    println!("wrote calo.gdml and calo.vtk");
    Ok(())
}
