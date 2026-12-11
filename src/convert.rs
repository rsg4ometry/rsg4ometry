//! Conversions between registries and meshes (pyg4ometry `convert` and
//! `stl.Reader`).

use crate::analysis;
use crate::error::Result;
use crate::mesh::{LabelledMesh, Mesh, MeshOptions};
use crate::registry::Registry;
use crate::solid::{Facet, Solid, SolidKind};
use crate::volume::LogicalVolume;
use crate::{Material, Placement, PhysicalVolume};
use std::path::Path;

/// Add a mesh as a tessellated solid called `solid_name` (vertices become
/// position defines `<solid_name>_v<i>`). Returns the solid name.
pub fn mesh_to_tessellated(reg: &mut Registry, mesh: &Mesh, solid_name: &str) -> Result<String> {
    for (i, v) in mesh.vertices.iter().enumerate() {
        reg.add_position(&format!("{solid_name}_v{i}"), v.x, v.y, v.z, "mm")?;
    }
    let facets = mesh
        .triangles
        .iter()
        .map(|t| Facet { vertices: t.iter().map(|i| format!("{solid_name}_v{i}")).collect(), relative: false })
        .collect();
    reg.add_solid(Solid::new(solid_name, SolidKind::Tessellated { facets }))?;
    Ok(solid_name.to_string())
}

/// Read an STL file into a new registry: a tessellated solid and logical
/// volume `name` of `material`, placed in a box world with `margin` mm of
/// clearance. The STL is assumed to be in mm.
pub fn stl_to_registry(path: impl AsRef<Path>, name: &str, material: &str, margin: f64) -> Result<Registry> {
    let mesh = Mesh::read_stl_file(path)?;
    let mut reg = Registry::new();
    let solid = mesh_to_tessellated(&mut reg, &mesh, &format!("{name}_solid"))?;
    if !reg.materials.contains_key(material) {
        reg.add_material(Material::nist(material))?;
    }
    if !reg.materials.contains_key("G4_Galactic") {
        reg.add_material(Material::nist("G4_Galactic"))?;
    }
    reg.add_logical_volume(LogicalVolume::new(name, &solid, material))?;
    let (lo, hi) = mesh.bounding_box().unwrap_or_default();
    let c = (lo + hi) * 0.5;
    let size = (hi - lo) + crate::math::v3(2.0 * margin, 2.0 * margin, 2.0 * margin);
    reg.add_solid(Solid::box_("world_solid", size.x, size.y, size.z))?;
    let mut world = LogicalVolume::new("world_lv", "world_solid", "G4_Galactic");
    world.add_daughter(PhysicalVolume::new(&format!("{name}_pv"), name, Placement::new().with_position(-c.x, -c.y, -c.z, "mm")));
    reg.add_logical_volume(world)?;
    reg.set_world("world_lv");
    Ok(reg)
}

/// Mesh every volume below the world and write them to a mesh file
/// (`.stl`, `.obj`, `.ply`, `.vtk`).
pub fn registry_to_mesh_file(reg: &Registry, path: impl AsRef<Path>, skip_world: bool, opts: MeshOptions) -> Result<Vec<LabelledMesh>> {
    let meshes = analysis::scene_meshes(reg, reg.world_volume()?, None, skip_world, opts)?;
    crate::mesh::write_meshes(path, &meshes)?;
    Ok(meshes)
}
