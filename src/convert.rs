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

/// Tessellated solid lofted through polygons of equal point count (pyg4ometry
/// `createTessellatedSolid`): the first polygon's fan, the side quads
/// between consecutive polygons (two triangles each) and the last
/// polygon's reversed fan. Each facet gets its own position defines
/// `<name>_f<i>_v<k>` (in mm), as pyg4ometry writes them.
pub fn create_tessellated_solid(reg: &mut Registry, name: &str, polygons: &[Vec<crate::Vec3>]) -> Result<String> {
    if polygons.len() < 2 || polygons.iter().any(|p| p.len() != polygons[0].len() || p.len() < 3) {
        return Err(crate::error::Error::Invalid(format!("createTessellatedSolid `{name}`: need 2+ polygons of equal size >= 3")));
    }
    let mut tris: Vec<[crate::Vec3; 3]> = Vec::new();
    for w in polygons.windows(2) {
        let (p1, p2) = (&w[0], &w[1]);
        let n = p1.len();
        for i in 1..n - 1 {
            tris.push([p1[0], p1[i], p1[i + 1]]);
        }
        for i in 0..n {
            let j = (i + 1) % n;
            tris.push([p1[i], p2[i], p2[j]]);
            tris.push([p1[i], p2[j], p1[j]]);
        }
    }
    let p2 = polygons.last().unwrap();
    for i in (2..p2.len()).rev() {
        tris.push([p2[0], p2[i], p2[i - 1]]);
    }
    let mut facets = Vec::new();
    for (f, t) in tris.iter().enumerate() {
        let mut vs = Vec::new();
        for (k, v) in t.iter().enumerate() {
            let n = format!("{name}_f{f}_v{k}");
            reg.add_position(&n, v.x, v.y, v.z, "mm")?;
            vs.push(n);
        }
        facets.push(Facet { vertices: vs, relative: false });
    }
    reg.add_solid(Solid::new(name, SolidKind::Tessellated { facets }))?;
    Ok(name.to_string())
}

/// Read an STL file into a new registry: a tessellated solid and logical
/// volume `name` of `material`, placed in a box world with `margin` mm of
/// clearance. The STL is assumed to be in mm.
pub fn stl_to_registry(path: impl AsRef<Path>, name: &str, material: &str, margin: f64) -> Result<Registry> {
    mesh_to_registry(&Mesh::read_stl_file(path)?, name, material, margin)
}

/// [`stl_to_registry`] from the contents of an STL file (ASCII or binary).
pub fn stl_bytes_to_registry(data: &[u8], name: &str, material: &str, margin: f64) -> Result<Registry> {
    mesh_to_registry(&Mesh::read_stl(data)?, name, material, margin)
}

fn mesh_to_registry(mesh: &Mesh, name: &str, material: &str, margin: f64) -> Result<Registry> {
    let mut reg = Registry::new();
    let solid = mesh_to_tessellated(&mut reg, mesh, &format!("{name}_solid"))?;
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
    let path = path.as_ref();
    let Some(format) = crate::mesh::MeshFormat::from_path(path) else {
        let ext = path.extension().and_then(|e| e.to_str()).unwrap_or("");
        return Err(crate::Error::Unsupported(format!("mesh format `.{ext}`")));
    };
    registry_to_mesh_file_as(reg, path, format, skip_world, opts)
}

/// [`registry_to_mesh_file`] in `format`, whatever the path's extension.
pub fn registry_to_mesh_file_as(reg: &Registry, path: impl AsRef<Path>, format: crate::mesh::MeshFormat, skip_world: bool, opts: MeshOptions) -> Result<Vec<LabelledMesh>> {
    let meshes = analysis::scene_meshes(reg, reg.world_volume()?, None, skip_world, opts)?;
    crate::mesh::write_meshes_as(path, format, &meshes)?;
    Ok(meshes)
}

/// The input formats of [`registry_from_bytes`], by file extension.
pub const INPUT_FORMATS: &[&str] = &["gdml", "xml", "inp", "mcnp", "i", "stl", "step", "stp", "root"];

/// The output formats of [`registry_to_bytes`], by file extension.
pub const OUTPUT_FORMATS: &[&str] = &[
    "gdml", "inp", "mcnp", "step", "stp", "gltf", "gl", "glb", "html", "htm", "usd", "usda", "usdz", "obj", "ply", "vtk", "vtp", "wrl",
    "vrml", "stl",
];

/// Read a geometry from the contents of a file in `format`, one of
/// [`INPUT_FORMATS`] (any case): GDML, FLUKA (`inp`), MCNP (`mcnp`, `i`),
/// STL, STEP (`step`, `stp`) or ROOT. FLUKA, MCNP, STEP and ROOT are
/// converted with default options, and the conversion warnings are
/// returned with the registry. An STL mesh becomes a tessellated solid
/// called `name` of `G4_Galactic`, in a box world.
///
/// Nothing is read from the file system: GDML `<file>` references and
/// external entities fail to resolve.
pub fn registry_from_bytes(format: &str, data: &[u8], name: &str) -> Result<Converted<Registry>> {
    let text = || std::str::from_utf8(data).map_err(|e| crate::Error::Invalid(format!("{format} input is not UTF-8 text: {e}")));
    let plain = |model| Converted { model, warnings: Vec::new() };
    Ok(match format.to_ascii_lowercase().as_str() {
        "gdml" | "xml" => plain(crate::gdml::read_str(text()?, Path::new(""))?),
        "inp" => crate::fluka::to_geant4(&crate::fluka::read_str(text()?)?, &Default::default())?,
        "mcnp" | "i" => crate::mcnp::to_geant4(&crate::mcnp::read_str(text()?)?, &Default::default())?,
        "stl" => plain(stl_bytes_to_registry(data, name, "G4_Galactic", 10.0)?),
        "step" | "stp" => crate::step::read_str(text()?, &Default::default())?,
        "root" => crate::root::to_registry(&crate::root::io::RootFile::from_bytes(data.to_vec())?, &Default::default())?,
        _ => return Err(crate::Error::Unsupported(format!("input format `{format}`"))),
    })
}

/// The geometry as the bytes of a file in `format`, one of
/// [`OUTPUT_FORMATS`] (any case). GDML, FLUKA, MCNP and STEP describe the
/// registry; the other formats are a scene of the meshed volumes below
/// the world (see [`crate::visualisation::Scene::encode`]), whose glTF and
/// HTML positions are multiplied by `gltf_scale`. Warnings of the FLUKA
/// and MCNP conversions are dropped.
pub fn registry_to_bytes(reg: &Registry, format: &str, gltf_scale: f64) -> Result<Vec<u8>> {
    use crate::visualisation::{Scene, SceneOptions};
    Ok(match format.to_ascii_lowercase().as_str() {
        "gdml" => crate::gdml::write_string(reg)?.into_bytes(),
        "inp" => crate::fluka::write_string(&crate::fluka::from_geant4(reg, &Default::default())?.model)?.into_bytes(),
        "mcnp" => crate::mcnp::write_string(&crate::mcnp::from_geant4(reg, &Default::default())?.model)?.into_bytes(),
        "step" | "stp" => crate::step::write_string(reg, MeshOptions::default())?.into_bytes(),
        f if Scene::FORMATS.contains(&f) => Scene::from_registry(reg, reg.world_volume()?, &SceneOptions::default())?.encode(f, gltf_scale)?,
        _ => return Err(crate::Error::Unsupported(format!("output format `{format}`"))),
    })
}

/// Result of a format conversion: the converted model plus warnings
/// about approximations or skipped items.
#[derive(Clone, Debug)]
pub struct Converted<T> {
    pub model: T,
    pub warnings: Vec<String>,
}

/// GDML placement (position in mm, rotation in rad, scale for
/// reflections) reproducing the rigid transform `a`.
pub fn placement_from_affine(a: &crate::math::Affine) -> Placement {
    let mut m = a.m;
    let mut p = Placement::new();
    if m.det() < 0.0 {
        // reflect z: m = m' * diag(1,1,-1)
        m = m * crate::math::Mat3::scale(crate::math::v3(1.0, 1.0, -1.0));
        p = p.with_scale(1.0, 1.0, -1.0);
    }
    if a.t.length() > 0.0 {
        p = p.with_position(a.t.x, a.t.y, a.t.z, "mm");
    }
    if !m.is_identity(1e-15) {
        let r = m.to_gdml_rotation();
        p = p.with_rotation(r.x, r.y, r.z, "rad");
    }
    p
}

/// A solid together with the transform from its own frame to a common
/// reference frame (used when building boolean trees).
#[derive(Clone, Debug)]
pub struct PlacedSolid {
    pub solid: String,
    pub frame: crate::math::Affine,
}

/// Add the boolean `a op b` (both given in the common frame) as solid
/// `name`; the result lives in `a`'s frame.
pub fn boolean_solid(reg: &mut Registry, name: &str, op: crate::solid::BoolOp, a: &PlacedSolid, b: &PlacedSolid) -> Result<PlacedSolid> {
    let rel = a.frame.inverse().compose(&b.frame);
    let pl = placement_from_affine(&rel);
    let s = match op {
        crate::solid::BoolOp::Union => Solid::union(name, &a.solid, &b.solid, pl),
        crate::solid::BoolOp::Subtraction => Solid::subtraction(name, &a.solid, &b.solid, pl),
        crate::solid::BoolOp::Intersection => Solid::intersection(name, &a.solid, &b.solid, pl),
    };
    reg.add_solid(s)?;
    Ok(PlacedSolid { solid: name.to_string(), frame: a.frame })
}
