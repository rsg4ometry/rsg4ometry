//! WebAssembly bindings of [rsg4ometry](https://docs.rs/rsg4ometry) for
//! JavaScript, built with [wasm-pack](https://rustwasm.github.io/wasm-pack/).
//!
//! The JavaScript module exports a [`Geometry`] class: read a geometry
//! from the contents of a file (GDML, FLUKA, MCNP, STL, STEP or ROOT),
//! inspect it, check it for overlaps, get its meshes for a WebGL viewer,
//! and write it in any output format of the command-line tool. Everything
//! works in memory: the module never touches a file system or the
//! network.
//!
//! ```js
//! import init, { Geometry } from "rsg4ometry-wasm";
//! await init();
//! const g = Geometry.fromGdml(await (await fetch("detector.gdml")).text());
//! console.log(g.world, g.stats().nPhysicalVolumes);
//! for (const m of g.meshes()) {
//!   // m.positions: Float32Array (x, y, z in mm), m.indices: Uint32Array
//! }
//! const glb = g.export("glb"); // Uint8Array
//! ```

use rsg4ometry::analysis::{self, OverlapKind, OverlapOptions};
use rsg4ometry::convert::{self, Converted};
use rsg4ometry::mesh::MeshOptions;
use rsg4ometry::visualisation::{ColourBy, Scene, SceneOptions};
use rsg4ometry::{PvKind, Registry, VolumeRef};
use serde::{Deserialize, Serialize};
use wasm_bindgen::prelude::*;

#[wasm_bindgen(typescript_custom_section)]
const TS_TYPES: &str = r#"
/** Counts from `Geometry.stats()`. */
export interface Stats {
  nDefines: number;
  nMaterials: number;
  nElements: number;
  nIsotopes: number;
  nSolids: number;
  nLogicalVolumes: number;
  nAssemblies: number;
  nPhysicalVolumes: number;
  /** Placements in the tree below the world (each copy counted). */
  nPlacementsInTree: number;
  maxDepth: number;
  /** Number of solids of each type. */
  solidTypes: Record<string, number>;
  /** Number of logical volumes of each material, visited from the world. */
  materialUse: Record<string, number>;
}

/** A node of `Geometry.tree()`: the world, or a physical volume. */
export interface TreeNode {
  /** Physical volume name (the logical volume name for the root). */
  name: string;
  /** Logical volume or assembly placed. */
  volume: string;
  kind: "world" | "placement" | "replica" | "division" | "parameterised";
  /** Solid of the logical volume (absent for an assembly). */
  solid?: string;
  /** Material of the logical volume (absent for an assembly). */
  material?: string;
  /** Daughters; absent below `maxDepth`. */
  children?: TreeNode[];
}

/** Axis-aligned box, in mm. */
export interface Extent {
  min: [number, number, number];
  max: [number, number, number];
}

export interface OverlapOptions {
  /** Logical volume to check (default: the world). */
  volume?: string;
  /** Check every logical volume below as well (default: true). */
  recursive?: boolean;
  /** Also report touching (coplanar) surfaces (default: false). */
  coplanar?: boolean;
  /** Mesh resolution: segments per full turn (default: 16). */
  nslice?: number;
  /** Mesh resolution: segments in theta or along z (default: 16). */
  nstack?: number;
}

export interface Overlap {
  /** Logical volume whose daughters are concerned. */
  mother: string;
  kind: "daughters" | "protrusion" | "coplanarDaughters" | "coplanarMother";
  /** The physical volumes concerned: two daughters, or one daughter. */
  volumes: string[];
  /** Overlapping volume (mm³), or shared area (mm²) when coplanar. */
  size: number;
  /** The finding as the command line prints it. */
  message: string;
}

export interface MeshOptions {
  /** Logical volume whose contents are meshed (default: the world). */
  volume?: string;
  /** Deepest level of daughters to include (default: all). */
  maxDepth?: number;
  /** Include the root volume itself (default: false). */
  includeRoot?: boolean;
  /** Colour by material, logical volume, or at random (default: "material"). */
  colourBy?: "material" | "volume" | "random";
  /** Seed for `colourBy: "random"` (default: 1). */
  seed?: number;
  /** Mesh resolution: segments per full turn (default: 16). */
  nslice?: number;
  /** Mesh resolution: segments in theta or along z (default: 16). */
  nstack?: number;
}

/** One placed volume, meshed in the frame of the root volume (mm). */
export interface VolumeMesh {
  /** Slash-separated physical volume path. */
  name: string;
  logical: string;
  material: string;
  /** RGB, components in [0, 1]. */
  colour: [number, number, number];
  opacity: number;
  /** Vertex positions: x, y, z per vertex. */
  positions: Float32Array;
  /** Triangles: three vertex indices each. */
  indices: Uint32Array;
}
"#;

#[wasm_bindgen]
extern "C" {
    /// The options of `checkOverlaps` (TypeScript `OverlapOptions`).
    #[wasm_bindgen(typescript_type = "OverlapOptions")]
    pub type OverlapOptionsArg;
    /// The options of `meshes` (TypeScript `MeshOptions`).
    #[wasm_bindgen(typescript_type = "MeshOptions")]
    pub type MeshOptionsArg;
}

type JsResult<T> = Result<T, JsError>;

fn err(e: impl std::fmt::Display) -> JsError {
    JsError::new(&e.to_string())
}

fn to_js<T: Serialize>(v: &T) -> JsResult<JsValue> {
    v.serialize(&serde_wasm_bindgen::Serializer::json_compatible()).map_err(err)
}

/// Options objects: `undefined` and `null` mean all defaults. Unknown
/// keys (most likely misspelt) are errors.
fn options<T: for<'de> Deserialize<'de> + Default>(v: Option<JsValue>, known: &[&str]) -> JsResult<T> {
    let Some(v) = v.filter(|v| !v.is_undefined() && !v.is_null()) else {
        return Ok(T::default());
    };
    if let Some(o) = v.dyn_ref::<js_sys::Object>() {
        for k in js_sys::Object::keys(o).iter().filter_map(|k| k.as_string()) {
            if !known.contains(&k.as_str()) {
                return Err(err(format!("bad options: unknown option `{k}`; expected one of {}", known.join(", "))));
            }
        }
    }
    serde_wasm_bindgen::from_value(v).map_err(|e| err(format!("bad options: {e}")))
}

fn mesh_options(nslice: Option<usize>, nstack: Option<usize>) -> MeshOptions {
    let d = MeshOptions::default();
    MeshOptions { nslice: nslice.unwrap_or(d.nslice).max(3), nstack: nstack.unwrap_or(d.nstack).max(1) }
}

/// The version of rsg4ometry, e.g. `"0.1.2"`.
#[wasm_bindgen]
pub fn version() -> String {
    rsg4ometry::VERSION.to_string()
}

/// The input formats `Geometry.fromBytes` reads, by file extension.
#[wasm_bindgen(js_name = inputFormats)]
pub fn input_formats() -> Vec<String> {
    convert::INPUT_FORMATS.iter().map(|s| s.to_string()).collect()
}

/// The output formats `Geometry.export` writes, by file extension.
#[wasm_bindgen(js_name = outputFormats)]
pub fn output_formats() -> Vec<String> {
    convert::OUTPUT_FORMATS.iter().map(|s| s.to_string()).collect()
}

/// A geometry: a Geant4 registry of defines, materials, solids and
/// volumes.
#[wasm_bindgen]
pub struct Geometry {
    reg: Registry,
    warnings: Vec<String>,
}

#[derive(Default, Deserialize)]
#[serde(default, rename_all = "camelCase")]
struct JsOverlapOptions {
    volume: Option<String>,
    recursive: Option<bool>,
    coplanar: bool,
    nslice: Option<usize>,
    nstack: Option<usize>,
}

#[derive(Serialize)]
#[serde(rename_all = "camelCase")]
struct JsOverlap {
    mother: String,
    kind: &'static str,
    volumes: Vec<String>,
    size: f64,
    message: String,
}

#[derive(Default, Deserialize)]
#[serde(default, rename_all = "camelCase")]
struct JsMeshOptions {
    volume: Option<String>,
    max_depth: Option<usize>,
    include_root: bool,
    colour_by: Option<String>,
    seed: Option<u64>,
    nslice: Option<usize>,
    nstack: Option<usize>,
}

#[derive(Serialize)]
#[serde(rename_all = "camelCase")]
struct JsStats {
    n_defines: usize,
    n_materials: usize,
    n_elements: usize,
    n_isotopes: usize,
    n_solids: usize,
    n_logical_volumes: usize,
    n_assemblies: usize,
    n_physical_volumes: usize,
    n_placements_in_tree: usize,
    max_depth: usize,
    solid_types: std::collections::BTreeMap<String, usize>,
    material_use: std::collections::BTreeMap<String, usize>,
}

#[derive(Serialize)]
struct TreeNode {
    name: String,
    volume: String,
    kind: &'static str,
    #[serde(skip_serializing_if = "Option::is_none")]
    solid: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    material: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    children: Option<Vec<TreeNode>>,
}

#[derive(Serialize)]
struct Extent {
    min: [f64; 3],
    max: [f64; 3],
}

/// Placement hierarchies deeper than this are cut off in `tree()`.
const MAX_TREE_DEPTH: usize = 1000;

impl Geometry {
    fn new(c: Converted<Registry>) -> Geometry {
        Geometry { reg: c.model, warnings: c.warnings }
    }

    fn read(format: &str, data: &[u8], name: &str) -> JsResult<Geometry> {
        convert::registry_from_bytes(format, data, name).map(Geometry::new).map_err(err)
    }

    fn world_name(&self) -> JsResult<String> {
        self.reg.world_volume().map(str::to_string).map_err(err)
    }

    fn volume_or_world(&self, volume: Option<String>) -> JsResult<String> {
        match volume {
            Some(v) => {
                self.reg.logical_volume(&v).map_err(err)?;
                Ok(v)
            }
            None => self.world_name(),
        }
    }

    fn node(&self, name: &str, volume: &str, kind: &'static str, depth: usize, max_depth: usize) -> TreeNode {
        let lv = self.reg.logical_volumes.get(volume);
        let children = (depth < max_depth && depth < MAX_TREE_DEPTH).then(|| {
            let ds = self.reg.daughters(volume).unwrap_or_default();
            ds.iter()
                .map(|d| {
                    let kind = match d.kind {
                        PvKind::Placement { .. } => "placement",
                        PvKind::Replica { .. } => "replica",
                        PvKind::Division { .. } => "division",
                        PvKind::Parameterised { .. } => "parameterised",
                    };
                    self.node(&d.name, &d.volume, kind, depth + 1, max_depth)
                })
                .collect()
        });
        TreeNode {
            name: name.into(),
            volume: volume.into(),
            kind,
            solid: lv.map(|l| l.solid.clone()),
            material: lv.map(|l| l.material.clone()),
            children,
        }
    }
}

#[wasm_bindgen]
impl Geometry {
    /// Read the contents of a file in `format`, one of `inputFormats()`
    /// (a file extension such as `"gdml"`, `"inp"`, `"stp"`). FLUKA,
    /// MCNP, STEP and ROOT input is converted with default options; see
    /// `warnings`. An STL mesh becomes a tessellated solid called `name`
    /// (default `"stl"`) in a box world.
    #[wasm_bindgen(js_name = fromBytes)]
    pub fn from_bytes(format: &str, data: &[u8], name: Option<String>) -> JsResult<Geometry> {
        Geometry::read(format, data, name.as_deref().unwrap_or("stl"))
    }

    /// Read a file by its name and contents, e.g. a `File` from an
    /// `<input type="file">`: `Geometry.fromFile(f.name, new
    /// Uint8Array(await f.arrayBuffer()))`. The format comes from the
    /// extension of `fileName`.
    #[wasm_bindgen(js_name = fromFile)]
    pub fn from_file(#[wasm_bindgen(js_name = fileName)] file_name: &str, data: &[u8]) -> JsResult<Geometry> {
        let base = file_name.rsplit(['/', '\\']).next().unwrap_or(file_name);
        let (stem, ext) = base.rsplit_once('.').ok_or_else(|| err(format!("{file_name}: no file extension to tell the format")))?;
        Geometry::read(ext, data, if stem.is_empty() { "stl" } else { stem })
    }

    /// Read GDML text. `<file>` references and external entities cannot
    /// be resolved, as there is no file system.
    #[wasm_bindgen(js_name = fromGdml)]
    pub fn from_gdml(text: &str) -> JsResult<Geometry> {
        Geometry::read("gdml", text.as_bytes(), "")
    }

    /// Read and convert FLUKA input text.
    #[wasm_bindgen(js_name = fromFluka)]
    pub fn from_fluka(text: &str) -> JsResult<Geometry> {
        Geometry::read("inp", text.as_bytes(), "")
    }

    /// Read and convert MCNP input text.
    #[wasm_bindgen(js_name = fromMcnp)]
    pub fn from_mcnp(text: &str) -> JsResult<Geometry> {
        Geometry::read("mcnp", text.as_bytes(), "")
    }

    /// Read and convert STEP (AP203/214/242) text: B-rep shapes become
    /// tessellated solids.
    #[wasm_bindgen(js_name = fromStep)]
    pub fn from_step(text: &str) -> JsResult<Geometry> {
        Geometry::read("step", text.as_bytes(), "")
    }

    /// Read an ASCII or binary STL mesh as a tessellated solid called
    /// `name` (default `"stl"`) of `G4_Galactic`, in a box world.
    #[wasm_bindgen(js_name = fromStl)]
    pub fn from_stl(data: &[u8], name: Option<String>) -> JsResult<Geometry> {
        Geometry::read("stl", data, name.as_deref().unwrap_or("stl"))
    }

    /// Read and convert the `TGeoManager` of a ROOT file.
    #[wasm_bindgen(js_name = fromRoot)]
    pub fn from_root(data: &[u8]) -> JsResult<Geometry> {
        Geometry::read("root", data, "")
    }

    /// Warnings of the conversion that made this geometry (approximations
    /// or skipped items); empty for GDML and STL.
    #[wasm_bindgen(getter)]
    pub fn warnings(&self) -> Vec<String> {
        self.warnings.clone()
    }

    /// Name of the world logical volume.
    #[wasm_bindgen(getter)]
    pub fn world(&self) -> JsResult<String> {
        self.world_name()
    }

    /// Use logical volume `name` as the world (the command line's `-l`).
    #[wasm_bindgen(js_name = setWorld)]
    pub fn set_world(&mut self, name: &str) -> JsResult<()> {
        self.reg.logical_volume(name).map_err(err)?;
        self.reg.set_world(name);
        Ok(())
    }

    /// Counts of defines, materials, solids and volumes, solid types and
    /// material use.
    #[wasm_bindgen(unchecked_return_type = "Stats")]
    pub fn stats(&self) -> JsResult<JsValue> {
        let s = self.reg.stats();
        to_js(&JsStats {
            n_defines: s.n_defines,
            n_materials: s.n_materials,
            n_elements: s.n_elements,
            n_isotopes: s.n_isotopes,
            n_solids: s.n_solids,
            n_logical_volumes: s.n_logical_volumes,
            n_assemblies: s.n_assemblies,
            n_physical_volumes: s.n_physical_volumes,
            n_placements_in_tree: s.n_placements_in_tree,
            max_depth: s.max_depth,
            solid_types: s.solid_types,
            material_use: s.material_use,
        })
    }

    /// `stats()` as text, as the command line's `--info reg` prints it.
    pub fn summary(&self) -> String {
        self.reg.stats().to_string()
    }

    /// Names of the logical volumes, daughters before mothers.
    #[wasm_bindgen(js_name = logicalVolumes)]
    pub fn logical_volumes(&self) -> Vec<String> {
        self.reg.ordered_volumes().into_iter().filter_map(|v| matches!(v, VolumeRef::Logical(_)).then(|| v.name().to_string())).collect()
    }

    /// Names of the assemblies, daughters before mothers.
    pub fn assemblies(&self) -> Vec<String> {
        self.reg.ordered_volumes().into_iter().filter_map(|v| matches!(v, VolumeRef::Assembly(_)).then(|| v.name().to_string())).collect()
    }

    /// Names of the solids, components before booleans.
    pub fn solids(&self) -> Vec<String> {
        self.reg.ordered_solids().into_iter().map(str::to_string).collect()
    }

    /// Names of the materials, components before compounds.
    pub fn materials(&self) -> Vec<String> {
        self.reg.ordered_materials().into_iter().map(str::to_string).collect()
    }

    /// The volume tree from the world: daughters `maxDepth` levels deep
    /// (default: all).
    #[wasm_bindgen(unchecked_return_type = "TreeNode")]
    pub fn tree(&self, #[wasm_bindgen(js_name = maxDepth)] max_depth: Option<usize>) -> JsResult<JsValue> {
        let world = self.world_name()?;
        to_js(&self.node(&world, &world, "world", 0, max_depth.unwrap_or(usize::MAX)))
    }

    /// Bounding box (mm) of logical volume `volume` (default: the world)
    /// and everything in it.
    #[wasm_bindgen(unchecked_return_type = "Extent")]
    pub fn extent(&self, volume: Option<String>) -> JsResult<JsValue> {
        let lv = self.volume_or_world(volume)?;
        let (lo, hi) = analysis::extent(&self.reg, &lv, true).map_err(err)?;
        to_js(&Extent { min: [lo.x, lo.y, lo.z], max: [hi.x, hi.y, hi.z] })
    }

    /// Mass (kg) of logical volume `volume` (default: the world) with all
    /// its daughters, from meshes.
    pub fn mass(&self, volume: Option<String>) -> JsResult<f64> {
        let lv = self.volume_or_world(volume)?;
        analysis::mass(&self.reg, &lv, MeshOptions::default()).map_err(err)
    }

    /// Overlaps between daughters, and daughters protruding from their
    /// mother, found with mesh booleans (the command line's `-c`).
    #[wasm_bindgen(js_name = checkOverlaps, unchecked_return_type = "Overlap[]")]
    pub fn check_overlaps(&self, options: Option<OverlapOptionsArg>) -> JsResult<JsValue> {
        let o: JsOverlapOptions = self::options(options.map(JsValue::from), &["volume", "recursive", "coplanar", "nslice", "nstack"])?;
        let lv = self.volume_or_world(o.volume)?;
        let opts = OverlapOptions { mesh: mesh_options(o.nslice, o.nstack), coplanar: o.coplanar, ..Default::default() };
        let found = analysis::check_overlaps(&self.reg, &lv, o.recursive.unwrap_or(true), &opts).map_err(err)?;
        let out: Vec<JsOverlap> = found
            .iter()
            .map(|f| {
                let (kind, volumes) = match &f.kind {
                    OverlapKind::Daughters { a, b } => ("daughters", vec![a.clone(), b.clone()]),
                    OverlapKind::Protrusion { daughter } => ("protrusion", vec![daughter.clone()]),
                    OverlapKind::CoplanarDaughters { a, b } => ("coplanarDaughters", vec![a.clone(), b.clone()]),
                    OverlapKind::CoplanarMother { daughter } => ("coplanarMother", vec![daughter.clone()]),
                };
                JsOverlap { mother: f.mother.clone(), kind, volumes, size: f.volume, message: f.to_string() }
            })
            .collect();
        to_js(&out)
    }

    /// The placed volumes as triangle meshes, for a WebGL viewer such as
    /// three.js. Vertices are shared between triangles, so compute flat
    /// normals (e.g. three.js `toNonIndexed()` then
    /// `computeVertexNormals()`) for sharp edges.
    #[wasm_bindgen(unchecked_return_type = "VolumeMesh[]")]
    pub fn meshes(&self, options: Option<MeshOptionsArg>) -> JsResult<js_sys::Array> {
        let o: JsMeshOptions = self::options(options.map(JsValue::from), &["volume", "maxDepth", "includeRoot", "colourBy", "seed", "nslice", "nstack"])?;
        let root = self.volume_or_world(o.volume)?;
        let colour_by = match o.colour_by.as_deref().unwrap_or("material") {
            "material" => ColourBy::Material,
            "volume" => ColourBy::Volume,
            "random" => ColourBy::Random(o.seed.unwrap_or(1)),
            c => return Err(err(format!("bad options: colourBy `{c}`; one of material, volume, random"))),
        };
        let opts = SceneOptions {
            mesh: mesh_options(o.nslice, o.nstack),
            max_depth: o.max_depth,
            skip_root: !o.include_root,
            colour_by,
            opacity: 1.0,
        };
        let scene = Scene::from_registry(&self.reg, &root, &opts).map_err(err)?;
        let out = js_sys::Array::new();
        for m in &scene.meshes {
            let positions: Vec<f32> = m.mesh.vertices.iter().flat_map(|v| [v.x as f32, v.y as f32, v.z as f32]).collect();
            let indices: Vec<u32> = m.mesh.triangles.iter().flat_map(|t| t.map(|i| i as u32)).collect();
            let o = js_sys::Object::new();
            let set = |k: &str, v: JsValue| js_sys::Reflect::set(&o, &k.into(), &v).map(|_| ());
            let colour: js_sys::Array = m.colour.iter().map(|&c| JsValue::from(c)).collect();
            set("name", m.name.as_str().into()).map_err(|_| err("cannot build a mesh object"))?;
            set("logical", m.logical.as_str().into()).ok();
            set("material", m.material.as_str().into()).ok();
            set("colour", colour.into()).ok();
            set("opacity", m.opacity.into()).ok();
            set("positions", js_sys::Float32Array::from(positions.as_slice()).into()).ok();
            set("indices", js_sys::Uint32Array::from(indices.as_slice()).into()).ok();
            out.push(&o);
        }
        Ok(out)
    }

    /// The geometry as the bytes of a file in `format`, one of
    /// `outputFormats()`: `"gdml"`, `"inp"` (FLUKA), `"mcnp"`, `"step"`,
    /// or a scene of the meshed volumes: `"gltf"`, `"glb"`, `"html"`,
    /// `"usda"`, `"usdz"`, `"obj"`, `"ply"`, `"vtk"`, `"vtp"`, `"wrl"`,
    /// `"stl"`. `scale` (default 1) multiplies glTF and HTML positions,
    /// which are in mm.
    pub fn export(&self, format: &str, scale: Option<f64>) -> JsResult<Vec<u8>> {
        convert::registry_to_bytes(&self.reg, format, scale.unwrap_or(1.0)).map_err(err)
    }

    /// The geometry as GDML text.
    #[wasm_bindgen(js_name = toGdml)]
    pub fn to_gdml(&self) -> JsResult<String> {
        rsg4ometry::gdml::write_string(&self.reg).map_err(err)
    }

    /// The geometry converted to FLUKA input text.
    #[wasm_bindgen(js_name = toFluka)]
    pub fn to_fluka(&self) -> JsResult<String> {
        self.text("inp")
    }

    /// The geometry converted to MCNP input text.
    #[wasm_bindgen(js_name = toMcnp)]
    pub fn to_mcnp(&self) -> JsResult<String> {
        self.text("mcnp")
    }

    /// The meshed volumes as faceted STEP text.
    #[wasm_bindgen(js_name = toStep)]
    pub fn to_step(&self) -> JsResult<String> {
        self.text("step")
    }

    /// The meshed volumes as a glTF 2.0 document (JSON, buffer embedded).
    #[wasm_bindgen(js_name = toGltf)]
    pub fn to_gltf(&self, scale: Option<f64>) -> JsResult<String> {
        String::from_utf8(self.export("gltf", scale)?).map_err(err)
    }

    /// The meshed volumes as binary glTF (`.glb`), e.g. for three.js
    /// `GLTFLoader.parse(glb.buffer, "")`.
    #[wasm_bindgen(js_name = toGlb)]
    pub fn to_glb(&self, scale: Option<f64>) -> JsResult<Vec<u8>> {
        self.export("glb", scale)
    }
}

impl Geometry {
    fn text(&self, format: &str) -> JsResult<String> {
        String::from_utf8(self.export(format, None)?).map_err(err)
    }
}
