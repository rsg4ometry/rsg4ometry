//! Scenes for visualisation and their export (the parts of pyg4ometry's
//! `visualisation` package that do not need a window): the meshes of a
//! geometry with colours, overlap meshes, plane cuts, and writers for
//! glTF, VRML, VTK XML poly data, USD (ASCII layer or USDZ package),
//! Wavefront OBJ, an HTML viewer page and a render bundle.

use crate::analysis::{self, Overlap, OverlapKind};
use crate::error::{Error, Result};
use crate::features::{self, Plane, Segment};
use crate::math::{v3, Aabb, Affine, Vec3};
use crate::mesh::{LabelledMesh, Mesh, MeshOptions, Mesher};
use crate::registry::Registry;
use crate::solid::SolidKind;
use crate::volume::{Auxiliary, LogicalVolume};
use std::collections::HashMap;
use std::fmt::Write as _;
use std::path::Path;

/// RGB colour, components in [0, 1].
pub type Rgb = [f64; 3];

/// Parse a colour: hex (`f5ee2f`, `#f5ee2f`) or three numbers in [0, 1]
/// separated by spaces or commas.
pub fn parse_colour(s: &str) -> Result<Rgb> {
    let t = s.trim().trim_start_matches('#');
    let bad = || Error::Invalid(format!("bad colour `{s}`"));
    if t.len() == 6 && t.chars().all(|c| c.is_ascii_hexdigit()) {
        let c = |i: usize| u8::from_str_radix(&t[i..i + 2], 16).map(|v| v as f64 / 255.0).map_err(|_| bad());
        return Ok([c(0)?, c(2)?, c(4)?]);
    }
    let v: Vec<f64> = t.split(|c: char| c == ',' || c.is_whitespace()).filter(|x| !x.is_empty()).map(|x| x.parse::<f64>().map_err(|_| bad())).collect::<Result<_>>()?;
    match v.as_slice() {
        [r, g, b] if [r, g, b].iter().all(|x| (0.0..=1.0).contains(*x)) => Ok([*r, *g, *b]),
        _ => Err(bad()),
    }
}

fn hex(c: Rgb) -> String {
    let b = |x: f64| (x.clamp(0.0, 1.0) * 255.0).round() as u8;
    format!("{:02x}{:02x}{:02x}", b(c[0]), b(c[1]), b(c[2]))
}

/// Set the colour of a logical volume (pyg4ometry `LogicalVolume.setColour`),
/// stored as an auxiliary `colour` (hex) so that it survives GDML.
pub fn set_colour(reg: &mut Registry, lv: &str, colour: Rgb) -> Result<()> {
    let l = reg.logical_volumes.get_mut(lv).ok_or_else(|| Error::undefined("logical volume", lv))?;
    l.auxiliary.retain(|a| !is_colour_aux(a));
    l.auxiliary.push(Auxiliary::new("colour", &hex(colour)));
    Ok(())
}

fn is_colour_aux(a: &Auxiliary) -> bool {
    matches!(a.auxtype.to_ascii_lowercase().as_str(), "colour" | "color")
}

/// Colour of a logical volume set with [`set_colour`] (or a GDML
/// auxiliary `colour`/`color`).
pub fn lv_colour(lv: &LogicalVolume) -> Option<Rgb> {
    lv.auxiliary.iter().find(|a| is_colour_aux(a)).and_then(|a| parse_colour(&a.auxvalue).ok())
}

fn hash(s: &str) -> u64 {
    // FNV-1a
    s.bytes().fold(0xcbf29ce484222325u64, |h, b| (h ^ b as u64).wrapping_mul(0x100000001b3))
}

fn hsv(h: f64, s: f64, v: f64) -> Rgb {
    let i = (h * 6.0).floor();
    let f = h * 6.0 - i;
    let (p, q, t) = (v * (1.0 - s), v * (1.0 - f * s), v * (1.0 - (1.0 - f) * s));
    match i as i64 % 6 {
        0 => [v, t, p],
        1 => [q, v, p],
        2 => [p, v, t],
        3 => [p, q, v],
        4 => [t, p, v],
        _ => [v, p, q],
    }
}

/// A fixed colour per name (materials, volumes): well-known materials get
/// familiar colours, others a colour derived from the name.
pub fn name_colour(name: &str) -> Rgb {
    let n = name.to_ascii_uppercase();
    let known: &[(&str, Rgb)] = &[
        ("GALACTIC", [0.9, 0.9, 1.0]),
        ("VACUUM", [0.9, 0.9, 1.0]),
        ("AIR", [0.75, 0.85, 1.0]),
        ("WATER", [0.2, 0.4, 0.9]),
        ("_FE", [0.55, 0.55, 0.6]),
        ("IRON", [0.55, 0.55, 0.6]),
        ("STAINLESS", [0.65, 0.65, 0.7]),
        ("_CU", [0.85, 0.5, 0.2]),
        ("COPPER", [0.85, 0.5, 0.2]),
        ("_AL", [0.8, 0.8, 0.85]),
        ("ALUMIN", [0.8, 0.8, 0.85]),
        ("_PB", [0.35, 0.35, 0.4]),
        ("LEAD", [0.35, 0.35, 0.4]),
        ("_W", [0.3, 0.3, 0.3]),
        ("_AU", [1.0, 0.84, 0.0]),
        ("CONCRETE", [0.7, 0.7, 0.65]),
    ];
    if let Some((_, c)) = known.iter().find(|(k, _)| n.ends_with(k) || n.contains(&format!("{k}_")) || (k.len() > 3 && n.contains(k))) {
        return *c;
    }
    let h = hash(name);
    hsv((h % 1000) as f64 / 1000.0, 0.45 + ((h >> 10) % 40) as f64 / 100.0, 0.7 + ((h >> 20) % 30) as f64 / 100.0)
}

/// How scene meshes are coloured.
#[derive(Clone, Copy, Debug, PartialEq, Default)]
pub enum ColourBy {
    /// Per material (pyg4ometry `VtkViewerColouredMaterial`).
    #[default]
    Material,
    /// Per logical volume (pyg4ometry `VtkViewerColoured`).
    Volume,
    /// Random colours from a seed (`setRandomColours`).
    Random(u64),
}

/// Options for [`Scene::from_registry`].
#[derive(Clone, Debug)]
pub struct SceneOptions {
    pub mesh: MeshOptions,
    /// Deepest level of daughters (None = all).
    pub max_depth: Option<usize>,
    /// Leave out the root (world) volume itself.
    pub skip_root: bool,
    pub colour_by: ColourBy,
    /// Opacity of the meshes.
    pub opacity: f64,
}

impl Default for SceneOptions {
    fn default() -> Self {
        SceneOptions { mesh: MeshOptions::default(), max_depth: None, skip_root: true, colour_by: ColourBy::Material, opacity: 1.0 }
    }
}

/// One mesh of a scene (in the scene frame, mm).
#[derive(Clone, Debug)]
pub struct SceneMesh {
    /// Physical volume path (or solid name).
    pub name: String,
    pub logical: String,
    pub material: String,
    pub colour: Rgb,
    pub opacity: f64,
    pub mesh: Mesh,
    /// An overlap (intersection or protrusion) rather than a volume.
    pub overlap: bool,
}

/// Meshes to view or export.
#[derive(Clone, Debug, Default)]
pub struct Scene {
    pub meshes: Vec<SceneMesh>,
}

impl Scene {
    pub fn new() -> Scene {
        Scene::default()
    }

    /// The volumes under logical volume `root` (pyg4ometry
    /// `addLogicalVolume`, recursive), in the frame of `root`. Colours set
    /// on logical volumes ([`set_colour`]) take precedence.
    pub fn from_registry(reg: &Registry, root: &str, opts: &SceneOptions) -> Result<Scene> {
        let m = Mesher::with_options(reg, opts.mesh);
        let mut s = Scene::new();
        let mut random = match opts.colour_by {
            ColourBy::Random(seed) => seed.max(1),
            _ => 0,
        };
        for p in analysis::flatten(reg, root, opts.max_depth)? {
            if opts.skip_root && p.depth == 0 {
                continue;
            }
            let mesh = Mesh::from_csg(&p.mesh(&m)?);
            let lv = reg.logical_volumes.get(&p.logical);
            let colour = lv.and_then(lv_colour).unwrap_or_else(|| match opts.colour_by {
                ColourBy::Material => name_colour(&p.material),
                ColourBy::Volume => name_colour(&p.logical),
                ColourBy::Random(_) => {
                    random ^= random << 13;
                    random ^= random >> 7;
                    random ^= random << 17;
                    hsv((random % 997) as f64 / 997.0, 0.6, 0.9)
                }
            });
            s.meshes.push(SceneMesh { name: p.path.clone(), logical: p.logical.clone(), material: p.material.clone(), colour, opacity: opts.opacity, mesh, overlap: false });
        }
        Ok(s)
    }

    /// A single solid at the origin (pyg4ometry `addSolid`).
    pub fn add_solid(&mut self, reg: &Registry, solid: &str, opts: MeshOptions) -> Result<()> {
        let mesh = Mesh::from_csg(&Mesher::with_options(reg, opts).solid(solid)?);
        self.meshes.push(SceneMesh { name: solid.into(), logical: String::new(), material: String::new(), colour: name_colour(solid), opacity: 1.0, mesh, overlap: false });
        Ok(())
    }

    /// A boolean solid and, recursively, its constituents placed as in the
    /// boolean (pyg4ometry `addBooleanSolidRecursive`); constituents are
    /// half transparent.
    pub fn add_boolean_solid_recursive(&mut self, reg: &Registry, solid: &str, opts: MeshOptions) -> Result<()> {
        fn walk(s: &mut Scene, reg: &Registry, m: &Mesher, solid: &str, t: Affine, top: bool, depth: usize) -> Result<()> {
            if depth > 64 {
                return Err(Error::Invalid(format!("boolean solid `{solid}` is cyclic")));
            }
            let mesh = Mesh::from_csg(&m.solid(solid)?.transformed(&t));
            s.meshes.push(SceneMesh { name: solid.into(), logical: String::new(), material: String::new(), colour: name_colour(solid), opacity: if top { 1.0 } else { 0.4 }, mesh, overlap: false });
            match &reg.solid(solid)?.kind {
                SolidKind::Boolean { first, second, placement, first_placement, .. } => {
                    walk(s, reg, m, first, t.compose(&reg.placement_transform(first_placement)?), false, depth + 1)?;
                    walk(s, reg, m, second, t.compose(&reg.placement_transform(placement)?), false, depth + 1)?;
                }
                SolidKind::MultiUnion { nodes } => {
                    for n in nodes {
                        walk(s, reg, m, &n.solid, t.compose(&reg.placement_transform(&n.placement)?), false, depth + 1)?;
                    }
                }
                _ => {}
            }
            Ok(())
        }
        let m = Mesher::with_options(reg, opts);
        walk(self, reg, &m, solid, Affine::IDENTITY, true, 0)
    }

    /// Meshes of overlaps found by [`analysis::check_overlaps`] on `root`:
    /// intersections of overlapping daughters and the parts of daughters
    /// outside their mother, in red. Returns the number added.
    pub fn add_overlaps(&mut self, reg: &Registry, root: &str, overlaps: &[Overlap], opts: MeshOptions) -> Result<usize> {
        let m = Mesher::with_options(reg, opts);
        let placed = analysis::flatten(reg, root, None)?;
        let find = |mother: &str, pv: &str| -> Vec<&analysis::PlacedVolume> {
            placed
                .iter()
                .filter(|p| {
                    let parent = p.path.rsplit_once('/').map(|x| x.0).unwrap_or("");
                    let last = p.path.rsplit('/').next().unwrap_or("");
                    let base = last.split('[').next().unwrap_or(last);
                    base == pv && placed.iter().any(|q| q.logical == mother && q.path == parent)
                })
                .collect()
        };
        let mut n = 0;
        for o in overlaps {
            let pieces: Vec<(String, crate::mesh::Csg)> = match &o.kind {
                OverlapKind::Daughters { a, b } => {
                    let mut v = vec![];
                    for pa in find(&o.mother, a) {
                        for pb in find(&o.mother, b) {
                            if pa.path.rsplit_once('/').map(|x| x.0) == pb.path.rsplit_once('/').map(|x| x.0) {
                                v.push((format!("overlap {} {}", pa.path, pb.path), pa.mesh(&m)?.intersect(&pb.mesh(&m)?)));
                            }
                        }
                    }
                    v
                }
                OverlapKind::Protrusion { daughter } => {
                    let mut v = vec![];
                    for pd in find(&o.mother, daughter) {
                        let parent = pd.path.rsplit_once('/').map(|x| x.0).unwrap_or("");
                        if let Some(pm) = placed.iter().find(|q| q.path == parent) {
                            v.push((format!("protrusion {}", pd.path), pd.mesh(&m)?.subtract(&pm.mesh(&m)?)));
                        }
                    }
                    v
                }
                _ => vec![],
            };
            for (name, c) in pieces {
                if c.is_empty() {
                    continue;
                }
                self.meshes.push(SceneMesh { name, logical: String::new(), material: String::new(), colour: [1.0, 0.0, 0.0], opacity: 1.0, mesh: Mesh::from_csg(&c), overlap: true });
                n += 1;
            }
        }
        Ok(n)
    }

    /// One mesh per material (pyg4ometry `UsdViewer(mergeByMaterial=True)`).
    pub fn merged_by_material(&self) -> Scene {
        let mut order: Vec<String> = vec![];
        let mut by: HashMap<String, SceneMesh> = HashMap::new();
        for m in &self.meshes {
            let key = if m.overlap { "overlap".to_string() } else { m.material.clone() };
            match by.get_mut(&key) {
                Some(acc) => acc.mesh.append(&m.mesh),
                None => {
                    order.push(key.clone());
                    by.insert(key.clone(), SceneMesh { name: key.clone(), logical: String::new(), ..m.clone() });
                }
            }
        }
        Scene { meshes: order.into_iter().map(|k| by.remove(&k).unwrap()).collect() }
    }

    pub fn bounding_box(&self) -> Option<(Vec3, Vec3)> {
        self.meshes.iter().filter_map(|m| m.mesh.bounding_box()).reduce(|a, b| (a.0.min(b.0), a.1.max(b.1)))
    }

    /// Intersection of the meshes with a plane (pyg4ometry cutters).
    pub fn cut(&self, plane: &Plane) -> Vec<(String, Vec<Segment>)> {
        self.meshes.iter().map(|m| (m.name.clone(), features::cut(&m.mesh, plane))).filter(|(_, s)| !s.is_empty()).collect()
    }

    fn labelled(&self) -> Vec<LabelledMesh> {
        self.meshes.iter().map(|m| LabelledMesh { name: m.name.clone(), material: m.material.clone(), mesh: m.mesh.clone() }).collect()
    }

    /// Write the scene in the format given by the file extension (see
    /// [`Scene::FORMATS`]).
    pub fn write(&self, path: impl AsRef<Path>) -> Result<()> {
        let path = path.as_ref();
        let ext = path.extension().and_then(|e| e.to_str()).unwrap_or("");
        if !Self::FORMATS.contains(&ext.to_ascii_lowercase().as_str()) {
            return Err(Error::Invalid(format!("unknown format: {}", path.display())));
        }
        std::fs::write(path, self.encode(ext, 1.0)?)?;
        Ok(())
    }

    /// The formats [`Scene::encode`] and [`Scene::write`] know: `gltf` /
    /// `gl` (glTF, JSON with embedded buffer), `glb`, `obj`, `wrl` /
    /// `vrml`, `vtp`, `vtk`, `ply`, `stl` (ASCII, all meshes as one solid),
    /// `usd` / `usda`, `usdz` and `html`.
    pub const FORMATS: &'static [&'static str] =
        &["gltf", "gl", "glb", "obj", "wrl", "vrml", "vtp", "vtk", "ply", "stl", "usd", "usda", "usdz", "html", "htm"];

    /// The scene as the bytes of a file in `format`, one of
    /// [`Scene::FORMATS`] (any case). `scale` multiplies the positions of
    /// glTF and HTML output (pyg4ometry `gltfScale`).
    pub fn encode(&self, format: &str, scale: f64) -> Result<Vec<u8>> {
        Ok(match format.to_ascii_lowercase().as_str() {
            "gltf" | "gl" => self.gltf(scale).into_bytes(),
            "glb" => self.glb(scale),
            "wrl" | "vrml" => self.vrml().into_bytes(),
            "vtp" => self.vtp().into_bytes(),
            "usd" | "usda" => self.usda().into_bytes(),
            "usdz" => self.usdz(),
            "html" | "htm" => self.html(scale).into_bytes(),
            f @ ("obj" | "ply" | "vtk" | "stl") => {
                let mut out = Vec::new();
                crate::mesh::write_meshes_to(&mut out, crate::mesh::MeshFormat::from_name(f).unwrap(), &self.labelled())?;
                out
            }
            _ => return Err(Error::Invalid(format!("unknown format: {format}"))),
        })
    }

    // ---------------------------------------------------------------- glTF

    /// glTF 2.0 document (JSON, buffer embedded as a data URI). Positions
    /// are multiplied by `scale` (pyg4ometry `gltfScale`).
    pub fn gltf(&self, scale: f64) -> String {
        let (json, bin) = self.gltf_parts(scale, true);
        let _ = bin;
        json
    }

    /// Binary glTF (`.glb`).
    pub fn glb(&self, scale: f64) -> Vec<u8> {
        let (json, mut bin) = self.gltf_parts(scale, false);
        let mut j = json.into_bytes();
        while j.len() % 4 != 0 {
            j.push(b' ');
        }
        while bin.len() % 4 != 0 {
            bin.push(0);
        }
        let total = 12 + 8 + j.len() + 8 + bin.len();
        let mut out = Vec::with_capacity(total);
        out.extend_from_slice(b"glTF");
        out.extend_from_slice(&2u32.to_le_bytes());
        out.extend_from_slice(&(total as u32).to_le_bytes());
        out.extend_from_slice(&(j.len() as u32).to_le_bytes());
        out.extend_from_slice(b"JSON");
        out.extend_from_slice(&j);
        out.extend_from_slice(&(bin.len() as u32).to_le_bytes());
        out.extend_from_slice(b"BIN\0");
        out.extend_from_slice(&bin);
        out
    }

    fn gltf_parts(&self, scale: f64, embed: bool) -> (String, Vec<u8>) {
        let mut bin: Vec<u8> = Vec::new();
        let (mut meshes, mut nodes, mut accessors, mut views, mut materials) = (vec![], vec![], vec![], vec![], vec![]);
        let mut mat_index: HashMap<String, usize> = HashMap::new();
        for m in &self.meshes {
            if m.mesh.triangles.is_empty() {
                continue;
            }
            let key = format!("{}{}{}", hex(m.colour), m.opacity, m.overlap);
            let mi = *mat_index.entry(key).or_insert_with(|| {
                materials.push(format!(
                    r#"{{"name":{},"pbrMetallicRoughness":{{"baseColorFactor":[{},{},{},{}],"metallicFactor":0.1,"roughnessFactor":0.8}},"doubleSided":true{}}}"#,
                    json_str(if m.material.is_empty() { &m.name } else { &m.material }),
                    m.colour[0],
                    m.colour[1],
                    m.colour[2],
                    m.opacity,
                    if m.opacity < 1.0 { r#","alphaMode":"BLEND""# } else { "" }
                ));
                materials.len() - 1
            });
            // positions (float32), flat shading: unshared vertices per triangle
            let start = bin.len();
            let (mut lo, mut hi) = ([f32::MAX; 3], [f32::MIN; 3]);
            for t in &m.mesh.triangles {
                for &i in t {
                    let p = m.mesh.vertices[i] * scale;
                    for (k, c) in [p.x as f32, p.y as f32, p.z as f32].into_iter().enumerate() {
                        lo[k] = lo[k].min(c);
                        hi[k] = hi[k].max(c);
                        bin.extend_from_slice(&c.to_le_bytes());
                    }
                }
            }
            let count = m.mesh.triangles.len() * 3;
            views.push(format!(r#"{{"buffer":0,"byteOffset":{start},"byteLength":{},"target":34962}}"#, bin.len() - start));
            accessors.push(format!(
                r#"{{"bufferView":{},"componentType":5126,"count":{count},"type":"VEC3","min":[{},{},{}],"max":[{},{},{}]}}"#,
                views.len() - 1,
                lo[0],
                lo[1],
                lo[2],
                hi[0],
                hi[1],
                hi[2]
            ));
            // normals
            let start = bin.len();
            for t in &m.mesh.triangles {
                let [a, b, c] = t.map(|i| m.mesh.vertices[i]);
                let n = (b - a).cross(c - a);
                let n = if n.length() > 0.0 { n * (1.0 / n.length()) } else { v3(0.0, 0.0, 1.0) };
                for _ in 0..3 {
                    for c in [n.x as f32, n.y as f32, n.z as f32] {
                        bin.extend_from_slice(&c.to_le_bytes());
                    }
                }
            }
            views.push(format!(r#"{{"buffer":0,"byteOffset":{start},"byteLength":{},"target":34962}}"#, bin.len() - start));
            accessors.push(format!(r#"{{"bufferView":{},"componentType":5126,"count":{count},"type":"VEC3"}}"#, views.len() - 1));
            let (pa, na) = (accessors.len() - 2, accessors.len() - 1);
            meshes.push(format!(r#"{{"name":{},"primitives":[{{"attributes":{{"POSITION":{pa},"NORMAL":{na}}},"material":{mi},"mode":4}}]}}"#, json_str(&m.name)));
            nodes.push(format!(r#"{{"name":{},"mesh":{}}}"#, json_str(&m.name), meshes.len() - 1));
        }
        let uri = if embed { format!(r#","uri":"data:application/octet-stream;base64,{}""#, base64(&bin)) } else { String::new() };
        let roots: Vec<String> = (0..nodes.len()).map(|i| i.to_string()).collect();
        let json = format!(
            r#"{{"asset":{{"version":"2.0","generator":"rsg4ometry"}},"scene":0,"scenes":[{{"nodes":[{}]}}],"nodes":[{}],"meshes":[{}],"materials":[{}],"accessors":[{}],"bufferViews":[{}],"buffers":[{{"byteLength":{}{uri}}}]}}"#,
            roots.join(","),
            nodes.join(","),
            meshes.join(","),
            materials.join(","),
            accessors.join(","),
            views.join(","),
            bin.len()
        );
        (json, bin)
    }

    // ---------------------------------------------------------------- VRML

    /// VRML 2.0 scene.
    pub fn vrml(&self) -> String {
        let mut s = String::from("#VRML V2.0 utf8\n");
        for m in &self.meshes {
            let _ = writeln!(s, "# {}", m.name.replace('\n', " "));
            let _ = writeln!(
                s,
                "Shape {{\n appearance Appearance {{ material Material {{ diffuseColor {} {} {} transparency {} }} }}\n geometry IndexedFaceSet {{\n  solid FALSE\n  coord Coordinate {{ point [",
                m.colour[0],
                m.colour[1],
                m.colour[2],
                1.0 - m.opacity
            );
            for v in &m.mesh.vertices {
                let _ = writeln!(s, "   {} {} {},", v.x, v.y, v.z);
            }
            s.push_str("  ] }\n  coordIndex [\n");
            for t in &m.mesh.triangles {
                let _ = writeln!(s, "   {}, {}, {}, -1,", t[0], t[1], t[2]);
            }
            s.push_str("  ]\n }\n}\n");
        }
        s
    }

    // ---------------------------------------------------------------- VTP

    /// VTK XML poly data (ASCII), one piece per mesh, with a colour array.
    pub fn vtp(&self) -> String {
        let mut s = String::from("<?xml version=\"1.0\"?>\n<VTKFile type=\"PolyData\" version=\"1.0\" byte_order=\"LittleEndian\">\n<PolyData>\n");
        for m in &self.meshes {
            let (nv, nt) = (m.mesh.vertices.len(), m.mesh.triangles.len());
            let _ = writeln!(s, "<Piece NumberOfPoints=\"{nv}\" NumberOfVerts=\"0\" NumberOfLines=\"0\" NumberOfStrips=\"0\" NumberOfPolys=\"{nt}\">");
            s.push_str("<CellData Scalars=\"colour\"><DataArray type=\"UInt8\" Name=\"colour\" NumberOfComponents=\"3\" format=\"ascii\">\n");
            let c = m.colour.map(|x| (x.clamp(0.0, 1.0) * 255.0).round() as u8);
            for _ in 0..nt {
                let _ = write!(s, "{} {} {} ", c[0], c[1], c[2]);
            }
            s.push_str("\n</DataArray></CellData>\n<Points><DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">\n");
            for v in &m.mesh.vertices {
                let _ = write!(s, "{} {} {} ", v.x, v.y, v.z);
            }
            s.push_str("\n</DataArray></Points>\n<Polys><DataArray type=\"Int64\" Name=\"connectivity\" format=\"ascii\">\n");
            for t in &m.mesh.triangles {
                let _ = write!(s, "{} {} {} ", t[0], t[1], t[2]);
            }
            s.push_str("\n</DataArray><DataArray type=\"Int64\" Name=\"offsets\" format=\"ascii\">\n");
            for i in 0..nt {
                let _ = write!(s, "{} ", 3 * (i + 1));
            }
            s.push_str("\n</DataArray></Polys>\n</Piece>\n");
        }
        s.push_str("</PolyData>\n</VTKFile>\n");
        s
    }

    // ---------------------------------------------------------------- USD

    /// USD ASCII layer: one root `World` (the default prim) holding one
    /// mesh per scene mesh and the materials, in metres with z up.
    pub fn usda(&self) -> String {
        let mut s = String::from("#usda 1.0\n(\n    defaultPrim = \"World\"\n    metersPerUnit = 1\n    upAxis = \"Z\"\n    doc = \"rsg4ometry\"\n)\n\ndef Xform \"World\" (\n    kind = \"assembly\"\n)\n{\n");
        let mut used: HashMap<String, usize> = HashMap::new();
        let mut ident = |base: &str| -> String {
            let mut b: String = base.chars().map(|c| if c.is_ascii_alphanumeric() { c } else { '_' }).collect();
            if b.is_empty() || b.starts_with(|c: char| c.is_ascii_digit()) {
                b.insert(0, '_');
            }
            let k = used.entry(b.clone()).or_insert(0);
            *k += 1;
            if *k == 1 { b } else { format!("{b}_{}", *k - 1) }
        };
        let mut mats: Vec<(String, Rgb, f64)> = vec![];
        let mut mat_of: HashMap<String, String> = HashMap::new();
        let mut body = String::new();
        for m in &self.meshes {
            let key = format!("{}|{}|{}", m.material, hex(m.colour), m.opacity);
            let mname = match mat_of.get(&key) {
                Some(n) => n.clone(),
                None => {
                    let n = ident(&format!("M_{}", if m.material.is_empty() { hex(m.colour) } else { m.material.clone() }));
                    mats.push((n.clone(), m.colour, m.opacity));
                    mat_of.insert(key, n.clone());
                    n
                }
            };
            let pts: Vec<String> = m.mesh.vertices.iter().map(|v| format!("({}, {}, {})", v.x / 1000.0, v.y / 1000.0, v.z / 1000.0)).collect();
            let idx: Vec<String> = m.mesh.triangles.iter().flat_map(|t| t.iter().map(|i| i.to_string())).collect();
            let _ = write!(
                body,
                "    def Mesh \"{}\" (\n        prepend apiSchemas = [\"MaterialBindingAPI\"]\n    )\n    {{\n        uniform token subdivisionScheme = \"none\"\n        int[] faceVertexCounts = [{}]\n        int[] faceVertexIndices = [{}]\n        point3f[] points = [{}]\n        color3f[] primvars:displayColor = [({}, {}, {})]\n        rel material:binding = </World/Materials/{mname}>\n        custom string rsg4ometry:path = {}\n    }}\n\n",
                ident(&m.name),
                vec!["3"; m.mesh.triangles.len()].join(", "),
                idx.join(", "),
                pts.join(", "),
                m.colour[0],
                m.colour[1],
                m.colour[2],
                json_str(&m.name)
            );
        }
        s.push_str(&body);
        s.push_str("    def Scope \"Materials\"\n    {\n");
        for (n, c, o) in mats {
            let _ = write!(
                s,
                "        def Material \"{n}\"\n        {{\n            token outputs:surface.connect = </World/Materials/{n}/Surface.outputs:surface>\n            def Shader \"Surface\"\n            {{\n                uniform token info:id = \"UsdPreviewSurface\"\n                color3f inputs:diffuseColor = ({}, {}, {})\n                float inputs:opacity = {o}\n                token outputs:surface\n            }}\n        }}\n",
                c[0], c[1], c[2]
            );
        }
        s.push_str("    }\n}\n");
        s
    }

    /// USDZ package: an uncompressed zip whose first (and only) file is
    /// the ASCII layer, with its data aligned to 64 bytes.
    pub fn usdz(&self) -> Vec<u8> {
        zip_stored(&[("scene.usda", self.usda().into_bytes())], 64)
    }

    // ---------------------------------------------------------------- HTML

    /// A self-contained HTML page showing the scene with three.js (loaded
    /// from a CDN) and the glTF embedded.
    pub fn html(&self, scale: f64) -> String {
        let gltf = self.gltf(scale);
        let (lo, hi) = self.bounding_box().unwrap_or((v3(-1.0, -1.0, -1.0), v3(1.0, 1.0, 1.0)));
        let (c, size) = ((lo + hi) * (0.5 * scale), (hi - lo).length() * scale);
        format!(
            r#"<!DOCTYPE html>
<html><head><meta charset="utf-8"><title>rsg4ometry</title>
<style>html,body{{margin:0;height:100%;overflow:hidden;background:#20242a}}</style>
<script type="importmap">{{"imports":{{"three":"https://unpkg.com/three@0.160.0/build/three.module.js","three/addons/":"https://unpkg.com/three@0.160.0/examples/jsm/"}}}}</script>
</head><body>
<script type="module">
import * as THREE from "three";
import {{ OrbitControls }} from "three/addons/controls/OrbitControls.js";
import {{ GLTFLoader }} from "three/addons/loaders/GLTFLoader.js";
const gltf = {gltf};
const renderer = new THREE.WebGLRenderer({{antialias: true}});
renderer.setSize(innerWidth, innerHeight);
document.body.appendChild(renderer.domElement);
const scene = new THREE.Scene();
scene.add(new THREE.AmbientLight(0xffffff, 0.6));
const light = new THREE.DirectionalLight(0xffffff, 0.9); light.position.set(1, 2, 3); scene.add(light);
const camera = new THREE.PerspectiveCamera(45, innerWidth / innerHeight, {near}, {far});
camera.up.set(0, 0, 1);
camera.position.set({cx} + {size}, {cy} + {size}, {cz} + {size});
const controls = new OrbitControls(camera, renderer.domElement);
controls.target.set({cx}, {cy}, {cz});
new GLTFLoader().parse(JSON.stringify(gltf), "", g => scene.add(g.scene));
addEventListener("resize", () => {{ camera.aspect = innerWidth / innerHeight; camera.updateProjectionMatrix(); renderer.setSize(innerWidth, innerHeight); }});
renderer.setAnimationLoop(() => {{ controls.update(); renderer.render(scene, camera); }});
</script></body></html>
"#,
            near = size * 1e-3,
            far = size * 100.0,
            cx = c.x,
            cy = c.y,
            cz = c.z,
        )
    }
}

/// Write plane-cut segments (from [`Scene::cut`]) as VTK XML poly data
/// lines (pyg4ometry `exportCutter`, CLI `--planeCutterOutput`).
pub fn write_cut_vtp(path: impl AsRef<Path>, cuts: &[(String, Vec<Segment>)]) -> Result<()> {
    std::fs::write(path, cut_vtp(cuts))?;
    Ok(())
}

/// Text of [`write_cut_vtp`].
pub fn cut_vtp(cuts: &[(String, Vec<Segment>)]) -> String {
    let segs: Vec<&Segment> = cuts.iter().flat_map(|(_, s)| s).collect();
    let mut s = String::from("<?xml version=\"1.0\"?>\n<VTKFile type=\"PolyData\" version=\"1.0\" byte_order=\"LittleEndian\">\n<PolyData>\n");
    let _ = writeln!(s, "<Piece NumberOfPoints=\"{}\" NumberOfVerts=\"0\" NumberOfLines=\"{}\" NumberOfStrips=\"0\" NumberOfPolys=\"0\">", 2 * segs.len(), segs.len());
    s.push_str("<Points><DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">\n");
    for g in &segs {
        for p in g.iter() {
            let _ = write!(s, "{} {} {} ", p.x, p.y, p.z);
        }
    }
    s.push_str("\n</DataArray></Points>\n<Lines><DataArray type=\"Int64\" Name=\"connectivity\" format=\"ascii\">\n");
    for i in 0..segs.len() {
        let _ = write!(s, "{} {} ", 2 * i, 2 * i + 1);
    }
    s.push_str("\n</DataArray><DataArray type=\"Int64\" Name=\"offsets\" format=\"ascii\">\n");
    for i in 0..segs.len() {
        let _ = write!(s, "{} ", 2 * (i + 1));
    }
    s.push_str("\n</DataArray></Lines>\n</Piece>\n</PolyData>\n</VTKFile>\n");
    s
}

/// pyg4ometry `RenderWriter`: in `dir`, one OBJ file per logical volume
/// (meshed in its own frame) and `instances.json` listing every placed
/// volume with its logical volume, material, colour and 4x4 transform
/// (row-major, mm), for rendering tools that instance meshes.
pub fn write_render(reg: &Registry, root: &str, dir: impl AsRef<Path>, opts: MeshOptions) -> Result<()> {
    let dir = dir.as_ref();
    std::fs::create_dir_all(dir)?;
    let m = Mesher::with_options(reg, opts);
    let mut written: HashMap<String, String> = HashMap::new();
    let mut inst = vec![];
    for p in analysis::flatten(reg, root, None)? {
        if p.depth == 0 {
            continue;
        }
        let file = match written.get(&p.logical) {
            Some(f) => f.clone(),
            None => {
                let f = format!("{}.obj", p.logical.chars().map(|c| if c.is_ascii_alphanumeric() || c == '_' || c == '-' { c } else { '_' }).collect::<String>());
                let mesh = Mesh::from_csg(&p.mesh(&m)?.transformed(&p.transform.inverse()));
                crate::mesh::write_meshes(dir.join(&f), &[LabelledMesh { name: p.logical.clone(), material: p.material.clone(), mesh }])?;
                written.insert(p.logical.clone(), f.clone());
                f
            }
        };
        let t = &p.transform;
        let mm = t.m.m;
        let colour = reg.logical_volumes.get(&p.logical).and_then(lv_colour).unwrap_or_else(|| name_colour(&p.material));
        inst.push(format!(
            r#"{{"path":{},"logical":{},"material":{},"mesh":{},"colour":[{},{},{}],"transform":[[{},{},{},{}],[{},{},{},{}],[{},{},{},{}],[0,0,0,1]]}}"#,
            json_str(&p.path),
            json_str(&p.logical),
            json_str(&p.material),
            json_str(&file),
            colour[0],
            colour[1],
            colour[2],
            mm[0][0],
            mm[0][1],
            mm[0][2],
            t.t.x,
            mm[1][0],
            mm[1][1],
            mm[1][2],
            t.t.y,
            mm[2][0],
            mm[2][1],
            mm[2][2],
            t.t.z
        ));
    }
    std::fs::write(dir.join("instances.json"), format!("[\n{}\n]\n", inst.join(",\n")))?;
    Ok(())
}

/// Axis-aligned box of a scene, for cameras and axes.
pub fn scene_aabb(s: &Scene) -> Option<Aabb> {
    s.bounding_box().map(|(lo, hi)| Aabb::new(lo, hi))
}

// -------------------------------------------------------------------- helpers

fn json_str(s: &str) -> String {
    let mut o = String::from("\"");
    for c in s.chars() {
        match c {
            '"' => o.push_str("\\\""),
            '\\' => o.push_str("\\\\"),
            '\n' => o.push_str("\\n"),
            c if (c as u32) < 0x20 => {
                let _ = write!(o, "\\u{:04x}", c as u32);
            }
            c => o.push(c),
        }
    }
    o.push('"');
    o
}

fn base64(data: &[u8]) -> String {
    const T: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut s = String::with_capacity(data.len().div_ceil(3) * 4);
    for c in data.chunks(3) {
        let b = [c[0], *c.get(1).unwrap_or(&0), *c.get(2).unwrap_or(&0)];
        let n = (b[0] as u32) << 16 | (b[1] as u32) << 8 | b[2] as u32;
        for i in 0..4 {
            if i <= c.len() {
                s.push(T[(n >> (18 - 6 * i) & 63) as usize] as char);
            } else {
                s.push('=');
            }
        }
    }
    s
}

fn crc32(data: &[u8]) -> u32 {
    let mut table = [0u32; 256];
    for (i, e) in table.iter_mut().enumerate() {
        let mut c = i as u32;
        for _ in 0..8 {
            c = if c & 1 != 0 { 0xEDB88320 ^ (c >> 1) } else { c >> 1 };
        }
        *e = c;
    }
    !data.iter().fold(!0u32, |c, &b| table[((c ^ b as u32) & 0xff) as usize] ^ (c >> 8))
}

/// A zip archive of uncompressed files whose data start at multiples of
/// `align` bytes (padding in the local header's extra field), as USDZ
/// requires.
fn zip_stored(files: &[(&str, Vec<u8>)], align: usize) -> Vec<u8> {
    let mut out = Vec::new();
    let mut central = Vec::new();
    for (name, data) in files {
        let offset = out.len();
        let crc = crc32(data);
        let header = 30 + name.len();
        let pad = (align - (offset + header + 4) % align) % align;
        let extra = 4 + pad;
        let le16 = |v: usize| (v as u16).to_le_bytes();
        let le32 = |v: usize| (v as u32).to_le_bytes();
        out.extend_from_slice(&0x04034b50u32.to_le_bytes());
        out.extend_from_slice(&le16(20));
        out.extend_from_slice(&le16(0)); // flags
        out.extend_from_slice(&le16(0)); // stored
        out.extend_from_slice(&le16(0)); // time
        out.extend_from_slice(&le16(0x21)); // date 1980-01-01
        out.extend_from_slice(&crc.to_le_bytes());
        out.extend_from_slice(&le32(data.len()));
        out.extend_from_slice(&le32(data.len()));
        out.extend_from_slice(&le16(name.len()));
        out.extend_from_slice(&le16(extra));
        out.extend_from_slice(name.as_bytes());
        out.extend_from_slice(&0x1986u16.to_le_bytes()); // padding extra field id
        out.extend_from_slice(&le16(pad));
        out.extend(std::iter::repeat_n(0u8, pad));
        out.extend_from_slice(data);
        central.extend_from_slice(&0x02014b50u32.to_le_bytes());
        central.extend_from_slice(&le16(20));
        central.extend_from_slice(&le16(20));
        central.extend_from_slice(&le16(0));
        central.extend_from_slice(&le16(0));
        central.extend_from_slice(&le16(0));
        central.extend_from_slice(&le16(0x21));
        central.extend_from_slice(&crc.to_le_bytes());
        central.extend_from_slice(&le32(data.len()));
        central.extend_from_slice(&le32(data.len()));
        central.extend_from_slice(&le16(name.len()));
        central.extend_from_slice(&le16(0)); // extra
        central.extend_from_slice(&le16(0)); // comment
        central.extend_from_slice(&le16(0)); // disk
        central.extend_from_slice(&le16(0)); // internal attributes
        central.extend_from_slice(&le32(0)); // external attributes
        central.extend_from_slice(&le32(offset));
        central.extend_from_slice(name.as_bytes());
    }
    let cd_offset = out.len();
    out.extend_from_slice(&central);
    out.extend_from_slice(&0x06054b50u32.to_le_bytes());
    out.extend_from_slice(&[0, 0, 0, 0]);
    out.extend_from_slice(&(files.len() as u16).to_le_bytes());
    out.extend_from_slice(&(files.len() as u16).to_le_bytes());
    out.extend_from_slice(&(central.len() as u32).to_le_bytes());
    out.extend_from_slice(&(cd_offset as u32).to_le_bytes());
    out.extend_from_slice(&[0, 0]);
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn base64_and_crc() {
        assert_eq!(base64(b"Man"), "TWFu");
        assert_eq!(base64(b"Ma"), "TWE=");
        assert_eq!(base64(b"M"), "TQ==");
        assert_eq!(crc32(b"123456789"), 0xCBF43926);
    }

    #[test]
    fn colours() {
        assert_eq!(parse_colour("f5ee2f").unwrap(), [245.0 / 255.0, 238.0 / 255.0, 47.0 / 255.0]);
        assert_eq!(parse_colour("0.5, 0.25 1").unwrap(), [0.5, 0.25, 1.0]);
        assert!(parse_colour("2 0 0").is_err() && parse_colour("xyz").is_err());
        assert_eq!(hex(parse_colour("#f5ee2f").unwrap()), "f5ee2f");
    }
}
