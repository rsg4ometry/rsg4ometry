//! pyg4ometry-compatible command line (`pyg4ometry -i file ...`).
//!
//! [`main`] takes the arguments (without the program name) and returns an
//! error instead of exiting, so that it can be tested (pyg4ometry's
//! `cli.main(args, testing=True)`); the `rsg4ometry` binary turns the
//! errors into messages and exit codes.

use crate::analysis::{self, OverlapOptions};
use crate::error::Error;
use crate::features::Plane;
use crate::math::{v3, Vec3};
use crate::mesh::MeshOptions;
use crate::registry::Registry;
use crate::visualisation::{self, Scene, SceneOptions};
use crate::{compare, convert, gdml};
use std::fmt;
use std::path::{Path, PathBuf};

pub const USAGE: &str = "\
usage: rsg4ometry -i FILE [options]

  -h, --help                   show this help and exit
      --version                print the version and exit
  -i, --file FILE              input file (gdml, inp, mcnp, stl, step/stp, root)
  -a, --analysis               geometry information
  -b, --bounding               bounding box of the world volume
  -c, --checkoverlaps          check for overlaps (exit status 1 if any)
  -C, --clip X,Y,Z             clip the geometry to a box (full lengths, mm)
  -r, --rotation X,Y,Z         rotation (Tait-Bryan, rad) of the clip box
  -t, --translation X,Y,Z      translation (mm) of the clip box
  -d, --compare FILE           compare the geometry with another file
  -e, --append FILE            append the world of another file
  -f, --feature PQ,C           feature extraction: edge loops with plane quality
                               below PQ and circumference above C (mm)
  -F, --featureExtractOutput FILE  write the features (.dat), all without -f
  -I, --info reg|tree|instances  registry summary, volume tree or instances
  -l, --logical NAME           use logical volume NAME as the world
  -m, --material MAP           material substitution: {\"lv\":\"mat\",...} (quotes
                               and braces optional), or MAT for the -x volume
  -n, --nullmesh               check for solids with null meshes
  -o, --output FILE            write: gdml, inp, gl/gltf/glb, html, usd/usda/usdz,
                               stl, obj, ply, vtk, vtp, wrl/vrml, step/stp, mcnp
  -p, --planeCutter O,N        plane through O (3) with normal N (3) to cut
  -P, --planeCutterOutput FILE output of the plane cut (VTK XML poly data)
  -s, --solid TYPE,A=V,...     solid substitution for the -x volume: GDML type
                               (box, tube, ...) or pyg4ometry class (Box, Tubs,
                               ...) and GDML attributes, plus name, lunit and
                               aunit; -r / -t place it relative to the
                               volume's daughters (pyg4ometry replaceSolid)
  -x, --exchange NAME          logical volume for -s / -m
  -S, --gltfScale S            scale of glTF / HTML output
  -v, --view                   view the geometry (writes nothing: no window)
  -V, --verbose                verbose output
  -z, --citation               print the citation and exit
";

pub const CITATION: &str = "\
rsg4ometry is a Rust port of pyg4ometry. Please cite pyg4ometry:
@article{Walker_2022,
  title   = {pyg4ometry: A Python library for the creation of Monte Carlo radiation transport physical geometries},
  author  = {Walker, S.D. and Abramov, A. and Nevay, L.J. and Shields, W. and Boogert, S.T.},
  journal = {Computer Physics Communications},
  volume  = {272},
  pages   = {108228},
  year    = {2022},
  doi     = {10.1016/j.cpc.2021.108228}
}
";

/// Why [`main`] stopped.
#[derive(Debug)]
pub enum CliError {
    /// Help was asked for (`-h`); the text is [`USAGE`].
    Help,
    /// Stop with this exit code: 0 after the citation or version; 1 without
    /// an input, or when `-c` found overlaps (after every other step has
    /// run).
    Exit(i32),
    /// Bad or inconsistent options.
    Usage(String),
    /// The input file does not exist.
    NotFound(String),
    /// A file format that cannot be read or written.
    UnknownFormat(String),
    /// An option that is not implemented (as in pyg4ometry).
    NotImplemented(String),
    /// A failure of the operation itself.
    Geometry(Error),
}

impl fmt::Display for CliError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            CliError::Help => write!(f, "{USAGE}"),
            CliError::Exit(c) => write!(f, "exit {c}"),
            CliError::Usage(m) => write!(f, "rsg4ometry> {m}"),
            CliError::NotFound(p) => write!(f, "rsg4ometry> input file `{p}` not found"),
            CliError::UnknownFormat(p) => write!(f, "rsg4ometry> unknown format: {p}"),
            CliError::NotImplemented(m) => write!(f, "rsg4ometry> not implemented: {m}"),
            CliError::Geometry(e) => write!(f, "rsg4ometry> {e}"),
        }
    }
}

impl std::error::Error for CliError {}

impl From<Error> for CliError {
    fn from(e: Error) -> Self {
        CliError::Geometry(e)
    }
}

type Result<T> = std::result::Result<T, CliError>;

/// Parsed options.
#[derive(Debug, Default)]
struct Options {
    input: Option<String>,
    analysis: bool,
    bounding: bool,
    check_overlaps: bool,
    clip: Option<String>,
    rotation: Option<String>,
    translation: Option<String>,
    compare: Option<String>,
    append: Option<String>,
    feature: Option<String>,
    feature_output: Option<String>,
    info: Option<String>,
    logical: Option<String>,
    material: Option<String>,
    null_mesh: bool,
    output: Option<String>,
    plane_cutter: Option<String>,
    plane_cutter_output: Option<String>,
    solid: Option<String>,
    exchange: Option<String>,
    gltf_scale: Option<String>,
    view: bool,
    verbose: bool,
    citation: bool,
    version: bool,
}

fn parse(args: &[String]) -> Result<Options> {
    let mut o = Options::default();
    let mut i = 0;
    while i < args.len() {
        let a = args[i].as_str();
        let (key, inline) = match a.split_once('=') {
            Some((k, v)) if k.starts_with("--") => (k, Some(v.to_string())),
            _ => (a, None),
        };
        let mut value = || -> Result<String> {
            if let Some(v) = &inline {
                return Ok(v.clone());
            }
            i += 1;
            args.get(i).cloned().ok_or_else(|| CliError::Usage(format!("{key} needs a value")))
        };
        match key {
            "-h" | "--help" => return Err(CliError::Help),
            "-i" | "--file" | "--input" => o.input = Some(value()?),
            "-a" | "--analysis" => o.analysis = true,
            "-b" | "--bounding" => o.bounding = true,
            "-c" | "--checkoverlaps" => o.check_overlaps = true,
            "-C" | "--clip" => o.clip = Some(value()?),
            "-r" | "--rotation" => o.rotation = Some(value()?),
            "-t" | "--translation" => o.translation = Some(value()?),
            "-d" | "--compare" => o.compare = Some(value()?),
            "-e" | "--append" => o.append = Some(value()?),
            "-f" | "--feature" => o.feature = Some(value()?),
            "-F" | "--featureExtractOutput" => o.feature_output = Some(value()?),
            "-I" | "--info" => o.info = Some(value()?),
            "-l" | "--logical" => o.logical = Some(value()?),
            "-m" | "--material" => o.material = Some(value()?),
            "-n" | "--nullmesh" => o.null_mesh = true,
            "-o" | "--output" => o.output = Some(value()?),
            "-p" | "--planeCutter" => o.plane_cutter = Some(value()?),
            "-P" | "--planeCutterOutput" => o.plane_cutter_output = Some(value()?),
            "-s" | "--solid" => o.solid = Some(value()?),
            "-x" | "--exchange" => o.exchange = Some(value()?),
            "-S" | "--gltfScale" => o.gltf_scale = Some(value()?),
            "-v" | "--view" => o.view = true,
            "-V" | "--verbose" => o.verbose = true,
            "-z" | "--citation" => o.citation = true,
            "--version" => o.version = true,
            _ => return Err(CliError::Usage(format!("unknown option `{a}` (-h for help)"))),
        }
        i += 1;
    }
    Ok(o)
}

/// Comma-separated expressions (e.g. `0,pi/6,0`), `n` of them.
fn numbers(s: &str, n: usize, what: &str) -> Result<Vec<f64>> {
    let ctx = Registry::new();
    let v: Vec<f64> = s
        .split(',')
        .map(|x| ctx.eval(&crate::expr::Expr::new(x.trim())).map_err(|e| CliError::Usage(format!("{what}: `{x}`: {e}"))))
        .collect::<Result<_>>()?;
    if v.len() != n {
        return Err(CliError::Usage(format!("{what} needs {n} comma-separated values: `{s}`")));
    }
    Ok(v)
}

fn vec3(s: &Option<String>, what: &str) -> Result<Vec3> {
    match s {
        Some(s) => {
            let v = numbers(s, 3, what)?;
            Ok(v3(v[0], v[1], v[2]))
        }
        None => Ok(Vec3::ZERO),
    }
}

/// The pyg4ometry test data directory, for `g4edgetestdata/...` paths:
/// `RSG4OMETRY_TESTDATA` (or `./testdata`) followed by `data`.
fn testdata_dir() -> Option<PathBuf> {
    let candidates = [
        std::env::var("RSG4OMETRY_TESTDATA").ok().map(PathBuf::from),
        Some(PathBuf::from("testdata")),
        Some(Path::new(env!("CARGO_MANIFEST_DIR")).join("testdata")),
    ];
    candidates.into_iter().flatten().map(|b| b.join("data")).find(|d| d.is_dir())
}

/// Resolve an input path (`g4edgetestdata/` prefix: the test data).
fn resolve(path: &str) -> Result<PathBuf> {
    let p = PathBuf::from(path);
    if p.exists() {
        return Ok(p);
    }
    if let Some(rest) = path.strip_prefix("g4edgetestdata/")
        && let Some(d) = testdata_dir()
        && d.join(rest).exists()
    {
        return Ok(d.join(rest));
    }
    Err(CliError::NotFound(path.into()))
}

fn extension(path: &Path) -> String {
    path.extension().and_then(|e| e.to_str()).unwrap_or("").to_ascii_lowercase()
}

/// Load a geometry file by its extension.
pub fn load(path: &str, verbose: bool) -> Result<Registry> {
    let p = resolve(path)?;
    let warn = |w: &[String]| {
        if verbose {
            w.iter().for_each(|w| eprintln!("warning: {w}"));
        }
    };
    let reg = match extension(&p).as_str() {
        "gdml" | "xml" => gdml::read_file(&p)?,
        "inp" => {
            let f = crate::fluka::read_file(&p)?;
            let c = crate::fluka::to_geant4(&f, &Default::default())?;
            warn(&c.warnings);
            c.model
        }
        "mcnp" | "i" => {
            let m = crate::mcnp::read_file(&p)?;
            let c = crate::mcnp::to_geant4(&m, &Default::default())?;
            warn(&c.warnings);
            c.model
        }
        "stl" => {
            let stem = p.file_stem().and_then(|s| s.to_str()).unwrap_or("stl");
            convert::stl_to_registry(&p, stem, "G4_Galactic", 10.0)?
        }
        "step" | "stp" => {
            let c = crate::step::read_file(&p, &Default::default())?;
            warn(&c.warnings);
            c.model
        }
        "root" => {
            let c = crate::root::read_file(&p, &Default::default())?;
            warn(&c.warnings);
            c.model
        }
        _ => return Err(CliError::UnknownFormat(path.into())),
    };
    Ok(reg)
}

/// Write the geometry (or a scene of it) by the extension of `out`.
fn write_output(reg: &Registry, out: &str, gltf_scale: f64) -> Result<()> {
    let p = Path::new(out);
    let world = reg.world_volume()?.to_string();
    let scene = || Scene::from_registry(reg, &world, &SceneOptions::default());
    match extension(p).as_str() {
        "gdml" => gdml::write_file(reg, p)?,
        "inp" => {
            let c = crate::fluka::from_geant4(reg, &Default::default())?;
            crate::fluka::write_file(&c.model, p)?;
        }
        "mcnp" => {
            let c = crate::mcnp::from_geant4(reg, &Default::default())?;
            crate::mcnp::write_file(&c.model, p)?;
        }
        "step" | "stp" => crate::step::write_file(reg, p, MeshOptions::default())?,
        "gl" | "gltf" => std::fs::write(p, scene()?.gltf(gltf_scale)).map_err(Error::from)?,
        "glb" => std::fs::write(p, scene()?.glb(gltf_scale)).map_err(Error::from)?,
        "html" | "htm" => std::fs::write(p, scene()?.html(gltf_scale)).map_err(Error::from)?,
        "usd" | "usda" | "usdz" | "obj" | "ply" | "vtk" | "vtp" | "wrl" | "vrml" | "stl" => scene()?.write(p)?,
        _ => return Err(CliError::UnknownFormat(out.into())),
    }
    Ok(())
}

/// Build a solid from `TYPE,attr=value,...` (GDML attribute names; also
/// `name`, `lunit`, `aunit`) and add it to `reg` under a free name.
/// Returns the name.
fn add_solid_from_spec(reg: &mut Registry, spec: &str, default_name: &str) -> Result<String> {
    use crate::solid::{Solid, SolidKind};
    let mut parts = spec.split(',').map(str::trim);
    let ty = parts.next().unwrap_or_default();
    // the GDML tag, by tag or pyg4ometry class name (any case)
    let class = |t: &str| SolidKind::simple_from_gdml(t, &|_| None).map(|k| Solid::new("", k).type_name());
    let tag = SolidKind::SIMPLE_TAGS
        .iter()
        .find(|t| t.eq_ignore_ascii_case(ty) || class(t).is_some_and(|c| c.eq_ignore_ascii_case(ty)))
        .ok_or_else(|| {
            let names: Vec<String> = SolidKind::SIMPLE_TAGS.iter().map(|t| format!("{t} ({})", class(t).unwrap_or("?"))).collect();
            CliError::Usage(format!("--solid: unknown solid type `{ty}`; one of: {}", names.join(", ")))
        })?;
    let mut attrs: indexmap::IndexMap<String, String> = indexmap::IndexMap::new();
    for kv in parts.filter(|p| !p.is_empty()) {
        let (k, v) = kv.split_once('=').ok_or_else(|| CliError::Usage(format!("--solid: `{kv}` is not attribute=value")))?;
        attrs.insert(k.trim().to_string(), v.trim().to_string());
    }
    let (mut name, lunit, aunit) = (attrs.shift_remove("name"), attrs.shift_remove("lunit"), attrs.shift_remove("aunit"));
    // the attributes this type has: those the constructor asks for
    let asked = std::cell::RefCell::new(Vec::new());
    let kind = SolidKind::simple_from_gdml(tag, &|a| {
        asked.borrow_mut().push(a.to_string());
        attrs.get(a).cloned()
    })
    .expect("a simple solid tag");
    let asked = asked.into_inner();
    if let Some(k) = attrs.keys().find(|k| !asked.contains(k)) {
        return Err(CliError::Usage(format!("--solid: {tag} has no attribute `{k}`; it has {}, name, lunit, aunit", asked.join(", "))));
    }
    let base = name.take().unwrap_or_else(|| default_name.to_string());
    let mut name = base.clone();
    let mut k = 1;
    while reg.solids.contains_key(&name) {
        name = format!("{base}_{k}");
        k += 1;
    }
    let mut solid = Solid::new(&name, kind);
    if let Some(l) = lunit {
        solid.lunit = l;
    }
    if let Some(a) = aunit {
        solid.aunit = a;
    }
    reg.add_solid(solid)?;
    // check the values now (bad expressions, references) rather than at output
    if let Err(e) = crate::mesh::Mesher::new(reg).solid(&name) {
        reg.solids.shift_remove(&name);
        return Err(CliError::Usage(format!("--solid: {e}")));
    }
    Ok(name)
}

/// The `(logical volume, material)` pairs of `-m`: `{"lv":"mat",...}`
/// (quotes and braces optional) or a bare material for the `-x` volume.
fn material_map(spec: &str, exchange: Option<&str>) -> Result<Vec<(String, String)>> {
    let unquote = |s: &str| s.trim().trim_matches(|c| c == '"' || c == '\'').trim().to_string();
    let body = spec.trim();
    let braced = body.starts_with('{');
    let body = body.trim_start_matches('{').trim_end_matches('}');
    if !braced && !body.contains(':') {
        let Some(lv) = exchange else {
            return Err(CliError::Usage(format!("--material: give {{\"lv\":\"{}\"}} or the LV with -x", unquote(body))));
        };
        return Ok(vec![(lv.to_string(), unquote(body))]);
    }
    let pairs: Vec<(String, String)> = body
        .split(',')
        .filter(|p| !p.trim().is_empty())
        .map(|p| {
            p.split_once(':')
                .map(|(lv, m)| (unquote(lv), unquote(m)))
                .filter(|(lv, m)| !lv.is_empty() && !m.is_empty())
                .ok_or_else(|| CliError::Usage(format!("--material: `{}` is not \"lv\":\"material\"", p.trim())))
        })
        .collect::<Result<_>>()?;
    if pairs.is_empty() {
        return Err(CliError::Usage("--material: no materials given".into()));
    }
    Ok(pairs)
}

/// A material of the registry, or a NIST material (`G4_Fe`, or `Fe` for
/// it), added when first used. Returns its name.
fn resolve_material(reg: &mut Registry, name: &str) -> Result<String> {
    if reg.materials.contains_key(name) {
        return Ok(name.to_string());
    }
    let nist = [name.to_string(), format!("G4_{name}")].into_iter().find(|n| n.starts_with("G4_") && crate::nist::lookup(n).is_some());
    let Some(n) = nist else {
        return Err(CliError::Usage(format!("--material: no material `{name}` in the geometry or NIST")));
    };
    reg.ensure_nist_material(&n);
    Ok(n)
}

/// `-f` / `-F`: features (edge loops) of the meshed geometry below
/// `world` (the world itself when it has no daughters).
fn extract_features(reg: &Registry, world: &str, o: &Options) -> Result<()> {
    use crate::features::{extract_mesh, ExtractOptions, FeatureData};
    let selection = match &o.feature {
        Some(s) => {
            let v = numbers(s, 2, "--feature (planeQuality,circumference)")?;
            Some((v[0], v[1]))
        }
        None => None,
    };
    let mut meshes = analysis::scene_meshes(reg, world, None, true, MeshOptions::default())?;
    if meshes.is_empty() {
        meshes = analysis::scene_meshes(reg, world, Some(0), false, MeshOptions::default())?;
    }
    let mut mesh = crate::mesh::Mesh::default();
    for m in meshes {
        let off = mesh.vertices.len();
        mesh.vertices.extend(m.mesh.vertices);
        mesh.triangles.extend(m.mesh.triangles.iter().map(|t| t.map(|i| i + off)));
    }
    let mut fd: FeatureData = extract_mesh(&mesh, &ExtractOptions::default());
    if let Some((pq, c)) = selection {
        fd.features.retain(|f| f.plane_quality < pq && f.circumference > c);
        for (k, f) in fd.features.iter().enumerate() {
            let (p, n) = (f.centre, f.plane.normal);
            println!(
                "feature {k}: centre ({:.6}, {:.6}, {:.6}) mm, normal ({:.6}, {:.6}, {:.6}), planeQuality {:.6e}, circumference {:.6} mm",
                p.x, p.y, p.z, n.x, n.y, n.z, f.plane_quality, f.circumference
            );
        }
        println!("{} feature(s) with planeQuality < {pq} and circumference > {c}", fd.features.len());
    }
    if let Some(out) = &o.feature_output {
        fd.write_file(out)?;
        if o.verbose {
            println!("rsg4ometry> {} feature(s) written to {out}", fd.features.len());
        }
    }
    Ok(())
}

fn print_tree(reg: &Registry, lv: &str, indent: usize, out: &mut String) {
    let Ok(ds) = reg.daughters(lv) else { return };
    for d in ds {
        out.push_str(&format!("{}{} -> {}\n", "  ".repeat(indent + 1), d.name, d.volume));
        if indent < 64 {
            print_tree(reg, &d.volume, indent + 1, out);
        }
    }
}

/// Run the command line; `args` excludes the program name. Output goes
/// to standard output. Returns [`CliError::Exit`] with 1 when `-c` finds
/// overlaps, after every other step has run.
pub fn main(args: &[String]) -> Result<()> {
    let o = parse(args)?;
    if o.version {
        println!("rsg4ometry {}", crate::VERSION);
        return Err(CliError::Exit(0));
    }
    if o.citation {
        print!("{CITATION}");
        return Err(CliError::Exit(0));
    }
    let Some(input) = &o.input else {
        eprint!("{USAGE}");
        return Err(CliError::Exit(1));
    };
    let mut reg = load(input, o.verbose)?;
    if o.verbose {
        println!("rsg4ometry> loaded {input}");
    }

    // world selection, editing
    if let Some(lv) = &o.logical {
        reg.logical_volume(lv)?;
        reg.set_world(lv);
        if o.verbose {
            println!("rsg4ometry> world is now {lv}");
        }
    }
    if let Some(other) = &o.append {
        let r2 = load(other, o.verbose)?;
        let w2 = r2.world_volume()?.to_string();
        let name = reg.add_volume_recursive(&r2, &w2)?;
        let world = reg.world_volume()?.to_string();
        // place the other world's daughters (not its world box) in this world
        let daughters = reg.logical_volume(&name)?.daughters.clone();
        for d in daughters {
            reg.add_daughter(&world, d)?;
        }
        if o.verbose {
            println!("rsg4ometry> appended {other}");
        }
    }
    if let Some(size) = &o.clip {
        let s = numbers(size, 3, "--clip")?;
        let rotation = vec3(&o.rotation, "--rotation")?;
        let translation = vec3(&o.translation, "--translation")?;
        let world = reg.world_volume()?.to_string();
        let mut name = "clip_box".to_string();
        let mut k = 1;
        while reg.solids.contains_key(&name) {
            name = format!("clip_box_{k}");
            k += 1;
        }
        reg.add_solid(crate::solid::Solid::box_(&name, s[0], s[1], s[2]))?;
        reg.clip_geometry(&world, &[name], rotation, translation)?;
        if o.verbose {
            println!("rsg4ometry> clipped to {size} at rotation {rotation:?} translation {translation:?}");
        }
    }
    if o.exchange.is_some() && o.solid.is_none() && o.material.is_none() {
        return Err(CliError::Usage("-x is used with -s or -m".into()));
    }
    if let Some(spec) = &o.solid {
        let Some(lv) = &o.exchange else {
            return Err(CliError::Usage("must specify the LV with -x to exchange the solid in".into()));
        };
        reg.logical_volume(lv)?;
        let name = add_solid_from_spec(&mut reg, spec, &format!("{lv}_solid"))?;
        let rotation = vec3(&o.rotation, "--rotation")?;
        let translation = vec3(&o.translation, "--translation")?;
        reg.replace_solid(lv, &name, rotation, translation)?;
        if o.verbose {
            println!("rsg4ometry> solid of {lv} is now {name} ({})", reg.solid(&name)?.type_name());
        }
    }
    if let Some(spec) = &o.material {
        for (lv, mat) in material_map(spec, o.exchange.as_deref())? {
            let mat = resolve_material(&mut reg, &mat)?;
            reg.logical_volume_mut(&lv)?.material = mat.clone();
            if o.verbose {
                println!("rsg4ometry> material of {lv} is now {mat}");
            }
        }
    }

    let world = reg.world_volume()?.to_string();
    // reports
    if let Some(what) = &o.info {
        match what.as_str() {
            "reg" => print!("{}", reg.stats()),
            "tree" => {
                let mut s = format!("{world}\n");
                print_tree(&reg, &world, 0, &mut s);
                print!("{s}");
            }
            "instances" => {
                let placed = analysis::flatten(&reg, &world, None)?;
                let mut counts: indexmap::IndexMap<&str, usize> = indexmap::IndexMap::new();
                for p in &placed {
                    *counts.entry(p.logical.as_str()).or_default() += 1;
                }
                for (lv, n) in counts {
                    println!("{lv}: {n}");
                }
            }
            x => return Err(CliError::Usage(format!("--info takes reg, tree or instances, not `{x}`"))),
        }
    }
    if o.analysis {
        let s = reg.stats();
        print!("{s}");
        let placed = analysis::flatten(&reg, &world, None)?;
        println!("placed volumes: {}", placed.len());
        match analysis::mass(&reg, &world, MeshOptions::default()) {
            Ok(m) => println!("mass of {world}: {m:.6} kg"),
            Err(e) => println!("mass of {world}: {e}"),
        }
    }
    if o.bounding {
        let (lo, hi) = analysis::extent(&reg, &world, true)?;
        println!("extent of {world}: min ({}, {}, {}) mm, max ({}, {}, {}) mm", lo.x, lo.y, lo.z, hi.x, hi.y, hi.z);
    }
    // overlaps fail the run, like the `check` subcommand, but only once
    // every other step (output included) is done
    let mut overlaps_found = false;
    if o.check_overlaps {
        let ov = analysis::check_overlaps(&reg, &world, true, &OverlapOptions::default())?;
        for x in &ov {
            println!("{x}");
        }
        println!("{} overlap(s) found", ov.len());
        overlaps_found = !ov.is_empty();
    }
    if o.feature.is_some() || o.feature_output.is_some() {
        extract_features(&reg, &world, &o)?;
    }
    if o.null_mesh {
        let m = crate::mesh::Mesher::new(&reg);
        let mut n = 0;
        for name in reg.solids.keys() {
            match m.solid(name) {
                Ok(c) if !c.is_empty() => {}
                Ok(_) => {
                    println!("null mesh: {name}");
                    n += 1;
                }
                Err(e) => {
                    println!("cannot mesh {name}: {e}");
                    n += 1;
                }
            }
        }
        println!("{n} solid(s) with null meshes");
    }
    if let Some(other) = &o.compare {
        let r2 = load(other, o.verbose)?;
        let c = compare::geometry(&reg, &world, &r2, r2.world_volume()?, &compare::Tests::default(), false)?;
        print!("{c}");
        println!("{} difference(s)", c.len());
    }
    let gltf_scale = match &o.gltf_scale {
        Some(s) => numbers(s, 1, "--gltfScale")?[0],
        None => 1.0,
    };
    if let Some(p) = &o.plane_cutter {
        let v = numbers(p, 6, "--planeCutter")?;
        let Some(out) = &o.plane_cutter_output else {
            return Err(CliError::Usage("must specify -P or --planeCutterOutput file".into()));
        };
        let scene = Scene::from_registry(&reg, &world, &SceneOptions::default())?;
        let cut = scene.cut(&Plane { point: v3(v[0], v[1], v[2]), normal: v3(v[3], v[4], v[5]) });
        visualisation::write_cut_vtp(out, &cut)?;
        if o.verbose {
            println!("rsg4ometry> wrote the cut of {} volumes to {out}", cut.len());
        }
    }
    if let Some(out) = &o.output {
        write_output(&reg, out, gltf_scale)?;
        if o.verbose {
            println!("rsg4ometry> wrote {out}");
        }
    }
    if o.view {
        let s = Scene::from_registry(&reg, &world, &SceneOptions::default())?;
        println!("rsg4ometry> no viewer window: {} meshes (write them with -o file.html)", s.meshes.len());
    }
    if overlaps_found {
        return Err(CliError::Exit(1));
    }
    Ok(())
}
