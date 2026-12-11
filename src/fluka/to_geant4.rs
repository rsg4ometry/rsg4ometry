//! FLUKA → Geant4 conversion (pyg4ometry `convert.fluka2Geant4`).
//!
//! Every region becomes a logical volume placed in a world box. A region
//! is the union of its zones; a zone is the intersection of its `+` items
//! minus its `-` items, built as Geant4 boolean solids. Infinite bodies
//! (half spaces, infinite cylinders, quadrics) are replaced by finite
//! solids that cover the bounding box of every region using them; those
//! boxes are found by meshing each zone first (pyg4ometry's
//! "minimise solids" step).

use super::{FlukaMaterial, FlukaRegistry, FractionType, Region, Zone, ZoneItem, BUILTIN_COMPOUNDS, BUILTIN_ELEMENTS};
use crate::convert::{boolean_solid, mesh_to_tessellated, placement_from_affine, Converted, PlacedSolid};
use crate::error::{Error, Result};
use crate::material::Material;
use crate::math::{v3, Aabb, Affine, Vec3};
use crate::mesh::csg::convex_polytope;
use crate::mesh::{Csg, Mesh, MeshOptions, Mesher, Plane, Polygon};
use crate::registry::Registry;
use crate::solid::{BoolOp, Solid};
use crate::volume::{LogicalVolume, PhysicalVolume};
use std::collections::{HashMap, HashSet};

/// Options for [`to_geant4`].
#[derive(Clone, Debug)]
pub struct FlukaToG4Options {
    /// Convert only these regions (default: all).
    pub regions: Option<Vec<String>>,
    /// Regions to leave out.
    pub omit_regions: Vec<String>,
    /// Material of the world box (a Geant4 NIST name).
    pub world_material: String,
    /// Full lengths of the world box; by default it encloses all regions
    /// with a 10% margin.
    pub world_dimensions: Option<Vec3>,
    /// Leave out regions made of `BLCKHOLE` (default true).
    pub omit_blackhole: bool,
    /// Size infinite bodies from the meshed region extents (default true).
    /// Otherwise they are cubes / cylinders of side `infinity`.
    pub minimise: bool,
    /// Shrink intersected and grow subtracted bodies by this many mm so
    /// neighbouring regions do not share surfaces exactly (default 1e-6).
    pub length_safety: f64,
    /// Size (mm) used for infinite bodies before minimisation. Default:
    /// ten times the largest finite body extent, at least 10 m.
    pub infinity: Option<f64>,
    /// Bounding boxes for regions containing general quadrics (QUA). If
    /// absent the box is found automatically.
    pub quadric_aabbs: HashMap<String, Aabb>,
    /// Grid resolution for meshing general quadrics.
    pub quadric_resolution: usize,
    /// Mesh resolution used to find region extents.
    pub mesh: MeshOptions,
}

impl Default for FlukaToG4Options {
    fn default() -> Self {
        FlukaToG4Options {
            regions: None,
            omit_regions: Vec::new(),
            world_material: "G4_Galactic".into(),
            world_dimensions: None,
            omit_blackhole: true,
            minimise: true,
            length_safety: 1e-6,
            infinity: None,
            quadric_aabbs: HashMap::new(),
            quadric_resolution: 48,
            mesh: MeshOptions::default(),
        }
    }
}

/// Geant4 NIST material equivalent to a FLUKA predefined material.
pub(crate) fn builtin_to_nist(name: &str) -> Option<&'static str> {
    match name {
        "BLCKHOLE" | "VACUUM" => Some("G4_Galactic"),
        "HYDROGEN" => Some("G4_H"),
        "HELIUM" => Some("G4_He"),
        "BERYLLIU" => Some("G4_Be"),
        "CARBON" => Some("G4_C"),
        "NITROGEN" => Some("G4_N"),
        "OXYGEN" => Some("G4_O"),
        "MAGNESIU" => Some("G4_Mg"),
        "ALUMINUM" => Some("G4_Al"),
        "IRON" => Some("G4_Fe"),
        "COPPER" => Some("G4_Cu"),
        "SILVER" => Some("G4_Ag"),
        "SILICON" => Some("G4_Si"),
        "GOLD" => Some("G4_Au"),
        "MERCURY" => Some("G4_Hg"),
        "LEAD" => Some("G4_Pb"),
        "TANTALUM" => Some("G4_Ta"),
        "SODIUM" => Some("G4_Na"),
        "ARGON" => Some("G4_Ar"),
        "CALCIUM" => Some("G4_Ca"),
        "TIN" => Some("G4_Sn"),
        "TUNGSTEN" => Some("G4_W"),
        "TITANIUM" => Some("G4_Ti"),
        "NICKEL" => Some("G4_Ni"),
        _ => BUILTIN_COMPOUNDS.iter().find(|c| c.0 == name).map(|c| c.2),
    }
}

struct Ctx<'a> {
    freg: &'a FlukaRegistry,
    infinity: f64,
    safety: f64,
    qres: usize,
    /// body name → aabb its finite representation must cover
    body_aabb: HashMap<String, Aabb>,
    /// cache of body solids: (body, safety sign) → solid
    cache: HashMap<(String, i8), PlacedSolid>,
    use_cache: bool,
    counter: usize,
    /// planes (`+` half spaces) of the zones of the current region
    region_planes: HashSet<PlaneKey>,
}

type PlaneKey = (i64, i64, i64, i64);

fn plane_key(n: Vec3, w: f64) -> PlaneKey {
    let q = |x: f64| (x * 1e9).round() as i64;
    (q(n.x), q(n.y), q(n.z), (w * 1e6).round() as i64)
}

/// Planes of the `+` half spaces of a region's zones (at any depth).
fn region_planes(freg: &FlukaRegistry, r: &Region) -> HashSet<PlaneKey> {
    fn visit(freg: &FlukaRegistry, zones: &[Zone], out: &mut HashSet<PlaneKey>) {
        for z in zones {
            for (plus, item) in &z.items {
                match item {
                    ZoneItem::Body(b) if *plus => {
                        if let Some((n, p)) = freg.bodies.get(b).and_then(|nb| nb.body.as_plane()) {
                            out.insert(plane_key(n, n.dot(p)));
                        }
                    }
                    ZoneItem::Sub(zs) => visit(freg, zs, out),
                    _ => {}
                }
            }
        }
    }
    let mut out = HashSet::new();
    visit(freg, &r.zones, &mut out);
    out
}

impl Ctx<'_> {
    fn body_solid(&mut self, reg: &mut Registry, name: &str, sign: i8, aabb: Option<&Aabb>) -> Result<PlacedSolid> {
        let key = (name.to_string(), sign);
        if self.use_cache
            && let Some(p) = self.cache.get(&key) {
                return Ok(p.clone());
            }
        let body = self.freg.body(name)?;
        let body = match sign {
            1 => body.grown(self.safety),
            -1 => body.grown(-self.safety),
            _ => body.clone(),
        };
        let suffix = match sign {
            1 => "_g",
            -1 => "_s",
            _ => "",
        };
        let sname = if self.use_cache {
            format!("body_{name}{suffix}")
        } else {
            self.counter += 1;
            format!("tmp{}_{name}", self.counter)
        };
        let aabb = if self.use_cache { self.body_aabb.get(name).copied() } else { aabb.copied() };
        let frame = body.to_geant4(&sname, reg, aabb.as_ref(), self.infinity, self.qres)?;
        let p = PlacedSolid { solid: sname, frame };
        if self.use_cache {
            self.cache.insert(key, p.clone());
        }
        Ok(p)
    }

    fn fresh(&mut self, prefix: &str) -> String {
        self.counter += 1;
        format!("{prefix}_{}", self.counter)
    }

    fn universe(&mut self, reg: &mut Registry, prefix: &str, aabb: Option<&Aabb>) -> Result<PlacedSolid> {
        let name = self.fresh(&format!("{prefix}_universe"));
        let (c, s) = match aabb {
            Some(b) => (b.centre(), b.size() * 1.1 + v3(1e-3, 1e-3, 1e-3)),
            None => (Vec3::ZERO, v3(self.infinity, self.infinity, self.infinity)),
        };
        reg.add_solid(Solid::box_(&name, s.x, s.y, s.z))?;
        Ok(PlacedSolid { solid: name, frame: Affine::translation(c) })
    }

    /// Solid of a zone; `negate` flips the length-safety direction inside
    /// subtracted sub-expressions. `aabb` sizes infinite bodies in the
    /// (non-cached) estimation pass and the universe box.
    fn zone_solid(&mut self, reg: &mut Registry, zone: &Zone, prefix: &str, negate: bool, aabb: Option<&Aabb>) -> Result<PlacedSolid> {
        let mut positives = Vec::new();
        let mut negatives = Vec::new();
        // intersect all `+` half spaces directly into one convex polytope
        // (subtracted polytopes are not grown: the region they are
        // subtracted from already shrinks, and sub-tolerance offsets of
        // nearly coplanar faces upset mesh booleans)
        let sign_plus = if self.safety == 0.0 || negate { 0.0 } else { -self.safety };
        let mut planes = Vec::new();
        let mut plane_items = HashSet::new();
        for (i, (plus, item)) in zone.items.iter().enumerate() {
            if let (true, ZoneItem::Body(b)) = (plus, item)
                && let Some((n, p)) = self.freg.body(b)?.as_plane()
            {
                // a face shared with another zone of the region is internal:
                // keep it in place so the zones still touch
                let w = n.dot(p);
                let internal = self.region_planes.contains(&plane_key(-n, -w));
                let w = if internal { w } else { w + sign_plus };
                planes.push(Plane { normal: n, w });
                plane_items.insert(i);
            }
        }
        if planes.len() >= 2 {
            let (lo, hi) = match aabb {
                Some(b) => {
                    let e = b.expanded(0.05 * b.diagonal() + 1e-3);
                    (e.min, e.max)
                }
                None => (v3(-1.0, -1.0, -1.0) * (self.infinity / 2.0), v3(1.0, 1.0, 1.0) * (self.infinity / 2.0)),
            };
            if let Some((_, faces)) = convex_polytope(&planes, lo, hi) {
                let polys = faces.into_iter().filter_map(|(_, f)| Polygon::new(f)).collect();
                let mesh = Mesh::from_csg(&Csg::from_polygons(polys));
                let name = self.fresh(&format!("{prefix}_poly"));
                mesh_to_tessellated(reg, &mesh, &name)?;
                positives.push(PlacedSolid { solid: name, frame: Affine::IDENTITY });
            } else {
                plane_items.clear();
            }
        } else {
            plane_items.clear();
        }
        for (i, (plus, item)) in zone.items.iter().enumerate() {
            if plane_items.contains(&i) {
                continue;
            }
            let plus_eff = *plus != negate;
            // + bodies shrink, - bodies grow (region strictly inside)
            let sign: i8 = if self.safety == 0.0 { 0 } else if plus_eff { -1 } else { 1 };
            let solid = match item {
                ZoneItem::Body(b) => self.body_solid(reg, b, sign, aabb)?,
                ZoneItem::Sub(zs) => self.union_solid(reg, zs, prefix, !plus_eff, aabb)?,
            };
            if *plus {
                positives.push(solid);
            } else {
                negatives.push(solid);
            }
        }
        let mut acc = match positives.first() {
            Some(p) => p.clone(),
            None => self.universe(reg, prefix, aabb)?,
        };
        for p in positives.iter().skip(1) {
            let n = self.fresh(prefix);
            acc = boolean_solid(reg, &n, BoolOp::Intersection, &acc, p)?;
        }
        for m in &negatives {
            let n = self.fresh(prefix);
            acc = boolean_solid(reg, &n, BoolOp::Subtraction, &acc, m)?;
        }
        Ok(acc)
    }

    fn union_solid(&mut self, reg: &mut Registry, zones: &[Zone], prefix: &str, negate: bool, aabb: Option<&Aabb>) -> Result<PlacedSolid> {
        let mut acc: Option<PlacedSolid> = None;
        for z in zones {
            let s = self.zone_solid(reg, z, prefix, negate, aabb)?;
            acc = Some(match acc {
                None => s,
                Some(a) => {
                    let n = self.fresh(prefix);
                    boolean_solid(reg, &n, BoolOp::Union, &a, &s)?
                }
            });
        }
        acc.ok_or_else(|| Error::Invalid(format!("empty region expression in {prefix}")))
    }
}

/// Conservative bounding box of a zone from its finite `+` bodies.
fn zone_bound(freg: &FlukaRegistry, zone: &Zone) -> Option<Aabb> {
    let mut acc: Option<Aabb> = None;
    for (plus, item) in &zone.items {
        if !plus {
            continue;
        }
        let b = match item {
            ZoneItem::Body(b) => freg.bodies.get(b).and_then(|nb| if nb.body.is_infinite() { None } else { nb.body.finite_aabb() }),
            ZoneItem::Sub(zs) => {
                let mut u: Option<Aabb> = None;
                let mut all = true;
                for z in zs {
                    match zone_bound(freg, z) {
                        Some(b) => u = Some(u.map_or(b, |x| x.union(&b))),
                        None => all = false,
                    }
                }
                if all {
                    u
                } else {
                    None
                }
            }
        };
        if let Some(b) = b {
            acc = Some(match acc {
                None => b,
                Some(a) => a.intersection(&b).unwrap_or(Aabb::new(a.min, a.min)),
            });
        }
    }
    acc
}

/// Mesh of a single zone (in world coordinates), sized from `bound`.
fn zone_mesh(ctx: &mut Ctx, zone: &Zone, bound: Option<&Aabb>, mesh: MeshOptions) -> Result<Csg> {
    // Large subtracted sub-expressions only shrink the zone; leave them
    // out of the (bounding) mesh, as meshing them is expensive.
    let zone = Zone {
        items: zone
            .items
            .iter()
            .filter(|(plus, item)| {
                *plus
                    || match item {
                        ZoneItem::Body(_) => true,
                        ZoneItem::Sub(zs) => {
                            let mut b = Vec::new();
                            zs.iter().for_each(|z| z.bodies(&mut b));
                            b.len() <= 64
                        }
                    }
            })
            .cloned()
            .collect(),
    };
    let zone = &zone;
    let mut reg = Registry::new();
    let p = ctx.zone_solid(&mut reg, zone, "z", false, bound)?;
    let m = Mesher::with_options(&reg, mesh);
    Ok(m.solid(&p.solid)?.transformed(&p.frame))
}

fn largest_finite_extent(freg: &FlukaRegistry) -> f64 {
    let mut m: f64 = 0.0;
    for nb in freg.bodies.values() {
        if let Some(b) = nb.body.finite_aabb() {
            for v in [b.min, b.max] {
                m = m.max(v.x.abs()).max(v.y.abs()).max(v.z.abs());
            }
        }
        if let Some((n, p)) = nb.body.as_plane() {
            m = m.max(n.dot(p).abs());
        }
    }
    m
}

/// Convert a FLUKA registry to a Geant4 registry.
pub fn to_geant4(freg: &FlukaRegistry, opts: &FlukaToG4Options) -> Result<Converted<Registry>> {
    let mut warnings = Vec::new();
    let infinity = opts.infinity.unwrap_or_else(|| (10.0 * largest_finite_extent(freg)).max(1e4));

    // selection
    let mut selected: Vec<Region> = Vec::new();
    for (name, r) in &freg.regions {
        if let Some(only) = &opts.regions
            && !only.contains(name) {
                continue;
            }
        if opts.omit_regions.contains(name) {
            continue;
        }
        if opts.omit_blackhole && freg.material_of(name) == Some("BLCKHOLE") {
            continue;
        }
        selected.push(r.clone());
    }
    if selected.is_empty() {
        return Err(Error::Invalid("FLUKA → Geant4: no regions to convert".into()));
    }

    let mut ctx = Ctx {
        freg,
        infinity,
        safety: 0.0,
        qres: opts.quadric_resolution,
        body_aabb: HashMap::new(),
        cache: HashMap::new(),
        use_cache: false,
        counter: 0,
        region_planes: HashSet::new(),
    };

    // region aabbs (pass 1)
    let mut region_aabb: HashMap<String, Aabb> = HashMap::new();
    if opts.minimise {
        let mut kept = Vec::new();
        for mut r in selected {
            let mut zones = Vec::new();
            let mut aabb: Option<Aabb> = None;
            for z in &r.zones {
                let bound = opts.quadric_aabbs.get(&r.name).copied().or_else(|| zone_bound(freg, z).map(|b| b.expanded(1e-3 * b.diagonal().max(1.0))));
                let m = zone_mesh(&mut ctx, z, bound.as_ref(), opts.mesh)?;
                match m.bounding_box() {
                    Some((lo, hi)) if m.volume().abs() > 0.0 => {
                        let b = Aabb::new(lo, hi);
                        aabb = Some(aabb.map_or(b, |a| a.union(&b)));
                        zones.push(z.clone());
                    }
                    _ => warnings.push(format!("region {}: omitting null zone `{}`", r.name, z.to_fluka())),
                }
            }
            match aabb {
                Some(b) => {
                    let b = opts.quadric_aabbs.get(&r.name).copied().unwrap_or(b);
                    r.zones = zones;
                    region_aabb.insert(r.name.clone(), b);
                    kept.push(r);
                }
                None => warnings.push(format!("omitting null region {}", r.name)),
            }
        }
        selected = kept;
        if selected.is_empty() {
            return Err(Error::Invalid("FLUKA → Geant4: conversion result is null".into()));
        }
        // body aabbs: union over the zones that use them, each zone
        // bounded by its region and its own finite `+` bodies
        fn visit(freg: &FlukaRegistry, zones: &[Zone], cap: &Aabb, out: &mut HashMap<String, Aabb>) {
            for z in zones {
                let zb = match zone_bound(freg, z) {
                    Some(b) => clip_box(&b).intersection(cap).unwrap_or(*cap),
                    None => *cap,
                };
                for (_, item) in &z.items {
                    match item {
                        ZoneItem::Body(b) => {
                            let e = out.entry(b.clone()).or_insert(zb);
                            *e = e.union(&zb);
                        }
                        ZoneItem::Sub(zs) => visit(freg, zs, &zb, out),
                    }
                }
            }
        }
        for r in &selected {
            let ra = clip_box(&region_aabb[&r.name]);
            visit(freg, &r.zones, &ra, &mut ctx.body_aabb);
        }
        // filter redundant top-level half spaces
        for r in &mut selected {
            let ra = region_aabb[&r.name];
            let corner = ra.diagonal() / 2.0;
            for z in &mut r.zones {
                z.items.retain(|(_, item)| {
                    if let ZoneItem::Body(b) = item
                        && let Some((n, p)) = freg.bodies.get(b).and_then(|nb| nb.body.as_plane()) {
                            let d = n.dot(ra.centre() - p).abs();
                            return d <= 1.025 * corner;
                        }
                    true
                });
            }
        }
    }

    // build the Geant4 registry
    ctx.use_cache = true;
    ctx.safety = opts.length_safety;
    let mut greg = Registry::new();
    let mut matmap: HashMap<String, String> = HashMap::new();
    let mut region_frames: Vec<(String, String, Affine)> = Vec::new();
    for r in &selected {
        let prefix = format!("region_{}", r.name);
        let ra = region_aabb.get(&r.name).copied();
        ctx.region_planes = region_planes(freg, r);
        let mut solid = ctx.union_solid(&mut greg, &r.zones, &prefix, false, ra.as_ref())?;
        // Finite stand-ins for infinite bodies are only valid inside the
        // region's bounding box: clip the region to it.
        let infinite = r.bodies().iter().any(|b| freg.bodies.get(b).is_some_and(|nb| nb.body.is_infinite()))
            || r.zones.iter().any(|z| !z.items.iter().any(|(p, _)| *p));
        if let (true, Some(b)) = (infinite, ra) {
            let clip = clip_box(&b);
            let name = format!("{prefix}_clip");
            greg.add_solid(Solid::box_(&name, clip.size().x, clip.size().y, clip.size().z))?;
            let cb = PlacedSolid { solid: name, frame: Affine::translation(clip.centre()) };
            let n = ctx.fresh(&prefix);
            solid = boolean_solid(&mut greg, &n, BoolOp::Intersection, &solid, &cb)?;
        }
        // give the final boolean a recognisable name
        if solid.solid.starts_with(&format!("{prefix}_")) && !solid.solid.contains("_universe") && !greg.solids.contains_key(&prefix) {
            let mut s = greg.solids.shift_remove(&solid.solid).unwrap();
            s.name = prefix.clone();
            greg.add_solid(s)?;
            solid.solid = prefix.clone();
        }
        let mat_name = match freg.material_of(&r.name) {
            Some(m) => m.to_string(),
            None => {
                warnings.push(format!("region {} has no material assigned: using VACUUM", r.name));
                "VACUUM".into()
            }
        };
        let g4mat = convert_material(freg, &mut greg, &mat_name, &mut matmap)?;
        let lv = format!("{}_lv", r.name);
        greg.add_logical_volume(LogicalVolume::new(&lv, &solid.solid, &g4mat))?;
        region_frames.push((r.name.clone(), lv, solid.frame));
    }

    // world
    let world_dims = match opts.world_dimensions {
        Some(d) => d,
        None => {
            let mut m = v3(0.0, 0.0, 0.0);
            if opts.minimise {
                for b in region_aabb.values() {
                    m = m.max(b.min.mul_elem(v3(-1.0, -1.0, -1.0))).max(b.max);
                }
                m * 2.2
            } else {
                v3(infinity, infinity, infinity) * 1.1
            }
        }
    };
    greg.ensure_nist_material(&opts.world_material);
    if !greg.materials.contains_key(&opts.world_material) {
        greg.add_material(Material::nist(&opts.world_material))?;
    }
    greg.add_solid(Solid::box_("world_solid", world_dims.x, world_dims.y, world_dims.z))?;
    let mut world = LogicalVolume::new("world_lv", "world_solid", &opts.world_material);
    for (name, lv, frame) in &region_frames {
        world.add_daughter(PhysicalVolume::new(&format!("{name}_pv"), lv, placement_from_affine(frame)));
    }

    // lattices: place the prototype contents in each cell
    if !freg.lattices.is_empty() {
        let mesher = Mesher::with_options(&greg, opts.mesh);
        let mut region_meshes: HashMap<String, Csg> = HashMap::new();
        for (name, lv, frame) in &region_frames {
            let m = mesher.solid(&greg.logical_volumes[lv].solid)?.transformed(frame);
            region_meshes.insert(name.clone(), m);
        }
        ctx.use_cache = false;
        ctx.safety = 0.0;
        for (cell, lat) in &freg.lattices {
            let t = freg.transform(&lat.transform)?;
            let t = if lat.inverse { t.inverse() } else { t };
            let mut cell_mesh = Csg::from_polygons(Vec::new());
            for z in &lat.cell.zones {
                let bound = zone_bound(freg, z);
                let m = zone_mesh(&mut ctx, z, bound.as_ref(), opts.mesh)?;
                cell_mesh = cell_mesh.union(&m);
            }
            let moved = cell_mesh.transformed(&t);
            let Some((lo, hi)) = moved.bounding_box() else {
                warnings.push(format!("lattice cell {cell} is empty"));
                continue;
            };
            let cb = Aabb::new(lo, hi);
            let inv = t.inverse();
            let mut n = 0;
            for (name, lv, frame) in &region_frames {
                let rm = &region_meshes[name];
                let Some((rlo, rhi)) = rm.bounding_box() else { continue };
                if !cb.overlaps(&Aabb::new(rlo, rhi)) {
                    continue;
                }
                if moved.intersect(rm).volume() <= 1e-9 {
                    continue;
                }
                let placed = inv.compose(frame);
                world.add_daughter(PhysicalVolume::new(&format!("{cell}_lattice_{name}_pv"), lv, placement_from_affine(&placed)));
                n += 1;
            }
            if n == 0 {
                warnings.push(format!("lattice cell {cell}: no prototype regions found"));
            }
        }
    }
    greg.add_logical_volume(world)?;
    greg.set_world("world_lv");
    // remove solids that ended up unused (renamed region solids)
    prune_unused_solids(&mut greg);
    Ok(Converted { model: greg, warnings })
}

/// Region bounding box enlarged for the polygonal approximation of
/// curved surfaces used when measuring it.
fn clip_box(b: &Aabb) -> Aabb {
    b.expanded(0.03 * b.diagonal() + 1e-3)
}

/// Remove solids not referenced by any logical volume or boolean.
pub(crate) fn prune_unused_solids(reg: &mut Registry) {
    let mut used: HashSet<String> = HashSet::new();
    let mut stack: Vec<String> = reg.logical_volumes.values().map(|lv| lv.solid.clone()).collect();
    while let Some(s) = stack.pop() {
        if !used.insert(s.clone()) {
            continue;
        }
        if let Some(sol) = reg.solids.get(&s) {
            for r in sol.solid_refs() {
                stack.push(r.to_string());
            }
        }
    }
    reg.solids.retain(|k, _| used.contains(k));
}

fn element_atomic_mass(z: f64) -> f64 {
    crate::nist::element_by_z(z.round() as u32).map(|e| e.3).unwrap_or(2.0 * z)
}

/// Mean mass per atom (g/mol) of a FLUKA material, for atom → mass
/// fraction conversion.
fn mean_atomic_mass(freg: &FlukaRegistry, name: &str, depth: usize) -> f64 {
    if depth > 32 {
        return 1.0;
    }
    if let Some(e) = BUILTIN_ELEMENTS.iter().find(|e| e.0 == name) {
        return e.2.max(1.0);
    }
    match freg.materials.get(name) {
        Some(FlukaMaterial::Element { z, atomic_mass, mass_number, .. }) => atomic_mass.or(*mass_number).unwrap_or_else(|| element_atomic_mass(*z)),
        Some(FlukaMaterial::Compound { fractions, fraction_type, .. }) => {
            let w = mass_fractions(freg, fractions, *fraction_type, depth + 1);
            let inv: f64 = w.iter().map(|(n, f)| f / mean_atomic_mass(freg, n, depth + 1)).sum();
            if inv > 0.0 {
                1.0 / inv
            } else {
                1.0
            }
        }
        _ => 1.0,
    }
}

fn density_of(freg: &FlukaRegistry, name: &str) -> f64 {
    if let Some(e) = BUILTIN_ELEMENTS.iter().find(|e| e.0 == name) {
        return e.3;
    }
    if let Some(c) = BUILTIN_COMPOUNDS.iter().find(|c| c.0 == name) {
        return c.1;
    }
    match freg.materials.get(name) {
        Some(FlukaMaterial::Element { density, .. }) | Some(FlukaMaterial::Compound { density, .. }) => *density,
        _ => 0.0,
    }
}

/// Normalised mass fractions of a compound.
pub(crate) fn mass_fractions(freg: &FlukaRegistry, fractions: &[(String, f64)], ftype: FractionType, depth: usize) -> Vec<(String, f64)> {
    let w: Vec<(String, f64)> = fractions
        .iter()
        .map(|(n, f)| {
            let m = match ftype {
                FractionType::Mass => *f,
                FractionType::Atomic => f * mean_atomic_mass(freg, n, depth),
                FractionType::Volume => f * density_of(freg, n),
            };
            (n.clone(), m)
        })
        .collect();
    let total: f64 = w.iter().map(|x| x.1).sum();
    if total <= 0.0 {
        return w;
    }
    w.into_iter().map(|(n, f)| (n, f / total)).collect()
}

/// Make (or reuse) the Geant4 material for a FLUKA material; returns its name.
fn convert_material(freg: &FlukaRegistry, greg: &mut Registry, name: &str, done: &mut HashMap<String, String>) -> Result<String> {
    if let Some(n) = done.get(name) {
        return Ok(n.clone());
    }
    let out = match freg.materials.get(name) {
        Some(FlukaMaterial::Element { name: n, z, atomic_mass, density, mass_number }) => {
            let a = atomic_mass.or(*mass_number).unwrap_or_else(|| element_atomic_mass(*z));
            let gname = format!("{n}_mat");
            if !greg.materials.contains_key(&gname) {
                greg.add_material(Material::single_element(&gname, *z, a, density.max(1e-25)))?;
            }
            gname
        }
        Some(FlukaMaterial::Compound { name: n, density, fractions, fraction_type }) => {
            let w = mass_fractions(freg, fractions, *fraction_type, 0);
            let mut comps = Vec::new();
            for (cn, f) in &w {
                let g = convert_material(freg, greg, cn, done)?;
                comps.push((g, *f));
            }
            let gname = format!("{n}_mat");
            let refs: Vec<(&str, f64)> = comps.iter().map(|(a, b)| (a.as_str(), *b)).collect();
            if !greg.materials.contains_key(&gname) {
                greg.add_material(Material::mass_fractions(&gname, density.max(1e-25), &refs))?;
            }
            gname
        }
        _ if builtin_to_nist(name).is_some() => {
            let g = builtin_to_nist(name).unwrap();
            greg.ensure_nist_material(g);
            if !greg.materials.contains_key(g) {
                greg.add_material(Material::nist(g))?;
            }
            g.to_string()
        }
        _ => return Err(Error::Undefined { kind: "FLUKA material", name: name.into() }),
    };
    done.insert(name.to_string(), out.clone());
    Ok(out)
}

