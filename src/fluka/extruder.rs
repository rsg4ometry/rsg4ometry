//! Multi-material 2D extrusions (pyg4ometry `fluka.Extruder`).
//!
//! An extruder is a set of named planar regions, each with a material,
//! extruded along z over `length` (centred on z = 0). One region is the
//! outer boundary; the others are holes in it. For FLUKA each region is
//! decomposed into convex pieces bounded by planes (one zone per piece),
//! which FLUKA tracks faster and more exactly than a meshed solid.

use super::{Body, FlukaRegistry, Region, Zone};
use crate::error::{Error, Result};
use crate::math::{Affine, Vec3};
use crate::polygon2d::{self, Point2};
use crate::registry::Registry;
use crate::solid::Solid;
use crate::volume::{LogicalVolume, PhysicalVolume};
use crate::Placement;
use indexmap::IndexMap;

#[derive(Clone, Debug, PartialEq)]
pub struct Extruder {
    pub name: String,
    /// Full length along z (mm).
    pub length: f64,
    /// Region outlines (mm), in insertion order.
    pub regions: IndexMap<String, Vec<Point2>>,
    /// Region materials (Geant4 names for [`Extruder::add_to_geant4`],
    /// FLUKA names for [`Extruder::add_to_fluka`]).
    pub materials: IndexMap<String, String>,
    /// The region that is the outer boundary.
    pub boundary: Option<String>,
}

impl Extruder {
    pub fn new(name: &str, length: f64) -> Extruder {
        Extruder { name: name.into(), length, regions: IndexMap::new(), materials: IndexMap::new(), boundary: None }
    }

    /// Add a region (pyg4ometry `addRegion` + appending points).
    pub fn add_region(&mut self, name: &str, points: &[Point2], material: &str) -> Result<()> {
        self.add_region_complete(name, points, material, None, None)
    }

    /// pyg4ometry `addRegionComplete`: optional reflection `scale` (signs
    /// of x and y) and offset `dxdy`.
    pub fn add_region_complete(&mut self, name: &str, points: &[Point2], material: &str, scale: Option<[f64; 2]>, dxdy: Option<[f64; 2]>) -> Result<()> {
        if self.regions.contains_key(name) {
            return Err(Error::Duplicate { kind: "extruder region", name: name.into() });
        }
        let d = dxdy.unwrap_or([0.0, 0.0]);
        let mut p: Vec<Point2> = points.iter().map(|q| [q[0] + d[0], q[1] + d[1]]).collect();
        if let Some(s) = scale {
            p = p.iter().map(|q| [q[0] * s[0], q[1] * s[1]]).collect();
            if s[0] * s[1] < 0.0 {
                p.reverse();
            }
        }
        self.regions.insert(name.into(), p);
        self.materials.insert(name.into(), material.into());
        Ok(())
    }

    pub fn set_region_material(&mut self, name: &str, material: &str) {
        self.materials.insert(name.into(), material.into());
    }

    /// pyg4ometry `setRegionToOuterBoundary`.
    pub fn set_boundary(&mut self, name: &str) {
        self.boundary = Some(name.into());
    }

    fn boundary(&self) -> Result<&str> {
        let b = self.boundary.as_deref().ok_or_else(|| Error::Invalid(format!("extruder {}: no outer boundary region", self.name)))?;
        if !self.regions.contains_key(b) {
            return Err(Error::Undefined { kind: "extruder region", name: b.into() });
        }
        Ok(b)
    }

    /// Convex pieces of every region (the boundary region has the other
    /// regions as holes), counter-clockwise (pyg4ometry `buildCgalPolygons`).
    pub fn decompositions(&self) -> Result<IndexMap<String, Vec<Vec<Point2>>>> {
        let b = self.boundary()?;
        let mut out = IndexMap::new();
        let mut holes = vec![];
        for (n, p) in &self.regions {
            if n != b {
                out.insert(n.clone(), polygon2d::decompose_polygon(p));
                holes.push(p.clone());
            }
        }
        out.insert(b.to_string(), polygon2d::decompose_polygon_with_holes(&self.regions[b], &holes));
        Ok(out)
    }

    /// The Geant4 geometry: an extruded solid `<name>_<region>` for each
    /// region; the boundary logical volume `<name>_lv` contains the other
    /// regions' logical volumes `<name>_<region>_lv`, placed at its origin.
    /// Returns the boundary logical volume.
    pub fn add_to_geant4(&self, reg: &mut Registry) -> Result<String> {
        let b = self.boundary()?;
        let z = [(-self.length / 2.0, 0.0, 0.0, 1.0), (self.length / 2.0, 0.0, 0.0, 1.0)];
        let lv_of = |reg: &mut Registry, region: &str, lv: String| -> Result<String> {
            let solid = format!("{}_{region}", self.name);
            reg.add_solid(Solid::extruded(&solid, &polygon2d::ccw(&self.regions[region]), &z))?;
            let m = &self.materials[region];
            if m.starts_with("G4_") {
                reg.ensure_nist_material(m);
            }
            reg.add_logical_volume(LogicalVolume::new(&lv, &solid, m))?;
            Ok(lv)
        };
        let outer = lv_of(reg, b, format!("{}_lv", self.name))?;
        for r in self.regions.keys().filter(|r| *r != b) {
            let lv = lv_of(reg, r, format!("{}_{r}_lv", self.name))?;
            reg.add_daughter(&outer, PhysicalVolume::new(&format!("{}_{r}_pv", self.name), &lv, Placement::new()))?;
        }
        Ok(outer)
    }

    /// The FLUKA geometry: a region `<name>_<region>` per extruder region
    /// with one zone per convex piece, each the intersection of `PLA`
    /// bodies (the sides and the two ends), moved by `transform`. Returns
    /// the region names.
    pub fn add_to_fluka(&self, freg: &mut FlukaRegistry, transform: &Affine) -> Result<Vec<String>> {
        let half = self.length / 2.0;
        let mut names = vec![];
        for (region, pieces) in self.decompositions()? {
            let rname = format!("{}_{region}", self.name);
            let mut r = Region::new(&rname);
            for (k, piece) in pieces.iter().enumerate() {
                let mut z = Zone::new();
                let n = piece.len();
                let mut planes: Vec<(Vec3, Vec3)> = (0..n)
                    .map(|i| {
                        let (a, b) = (piece[i], piece[(i + 1) % n]);
                        let d = [b[0] - a[0], b[1] - a[1]];
                        (Vec3::new(d[1], -d[0], 0.0).normalized(), Vec3::new(a[0], a[1], 0.0))
                    })
                    .collect();
                planes.push((Vec3::new(0.0, 0.0, 1.0), Vec3::new(0.0, 0.0, half)));
                planes.push((Vec3::new(0.0, 0.0, -1.0), Vec3::new(0.0, 0.0, -half)));
                for (e, (normal, point)) in planes.into_iter().enumerate() {
                    let bname = format!("{rname}_{k}_{e}");
                    let body = Body::Pla { normal, point }.transformed(transform)?;
                    freg.add_body(&bname, body)?;
                    z = z.plus(&bname);
                }
                r = r.with_zone(z);
            }
            freg.add_region(r)?;
            freg.assign_material(&self.materials[&region], &rname);
            names.push(rname);
        }
        Ok(names)
    }
}
