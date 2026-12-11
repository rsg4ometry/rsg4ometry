//! Geant4 → FLUKA (pyg4ometry `geant4Reg2FlukaReg`).
//!
//! Every placed volume becomes one region, made of the zones of its
//! solid minus the zones of its daughters. All placements are baked into
//! the body parameters, so no `ROT-DEFI` cards are produced.
//!
//! Solids with an exact FLUKA equivalent use RPP/RCC/TRC/SPH/REC/ELL/QUA/
//! PLA bodies; all others (tori, twisted solids, tessellated and extruded
//! solids, generic polycones...) are meshed and decomposed into convex
//! cells bounded by planes.

use super::{Body, FlukaMaterial, FlukaRegistry, FractionType, Region, Zone, ZoneItem, BUILTIN_COMPOUNDS, BUILTIN_ELEMENTS};
use crate::analysis::{expand_daughter, SolidSource};
use crate::convert::Converted;
use crate::error::{Error, Result};
use crate::material::{ComponentKind, ElementKind, MaterialKind};
use crate::math::{v3, Affine, Mat3, Vec3};
use crate::mesh::csg::{convex_polytope, Csg, Plane};
use crate::mesh::{MeshOptions, Mesher};
use crate::quadric::Quadric;
use crate::registry::Registry;
use crate::solid::{BoolOp, Solid, SolidKind};
use crate::{nist, units};
use std::collections::HashMap;
use std::f64::consts::PI;

/// Options for [`from_geant4`].
#[derive(Clone, Debug)]
pub struct G4ToFlukaOptions {
    /// Logical volume to convert (default: the world volume).
    pub volume: Option<String>,
    /// Mesh resolution for solids converted through a convex decomposition.
    pub mesh: MeshOptions,
    /// FLUKA title.
    pub title: String,
}

impl Default for G4ToFlukaOptions {
    fn default() -> Self {
        G4ToFlukaOptions { volume: None, mesh: MeshOptions::default(), title: "rsg4ometry".into() }
    }
}

type Item = (bool, ZoneItem);

struct Ctx<'a> {
    reg: &'a Registry,
    mesher: Mesher<'a>,
    freg: FlukaRegistry,
    nbody: usize,
    nregion: usize,
    bodies: HashMap<String, String>,
    materials: HashMap<String, String>,
    warnings: Vec<String>,
}

/// Convert a Geant4 registry to FLUKA.
pub fn from_geant4(reg: &Registry, opts: &G4ToFlukaOptions) -> Result<Converted<FlukaRegistry>> {
    let root = match &opts.volume {
        Some(v) => v.clone(),
        None => reg.world_volume()?.to_string(),
    };
    let lv = reg.logical_volume(&root)?;
    let mut ctx = Ctx {
        reg,
        mesher: Mesher::with_options(reg, opts.mesh),
        freg: FlukaRegistry::new(),
        nbody: 0,
        nregion: 0,
        bodies: HashMap::new(),
        materials: HashMap::new(),
        warnings: Vec::new(),
    };
    ctx.freg.title = opts.title.clone();

    // black body enclosing everything
    let wmesh = ctx.mesher.solid(&lv.solid)?;
    let (lo, hi) = wmesh.bounding_box().ok_or_else(|| Error::Invalid(format!("world solid `{}` is empty", lv.solid)))?;
    let (c, h) = ((lo + hi) * 0.5, (hi - lo) * 0.5);
    let h = v3(h.x.max(1.0), h.y.max(1.0), h.z.max(1.0)) * 2.0;
    let blk = ctx.body(Body::Rpp { min: c - h, max: c + h }, "black body")?;

    let world = ctx.volume(&lv.name, &SolidSource::Named(lv.solid.clone()), &Affine::IDENTITY, &lv.name, 0)?;
    let zone = Zone::new().plus(&blk).minus_sub(world);
    let mut r = Region::new("BLKHOLE").with_zone(zone);
    r.comment = "black hole".into();
    ctx.freg.add_region(r)?;
    ctx.freg.assign_material("BLCKHOLE", "BLKHOLE");

    // move the black hole first, as is customary
    let bh = ctx.freg.regions.shift_remove("BLKHOLE").unwrap();
    ctx.freg.regions.shift_insert(0, "BLKHOLE".into(), bh);
    Ok(Converted { model: ctx.freg, warnings: ctx.warnings })
}

/// The cell `{n·x < w}` as a FLUKA plane body.
fn pla(p: &Plane) -> Body {
    simplify(Body::Pla { normal: p.normal, point: p.normal * p.w })
}

/// Use axis-aligned half-space bodies where possible.
fn simplify(b: Body) -> Body {
    if let Body::Pla { normal: n, point: p } = &b {
        let t = 1e-12;
        if (n.z - 1.0).abs() < t {
            return Body::Xyp { z: p.z };
        }
        if (n.y - 1.0).abs() < t {
            return Body::Xzp { y: p.y };
        }
        if (n.x - 1.0).abs() < t {
            return Body::Yzp { x: p.x };
        }
    }
    b
}

fn body_key(b: &Body) -> String {
    let r = |x: f64| if x.abs() < 1e-12 { 0.0 } else { (x * 1e9).round() / 1e9 };
    match b.fluka_parameters() {
        Ok(p) => format!("{} {:?}", b.type_name(), p.iter().map(|x| r(*x)).collect::<Vec<_>>()),
        Err(_) => format!("{b:?}"),
    }
}

/// FLUKA name for a Geant4 material: uppercase alphanumerics, ≤ 8 chars.
fn short_name(name: &str) -> String {
    let base = name.strip_prefix("G4_").unwrap_or(name);
    let mut s: String = base.chars().filter(|c| c.is_ascii_alphanumeric()).collect::<String>().to_ascii_uppercase();
    if s.is_empty() || !s.chars().next().unwrap().is_ascii_alphabetic() {
        s.insert(0, 'M');
    }
    s.truncate(8);
    s
}

impl<'a> Ctx<'a> {
    fn body(&mut self, b: Body, comment: &str) -> Result<String> {
        let b = simplify(b);
        let key = body_key(&b);
        if let Some(n) = self.bodies.get(&key) {
            return Ok(n.clone());
        }
        let name = format!("B{:04}", self.nbody);
        self.nbody += 1;
        self.freg.add_body_commented(&name, b, comment)?;
        self.bodies.insert(key, name.clone());
        Ok(name)
    }

    /// Body defined in a local frame, placed by `t`.
    fn tbody(&mut self, b: Body, t: &Affine, comment: &str) -> Result<String> {
        let b = b.transformed(t)?;
        self.body(b, comment)
    }

    fn plus(&mut self, b: Body, t: &Affine, comment: &str) -> Result<Item> {
        Ok((true, ZoneItem::Body(self.tbody(b, t, comment)?)))
    }

    fn minus(&mut self, b: Body, t: &Affine, comment: &str) -> Result<Item> {
        Ok((false, ZoneItem::Body(self.tbody(b, t, comment)?)))
    }

    /// Half space `n·(x - p) < 0` in the local frame.
    fn half(&mut self, n: Vec3, p: Vec3, t: &Affine, comment: &str) -> Result<Item> {
        self.plus(Body::Pla { normal: n.normalized(), point: p }, t, comment)
    }

    /// Items restricting to the azimuthal range `[s, s + d]`.
    fn phi_items(&mut self, s: f64, d: f64, t: &Affine, comment: &str) -> Result<Vec<Item>> {
        if d >= 2.0 * PI - 1e-12 {
            return Ok(vec![]);
        }
        let wedge = |c: &mut Self, s: f64, d: f64| -> Result<Vec<Item>> {
            let e = s + d;
            Ok(vec![
                c.half(v3(s.sin(), -s.cos(), 0.0), Vec3::ZERO, t, comment)?,
                c.half(v3(-e.sin(), e.cos(), 0.0), Vec3::ZERO, t, comment)?,
            ])
        };
        if d <= PI {
            wedge(self, s, d)
        } else {
            let items = wedge(self, s + d, 2.0 * PI - d)?;
            Ok(vec![(false, ZoneItem::Sub(vec![Zone { items }]))])
        }
    }

    /// Cone (or cylinder) between z = -dz and z = dz with radii r1, r2.
    fn cone(r1: f64, r2: f64, z1: f64, z2: f64) -> Body {
        let h = z2 - z1;
        if (r1 - r2).abs() < 1e-12 * (r1 + r2).max(1.0) {
            Body::Rcc { v: v3(0.0, 0.0, z1), h: v3(0.0, 0.0, h), r: r1 }
        } else if r1 > r2 {
            Body::Trc { v: v3(0.0, 0.0, z1), h: v3(0.0, 0.0, h), r1, r2 }
        } else {
            Body::Trc { v: v3(0.0, 0.0, z2), h: v3(0.0, 0.0, -h), r1: r2, r2: r1 }
        }
    }

    // ---------------------------------------------------------------- volumes

    /// Convert a placed volume (and recursively its daughters); returns
    /// the outer zones of the volume.
    fn volume(&mut self, lv_name: &str, solid: &SolidSource, t: &Affine, path: &str, depth: usize) -> Result<Vec<Zone>> {
        let lv = self.reg.logical_volume(lv_name)?;
        let outer = match solid {
            SolidSource::Named(n) => {
                let s = self.reg.solid(n)?;
                self.solid(s, t)?
            }
            SolidSource::Synthetic(s) => self.solid(s, t)?,
            SolidSource::Mesh(c) => self.mesh_zones(&c.transformed(t), &format!("{lv_name} cell"))?,
        };
        let mut zones = outer.clone();
        for d in &lv.daughters {
            for pv in expand_daughter(self.reg, lv_name, d, t, path, depth + 1)? {
                let dz = self.volume(&pv.logical, &pv.solid, &pv.transform, &pv.path, depth + 1)?;
                if dz.is_empty() {
                    continue;
                }
                for z in zones.iter_mut() {
                    z.items.push((false, ZoneItem::Sub(dz.clone())));
                }
            }
        }
        let name = format!("R{:04}", self.nregion);
        self.nregion += 1;
        if zones.is_empty() {
            self.warnings.push(format!("volume {path} has an empty solid: no region created"));
            return Ok(outer);
        }
        let mut r = Region::new(&name);
        r.zones = zones;
        r.comment = format!("{path} ({lv_name})");
        self.freg.add_region(r)?;
        let m = self.material(&lv.material)?;
        self.freg.assign_material(&m, &name);
        Ok(outer)
    }

    // ----------------------------------------------------------------- solids

    /// Zones of a solid placed by `t`: exact where possible, otherwise a
    /// convex-cell decomposition of its mesh.
    fn solid(&mut self, s: &Solid, t: &Affine) -> Result<Vec<Zone>> {
        match self.solid_exact(s, t) {
            Ok(z) => Ok(z),
            Err(Error::Unsupported(why)) => {
                self.warnings.push(format!("solid `{}` ({}) approximated by planes: {why}", s.name, s.type_name()));
                let c = self.mesher.build(s)?.transformed(t);
                self.mesh_zones(&c, &s.name)
            }
            Err(e) => Err(e),
        }
    }

    fn solid_exact(&mut self, s: &Solid, t: &Affine) -> Result<Vec<Zone>> {
        let reg = self.reg;
        let lu = units::unit_value(&s.lunit)?;
        let au = units::unit_value(&s.aunit)?;
        let l = |e: &crate::expr::Expr| -> Result<f64> { Ok(reg.eval(e)? * lu) };
        let a = |e: &crate::expr::Expr| -> Result<f64> { Ok(reg.eval(e)? * au) };
        let n = |e: &crate::expr::Expr| -> Result<f64> { reg.eval(e) };
        let c = s.name.clone();
        let c = c.as_str();
        let one = |items: Vec<Item>| vec![Zone { items }];
        let ez = v3(0.0, 0.0, 1.0);

        Ok(match &s.kind {
            SolidKind::Box { x, y, z } => {
                let h = v3(l(x)?, l(y)?, l(z)?) * 0.5;
                one(vec![self.plus(Body::Rpp { min: -h, max: h }, t, c)?])
            }
            SolidKind::Orb { r } => one(vec![self.plus(Body::Sph { centre: Vec3::ZERO, r: l(r)? }, t, c)?]),
            SolidKind::Tubs { rmin, rmax, z, startphi, deltaphi } => {
                let (r0, r1, dz) = (l(rmin)?, l(rmax)?, l(z)? / 2.0);
                let mut items = vec![self.plus(Self::cone(r1, r1, -dz, dz), t, c)?];
                if r0 > 0.0 {
                    items.push(self.minus(Self::cone(r0, r0, -dz, dz), t, c)?);
                }
                items.extend(self.phi_items(a(startphi)?, a(deltaphi)?, t, c)?);
                one(items)
            }
            SolidKind::CutTubs { rmin, rmax, z, startphi, deltaphi, low_x, low_y, low_z, high_x, high_y, high_z } => {
                let (r0, r1, dz) = (l(rmin)?, l(rmax)?, l(z)? / 2.0);
                let nl = v3(n(low_x)?, n(low_y)?, n(low_z)?).normalized();
                let nh = v3(n(high_x)?, n(high_y)?, n(high_z)?).normalized();
                let ext = |nn: Vec3| r1 * (nn.x * nn.x + nn.y * nn.y).sqrt() / nn.z.abs().max(1e-9);
                let (zl, zh) = (-dz - ext(nl) - 1.0, dz + ext(nh) + 1.0);
                let mut items = vec![
                    self.plus(Self::cone(r1, r1, zl, zh), t, c)?,
                    self.half(nl, v3(0.0, 0.0, -dz), t, c)?,
                    self.half(nh, v3(0.0, 0.0, dz), t, c)?,
                ];
                if r0 > 0.0 {
                    items.push(self.minus(Self::cone(r0, r0, zl, zh), t, c)?);
                }
                items.extend(self.phi_items(a(startphi)?, a(deltaphi)?, t, c)?);
                one(items)
            }
            SolidKind::Cons { rmin1, rmax1, rmin2, rmax2, z, startphi, deltaphi } => {
                let dz = l(z)? / 2.0;
                let (i1, o1, i2, o2) = (l(rmin1)?, l(rmax1)?, l(rmin2)?, l(rmax2)?);
                let mut items = vec![self.plus(Self::cone(o1, o2, -dz, dz), t, c)?];
                if i1 > 0.0 || i2 > 0.0 {
                    items.push(self.minus(Self::cone(i1, i2, -dz, dz), t, c)?);
                }
                items.extend(self.phi_items(a(startphi)?, a(deltaphi)?, t, c)?);
                one(items)
            }
            SolidKind::Sphere { rmin, rmax, startphi, deltaphi, starttheta, deltatheta } => {
                let (r0, r1) = (l(rmin)?, l(rmax)?);
                let (t1, dt) = (a(starttheta)?, a(deltatheta)?);
                let t2 = t1 + dt;
                let mut items = vec![self.plus(Body::Sph { centre: Vec3::ZERO, r: r1 }, t, c)?];
                if r0 > 0.0 {
                    items.push(self.minus(Body::Sph { centre: Vec3::ZERO, r: r0 }, t, c)?);
                }
                // exclude the polar cap θ < t1, keep the cap θ < t2
                if t1 > 1e-12 {
                    let cap = self.polar_cap(t1, t, c)?;
                    items.push(cap.complement());
                }
                if t2 < PI - 1e-12 {
                    items.push(self.polar_cap(t2, t, c)?.item());
                }
                items.extend(self.phi_items(a(startphi)?, a(deltaphi)?, t, c)?);
                one(items)
            }
            SolidKind::EllipticalTube { dx, dy, dz } => {
                let dz = l(dz)?;
                let b = Body::Rec { v: v3(0.0, 0.0, -dz), h: v3(0.0, 0.0, 2.0 * dz), r1: v3(l(dx)?, 0.0, 0.0), r2: v3(0.0, l(dy)?, 0.0) };
                one(vec![self.plus(b, t, c)?])
            }
            SolidKind::Ellipsoid { ax, by, cz, zcut1, zcut2 } => {
                let (ra, rb, rc) = (l(ax)?, l(by)?, l(cz)?);
                let (z1, z2) = (l(zcut1)?, l(zcut2)?);
                let mut items = vec![self.plus(ellipsoid(ra, rb, rc), t, c)?];
                if (z1 != 0.0 || z2 != 0.0) && z1 > -rc {
                    items.push(self.half(-ez, v3(0.0, 0.0, z1), t, c)?);
                }
                if (z1 != 0.0 || z2 != 0.0) && z2 < rc {
                    items.push(self.half(ez, v3(0.0, 0.0, z2), t, c)?);
                }
                one(items)
            }
            SolidKind::EllipticalCone { dx, dy, zmax, zcut } => {
                let (kx, ky, h) = (n(dx)?, n(dy)?, l(zmax)?);
                let zc = l(zcut)?.min(h);
                let q = Quadric::from_coefficients(1.0 / (kx * kx), 1.0 / (ky * ky), -1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 2.0 * h, -h * h);
                let h2 = v3(kx * (h + zc), ky * (h + zc), zc) * 1.001;
                one(vec![
                    self.plus(Body::Rpp { min: -h2, max: h2 }, t, c)?,
                    self.plus(Body::Qua(q), t, c)?,
                    self.half(-ez, v3(0.0, 0.0, -zc), t, c)?,
                    self.half(ez, v3(0.0, 0.0, zc), t, c)?,
                ])
            }
            SolidKind::Paraboloid { rlo, rhi, dz } => {
                let (r1, r2, dz) = (l(rlo)?, l(rhi)?, l(dz)?);
                let k1 = (r2 * r2 - r1 * r1) / (2.0 * dz);
                let k2 = (r2 * r2 + r1 * r1) / 2.0;
                let q = Quadric::from_coefficients(1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -k1, -k2);
                let rm = r1.max(r2) * 1.001;
                one(vec![
                    self.plus(Body::Rpp { min: v3(-rm, -rm, -dz * 1.001), max: v3(rm, rm, dz * 1.001) }, t, c)?,
                    self.plus(Body::Qua(q), t, c)?,
                    self.half(-ez, v3(0.0, 0.0, -dz), t, c)?,
                    self.half(ez, v3(0.0, 0.0, dz), t, c)?,
                ])
            }
            SolidKind::Hype { rmin, rmax, inst, outst, z } => {
                let (r0, r1, dz) = (l(rmin)?, l(rmax)?, l(z)? / 2.0);
                let (ti, to) = (a(inst)?.tan(), a(outst)?.tan());
                let hyp = |r: f64, tn: f64| {
                    if tn == 0.0 {
                        Body::Zcc { x: 0.0, y: 0.0, r }
                    } else {
                        Body::Qua(Quadric::from_coefficients(1.0, 1.0, -tn * tn, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -r * r))
                    }
                };
                let rm = (r1 * r1 + (dz * to).powi(2)).sqrt() * 1.001;
                let mut items = vec![
                    self.plus(Body::Rpp { min: v3(-rm, -rm, -dz * 1.001), max: v3(rm, rm, dz * 1.001) }, t, c)?,
                    self.plus(hyp(r1, to), t, c)?,
                    self.half(-ez, v3(0.0, 0.0, -dz), t, c)?,
                    self.half(ez, v3(0.0, 0.0, dz), t, c)?,
                ];
                if r0 > 0.0 || ti != 0.0 {
                    items.push(self.minus(hyp(r0, ti), t, c)?);
                }
                one(items)
            }
            SolidKind::Para { .. } | SolidKind::Trd { .. } | SolidKind::Trap { .. } | SolidKind::GenericTrap { .. } | SolidKind::Tet { .. } => {
                let m = self.mesher.build(s)?.transformed(t);
                let planes = convex_planes(&m).ok_or_else(|| Error::Unsupported("not convex".into()))?;
                let mut items = Vec::new();
                for p in planes {
                    items.push((true, ZoneItem::Body(self.body(pla(&p), c)?)));
                }
                one(items)
            }
            SolidKind::Polycone { startphi, deltaphi, zplanes } => {
                let phi = (a(startphi)?, a(deltaphi)?);
                let mut zones = Vec::new();
                for w in zplanes.windows(2) {
                    let (z1, z2) = (l(&w[0].z)?, l(&w[1].z)?);
                    if (z2 - z1).abs() < 1e-12 {
                        continue;
                    }
                    let ((zl, il, ol), (zh, ih, oh)) = if z1 < z2 {
                        ((z1, l(&w[0].rmin)?, l(&w[0].rmax)?), (z2, l(&w[1].rmin)?, l(&w[1].rmax)?))
                    } else {
                        ((z2, l(&w[1].rmin)?, l(&w[1].rmax)?), (z1, l(&w[0].rmin)?, l(&w[0].rmax)?))
                    };
                    if ol <= 0.0 && oh <= 0.0 {
                        continue;
                    }
                    let mut items = vec![self.plus(Self::cone(ol, oh, zl, zh), t, c)?];
                    if il > 0.0 || ih > 0.0 {
                        items.push(self.minus(Self::cone(il, ih, zl, zh), t, c)?);
                    }
                    items.extend(self.phi_items(phi.0, phi.1, t, c)?);
                    zones.push(Zone { items });
                }
                zones
            }
            SolidKind::Polyhedra { startphi, deltaphi, numsides, zplanes } => {
                let (sphi, dphi) = (a(startphi)?, a(deltaphi)?);
                let ns = n(numsides)?.round().max(1.0) as usize;
                let side = dphi / ns as f64;
                let full = dphi >= 2.0 * PI - 1e-12;
                if side > PI - 1e-9 {
                    return Err(Error::Unsupported("polyhedra side wider than π".into()));
                }
                let mut zones = Vec::new();
                for w in zplanes.windows(2) {
                    let (z1, z2) = (l(&w[0].z)?, l(&w[1].z)?);
                    if (z2 - z1).abs() < 1e-12 {
                        continue;
                    }
                    let (i1, o1, i2, o2) = (l(&w[0].rmin)?, l(&w[0].rmax)?, l(&w[1].rmin)?, l(&w[1].rmax)?);
                    let (zl, zh) = (z1.min(z2), z1.max(z2));
                    let caps = vec![self.half(-ez, v3(0.0, 0.0, zl), t, c)?, self.half(ez, v3(0.0, 0.0, zh), t, c)?];
                    // plane through radius r1 at z1 and r2 at z2 along direction u
                    let face = |u: Vec3, r1: f64, r2: f64| -> (Vec3, Vec3) {
                        let mut nn = u * (z2 - z1) - ez * (r2 - r1);
                        if z2 < z1 {
                            nn = -nn;
                        }
                        (nn.normalized(), u * r1 + ez * z1)
                    };
                    let dirs: Vec<Vec3> = (0..ns)
                        .map(|k| {
                            let p = sphi + (k as f64 + 0.5) * side;
                            v3(p.cos(), p.sin(), 0.0)
                        })
                        .collect();
                    let has_inner = i1 > 0.0 || i2 > 0.0;
                    if full {
                        let mut items = caps.clone();
                        for u in &dirs {
                            let (nn, p) = face(*u, o1, o2);
                            items.push(self.half(nn, p, t, c)?);
                        }
                        if has_inner {
                            let mut inner = Vec::new();
                            for u in &dirs {
                                let (nn, p) = face(*u, i1, i2);
                                inner.push(self.half(nn, p, t, c)?);
                            }
                            items.push((false, ZoneItem::Sub(vec![Zone { items: inner }])));
                        }
                        zones.push(Zone { items });
                    } else {
                        for (k, u) in dirs.iter().enumerate() {
                            let mut items = caps.clone();
                            let (nn, p) = face(*u, o1, o2);
                            items.push(self.half(nn, p, t, c)?);
                            if has_inner {
                                let (nn, p) = face(*u, i1, i2);
                                items.push(self.minus(Body::Pla { normal: nn, point: p }, t, c)?);
                            }
                            items.extend(self.phi_items(sphi + k as f64 * side, side, t, c)?);
                            zones.push(Zone { items });
                        }
                    }
                }
                zones
            }
            SolidKind::Torus { rmin, rmax, rtor, startphi, deltaphi } => {
                // polygonal torus (as meshed): one convex zone per segment
                let (r0, r1, rt) = (l(rmin)?, l(rmax)?, l(rtor)?);
                let (sphi, dphi) = (a(startphi)?, a(deltaphi)?.min(2.0 * PI));
                let ns = s.nslice.unwrap_or(self.mesher.opts.nslice).max(3);
                let nphi = ((ns as f64) * dphi / (2.0 * PI)).ceil().max(1.0) as usize;
                let nth = ns;
                let p = |r: f64, phi: f64, th: f64| -> Vec3 {
                    let rho = rt + r * th.cos();
                    v3(rho * phi.cos(), rho * phi.sin(), r * th.sin())
                };
                let mut zones = Vec::new();
                for k in 0..nphi {
                    let (a0, a1) = (sphi + dphi * k as f64 / nphi as f64, sphi + dphi * (k + 1) as f64 / nphi as f64);
                    let am = 0.5 * (a0 + a1);
                    let centre = v3(rt * am.cos(), rt * am.sin(), 0.0);
                    let ring = |cx: &mut Self, r: f64| -> Result<Vec<Item>> {
                        let mut items = Vec::new();
                        for j in 0..nth {
                            let (t0, t1) = (2.0 * PI * j as f64 / nth as f64, 2.0 * PI * (j + 1) as f64 / nth as f64);
                            let Some(mut pl) = Plane::from_points(p(r, a0, t0), p(r, a1, t0), p(r, a1, t1)) else { continue };
                            if pl.normal.dot(centre) - pl.w > 0.0 {
                                pl = Plane { normal: -pl.normal, w: -pl.w };
                            }
                            items.push(cx.half(pl.normal, pl.normal * pl.w, t, c)?);
                        }
                        Ok(items)
                    };
                    let mut items = ring(self, r1)?;
                    if r0 > 0.0 {
                        let inner = ring(self, r0)?;
                        items.push((false, ZoneItem::Sub(vec![Zone { items: inner }])));
                    }
                    items.extend(self.phi_items(a0, a1 - a0, t, c)?);
                    zones.push(Zone { items });
                }
                zones
            }
            SolidKind::Boolean { op, first, second, placement, first_placement } => {
                let ta = t.compose(&reg.placement_transform(first_placement)?);
                let tb = t.compose(&reg.placement_transform(placement)?);
                let za = self.solid(reg.solid(first)?, &ta)?;
                let zb = self.solid(reg.solid(second)?, &tb)?;
                match op {
                    BoolOp::Union => za.into_iter().chain(zb).collect(),
                    BoolOp::Subtraction => za
                        .into_iter()
                        .map(|mut z| {
                            z.items.push((false, ZoneItem::Sub(zb.clone())));
                            z
                        })
                        .collect(),
                    BoolOp::Intersection => {
                        let mut out = Vec::new();
                        for x in &za {
                            for y in &zb {
                                out.push(Zone { items: x.items.iter().chain(&y.items).cloned().collect() });
                            }
                        }
                        out
                    }
                }
            }
            SolidKind::MultiUnion { nodes } => {
                let mut out = Vec::new();
                for nd in nodes {
                    let tn = t.compose(&reg.placement_transform(&nd.placement)?);
                    out.extend(self.solid(reg.solid(&nd.solid)?, &tn)?);
                }
                out
            }
            SolidKind::Scaled { solid, scale } => {
                let sc = reg.eval_vecref(scale)?;
                let ts = t.compose(&Affine::new(Mat3::scale(sc), Vec3::ZERO));
                if ts.m.similarity_scale().is_none() {
                    return Err(Error::Unsupported("non-uniform scaling".into()));
                }
                self.solid(reg.solid(solid)?, &ts)?
            }
            _ => return Err(Error::Unsupported("no FLUKA body equivalent".into())),
        })
    }

    /// Region `θ < theta` (polar angle from +z) in the local frame.
    fn polar_cap(&mut self, theta: f64, t: &Affine, c: &str) -> Result<Cap> {
        let ez = v3(0.0, 0.0, 1.0);
        let cone = |th: f64| {
            let k = th.tan();
            Body::Qua(Quadric::from_coefficients(1.0, 1.0, -k * k, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0))
        };
        if (theta - PI / 2.0).abs() < 1e-12 {
            // z > 0
            return Ok(Cap::Items(vec![self.half(-ez, Vec3::ZERO, t, c)?], true));
        }
        if theta < PI / 2.0 {
            // inside the cone (x²+y² < tan²θ z²) and z > 0
            let q = self.minus(cone(theta), t, c)?;
            let z = self.half(-ez, Vec3::ZERO, t, c)?;
            Ok(Cap::Items(vec![(true, q.1), z], true))
        } else {
            // complement of {inside cone of π-θ and z < 0}
            let q = self.minus(cone(PI - theta), t, c)?;
            let z = self.half(ez, Vec3::ZERO, t, c)?;
            Ok(Cap::Items(vec![(true, q.1), z], false))
        }
    }

    /// Zones from the convex cells of a mesh (already in the global frame).
    fn mesh_zones(&mut self, m: &Csg, comment: &str) -> Result<Vec<Zone>> {
        let Some((lo, hi)) = m.bounding_box() else { return Ok(vec![]) };
        let pad = (hi - lo) * 0.1 + v3(1.0, 1.0, 1.0);
        let mut zones = Vec::new();
        for cell in m.convex_cells() {
            let Some(planes) = prune_cell(&cell, lo - pad, hi + pad) else { continue };
            let mut items = Vec::new();
            for p in planes {
                items.push((true, ZoneItem::Body(self.body(pla(&p), comment)?)));
            }
            if !items.is_empty() {
                zones.push(Zone { items });
            }
        }
        Ok(zones)
    }

    // -------------------------------------------------------------- materials

    fn material(&mut self, g4: &str) -> Result<String> {
        if let Some(n) = self.materials.get(g4) {
            return Ok(n.clone());
        }
        let name = self.material_uncached(g4)?;
        self.materials.insert(g4.to_string(), name.clone());
        Ok(name)
    }

    fn material_uncached(&mut self, g4: &str) -> Result<String> {
        if g4 == "G4_Galactic" {
            return Ok("VACUUM".into());
        }
        if let Some(b) = BUILTIN_COMPOUNDS.iter().find(|b| b.2 == g4) {
            return Ok(b.0.to_string());
        }
        let density = match self.reg.material_density(g4) {
            Ok(d) => d,
            Err(_) => {
                self.warnings.push(format!("material `{g4}` unknown: using VACUUM"));
                return Ok("VACUUM".into());
            }
        };
        let comp = match self.mass_fractions(g4) {
            Ok(c) => c,
            Err(e) => {
                self.warnings.push(format!("material `{g4}`: {e}: using VACUUM"));
                return Ok("VACUUM".into());
            }
        };
        // single element
        if comp.len() == 1 {
            let (z, a, _) = comp[0];
            if let Some(b) = BUILTIN_ELEMENTS.iter().find(|b| b.1 == z as f64 && z > 0)
                && (b.3 - density).abs() <= 1e-3 * density
            {
                return Ok(b.0.to_string());
            }
            let name = self.unique_material_name(g4);
            self.freg.add_material(FlukaMaterial::Element { name: name.clone(), z: z as f64, atomic_mass: Some(a), density, mass_number: None });
            return Ok(name);
        }
        let mut fractions = Vec::new();
        for (z, a, f) in comp {
            fractions.push((self.element_material(z, a)?, f));
        }
        let name = self.unique_material_name(g4);
        self.freg.add_material(FlukaMaterial::Compound { name: name.clone(), density, fractions, fraction_type: FractionType::Mass });
        Ok(name)
    }

    fn unique_material_name(&self, g4: &str) -> String {
        let base = short_name(g4);
        let mut name = base.clone();
        let mut i = 1;
        while self.freg.materials.contains_key(&name) {
            let suffix = i.to_string();
            let mut b = base.clone();
            b.truncate(8 - suffix.len());
            name = format!("{b}{suffix}");
            i += 1;
        }
        name
    }

    /// FLUKA material for an element used as a compound component.
    fn element_material(&mut self, z: u32, a: f64) -> Result<String> {
        if let Some(b) = BUILTIN_ELEMENTS.iter().find(|b| b.1 == z as f64 && z > 0 && (b.2 - a).abs() < 0.01 * a) {
            return Ok(b.0.to_string());
        }
        let key = format!("element:{z}:{a:.4}");
        if let Some(n) = self.materials.get(&key) {
            return Ok(n.clone());
        }
        let el = nist::element_by_z(z);
        let base = el.map(|e| e.2.to_string()).unwrap_or_else(|| format!("Z{z}"));
        let name = self.unique_material_name(&base);
        let density = el.map(|e| e.4).unwrap_or(1.0);
        self.freg.add_material(FlukaMaterial::Element { name: name.clone(), z: z as f64, atomic_mass: Some(a), density, mass_number: None });
        self.materials.insert(key, name.clone());
        Ok(name)
    }

    /// Elemental mass fractions `(Z, A g/mol, fraction)` of a material.
    fn mass_fractions(&self, name: &str) -> Result<Vec<(u32, f64, f64)>> {
        let reg = self.reg;
        let mut out: Vec<(u32, f64, f64)> = Vec::new();
        let mut add = |z: u32, a: f64, f: f64| {
            if let Some(e) = out.iter_mut().find(|e| e.0 == z && (e.1 - a).abs() < 1e-6) {
                e.2 += f;
            } else {
                out.push((z, a, f));
            }
        };
        match reg.materials.get(name) {
            Some(m) => match &m.kind {
                MaterialKind::Nist => return self.nist_fractions(name),
                MaterialKind::SingleElement { z, a } => {
                    let am = reg.eval_unit(&a.value, &a.unit)? / units::unit_value("g/mole")?;
                    add(reg.eval(z)?.round() as u32, am, 1.0);
                }
                MaterialKind::Mixture(comps) => {
                    let mut parts = Vec::new();
                    for c in comps {
                        let amount = reg.eval(&c.amount)?;
                        if reg.elements.contains_key(&c.reference) {
                            let (z, a) = self.element_za(&c.reference)?;
                            let mass = match c.kind {
                                ComponentKind::NAtoms => amount * a,
                                ComponentKind::MassFraction => amount,
                            };
                            parts.push(vec![(z, a, mass)]);
                        } else {
                            let sub = self.mass_fractions(&c.reference)?;
                            parts.push(sub.into_iter().map(|(z, a, f)| (z, a, f * amount)).collect());
                        }
                    }
                    for p in parts.into_iter().flatten() {
                        add(p.0, p.1, p.2);
                    }
                }
            },
            None => return self.nist_fractions(name),
        }
        let total: f64 = out.iter().map(|e| e.2).sum();
        if total <= 0.0 {
            return Err(Error::Invalid(format!("material `{name}` has no components")));
        }
        Ok(out.into_iter().map(|(z, a, f)| (z, a, f / total)).collect())
    }

    fn nist_fractions(&self, name: &str) -> Result<Vec<(u32, f64, f64)>> {
        let c = nist::composition(name).ok_or_else(|| Error::Unsupported(format!("composition of `{name}` unknown")))?;
        Ok(c.into_iter()
            .map(|(z, f)| (z, nist::element_by_z(z).map(|e| e.3).unwrap_or(2.0 * z as f64), f))
            .collect())
    }

    /// Z and molar mass (g/mol) of an element defined in the registry.
    fn element_za(&self, name: &str) -> Result<(u32, f64)> {
        let reg = self.reg;
        let e = reg.elements.get(name).ok_or_else(|| Error::undefined("element", name))?;
        let gmol = units::unit_value("g/mole")?;
        match &e.kind {
            ElementKind::Simple { z, a } => Ok((reg.eval(z)?.round() as u32, reg.eval_unit(&a.value, &a.unit)? / gmol)),
            ElementKind::Isotopes(list) => {
                let (mut z, mut sa, mut sf) = (0, 0.0, 0.0);
                for (iso, f) in list {
                    let i = reg.isotopes.get(iso).ok_or_else(|| Error::undefined("isotope", iso))?;
                    let f = reg.eval(f)?;
                    z = reg.eval(&i.z)?.round() as u32;
                    sa += f * reg.eval_unit(&i.a.value, &i.a.unit)? / gmol;
                    sf += f;
                }
                Ok((z, if sf > 0.0 { sa / sf } else { 0.0 }))
            }
        }
    }
}

/// A polar cap as zone items: `Items(items, true)` is the intersection of
/// the items; `Items(items, false)` is the complement of it.
enum Cap {
    Items(Vec<Item>, bool),
}

impl Cap {
    /// Item selecting the cap.
    fn item(self) -> Item {
        match self {
            Cap::Items(items, true) => (true, ZoneItem::Sub(vec![Zone { items }])),
            Cap::Items(items, false) => (false, ZoneItem::Sub(vec![Zone { items }])),
        }
    }
    /// Item selecting the complement of the cap.
    fn complement(self) -> Item {
        match self {
            Cap::Items(items, true) => (false, ZoneItem::Sub(vec![Zone { items }])),
            Cap::Items(items, false) => (true, ZoneItem::Sub(vec![Zone { items }])),
        }
    }
}

/// Body for an ellipsoid with semi-axes along x, y, z.
fn ellipsoid(a: f64, b: f64, c: f64) -> Body {
    let eq = |x: f64, y: f64| (x - y).abs() <= 1e-12 * x.abs().max(y.abs());
    if eq(a, b) && eq(b, c) {
        return Body::Sph { centre: Vec3::ZERO, r: a };
    }
    // prolate spheroids are FLUKA ELL bodies
    let prolate = |major: f64, minor: f64, axis: Vec3| {
        let f = (major * major - minor * minor).sqrt();
        Body::Ell { f1: axis * -f, f2: axis * f, length: 2.0 * major }
    };
    if eq(a, b) && c > a {
        return prolate(c, a, v3(0.0, 0.0, 1.0));
    }
    if eq(a, c) && b > a {
        return prolate(b, a, v3(0.0, 1.0, 0.0));
    }
    if eq(b, c) && a > b {
        return prolate(a, b, v3(1.0, 0.0, 0.0));
    }
    Body::Qua(Quadric::from_coefficients(1.0 / (a * a), 1.0 / (b * b), 1.0 / (c * c), 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -1.0))
}

/// Distinct face planes of a mesh, if it is convex.
fn convex_planes(m: &Csg) -> Option<Vec<Plane>> {
    let mut planes: Vec<Plane> = Vec::new();
    for p in &m.polygons {
        let pl = p.plane;
        if !planes.iter().any(|q| q.normal.dot(pl.normal) > 1.0 - 1e-10 && (q.w - pl.w).abs() < 1e-7 * (1.0 + pl.w.abs())) {
            planes.push(pl);
        }
    }
    let (lo, hi) = m.bounding_box()?;
    let tol = 1e-7 * (hi - lo).length().max(1.0);
    for pl in &planes {
        for p in &m.polygons {
            for v in &p.vertices {
                if pl.normal.dot(*v) - pl.w > tol {
                    return None;
                }
            }
        }
    }
    Some(planes)
}

/// Remove redundant planes from a convex cell `{n·x < w}` by clipping a
/// bounding box with them; `None` if the cell is empty.
fn prune_cell(planes: &[Plane], lo: Vec3, hi: Vec3) -> Option<Vec<Plane>> {
    let (uniq, faces) = convex_polytope(planes, lo, hi)?;
    let mut keep: Vec<usize> = faces.iter().filter_map(|(t, _)| *t).collect();
    keep.sort_unstable();
    keep.dedup();
    Some(keep.into_iter().map(|i| uniq[i]).collect())
}
