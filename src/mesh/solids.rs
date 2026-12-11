//! Polygon meshes for every Geant4 solid (pyg4ometry `pycsgmesh` /
//! `mesh()` methods of each solid).

use super::csg::Csg;
use super::triangulate::{signed_area, triangulate};
use crate::define::Placement;
use crate::error::{Error, Result};
use crate::expr::Expr;
use crate::math::{v3, Affine, Mat3, Vec3};
use crate::registry::Registry;
use crate::solid::{BoolOp, Solid, SolidKind};
use crate::units;
use std::cell::RefCell;
use std::collections::HashMap;
use std::f64::consts::PI;

type Loops = Vec<Vec<Vec3>>;

/// Mesh resolution settings (pyg4ometry's `nslice` / `nstack`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct MeshOptions {
    /// Number of segments for a full 2π revolution.
    pub nslice: usize,
    /// Number of segments in theta / along z for curved profiles.
    pub nstack: usize,
}

impl Default for MeshOptions {
    fn default() -> Self {
        MeshOptions { nslice: 16, nstack: 16 }
    }
}

/// Builds and caches solid meshes for a registry.
pub struct Mesher<'a> {
    pub reg: &'a Registry,
    pub opts: MeshOptions,
    cache: RefCell<HashMap<String, Csg>>,
}

impl<'a> Mesher<'a> {
    pub fn new(reg: &'a Registry) -> Self {
        Self::with_options(reg, MeshOptions::default())
    }
    pub fn with_options(reg: &'a Registry, opts: MeshOptions) -> Self {
        Mesher { reg, opts, cache: RefCell::new(HashMap::new()) }
    }

    /// Mesh of the named solid (cached).
    pub fn solid(&self, name: &str) -> Result<Csg> {
        if let Some(c) = self.cache.borrow().get(name) {
            return Ok(c.clone());
        }
        let s = self.reg.solid(name)?;
        let c = self.build(s)?;
        self.cache.borrow_mut().insert(name.to_string(), c.clone());
        Ok(c)
    }

    /// Mesh of an arbitrary solid (not cached; referenced solids are looked
    /// up in the registry).
    pub fn build(&self, s: &Solid) -> Result<Csg> {
        let reg = self.reg;
        let lu = units::unit_value(&s.lunit)?;
        let au = units::unit_value(&s.aunit)?;
        let l = |e: &Expr| -> Result<f64> { Ok(reg.eval(e)? * lu) };
        let a = |e: &Expr| -> Result<f64> { Ok(reg.eval(e)? * au) };
        let n = |e: &Expr| -> Result<f64> { reg.eval(e) };
        let ns = s.nslice.unwrap_or(self.opts.nslice).max(3);
        let nt = s.nstack.unwrap_or(self.opts.nstack).max(1);
        // `nslice` segments per full turn, on a fixed grid (see `phi_angles`)
        let seg = |_dphi: f64| -> usize { ns };

        let loops: Loops = match &s.kind {
            SolidKind::Box { x, y, z } => {
                let (hx, hy, hz) = (l(x)? / 2.0, l(y)? / 2.0, l(z)? / 2.0);
                hexahedron(trd_points(hx, hx, hy, hy, hz))
            }
            SolidKind::Tubs { rmin, rmax, z, startphi, deltaphi } => {
                let (r0, r1, dz) = (l(rmin)?, l(rmax)?, l(z)? / 2.0);
                let dphi = a(deltaphi)?;
                revolve_grid(&[[r0, -dz], [r1, -dz], [r1, dz], [r0, dz]], a(startphi)?, dphi, seg(dphi), 1.0)
            }
            SolidKind::CutTubs { rmin, rmax, z, startphi, deltaphi, low_x, low_y, low_z, high_x, high_y, high_z } => {
                let dphi = a(deltaphi)?;
                cut_tubs(
                    l(rmin)?,
                    l(rmax)?,
                    l(z)? / 2.0,
                    a(startphi)?,
                    dphi,
                    v3(n(low_x)?, n(low_y)?, n(low_z)?),
                    v3(n(high_x)?, n(high_y)?, n(high_z)?),
                    seg(dphi),
                )?
            }
            SolidKind::Cons { rmin1, rmax1, rmin2, rmax2, z, startphi, deltaphi } => {
                let dz = l(z)? / 2.0;
                let dphi = a(deltaphi)?;
                revolve_grid(
                    &[[l(rmin1)?, -dz], [l(rmax1)?, -dz], [l(rmax2)?, dz], [l(rmin2)?, dz]],
                    a(startphi)?,
                    dphi,
                    seg(dphi),
                    1.0,
                )
            }
            SolidKind::Para { x, y, z, alpha, theta, phi } => {
                let (dx, dy, dz) = (l(x)? / 2.0, l(y)? / 2.0, l(z)? / 2.0);
                let (ta, tt, ph) = (a(alpha)?.tan(), a(theta)?.tan(), a(phi)?);
                let mut p = [Vec3::ZERO; 8];
                for (i, pt) in p.iter_mut().enumerate() {
                    let sx = if i & 1 == 1 { 1.0 } else { -1.0 };
                    let sy = if i & 2 == 2 { 1.0 } else { -1.0 };
                    let sz = if i & 4 == 4 { 1.0 } else { -1.0 };
                    let (xx, yy, zz) = (sx * dx, sy * dy, sz * dz);
                    *pt = v3(xx + yy * ta + zz * tt * ph.cos(), yy + zz * tt * ph.sin(), zz);
                }
                hexahedron(p)
            }
            SolidKind::Trd { x1, x2, y1, y2, z } => {
                hexahedron(trd_points(l(x1)? / 2.0, l(x2)? / 2.0, l(y1)? / 2.0, l(y2)? / 2.0, l(z)? / 2.0))
            }
            SolidKind::Trap { z, theta, phi, y1, x1, x2, alpha1, y2, x3, x4, alpha2 } => hexahedron(trap_points(
                l(z)? / 2.0,
                a(theta)?,
                a(phi)?,
                l(y1)? / 2.0,
                l(x1)? / 2.0,
                l(x2)? / 2.0,
                a(alpha1)?,
                l(y2)? / 2.0,
                l(x3)? / 2.0,
                l(x4)? / 2.0,
                a(alpha2)?,
            )),
            SolidKind::Sphere { rmin, rmax, startphi, deltaphi, starttheta, deltatheta } => {
                let (r0, r1) = (l(rmin)?, l(rmax)?);
                let (t0, dt) = (a(starttheta)?, a(deltatheta)?);
                let t1 = (t0 + dt).min(PI);
                let dphi = a(deltaphi)?;
                let nth = ((nt as f64) * (t1 - t0) / PI).ceil().max(1.0) as usize;
                let mut prof = Vec::new();
                for i in 0..=nth {
                    let t = t0 + (t1 - t0) * i as f64 / nth as f64;
                    prof.push([r1 * t.sin(), r1 * t.cos()]);
                }
                for i in (0..=nth).rev() {
                    let t = t0 + (t1 - t0) * i as f64 / nth as f64;
                    prof.push([r0 * t.sin(), r0 * t.cos()]);
                }
                revolve_grid(&prof, a(startphi)?, dphi, seg(dphi), 1.0)
            }
            SolidKind::Orb { r } => {
                let r = l(r)?;
                let prof: Vec<[f64; 2]> = (0..=nt)
                    .map(|i| {
                        let t = PI * i as f64 / nt as f64;
                        [r * t.sin(), r * t.cos()]
                    })
                    .collect();
                revolve(&prof, 0.0, 2.0 * PI, ns, 1.0)
            }
            SolidKind::Torus { rmin, rmax, rtor, startphi, deltaphi } => {
                let dphi = a(deltaphi)?;
                // pyg4ometry's torus defaults: 50 phi slices, 10 stacks
                // around the tube
                let nphi = s.nslice.unwrap_or(self.opts.nslice.max(50)).max(3);
                let ntube = s.nstack.unwrap_or(self.opts.nstack.max(10)).max(3);
                torus(l(rmin)?, l(rmax)?, l(rtor)?, a(startphi)?, dphi, nphi, ntube)
            }
            SolidKind::EllipticalTube { dx, dy, dz } => {
                let dz = l(dz)?;
                let lp = revolve(&[[0.0, -dz], [1.0, -dz], [1.0, dz], [0.0, dz]], 0.0, 2.0 * PI, ns, 1.0);
                scale_loops(lp, v3(l(dx)?, l(dy)?, 1.0))
            }
            SolidKind::Ellipsoid { ax, by, cz, zcut1, zcut2 } => {
                let c = l(cz)?;
                let (mut zb, mut zt) = (l(zcut1)?, l(zcut2)?);
                if zb == 0.0 && zt == 0.0 {
                    zb = -c;
                    zt = c;
                }
                let zb = zb.max(-c);
                let zt = zt.min(c);
                if zb >= zt {
                    return Err(Error::Invalid(format!("ellipsoid `{}` has empty z range", s.name)));
                }
                let (tt, tb) = ((zt / c).acos(), (zb / c).acos());
                let mut prof = vec![[0.0, zt]];
                for i in 0..=nt {
                    let t = tt + (tb - tt) * i as f64 / nt as f64;
                    prof.push([t.sin(), c * t.cos()]);
                }
                prof.push([0.0, zb]);
                scale_loops(revolve(&prof, 0.0, 2.0 * PI, ns, 1.0), v3(l(ax)?, l(by)?, 1.0))
            }
            SolidKind::EllipticalCone { dx, dy, zmax, zcut } => {
                let h = l(zmax)?;
                let zc = l(zcut)?.min(h);
                let prof = [[0.0, -zc], [h + zc, -zc], [h - zc, zc], [0.0, zc]];
                scale_loops(revolve(&prof, 0.0, 2.0 * PI, ns, 1.0), v3(n(dx)?, n(dy)?, 1.0))
            }
            SolidKind::Paraboloid { rlo, rhi, dz } => {
                let (r1, r2, dz) = (l(rlo)?, l(rhi)?, l(dz)?);
                let k1 = (r2 * r2 - r1 * r1) / (2.0 * dz);
                let k2 = (r2 * r2 + r1 * r1) / 2.0;
                let mut prof = vec![[0.0, -dz]];
                for i in 0..=nt {
                    let z = -dz + 2.0 * dz * i as f64 / nt as f64;
                    prof.push([(k1 * z + k2).max(0.0).sqrt(), z]);
                }
                prof.push([0.0, dz]);
                revolve(&prof, 0.0, 2.0 * PI, ns, 1.0)
            }
            SolidKind::Hype { rmin, rmax, inst, outst, z } => {
                let (r0, r1, dz) = (l(rmin)?, l(rmax)?, l(z)? / 2.0);
                let (ti, to) = (a(inst)?.tan(), a(outst)?.tan());
                let mut prof = Vec::new();
                for i in 0..=nt {
                    let z = -dz + 2.0 * dz * i as f64 / nt as f64;
                    prof.push([(r1 * r1 + (z * to).powi(2)).sqrt(), z]);
                }
                for i in (0..=nt).rev() {
                    let z = -dz + 2.0 * dz * i as f64 / nt as f64;
                    prof.push([(r0 * r0 + (z * ti).powi(2)).sqrt(), z]);
                }
                revolve(&prof, 0.0, 2.0 * PI, ns, 1.0)
            }
            SolidKind::TwistedBox { twist, x, y, z } => {
                let (hx, hy, dz) = (l(x)? / 2.0, l(y)? / 2.0, l(z)? / 2.0);
                let q = [[-hx, -hy], [hx, -hy], [hx, hy], [-hx, hy]];
                twisted_loft(&q, &q, [0.0, 0.0], [0.0, 0.0], dz, a(twist)?, nt)
            }
            SolidKind::TwistedTrd { twist, x1, x2, y1, y2, z } => {
                let (a1, a2, b1, b2, dz) = (l(x1)? / 2.0, l(x2)? / 2.0, l(y1)? / 2.0, l(y2)? / 2.0, l(z)? / 2.0);
                let q0 = [[-a1, -b1], [a1, -b1], [a1, b1], [-a1, b1]];
                let q1 = [[-a2, -b2], [a2, -b2], [a2, b2], [-a2, b2]];
                twisted_loft(&q0, &q1, [0.0, 0.0], [0.0, 0.0], dz, a(twist)?, nt)
            }
            SolidKind::TwistedTrap { twist, z, theta, phi, y1, x1, x2, y2, x3, x4, alpha } => {
                let dz = l(z)? / 2.0;
                let (th, ph, al) = (a(theta)?, a(phi)?, a(alpha)?);
                let p = trap_points(
                    dz,
                    0.0,
                    0.0,
                    l(y1)? / 2.0,
                    l(x1)? / 2.0,
                    l(x2)? / 2.0,
                    al,
                    l(y2)? / 2.0,
                    l(x3)? / 2.0,
                    l(x4)? / 2.0,
                    al,
                );
                let q0 = [[p[0].x, p[0].y], [p[1].x, p[1].y], [p[3].x, p[3].y], [p[2].x, p[2].y]];
                let q1 = [[p[4].x, p[4].y], [p[5].x, p[5].y], [p[7].x, p[7].y], [p[6].x, p[6].y]];
                let c = [dz * th.tan() * ph.cos(), dz * th.tan() * ph.sin()];
                twisted_loft(&q0, &q1, [-c[0], -c[1]], c, dz, a(twist)?, nt)
            }
            SolidKind::TwistedTubs { twist, endinnerrad, endouterrad, zlen, phi } => {
                let (ri, ro, dz) = (l(endinnerrad)?, l(endouterrad)?, l(zlen)? / 2.0);
                let (tw, dphi) = (a(twist)?, a(phi)?);
                let na = seg(dphi);
                let mut cap = Vec::new();
                for i in 0..=na {
                    let p = -dphi / 2.0 + dphi * i as f64 / na as f64;
                    cap.push([ro * p.cos(), ro * p.sin()]);
                }
                for i in (0..=na).rev() {
                    let p = -dphi / 2.0 + dphi * i as f64 / na as f64;
                    cap.push([ri * p.cos(), ri * p.sin()]);
                }
                let rot = |q: [f64; 2], ang: f64| -> Vec3 {
                    let (s, c) = ang.sin_cos();
                    v3(q[0] * c - q[1] * s, q[0] * s + q[1] * c, 0.0)
                };
                let sections: Vec<Vec<Vec3>> = (0..=nt)
                    .map(|k| {
                        let t = k as f64 / nt as f64;
                        cap.iter()
                            .map(|q| {
                                let b = rot(*q, -tw / 2.0);
                                let top = rot(*q, tw / 2.0);
                                let p = b.lerp(top, t);
                                v3(p.x, p.y, -dz + 2.0 * dz * t)
                            })
                            .collect()
                    })
                    .collect();
                loft(sections)
            }
            SolidKind::GenericTrap { v1x, v1y, v2x, v2y, v3x, v3y, v4x, v4y, v5x, v5y, v6x, v6y, v7x, v7y, v8x, v8y, dz } => {
                let dz = l(dz)?;
                let xs = [v1x, v2x, v3x, v4x, v5x, v6x, v7x, v8x];
                let ys = [v1y, v2y, v3y, v4y, v5y, v6y, v7y, v8y];
                let mut p = [[0.0; 2]; 8];
                for i in 0..8 {
                    p[i] = [l(xs[i])?, l(ys[i])?];
                }
                // twisted if any side is not planar
                let mut twisted = false;
                for i in 0..4 {
                    let j = (i + 1) % 4;
                    let a0 = v3(p[i][0], p[i][1], -dz);
                    let a1 = v3(p[j][0], p[j][1], -dz);
                    let b0 = v3(p[i + 4][0], p[i + 4][1], dz);
                    let b1 = v3(p[j + 4][0], p[j + 4][1], dz);
                    if !coplanar4(a0, a1, b1, b0) {
                        twisted = true;
                    }
                }
                let nsl = if twisted { nt } else { 1 };
                let sections = (0..=nsl)
                    .map(|k| {
                        let t = k as f64 / nsl as f64;
                        (0..4)
                            .map(|i| {
                                let x = p[i][0] + (p[i + 4][0] - p[i][0]) * t;
                                let y = p[i][1] + (p[i + 4][1] - p[i][1]) * t;
                                v3(x, y, -dz + 2.0 * dz * t)
                            })
                            .collect()
                    })
                    .collect();
                loft(sections)
            }
            SolidKind::Polycone { startphi, deltaphi, zplanes } => {
                let dphi = a(deltaphi)?;
                let prof = zplane_profile(zplanes.iter().map(|z| Ok((l(&z.rmin)?, l(&z.rmax)?, l(&z.z)?))))?;
                revolve_grid(&prof, a(startphi)?, dphi, seg(dphi), 1.0)
            }
            SolidKind::GenericPolycone { startphi, deltaphi, rz } => {
                let dphi = a(deltaphi)?;
                let prof = rz.iter().map(|p| Ok([l(&p.r)?, l(&p.z)?])).collect::<Result<Vec<_>>>()?;
                revolve_grid(&prof, a(startphi)?, dphi, seg(dphi), 1.0)
            }
            SolidKind::Polyhedra { startphi, deltaphi, numsides, zplanes } => {
                let dphi = a(deltaphi)?;
                let nside = n(numsides)?.round().max(1.0) as usize;
                let prof = zplane_profile(zplanes.iter().map(|z| Ok((l(&z.rmin)?, l(&z.rmax)?, l(&z.z)?))))?;
                let scale = 1.0 / (dphi / (2.0 * nside as f64)).cos();
                revolve(&prof, a(startphi)?, dphi, nside, scale)
            }
            SolidKind::GenericPolyhedra { startphi, deltaphi, numsides, rz } => {
                let dphi = a(deltaphi)?;
                let nside = n(numsides)?.round().max(1.0) as usize;
                let prof = rz.iter().map(|p| Ok([l(&p.r)?, l(&p.z)?])).collect::<Result<Vec<_>>>()?;
                revolve(&prof, a(startphi)?, dphi, nside, 1.0)
            }
            SolidKind::Tet { vertices } => {
                // Geant4 scales the vertex positions by the solid's lunit
                let p: Vec<Vec3> = vertices.iter().map(|v| Ok(reg.eval_vecref(&crate::VecRef::Ref(v.clone()))? * lu)).collect::<Result<_>>()?;
                let mut loops = Vec::new();
                for (i, j, k, o) in [(0, 1, 2, 3), (0, 1, 3, 2), (0, 2, 3, 1), (1, 2, 3, 0)] {
                    let nrm = (p[j] - p[i]).cross(p[k] - p[i]);
                    if nrm.dot(p[o] - p[i]) > 0.0 {
                        loops.push(vec![p[i], p[k], p[j]]);
                    } else {
                        loops.push(vec![p[i], p[j], p[k]]);
                    }
                }
                loops
            }
            SolidKind::ExtrudedSolid { polygon, sections } => {
                let poly = polygon.iter().map(|q| Ok([l(&q[0])?, l(&q[1])?])).collect::<Result<Vec<_>>>()?;
                let mut secs = sections
                    .iter()
                    .map(|s| Ok((l(&s.z)?, l(&s.x_offset)?, l(&s.y_offset)?, n(&s.scale)?)))
                    .collect::<Result<Vec<_>>>()?;
                secs.sort_by(|a, b| a.0.total_cmp(&b.0));
                let sections = secs
                    .iter()
                    .map(|(z, x0, y0, sc)| poly.iter().map(|q| v3(q[0] * sc + x0, q[1] * sc + y0, *z)).collect())
                    .collect();
                loft(sections)
            }
            SolidKind::Tessellated { facets } => {
                let mut loops = Vec::new();
                for f in facets {
                    let mut v: Vec<Vec3> =
                        f.vertices.iter().map(|n| Ok(reg.eval_vecref(&crate::VecRef::Ref(n.clone()))? * lu)).collect::<Result<_>>()?;
                    if f.relative {
                        let v0 = v[0];
                        for p in v.iter_mut().skip(1) {
                            *p += v0;
                        }
                    }
                    loops.push(v);
                }
                loops
            }
            SolidKind::Boolean { op, first, second, placement, first_placement } => {
                let mut a = self.solid(first)?;
                if !first_placement.is_identity() {
                    a = a.transformed(&reg.placement_transform(first_placement)?);
                }
                let b = self.solid(second)?.transformed(&reg.placement_transform(placement)?);
                return Ok(match op {
                    BoolOp::Union => a.union(&b),
                    BoolOp::Subtraction => a.subtract(&b),
                    BoolOp::Intersection => a.intersect(&b),
                });
            }
            SolidKind::MultiUnion { nodes } => {
                let mut acc = Csg::default();
                for nd in nodes {
                    let c = self.solid(&nd.solid)?.transformed(&reg.placement_transform(&nd.placement)?);
                    acc = acc.union(&c);
                }
                return Ok(acc);
            }
            SolidKind::Scaled { solid, scale } => {
                let sc = reg.eval_vecref(scale)?;
                return Ok(self.solid(solid)?.transformed(&Affine::new(Mat3::scale(sc), Vec3::ZERO)));
            }
        };
        Ok(Csg::from_loops(loops))
    }

    /// Mesh of a solid placed with a GDML placement.
    pub fn placed(&self, solid: &str, p: &Placement) -> Result<Csg> {
        Ok(self.solid(solid)?.transformed(&self.reg.placement_transform(p)?))
    }
}

// ------------------------------------------------------------------ builders

/// Vertices of a G4Trd (half lengths) in G4Trap vertex order.
pub fn trd_points(dx1: f64, dx2: f64, dy1: f64, dy2: f64, dz: f64) -> [Vec3; 8] {
    [
        v3(-dx1, -dy1, -dz),
        v3(dx1, -dy1, -dz),
        v3(-dx1, dy1, -dz),
        v3(dx1, dy1, -dz),
        v3(-dx2, -dy2, dz),
        v3(dx2, -dy2, dz),
        v3(-dx2, dy2, dz),
        v3(dx2, dy2, dz),
    ]
}

/// Vertices of a G4Trap (half lengths), in the order
/// (-x-y-z, +x-y-z, -x+y-z, +x+y-z, same at +z).
#[allow(clippy::too_many_arguments)]
pub fn trap_points(
    dz: f64,
    theta: f64,
    phi: f64,
    dy1: f64,
    dx1: f64,
    dx2: f64,
    alp1: f64,
    dy2: f64,
    dx3: f64,
    dx4: f64,
    alp2: f64,
) -> [Vec3; 8] {
    let ttc = theta.tan() * phi.cos();
    let tts = theta.tan() * phi.sin();
    let (ta1, ta2) = (alp1.tan(), alp2.tan());
    [
        v3(-dz * ttc - dy1 * ta1 - dx1, -dz * tts - dy1, -dz),
        v3(-dz * ttc - dy1 * ta1 + dx1, -dz * tts - dy1, -dz),
        v3(-dz * ttc + dy1 * ta1 - dx2, -dz * tts + dy1, -dz),
        v3(-dz * ttc + dy1 * ta1 + dx2, -dz * tts + dy1, -dz),
        v3(dz * ttc - dy2 * ta2 - dx3, dz * tts - dy2, dz),
        v3(dz * ttc - dy2 * ta2 + dx3, dz * tts - dy2, dz),
        v3(dz * ttc + dy2 * ta2 - dx4, dz * tts + dy2, dz),
        v3(dz * ttc + dy2 * ta2 + dx4, dz * tts + dy2, dz),
    ]
}

fn coplanar4(a: Vec3, b: Vec3, c: Vec3, d: Vec3) -> bool {
    let n = (b - a).cross(c - a);
    let n2 = (c - a).cross(d - a);
    let nn = if n.length() > n2.length() { n } else { n2 };
    let l = nn.length();
    if l < 1e-300 {
        return true;
    }
    let scale = (b - a).length().max((c - a).length()).max((d - a).length()).max(1e-300);
    let dist = |p: Vec3| (nn / l).dot(p - a).abs();
    dist(d) < 1e-9 * scale && dist(b) < 1e-9 * scale && dist(c) < 1e-9 * scale
}

/// Push a quad, splitting it into triangles when non-planar.
fn push_quad(out: &mut Loops, a: Vec3, b: Vec3, c: Vec3, d: Vec3) {
    if coplanar4(a, b, c, d) {
        out.push(vec![a, b, c, d]);
    } else {
        // fan around the centre of the bilinear patch: second-order accurate
        let m = (a + b + c + d) * 0.25;
        out.push(vec![a, b, m]);
        out.push(vec![b, c, m]);
        out.push(vec![c, d, m]);
        out.push(vec![d, a, m]);
    }
}

/// Faces of a hexahedron given in G4Trap vertex order.
pub fn hexahedron(p: [Vec3; 8]) -> Loops {
    let faces = [[0, 2, 3, 1], [4, 5, 7, 6], [0, 1, 5, 4], [2, 6, 7, 3], [0, 4, 6, 2], [1, 3, 7, 5]];
    let mut out = Vec::new();
    for f in faces {
        push_quad(&mut out, p[f[0]], p[f[1]], p[f[2]], p[f[3]]);
    }
    out
}

fn clean2d(p: &[[f64; 2]]) -> Vec<[f64; 2]> {
    let mut v: Vec<[f64; 2]> = Vec::with_capacity(p.len());
    for q in p {
        if v.last().is_none_or(|l| (l[0] - q[0]).abs() > 1e-12 || (l[1] - q[1]).abs() > 1e-12) {
            v.push(*q);
        }
    }
    while v.len() > 1 && {
        let (f, l) = (v[0], v[v.len() - 1]);
        (f[0] - l[0]).abs() <= 1e-12 && (f[1] - l[1]).abs() <= 1e-12
    } {
        v.pop();
    }
    v
}

/// Revolve a closed (r, z) profile around the z axis.
/// `rscale` multiplies radii at the phi divisions (used for polyhedra).
/// Angles at which a phi range is sliced: `n` slices per full turn on the
/// fixed grid `k·2π/n`, plus the range's ends. (pyg4ometry instead slices
/// the range itself in `n`; a fixed grid makes the sectors of a phi
/// division tile the full solid exactly and puts vertices on the axes.)
pub fn phi_angles(sphi: f64, dphi: f64, n: usize) -> Vec<f64> {
    let n = n.max(3);
    let step = 2.0 * PI / n as f64;
    if dphi.abs() >= 2.0 * PI - 1e-9 {
        return (0..=n).map(|k| k as f64 * step).collect();
    }
    let (a, b) = if dphi >= 0.0 { (sphi, sphi + dphi) } else { (sphi + dphi, sphi) };
    let eps = 1e-3 * step;
    let mut out = vec![a];
    let mut k = (a / step).floor() as i64 + 1;
    while (k as f64) * step < b - eps {
        let t = k as f64 * step;
        if t > a + eps {
            out.push(t);
        }
        k += 1;
    }
    out.push(b);
    if dphi < 0.0 {
        out.reverse();
    }
    out
}

/// Surface of revolution of the (r, z) `profile` over `[sphi, sphi+dphi]`
/// with `nseg` slices per full turn on the fixed grid of [`phi_angles`].
pub fn revolve_grid(profile: &[[f64; 2]], sphi: f64, dphi: f64, nseg: usize, rscale: f64) -> Loops {
    revolve_at(profile, &phi_angles(sphi, dphi, nseg), dphi.abs() >= 2.0 * PI - 1e-9, rscale)
}

/// Surface of revolution of the (r, z) `profile` over `[sphi, sphi+dphi]`
/// cut in `nseg` equal slices (polyhedra sides).
pub fn revolve(profile: &[[f64; 2]], sphi: f64, dphi: f64, nseg: usize, rscale: f64) -> Loops {
    let dphi = dphi.clamp(-2.0 * PI, 2.0 * PI);
    let nseg = nseg.max(1);
    let angles: Vec<f64> = (0..=nseg).map(|k| sphi + dphi * k as f64 / nseg as f64).collect();
    revolve_at(profile, &angles, dphi.abs() >= 2.0 * PI - 1e-9, rscale)
}

fn revolve_at(profile: &[[f64; 2]], angles: &[f64], full: bool, rscale: f64) -> Loops {
    let mut prof: Vec<[f64; 2]> = clean2d(profile).into_iter().map(|p| [p[0].max(0.0), p[1]]).collect();
    if prof.len() < 3 {
        return vec![];
    }
    if signed_area(&prof) < 0.0 {
        prof.reverse();
    }
    let nseg = angles.len() - 1;
    let pt = |q: [f64; 2], phi: f64| -> Vec3 {
        let r = q[0] * rscale;
        v3(r * phi.cos(), r * phi.sin(), q[1])
    };
    let mut out = Vec::new();
    let np = prof.len();
    for i in 0..np {
        let (a, b) = (prof[i], prof[(i + 1) % np]);
        if a[0] == 0.0 && b[0] == 0.0 {
            continue;
        }
        for k in 0..nseg {
            let (p0, p1) = (angles[k], angles[k + 1]);
            out.push(vec![pt(a, p0), pt(a, p1), pt(b, p1), pt(b, p0)]);
        }
    }
    if !full {
        let tris = triangulate(&prof);
        let (p0, p1) = (angles[0], angles[nseg]);
        for t in &tris {
            out.push(vec![pt(prof[t[0]], p0), pt(prof[t[1]], p0), pt(prof[t[2]], p0)]);
            out.push(vec![pt(prof[t[2]], p1), pt(prof[t[1]], p1), pt(prof[t[0]], p1)]);
        }
    }
    out
}

/// Profile of a polycone/polyhedra from z-planes (rmin, rmax, z).
fn zplane_profile(planes: impl Iterator<Item = Result<(f64, f64, f64)>>) -> Result<Vec<[f64; 2]>> {
    let planes: Vec<(f64, f64, f64)> = planes.collect::<Result<_>>()?;
    if planes.len() < 2 {
        return Err(Error::Invalid("polycone/polyhedra needs at least two z-planes".into()));
    }
    let mut prof: Vec<[f64; 2]> = planes.iter().map(|p| [p.1, p.2]).collect();
    prof.extend(planes.iter().rev().map(|p| [p.0, p.2]));
    Ok(prof)
}

/// Join a stack of polygons with equal vertex counts into a closed solid.
pub fn loft(mut sections: Vec<Vec<Vec3>>) -> Loops {
    if sections.len() < 2 || sections[0].len() < 3 {
        return vec![];
    }
    if sections[0][0].z > sections[sections.len() - 1][0].z {
        sections.reverse();
    }
    let area = |s: &Vec<Vec3>| signed_area(&s.iter().map(|p| [p.x, p.y]).collect::<Vec<_>>());
    let ref_area = sections.iter().map(area).max_by(|a, b| a.abs().total_cmp(&b.abs())).unwrap_or(0.0);
    if ref_area < 0.0 {
        for s in &mut sections {
            s.reverse();
        }
    }
    let n = sections[0].len();
    let mut out = Vec::new();
    for k in 0..sections.len() - 1 {
        let (s0, s1) = (&sections[k], &sections[k + 1]);
        for i in 0..n {
            let j = (i + 1) % n;
            push_quad(&mut out, s0[i], s0[j], s1[j], s1[i]);
        }
    }
    for (idx, top) in [(0usize, false), (sections.len() - 1, true)] {
        let s = &sections[idx];
        let z = s[0].z;
        let p2 = clean2d(&s.iter().map(|p| [p.x, p.y]).collect::<Vec<_>>());
        for t in triangulate(&p2) {
            let tri = [t[0], t[1], t[2]].map(|i| v3(p2[i][0], p2[i][1], z));
            if top {
                out.push(tri.to_vec());
            } else {
                out.push(vec![tri[2], tri[1], tri[0]]);
            }
        }
    }
    out
}

/// Loft between two quadrilaterals (bottom at -dz, top at +dz) with a
/// linear twist about the moving section centre.
fn twisted_loft(q0: &[[f64; 2]; 4], q1: &[[f64; 2]; 4], c0: [f64; 2], c1: [f64; 2], dz: f64, twist: f64, nt: usize) -> Loops {
    let ns = if twist == 0.0 { 1 } else { nt.max(1) };
    let sections = (0..=ns)
        .map(|k| {
            let t = k as f64 / ns as f64;
            let ang = -twist / 2.0 + twist * t;
            let (s, c) = ang.sin_cos();
            let cx = c0[0] + (c1[0] - c0[0]) * t;
            let cy = c0[1] + (c1[1] - c0[1]) * t;
            (0..4)
                .map(|i| {
                    let x = q0[i][0] + (q1[i][0] - q0[i][0]) * t;
                    let y = q0[i][1] + (q1[i][1] - q0[i][1]) * t;
                    v3(x * c - y * s + cx, x * s + y * c + cy, -dz + 2.0 * dz * t)
                })
                .collect()
        })
        .collect();
    loft(sections)
}

fn scale_loops(loops: Loops, s: Vec3) -> Loops {
    loops.into_iter().map(|l| l.into_iter().map(|p| p.mul_elem(s)).collect()).collect()
}

#[allow(clippy::too_many_arguments)]
fn cut_tubs(rmin: f64, rmax: f64, dz: f64, sphi: f64, dphi: f64, nl: Vec3, nh: Vec3, nseg: usize) -> Result<Loops> {
    if nl.z == 0.0 || nh.z == 0.0 {
        return Err(Error::Invalid("cutTube normals must have a non-zero z component".into()));
    }
    let zl = |x: f64, y: f64| -dz - (nl.x * x + nl.y * y) / nl.z;
    let zh = |x: f64, y: f64| dz - (nh.x * x + nh.y * y) / nh.z;
    let full = dphi.abs() >= 2.0 * PI - 1e-9;
    let dphi = dphi.min(2.0 * PI);
    let p = |r: f64, phi: f64, low: bool| -> Vec3 {
        let (x, y) = (r * phi.cos(), r * phi.sin());
        v3(x, y, if low { zl(x, y) } else { zh(x, y) })
    };
    let angles = phi_angles(sphi, dphi, nseg);
    let mut out = Vec::new();
    for w in angles.windows(2) {
        let (a0, a1) = (w[0], w[1]);
        let (o0l, o1l, o0h, o1h) = (p(rmax, a0, true), p(rmax, a1, true), p(rmax, a0, false), p(rmax, a1, false));
        let (i0l, i1l, i0h, i1h) = (p(rmin, a0, true), p(rmin, a1, true), p(rmin, a0, false), p(rmin, a1, false));
        out.push(vec![o0l, o1l, o1h]);
        out.push(vec![o0l, o1h, o0h]);
        if rmin > 0.0 {
            out.push(vec![i0h, i1h, i1l]);
            out.push(vec![i0h, i1l, i0l]);
        }
        out.push(vec![o0l, i0l, i1l, o1l]);
        out.push(vec![o1h, i1h, i0h, o0h]);
    }
    if !full {
        let (s, e) = (sphi, sphi + dphi);
        out.push(vec![p(rmin, s, true), p(rmax, s, true), p(rmax, s, false), p(rmin, s, false)]);
        out.push(vec![p(rmin, e, false), p(rmax, e, false), p(rmax, e, true), p(rmin, e, true)]);
    }
    Ok(out)
}

fn torus(rmin: f64, rmax: f64, rtor: f64, sphi: f64, dphi: f64, nphi: usize, nth: usize) -> Loops {
    let full = dphi.abs() >= 2.0 * PI - 1e-9;
    let dphi = dphi.min(2.0 * PI);
    let p = |r: f64, phi: f64, th: f64| -> Vec3 {
        let rho = rtor + r * th.cos();
        v3(rho * phi.cos(), rho * phi.sin(), r * th.sin())
    };
    let angles = phi_angles(sphi, dphi, nphi);
    let nphi = angles.len() - 1;
    let ph = |k: usize| angles[k];
    let th = |j: usize| 2.0 * PI * j as f64 / nth as f64;
    let mut out = Vec::new();
    for k in 0..nphi {
        for j in 0..nth {
            out.push(vec![p(rmax, ph(k), th(j)), p(rmax, ph(k + 1), th(j)), p(rmax, ph(k + 1), th(j + 1)), p(rmax, ph(k), th(j + 1))]);
            if rmin > 0.0 {
                out.push(vec![p(rmin, ph(k), th(j + 1)), p(rmin, ph(k + 1), th(j + 1)), p(rmin, ph(k + 1), th(j)), p(rmin, ph(k), th(j))]);
            }
        }
    }
    if !full {
        let (a0, a1) = (ph(0), ph(nphi));
        let centre = |phi: f64| v3(rtor * phi.cos(), rtor * phi.sin(), 0.0);
        for j in 0..nth {
            let mut s = vec![p(rmax, a0, th(j)), p(rmax, a0, th(j + 1))];
            let mut e = vec![p(rmax, a1, th(j)), p(rmax, a1, th(j + 1))];
            if rmin > 0.0 {
                s.extend([p(rmin, a0, th(j + 1)), p(rmin, a0, th(j))]);
                e.extend([p(rmin, a1, th(j + 1)), p(rmin, a1, th(j))]);
            } else {
                s.push(centre(a0));
                e.push(centre(a1));
            }
            e.reverse();
            out.push(s);
            out.push(e);
        }
    }
    out
}
