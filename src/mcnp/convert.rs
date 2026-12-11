//! MCNP ↔ FLUKA ↔ Geant4 conversion.

use super::{parse_zaid, Cell, Geom, Material, McnpModel, Surface, TrSpec};
use crate::convert::Converted;
use crate::error::{Error, Result};
use crate::fluka::{self, Body, FlukaMaterial, FlukaRegistry, FractionType, Region, Zone, ZoneItem, BUILTIN_COMPOUNDS, BUILTIN_ELEMENTS};
use crate::math::{v3, Affine, Mat3, Vec3};
use crate::quadric::Quadric;
use crate::registry::Registry;
use crate::nist;
use std::collections::HashMap;

/// Avogadro's number × 1e-24 (atoms/barn-cm → mol/cm3 conversion).
const NA_BARN: f64 = 0.602214076;

// =================================================================== MCNP → FLUKA

/// Signed bodies whose intersection is the negative-sense side of a
/// surface (mm).
type Items = Vec<(bool, Body)>;

fn pt(p: &[f64]) -> Vec3 {
    v3(p[0], p[1], p[2]) * 10.0
}

fn need(s: &Surface, n: &[usize]) -> Result<()> {
    if n.contains(&s.params.len()) {
        Ok(())
    } else {
        Err(Error::Invalid(format!("surface {} ({}) has {} parameters, expected {:?}", s.number, s.kind, s.params.len(), n)))
    }
}

fn plane(n: Vec3, p: Vec3) -> Body {
    Body::Pla { normal: n.normalized(), point: p }
}

/// Quadric given in cm coordinates, as a body in mm.
fn qua_cm(q: Quadric) -> Body {
    Body::Qua(q.transformed(&Affine::new(Mat3::scale(v3(10.0, 10.0, 10.0)), Vec3::ZERO)))
}

/// Hexagonal prism vectors (r, s, t) of RHP/HEX.
fn hex_vectors(s: &Surface) -> (Vec3, Vec3, Vec3, Vec3, Vec3) {
    let p = &s.params;
    let v = pt(&p[0..3]);
    let h = pt(&p[3..6]);
    let r = pt(&p[6..9]);
    let (s2, t) = if p.len() >= 15 {
        (pt(&p[9..12]), pt(&p[12..15]))
    } else {
        let ax = h.normalized();
        let rot = |a: f64| r * a.cos() + ax.cross(r) * a.sin() + ax * ax.dot(r) * (1.0 - a.cos());
        (rot(std::f64::consts::PI / 3.0), rot(2.0 * std::f64::consts::PI / 3.0))
    };
    (v, h, r, s2, t)
}

/// Negative-sense region of a surface or macrobody.
fn surface_items(s: &Surface) -> Result<Items> {
    let p = &s.params;
    let k = s.kind.as_str();
    let one = |b: Body| Ok(vec![(true, b)]);
    match k {
        "P" => {
            if p.len() == 9 {
                let (a, b, c) = (pt(&p[0..3]), pt(&p[3..6]), pt(&p[6..9]));
                let mut n = (b - a).cross(c - a);
                if n.length() == 0.0 {
                    return Err(Error::Invalid(format!("surface {}: degenerate plane", s.number)));
                }
                n = n.normalized();
                let d = n.dot(a);
                // the origin is on the negative side; for planes through the
                // origin, (0,0,∞), (0,∞,0), (∞,0,0) are on the positive side
                let flip = if d.abs() > 1e-9 {
                    d < 0.0
                } else if n.z.abs() > 1e-12 {
                    n.z < 0.0
                } else if n.y.abs() > 1e-12 {
                    n.y < 0.0
                } else {
                    n.x < 0.0
                };
                if flip {
                    n = -n;
                }
                return one(plane(n, a));
            }
            need(s, &[4])?;
            let n = v3(p[0], p[1], p[2]);
            let l2 = n.dot(n);
            one(plane(n, n * (p[3] * 10.0 / l2)))
        }
        "PX" => {
            need(s, &[1])?;
            one(Body::Yzp { x: p[0] * 10.0 })
        }
        "PY" => {
            need(s, &[1])?;
            one(Body::Xzp { y: p[0] * 10.0 })
        }
        "PZ" => {
            need(s, &[1])?;
            one(Body::Xyp { z: p[0] * 10.0 })
        }
        "SO" => {
            need(s, &[1])?;
            one(Body::Sph { centre: Vec3::ZERO, r: p[0] * 10.0 })
        }
        "S" | "SPH" => {
            need(s, &[4])?;
            one(Body::Sph { centre: pt(&p[0..3]), r: p[3] * 10.0 })
        }
        "SX" | "SY" | "SZ" => {
            need(s, &[2])?;
            let c = match k {
                "SX" => v3(p[0], 0.0, 0.0),
                "SY" => v3(0.0, p[0], 0.0),
                _ => v3(0.0, 0.0, p[0]),
            } * 10.0;
            one(Body::Sph { centre: c, r: p[1] * 10.0 })
        }
        "C/X" => {
            need(s, &[3])?;
            one(Body::Xcc { y: p[0] * 10.0, z: p[1] * 10.0, r: p[2] * 10.0 })
        }
        "C/Y" => {
            need(s, &[3])?;
            one(Body::Ycc { z: p[1] * 10.0, x: p[0] * 10.0, r: p[2] * 10.0 })
        }
        "C/Z" => {
            need(s, &[3])?;
            one(Body::Zcc { x: p[0] * 10.0, y: p[1] * 10.0, r: p[2] * 10.0 })
        }
        "CX" => {
            need(s, &[1])?;
            one(Body::Xcc { y: 0.0, z: 0.0, r: p[0] * 10.0 })
        }
        "CY" => {
            need(s, &[1])?;
            one(Body::Ycc { z: 0.0, x: 0.0, r: p[0] * 10.0 })
        }
        "CZ" => {
            need(s, &[1])?;
            one(Body::Zcc { x: 0.0, y: 0.0, r: p[0] * 10.0 })
        }
        "K/X" | "K/Y" | "K/Z" | "KX" | "KY" | "KZ" => {
            let axis = match k.chars().last().unwrap() {
                'X' => 0,
                'Y' => 1,
                _ => 2,
            };
            let (apex, t2, sheet) = if k.contains('/') {
                need(s, &[4, 5])?;
                (v3(p[0], p[1], p[2]), p[3], p.get(4).copied())
            } else {
                need(s, &[2, 3])?;
                let mut a = [0.0; 3];
                a[axis] = p[0];
                (v3(a[0], a[1], a[2]), p[1], p.get(2).copied())
            };
            // (u-u0)² + (v-v0)² - t² (w-w0)² in cm
            let mut d = [1.0, 1.0, 1.0];
            d[axis] = -t2;
            let a = apex;
            let q = Quadric::from_coefficients(
                d[0],
                d[1],
                d[2],
                0.0,
                0.0,
                0.0,
                -2.0 * d[0] * a.x,
                -2.0 * d[1] * a.y,
                -2.0 * d[2] * a.z,
                d[0] * a.x * a.x + d[1] * a.y * a.y + d[2] * a.z * a.z,
            );
            let mut items = vec![(true, qua_cm(q))];
            if let Some(sh) = sheet.filter(|x| *x != 0.0) {
                let mut n = [0.0; 3];
                n[axis] = -sh.signum();
                items.push((true, plane(v3(n[0], n[1], n[2]), a * 10.0)));
            }
            Ok(items)
        }
        "SQ" => {
            need(s, &[10])?;
            let (a, b, c, d, e, f, g) = (p[0], p[1], p[2], p[3], p[4], p[5], p[6]);
            let (x0, y0, z0) = (p[7], p[8], p[9]);
            let q = Quadric::from_coefficients(
                a,
                b,
                c,
                0.0,
                0.0,
                0.0,
                2.0 * d - 2.0 * a * x0,
                2.0 * e - 2.0 * b * y0,
                2.0 * f - 2.0 * c * z0,
                a * x0 * x0 + b * y0 * y0 + c * z0 * z0 - 2.0 * d * x0 - 2.0 * e * y0 - 2.0 * f * z0 + g,
            );
            one(qua_cm(q))
        }
        "GQ" => {
            need(s, &[10])?;
            // A x² + B y² + C z² + D xy + E yz + F zx + G x + H y + J z + K
            let q = Quadric::from_coefficients(p[0], p[1], p[2], p[3], p[5], p[4], p[6], p[7], p[8], p[9]);
            one(qua_cm(q))
        }
        "TX" | "TY" | "TZ" => {
            need(s, &[6])?;
            let axis = match k {
                "TX" => v3(1.0, 0.0, 0.0),
                "TY" => v3(0.0, 1.0, 0.0),
                _ => v3(0.0, 0.0, 1.0),
            };
            one(Body::Torus { centre: pt(&p[0..3]), axis, a: p[3] * 10.0, b: p[4] * 10.0, c: p[5] * 10.0 })
        }
        "RPP" => {
            need(s, &[6])?;
            one(Body::Rpp { min: v3(p[0], p[2], p[4]) * 10.0, max: v3(p[1], p[3], p[5]) * 10.0 })
        }
        "BOX" => {
            need(s, &[12])?;
            one(Body::Box { v: pt(&p[0..3]), h1: pt(&p[3..6]), h2: pt(&p[6..9]), h3: pt(&p[9..12]) })
        }
        "RCC" => {
            need(s, &[7])?;
            one(Body::Rcc { v: pt(&p[0..3]), h: pt(&p[3..6]), r: p[6] * 10.0 })
        }
        "REC" => {
            need(s, &[10, 12])?;
            let (v, h, a1) = (pt(&p[0..3]), pt(&p[3..6]), pt(&p[6..9]));
            let a2 = if p.len() == 12 { pt(&p[9..12]) } else { h.cross(a1).normalized() * (p[9] * 10.0) };
            one(Body::Rec { v, h, r1: a1, r2: a2 })
        }
        "TRC" => {
            need(s, &[8])?;
            one(Body::Trc { v: pt(&p[0..3]), h: pt(&p[3..6]), r1: p[6] * 10.0, r2: p[7] * 10.0 })
        }
        "ELL" => {
            need(s, &[7])?;
            let (v1, v2, rm) = (pt(&p[0..3]), pt(&p[3..6]), p[6] * 10.0);
            if rm > 0.0 {
                one(Body::Ell { f1: v1, f2: v2, length: 2.0 * rm })
            } else {
                // centre, major-axis vector, minor radius
                let (a, b) = (v2.length(), -rm);
                if a >= b {
                    let f = (a * a - b * b).sqrt();
                    let u = v2.normalized();
                    one(Body::Ell { f1: v1 - u * f, f2: v1 + u * f, length: 2.0 * a })
                } else {
                    // oblate spheroid: quadric in the frame of the axis
                    let fr = Mat3::frame_z(v2.normalized());
                    let q = Quadric::from_coefficients(1.0 / (b * b), 1.0 / (b * b), 1.0 / (a * a), 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -1.0);
                    one(Body::Qua(q.transformed(&Affine::new(fr, v1))))
                }
            }
        }
        "WED" => {
            need(s, &[12])?;
            one(Body::Wed { v: pt(&p[0..3]), h1: pt(&p[3..6]), h2: pt(&p[6..9]), h3: pt(&p[9..12]), raw: false })
        }
        "ARB" => {
            need(s, &[30])?;
            let mut vertices = [Vec3::ZERO; 8];
            for (i, v) in vertices.iter_mut().enumerate() {
                *v = pt(&p[3 * i..3 * i + 3]);
            }
            let mut faces = [0.0; 6];
            faces.copy_from_slice(&p[24..30]);
            one(Body::Arb { vertices, faces })
        }
        "RHP" | "HEX" => {
            need(s, &[9, 15])?;
            let (v, h, r, s2, t) = hex_vectors(s);
            let mut items = Vec::new();
            for d in [r, -r, s2, -s2, t, -t] {
                items.push((true, plane(d, v + d)));
            }
            items.push((true, plane(h, v + h)));
            items.push((true, plane(-h, v)));
            Ok(items)
        }
        _ => Err(Error::Unsupported(format!("MCNP surface type {} (surface {})", s.kind, s.number))),
    }
}

/// Negative-sense side of facet `k` of a macrobody.
fn facet_items(s: &Surface, k: u8) -> Result<Items> {
    let p = &s.params;
    let bad = || Error::Invalid(format!("surface {} ({}) has no facet {k}", s.number, s.kind));
    let one = |b: Body| Ok(vec![(true, b)]);
    match s.kind.as_str() {
        "RPP" => {
            need(s, &[6])?;
            let (lo, hi) = (v3(p[0], p[2], p[4]) * 10.0, v3(p[1], p[3], p[5]) * 10.0);
            match k {
                1 => one(Body::Yzp { x: hi.x }),
                2 => one(plane(v3(-1.0, 0.0, 0.0), lo)),
                3 => one(Body::Xzp { y: hi.y }),
                4 => one(plane(v3(0.0, -1.0, 0.0), lo)),
                5 => one(Body::Xyp { z: hi.z }),
                6 => one(plane(v3(0.0, 0.0, -1.0), lo)),
                _ => Err(bad()),
            }
        }
        "BOX" => {
            need(s, &[12])?;
            let v = pt(&p[0..3]);
            let a = [pt(&p[3..6]), pt(&p[6..9]), pt(&p[9..12])];
            let i = ((k as usize).checked_sub(1).ok_or_else(bad)?) / 2;
            if i > 2 {
                return Err(bad());
            }
            if k % 2 == 1 { one(plane(a[i], v + a[i])) } else { one(plane(-a[i], v)) }
        }
        "RCC" | "REC" | "TRC" => {
            need(s, match s.kind.as_str() {
                "RCC" => &[7],
                "REC" => &[10, 12],
                _ => &[8],
            })?;
            let (v, h) = (pt(&p[0..3]), pt(&p[3..6]));
            match k {
                1 => {
                    let fr = Mat3::frame_z(h.normalized());
                    let t = Affine::new(fr, v);
                    match s.kind.as_str() {
                        "RCC" => one(Body::Zcc { x: 0.0, y: 0.0, r: p[6] * 10.0 }.transformed(&t)?),
                        "REC" => {
                            let items = surface_items(s)?;
                            let Body::Rec { r1, r2, .. } = &items[0].1 else { unreachable!() };
                            let fr = Mat3::from_cols(r1.normalized(), r2.normalized(), r1.cross(*r2).normalized());
                            one(Body::Zec { x: 0.0, y: 0.0, lx: r1.length(), ly: r2.length() }.transformed(&Affine::new(fr, v))?)
                        }
                        _ => {
                            // cone through the two base circles (one sheet)
                            let (r1, r2) = (p[6] * 10.0, p[7] * 10.0);
                            let hl = h.length();
                            let tn = (r1 - r2) / hl;
                            if tn.abs() < 1e-12 {
                                return one(Body::Zcc { x: 0.0, y: 0.0, r: r1 }.transformed(&t)?);
                            }
                            let zapex = r1 / tn; // apex along the local axis
                            let q = Quadric::from_coefficients(1.0, 1.0, -tn * tn, 0.0, 0.0, 0.0, 0.0, 0.0, 2.0 * tn * tn * zapex, -tn * tn * zapex * zapex);
                            let side = if tn > 0.0 { v3(0.0, 0.0, 1.0) } else { v3(0.0, 0.0, -1.0) };
                            Ok(vec![
                                (true, Body::Qua(q.transformed(&t))),
                                (true, plane(side, v3(0.0, 0.0, zapex)).transformed(&t)?),
                            ])
                        }
                    }
                }
                2 => one(plane(h, v + h)),
                3 => one(plane(-h, v)),
                _ => Err(bad()),
            }
        }
        "RHP" | "HEX" => {
            need(s, &[9, 15])?;
            let (v, h, r, s2, t) = hex_vectors(s);
            let d = match k {
                1 => r,
                2 => -r,
                3 => s2,
                4 => -s2,
                5 => t,
                6 => -t,
                7 => return one(plane(h, v + h)),
                8 => return one(plane(-h, v)),
                _ => return Err(bad()),
            };
            one(plane(d, v + d))
        }
        _ => Err(Error::Unsupported(format!("facets of {} (surface {})", s.kind, s.number))),
    }
}

struct ToFluka<'a> {
    m: &'a McnpModel,
    freg: FlukaRegistry,
    /// (surface, facet, transform key) → signed bodies (names)
    surf_cache: HashMap<(i64, u8, String), Vec<(bool, String)>>,
    body_cache: HashMap<String, String>,
    nbody: usize,
    nregion: usize,
    universe_body: Option<String>,
    materials: HashMap<(i64, String), String>,
    warnings: Vec<String>,
}

fn affine_key(a: &Affine) -> String {
    let r = |x: f64| (x * 1e9).round() as i64;
    let m = a.m.m;
    format!("{:?}", [r(m[0][0]), r(m[0][1]), r(m[0][2]), r(m[1][0]), r(m[1][1]), r(m[1][2]), r(m[2][0]), r(m[2][1]), r(m[2][2]), r(a.t.x), r(a.t.y), r(a.t.z)])
}

impl<'a> ToFluka<'a> {
    fn body(&mut self, b: Body, name_hint: &str, comment: &str) -> Result<String> {
        let key = format!("{b:?}");
        if let Some(n) = self.body_cache.get(&key) {
            return Ok(n.clone());
        }
        let name = if name_hint.len() <= 8 && !self.freg.bodies.contains_key(name_hint) {
            name_hint.to_string()
        } else {
            loop {
                let n = format!("B{:04}", self.nbody);
                self.nbody += 1;
                if !self.freg.bodies.contains_key(&n) {
                    break n;
                }
            }
        };
        self.freg.add_body_commented(&name, b, comment)?;
        self.body_cache.insert(key, name.clone());
        Ok(name)
    }

    /// Signed body names of the negative side of surface `id` (facet `k`)
    /// placed by `t`.
    fn surface(&mut self, id: i64, facet: Option<u8>, t: &Affine) -> Result<Vec<(bool, String)>> {
        let key = (id, facet.unwrap_or(0), affine_key(t));
        if let Some(v) = self.surf_cache.get(&key) {
            return Ok(v.clone());
        }
        let s = self.m.surfaces.get(&id).ok_or_else(|| Error::undefined("surface", id.to_string()))?;
        let mut items = match facet {
            None => surface_items(s)?,
            Some(k) => facet_items(s, k)?,
        };
        let mut tr = *t;
        if let Some(n) = s.transform {
            tr = tr.compose(&self.m.transform(&TrSpec::Ref(n))?);
        }
        if !tr.is_identity(0.0) {
            for it in items.iter_mut() {
                it.1 = it.1.transformed(&tr)?;
            }
        }
        let comment = format!("surface {id}{}", facet.map(|k| format!(".{k}")).unwrap_or_default());
        let mut out = Vec::new();
        let n = items.len();
        for (i, (sign, b)) in items.into_iter().enumerate() {
            let hint = match (facet, n) {
                (None, 1) => format!("S{id}"),
                (None, _) => format!("S{id}_{i}"),
                (Some(k), _) => format!("S{id}_{k}"),
            };
            out.push((sign, self.body(b, &hint, &comment)?));
        }
        self.surf_cache.insert(key, out.clone());
        Ok(out)
    }

    /// Zones of a geometry expression under transform `t`.
    fn geom(&mut self, g: &Geom, t: &Affine, depth: usize) -> Result<Vec<Zone>> {
        if depth > 200 {
            return Err(Error::Invalid("MCNP cell complements nested too deeply (recursive #n?)".into()));
        }
        Ok(match g {
            Geom::Surface { id, facet } => {
                let items = self.surface(id.abs(), *facet, t)?;
                let zone_items: Vec<(bool, ZoneItem)> = items.iter().map(|(s, b)| (*s, ZoneItem::Body(b.clone()))).collect();
                if *id < 0 {
                    vec![Zone { items: zone_items }]
                } else if zone_items.len() == 1 {
                    let (s, b) = zone_items.into_iter().next().unwrap();
                    vec![Zone { items: vec![(!s, b)] }]
                } else {
                    vec![Zone { items: vec![(false, ZoneItem::Sub(vec![Zone { items: zone_items }]))] }]
                }
            }
            Geom::And(v) => {
                let mut acc = vec![Zone::new()];
                for c in v {
                    let cz = self.geom(c, t, depth + 1)?;
                    if cz.len() == 1 {
                        for z in acc.iter_mut() {
                            z.items.extend(cz[0].items.iter().cloned());
                        }
                    } else {
                        for z in acc.iter_mut() {
                            z.items.push((true, ZoneItem::Sub(cz.clone())));
                        }
                    }
                }
                acc
            }
            Geom::Or(v) => {
                let mut out = Vec::new();
                for c in v {
                    out.extend(self.geom(c, t, depth + 1)?);
                }
                out
            }
            Geom::Complement(e) => vec![Zone { items: vec![(false, ZoneItem::Sub(self.geom(e, t, depth + 1)?))] }],
            Geom::CellComplement(n) => {
                let c = self.m.cells.get(n).ok_or_else(|| Error::undefined("cell", n.to_string()))?;
                let tc = self.cell_transform(c, t)?;
                vec![Zone { items: vec![(false, ZoneItem::Sub(self.geom(&c.geometry, &tc, depth + 1)?))] }]
            }
        })
    }

    fn cell_transform(&self, c: &Cell, t: &Affine) -> Result<Affine> {
        Ok(match &c.trcl {
            Some(tr) => t.compose(&self.m.transform(tr)?),
            None => *t,
        })
    }

    /// Make sure every zone (at any depth) has a `+` item.
    fn fix_zones(&mut self, zones: &mut [Zone]) -> Result<()> {
        for z in zones.iter_mut() {
            for (_, item) in z.items.iter_mut() {
                if let ZoneItem::Sub(zs) = item {
                    self.fix_zones(zs)?;
                }
            }
            if !z.items.iter().any(|(p, _)| *p) {
                let u = match &self.universe_body {
                    Some(u) => u.clone(),
                    None => {
                        let n = self.body(Body::Xyp { z: 1e9 }, "UNIVERSE", "everything (z < 1e8 cm)")?;
                        self.universe_body = Some(n.clone());
                        n
                    }
                };
                z.items.insert(0, (true, ZoneItem::Body(u)));
            }
        }
        Ok(())
    }

    /// Instantiate the cells of universe `u` placed by `t`, clipped to
    /// `container`.
    fn universe(&mut self, u: i64, t: &Affine, container: Option<&[Zone]>, path: &str, depth: usize) -> Result<()> {
        if depth > 50 {
            return Err(Error::Invalid("MCNP universes nested too deeply (recursive FILL?)".into()));
        }
        let cells: Vec<Cell> = self.m.cells.values().filter(|c| c.universe.unwrap_or(0) == u).cloned().collect();
        if cells.is_empty() {
            return Err(Error::undefined("universe", u.to_string()));
        }
        for c in cells {
            if c.lat.is_some() {
                return Err(Error::Unsupported(format!("lattice cell {} (LAT)", c.number)));
            }
            let tc = self.cell_transform(&c, t)?;
            let mut zones = self.geom(&c.geometry, &tc, 0)?;
            if let Some(cz) = container {
                for z in zones.iter_mut() {
                    z.items.push((true, ZoneItem::Sub(cz.to_vec())));
                }
            }
            let cpath = if path.is_empty() { c.number.to_string() } else { format!("{path}>{}", c.number) };
            if let Some(f) = &c.fill {
                let tf = match &f.transform {
                    Some(tr) => tc.compose(&self.m.transform(tr)?),
                    None => tc,
                };
                self.universe(f.universe, &tf, Some(&zones), &cpath, depth + 1)?;
                continue;
            }
            self.fix_zones(&mut zones)?;
            let name = if path.is_empty() && c.number.to_string().len() <= 7 && !self.freg.regions.contains_key(&format!("C{}", c.number)) {
                format!("C{}", c.number)
            } else {
                loop {
                    let n = format!("R{:04}", self.nregion);
                    self.nregion += 1;
                    if !self.freg.regions.contains_key(&n) {
                        break n;
                    }
                }
            };
            let mut r = Region::new(&name);
            r.zones = zones;
            r.comment = format!("cell {cpath}{}", if c.comment.is_empty() { String::new() } else { format!(" {}", c.comment) });
            self.freg.add_region(r)?;
            let mat = if c.importance == Some(0.0) {
                "BLCKHOLE".to_string()
            } else if c.material == 0 {
                "VACUUM".to_string()
            } else {
                self.material(c.material, c.density.unwrap_or(0.0))?
            };
            self.freg.assign_material(&mat, &name);
        }
        Ok(())
    }

    /// FLUKA material for MCNP material `n` at cell density `d`.
    fn material(&mut self, n: i64, d: f64) -> Result<String> {
        let key = (n, format!("{d:.9e}"));
        if let Some(m) = self.materials.get(&key) {
            return Ok(m.clone());
        }
        let mat = self.m.materials.get(&n).ok_or_else(|| Error::undefined("material", format!("M{n}")))?.clone();
        let comps = components(&mat)?;
        let density = if d < 0.0 {
            -d
        } else {
            // atoms/barn-cm → g/cm3 with the mean atomic mass
            let (_, mbar) = atom_fractions(&comps);
            d * mbar / NA_BARN
        };
        let count = self.materials.keys().filter(|k| k.0 == n).count();
        let mut name = if count == 0 { format!("M{n}") } else { format!("M{n}_{count}") };
        if name.len() > 8 || self.freg.materials.contains_key(&name) {
            name = format!("MAT{}", self.materials.len());
        }
        if comps.len() == 1 {
            let (z, a, _) = comps[0];
            self.freg.add_material(FlukaMaterial::Element {
                name: name.clone(),
                z: z as f64,
                atomic_mass: Some(atomic_mass(z, a)),
                density,
                mass_number: if a > 0 { Some(a as f64) } else { None },
            });
        } else {
            let mass = comps.iter().any(|c| c.2 < 0.0);
            let mut fractions = Vec::new();
            for (z, a, f) in &comps {
                fractions.push((self.element(*z, *a)?, f.abs()));
            }
            self.freg.add_material(FlukaMaterial::Compound {
                name: name.clone(),
                density,
                fractions,
                fraction_type: if mass { FractionType::Mass } else { FractionType::Atomic },
            });
        }
        self.materials.insert(key, name.clone());
        Ok(name)
    }

    /// FLUKA material for element Z (natural if `a == 0`, else isotope).
    fn element(&mut self, z: u32, a: u32) -> Result<String> {
        if a == 0
            && let Some(b) = BUILTIN_ELEMENTS.iter().find(|b| b.1 == z as f64)
        {
            return Ok(b.0.to_string());
        }
        let sym = nist::element_by_z(z).map(|e| e.1.to_ascii_uppercase()).unwrap_or_else(|| format!("Z{z}"));
        let name = if a == 0 {
            nist::element_by_z(z).map(|e| e.2.to_ascii_uppercase()).unwrap_or(sym.clone()).chars().take(8).collect()
        } else {
            format!("{sym}{a}").chars().take(8).collect::<String>()
        };
        if !self.freg.materials.contains_key(&name) {
            let density = nist::element_by_z(z).map(|e| e.4).unwrap_or(1.0);
            self.freg.add_material(FlukaMaterial::Element {
                name: name.clone(),
                z: z as f64,
                atomic_mass: Some(atomic_mass(z, a)),
                density,
                mass_number: if a > 0 { Some(a as f64) } else { None },
            });
        }
        Ok(name)
    }
}

/// Molar mass (g/mol) of a nuclide (`a == 0`: natural element).
fn atomic_mass(z: u32, a: u32) -> f64 {
    if a > 0 {
        a as f64
    } else {
        nist::element_by_z(z).map(|e| e.3).unwrap_or(2.0 * z as f64)
    }
}

/// (Z, A, fraction) of a material, merging repeated nuclides.
fn components(m: &Material) -> Result<Vec<(u32, u32, f64)>> {
    let mut out: Vec<(u32, u32, f64)> = Vec::new();
    for (zaid, f) in &m.components {
        let (z, a) = parse_zaid(zaid)?;
        match out.iter_mut().find(|c| c.0 == z && c.1 == a) {
            Some(c) => c.2 += f,
            None => out.push((z, a, *f)),
        }
    }
    if out.is_empty() {
        return Err(Error::Invalid(format!("material M{} has no components", m.number)));
    }
    let neg = out.iter().filter(|c| c.2 < 0.0).count();
    if neg != 0 && neg != out.len() {
        return Err(Error::Invalid(format!("material M{} mixes atomic and mass fractions", m.number)));
    }
    Ok(out)
}

/// Normalised atom fractions and the mean atomic mass.
fn atom_fractions(c: &[(u32, u32, f64)]) -> (Vec<f64>, f64) {
    let mass = c.iter().any(|x| x.2 < 0.0);
    let n: Vec<f64> = if mass { c.iter().map(|x| x.2.abs() / atomic_mass(x.0, x.1)).collect() } else { c.iter().map(|x| x.2).collect() };
    let s: f64 = n.iter().sum();
    let f: Vec<f64> = n.iter().map(|x| x / s).collect();
    let mbar = f.iter().zip(c).map(|(fi, x)| fi * atomic_mass(x.0, x.1)).sum();
    (f, mbar)
}

/// Convert an MCNP model to FLUKA. Universes, `FILL` and `TRCL` are
/// flattened; cells with zero importance become black hole regions.
pub fn to_fluka(m: &McnpModel) -> Result<Converted<FlukaRegistry>> {
    let mut c = ToFluka {
        m,
        freg: FlukaRegistry::new(),
        surf_cache: HashMap::new(),
        body_cache: HashMap::new(),
        nbody: 0,
        nregion: 0,
        universe_body: None,
        materials: HashMap::new(),
        warnings: Vec::new(),
    };
    c.freg.title = m.title.clone();
    for s in m.surfaces.values() {
        if s.boundary.is_some() {
            c.warnings.push(format!("surface {}: reflecting/white boundary ignored", s.number));
        }
    }
    c.universe(0, &Affine::IDENTITY, None, "", 0)?;
    Ok(Converted { model: c.freg, warnings: c.warnings })
}

/// Convert an MCNP model to a Geant4 registry (through FLUKA).
pub fn to_geant4(m: &McnpModel, opts: &fluka::FlukaToG4Options) -> Result<Converted<Registry>> {
    let f = to_fluka(m)?;
    let mut g = fluka::to_geant4(&f.model, opts)?;
    let mut w = f.warnings;
    w.append(&mut g.warnings);
    Ok(Converted { model: g.model, warnings: w })
}

// =================================================================== FLUKA → MCNP

/// MCNP surface (cm) for a FLUKA body (mm).
fn body_surface(number: i64, b: &Body) -> Result<Surface> {
    let c = |v: Vec3| [v.x * 0.1, v.y * 0.1, v.z * 0.1];
    let mut p: Vec<f64> = Vec::new();
    let kind = match b {
        Body::Rpp { min, max } => {
            p = vec![min.x, max.x, min.y, max.y, min.z, max.z].into_iter().map(|x| x * 0.1).collect();
            "RPP"
        }
        Body::Box { v, h1, h2, h3 } => {
            for x in [v, h1, h2, h3] {
                p.extend(c(*x));
            }
            "BOX"
        }
        Body::Sph { centre, r } => {
            p.extend(c(*centre));
            p.push(r * 0.1);
            "SPH"
        }
        Body::Rcc { v, h, r } => {
            p.extend(c(*v));
            p.extend(c(*h));
            p.push(r * 0.1);
            "RCC"
        }
        Body::Rec { v, h, r1, r2 } => {
            for x in [v, h, r1, r2] {
                p.extend(c(*x));
            }
            "REC"
        }
        Body::Trc { v, h, r1, r2 } => {
            p.extend(c(*v));
            p.extend(c(*h));
            p.extend([r1 * 0.1, r2 * 0.1]);
            "TRC"
        }
        Body::Ell { f1, f2, length } => {
            p.extend(c(*f1));
            p.extend(c(*f2));
            p.push(length * 0.05);
            "ELL"
        }
        Body::Wed { v, h1, h2, h3, .. } => {
            for x in [v, h1, h2, h3] {
                p.extend(c(*x));
            }
            "WED"
        }
        Body::Arb { vertices, faces } => {
            for v in vertices {
                p.extend(c(*v));
            }
            p.extend(faces);
            "ARB"
        }
        Body::Xyp { z } => {
            p.push(z * 0.1);
            "PZ"
        }
        Body::Xzp { y } => {
            p.push(y * 0.1);
            "PY"
        }
        Body::Yzp { x } => {
            p.push(x * 0.1);
            "PX"
        }
        Body::Pla { normal, point } => {
            let n = normal.normalized();
            p = vec![n.x, n.y, n.z, n.dot(*point) * 0.1];
            "P"
        }
        Body::Xcc { y, z, r } => {
            p = vec![y * 0.1, z * 0.1, r * 0.1];
            "C/X"
        }
        Body::Ycc { z, x, r } => {
            p = vec![x * 0.1, z * 0.1, r * 0.1];
            "C/Y"
        }
        Body::Zcc { x, y, r } => {
            p = vec![x * 0.1, y * 0.1, r * 0.1];
            "C/Z"
        }
        Body::Xec { y, z, ly, lz } => {
            let (b2, c2) = (1.0 / (ly * ly * 0.01), 1.0 / (lz * lz * 0.01));
            p = vec![0.0, b2, c2, 0.0, 0.0, 0.0, -1.0, 0.0, y * 0.1, z * 0.1];
            "SQ"
        }
        Body::Yec { z, x, lz, lx } => {
            let (a2, c2) = (1.0 / (lx * lx * 0.01), 1.0 / (lz * lz * 0.01));
            p = vec![a2, 0.0, c2, 0.0, 0.0, 0.0, -1.0, x * 0.1, 0.0, z * 0.1];
            "SQ"
        }
        Body::Zec { x, y, lx, ly } => {
            let (a2, b2) = (1.0 / (lx * lx * 0.01), 1.0 / (ly * ly * 0.01));
            p = vec![a2, b2, 0.0, 0.0, 0.0, 0.0, -1.0, x * 0.1, y * 0.1, 0.0];
            "SQ"
        }
        Body::Qua(q) => {
            let qc = q.transformed(&Affine::new(Mat3::scale(v3(0.1, 0.1, 0.1)), Vec3::ZERO));
            let k = qc.coefficients();
            // FLUKA order: xx yy zz xy xz yz x y z 1 → GQ: A B C D(xy) E(yz) F(zx) G H J K
            p = vec![k[0], k[1], k[2], k[3], k[5], k[4], k[6], k[7], k[8], k[9]];
            "GQ"
        }
        Body::Torus { centre, axis, a, b, c: cc } => {
            let ax = axis.normalized();
            let kind = if (ax.x.abs() - 1.0).abs() < 1e-12 {
                "TX"
            } else if (ax.y.abs() - 1.0).abs() < 1e-12 {
                "TY"
            } else if (ax.z.abs() - 1.0).abs() < 1e-12 {
                "TZ"
            } else {
                return Err(Error::Unsupported("MCNP tori must be parallel to an axis".into()));
            };
            p.extend(c(*centre));
            p.extend([a * 0.1, b * 0.1, cc * 0.1]);
            kind
        }
    };
    Ok(Surface::new(number, kind, p))
}

fn zones_geom(zones: &[Zone], surf: &HashMap<String, i64>) -> Result<Geom> {
    let mut alts = Vec::new();
    for z in zones {
        let mut terms = Vec::new();
        for (plus, item) in &z.items {
            terms.push(match item {
                ZoneItem::Body(b) => {
                    let n = *surf.get(b).ok_or_else(|| Error::undefined("body", b))?;
                    Geom::Surface { id: if *plus { -n } else { n }, facet: None }
                }
                ZoneItem::Sub(zs) => {
                    let g = zones_geom(zs, surf)?;
                    if *plus { g } else { Geom::Complement(Box::new(g)) }
                }
            });
        }
        alts.push(if terms.len() == 1 { terms.pop().unwrap() } else { Geom::And(terms) });
    }
    Ok(if alts.len() == 1 { alts.pop().unwrap() } else { Geom::Or(alts) })
}

/// (Z, A or 0, mass fraction) components and density of a material.
type Composition = (Vec<(u32, u32, f64)>, f64);

/// Elemental composition (Z, A or 0, mass fraction) of a FLUKA material,
/// and its density.
fn fluka_composition(f: &FlukaRegistry, name: &str, depth: usize) -> Result<Composition> {
    if depth > 20 {
        return Err(Error::Invalid(format!("FLUKA material `{name}` nested too deeply")));
    }
    if let Some(b) = BUILTIN_ELEMENTS.iter().find(|b| b.0 == name) {
        return Ok((vec![(b.1 as u32, 0, 1.0)], b.3));
    }
    if let Some(b) = BUILTIN_COMPOUNDS.iter().find(|b| b.0 == name) {
        let c = nist::composition(b.2).ok_or_else(|| Error::Unsupported(format!("composition of FLUKA material {name}")))?;
        return Ok((c.into_iter().map(|(z, w)| (z, 0, w)).collect(), b.1));
    }
    match f.materials.get(name) {
        Some(FlukaMaterial::Element { z, mass_number, density, .. }) => Ok((vec![(*z as u32, mass_number.unwrap_or(0.0) as u32, 1.0)], *density)),
        Some(FlukaMaterial::Compound { density, fractions, fraction_type, .. }) => {
            let mut out: Vec<(u32, u32, f64)> = Vec::new();
            let mut parts = Vec::new();
            for (c, x) in fractions {
                let (comp, rho) = fluka_composition(f, c, depth + 1)?;
                // per-component mass weight
                let mbar: f64 = 1.0 / comp.iter().map(|(z, a, w)| w / atomic_mass(*z, *a)).sum::<f64>();
                let w = match fraction_type {
                    FractionType::Mass => *x,
                    FractionType::Atomic => x * mbar,
                    FractionType::Volume => x * rho,
                };
                parts.push((comp, w));
            }
            let tot: f64 = parts.iter().map(|p| p.1).sum();
            for (comp, w) in parts {
                for (z, a, wi) in comp {
                    let v = wi * w / tot;
                    match out.iter_mut().find(|e| e.0 == z && e.1 == a) {
                        Some(e) => e.2 += v,
                        None => out.push((z, a, v)),
                    }
                }
            }
            Ok((out, *density))
        }
        _ => Err(Error::undefined("FLUKA material", name)),
    }
}

/// Convert a FLUKA model to MCNP (lattices are not supported).
pub fn from_fluka(f: &FlukaRegistry) -> Result<Converted<McnpModel>> {
    if !f.lattices.is_empty() {
        return Err(Error::Unsupported("FLUKA LATTICE → MCNP".into()));
    }
    let mut m = McnpModel::new(if f.title.is_empty() { "rsg4ometry" } else { &f.title });
    let mut warnings = Vec::new();
    let mut used: Vec<String> = Vec::new();
    for r in f.regions.values() {
        for b in r.bodies() {
            if !used.contains(&b) {
                used.push(b);
            }
        }
    }
    let mut surf = HashMap::new();
    for (i, b) in used.iter().enumerate() {
        let n = i as i64 + 1;
        let mut s = body_surface(n, &f.bodies[b].body)?;
        s.comment = b.clone();
        m.add_surface(s)?;
        surf.insert(b.clone(), n);
    }
    let mut matnum: HashMap<String, (i64, f64)> = HashMap::new();
    for (i, r) in f.regions.values().enumerate() {
        let geometry = zones_geom(&r.zones, &surf)?;
        let mname = f.material_of(&r.name).unwrap_or("VACUUM").to_string();
        let mut cell = Cell::new(i as i64 + 1, 0, None, geometry);
        cell.comment = r.name.clone();
        if mname == "BLCKHOLE" {
            cell.importance = Some(0.0);
        } else {
            cell.importance = Some(1.0);
            if mname != "VACUUM" {
                let (num, rho) = match matnum.get(&mname) {
                    Some(x) => *x,
                    None => {
                        let (comp, rho) = match fluka_composition(f, &mname, 0) {
                            Ok(x) => x,
                            Err(e) => {
                                warnings.push(format!("region {}: {e}: void used", r.name));
                                m.add_cell(cell)?;
                                continue;
                            }
                        };
                        let num = m.materials.len() as i64 + 1;
                        let mat = Material {
                            number: num,
                            components: comp.iter().map(|(z, a, w)| (format!("{}", z * 1000 + a), -w)).collect(),
                            keywords: vec![],
                            comment: mname.clone(),
                        };
                        m.materials.insert(num, mat);
                        matnum.insert(mname.clone(), (num, rho));
                        (num, rho)
                    }
                };
                cell.material = num;
                cell.density = Some(-rho);
            }
        }
        m.add_cell(cell)?;
    }
    Ok(Converted { model: m, warnings })
}

/// Convert a Geant4 registry to MCNP (through FLUKA).
pub fn from_geant4(reg: &Registry, opts: &fluka::G4ToFlukaOptions) -> Result<Converted<McnpModel>> {
    let f = fluka::from_geant4(reg, opts)?;
    let mut m = from_fluka(&f.model)?;
    let mut w = f.warnings;
    w.append(&mut m.warnings);
    Ok(Converted { model: m.model, warnings: w })
}
