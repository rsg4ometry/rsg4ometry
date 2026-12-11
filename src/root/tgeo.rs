//! TGeo object graph → Geant4 registry.

use super::io::{Arena, Obj, ObjId, RootFile, Value};
use crate::convert::{placement_from_affine, Converted};
use crate::define::Placement;
use crate::error::{Error, Result};
use crate::material::{Element, Isotope, Material, Quantity};
use crate::math::{v3, Affine, Mat3};
use crate::registry::Registry;
use crate::solid::{BoolOp, Facet, Solid, SolidKind, ZPlane};
use crate::volume::{AssemblyVolume, LogicalVolume, PhysicalVolume};
use std::collections::HashMap;

/// Options for the TGeo conversion.
#[derive(Clone, Debug)]
pub struct RootOptions {
    /// Replace materials of zero density by `G4_Galactic`.
    pub upgrade_vacuum: bool,
    /// Skip nodes flagged as overlapping (`MANY`), as pyg4ometry does.
    pub skip_overlapping_nodes: bool,
    /// Maximum depth of the volume tree to load (0 = world only).
    pub max_depth: usize,
    /// Name of the `TGeoManager` key; the first one when `None`.
    pub key: Option<String>,
}

impl Default for RootOptions {
    fn default() -> Self {
        RootOptions { upgrade_vacuum: true, skip_overlapping_nodes: true, max_depth: usize::MAX, key: None }
    }
}

/// TGeoNode status bit for overlapping (`MANY`) nodes.
const K_GEO_NODE_OVERLAP: u32 = 1 << 17;
/// ROOT lengths are in cm.
const CM: f64 = 10.0;
/// 1 Pa in Geant4 pressure units (MeV/mm3), as stored by TGeoMaterial.
const PASCAL_G4: f64 = 6.241_509_074e3;

/// Read a ROOT file with a `TGeoManager` into a registry.
pub fn read_file(path: impl AsRef<std::path::Path>, opts: &RootOptions) -> Result<Converted<Registry>> {
    let f = RootFile::open(path)?;
    to_registry(&f, opts)
}

/// Convert the `TGeoManager` of an open ROOT file.
pub fn to_registry(f: &RootFile, opts: &RootOptions) -> Result<Converted<Registry>> {
    let key = f
        .keys
        .iter()
        .filter(|k| k.class_name == "TGeoManager")
        .find(|k| opts.key.as_ref().is_none_or(|n| &k.name == n))
        .ok_or_else(|| Error::Invalid("ROOT: no TGeoManager in file".into()))?;
    let (arena, top) = f.read_object(key)?;
    let mut c = Conv { a: &arena, reg: Registry::new(), opts, warnings: Vec::new(), names: HashMap::new(), shapes: HashMap::new(), materials: HashMap::new(), volumes: HashMap::new() };
    let mgr = &arena[top];
    if let Some(e) = mgr.str("__error") {
        c.warnings.push(format!("ROOT: TGeoManager only partly read: {e}"));
    }
    let master = mgr
        .obj("fMasterVolume")
        .or_else(|| {
            // top node volume
            let nodes = mgr.obj("fNodes")?;
            let first = arena[nodes].get("fObjects")?.as_list()?.first()?.as_obj()?;
            arena[first].obj("fVolume")
        })
        .ok_or_else(|| Error::Invalid("ROOT: TGeoManager has no top volume".into()))?;
    c.reg.add_material(Material::nist("G4_Galactic"))?;
    let world = c.volume(master, 0)?.ok_or_else(|| Error::Invalid("ROOT: top volume could not be converted".into()))?;
    if c.reg.logical_volumes.contains_key(&world) {
        c.reg.set_world(&world);
    } else {
        // an assembly as top volume: wrap it in a vacuum box
        let (lo, hi) = crate::analysis::extent(&c.reg, &world, true).unwrap_or((v3(-1.0, -1.0, -1.0), v3(1.0, 1.0, 1.0)));
        let m = |a: f64, b: f64| a.abs().max(b.abs()) + 1.0;
        let half = v3(m(lo.x, hi.x), m(lo.y, hi.y), m(lo.z, hi.z));
        c.reg.add_solid(Solid::box_("world_solid", 2.0 * half.x, 2.0 * half.y, 2.0 * half.z))?;
        let mut w = LogicalVolume::new("world", "world_solid", "G4_Galactic");
        w.add_daughter(PhysicalVolume::new(&format!("{world}_pv"), &world, Placement::new()));
        c.reg.add_logical_volume(w)?;
        c.reg.set_world("world");
    }
    Ok(Converted { model: c.reg, warnings: c.warnings })
}

struct Conv<'a> {
    a: &'a Arena,
    reg: Registry,
    opts: &'a RootOptions,
    warnings: Vec<String>,
    /// Name counters per kind ("solid", "lv", "pv", "mat", ...).
    names: HashMap<(&'static str, String), usize>,
    shapes: HashMap<ObjId, Option<String>>,
    materials: HashMap<ObjId, String>,
    volumes: HashMap<ObjId, Option<String>>,
}

fn clean(s: &str) -> String {
    let s = s.replace(':', "");
    if s.is_empty() { "unnamed".into() } else { s }
}

/// Affine transform of a TGeoMatrix (cm → mm).
pub fn matrix_affine(a: &Arena, id: Option<ObjId>) -> Affine {
    let Some(id) = id else { return Affine::IDENTITY };
    let m = &a[id];
    let t = m.floats("fTranslation").unwrap_or_else(|| vec![0.0; 3]);
    let t = v3(t[0], t[1], t[2]) * CM;
    let rot = |r: &[f64]| Mat3::from_cols(v3(r[0], r[3], r[6]), v3(r[1], r[4], r[7]), v3(r[2], r[5], r[8]));
    let lin = match m.class.as_str() {
        "TGeoIdentity" | "TGeoTranslation" => Mat3::IDENTITY,
        "TGeoRotation" => m.floats("fRotationMatrix").filter(|r| r.len() == 9).map(|r| rot(&r)).unwrap_or(Mat3::IDENTITY),
        "TGeoScale" => {
            let s = m.floats("fScale").unwrap_or_else(|| vec![1.0; 3]);
            Mat3::scale(v3(s[0], s[1], s[2]))
        }
        "TGeoCombiTrans" | "TGeoGenTrans" => {
            let r = m.obj("fRotation").and_then(|r| a[r].floats("fRotationMatrix")).filter(|r| r.len() == 9).map(|r| rot(&r)).unwrap_or(Mat3::IDENTITY);
            match (m.class.as_str(), m.floats("fScale")) {
                ("TGeoGenTrans", Some(s)) => r * Mat3::scale(v3(s[0], s[1], s[2])),
                _ => r,
            }
        }
        _ => m.floats("fRotationMatrix").filter(|r| r.len() == 9).map(|r| rot(&r)).unwrap_or(Mat3::IDENTITY),
    };
    Affine::new(lin, t)
}

/// Transform of a boolean operand. ROOT's GDML import stores boolean
/// operand rotations transposed with respect to node matrices (pyg4ometry
/// reads them the same way); this reproduces the original GDML.
fn bool_affine(a: Affine) -> Affine {
    Affine::new(a.m.transpose(), a.t)
}

impl<'a> Conv<'a> {
    fn unique(&mut self, kind: &'static str, base: &str) -> String {
        let base = clean(base);
        let n = self.names.entry((kind, base.clone())).or_insert(0);
        *n += 1;
        if *n == 1 { base } else { format!("{base}__{}", *n - 1) }
    }

    fn warn(&mut self, w: String) {
        if !self.warnings.contains(&w) {
            self.warnings.push(w);
        }
    }

    fn list(&self, id: Option<ObjId>) -> Vec<ObjId> {
        id.and_then(|i| self.a[i].get("fObjects")).and_then(|v| v.as_list()).map(|l| l.iter().filter_map(|x| x.as_obj()).collect()).unwrap_or_default()
    }

    // ------------------------------------------------------------ materials

    fn isotope(&mut self, id: ObjId) -> Result<String> {
        let o = &self.a[id];
        let name = clean(o.name());
        if !self.reg.isotopes.contains_key(&name) {
            let (z, n, a) = (o.i64("fZ").unwrap_or(0) as i32, o.i64("fN").unwrap_or(0) as i32, o.f64("fA").unwrap_or(0.0));
            self.reg.add_isotope(Isotope::new(&name, z, n, a))?;
        }
        Ok(name)
    }

    fn element(&mut self, id: ObjId) -> Result<String> {
        let o = &self.a[id];
        let formula = clean(o.name());
        let name = format!("{formula}_elm");
        if self.reg.elements.contains_key(&name) {
            return Ok(name);
        }
        let isos = self.list(o.obj("fIsotopes"));
        let ab = o.floats("fAbundances").unwrap_or_default();
        let el = if !isos.is_empty() && ab.len() == isos.len() {
            let mut comps = Vec::new();
            for (i, w) in isos.iter().zip(ab) {
                comps.push((self.isotope(*i)?, w.into()));
            }
            Element::from_isotopes(&name, &formula, comps)
        } else {
            Element::simple(&name, &formula, o.i64("fZ").unwrap_or(0) as i32, o.f64("fA").unwrap_or(0.0))
        };
        self.reg.add_element(el)?;
        Ok(name)
    }

    /// Element for (Z, A) given by value only.
    fn element_za(&mut self, z: f64, a: f64) -> Result<String> {
        let sym = crate::nist::element_by_z(z.round() as u32).map(|e| e.1).unwrap_or("X");
        let name = format!("{sym}_elm");
        if let Some(e) = self.reg.elements.get(&name) {
            let same = matches!(&e.kind, crate::material::ElementKind::Simple { a: q, .. } if self.reg.eval(&q.value).is_ok_and(|v| (v - a).abs() < 1e-6));
            if same {
                return Ok(name);
            }
            let n2 = self.unique("element", &format!("{sym}_{a:.3}_elm"));
            self.reg.add_element(Element::simple(&n2, sym, z.round() as i32, a))?;
            return Ok(n2);
        }
        self.reg.add_element(Element::simple(&name, sym, z.round() as i32, a))?;
        Ok(name)
    }

    fn material(&mut self, id: ObjId) -> Result<String> {
        if let Some(m) = self.materials.get(&id) {
            return Ok(m.clone());
        }
        let o: &Obj = &self.a[id];
        let raw = o.name().to_string();
        let density = o.f64("fDensity").unwrap_or(0.0);
        if crate::nist::is_nist_material(&clean(&raw)) {
            let n = clean(&raw);
            self.reg.ensure_nist_material(&n);
            self.materials.insert(id, n.clone());
            return Ok(n);
        }
        if raw.eq_ignore_ascii_case("dummy") || (density <= 0.0 && self.opts.upgrade_vacuum) {
            self.materials.insert(id, "G4_Galactic".into());
            return Ok("G4_Galactic".into());
        }
        let name = self.unique("mat", &raw);
        let mut m = if o.is_a("TGeoMixture") {
            let els = self.list(o.obj("fElements"));
            let w = o.floats("fWeights").unwrap_or_default();
            let mut comps: Vec<(String, f64)> = Vec::new();
            if !els.is_empty() && els.len() == w.len() {
                for (e, wi) in els.iter().zip(&w) {
                    comps.push((self.element(*e)?, *wi));
                }
            } else {
                let z = o.floats("fZmixture").unwrap_or_default();
                let a = o.floats("fAmixture").unwrap_or_default();
                for i in 0..w.len().min(z.len()).min(a.len()) {
                    comps.push((self.element_za(z[i], a[i])?, w[i]));
                }
            }
            if comps.is_empty() {
                return Err(Error::Invalid(format!("ROOT: mixture `{raw}` has no components")));
            }
            let refs: Vec<(&str, f64)> = comps.iter().map(|(n, f)| (n.as_str(), *f)).collect();
            Material::mass_fractions(&name, density, &refs)
        } else {
            Material::single_element(&name, o.f64("fZ").unwrap_or(0.0), o.f64("fA").unwrap_or(0.0), density)
        };
        let o: &Obj = &self.a[id];
        m.state = match o.i64("fState") {
            Some(1) => Some("solid".into()),
            Some(2) => Some("liquid".into()),
            Some(3) => Some("gas".into()),
            _ => None,
        };
        if let Some(t) = o.f64("fTemperature") {
            m.temperature = Some(Quantity::new(t, "K"));
        }
        if let Some(p) = o.f64("fPressure") {
            m.pressure = Some(Quantity::new(p / PASCAL_G4, "pascal"));
        }
        self.reg.add_material(m)?;
        self.materials.insert(id, name.clone());
        Ok(name)
    }

    // --------------------------------------------------------------- shapes

    fn shape(&mut self, id: ObjId) -> Result<Option<String>> {
        if let Some(s) = self.shapes.get(&id) {
            return Ok(s.clone());
        }
        let r = self.shape_new(id);
        let r = match r {
            Ok(r) => r,
            Err(e) => {
                let o = &self.a[id];
                self.warn(format!("ROOT shape `{}` ({}): {e}", o.name(), o.class));
                None
            }
        };
        self.shapes.insert(id, r.clone());
        Ok(r)
    }

    fn shape_new(&mut self, id: ObjId) -> Result<Option<String>> {
        let o = &self.a[id];
        let class = o.class.clone();
        let g = |k: &str| o.f64(k).unwrap_or(0.0);
        let name = self.unique("solid", o.name());
        let deg = |s: Solid| s.with_units("mm", "deg");
        let solid = match class.as_str() {
            "TGeoBBox" => {
                if g("fDX") <= 0.0 || g("fDY") <= 0.0 || g("fDZ") <= 0.0 {
                    return Ok(None);
                }
                let b = Solid::box_(&name, 2.0 * CM * g("fDX"), 2.0 * CM * g("fDY"), 2.0 * CM * g("fDZ"));
                let org = o.floats("fOrigin").unwrap_or_else(|| vec![0.0; 3]);
                if org.iter().any(|x| *x != 0.0) {
                    // an offset box: intersect the box with itself, both
                    // translated to the origin
                    let inner = format!("{name}_unshifted");
                    let mut b = b;
                    b.name = inner.clone();
                    self.reg.add_solid(b)?;
                    let pl = Placement::new().with_position(org[0] * CM, org[1] * CM, org[2] * CM, "mm");
                    Solid::new(&name, SolidKind::Boolean { op: BoolOp::Intersection, first: inner.clone(), second: inner, placement: pl.clone(), first_placement: pl })
                } else {
                    b
                }
            }
            "TGeoTube" | "TGeoTubeSeg" => {
                if g("fDz") <= 0.0 || g("fRmax") <= 0.0 {
                    return Ok(None);
                }
                let (p1, dp) = if class == "TGeoTubeSeg" { (g("fPhi1"), g("fPhi2") - g("fPhi1")) } else { (0.0, 360.0) };
                deg(Solid::tubs(&name, CM * g("fRmin"), CM * g("fRmax"), 2.0 * CM * g("fDz"), p1, dp))
            }
            "TGeoCtub" => {
                let nl = o.floats("fNlow").unwrap_or_else(|| vec![0.0, 0.0, -1.0]);
                let nh = o.floats("fNhigh").unwrap_or_else(|| vec![0.0, 0.0, 1.0]);
                deg(Solid::new(
                    &name,
                    SolidKind::CutTubs {
                        rmin: (CM * g("fRmin")).into(),
                        rmax: (CM * g("fRmax")).into(),
                        z: (2.0 * CM * g("fDz")).into(),
                        startphi: g("fPhi1").into(),
                        deltaphi: (g("fPhi2") - g("fPhi1")).into(),
                        low_x: nl[0].into(),
                        low_y: nl[1].into(),
                        low_z: nl[2].into(),
                        high_x: nh[0].into(),
                        high_y: nh[1].into(),
                        high_z: nh[2].into(),
                    },
                ))
            }
            "TGeoCone" | "TGeoConeSeg" => {
                if g("fDz") <= 0.0 {
                    return Ok(None);
                }
                let (p1, dp) = if class == "TGeoConeSeg" { (g("fPhi1"), g("fPhi2") - g("fPhi1")) } else { (0.0, 360.0) };
                deg(Solid::cons(&name, CM * g("fRmin1"), CM * g("fRmax1"), CM * g("fRmin2"), CM * g("fRmax2"), 2.0 * CM * g("fDz"), p1, dp))
            }
            "TGeoPara" => deg(Solid::new(
                &name,
                SolidKind::Para {
                    x: (2.0 * CM * g("fX")).into(),
                    y: (2.0 * CM * g("fY")).into(),
                    z: (2.0 * CM * g("fZ")).into(),
                    alpha: g("fAlpha").into(),
                    theta: g("fTheta").into(),
                    phi: g("fPhi").into(),
                },
            )),
            "TGeoTrd1" => Solid::trd(&name, 2.0 * CM * g("fDx1"), 2.0 * CM * g("fDx2"), 2.0 * CM * g("fDy"), 2.0 * CM * g("fDy"), 2.0 * CM * g("fDz")),
            "TGeoTrd2" => Solid::trd(&name, 2.0 * CM * g("fDx1"), 2.0 * CM * g("fDx2"), 2.0 * CM * g("fDy1"), 2.0 * CM * g("fDy2"), 2.0 * CM * g("fDz")),
            "TGeoArb8" => self.arb8(o, &name)?,
            "TGeoTrap" | "TGeoGtra" => {
                let bad = |s: &str| g(&format!("fBl{s}")) <= 0.0 || g(&format!("fTl{s}")) <= 0.0 || g(&format!("fH{s}")) <= 0.0;
                let twist = if class == "TGeoGtra" { g("fTwistAngle") } else { 0.0 };
                if bad("1") || bad("2") {
                    self.arb8(o, &name)?
                } else if twist != 0.0 {
                    deg(Solid::new(
                        &name,
                        SolidKind::TwistedTrap {
                            twist: twist.into(),
                            z: (2.0 * CM * g("fDz")).into(),
                            theta: g("fTheta").into(),
                            phi: g("fPhi").into(),
                            y1: (2.0 * CM * g("fH1")).into(),
                            x1: (2.0 * CM * g("fBl1")).into(),
                            x2: (2.0 * CM * g("fTl1")).into(),
                            y2: (2.0 * CM * g("fH2")).into(),
                            x3: (2.0 * CM * g("fBl2")).into(),
                            x4: (2.0 * CM * g("fTl2")).into(),
                            alpha: g("fAlpha1").into(),
                        },
                    ))
                } else {
                    deg(Solid::new(
                        &name,
                        SolidKind::Trap {
                            z: (2.0 * CM * g("fDz")).into(),
                            theta: g("fTheta").into(),
                            phi: g("fPhi").into(),
                            y1: (2.0 * CM * g("fH1")).into(),
                            x1: (2.0 * CM * g("fBl1")).into(),
                            x2: (2.0 * CM * g("fTl1")).into(),
                            alpha1: g("fAlpha1").into(),
                            y2: (2.0 * CM * g("fH2")).into(),
                            x3: (2.0 * CM * g("fBl2")).into(),
                            x4: (2.0 * CM * g("fTl2")).into(),
                            alpha2: g("fAlpha2").into(),
                        },
                    ))
                }
            }
            "TGeoSphere" => {
                if g("fRmax") <= 0.0 {
                    return Ok(None);
                }
                deg(Solid::sphere(&name, CM * g("fRmin"), CM * g("fRmax"), g("fPhi1"), g("fPhi2") - g("fPhi1"), g("fTheta1"), g("fTheta2") - g("fTheta1")))
            }
            "TGeoTorus" => {
                if g("fRmax") <= 0.0 {
                    return Ok(None);
                }
                deg(Solid::torus(&name, CM * g("fRmin"), CM * g("fRmax"), CM * g("fR"), g("fPhi1"), g("fDphi")))
            }
            "TGeoPcon" | "TGeoPgon" => {
                let z = o.floats("fZ").unwrap_or_default();
                let rmin = o.floats("fRmin").unwrap_or_default();
                let rmax = o.floats("fRmax").unwrap_or_default();
                let n = z.len().min(rmin.len()).min(rmax.len());
                let planes: Vec<ZPlane> = (0..n).map(|i| ZPlane::new(CM * rmin[i], CM * rmax[i], CM * z[i])).collect();
                if class == "TGeoPgon" {
                    deg(Solid::polyhedra(&name, g("fPhi1"), g("fDphi"), o.i64("fNedges").unwrap_or(1), planes))
                } else {
                    deg(Solid::polycone(&name, g("fPhi1"), g("fDphi"), planes))
                }
            }
            "TGeoEltu" => {
                if g("fRmin") <= 0.0 || g("fRmax") <= 0.0 || g("fDz") <= 0.0 {
                    return Ok(None);
                }
                Solid::new(&name, SolidKind::EllipticalTube { dx: (CM * g("fRmin")).into(), dy: (CM * g("fRmax")).into(), dz: (CM * g("fDz")).into() })
            }
            "TGeoParaboloid" => {
                if g("fDz") <= 0.0 || g("fRhi") <= 0.0 {
                    return Ok(None);
                }
                Solid::new(&name, SolidKind::Paraboloid { rlo: (CM * g("fRlo")).into(), rhi: (CM * g("fRhi")).into(), dz: (CM * g("fDz")).into() })
            }
            "TGeoHype" => {
                if g("fDz") <= 0.0 {
                    return Ok(None);
                }
                deg(Solid::new(
                    &name,
                    SolidKind::Hype {
                        rmin: (CM * g("fRmin")).into(),
                        rmax: (CM * g("fRmax")).into(),
                        inst: g("fStIn").into(),
                        outst: g("fStOut").into(),
                        z: (2.0 * CM * g("fDz")).into(),
                    },
                ))
            }
            "TGeoXtru" => {
                let x = o.floats("fX").unwrap_or_default();
                let y = o.floats("fY").unwrap_or_default();
                let z = o.floats("fZ").unwrap_or_default();
                let s = o.floats("fScale").unwrap_or_default();
                let x0 = o.floats("fX0").unwrap_or_default();
                let y0 = o.floats("fY0").unwrap_or_default();
                let poly: Vec<[f64; 2]> = x.iter().zip(&y).map(|(a, b)| [CM * a, CM * b]).collect();
                let secs: Vec<(f64, f64, f64, f64)> = (0..z.len())
                    .map(|i| (CM * z[i], CM * x0.get(i).copied().unwrap_or(0.0), CM * y0.get(i).copied().unwrap_or(0.0), s.get(i).copied().unwrap_or(1.0)))
                    .collect();
                Solid::extruded(&name, &poly, &secs)
            }
            "TGeoTessellated" => {
                let verts: Vec<[f64; 3]> = o
                    .get("fVertices")
                    .and_then(|v| v.as_list())
                    .unwrap_or(&[])
                    .iter()
                    .filter_map(|v| v.as_obj())
                    .map(|v| self.a[v].floats("fVec").unwrap_or_else(|| vec![0.0; 3]))
                    .map(|p| [p[0] * CM, p[1] * CM, p[2] * CM])
                    .collect();
                let facets: Vec<Vec<usize>> = o
                    .get("fFacets")
                    .and_then(|v| v.as_list())
                    .unwrap_or(&[])
                    .iter()
                    .filter_map(|v| v.as_obj())
                    .map(|f| {
                        let fo = &self.a[f];
                        let n = fo.i64("fNvert").unwrap_or(3).clamp(3, 4) as usize;
                        let iv = fo.get("fIvert").and_then(|v| match v {
                            Value::Ints(i) => Some(i.clone()),
                            _ => None,
                        });
                        iv.unwrap_or_default().into_iter().take(n).map(|x| x.max(0) as usize).collect()
                    })
                    .collect();
                if verts.is_empty() || facets.is_empty() {
                    return Err(Error::Invalid("empty tessellated shape".into()));
                }
                for (i, p) in verts.iter().enumerate() {
                    self.reg.add_position(&format!("{name}_v{i}"), p[0], p[1], p[2], "mm")?;
                }
                let facets = facets
                    .into_iter()
                    .filter(|f| f.len() >= 3 && f.iter().all(|i| *i < verts.len()))
                    .map(|f| Facet { vertices: f.iter().map(|i| format!("{name}_v{i}")).collect(), relative: false })
                    .collect();
                Solid::new(&name, SolidKind::Tessellated { facets })
            }
            "TGeoScaledShape" => {
                let inner = o.obj("fShape").ok_or_else(|| Error::Invalid("scaled shape without shape".into()))?;
                let s = o.obj("fScale").and_then(|s| self.a[s].floats("fScale")).unwrap_or_else(|| vec![1.0; 3]);
                let Some(inner) = self.shape(inner)? else { return Ok(None) };
                Solid::scaled(&name, &inner, s[0], s[1], s[2])
            }
            "TGeoCompositeShape" => {
                let node = o.obj("fNode").ok_or_else(|| Error::Invalid("composite shape without boolean node".into()))?;
                let n = &self.a[node];
                let op = match n.class.as_str() {
                    "TGeoUnion" => BoolOp::Union,
                    "TGeoSubtraction" => BoolOp::Subtraction,
                    "TGeoIntersection" => BoolOp::Intersection,
                    c => return Err(Error::Unsupported(format!("boolean node {c}"))),
                };
                let (l, r) = (n.obj("fLeft"), n.obj("fRight"));
                let ml = bool_affine(matrix_affine(self.a, n.obj("fLeftMat")));
                let mr = bool_affine(matrix_affine(self.a, n.obj("fRightMat")));
                let (Some(l), Some(r)) = (l, r) else { return Err(Error::Invalid("boolean with a missing operand".into())) };
                let (Some(ls), Some(rs)) = (self.shape(l)?, self.shape(r)?) else { return Ok(None) };
                Solid::new(&name, SolidKind::Boolean { op, first: ls, second: rs, placement: placement_from_affine(&mr), first_placement: placement_from_affine(&ml) })
            }
            "TGeoShapeAssembly" => return Ok(None),
            "TGeoHalfSpace" => return Err(Error::Unsupported("infinite half space".into())),
            _ => {
                self.warn(format!("ROOT shape class {class} (`{}`) not supported: replaced by its bounding box", o.name()));
                Solid::box_(&name, 2.0 * CM * g("fDX"), 2.0 * CM * g("fDY"), 2.0 * CM * g("fDZ"))
            }
        };
        self.reg.add_solid(solid)?;
        Ok(Some(name))
    }

    fn arb8(&mut self, o: &Obj, name: &str) -> Result<Solid> {
        let xy = o.floats("fXY").or_else(|| {
            // fXY[8][2] may come as a list of lists
            o.get("fXY").and_then(|v| v.as_list()).map(|l| l.iter().filter_map(|x| x.as_floats()).flatten().collect())
        });
        let xy = xy.filter(|v| v.len() == 16).ok_or_else(|| Error::Invalid("Arb8 without 8 vertices".into()))?;
        let dz = o.f64("fDz").unwrap_or(0.0);
        if dz <= 0.0 {
            return Err(Error::Invalid("Arb8 with zero length".into()));
        }
        let v: Vec<f64> = xy.iter().map(|x| x * CM).collect();
        Ok(Solid::new(
            name,
            SolidKind::GenericTrap {
                v1x: v[0].into(),
                v1y: v[1].into(),
                v2x: v[2].into(),
                v2y: v[3].into(),
                v3x: v[4].into(),
                v3y: v[5].into(),
                v4x: v[6].into(),
                v4y: v[7].into(),
                v5x: v[8].into(),
                v5y: v[9].into(),
                v6x: v[10].into(),
                v6y: v[11].into(),
                v7x: v[12].into(),
                v7y: v[13].into(),
                v8x: v[14].into(),
                v8y: v[15].into(),
                dz: (dz * CM).into(),
            },
        ))
    }

    // -------------------------------------------------------------- volumes

    fn volume(&mut self, id: ObjId, depth: usize) -> Result<Option<String>> {
        if let Some(v) = self.volumes.get(&id) {
            return Ok(v.clone());
        }
        let o = &self.a[id];
        let class = o.class.clone();
        let vname = o.name().to_string();
        let is_assembly = class == "TGeoVolumeAssembly";
        if class == "TGeoVolumeMulti" {
            self.warn(format!("ROOT volume `{vname}`: TGeoVolumeMulti (divisions) not supported"));
            self.volumes.insert(id, None);
            return Ok(None);
        }
        let name = self.unique("lv", &vname);
        if is_assembly {
            self.reg.add_assembly(AssemblyVolume::new(&name))?;
        } else {
            let Some(shape) = o.obj("fShape") else {
                self.volumes.insert(id, None);
                return Ok(None);
            };
            let Some(solid) = self.shape(shape)? else {
                self.warn(format!("ROOT volume `{vname}` skipped: its shape could not be converted"));
                self.volumes.insert(id, None);
                return Ok(None);
            };
            let o = &self.a[id];
            let mat = match o.obj("fMedium").and_then(|m| self.a[m].obj("fMaterial")) {
                Some(m) => self.material(m)?,
                None => {
                    self.warn(format!("ROOT volume `{vname}` has no material: using G4_Galactic"));
                    "G4_Galactic".into()
                }
            };
            self.reg.add_logical_volume(LogicalVolume::new(&name, &solid, &mat))?;
        }
        self.volumes.insert(id, Some(name.clone()));
        if depth >= self.opts.max_depth {
            return Ok(Some(name));
        }
        let nodes = self.list(self.a[id].obj("fNodes"));
        for nid in nodes {
            let n = &self.a[nid];
            let nname = n.name().to_string();
            if self.opts.skip_overlapping_nodes && n.bits() & K_GEO_NODE_OVERLAP != 0 {
                self.warn(format!("ROOT node `{nname}` is overlapping (MANY): skipped"));
                continue;
            }
            let Some(vol) = n.obj("fVolume") else { continue };
            let xf = if n.class == "TGeoNodeOffset" {
                // one cell of a division: offset along the pattern axis
                let off = n.f64("fOffset").unwrap_or(0.0) * CM;
                let finder = n.obj("fFinder").map(|f| self.a[f].class.clone()).unwrap_or_default();
                match finder.as_str() {
                    "TGeoPatternX" => Affine::translation(v3(off, 0.0, 0.0)),
                    "TGeoPatternY" => Affine::translation(v3(0.0, off, 0.0)),
                    "TGeoPatternZ" => Affine::translation(v3(0.0, 0.0, off)),
                    "TGeoPatternCylR" => Affine::IDENTITY,
                    f => {
                        self.warn(format!("ROOT node `{nname}`: division pattern {f} not supported"));
                        continue;
                    }
                }
            } else {
                matrix_affine(self.a, n.obj("fMatrix"))
            };
            let number = n.i64("fNumber").unwrap_or(0);
            let Some(dname) = self.volume(vol, depth + 1)? else {
                self.warn(format!("ROOT node `{nname}` skipped: its volume could not be converted"));
                continue;
            };
            let pv_name = self.unique("pv", &nname);
            let pv = PhysicalVolume::new(&pv_name, &dname, placement_from_affine(&xf)).with_copy_number(number);
            if is_assembly {
                self.reg.assemblies.get_mut(&name).unwrap().daughters.push(pv);
            } else {
                self.reg.add_daughter(&name, pv)?;
            }
        }
        Ok(Some(name))
    }
}
