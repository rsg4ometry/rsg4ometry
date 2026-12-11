//! Editing logical volumes: replacing a volume's solid, culling or
//! clipping its daughters to a region, and tessellating its solid
//! (pyg4ometry `LogicalVolume.replaceSolid`, `cullDaughtersOutsideSolid`,
//! `changeSolidAndTrimGeometry`, `clipGeometry`, `makeSolidTessellated`,
//! `depth` and `misc.NestedBoxes`).
//!
//! Transforms follow Geant4's GDML conventions throughout: a solid
//! "placed with rotation `r` and position `p`" in a logical volume maps
//! its points `x` to `from_gdml_rotation(r)·x + p`, exactly as a daughter
//! placement would. pyg4ometry's `clipGeometry` composes the boolean
//! rotation of clipped daughters with the wrong handedness (its clipped
//! daughters protrude from the clipping box); the operations here keep
//! every clipped daughter inside the region.

use crate::define::{Placement, VecRef, Vector};
use crate::error::{Error, Result};
use crate::math::{v3, Affine, Mat3, Vec3};
use crate::mesh::{Csg, Mesh, Mesher};
use crate::registry::Registry;
use crate::solid::{BoolOp, Solid, SolidKind};
use crate::volume::{AssemblyVolume, LogicalVolume, PhysicalVolume};
use std::collections::HashMap;

/// Boxes `<base>_0` .. `<base>_<n>`, the i-th `i·step` smaller than
/// `size` (pyg4ometry `misc.NestedBoxes`). Returns their names.
pub fn nested_boxes(reg: &mut Registry, base: &str, size: [f64; 3], lunit: &str, step: [f64; 3], n: usize) -> Result<Vec<String>> {
    let mut out = Vec::new();
    for i in 0..=n {
        let name = format!("{base}_{i}");
        let f = i as f64;
        reg.add_solid(Solid::box_(&name, size[0] - f * step[0], size[1] - f * step[1], size[2] - f * step[2]).with_units(lunit, "rad"))?;
        out.push(name);
    }
    Ok(out)
}

/// Where a daughter lies with respect to a region.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Containment {
    Outside,
    Inside,
    Intersecting,
}

/// GDML placement (inline, named `<name>_pos` / `<name>_rot`, plus
/// `<name>_sca` for reflections) reproducing the transform `t`.
pub fn placement_from_affine(name: &str, t: &Affine) -> Placement {
    let reflect = t.m.det() < 0.0;
    let s = v3(1.0, 1.0, -1.0);
    let m = if reflect { t.m * Mat3::scale(s) } else { t.m };
    let r = m.to_gdml_rotation();
    let zero = |x: f64| if x.abs() < 1e-12 { 0.0 } else { x };
    Placement {
        position: Some(VecRef::Inline { name: Some(format!("{name}_pos")), v: Vector::new(zero(t.t.x), zero(t.t.y), zero(t.t.z), "mm") }),
        rotation: Some(VecRef::Inline { name: Some(format!("{name}_rot")), v: Vector::new(zero(r.x), zero(r.y), zero(r.z), "rad") }),
        scale: reflect.then(|| VecRef::Inline { name: Some(format!("{name}_sca")), v: Vector::new(s.x, s.y, s.z, "") }),
    }
}

fn unique(taken: &dyn Fn(&str) -> bool, base: &str, counter: &mut HashMap<String, usize>) -> String {
    loop {
        let k = counter.entry(base.to_string()).or_insert(0);
        *k += 1;
        let n = format!("{base}_n_{k}");
        if !taken(&n) {
            return n;
        }
    }
}

impl Registry {
    /// Depth of the placement tree below `lv` (1 without daughters), as
    /// pyg4ometry `LogicalVolume.depth`. Assemblies count as a level.
    pub fn lv_depth(&self, lv: &str) -> Result<usize> {
        let mut d = 0;
        for pv in self.daughters(lv)? {
            d = d.max(self.lv_depth(&pv.volume)?);
        }
        Ok(d + 1)
    }

    /// Mesh of daughter `pv` in its mother's frame: its logical volume's
    /// solid, or the union of an assembly's contents. `None` for replicas,
    /// divisions and parameterised volumes.
    pub fn daughter_mesh(&self, m: &Mesher, pv: &PhysicalVolume) -> Result<Option<Csg>> {
        let Some(p) = pv.placement() else { return Ok(None) };
        let t = self.placement_transform(p)?;
        let local = if let Some(lv) = self.logical_volumes.get(&pv.volume) {
            m.solid(&lv.solid)?
        } else {
            let mut u: Option<Csg> = None;
            for d in &self.assembly(&pv.volume)?.daughters {
                if let Some(c) = self.daughter_mesh(m, d)? {
                    u = Some(match u {
                        None => c,
                        Some(x) => x.union(&c),
                    });
                }
            }
            match u {
                Some(u) => u,
                None => return Ok(None),
            }
        };
        Ok(Some(local.transformed(&t)))
    }

    fn containment(mesh: &Csg, region: &Csg) -> Containment {
        let v = mesh.volume().abs();
        let inter = mesh.intersect(region);
        let vi = if inter.is_empty() { 0.0 } else { inter.volume().abs() };
        let tol = 1e-9 * v.max(1.0);
        if vi <= tol {
            Containment::Outside
        } else if (v - vi).abs() <= 1e-7 * v.max(1.0) {
            Containment::Inside
        } else {
            Containment::Intersecting
        }
    }

    /// Classify the daughters of `lv` against `solid` placed in `lv` by
    /// `t` (`None` for daughters that cannot be meshed).
    pub fn classify_daughters(&self, lv: &str, solid: &str, t: &Affine) -> Result<Vec<Option<Containment>>> {
        let m = Mesher::new(self);
        let region = m.solid(solid)?.transformed(t);
        self.daughters(lv)?.iter().map(|pv| Ok(self.daughter_mesh(&m, pv)?.map(|c| Self::containment(&c, &region)))).collect()
    }

    /// Remove the daughters of `lv` lying entirely outside `solid` placed
    /// in `lv` with GDML `rotation` (rad) and `position` (mm) (pyg4ometry
    /// `cullDaughtersOutsideSolid`). Returns the number removed.
    pub fn cull_daughters_outside_solid(&mut self, lv: &str, solid: &str, rotation: Vec3, position: Vec3) -> Result<usize> {
        let c = self.classify_daughters(lv, solid, &Affine::from_gdml(position, rotation, v3(1.0, 1.0, 1.0)))?;
        let l = self.logical_volume_mut(lv)?;
        let before = l.daughters.len();
        let mut it = c.iter();
        l.daughters.retain(|_| it.next().copied().flatten() != Some(Containment::Outside));
        Ok(before - l.daughters.len())
    }

    /// Give `lv` the solid `solid`, placed in the old frame with GDML
    /// `rotation` and `position`; the daughters are re-expressed in the new
    /// solid's frame (pyg4ometry `replaceSolid`, positions named
    /// `<pv>_ReplaceSolidPos` / `_ReplaceSolidRot`).
    pub fn replace_solid(&mut self, lv: &str, solid: &str, rotation: Vec3, position: Vec3) -> Result<()> {
        self.solid(solid)?;
        let t = Affine::from_gdml(position, rotation, v3(1.0, 1.0, 1.0));
        let inv = t.inverse();
        let identity = t.m.is_identity(1e-15) && t.t.length() == 0.0;
        let mut daughters = self.logical_volume(lv)?.daughters.clone();
        for pv in &mut daughters {
            let Some(p) = pv.placement() else {
                if identity {
                    continue;
                }
                return Err(Error::Invalid(format!("replace_solid: cannot move `{}` (not a plain placement)", pv.name)));
            };
            let d = inv.compose(&self.placement_transform(p)?);
            let np = placement_from_affine(&format!("{}_ReplaceSolid", pv.name), &d);
            let np = Placement {
                position: np.position.map(|v| rename(v, &format!("{}_ReplaceSolidPos", pv.name))),
                rotation: np.rotation.map(|v| rename(v, &format!("{}_ReplaceSolidRot", pv.name))),
                scale: np.scale,
            };
            *pv = PhysicalVolume::new(&pv.name, &pv.volume, np).with_copy_number(pv.copy_number());
        }
        let l = self.logical_volume_mut(lv)?;
        l.solid = solid.to_string();
        l.daughters = daughters;
        Ok(())
    }

    /// Change the solid of `lv` to `solid` (placed with `rotation`,
    /// `position` in the old frame, which becomes the new frame), removing
    /// daughters entirely outside it and replacing the solids of those
    /// crossing its surface by their intersection with it (new logical
    /// volumes `<lv>_n_<k>`, solids `<solid>_n_<new solid>_<k>`), as
    /// pyg4ometry `changeSolidAndTrimGeometry`.
    pub fn change_solid_and_trim_geometry(&mut self, lv: &str, solid: &str, rotation: Vec3, position: Vec3) -> Result<()> {
        let t = Affine::from_gdml(position, rotation, v3(1.0, 1.0, 1.0));
        let class = self.classify_daughters(lv, solid, &t)?;
        {
            let l = self.logical_volume_mut(lv)?;
            let mut it = class.iter();
            l.daughters.retain(|_| it.next().copied().flatten() != Some(Containment::Outside));
        }
        let kept: Vec<Option<Containment>> = class.into_iter().filter(|c| *c != Some(Containment::Outside)).collect();
        self.replace_solid(lv, solid, rotation, position)?;
        let mut solid_count = HashMap::new();
        let mut lv_count = HashMap::new();
        let daughters = self.logical_volume(lv)?.daughters.clone();
        let mut new_daughters = Vec::new();
        for (pv, c) in daughters.into_iter().zip(kept) {
            if c != Some(Containment::Intersecting) || !self.logical_volumes.contains_key(&pv.volume) {
                new_daughters.push(pv);
                continue;
            }
            // daughter frame: new solid seen from the daughter
            let d = self.placement_transform(pv.placement().unwrap())?;
            let old = self.logical_volume(&pv.volume)?.clone();
            let sname = {
                let reg = &*self;
                unique(&|n| reg.solids.contains_key(n), &format!("{}_n_{solid}", old.solid), &mut solid_count)
            };
            let bp = placement_from_affine(&format!("{sname}_second"), &d.inverse());
            self.add_solid(Solid::new(&sname, SolidKind::Boolean { op: BoolOp::Intersection, first: old.solid.clone(), second: solid.into(), first_placement: Placement::new(), placement: bp }))?;
            let lname = {
                let reg = &*self;
                unique(&|n| reg.logical_volumes.contains_key(n) || reg.assemblies.contains_key(n), &old.name, &mut lv_count)
            };
            let mut nl = old.clone();
            nl.name = lname.clone();
            nl.solid = sname;
            self.add_logical_volume(nl)?;
            let mut pv = pv;
            pv.volume = lname;
            new_daughters.push(pv);
        }
        self.logical_volume_mut(lv)?.daughters = new_daughters;
        Ok(())
    }

    /// Clip the geometry below `lv` to nested regions (pyg4ometry
    /// `clipGeometry` with `misc.NestedBoxes`): `solids[0]`, placed in `lv`
    /// with GDML `rotation` and `position`, decides which daughters are
    /// removed (outside), kept (inside) or clipped (crossing). A crossing
    /// daughter gets a copy of its volume, `<pv>_n_<k>`, whose solid is
    /// intersected with the next region `solids[1]` (`<solid>_n_<k>`;
    /// daughters with nothing inside that region are removed) and
    /// whose daughters (renamed `<copy>_<pv>`) are clipped in turn, one
    /// nesting level per region (the last region is reused when the tree
    /// is deeper). `lv` keeps its own solid.
    pub fn clip_geometry(&mut self, lv: &str, solids: &[String], rotation: Vec3, position: Vec3) -> Result<()> {
        if solids.is_empty() {
            return Err(Error::Invalid("clip_geometry: no clipping solids".into()));
        }
        let t = Affine::from_gdml(position, rotation, v3(1.0, 1.0, 1.0));
        let mut counts = (HashMap::new(), HashMap::new());
        self.clip_rec(lv, solids, 0, &t, &mut counts)
    }

    fn clip_rec(&mut self, vol: &str, solids: &[String], level: usize, t: &Affine, counts: &mut (HashMap<String, usize>, HashMap<String, usize>)) -> Result<()> {
        let region = &solids[level.min(solids.len() - 1)];
        let next = &solids[(level + 1).min(solids.len() - 1)];
        // containment in this level's region, and for crossing daughters
        // whether anything is left inside the next (smaller) region
        let class = {
            let m = Mesher::new(self);
            let r = m.solid(region)?.transformed(t);
            let rn = m.solid(next)?.transformed(t);
            self.daughters(vol)?
                .iter()
                .map(|pv| {
                    Ok(self.daughter_mesh(&m, pv)?.map(|c| match Self::containment(&c, &r) {
                        Containment::Intersecting if Self::containment(&c, &rn) == Containment::Outside => Containment::Outside,
                        x => x,
                    }))
                })
                .collect::<Result<Vec<_>>>()?
        };
        let daughters = self.daughters(vol)?.to_vec();
        let mut out = Vec::new();
        for (pv, c) in daughters.into_iter().zip(class) {
            match c {
                Some(Containment::Outside) => continue,
                Some(Containment::Intersecting) => {}
                _ => {
                    out.push(pv);
                    continue;
                }
            }
            let d = self.placement_transform(pv.placement().unwrap())?;
            // region in the daughter's frame
            let td = d.inverse().compose(t);
            let copy = {
                let reg = &*self;
                unique(&|n| reg.logical_volumes.contains_key(n) || reg.assemblies.contains_key(n), &pv.name, &mut counts.1)
            };
            let inner: Vec<PhysicalVolume> = self
                .daughters(&pv.volume)?
                .iter()
                .map(|x| {
                    let mut x = x.clone();
                    x.name = format!("{copy}_{}", x.name);
                    x
                })
                .collect();
            if let Some(old) = self.logical_volumes.get(&pv.volume).cloned() {
                let sname = {
                    let reg = &*self;
                    unique(&|n| reg.solids.contains_key(n), &old.solid, &mut counts.0)
                };
                let bp = placement_from_affine(&format!("{sname}_second"), &td);
                self.add_solid(Solid::new(&sname, SolidKind::Boolean { op: BoolOp::Intersection, first: old.solid.clone(), second: next.clone(), first_placement: Placement::new(), placement: bp }))?;
                self.add_logical_volume(LogicalVolume { name: copy.clone(), solid: sname, daughters: inner, ..old })?;
            } else {
                let mut a = AssemblyVolume::new(&copy);
                a.daughters = inner;
                self.add_assembly(a)?;
            }
            self.clip_rec(&copy, solids, level + 1, &td, counts)?;
            let mut pv = pv;
            pv.volume = copy;
            out.push(pv);
        }
        match self.logical_volumes.get_mut(vol) {
            Some(l) => l.daughters = out,
            None => self.assemblies.get_mut(vol).ok_or_else(|| Error::undefined("volume", vol))?.daughters = out,
        }
        Ok(())
    }

    /// Replace the solid of `lv` by a tessellated copy of its mesh,
    /// `<solid>_asTesselated` (pyg4ometry `makeSolidTessellated`).
    /// Returns the new solid's name.
    pub fn make_solid_tessellated(&mut self, lv: &str) -> Result<String> {
        let solid = self.logical_volume(lv)?.solid.clone();
        let mesh = Mesh::from_csg(&Mesher::new(self).solid(&solid)?);
        let name = crate::convert::mesh_to_tessellated(self, &mesh, &format!("{solid}_asTesselated"))?;
        self.logical_volume_mut(lv)?.solid = name.clone();
        Ok(name)
    }
}

fn rename(v: VecRef, name: &str) -> VecRef {
    match v {
        VecRef::Inline { v, .. } => VecRef::Inline { name: Some(name.to_string()), v },
        r => r,
    }
}
