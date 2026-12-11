//! Geometry comparison (pyg4ometry `compare`).
//!
//! Compares two geometries (or individual logical volumes, assemblies,
//! placements, materials and solids) with a configurable set of
//! [`Tests`]. The result is a [`ComparisonResult`]: for each test name the
//! list of individual outcomes. As in pyg4ometry, `len()` of a result is
//! the number of distinct test names that recorded something, so a
//! comparison of identical geometries has length 0 (unless all outcomes
//! are requested with `include_all_test_results`).
//!
//! ```no_run
//! use rsg4ometry::compare;
//! let r = compare::gdml_files("a.gdml", "b.gdml", &compare::Tests::default(), false).unwrap();
//! if r.result == compare::TestResult::Failed {
//!     print!("{r}");
//! }
//! ```
//!
//! Volumes are matched between the two geometries by placement name
//! (ignoring Geant4-style `0x1234567` pointer suffixes when
//! `namesIgnorePointer` is on), or by position in the daughter list.

use crate::define::{Placement, VecRef};
use crate::error::{Error, Result};
use crate::material::{ComponentKind, ElementKind, MaterialKind};
use crate::math::{Affine, Vec3};
use crate::mesh::{Csg, MeshOptions, Mesher};
use crate::registry::Registry;
use crate::solid::solid_parameters;
pub use crate::solid::ParamValue;
use crate::units;
use crate::volume::{PhysicalVolume, PvKind};
use indexmap::{IndexMap, IndexSet};
use std::collections::HashSet;
use std::fmt;
use std::path::Path;

/// Which tests to perform, and their tolerances (pyg4ometry `compare.Tests`).
#[derive(Clone, Debug, PartialEq)]
pub struct Tests {
    pub names: bool,
    pub names_ignore_pointer: bool,
    pub n_daughters: bool,
    pub solid_exact: bool,
    pub solid_extent: bool,
    pub shape_extent: bool,
    pub shape_volume: bool,
    pub shape_area: bool,
    /// Position and rotation of placements.
    pub placement: bool,
    pub scale: bool,
    pub copy_number: bool,
    pub materials: bool,
    pub material_class_type: bool,
    /// Number of atoms vs mass fraction.
    pub material_composition_type: bool,
    /// Match daughters by name (otherwise by index).
    pub test_daughters_by_name: bool,

    pub tolerance_solid_parameter_fraction: f64,
    pub tolerance_solid_extent_fraction: f64,
    pub tolerance_volume_fraction: f64,
    pub tolerance_area_fraction: f64,
    pub tolerance_translation_fraction: f64,
    pub tolerance_scale_fraction: f64,
    pub tolerance_rotation_fraction: f64,
    pub tolerance_material_density_fraction: f64,
    pub tolerance_material_mass_fraction: f64,
    /// Mesh resolution used for the shape tests.
    pub mesh: MeshOptions,
}

impl Default for Tests {
    fn default() -> Self {
        Tests {
            names: true,
            names_ignore_pointer: true,
            n_daughters: true,
            solid_exact: true,
            solid_extent: false,
            shape_extent: true,
            shape_volume: true,
            shape_area: true,
            placement: true,
            scale: true,
            copy_number: true,
            materials: true,
            material_class_type: true,
            material_composition_type: true,
            test_daughters_by_name: true,
            tolerance_solid_parameter_fraction: 1e-3,
            tolerance_solid_extent_fraction: 1e-6,
            tolerance_volume_fraction: 1e-2,
            tolerance_area_fraction: 1e-2,
            tolerance_translation_fraction: 1e-6,
            tolerance_scale_fraction: 1e-3,
            tolerance_rotation_fraction: 1e-6,
            tolerance_material_density_fraction: 1e-4,
            tolerance_material_mass_fraction: 1e-4,
            mesh: MeshOptions::default(),
        }
    }
}

impl Tests {
    /// Test names as used by pyg4ometry (and accepted by [`Tests::only`]
    /// and [`Tests::set`]).
    pub const TEST_NAMES: &'static [&'static str] = &[
        "names",
        "namesIgnorePointer",
        "nDaughters",
        "solidExact",
        "solidExtent",
        "shapeExtent",
        "shapeVolume",
        "shapeArea",
        "placement",
        "scale",
        "copyNumber",
        "materials",
        "materialClassType",
        "materialCompositionType",
        "testDaughtersByName",
    ];

    /// All tests switched off, default tolerances.
    pub fn none() -> Self {
        let mut t = Tests::default();
        t.set_all(false);
        t
    }

    /// Only the named tests switched on (pyg4ometry `Tests("a", "b")`).
    pub fn only(names: &[&str]) -> Result<Self> {
        let mut t = Tests::none();
        for n in names {
            t.set(n, true)?;
        }
        Ok(t)
    }

    fn flag_mut(&mut self, name: &str) -> Option<&mut bool> {
        Some(match name {
            "names" => &mut self.names,
            "namesIgnorePointer" => &mut self.names_ignore_pointer,
            "nDaughters" => &mut self.n_daughters,
            "solidExact" => &mut self.solid_exact,
            "solidExtent" => &mut self.solid_extent,
            "shapeExtent" => &mut self.shape_extent,
            "shapeVolume" => &mut self.shape_volume,
            "shapeArea" => &mut self.shape_area,
            "placement" => &mut self.placement,
            "scale" => &mut self.scale,
            "copyNumber" => &mut self.copy_number,
            "materials" => &mut self.materials,
            "materialClassType" => &mut self.material_class_type,
            "materialCompositionType" => &mut self.material_composition_type,
            "testDaughtersByName" => &mut self.test_daughters_by_name,
            _ => return None,
        })
    }

    /// Switch one test on or off by its pyg4ometry name.
    pub fn set(&mut self, name: &str, on: bool) -> Result<()> {
        match self.flag_mut(name) {
            Some(f) => {
                *f = on;
                Ok(())
            }
            None => Err(Error::Invalid(format!(
                "invalid test name `{name}`; available: {}",
                Self::TEST_NAMES.join(", ")
            ))),
        }
    }

    /// Is the named test switched on?
    pub fn get(&self, name: &str) -> Option<bool> {
        self.clone().flag_mut(name).map(|f| *f)
    }

    pub fn set_all(&mut self, on: bool) {
        for n in Self::TEST_NAMES {
            *self.flag_mut(n).unwrap() = on;
        }
    }

    /// Number of tests switched on.
    pub fn len(&self) -> usize {
        Self::TEST_NAMES.iter().filter(|n| self.get(n) == Some(true)).count()
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }
}

impl fmt::Display for Tests {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        for n in Self::TEST_NAMES {
            writeln!(f, "{n}: {}", self.get(n).unwrap())?;
        }
        Ok(())
    }
}

/// Outcome of a test.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TestResult {
    Failed,
    Passed,
    NotTested,
}

impl std::ops::BitOr for TestResult {
    type Output = TestResult;
    /// Failed if either failed; NotTested only if both were not tested.
    fn bitor(self, o: TestResult) -> TestResult {
        match (self, o) {
            (TestResult::NotTested, TestResult::NotTested) => TestResult::NotTested,
            (TestResult::Failed, _) | (_, TestResult::Failed) => TestResult::Failed,
            _ => TestResult::Passed,
        }
    }
}

impl fmt::Display for TestResult {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            TestResult::Failed => "Failed",
            TestResult::Passed => "Passed",
            TestResult::NotTested => "NotTested",
        })
    }
}

/// One outcome of a test, for a named object.
#[derive(Clone, Debug, PartialEq)]
pub struct TestResultNamed {
    pub name: String,
    pub result: TestResult,
    pub details: String,
}

impl TestResultNamed {
    pub fn new(name: impl Into<String>, result: TestResult, details: impl Into<String>) -> Self {
        TestResultNamed { name: name.into(), result, details: details.into() }
    }
}

impl fmt::Display for TestResultNamed {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}: {}: {}", self.name, self.result, self.details)
    }
}

/// Results of a comparison: test name → outcomes.
#[derive(Clone, Debug, PartialEq)]
pub struct ComparisonResult {
    pub tests: IndexMap<String, Vec<TestResultNamed>>,
    /// Overall result.
    pub result: TestResult,
}

impl Default for ComparisonResult {
    fn default() -> Self {
        ComparisonResult { tests: IndexMap::new(), result: TestResult::NotTested }
    }
}

impl ComparisonResult {
    pub fn new() -> Self {
        Self::default()
    }
    /// Record one outcome under a test name.
    pub fn push(&mut self, test: &str, r: TestResultNamed) {
        let v = self.tests.entry(test.to_string()).or_default();
        v.push(r);
        for x in v.iter() {
            self.result = self.result | x.result;
        }
    }
    /// Merge another result into this one.
    pub fn extend(&mut self, other: ComparisonResult) {
        self.result = self.result | other.result;
        for (k, v) in other.tests {
            self.tests.entry(k).or_default().extend(v);
        }
    }
    fn passed(&mut self) {
        self.result = self.result | TestResult::Passed;
    }
    /// Number of distinct test names with recorded outcomes.
    pub fn len(&self) -> usize {
        self.tests.len()
    }
    pub fn is_empty(&self) -> bool {
        self.tests.is_empty()
    }
    pub fn test_names(&self) -> Vec<&str> {
        self.tests.keys().map(|s| s.as_str()).collect()
    }
    pub fn get(&self, test: &str) -> &[TestResultNamed] {
        self.tests.get(test).map(|v| v.as_slice()).unwrap_or(&[])
    }
    /// Number of failed outcomes.
    pub fn n_failed(&self) -> usize {
        self.tests.values().flatten().filter(|r| r.result == TestResult::Failed).count()
    }
    /// Text report of the outcomes whose result is in `which`.
    pub fn report(&self, which: &[TestResult]) -> String {
        let mut s = format!("Overall result> {}\n", self.result);
        for (k, v) in &self.tests {
            s += &format!("Test> {k}\n");
            for r in v.iter().filter(|r| which.contains(&r.result)) {
                s += &format!("{r}\n");
            }
            s += "\n";
        }
        s
    }
}

impl fmt::Display for ComparisonResult {
    /// Failed and not-tested outcomes (pyg4ometry `print()`).
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.report(&[TestResult::Failed, TestResult::NotTested]))
    }
}

/// Remove Geant4-style pointer suffixes `0x` + 7 word characters
/// (the regex `(0x\w{7})` of pyg4ometry).
pub fn strip_pointer(s: &str) -> String {
    let b = s.as_bytes();
    let mut out = String::new();
    let mut i = 0;
    while i < b.len() {
        if b[i] == b'0'
            && i + 9 <= b.len()
            && b[i + 1] == b'x'
            && b[i + 2..i + 9].iter().all(|c| c.is_ascii_alphanumeric() || *c == b'_')
        {
            i += 9;
            continue;
        }
        let c = s[i..].chars().next().unwrap();
        out.push(c);
        i += c.len_utf8();
    }
    out
}

fn join(parts: &[&str]) -> String {
    parts.iter().filter(|s| !s.is_empty()).cloned().collect::<Vec<_>>().join(": ")
}

/// Compare the world volumes of two GDML files.
pub fn gdml_files(
    reference: impl AsRef<Path>,
    other: impl AsRef<Path>,
    tests: &Tests,
    include_all_test_results: bool,
) -> Result<ComparisonResult> {
    let r = crate::gdml::read_file(reference)?;
    let o = crate::gdml::read_file(other)?;
    geometry(&r, r.world_volume()?, &o, o.world_volume()?, tests, include_all_test_results)
}

/// Compare two logical volumes and everything below them.
pub fn geometry(
    reference: &Registry,
    reference_lv: &str,
    other: &Registry,
    other_lv: &str,
    tests: &Tests,
    include_all_test_results: bool,
) -> Result<ComparisonResult> {
    Comparator::new(reference, other, tests)
        .include_all_test_results(include_all_test_results)
        .logical_volumes(reference_lv, other_lv, true)
}

/// Comparison of objects of a reference registry with those of another
/// registry. Keeps track of the pairs already compared, so shared volumes
/// and materials are compared once.
pub struct Comparator<'a> {
    r: &'a Registry,
    o: &'a Registry,
    tests: &'a Tests,
    include_all: bool,
    done: HashSet<(String, String)>,
    rm: Mesher<'a>,
    om: Mesher<'a>,
}

impl<'a> Comparator<'a> {
    pub fn new(reference: &'a Registry, other: &'a Registry, tests: &'a Tests) -> Self {
        Comparator {
            r: reference,
            o: other,
            tests,
            include_all: false,
            done: HashSet::new(),
            rm: Mesher::with_options(reference, tests.mesh),
            om: Mesher::with_options(other, tests.mesh),
        }
    }

    /// Record passed (and not tested) outcomes too.
    pub fn include_all_test_results(mut self, on: bool) -> Self {
        self.include_all = on;
        self
    }

    /// Forget which pairs were already compared.
    pub fn reset(&mut self) {
        self.done.clear();
    }

    fn is_done(&self, prefix: &str, a: &str, b: &str) -> bool {
        self.done.contains(&(format!("{prefix}{a}"), format!("{prefix}{b}")))
    }
    fn mark(&mut self, prefix: &str, a: &str, b: &str) {
        self.done.insert((format!("{prefix}{a}"), format!("{prefix}{b}")));
    }

    fn names(&self, test: &str, a: &str, b: &str, parent: &str) -> ComparisonResult {
        let mut res = ComparisonResult::new();
        if a != b {
            res.push(test, TestResultNamed::new(join(&[parent, a]), TestResult::Failed, format!("'{a}' != '{b}'")));
        } else if self.include_all {
            res.push(test, TestResultNamed::new(join(&[parent, a]), TestResult::Passed, ""));
        }
        res.passed();
        res
    }

    fn names_ignore_pointer(&self, test: &str, a: &str, b: &str, parent: &str) -> ComparisonResult {
        let (a, b) = (strip_pointer(a), strip_pointer(b));
        self.names(&format!("{test}IgnorePointer"), &a, &b, parent)
    }

    fn name_tests(&self, res: &mut ComparisonResult, test: &str, a: &str, b: &str, parent: &str) {
        if self.tests.names {
            res.extend(self.names(test, a, b, parent));
        }
        if self.tests.names_ignore_pointer {
            res.extend(self.names_ignore_pointer(test, a, b, parent));
        }
    }

    fn fail_or_pass(&self, res: &mut ComparisonResult, test: &str, name: &str, failed: bool, details: impl FnOnce() -> String) {
        if failed {
            res.push(test, TestResultNamed::new(name, TestResult::Failed, details()));
        } else if self.include_all {
            res.push(test, TestResultNamed::new(name, TestResult::Passed, ""));
        }
    }

    // ------------------------------------------------------------ volumes

    /// Compare two logical volumes (pyg4ometry `compare.logicalVolumes`).
    pub fn logical_volumes(&mut self, reference_lv: &str, other_lv: &str, recursive: bool) -> Result<ComparisonResult> {
        let (r, o) = (self.r, self.o);
        let rlv = r.logical_volume(reference_lv)?;
        let olv = o.logical_volume(other_lv)?;
        let mut res = ComparisonResult::new();
        let test_name = format!("(lv): {}", rlv.name);

        self.name_tests(&mut res, "logicalVolumeName", &rlv.name, &olv.name, &test_name);
        res.extend(self.solids(&rlv.solid, &olv.solid, &test_name)?);
        if self.tests.materials && !self.is_done("mat_test_", &rlv.material, &olv.material) {
            res.extend(self.materials(&rlv.material, &olv.material, &test_name)?);
            self.mark("mat_test_", &rlv.material, &olv.material);
        }
        if self.tests.n_daughters {
            let (nr, no) = (rlv.daughters.len(), olv.daughters.len());
            self.fail_or_pass(&mut res, "nDaughters", &test_name, nr != no, || {
                format!("# daughters: ('{}') : {nr}, ('{}') : {no}", rlv.name, olv.name)
            });
        }
        let rmesh = self.rm.solid(&rlv.solid).ok();
        let omesh = self.om.solid(&olv.solid).ok();
        res.extend(self.meshes(&test_name, rmesh.as_ref(), omesh.as_ref()));

        if !recursive {
            self.mark("lv_test_", &rlv.name, &olv.name);
            return Ok(res);
        }

        let key = |d: &PhysicalVolume| {
            if self.tests.names_ignore_pointer {
                strip_pointer(&d.name)
            } else {
                d.name.clone()
            }
        };
        let rmap: IndexMap<String, &PhysicalVolume> = rlv.daughters.iter().map(|d| (key(d), d)).collect();
        let omap: IndexMap<String, &PhysicalVolume> = olv.daughters.iter().map(|d| (key(d), d)).collect();
        let rset: IndexSet<String> = rmap.keys().cloned().collect();
        let oset: IndexSet<String> = omap.keys().cloned().collect();

        let pairs: Vec<(&PhysicalVolume, &PhysicalVolume)> = if self.tests.test_daughters_by_name {
            rset.iter().filter(|n| oset.contains(*n)).map(|n| (rmap[n], omap[n])).collect()
        } else {
            rlv.daughters.iter().zip(&olv.daughters).collect()
        };
        for (rd, od) in pairs {
            if self.is_done("daughter_test_", &rd.name, &od.name) {
                continue;
            }
            self.pv_like_daughters(&mut res, &rlv.name, rd, &olv.name, od, &test_name, recursive)?;
        }
        if self.tests.names || self.tests.names_ignore_pointer {
            self.daughter_name_sets(&mut res, &rset, &oset, &test_name);
        }
        self.mark("lv_test_", &rlv.name, &olv.name);
        Ok(res)
    }

    /// Compare two placements (pyg4ometry `compare.physicalVolumes`).
    /// `reference_mother` / `other_mother` are the names of the volumes
    /// containing them (used for replica mothers).
    pub fn physical_volumes(
        &mut self,
        reference_pv: &PhysicalVolume,
        other_pv: &PhysicalVolume,
        recursive: bool,
        lv_name: &str,
    ) -> Result<ComparisonResult> {
        let (r, o) = (self.r, self.o);
        let mut res = ComparisonResult::new();
        let (rpv, opv) = (reference_pv, other_pv);
        let test_name = join(&[lv_name, "(pv)", &rpv.name]);
        self.name_tests(&mut res, "placementName", &rpv.name, &opv.name, &test_name);

        let none = Placement::default();
        let rp = rpv.placement().unwrap_or(&none);
        let op = opv.placement().unwrap_or(&none);
        if self.tests.placement {
            res.extend(self.vector("rotation", rp.rotation.as_ref(), op.rotation.as_ref(), &test_name)?);
            res.extend(self.vector("position", rp.position.as_ref(), op.position.as_ref(), &test_name)?);
        }
        if self.tests.scale {
            match (&rp.scale, &op.scale) {
                (Some(_), Some(_)) => {
                    res.extend(self.vector("scale", rp.scale.as_ref(), op.scale.as_ref(), &test_name)?);
                }
                (None, None) => {
                    if self.include_all {
                        res.push("pvScale", TestResultNamed::new(&test_name, TestResult::NotTested, ""));
                    }
                }
                _ => {
                    let rs = match &rp.scale {
                        Some(s) => r.eval_vecref(s)?,
                        None => Vec3::new(1.0, 1.0, 1.0),
                    };
                    let os = match &op.scale {
                        Some(s) => o.eval_vecref(s)?,
                        None => Vec3::new(1.0, 1.0, 1.0),
                    };
                    self.fail_or_pass(&mut res, "pvScale", &test_name, rs != os, || {
                        format!("pv scale inconsistent: (reference): {rs:?}, (other): {os:?}")
                    });
                }
            }
        }
        if self.tests.copy_number {
            let (a, b) = (rpv.copy_number(), opv.copy_number());
            self.fail_or_pass(&mut res, "copyNumber", &test_name, a != b, || {
                format!("copy number: (reference): {a}, (other): {b}")
            });
        }
        if r.logical_volumes.contains_key(&rpv.volume) {
            if !self.is_done("lv_test_", &rpv.volume, &opv.volume) {
                if o.logical_volumes.contains_key(&opv.volume) {
                    res.extend(self.logical_volumes(&rpv.volume, &opv.volume, recursive)?);
                } else {
                    res.push(
                        "daughterType",
                        TestResultNamed::new(&test_name, TestResult::Failed, "placed volume types differ: (ref): logical, (other): assembly"),
                    );
                }
            }
        } else if !self.is_done("av_test_", &rpv.volume, &opv.volume) {
            if o.assemblies.contains_key(&opv.volume) {
                res.extend(self.assembly_volumes(&rpv.volume, &opv.volume, recursive)?);
            } else {
                res.push(
                    "daughterType",
                    TestResultNamed::new(&test_name, TestResult::Failed, "placed volume types differ: (ref): assembly, (other): logical"),
                );
            }
        }
        self.mark("pv_test_", &rpv.name, &opv.name);
        Ok(res)
    }

    /// Compare two assemblies (pyg4ometry `compare.assemblyVolumes`).
    pub fn assembly_volumes(&mut self, reference_av: &str, other_av: &str, recursive: bool) -> Result<ComparisonResult> {
        let (r, o) = (self.r, self.o);
        let rav = r.assembly(reference_av)?;
        let oav = o.assembly(other_av)?;
        let mut res = ComparisonResult::new();
        let test_name = format!("(av): {}", rav.name);
        self.name_tests(&mut res, "assemblyName", &rav.name, &oav.name, &rav.name);

        if self.tests.n_daughters {
            let (nr, no) = (rav.daughters.len(), oav.daughters.len());
            self.fail_or_pass(&mut res, "nDaughters", &test_name, nr != no, || {
                format!("# daughters: ('{}') : {nr}, ('{}') : {no}", rav.name, oav.name)
            });
        }
        let rmap: IndexMap<&str, &PhysicalVolume> = rav.daughters.iter().map(|d| (d.name.as_str(), d)).collect();
        let omap: IndexMap<&str, &PhysicalVolume> = oav.daughters.iter().map(|d| (d.name.as_str(), d)).collect();
        let rset: IndexSet<String> = rmap.keys().map(|s| s.to_string()).collect();
        let oset: IndexSet<String> = omap.keys().map(|s| s.to_string()).collect();
        // as for logical volumes (pyg4ometry tests the names of assembly
        // daughters even when name tests are off)
        if self.tests.names || self.tests.names_ignore_pointer {
            self.daughter_name_sets(&mut res, &rset, &oset, &test_name);
        }

        let pairs: Vec<(&PhysicalVolume, &PhysicalVolume)> = if self.tests.test_daughters_by_name {
            rmap.iter().filter_map(|(n, d)| omap.get(n).map(|od| (*d, *od))).collect()
        } else {
            rav.daughters.iter().zip(&oav.daughters).collect()
        };
        for (rd, od) in pairs {
            if self.is_done("daughter_test_", &rd.name, &od.name) {
                continue;
            }
            self.pv_like_daughters(&mut res, &rav.name, rd, &oav.name, od, &test_name, recursive)?;
            // the daughter may itself be an assembly giving several meshes
            let rms = daughter_meshes(r, &self.rm, rd)?;
            let oms = daughter_meshes(o, &self.om, od)?;
            for ((name, rm), (_, om)) in rms.iter().zip(&oms) {
                res.extend(self.meshes(name, Some(rm), Some(om)));
            }
        }
        self.mark("av_test_", &rav.name, &oav.name);
        Ok(res)
    }

    #[allow(clippy::too_many_arguments)]
    fn pv_like_daughters(
        &mut self,
        res: &mut ComparisonResult,
        r_parent: &str,
        rd: &PhysicalVolume,
        o_parent: &str,
        od: &PhysicalVolume,
        test_name: &str,
        recursive: bool,
    ) -> Result<()> {
        let rt = pv_type(self.r, rd);
        let ot = pv_type(self.o, od);
        self.fail_or_pass(res, "daughterType", test_name, rt != ot, || {
            format!("daughter types in '{r_parent}': (ref): {rt}, (other): {ot}")
        });
        if rt == ot {
            match rt {
                "placement" => res.extend(self.physical_volumes(rd, od, recursive, test_name)?),
                "assembly" => {
                    res.extend(self.physical_volumes(rd, od, recursive, test_name)?);
                }
                "replica" => res.extend(self.replica_volumes(r_parent, rd, o_parent, od, recursive)?),
                // as pyg4ometry: divisions and parameterised volumes are
                // only compared for type
                _ => {}
            }
        }
        self.mark("daughter_test_", &rd.name, &od.name);
        Ok(())
    }

    fn daughter_name_sets(&self, res: &mut ComparisonResult, rset: &IndexSet<String>, oset: &IndexSet<String>, test_name: &str) {
        let extra: Vec<&str> = oset.iter().filter(|n| !rset.contains(*n)).map(|s| s.as_str()).collect();
        let missing: Vec<&str> = rset.iter().filter(|n| !oset.contains(*n)).map(|s| s.as_str()).collect();
        for (test, list, word) in [("extraDaughter", &extra, "extra daughter"), ("missingDaughter", &missing, "missing daughter")] {
            self.fail_or_pass(res, test, test_name, !list.is_empty(), || {
                format!("{word}{} [{}]", if list.len() > 1 { "s" } else { "" }, list.join(", "))
            });
        }
    }

    /// Compare two replica placements (pyg4ometry `compare.replicaVolumes`).
    pub fn replica_volumes(
        &mut self,
        reference_mother: &str,
        reference_rv: &PhysicalVolume,
        other_mother: &str,
        other_rv: &PhysicalVolume,
        recursive: bool,
    ) -> Result<ComparisonResult> {
        let (r, o) = (self.r, self.o);
        let (rrv, orv) = (reference_rv, other_rv);
        let mut res = ComparisonResult::new();
        let test_name = format!("(rv): {}", rrv.name);
        self.name_tests(&mut res, "replicaVolumeName", &rrv.name, &orv.name, &test_name);
        let (PvKind::Replica { number: rn, axis: ra, width: rw, offset: ro, unit: ru }, PvKind::Replica { number: on, axis: oa, width: ow, offset: oo, unit: ou }) =
            (&rrv.kind, &orv.kind)
        else {
            res.push("replicaType", TestResultNamed::new(&test_name, TestResult::Failed, "not both replicas"));
            return Ok(res);
        };
        if self.include_all {
            res.push("replicaType", TestResultNamed::new(&test_name, TestResult::Passed, ""));
        }
        res.extend(self.logical_volumes(&rrv.volume, &orv.volume, recursive)?);
        if r.logical_volumes.contains_key(reference_mother) && o.logical_volumes.contains_key(other_mother) {
            res.extend(self.logical_volumes(reference_mother, other_mother, false)?);
        }
        let nm = &rrv.name;
        self.fail_or_pass(&mut res, "replicaAxis", &test_name, ra != oa, || {
            format!("replica axis in '{nm}': (ref): {}, (other): {}", ra.division_name(), oa.division_name())
        });
        let ev = |reg: &Registry, e| reg.eval(e).unwrap_or(f64::NAN);
        let (a, b) = (ev(r, rn), ev(o, on));
        self.fail_or_pass(&mut res, "replicaNReplicas", &test_name, a != b, || {
            format!("replica N replicas in '{nm}': (ref): {a}, (other): {b}")
        });
        let (a, b) = (ev(r, rw), ev(o, ow));
        self.fail_or_pass(&mut res, "replicaWidth", &test_name, a != b, || {
            format!("replica width in '{nm}': (ref): {a}, (other): {b}")
        });
        let (a, b) = (ev(r, ro), ev(o, oo));
        self.fail_or_pass(&mut res, "replicaOffset", &test_name, a != b, || {
            format!("replica offset in '{nm}': (ref): {a}, (other): {b}")
        });
        self.fail_or_pass(&mut res, "replicaUnit", &test_name, ru != ou, || {
            format!("replica unit in '{nm}': (ref): {ru}, (other): {ou}")
        });
        res.passed();
        self.mark("rv_test_", &rrv.name, &orv.name);
        Ok(res)
    }

    // ------------------------------------------------------------ materials

    /// Compare two materials (pyg4ometry `compare.materials`).
    pub fn materials(&mut self, reference: &str, other: &str, lv_name: &str) -> Result<ComparisonResult> {
        let (r, o) = (self.r, self.o);
        let rm = r.material(reference)?;
        let om = o.material(other)?;
        let mut res = ComparisonResult::new();
        let test_name = join(&[lv_name, "(material)", &rm.name]);
        self.name_tests(&mut res, "materialName", &rm.name, &om.name, &test_name);

        let class = |k: &MaterialKind| match k {
            MaterialKind::Nist => "MaterialPredefined",
            MaterialKind::SingleElement { .. } => "MaterialSingleElement",
            MaterialKind::Mixture(_) => "MaterialCompound",
        };
        if self.tests.material_class_type {
            let (a, b) = (class(&rm.kind), class(&om.kind));
            self.fail_or_pass(&mut res, "materialType", &test_name, a != b, || {
                format!("material type: (reference): {a}, (other): {b}")
            });
        }
        if rm.is_nist() || om.is_nist() {
            res.extend(self.names("materialNameNIST", &rm.name, &om.name, lv_name));
            if self.include_all {
                for t in ["materialDensity", "materialNComponents", "materialComponentType", "materialComponentMassFraction"] {
                    res.push(t, TestResultNamed::new(&test_name, TestResult::NotTested, ""));
                }
            }
            res.passed();
            return Ok(res);
        }

        let rd = r.material_density(&rm.name)?;
        let od = o.material_density(&om.name)?;
        if od != rd {
            let failed = ((od - rd) / rd).abs() > self.tests.tolerance_material_density_fraction;
            self.fail_or_pass(&mut res, "materialDensity", &test_name, failed, || {
                format!("density: (reference): {rd}, (other): {od}")
            });
        }

        match (&rm.kind, &om.kind) {
            (MaterialKind::Mixture(rc), MaterialKind::Mixture(oc)) => {
                self.fail_or_pass(&mut res, "materialNComponents", &test_name, rc.len() != oc.len(), || {
                    format!("# components: (reference): {}, (other): {}", rc.len(), oc.len())
                });
                if rc.len() == oc.len() {
                    let mut rc: Vec<_> = rc.iter().collect();
                    let mut oc: Vec<_> = oc.iter().collect();
                    rc.sort_by(|a, b| a.reference.cmp(&b.reference));
                    oc.sort_by(|a, b| a.reference.cmp(&b.reference));
                    for (i, (a, b)) in rc.iter().zip(&oc).enumerate() {
                        if a.kind != b.kind {
                            if self.tests.material_composition_type {
                                res.push(
                                    "materialComponentType",
                                    TestResultNamed::new(
                                        &test_name,
                                        TestResult::Failed,
                                        format!("material component type: (reference): {:?}, (other): {:?}", a.kind, b.kind),
                                    ),
                                );
                            }
                            break;
                        } else if self.include_all {
                            res.push("materialComponentType", TestResultNamed::new(&test_name, TestResult::Passed, ""));
                        }
                        let (fa, fb) = (r.eval(&a.amount)?, o.eval(&b.amount)?);
                        if a.kind == ComponentKind::NAtoms {
                            self.fail_or_pass(&mut res, "materialComponentNAtoms", &test_name, fa != fb, || {
                                format!("natoms: component (i): {i}, named: {}: (reference): {fa}, (other): {fb}", a.reference)
                            });
                        } else if fa != fb {
                            let failed = ((fb - fa) / fa).abs() > self.tests.tolerance_material_mass_fraction;
                            self.fail_or_pass(&mut res, "materialComponentMassFraction", &test_name, failed, || {
                                format!("mass fraction: component (i): {i}, named: {}: (reference): {fa}, (other): {fb}", a.reference)
                            });
                        } else if self.include_all {
                            res.push("materialComponentMassFraction", TestResultNamed::new(&test_name, TestResult::Passed, ""));
                        }
                        if r.materials.contains_key(&a.reference) && o.materials.contains_key(&b.reference) {
                            res.extend(self.materials(&a.reference, &b.reference, lv_name)?);
                        } else if r.elements.contains_key(&a.reference) && o.elements.contains_key(&b.reference) {
                            res.extend(self.elements(&a.reference, &b.reference, lv_name)?);
                        }
                    }
                }
            }
            (MaterialKind::SingleElement { z: rz, a: ra }, MaterialKind::SingleElement { z: oz, a: oa }) => {
                let (z1, z2) = (r.eval(rz)?, o.eval(oz)?);
                self.fail_or_pass(&mut res, "materialZ", &test_name, z1 != z2, || format!("Z: (reference): {z1}, (other): {z2}"));
                let a1 = r.eval(&ra.value)? * units::unit_value(&ra.unit)?;
                let a2 = o.eval(&oa.value)? * units::unit_value(&oa.unit)?;
                let failed = a1 != a2 && ((a2 - a1) / a1).abs() > self.tests.tolerance_material_mass_fraction;
                self.fail_or_pass(&mut res, "materialA", &test_name, failed, || format!("A: (reference): {a1}, (other): {a2}"));
            }
            _ => {
                // different classes: already reported by materialType;
                // compare the number of components only
                let n = |k: &MaterialKind| match k {
                    MaterialKind::Mixture(c) => c.len(),
                    _ => 1,
                };
                let (a, b) = (n(&rm.kind), n(&om.kind));
                self.fail_or_pass(&mut res, "materialNComponents", &test_name, a != b, || {
                    format!("# components: (reference): {a}, (other): {b}")
                });
            }
        }
        res.passed();
        Ok(res)
    }

    fn elements(&self, reference: &str, other: &str, lv_name: &str) -> Result<ComparisonResult> {
        let (r, o) = (self.r, self.o);
        let re = r.elements.get(reference).ok_or_else(|| Error::undefined("element", reference))?;
        let oe = o.elements.get(other).ok_or_else(|| Error::undefined("element", other))?;
        let mut res = ComparisonResult::new();
        let test_name = join(&[lv_name, &re.name]);
        self.name_tests(&mut res, "elementName", &re.name, &oe.name, lv_name);
        match (&re.kind, &oe.kind) {
            (ElementKind::Simple { z: rz, a: ra }, ElementKind::Simple { z: oz, a: oa }) => {
                if self.include_all {
                    res.push("elementType", TestResultNamed::new(&test_name, TestResult::Passed, ""));
                }
                let a1 = r.eval(&ra.value)? * units::unit_value(&ra.unit)?;
                let a2 = o.eval(&oa.value)? * units::unit_value(&oa.unit)?;
                self.fail_or_pass(&mut res, "elementA", &test_name, (a1 - a2).abs() > 1e-9 * a1.abs(), || {
                    format!("element A: (reference): {a1}, (other): {a2}")
                });
                let (z1, z2) = (r.eval(rz)?, o.eval(oz)?);
                self.fail_or_pass(&mut res, "elementZ", &test_name, z1 != z2, || format!("element Z: (reference): {z1}, (other): {z2}"));
            }
            (ElementKind::Isotopes(a), ElementKind::Isotopes(b)) => {
                if self.include_all {
                    res.push("elementType", TestResultNamed::new(&test_name, TestResult::Passed, ""));
                }
                self.fail_or_pass(&mut res, "elementNComp", &test_name, a.len() != b.len(), || {
                    format!("element n_comp: (reference): {}, (other): {}", a.len(), b.len())
                });
            }
            (a, b) => {
                let t = |k: &ElementKind| if matches!(k, ElementKind::Simple { .. }) { "simple" } else { "composite" };
                res.push(
                    "elementType",
                    TestResultNamed::new(&test_name, TestResult::Failed, format!("element type: (reference): {}, (other): {}", t(a), t(b))),
                );
            }
        }
        res.passed();
        Ok(res)
    }

    // ------------------------------------------------------------ solids

    /// Compare two solids (pyg4ometry `compare.solids`).
    pub fn solids(&self, reference: &str, other: &str, lv_name: &str) -> Result<ComparisonResult> {
        let (r, o) = (self.r, self.o);
        let rs = r.solid(reference)?;
        let os = o.solid(other)?;
        let mut res = ComparisonResult::new();
        let test_name = join(&[lv_name, &rs.name]);
        self.name_tests(&mut res, "solidName", &rs.name, &os.name, lv_name);

        if self.tests.solid_exact {
            let (rt, ot) = (rs.type_name(), os.type_name());
            self.fail_or_pass(&mut res, "solidExactType", &test_name, rt != ot, || {
                format!("solid type: (reference): {rt}, (other): {ot}")
            });
            if rt == ot {
                let rp = solid_parameters(r, rs)?;
                let op = solid_parameters(o, os)?;
                for ((name, a), (_, b)) in rp.iter().zip(&op) {
                    let problem = !a.close(b, self.tests.tolerance_solid_parameter_fraction);
                    self.fail_or_pass(&mut res, "solidExactParameter", &test_name, problem, || {
                        format!("solid parameter '{name}': (reference): {a}, (other): {b}")
                    });
                }
            }
        } else if self.include_all {
            res.push("solidExactType", TestResultNamed::new(&test_name, TestResult::NotTested, ""));
        }
        res.passed();
        Ok(res)
    }

    // ------------------------------------------------------------ helpers

    fn vector(&self, kind: &str, a: Option<&VecRef>, b: Option<&VecRef>, parent: &str) -> Result<ComparisonResult> {
        let mut res = ComparisonResult::new();
        let tol = match kind {
            "rotation" => self.tests.tolerance_rotation_fraction,
            "position" => self.tests.tolerance_translation_fraction,
            _ => self.tests.tolerance_scale_fraction,
        };
        let default = if kind == "scale" { Vec3::new(1.0, 1.0, 1.0) } else { Vec3::new(0.0, 0.0, 0.0) };
        let va = a.map(|v| self.r.eval_vecref(v)).transpose()?.unwrap_or(default);
        let vb = b.map(|v| self.o.eval_vecref(v)).transpose()?.unwrap_or(default);
        let name = a.and_then(vecref_name).unwrap_or_default();
        let test_name = join(&[parent, &name]);
        for (i, axis) in ["x", "y", "z"].iter().enumerate() {
            let (rc, oc) = (va.to_array()[i], vb.to_array()[i]);
            let d = (oc - rc).abs();
            let rel = |d: f64| (rc != 0.0 && d / rc.abs() > tol) || (oc != 0.0 && d / oc.abs() > tol) || (rc == 0.0 && oc == 0.0 && d > 0.0);
            let failed = if kind == "rotation" {
                let d2 = (d - 2.0 * std::f64::consts::PI).abs();
                d != 0.0 && d2 > 1e-12 && rel(d) && rel(d2)
            } else {
                d != 0.0 && rel(d)
            };
            self.fail_or_pass(&mut res, kind, &test_name, failed, || format!("{axis}: (reference): {rc}, (other): {oc}"));
        }
        Ok(res)
    }

    fn meshes(&self, name: &str, rm: Option<&Csg>, om: Option<&Csg>) -> ComparisonResult {
        let mut res = ComparisonResult::new();
        let t = self.tests;
        let (Some(rm), Some(om)) = (rm, om) else {
            for (on, test) in [(t.shape_extent, "shapeExtent"), (t.shape_volume, "shapeVolume"), (t.shape_area, "shapeArea")] {
                if on {
                    res.push(test, TestResultNamed::new(name, TestResult::NotTested, format!("one or both meshes unavailable for: {name}")));
                }
            }
            return res;
        };
        if t.shape_extent {
            if let (Some((rlo, rhi)), Some((olo, ohi))) = (rm.bounding_box(), om.bounding_box()) {
                for (i, axis) in ["x", "y", "z"].iter().enumerate() {
                    for (test, which, r, o) in [
                        ("shapeExtentBoundingBoxMin", "lower", rlo.to_array()[i], olo.to_array()[i]),
                        ("shapeExtentBoundingBoxMax", "upper", rhi.to_array()[i], ohi.to_array()[i]),
                    ] {
                        let d = o - r;
                        let tv = if r != 0.0 { (d / r).abs() } else { d.abs() };
                        if d != 0.0 && tv > t.tolerance_solid_extent_fraction {
                            res.push(
                                test,
                                TestResultNamed::new(
                                    name,
                                    TestResult::Failed,
                                    format!("axis-aligned bounding box {which} edge: dimension: {axis}, (reference): {r}, (other): {o}"),
                                ),
                            );
                        }
                    }
                }
                res.passed();
            }
        }
        for (on, test, what, tol, a, b) in [
            (t.shape_volume, "shapeVolume", "volume", t.tolerance_volume_fraction, rm.volume(), om.volume()),
            (t.shape_area, "shapeArea", "surface area", t.tolerance_area_fraction, rm.area(), om.area()),
        ] {
            if !on {
                continue;
            }
            let frac = if a != 0.0 { (b - a).abs() / a.abs() } else { (b - a).abs() };
            if frac > tol {
                res.push(
                    test,
                    TestResultNamed::new(
                        name,
                        TestResult::Failed,
                        format!("{what} difference greater than fractional tolerance, (reference): {a}, (other): {b}, fractional difference is: {frac}"),
                    ),
                );
            } else if self.include_all {
                res.push(test, TestResultNamed::new(name, TestResult::Passed, ""));
            }
            res.passed();
        }
        res
    }
}

fn vecref_name(v: &VecRef) -> Option<String> {
    match v {
        VecRef::Ref(n) => Some(n.clone()),
        VecRef::Inline { name, .. } => name.clone(),
    }
}

/// pyg4ometry daughter type name.
fn pv_type(reg: &Registry, pv: &PhysicalVolume) -> &'static str {
    match pv.kind {
        PvKind::Placement { .. } if reg.assemblies.contains_key(&pv.volume) => "assembly",
        PvKind::Placement { .. } => "placement",
        PvKind::Replica { .. } => "replica",
        PvKind::Division { .. } => "division",
        PvKind::Parameterised { .. } => "parameterised",
    }
}

/// Meshes of a daughter in its mother's frame: one for a logical volume,
/// one per leaf volume for an assembly.
fn daughter_meshes(reg: &Registry, m: &Mesher, pv: &PhysicalVolume) -> Result<Vec<(String, Csg)>> {
    fn rec(reg: &Registry, m: &Mesher, pv: &PhysicalVolume, t: &Affine, prefix: &str, out: &mut Vec<(String, Csg)>, depth: usize) -> Result<()> {
        let Some(p) = pv.placement() else { return Ok(()) };
        if depth > 64 {
            return Err(Error::Invalid("assembly nesting too deep".into()));
        }
        let t = t.compose(&reg.placement_transform(p)?);
        let name = join(&[prefix, &pv.name]);
        if let Some(lv) = reg.logical_volumes.get(&pv.volume) {
            if let Ok(c) = m.solid(&lv.solid) {
                out.push((name, c.transformed(&t)));
            }
        } else if let Some(av) = reg.assemblies.get(&pv.volume) {
            for d in &av.daughters {
                rec(reg, m, d, &t, &name, out, depth + 1)?;
            }
        }
        Ok(())
    }
    let mut out = Vec::new();
    rec(reg, m, pv, &Affine::IDENTITY, "", &mut out, 0)?;
    Ok(out)
}

// ------------------------------------------------------------ numeric equivalence

/// Numeric equivalence of two complete registries, with absolute tolerance
/// `tol` on every evaluated number (lengths in mm, angles in rad). This is
/// the structural counterpart of pyg4ometry's
/// `compareGdmlNumericallyWithAssert` (`numdiff -a tol` on GDML files): it
/// reports differences in the names and values of defines, isotopes,
/// elements, materials, solids, volumes, placements, surfaces and the world
/// volume. Expressions are compared by value, so `2*bx` and `20` are equal
/// if `bx` is 10. An empty list means equivalent.
pub fn registries_numerically<'r>(reference: &'r Registry, other: &'r Registry, tol: f64) -> Vec<String> {
    let mut d = Vec::new();
    let (r, o) = (reference, other);
    let close = |a: f64, b: f64| (a - b).abs() <= tol || (a.is_nan() && b.is_nan());
    let keys = |a: Vec<&String>, b: Vec<&String>, what: &str, d: &mut Vec<String>| {
        for k in &a {
            if !b.contains(k) {
                d.push(format!("{what} `{k}` missing in other"));
            }
        }
        for k in &b {
            if !a.contains(k) {
                d.push(format!("{what} `{k}` extra in other"));
            }
        }
    };
    let num = |reg: &Registry, e: &crate::expr::Expr| reg.eval(e).unwrap_or(f64::NAN);
    let unit = |u: &str| units::unit_value(u).unwrap_or(f64::NAN);

    // defines
    keys(r.defines.keys().collect(), o.defines.keys().collect(), "define", &mut d);
    for (k, a) in &r.defines {
        let Some(b) = o.defines.get(k) else { continue };
        if a.type_name() != b.type_name() {
            d.push(format!("define `{k}`: type {} vs {}", a.type_name(), b.type_name()));
            continue;
        }
        let vals = |reg: &Registry, x: &crate::define::Define| -> Vec<f64> {
            use crate::define::Define as D;
            match x {
                D::Position(v) | D::Rotation(v) | D::Scale(v) => {
                    reg.eval_vector(v).map(|v| v.to_array().to_vec()).unwrap_or_else(|_| vec![f64::NAN; 3])
                }
                D::Quantity { value, unit: u, .. } => vec![num(reg, value) * unit(u)],
                D::Matrix { values, coldim } => std::iter::once(*coldim as f64).chain(values.iter().map(|e| num(reg, e))).collect(),
                D::Constant(e) | D::Variable(e) | D::Expression(e) => vec![num(reg, e)],
            }
        };
        let (va, vb) = (vals(r, a), vals(o, b));
        if va.len() != vb.len() || va.iter().zip(&vb).any(|(x, y)| !close(*x, *y)) {
            d.push(format!("define `{k}`: {va:?} vs {vb:?}"));
        }
    }

    // isotopes and elements
    keys(r.isotopes.keys().collect(), o.isotopes.keys().collect(), "isotope", &mut d);
    for (k, a) in &r.isotopes {
        let Some(b) = o.isotopes.get(k) else { continue };
        let va = [num(r, &a.z), num(r, &a.n), num(r, &a.a.value) * unit(&a.a.unit)];
        let vb = [num(o, &b.z), num(o, &b.n), num(o, &b.a.value) * unit(&b.a.unit)];
        if va.iter().zip(&vb).any(|(x, y)| !close(*x, *y)) {
            d.push(format!("isotope `{k}`: {va:?} vs {vb:?}"));
        }
    }
    keys(r.elements.keys().collect(), o.elements.keys().collect(), "element", &mut d);
    for (k, a) in &r.elements {
        let Some(b) = o.elements.get(k) else { continue };
        match (&a.kind, &b.kind) {
            (ElementKind::Simple { z: za, a: aa }, ElementKind::Simple { z: zb, a: ab }) => {
                let va = [num(r, za), num(r, &aa.value) * unit(&aa.unit)];
                let vb = [num(o, zb), num(o, &ab.value) * unit(&ab.unit)];
                if va.iter().zip(&vb).any(|(x, y)| !close(*x, *y)) || a.formula != b.formula {
                    d.push(format!("element `{k}`: {va:?} vs {vb:?}"));
                }
            }
            (ElementKind::Isotopes(ia), ElementKind::Isotopes(ib)) => {
                if ia.len() != ib.len() || ia.iter().zip(ib).any(|(x, y)| x.0 != y.0 || !close(num(r, &x.1), num(o, &y.1))) {
                    d.push(format!("element `{k}`: isotope fractions differ"));
                }
            }
            _ => d.push(format!("element `{k}`: different kinds")),
        }
    }

    // materials
    // predefined NIST materials carry no data and are not written to
    // GDML: one only present on one side is not a difference
    let defined = |reg: &'r Registry| reg.materials.iter().filter(|(_, m)| !m.is_nist()).map(|(k, _)| k).collect::<Vec<_>>();
    keys(defined(r), defined(o), "material", &mut d);
    for (k, a) in &r.materials {
        let Some(b) = o.materials.get(k) else { continue };
        let q = |reg: &Registry, x: &Option<crate::material::Quantity>| x.as_ref().map(|x| num(reg, &x.value) * unit(&x.unit));
        for (what, x, y) in [
            ("density", q(r, &a.density), q(o, &b.density)),
            ("temperature", q(r, &a.temperature), q(o, &b.temperature)),
            ("pressure", q(r, &a.pressure), q(o, &b.pressure)),
            ("MEE", q(r, &a.mee), q(o, &b.mee)),
        ] {
            match (x, y) {
                (Some(x), Some(y)) if close(x, y) => {}
                (None, None) => {}
                _ => d.push(format!("material `{k}`: {what} {x:?} vs {y:?}")),
            }
        }
        if a.state != b.state {
            d.push(format!("material `{k}`: state {:?} vs {:?}", a.state, b.state));
        }
        if a.properties != b.properties {
            d.push(format!("material `{k}`: properties differ"));
        }
        match (&a.kind, &b.kind) {
            (MaterialKind::Nist, MaterialKind::Nist) => {}
            (MaterialKind::SingleElement { z: za, a: aa }, MaterialKind::SingleElement { z: zb, a: ab }) => {
                if !close(num(r, za), num(o, zb)) || !close(num(r, &aa.value) * unit(&aa.unit), num(o, &ab.value) * unit(&ab.unit)) {
                    d.push(format!("material `{k}`: Z or A differ"));
                }
            }
            (MaterialKind::Mixture(ca), MaterialKind::Mixture(cb)) => {
                if ca.len() != cb.len()
                    || ca.iter().zip(cb).any(|(x, y)| x.reference != y.reference || x.kind != y.kind || !close(num(r, &x.amount), num(o, &y.amount)))
                {
                    d.push(format!("material `{k}`: components differ"));
                }
            }
            _ => d.push(format!("material `{k}`: different kinds")),
        }
    }

    // solids
    keys(r.solids.keys().collect(), o.solids.keys().collect(), "solid", &mut d);
    for (k, a) in &r.solids {
        let Some(b) = o.solids.get(k) else { continue };
        if a.type_name() != b.type_name() {
            d.push(format!("solid `{k}`: type {} vs {}", a.type_name(), b.type_name()));
            continue;
        }
        if a.solid_refs() != b.solid_refs() {
            d.push(format!("solid `{k}`: operands {:?} vs {:?}", a.solid_refs(), b.solid_refs()));
        }
        match (solid_parameters(r, a), solid_parameters(o, b)) {
            (Ok(pa), Ok(pb)) => {
                for ((n, x), (_, y)) in pa.iter().zip(&pb) {
                    if !x.close_abs(y, tol) {
                        d.push(format!("solid `{k}`: parameter `{n}` {x} vs {y}"));
                    }
                }
            }
            (Err(e), _) | (_, Err(e)) => d.push(format!("solid `{k}`: {e}")),
        }
    }

    // optical surfaces, skin and border surfaces
    keys(r.optical_surfaces.keys().collect(), o.optical_surfaces.keys().collect(), "optical surface", &mut d);
    for (k, a) in &r.optical_surfaces {
        let Some(b) = o.optical_surfaces.get(k) else { continue };
        if a.model != b.model || a.finish != b.finish || a.surface_type != b.surface_type || !close(num(r, &a.value), num(o, &b.value)) || a.properties != b.properties
        {
            d.push(format!("optical surface `{k}` differs"));
        }
    }
    if r.skin_surfaces != o.skin_surfaces {
        d.push("skin surfaces differ".into());
    }
    if r.border_surfaces != o.border_surfaces {
        d.push("border surfaces differ".into());
    }

    // volumes
    keys(r.logical_volumes.keys().collect(), o.logical_volumes.keys().collect(), "logical volume", &mut d);
    keys(r.assemblies.keys().collect(), o.assemblies.keys().collect(), "assembly", &mut d);
    let placement_vals = |reg: &Registry, p: &Placement| -> Vec<f64> {
        let v = |x: &Option<VecRef>, def: Vec3| x.as_ref().map(|x| reg.eval_vecref(x).unwrap_or(Vec3::new(f64::NAN, f64::NAN, f64::NAN))).unwrap_or(def);
        let mut out = v(&p.position, Vec3::default()).to_array().to_vec();
        out.extend(v(&p.rotation, Vec3::default()).to_array());
        out.extend(v(&p.scale, Vec3::new(1.0, 1.0, 1.0)).to_array());
        out
    };
    let daughters = |what: &str, k: &str, da: &[PhysicalVolume], db: &[PhysicalVolume], d: &mut Vec<String>| {
        if da.len() != db.len() {
            d.push(format!("{what} `{k}`: {} vs {} daughters", da.len(), db.len()));
            return;
        }
        for (x, y) in da.iter().zip(db) {
            // replicavol / divisionvol / paramvol have no name in GDML
            let named = matches!(x.kind, PvKind::Placement { .. }) && matches!(y.kind, PvKind::Placement { .. });
            if (named && x.name != y.name) || x.volume != y.volume {
                d.push(format!("{what} `{k}`: daughter `{}` ({}) vs `{}` ({})", x.name, x.volume, y.name, y.volume));
                continue;
            }
            let bad = match (&x.kind, &y.kind) {
                (PvKind::Placement { placement: pa, copy_number: ca }, PvKind::Placement { placement: pb, copy_number: cb }) => {
                    ca != cb || placement_vals(r, pa).iter().zip(placement_vals(o, pb)).any(|(u, v)| !close(*u, v))
                }
                (
                    PvKind::Replica { number: na, axis: aa, width: wa, offset: oa, unit: ua },
                    PvKind::Replica { number: nb, axis: ab, width: wb, offset: ob, unit: ub },
                )
                | (
                    PvKind::Division { number: na, axis: aa, width: wa, offset: oa, unit: ua },
                    PvKind::Division { number: nb, axis: ab, width: wb, offset: ob, unit: ub },
                ) => {
                    aa != ab
                        || !close(num(r, na), num(o, nb))
                        || !close(num(r, wa) * unit(ua), num(o, wb) * unit(ub))
                        || !close(num(r, oa) * unit(ua), num(o, ob) * unit(ub))
                }
                (PvKind::Parameterised { ncopies: na, params: pa }, PvKind::Parameterised { ncopies: nb, params: pb }) => {
                    na != nb
                        || pa.len() != pb.len()
                        || pa.iter().zip(pb).any(|(u, v)| {
                            let vec_differs = |a: &Option<VecRef>, b: &Option<VecRef>| {
                                let ev = |reg: &Registry, x: &Option<VecRef>| x.as_ref().map(|p| reg.eval_vecref(p).map(|v| v.to_array()).unwrap_or([f64::NAN; 3]));
                                // absent = zero (writers may drop zero rotations)
                                let (p, q) = (ev(r, a).unwrap_or([0.0; 3]), ev(o, b).unwrap_or([0.0; 3]));
                                p.iter().zip(q).any(|(x, y)| !close(*x, y))
                            };
                            u.number != v.number
                                || !param_dims_equal(r, u.dims.as_ref(), o, v.dims.as_ref(), &close)
                                || vec_differs(&u.position, &v.position)
                                || vec_differs(&u.rotation, &v.rotation)
                        })
                }
                _ => true,
            };
            if bad {
                d.push(format!("{what} `{k}`: daughter `{}` differs", x.name));
            }
        }
    };
    for (k, a) in &r.logical_volumes {
        let Some(b) = o.logical_volumes.get(k) else { continue };
        if a.solid != b.solid || a.material != b.material {
            d.push(format!("logical volume `{k}`: ({}, {}) vs ({}, {})", a.solid, a.material, b.solid, b.material));
        }
        if a.auxiliary != b.auxiliary {
            d.push(format!("logical volume `{k}`: auxiliary info differs"));
        }
        daughters("logical volume", k, &a.daughters, &b.daughters, &mut d);
    }
    for (k, a) in &r.assemblies {
        let Some(b) = o.assemblies.get(k) else { continue };
        daughters("assembly", k, &a.daughters, &b.daughters, &mut d);
    }
    if r.world != o.world {
        d.push(format!("world {:?} vs {:?}", r.world, o.world));
    }
    if r.user_info != o.user_info {
        d.push("user info differs".into());
    }
    d
}

/// Parameterised-volume dimensions equal: same element, same attributes,
/// numerically equal values (units compared by name).
fn param_dims_equal(r: &Registry, a: Option<&crate::volume::ParamDims>, o: &Registry, b: Option<&crate::volume::ParamDims>, close: &dyn Fn(f64, f64) -> bool) -> bool {
    let attrs_equal = |x: &[(String, String)], y: &[(String, String)]| {
        x.len() == y.len()
            && x.iter().all(|(k, v)| {
                let Some((_, w)) = y.iter().find(|(k2, _)| k2 == k) else { return false };
                if k == "lunit" || k == "aunit" || v == w {
                    return v == w;
                }
                match (r.eval(&crate::Expr::from(v.as_str())), o.eval(&crate::Expr::from(w.as_str()))) {
                    (Ok(p), Ok(q)) => close(p, q),
                    _ => false,
                }
            })
    };
    match (a, b) {
        (None, None) => true,
        (Some(x), Some(y)) => {
            x.tag == y.tag
                && attrs_equal(&x.attrs, &y.attrs)
                && x.children.len() == y.children.len()
                && x.children.iter().zip(&y.children).all(|(c, e)| c.0 == e.0 && attrs_equal(&c.1, &e.1))
        }
        _ => false,
    }
}

/// [`registries_numerically`] on two GDML files.
pub fn gdml_files_numerically(reference: impl AsRef<Path>, other: impl AsRef<Path>, tol: f64) -> Result<Vec<String>> {
    let r = crate::gdml::read_file(reference)?;
    let o = crate::gdml::read_file(other)?;
    Ok(registries_numerically(&r, &o, tol))
}

