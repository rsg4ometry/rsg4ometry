use rsg4ometry::analysis::scene_meshes;
use rsg4ometry::mesh::Mesher;
use rsg4ometry::step::{self, StepOptions};
use rsg4ometry::{Registry, Solid};

/// Cylinder r = 10 mm, h = 20 mm written in metres, used as a component
/// of an assembly that translates it by 100 mm along x.
const CYLINDER: &str = "ISO-10303-21;
HEADER;
FILE_DESCRIPTION((''),'2;1');
FILE_NAME('cyl.step','',(''),(''),'','','');
FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));
ENDSEC;
DATA;
#1=CARTESIAN_POINT('',(0.,0.,0.));
#2=DIRECTION('',(0.,0.,1.));
#3=DIRECTION('',(1.,0.,0.));
#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);
#5=CYLINDRICAL_SURFACE('',#4,0.01);
#6=CARTESIAN_POINT('',(0.,0.,0.02));
#7=AXIS2_PLACEMENT_3D('',#6,#2,#3);
#8=PLANE('',#4);
#9=PLANE('',#7);
#10=CIRCLE('',#4,0.01);
#11=CIRCLE('',#7,0.01);
#12=CARTESIAN_POINT('',(0.01,0.,0.));
#13=VERTEX_POINT('',#12);
#14=CARTESIAN_POINT('',(0.01,0.,0.02));
#15=VERTEX_POINT('',#14);
#16=EDGE_CURVE('',#13,#13,#10,.T.);
#17=EDGE_CURVE('',#15,#15,#11,.T.);
#18=VECTOR('',#2,1.);
#19=LINE('',#12,#18);
#20=EDGE_CURVE('',#13,#15,#19,.T.);
#21=ORIENTED_EDGE('',*,*,#16,.T.);
#22=ORIENTED_EDGE('',*,*,#20,.T.);
#23=ORIENTED_EDGE('',*,*,#17,.F.);
#24=ORIENTED_EDGE('',*,*,#20,.F.);
#25=EDGE_LOOP('',(#21,#22,#23,#24));
#26=FACE_OUTER_BOUND('',#25,.T.);
#27=ADVANCED_FACE('',(#26),#5,.T.);
#28=ORIENTED_EDGE('',*,*,#16,.F.);
#29=EDGE_LOOP('',(#28));
#30=FACE_OUTER_BOUND('',#29,.T.);
#31=ADVANCED_FACE('',(#30),#8,.F.);
#32=ORIENTED_EDGE('',*,*,#17,.T.);
#33=EDGE_LOOP('',(#32));
#34=FACE_OUTER_BOUND('',#33,.T.);
#35=ADVANCED_FACE('',(#34),#9,.T.);
#36=CLOSED_SHELL('',(#27,#31,#35));
#37=MANIFOLD_SOLID_BREP('cyl',#36);
#38=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT($,.METRE.));
#39=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#38))REPRESENTATION_CONTEXT('',''));
#40=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#4,#37),#39);
#41=PRODUCT('cyl','cyl','',());
#42=PRODUCT_DEFINITION_FORMATION('','',#41);
#43=PRODUCT_DEFINITION('','',#42,$);
#44=PRODUCT_DEFINITION_SHAPE('','',#43);
#45=SHAPE_DEFINITION_REPRESENTATION(#44,#40);
#50=CARTESIAN_POINT('',(0.1,0.,0.));
#51=AXIS2_PLACEMENT_3D('',#50,#2,#3);
#52=SHAPE_REPRESENTATION('',(#4,#51),#39);
#53=PRODUCT('asm','asm','',());
#54=PRODUCT_DEFINITION_FORMATION('','',#53);
#55=PRODUCT_DEFINITION('','',#54,$);
#56=PRODUCT_DEFINITION_SHAPE('','',#55);
#57=SHAPE_DEFINITION_REPRESENTATION(#56,#52);
#58=NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','','',#55,#43,$);
#59=PRODUCT_DEFINITION_SHAPE('','',#58);
#60=ITEM_DEFINED_TRANSFORMATION('','',#4,#51);
#61=(REPRESENTATION_RELATIONSHIP('','',#40,#52)REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#60)SHAPE_REPRESENTATION_RELATIONSHIP());
#62=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#61,#59);
ENDSEC;
END-ISO-10303-21;
";

#[test]
fn cylinder_assembly() {
    let c = step::read_str(CYLINDER, &StepOptions::default()).unwrap();
    assert!(c.warnings.is_empty(), "{:?}", c.warnings);
    let reg = c.model;
    assert!(reg.logical_volumes.contains_key("cyl"));
    let meshes = scene_meshes(&reg, reg.world_volume().unwrap(), None, true, Default::default()).unwrap();
    assert_eq!(meshes.len(), 1);
    let m = &meshes[0].mesh;
    assert!(m.is_closed());
    let exact = std::f64::consts::PI * 100.0 * 20.0;
    assert!((m.volume() - exact).abs() / exact < 0.01, "volume {}", m.volume());
    let (lo, hi) = m.bounding_box().unwrap();
    assert!((lo.x - 90.0).abs() < 1e-6 && (hi.x - 110.0).abs() < 1e-6, "{lo:?} {hi:?}");
    assert!(lo.z.abs() < 1e-9 && (hi.z - 20.0).abs() < 1e-9);
}

#[test]
fn faceted_roundtrip() {
    let mut reg = Registry::new();
    reg.add_solid(Solid::box_("b", 10.0, 20.0, 30.0)).unwrap();
    let mesh = rsg4ometry::mesh::Mesh::from_csg(&Mesher::with_options(&reg, Default::default()).solid("b").unwrap());
    let text = step::write_meshes(&[("box".into(), mesh)]);
    let c = step::read_str(&text, &StepOptions::default()).unwrap();
    let reg2 = c.model;
    let meshes = scene_meshes(&reg2, reg2.world_volume().unwrap(), None, true, Default::default()).unwrap();
    assert_eq!(meshes.len(), 1);
    assert!(meshes[0].mesh.is_closed());
    assert!((meshes[0].mesh.volume() - 6000.0).abs() < 1e-6);
}

#[test]
fn inch_units() {
    let text = CYLINDER.replace(
        "#38=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT($,.METRE.));",
        "#38=(CONVERSION_BASED_UNIT('INCH',#70)LENGTH_UNIT()NAMED_UNIT(#71));\n#70=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#72);\n#71=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);\n#72=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));",
    );
    let reg = step::read_str(&text, &StepOptions::default()).unwrap().model;
    let meshes = scene_meshes(&reg, reg.world_volume().unwrap(), None, true, Default::default()).unwrap();
    let (lo, hi) = meshes[0].mesh.bounding_box().unwrap();
    // 0.02 inch high, centred 0.1 inch along x
    assert!((hi.z - 0.508).abs() < 1e-9, "{hi:?}");
    assert!((lo.x - 2.286).abs() < 1e-9, "{lo:?}");
}

// ------------------------------------------------------------------ tests/pyoce/test_pyoce.py

mod pyoce {
    use rsg4ometry::analysis::scene_meshes;
    use rsg4ometry::mesh::Mesher;
    use rsg4ometry::step::{self, StepOptions, TessOptions};
    use rsg4ometry::Registry;

    fn data(file: &str) -> Option<std::path::PathBuf> {
        let base = std::env::var("RSG4OMETRY_TESTDATA")
            .map(std::path::PathBuf::from)
            .unwrap_or_else(|_| std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("testdata"));
        let p = base.join("data/step").join(file);
        p.exists().then_some(p)
    }

    /// Read a STEP file and convert it to Geant4: a world volume holding
    /// closed meshes, without warnings (pyg4ometry's `commonCode`).
    fn common(file: &str, opts: &StepOptions) -> Option<Registry> {
        let p = data(file)?;
        let c = step::read_file(&p, opts).unwrap_or_else(|e| panic!("{file}: {e}"));
        assert!(c.warnings.is_empty(), "{file}: {:?}", c.warnings);
        let world = c.model.world_volume().unwrap();
        let ms = scene_meshes(&c.model, world, None, true, Default::default()).unwrap();
        assert!(!ms.is_empty(), "{file}: no bodies");
        for m in &ms {
            assert!(m.mesh.is_closed() && m.mesh.volume() > 0.0, "{file}: {} is not a closed outward mesh", m.name);
        }
        Some(c.model)
    }

    macro_rules! files {
        ($($name:ident: $file:literal;)*) => {$(
            #[test]
            fn $name() {
                common($file, &StepOptions::default());
            }
        )*};
    }

    files! {
        basic_solids_bodies_1: "1_BasicSolids_Bodies.step";
        basic_solids_components_2: "2_BasicSolids_Components.step";
        basic_solids_components_copied_3: "3_BasicSolids_Components_Copied.step";
        basic_solids_components_many_bodies_4: "4_BasicSolids_Components_ManyBodies.step";
        basic_solids_components_nested_components_5: "5_BasicSolids_Components_NestedComponents.step";
        solid_from_sketch_6: "6_SolidFromSketch.step";
        booleans_7: "7_Booleans.step";
        rotation_test_8: "8_rotationTest.step";
        ash_tray_9: "9_AshTray.step";
        sector_bend_small_10: "10_SectorBendSmall.step";
    }

    const SECTOR_BEND: &str = "10_SectorBendSmall.step";

    /// Materials by label: the bodies of the single product of
    /// SectorBendSmall are `0:1:1:1:1` to `0:1:1:1:3`.
    #[test]
    fn material_11() {
        let mut opts = StepOptions::default();
        opts.materials.insert("0:1:1:1:1".into(), "G4_H".into());
        opts.materials.insert("0:1:1:1:3".into(), "G4_He".into());
        let Some(g) = common(SECTOR_BEND, &opts) else { return };
        let mut mats: Vec<&str> = g.logical_volumes.values().filter(|lv| lv.daughters.is_empty()).map(|lv| lv.material.as_str()).collect();
        mats.sort();
        assert_eq!(mats, ["G4_Galactic", "G4_H", "G4_He"]);
        assert!(g.materials.contains_key("G4_H") && g.materials.contains_key("G4_He"));
    }

    /// Skipping a body by label (or a product by name).
    #[test]
    fn skip_12() {
        let Some(all) = common(SECTOR_BEND, &StepOptions::default()) else { return };
        let bodies = |g: &Registry| g.logical_volumes.values().filter(|lv| lv.daughters.is_empty()).count();
        let mut opts = StepOptions::default();
        opts.skip.push("0:1:1:1:3".into());
        let g = common(SECTOR_BEND, &opts).unwrap();
        assert_eq!(bodies(&g), bodies(&all) - 1);
        // the whole product
        let mut opts = StepOptions::default();
        opts.skip.push("0:1:1:1".into());
        assert!(step::read_file(data(SECTOR_BEND).unwrap(), &opts).is_err(), "nothing left to convert");
    }

    /// A finer tessellation for one body only.
    #[test]
    fn mesh_13() {
        let Some(coarse) = common(SECTOR_BEND, &StepOptions::default()) else { return };
        let mut opts = StepOptions::default();
        opts.meshing.insert("0:1:1:1:2".into(), TessOptions { chord_tolerance: 0.005, max_angle: 0.05 });
        let fine = common(SECTOR_BEND, &opts).unwrap();
        let triangles = |g: &Registry| -> Vec<usize> {
            let mut v: Vec<(String, usize)> = g
                .logical_volumes
                .values()
                .filter(|lv| lv.daughters.is_empty())
                .map(|lv| (lv.name.clone(), rsg4ometry::mesh::Mesh::from_csg(&Mesher::new(g).solid(&lv.solid).unwrap()).triangles.len()))
                .collect();
            v.sort();
            v.into_iter().map(|x| x.1).collect()
        };
        let (c, f) = (triangles(&coarse), triangles(&fine));
        let changed: Vec<usize> = (0..c.len()).filter(|&i| c[i] != f[i]).collect();
        assert_eq!(changed.len(), 1, "{c:?} {f:?}");
        assert!(f[changed[0]] > c[changed[0]]);
    }

    /// `test_16_CurveAndSurface_Extraction`: every face of the bodies is
    /// tessellated (meshes closed, as checked by `common`), and the bodies
    /// of the file can be written back as STEP and read again.
    #[test]
    fn curve_and_surface_extraction_16() {
        let Some(g) = common("1_BasicSolids_Bodies.step", &StepOptions::default()) else { return };
        let text = step::write_string(&g, Default::default()).unwrap();
        let back = step::read_str(&text, &StepOptions::default()).unwrap();
        let n = |g: &Registry| scene_meshes(g, g.world_volume().unwrap(), None, true, Default::default()).unwrap().len();
        assert_eq!(n(&back.model), n(&g));
    }
}
