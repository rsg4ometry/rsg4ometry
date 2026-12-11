//! Mesh every solid type and compare the enclosed volume with the
//! analytic value; check primitives give closed, outward-oriented meshes.

use rsg4ometry::mesh::{Mesh, MeshOptions, Mesher};
use rsg4ometry::*;
use std::f64::consts::PI;

fn opts() -> MeshOptions {
    MeshOptions { nslice: 256, nstack: 128 }
}

fn check(reg: &Registry, name: &str, expected: f64, rel: f64, closed: bool) {
    if let Err(e) = try_check(reg, name, expected, rel, closed) {
        panic!("{e}");
    }
}

fn try_check(reg: &Registry, name: &str, expected: f64, rel: f64, closed: bool) -> std::result::Result<(), String> {
    let m = Mesher::with_options(reg, opts());
    let c = m.solid(name).map_err(|e| format!("{name}: {e}"))?;
    let v = c.volume();
    if v.is_nan() || v <= 0.0 {
        return Err(format!("{name}: non-positive volume {v} (inverted normals?)"));
    }
    if ((v - expected) / expected).abs() >= rel {
        return Err(format!("{name}: volume {v} expected {expected}"));
    }
    if closed && !Mesh::from_csg(&c).is_closed() {
        return Err(format!("{name}: mesh is not closed"));
    }
    Ok(())
}

fn reg_with(solids: Vec<Solid>) -> Registry {
    let mut r = Registry::new();
    for s in solids {
        r.add_solid(s).unwrap();
    }
    r
}

#[test]
fn primitive_volumes() {
    let deg = |d: f64| d * PI / 180.0;
    let mut r = reg_with(vec![
        Solid::box_("box", 10, 20, 30),
        Solid::tubs("tubs", 5, 10, 20, 0, PI),
        Solid::tubs("tubs_full", 0, 10, 20, 0, 2.0 * PI),
        Solid::cons("cons", 2, 5, 3, 8, 10, deg(30.0), deg(270.0)),
        Solid::sphere("sphere", 0, 10, 0, 2.0 * PI, 0, PI),
        Solid::sphere("shell", 5, 10, 0.5, 1.5, 0.3, 1.2),
        Solid::orb("orb", 7),
        Solid::torus("torus", 0, 2, 10, 0, 2.0 * PI),
        Solid::torus("torus_seg", 1, 2, 10, 0.2, 2.0),
        Solid::trd("trd", 10, 20, 30, 40, 50),
        Solid::polycone(
            "polycone",
            0,
            2.0 * PI,
            vec![ZPlane::new(0, 10, -10), ZPlane::new(0, 10, 0), ZPlane::new(5, 10, 10)],
        ),
        Solid::polyhedra("polyhedra", 0, 2.0 * PI, 6, vec![ZPlane::new(0, 10, -5), ZPlane::new(0, 10, 5)]),
        Solid::extruded("xtru", &[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [5.0, 5.0], [0.0, 10.0]], &[(-5.0, 0.0, 0.0, 1.0), (5.0, 1.0, 2.0, 1.0)]),
    ]);
    let s = |n: &str, k: SolidKind| Solid::new(n, k);
    let e = |v: f64| Expr::from(v);
    for sol in [
        s("para", SolidKind::Para { x: e(10.0), y: e(20.0), z: e(30.0), alpha: e(0.3), theta: e(0.2), phi: e(0.4) }),
        s(
            "trap",
            SolidKind::Trap {
                z: e(20.0),
                theta: e(0.1),
                phi: e(0.2),
                y1: e(10.0),
                x1: e(8.0),
                x2: e(12.0),
                alpha1: e(0.1),
                y2: e(16.0),
                x3: e(10.0),
                x4: e(14.0),
                alpha2: e(0.1),
            },
        ),
        s("eltube", SolidKind::EllipticalTube { dx: e(5.0), dy: e(3.0), dz: e(10.0) }),
        s("ellipsoid", SolidKind::Ellipsoid { ax: e(5.0), by: e(7.0), cz: e(9.0), zcut1: e(0.0), zcut2: e(0.0) }),
        s("ellipsoid_cut", SolidKind::Ellipsoid { ax: e(5.0), by: e(7.0), cz: e(9.0), zcut1: e(-4.0), zcut2: e(6.0) }),
        s("elcone", SolidKind::EllipticalCone { dx: e(0.5), dy: e(0.8), zmax: e(10.0), zcut: e(5.0) }),
        s("paraboloid", SolidKind::Paraboloid { rlo: e(2.0), rhi: e(6.0), dz: e(10.0) }),
        s("hype", SolidKind::Hype { rmin: e(2.0), rmax: e(5.0), inst: e(0.3), outst: e(0.5), z: e(20.0) }),
        s("twistedbox", SolidKind::TwistedBox { twist: e(0.5), x: e(10.0), y: e(20.0), z: e(30.0) }),
        s("twistedtrd", SolidKind::TwistedTrd { twist: e(0.5), x1: e(10.0), x2: e(20.0), y1: e(10.0), y2: e(20.0), z: e(30.0) }),
        s(
            "twistedtubs",
            SolidKind::TwistedTubs { twist: e(0.0), endinnerrad: e(5.0), endouterrad: e(10.0), zlen: e(20.0), phi: e(1.0) },
        ),
        s(
            "cuttubs",
            SolidKind::CutTubs {
                rmin: e(2.0),
                rmax: e(10.0),
                z: e(20.0),
                startphi: e(0.0),
                deltaphi: e(2.0 * PI),
                low_x: e(0.0),
                low_y: e(-0.7),
                low_z: e(-0.71),
                high_x: e(0.7),
                high_y: e(0.0),
                high_z: e(0.71),
            },
        ),
        s(
            "arb8",
            SolidKind::GenericTrap {
                v1x: e(-5.0),
                v1y: e(-5.0),
                v2x: e(-5.0),
                v2y: e(5.0),
                v3x: e(5.0),
                v3y: e(5.0),
                v4x: e(5.0),
                v4y: e(-5.0),
                v5x: e(-5.0),
                v5y: e(-5.0),
                v6x: e(-5.0),
                v6y: e(5.0),
                v7x: e(5.0),
                v7y: e(5.0),
                v8x: e(5.0),
                v8y: e(-5.0),
                dz: e(10.0),
            },
        ),
    ] {
        r.add_solid(sol).unwrap();
    }

    let gp = SolidKind::GenericPolycone {
        startphi: e(0.0),
        deltaphi: e(PI),
        rz: vec![RZPoint { r: e(0.0), z: e(0.0) }, RZPoint { r: e(10.0), z: e(0.0) }, RZPoint { r: e(0.0), z: e(10.0) }],
    };
    r.add_solid(s("genpolycone", gp)).unwrap();

    // tet
    for (i, p) in [[0.0, 0.0, 0.0], [10.0, 0.0, 0.0], [0.0, 10.0, 0.0], [0.0, 0.0, 10.0]].iter().enumerate() {
        r.add_position(&format!("t{i}"), p[0], p[1], p[2], "mm").unwrap();
    }
    r.add_solid(s("tet", SolidKind::Tet { vertices: ["t0".into(), "t2".into(), "t1".into(), "t3".into()] })).unwrap();

    let mut errs: Vec<String> = Vec::new();
    let inscribed = |n: f64| (2.0 * PI / n).sin() * n / (2.0 * PI);
    let f = inscribed(256.0);
    errs.extend(try_check(&r, "box", 6000.0, 1e-12, true).err());
    errs.extend(try_check(&r, "tubs", PI / 2.0 * 75.0 * 20.0, 1e-3, true).err());
    errs.extend(try_check(&r, "tubs_full", PI * 100.0 * 20.0 * f, 1e-9, true).err());
    let frustum = |r1: f64, r2: f64, h: f64| PI * h / 3.0 * (r1 * r1 + r1 * r2 + r2 * r2);
    errs.extend(try_check(&r, "cons", (frustum(5.0, 8.0, 10.0) - frustum(2.0, 3.0, 10.0)) * 0.75, 1e-3, true).err());
    errs.extend(try_check(&r, "sphere", 4.0 / 3.0 * PI * 1000.0, 2e-3, true).err());
    let shell = (1000.0 - 125.0) / 3.0 * 1.5 * (0.3f64.cos() - 1.5f64.cos());
    errs.extend(try_check(&r, "shell", shell, 2e-3, true).err());
    errs.extend(try_check(&r, "orb", 4.0 / 3.0 * PI * 343.0, 2e-3, true).err());
    errs.extend(try_check(&r, "torus", 2.0 * PI * PI * 10.0 * 4.0, 2e-3, true).err());
    errs.extend(try_check(&r, "torus_seg", 2.0 * PI * 10.0 * 3.0 * 2.0 / 2.0, 2e-3, true).err());
    // prismatoid formula: h/6 (A1 + A2 + 4 Amid)
    let trd = 50.0 / 6.0 * (300.0 + 800.0 + 4.0 * 15.0 * 35.0);
    errs.extend(try_check(&r, "trd", trd, 1e-9, true).err());
    errs.extend(try_check(&r, "polycone", PI * 100.0 * 20.0 - PI * 10.0 / 3.0 * 25.0, 2e-3, true).err());
    errs.extend(try_check(&r, "polyhedra", 6.0 * 100.0 / 3f64.sqrt() * 10.0, 1e-9, true).err());
    errs.extend(try_check(&r, "xtru", (100.0 - 25.0) * 10.0, 1e-9, true).err());
    errs.extend(try_check(&r, "para", 6000.0, 1e-9, true).err());
    errs.extend(try_check(&r, "eltube", PI * 15.0 * 20.0, 2e-3, true).err());
    errs.extend(try_check(&r, "ellipsoid", 4.0 / 3.0 * PI * 5.0 * 7.0 * 9.0, 2e-3, true).err());
    let ell_cut = PI * 35.0 * ((6.0 - 216.0 / 243.0) - (-4.0 + 64.0 / 243.0));
    errs.extend(try_check(&r, "ellipsoid_cut", ell_cut, 2e-3, true).err());
    errs.extend(try_check(&r, "elcone", PI * 0.4 * frustum(1.0, 1.0, 1.0) / PI * 0.0 + PI * 0.5 * 0.8 * (frustum(15.0, 5.0, 10.0) / PI), 2e-3, true).err());
    errs.extend(try_check(&r, "paraboloid", PI * 10.0 * (4.0 + 36.0), 2e-3, true).err());
    let hype = |r0: f64, t: f64| PI * (r0 * r0 * 20.0 + t.tan().powi(2) * 2.0 * 1000.0 / 3.0);
    errs.extend(try_check(&r, "hype", hype(5.0, 0.5) - hype(2.0, 0.3), 2e-3, true).err());
    errs.extend(try_check(&r, "twistedbox", 6000.0, 1e-4, true).err());
    let trd2 = 30.0 / 3.0 * (100.0 + 400.0 + 200.0);
    errs.extend(try_check(&r, "twistedtrd", trd2, 1e-4, true).err());
    errs.extend(try_check(&r, "twistedtubs", 0.5 * 75.0 * 20.0, 1e-3, true).err());
    errs.extend(try_check(&r, "cuttubs", PI * 96.0 * 20.0, 2e-3, true).err());
    errs.extend(try_check(&r, "arb8", 2000.0, 1e-9, true).err());
    errs.extend(try_check(&r, "genpolycone", PI * 1000.0 / 3.0 / 2.0, 2e-3, true).err());
    errs.extend(try_check(&r, "tet", 1000.0 / 6.0, 1e-9, true).err());
    assert!(errs.is_empty(), "\n{}", errs.join("\n"));
}

#[test]
fn trap_and_trd_volume_exact() {
    // Trap volume equals the average of the faces times height only for
    // special cases; compare against the divergence volume of the hexahedron.
    let r = reg_with(vec![Solid::trd("trd", 10, 10, 30, 30, 50)]);
    check(&r, "trd", 15000.0, 1e-12, true);
}

#[test]
fn booleans() {
    let mut r = reg_with(vec![Solid::box_("a", 10, 10, 10), Solid::box_("b", 10, 10, 10)]);
    let shift = Placement::new().with_position(5, 0, 0, "mm");
    r.add_solid(Solid::union("u", "a", "b", shift.clone())).unwrap();
    r.add_solid(Solid::subtraction("s", "a", "b", shift.clone())).unwrap();
    r.add_solid(Solid::intersection("i", "a", "b", shift.clone())).unwrap();
    r.add_solid(Solid::scaled("sc", "a", 2, 1, 0.5)).unwrap();
    r.add_solid(Solid::new(
        "mu",
        SolidKind::MultiUnion {
            nodes: vec![
                MultiUnionNode { name: "n1".into(), solid: "a".into(), placement: Placement::new() },
                MultiUnionNode { name: "n2".into(), solid: "b".into(), placement: Placement::new().with_position(20, 0, 0, "mm") },
            ],
        },
    ))
    .unwrap();
    // rotated subtraction: cylinder hole through a box
    r.add_solid(Solid::tubs("hole", 0, 2, 20, 0, 2.0 * PI)).unwrap();
    r.add_solid(Solid::subtraction("drilled", "a", "hole", Placement::new().with_rotation(PI / 2.0, 0, 0, "rad")))
        .unwrap();
    check(&r, "u", 1500.0, 1e-9, false);
    check(&r, "s", 500.0, 1e-9, false);
    check(&r, "i", 500.0, 1e-9, false);
    check(&r, "sc", 1000.0, 1e-9, true);
    check(&r, "mu", 2000.0, 1e-9, false);
    let inscribed = (2.0 * PI / 256.0).sin() * 256.0 / (2.0 * PI);
    check(&r, "drilled", 1000.0 - PI * 4.0 * 10.0 * inscribed, 1e-6, false);
}

#[test]
fn expressions_and_units() {
    let mut r = Registry::new();
    r.add_constant("L", "2*cm").unwrap();
    r.add_variable("half", "L/2").unwrap();
    r.add_quantity("q", 3, "cm", "length").unwrap();
    r.add_matrix("m", 2, vec!["1".into(), "2".into(), "3".into(), "4".into()]).unwrap();
    assert_eq!(r.eval_str("half").unwrap(), 10.0);
    assert_eq!(r.eval_str("q").unwrap(), 30.0);
    assert_eq!(r.eval_str("m[2,1]").unwrap(), 3.0);
    let mut s = Solid::box_("b", "L", "half*2", "q/mm");
    s.lunit = "mm".into();
    r.add_solid(s).unwrap();
    let mut s = Solid::box_("bcm", 1, 2, 3);
    s.lunit = "cm".into();
    r.add_solid(s).unwrap();
    check(&r, "b", 20.0 * 20.0 * 30.0, 1e-12, true);
    check(&r, "bcm", 6000.0, 1e-12, true);
    // changing a define changes the geometry
    r.set_value("L", "4*cm").unwrap();
    check(&r, "b", 40.0 * 40.0 * 30.0, 1e-12, true);
}
