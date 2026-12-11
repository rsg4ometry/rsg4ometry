//! Ports of pyg4ometry's solid mesh tests:
//! `test_SolidVolumeAnalytic` (mesh volume and extent against analytic
//! values), `test_SolidVolumePositive`, `test_SolidMeshValid` (closed,
//! triangle, outward, not self-intersecting) and `test_SolidVolumeBoolean`
//! (booleans with enclosing / disjoint boxes, inclusion–exclusion).

mod common;
use rsg4ometry::mesh::{Csg, Mesh, Mesher};
use rsg4ometry::*;
use std::f64::consts::PI;

const EXACT: f64 = 1e-6;
const CURVED: f64 = 0.04;
const TWISTED: f64 = 0.005;
const CURVED_EXTENT: f64 = 0.01;
const IDENTITY: f64 = 1e-6;

type Build = fn(&mut Registry);

struct Case {
    name: &'static str,
    build: Build,
    volume: f64,
    rtol: f64,
}

fn add(r: &mut Registry, s: Solid) {
    r.add_solid(s).unwrap();
}

fn k(r: &mut Registry, kind: SolidKind) {
    add(r, Solid::new("s", kind));
}

fn ex(v: f64) -> Expr {
    v.into()
}

fn zplanes(z: &[f64], rmin: &[f64], rmax: &[f64]) -> Vec<solid::ZPlane> {
    z.iter().zip(rmin).zip(rmax).map(|((z, a), b)| solid::ZPlane::new(*a, *b, *z)).collect()
}

fn rz(r: &[f64], z: &[f64]) -> Vec<solid::RZPoint> {
    r.iter().zip(z).map(|(r, z)| solid::RZPoint { r: ex(*r), z: ex(*z) }).collect()
}

fn cuttubs(r: &mut Registry, rmin: f64, sphi: f64, dphi: f64) {
    k(
        r,
        SolidKind::CutTubs {
            rmin: ex(rmin),
            rmax: ex(10.0),
            z: ex(20.0),
            startphi: ex(sphi),
            deltaphi: ex(dphi),
            low_x: ex(0.0),
            low_y: ex(-0.7),
            low_z: ex(-0.71),
            high_x: ex(0.7),
            high_y: ex(0.0),
            high_z: ex(0.71),
        },
    );
}

#[allow(clippy::too_many_arguments)]
fn trap(r: &mut Registry, z: f64, theta: f64, phi: f64, y1: f64, x1: f64, x2: f64, a1: f64, y2: f64, x3: f64, x4: f64, a2: f64) {
    k(
        r,
        SolidKind::Trap {
            z: ex(z),
            theta: ex(theta),
            phi: ex(phi),
            y1: ex(y1),
            x1: ex(x1),
            x2: ex(x2),
            alpha1: ex(a1),
            y2: ex(y2),
            x3: ex(x3),
            x4: ex(x4),
            alpha2: ex(a2),
        },
    );
}

fn generic_trap(r: &mut Registry, v: [f64; 16], dz: f64) {
    let e = |i: usize| ex(v[i]);
    k(
        r,
        SolidKind::GenericTrap {
            v1x: e(0),
            v1y: e(1),
            v2x: e(2),
            v2y: e(3),
            v3x: e(4),
            v3y: e(5),
            v4x: e(6),
            v4y: e(7),
            v5x: e(8),
            v5y: e(9),
            v6x: e(10),
            v6y: e(11),
            v7x: e(12),
            v7y: e(13),
            v8x: e(14),
            v8y: e(15),
            dz: ex(dz),
        },
    );
}

const TET: [[f64; 3]; 4] = [[0.0, 0.0, 0.0], [10.0, 0.0, 0.0], [0.0, 20.0, 0.0], [0.0, 0.0, 30.0]];

fn tet(r: &mut Registry) {
    for (i, p) in TET.iter().enumerate() {
        r.add_position(&format!("p{i}"), p[0], p[1], p[2], "mm").unwrap();
    }
    k(r, SolidKind::Tet { vertices: ["p0".into(), "p1".into(), "p2".into(), "p3".into()] });
}

fn tessellated(r: &mut Registry) {
    for (i, p) in TET.iter().enumerate() {
        r.add_position(&format!("s_{i}"), p[0], p[1], p[2], "mm").unwrap();
    }
    let facets = [[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]]
        .iter()
        .map(|f| solid::Facet { vertices: f.iter().map(|i| format!("s_{i}")).collect(), relative: false })
        .collect();
    k(r, SolidKind::Tessellated { facets });
}

fn boxes(r: &mut Registry) {
    add(r, Solid::box_("b1", 20, 20, 20));
    add(r, Solid::box_("b2", 10, 10, 10));
}

fn at(x: f64) -> Placement {
    Placement::new().with_rotation(0, 0, 0, "rad").with_position(x, 0, 0, "mm")
}

fn multi_union(r: &mut Registry) {
    boxes(r);
    let nodes = [("b1", 0.0), ("b2", 10.0)]
        .iter()
        .enumerate()
        .map(|(i, (s, x))| solid::MultiUnionNode { name: format!("node{i}"), solid: s.to_string(), placement: at(*x) })
        .collect();
    k(r, SolidKind::MultiUnion { nodes });
}

fn shoelace(pts: &[[f64; 2]]) -> f64 {
    let n = pts.len();
    0.5 * (0..n).map(|i| pts[i][0] * pts[(i + 1) % n][1] - pts[i][1] * pts[(i + 1) % n][0]).sum::<f64>().abs()
}

fn simpson(length: f64, a1: f64, am: f64, a2: f64) -> f64 {
    length / 6.0 * (a1 + 4.0 * am + a2)
}

fn frustum(h: f64, r1: f64, r2: f64) -> f64 {
    h / 6.0 * (r1 * r1 + r1 * r2 + r2 * r2)
}

fn generic_trap_volume(bot: [[f64; 2]; 4], top: [[f64; 2]; 4], length: f64) -> f64 {
    let mid: Vec<[f64; 2]> = bot.iter().zip(&top).map(|(b, t)| [(b[0] + t[0]) / 2.0, (b[1] + t[1]) / 2.0]).collect();
    simpson(length, shoelace(&bot), shoelace(&mid), shoelace(&top))
}

fn hype_volume(rin: f64, rout: f64, stin: f64, stout: f64, length: f64) -> f64 {
    let h = length / 2.0;
    2.0 * PI * ((rout * rout - rin * rin) * h + (stout.tan().powi(2) - stin.tan().powi(2)) * h.powi(3) / 3.0)
}

fn ellipsoid_volume(a: f64, b: f64, c: f64, zb: f64, zt: f64) -> f64 {
    PI * a * b * ((zt - zb) - (zt.powi(3) - zb.powi(3)) / (3.0 * c * c))
}

fn polyhedra_volume(n: f64, dphi: f64, rz_area: f64, tangent: bool) -> f64 {
    let alpha = dphi / n;
    let f = if tangent { 1.0 / (alpha / 2.0).cos().powi(2) } else { 1.0 };
    n * alpha.sin() * f * rz_area
}

const XTRU: [[f64; 2]; 5] = [[0.0, 0.0], [10.0, 0.0], [10.0, 20.0], [5.0, 10.0], [0.0, 20.0]];

fn cases() -> Vec<Case> {
    macro_rules! case {
        ($n:expr, $b:expr, $v:expr, $t:expr) => {
            Case { name: $n, build: $b, volume: $v, rtol: $t }
        };
    }
    vec![
        case!("Box", |r| add(r, Solid::box_("s", 10, 20, 30)), 6000.0, EXACT),
        case!("Tubs", |r| add(r, Solid::tubs("s", 0, 10, 20, 0, 2.0 * PI)), PI * 100.0 * 20.0, CURVED),
        case!("Tubs_rmin_phi", |r| add(r, Solid::tubs("s", 5, 10, 20, 0.2, 1.5 * PI)), 1.5 * PI / 2.0 * 75.0 * 20.0, CURVED),
        case!("CutTubs", |r| cuttubs(r, 0.0, 0.0, 2.0 * PI), PI * 100.0 * 20.0, CURVED),
        case!("CutTubs_rmin", |r| cuttubs(r, 5.0, 0.0, 2.0 * PI), PI * 75.0 * 20.0, CURVED),
        case!("Cons", |r| add(r, Solid::cons("s", 0, 10, 0, 5, 20, 0, 2.0 * PI)), 2.0 * PI * frustum(20.0, 10.0, 5.0), CURVED),
        case!(
            "Cons_rmin_phi",
            |r| add(r, Solid::cons("s", 2, 10, 1, 5, 20, 0.2, 1.5 * PI)),
            1.5 * PI * (frustum(20.0, 10.0, 5.0) - frustum(20.0, 2.0, 1.0)),
            CURVED
        ),
        case!(
            "Para",
            |r| k(r, SolidKind::Para { x: ex(10.0), y: ex(20.0), z: ex(30.0), alpha: ex(0.2), theta: ex(0.3), phi: ex(0.4) }),
            6000.0,
            EXACT
        ),
        case!("Trd", |r| add(r, Solid::trd("s", 10, 20, 30, 40, 50)), simpson(50.0, 300.0, 15.0 * 35.0, 800.0), EXACT),
        case!(
            "Trap",
            |r| trap(r, 40.0, 0.1, 0.2, 10.0, 8.0, 12.0, 0.1, 20.0, 16.0, 24.0, 0.1),
            simpson(40.0, 10.0 * 10.0, 15.0 * 15.0, 20.0 * 20.0),
            EXACT
        ),
        case!(
            "Sphere",
            |r| add(r, Solid::sphere("s", 0, 10, 0, 2.0 * PI, 0, PI).with_mesh_resolution(20, 20)),
            4.0 / 3.0 * PI * 1000.0,
            CURVED
        ),
        case!(
            "Sphere_rmin_phi_theta",
            |r| add(r, Solid::sphere("s", 5, 10, 0.2, 1.5 * PI, 0.3, 1.4).with_mesh_resolution(20, 20)),
            1.5 * PI / 3.0 * (1000.0 - 125.0) * (0.3f64.cos() - 1.7f64.cos()),
            CURVED
        ),
        case!("Orb", |r| add(r, Solid::orb("s", 10)), 4.0 / 3.0 * PI * 1000.0, CURVED),
        case!(
            "Torus",
            |r| add(r, Solid::torus("s", 0, 5, 30, 0, 2.0 * PI).with_mesh_resolution(50, 20)),
            2.0 * PI * PI * 30.0 * 25.0,
            CURVED
        ),
        case!(
            "Torus_rmin_phi",
            |r| add(r, Solid::torus("s", 2, 5, 30, 0.2, 1.5 * PI).with_mesh_resolution(50, 20)),
            1.5 * PI * 30.0 * PI * 21.0,
            CURVED
        ),
        case!(
            "Polycone",
            |r| add(r, Solid::polycone("s", 0, 2.0 * PI, zplanes(&[0.0, 10.0, 30.0], &[0.0; 3], &[5.0, 8.0, 8.0]))),
            2.0 * PI * (frustum(10.0, 5.0, 8.0) + frustum(20.0, 8.0, 8.0)),
            CURVED
        ),
        case!(
            "Polycone_rmin_phi",
            |r| add(r, Solid::polycone("s", 0.2, 1.5 * PI, zplanes(&[0.0, 10.0, 30.0], &[2.0, 2.0, 3.0], &[5.0, 8.0, 8.0]))),
            1.5 * PI * (frustum(10.0, 5.0, 8.0) + frustum(20.0, 8.0, 8.0) - frustum(10.0, 2.0, 2.0) - frustum(20.0, 2.0, 3.0)),
            CURVED
        ),
        case!(
            "GenericPolycone",
            |r| k(r, SolidKind::GenericPolycone { startphi: ex(0.0), deltaphi: ex(2.0 * PI), rz: rz(&[2.0, 8.0, 8.0, 2.0], &[0.0, 0.0, 30.0, 30.0]) }),
            PI * 60.0 * 30.0,
            CURVED
        ),
        case!(
            "GenericPolycone_phi",
            |r| k(r, SolidKind::GenericPolycone { startphi: ex(0.2), deltaphi: ex(1.5 * PI), rz: rz(&[2.0, 8.0, 8.0, 2.0], &[0.0, 0.0, 30.0, 30.0]) }),
            1.5 * PI / 2.0 * 60.0 * 30.0,
            CURVED
        ),
        case!(
            "Polyhedra",
            |r| add(r, Solid::polyhedra("s", 0, 2.0 * PI, 6, zplanes(&[0.0, 20.0], &[0.0, 0.0], &[10.0, 10.0]))),
            polyhedra_volume(6.0, 2.0 * PI, 20.0 * 100.0 / 2.0, true),
            EXACT
        ),
        case!(
            "Polyhedra_rmin_phi",
            |r| add(r, Solid::polyhedra("s", 0.2, 1.5 * PI, 6, zplanes(&[0.0, 20.0], &[2.0, 3.0], &[10.0, 10.0]))),
            polyhedra_volume(6.0, 1.5 * PI, 20.0 * 100.0 / 2.0 - frustum(20.0, 2.0, 3.0), true),
            EXACT
        ),
        case!(
            "GenericPolyhedra",
            |r| k(
                r,
                SolidKind::GenericPolyhedra { startphi: ex(0.0), deltaphi: ex(2.0 * PI), numsides: ex(6.0), rz: rz(&[2.0, 8.0, 8.0, 2.0], &[0.0, 0.0, 30.0, 30.0]) }
            ),
            polyhedra_volume(6.0, 2.0 * PI, 30.0 * 60.0 / 2.0, false),
            EXACT
        ),
        case!(
            "GenericPolyhedra_phi",
            |r| k(
                r,
                SolidKind::GenericPolyhedra { startphi: ex(0.2), deltaphi: ex(1.5 * PI), numsides: ex(6.0), rz: rz(&[2.0, 8.0, 8.0, 2.0], &[0.0, 0.0, 30.0, 30.0]) }
            ),
            polyhedra_volume(6.0, 1.5 * PI, 30.0 * 60.0 / 2.0, false),
            EXACT
        ),
        case!("EllipticalTube", |r| k(r, SolidKind::EllipticalTube { dx: ex(10.0), dy: ex(5.0), dz: ex(15.0) }), PI * 50.0 * 30.0, CURVED),
        case!(
            "Ellipsoid",
            |r| add(
                r,
                Solid::new("s", SolidKind::Ellipsoid { ax: ex(10.0), by: ex(5.0), cz: ex(15.0), zcut1: ex(-100.0), zcut2: ex(100.0) }).with_mesh_resolution(20, 20)
            ),
            4.0 / 3.0 * PI * 750.0,
            CURVED
        ),
        case!(
            "Ellipsoid_cut",
            |r| add(
                r,
                Solid::new("s", SolidKind::Ellipsoid { ax: ex(10.0), by: ex(5.0), cz: ex(15.0), zcut1: ex(-5.0), zcut2: ex(10.0) }).with_mesh_resolution(20, 20)
            ),
            ellipsoid_volume(10.0, 5.0, 15.0, -5.0, 10.0),
            CURVED
        ),
        case!(
            "EllipticalCone",
            |r| k(r, SolidKind::EllipticalCone { dx: ex(0.5), dy: ex(0.25), zmax: ex(20.0), zcut: ex(10.0) }),
            PI * 0.5 * 0.25 * (30f64.powi(3) - 10f64.powi(3)) / 3.0,
            CURVED
        ),
        case!("Paraboloid", |r| k(r, SolidKind::Paraboloid { rlo: ex(5.0), rhi: ex(10.0), dz: ex(10.0) }), PI * 10.0 * 125.0, CURVED),
        case!(
            "Hype",
            |r| k(r, SolidKind::Hype { rmin: ex(0.0), rmax: ex(10.0), inst: ex(0.0), outst: ex(0.5), z: ex(20.0) }),
            hype_volume(0.0, 10.0, 0.0, 0.5, 20.0),
            CURVED
        ),
        case!(
            "Hype_inner",
            |r| k(r, SolidKind::Hype { rmin: ex(2.0), rmax: ex(10.0), inst: ex(0.3), outst: ex(0.5), z: ex(20.0) }),
            hype_volume(2.0, 10.0, 0.3, 0.5, 20.0),
            CURVED
        ),
        case!("Tet", tet, 1000.0, EXACT),
        case!("TessellatedSolid", tessellated, 1000.0, EXACT),
        case!(
            "ExtrudedSolid",
            |r| add(r, Solid::extruded("s", &XTRU, &[(-15.0, 0.0, 0.0, 1.0), (15.0, 2.0, 1.0, 0.5)])),
            shoelace(&XTRU) * simpson(30.0, 1.0, 0.5625, 0.25),
            EXACT
        ),
        case!(
            "TwistedBox",
            |r| k(r, SolidKind::TwistedBox { twist: ex(0.5), x: ex(10.0), y: ex(20.0), z: ex(30.0) }),
            6000.0,
            TWISTED
        ),
        case!(
            "TwistedTrd",
            |r| k(r, SolidKind::TwistedTrd { twist: ex(0.5), x1: ex(10.0), x2: ex(20.0), y1: ex(30.0), y2: ex(40.0), z: ex(50.0) }),
            simpson(50.0, 300.0, 15.0 * 35.0, 800.0),
            TWISTED
        ),
        case!(
            "TwistedTrap",
            |r| k(
                r,
                SolidKind::TwistedTrap {
                    twist: ex(0.5),
                    z: ex(40.0),
                    theta: ex(0.1),
                    phi: ex(0.2),
                    y1: ex(10.0),
                    x1: ex(8.0),
                    x2: ex(12.0),
                    y2: ex(20.0),
                    x3: ex(16.0),
                    x4: ex(24.0),
                    alpha: ex(0.1),
                }
            ),
            simpson(40.0, 100.0, 225.0, 400.0),
            TWISTED
        ),
        case!(
            "GenericTrap",
            |r| generic_trap(r, [-5., -5., -5., 5., 5., 5., 5., -5., -10., -10., -10., 10., 10., 10., 10., -10.], 15.0),
            generic_trap_volume([[-5., -5.], [-5., 5.], [5., 5.], [5., -5.]], [[-10., -10.], [-10., 10.], [10., 10.], [10., -10.]], 30.0),
            EXACT
        ),
        case!(
            "GenericTrap_twisted",
            |r| generic_trap(r, [-5., -5., -5., 5., 5., 5., 5., -5., -10., -8., -8., 10., 10., 8., 8., -10.], 15.0),
            generic_trap_volume([[-5., -5.], [-5., 5.], [5., 5.], [5., -5.]], [[-10., -8.], [-8., 10.], [10., 8.], [8., -10.]], 30.0),
            CURVED
        ),
        case!(
            "Scaled",
            |r| {
                add(r, Solid::orb("o", 10));
                add(r, Solid::scaled("s", "o", 1, 2, 0.5));
            },
            4.0 / 3.0 * PI * 1000.0,
            CURVED
        ),
        case!(
            "Union",
            |r| {
                boxes(r);
                add(r, Solid::union("s", "b1", "b2", at(10.0)));
            },
            8000.0 + 1000.0 - 500.0,
            EXACT
        ),
        case!(
            "Subtraction",
            |r| {
                boxes(r);
                add(r, Solid::subtraction("s", "b1", "b2", at(10.0)));
            },
            8000.0 - 500.0,
            EXACT
        ),
        case!(
            "Intersection",
            |r| {
                boxes(r);
                add(r, Solid::intersection("s", "b1", "b2", at(10.0)));
            },
            500.0,
            EXACT
        ),
        case!("MultiUnion", multi_union, 8500.0, EXACT),
    ]
}

/// Registry holding the case's solid `s`.
fn build(c: &Case) -> Registry {
    let mut r = Registry::new();
    (c.build)(&mut r);
    r
}

fn mesh_of(r: &Registry, s: &str) -> Csg {
    Mesher::new(r).solid(s).unwrap_or_else(|e| panic!("{s}: {e}"))
}

fn approx(a: f64, b: f64, rel: f64) -> bool {
    (a - b).abs() <= rel * b.abs() + 1e-12
}

fn for_cases(f: impl Fn(&Case) -> std::result::Result<(), String>) {
    let errors: Vec<String> = cases().iter().filter_map(|c| f(c).err().map(|e| format!("{}: {e}", c.name))).collect();
    assert!(errors.is_empty(), "{} failures:\n{}", errors.len(), errors.join("\n"));
}

#[test]
fn solid_mesh_volume_analytic() {
    for_cases(|c| {
        let v = mesh_of(&build(c), "s").volume();
        approx(v, c.volume, c.rtol).then_some(()).ok_or(format!("volume {v}, expected {} (rel {})", c.volume, c.rtol))
    });
}

#[test]
fn solid_mesh_volume_positive() {
    // pyg4ometry's test_SolidVolumePositive uses the same solids (with a
    // (5, 5, 5) offset for the booleans) plus a twisted tube
    let mut r = Registry::new();
    k(&mut r, SolidKind::TwistedTubs { twist: ex(0.5), endinnerrad: ex(5.0), endouterrad: ex(10.0), zlen: ex(20.0), phi: ex(1.5 * PI) });
    assert!(mesh_of(&r, "s").volume() > 0.0);
    for op in [solid::BoolOp::Union, solid::BoolOp::Subtraction, solid::BoolOp::Intersection] {
        let mut r = Registry::new();
        boxes(&mut r);
        let p = Placement::new().with_rotation(0, 0, 0, "rad").with_position(5, 5, 5, "mm");
        k(&mut r, SolidKind::Boolean { op, first: "b1".into(), second: "b2".into(), placement: p, first_placement: Placement::new() });
        assert!(mesh_of(&r, "s").volume() > 0.0, "{op:?}");
    }
    for_cases(|c| {
        let v = mesh_of(&build(c), "s").volume();
        (v > 0.0).then_some(()).ok_or(format!("volume {v}"))
    });
}

#[test]
fn solid_mesh_valid() {
    for_cases(|c| {
        let m = Mesh::from_csg(&mesh_of(&build(c), "s"));
        let i = m.info();
        let mut bad = vec![];
        if !i.closed {
            bad.push("not closed");
        }
        if !i.outward {
            bad.push("not outward");
        }
        if i.self_intersect {
            bad.push("self-intersecting");
        }
        // Mesh is a triangle mesh by construction
        bad.is_empty().then_some(()).ok_or(bad.join(", "))
    });
}

// ---------- extents ----------

fn sector(radii: &[f64], sphi: f64, dphi: f64, zs: &[f64]) -> Vec<[f64; 3]> {
    let axes: Vec<f64> = (-4..9).map(|k| k as f64 * PI / 2.0).filter(|p| sphi < *p && *p < sphi + dphi).collect();
    let rmax = radii.iter().cloned().fold(f64::MIN, f64::max);
    let mut pts = vec![];
    for &z in zs {
        for p in [sphi, sphi + dphi] {
            for &r in radii {
                pts.push([r * p.cos(), r * p.sin(), z]);
            }
        }
    }
    for &z in zs {
        for &p in &axes {
            pts.push([rmax * p.cos(), rmax * p.sin(), z]);
        }
    }
    pts
}

fn polygon(n: usize, sphi: f64, dphi: f64, radii: &[f64], zs: &[f64]) -> Vec<[f64; 3]> {
    let mut pts = vec![];
    for &z in zs {
        for k in 0..=n {
            let p = sphi + k as f64 * dphi / n as f64;
            for &r in radii {
                pts.push([r * p.cos(), r * p.sin(), z]);
            }
        }
    }
    pts
}

#[allow(clippy::too_many_arguments)]
fn trap_pts(dz: f64, theta: f64, phi: f64, dy1: f64, dx1: f64, dx2: f64, alp1: f64, dy2: f64, dx3: f64, dx4: f64, alp2: f64) -> Vec<[f64; 3]> {
    let mut pts = vec![];
    for (z, dy, dxl, dxh, alp) in [(-dz, dy1, dx1, dx2, alp1), (dz, dy2, dx3, dx4, alp2)] {
        let (cx, cy, ta) = (z * theta.tan() * phi.cos(), z * theta.tan() * phi.sin(), alp.tan());
        pts.extend([
            [cx - dy * ta - dxl, cy - dy, z],
            [cx - dy * ta + dxl, cy - dy, z],
            [cx + dy * ta - dxh, cy + dy, z],
            [cx + dy * ta + dxh, cy + dy, z],
        ]);
    }
    pts
}

#[allow(clippy::too_many_arguments)]
fn twisted(twist: f64, dz: f64, theta: f64, phi: f64, dy1: f64, dx1: f64, dx2: f64, dy2: f64, dx3: f64, dx4: f64, alp: f64) -> Vec<[f64; 3]> {
    let mut pts = vec![];
    let ta = alp.tan();
    for i in 0..=1000 {
        let t = i as f64 / 1000.0;
        let (z, a) = (-dz + 2.0 * dz * t, twist * (t - 0.5));
        let (dy, dxl, dxh) = (dy1 + t * (dy2 - dy1), dx1 + t * (dx3 - dx1), dx2 + t * (dx4 - dx2));
        let (cx, cy) = (z * theta.tan() * phi.cos(), z * theta.tan() * phi.sin());
        for (x, y) in [(-dy * ta - dxl, -dy), (-dy * ta + dxl, -dy), (dy * ta + dxh, dy), (dy * ta - dxh, dy)] {
            pts.push([x * a.cos() - y * a.sin() + cx, x * a.sin() + y * a.cos() + cy, z]);
        }
    }
    pts
}

fn extent(name: &str) -> Vec<[f64; 3]> {
    let cut_z = 10.0 + 10.0 * 0.7 / 0.71;
    let bb = |lo: [f64; 3], hi: [f64; 3]| vec![lo, hi];
    let hr = 10f64.hypot(10.0 * 0.5f64.tan());
    match name {
        "Box" => bb([-5., -10., -15.], [5., 10., 15.]),
        "Tubs" => bb([-10., -10., -10.], [10., 10., 10.]),
        "Tubs_rmin_phi" => sector(&[5., 10.], 0.2, 1.5 * PI, &[-10., 10.]),
        "CutTubs" | "CutTubs_rmin" => bb([-10., -10., -cut_z], [10., 10., cut_z]),
        "Cons" => bb([-10., -10., -10.], [10., 10., 10.]),
        "Cons_rmin_phi" => sector(&[1., 2., 5., 10.], 0.2, 1.5 * PI, &[-10., 10.]),
        "Para" => trap_pts(15., 0.3, 0.4, 10., 5., 5., 0.2, 10., 5., 5., 0.2),
        "Trd" => bb([-10., -20., -25.], [10., 20., 25.]),
        "Trap" => trap_pts(20., 0.1, 0.2, 5., 4., 6., 0.1, 10., 8., 12., 0.1),
        "Sphere" | "Orb" => bb([-10., -10., -10.], [10., 10., 10.]),
        "Sphere_rmin_phi_theta" => sector(&[5. * 0.3f64.sin(), 10.], 0.2, 1.5 * PI, &[10. * 1.7f64.cos(), 10. * 0.3f64.cos()]),
        "Torus" => bb([-35., -35., -5.], [35., 35., 5.]),
        "Torus_rmin_phi" => sector(&[25., 35.], 0.2, 1.5 * PI, &[-5., 5.]),
        "Polycone" | "GenericPolycone" => bb([-8., -8., 0.], [8., 8., 30.]),
        "Polycone_rmin_phi" => sector(&[2., 3., 5., 8.], 0.2, 1.5 * PI, &[0., 30.]),
        "GenericPolycone_phi" => sector(&[2., 8.], 0.2, 1.5 * PI, &[0., 30.]),
        "Polyhedra" => polygon(6, 0., 2. * PI, &[10. / (PI / 6.).cos()], &[0., 20.]),
        "Polyhedra_rmin_phi" => polygon(6, 0.2, 1.5 * PI, &[2. / (PI / 8.).cos(), 3. / (PI / 8.).cos(), 10. / (PI / 8.).cos()], &[0., 20.]),
        "GenericPolyhedra" => polygon(6, 0., 2. * PI, &[2., 8.], &[0., 30.]),
        "GenericPolyhedra_phi" => polygon(6, 0.2, 1.5 * PI, &[2., 8.], &[0., 30.]),
        "EllipticalTube" | "Ellipsoid" => bb([-10., -5., -15.], [10., 5., 15.]),
        "Ellipsoid_cut" => bb([-10., -5., -5.], [10., 5., 10.]),
        "EllipticalCone" => bb([-15., -7.5, -10.], [15., 7.5, 10.]),
        "Paraboloid" => bb([-10., -10., -10.], [10., 10., 10.]),
        "Hype" | "Hype_inner" => sector(&[hr], 0., 2. * PI, &[-10., 10.]),
        "Tet" | "TessellatedSolid" => bb([0., 0., 0.], [10., 20., 30.]),
        "ExtrudedSolid" => bb([0., 0., -15.], [10., 20., 15.]),
        "TwistedBox" => twisted(0.5, 15., 0., 0., 10., 5., 5., 10., 5., 5., 0.),
        "TwistedTrd" => twisted(0.5, 25., 0., 0., 15., 5., 5., 20., 10., 10., 0.),
        "TwistedTrap" => twisted(0.5, 20., 0.1, 0.2, 5., 4., 6., 10., 8., 12., 0.1),
        "GenericTrap" | "GenericTrap_twisted" => bb([-10., -10., -15.], [10., 10., 15.]),
        "Scaled" => bb([-10., -20., -5.], [10., 20., 5.]),
        "Union" | "MultiUnion" => bb([-10., -10., -10.], [15., 10., 10.]),
        "Subtraction" => bb([-10., -10., -10.], [10., 10., 10.]),
        "Intersection" => bb([5., -5., -5.], [10., 5., 5.]),
        _ => panic!("no extent for {name}"),
    }
}

#[test]
fn solid_mesh_extent_analytic() {
    for_cases(|c| {
        let pts = extent(c.name);
        let scale = pts.iter().flatten().fold(0f64, |m, v| m.max(v.abs()));
        let tol = if c.rtol == EXACT { EXACT } else { CURVED_EXTENT } * scale;
        let (lo, hi) = mesh_of(&build(c), "s").bounding_box().unwrap();
        let (lo, hi) = (lo.to_array(), hi.to_array());
        for a in 0..3 {
            let emin = pts.iter().map(|p| p[a]).fold(f64::MAX, f64::min);
            let emax = pts.iter().map(|p| p[a]).fold(f64::MIN, f64::max);
            if (lo[a] - emin).abs() > tol || (hi[a] - emax).abs() > tol {
                return Err(format!("axis {a}: mesh [{}, {}] expected [{emin}, {emax}] (tol {tol})", lo[a], hi[a]));
            }
        }
        Ok(())
    });
}

// ---------- booleans ----------

const ROT: [f64; 3] = [0.3, -0.5, 0.7];

/// Registry with the case's solid, its volume and the largest vertex
/// distance from the origin.
fn build_with_radius(c: &Case) -> (Registry, f64) {
    let r = build(c);
    let m = Mesh::from_csg(&mesh_of(&r, "s"));
    let radius = m.vertices.iter().map(|v| v.length()).fold(0.0, f64::max);
    (r, radius)
}

fn cube(r: &mut Registry, name: &str, half: f64) -> f64 {
    add(r, Solid::box_(name, 2.0 * half, 2.0 * half, 2.0 * half));
    (2.0 * half).powi(3)
}

fn tra(rot: [f64; 3], pos: [f64; 3]) -> Placement {
    Placement::new().with_rotation(rot[0], rot[1], rot[2], "rad").with_position(pos[0], pos[1], pos[2], "mm")
}

fn bool_volume(r: &mut Registry, name: &str, s: Solid) -> f64 {
    add(r, s);
    mesh_of(r, name).volume()
}

#[test]
fn boolean_intersection_enclosing_box() {
    for_cases(|c| {
        let (mut r, radius) = build_with_radius(c);
        cube(&mut r, "box", radius + 5.0);
        let v = bool_volume(&mut r, "b", Solid::intersection("b", "box", "s", tra(ROT, [0.0; 3])));
        approx(v, c.volume, c.rtol).then_some(()).ok_or(format!("volume {v}, expected {}", c.volume))
    });
}

#[test]
fn boolean_subtraction_from_enclosing_box() {
    for_cases(|c| {
        let (mut r, radius) = build_with_radius(c);
        let bv = cube(&mut r, "box", radius + 5.0);
        let v = bool_volume(&mut r, "b", Solid::subtraction("b", "box", "s", tra(ROT, [0.0; 3])));
        ((v - (bv - c.volume)).abs() <= c.rtol * c.volume).then_some(()).ok_or(format!("volume {v}, expected {}", bv - c.volume))
    });
}

#[test]
fn boolean_union_enclosing_box() {
    for_cases(|c| {
        let (mut r, radius) = build_with_radius(c);
        let bv = cube(&mut r, "box", radius + 5.0);
        let v = bool_volume(&mut r, "b", Solid::union("b", "box", "s", tra(ROT, [0.0; 3])));
        approx(v, bv, IDENTITY).then_some(()).ok_or(format!("volume {v}, expected {bv}"))
    });
}

#[test]
fn boolean_subtraction_disjoint_box() {
    for_cases(|c| {
        let (mut r, radius) = build_with_radius(c);
        cube(&mut r, "box", 5.0);
        let v = bool_volume(&mut r, "b", Solid::subtraction("b", "s", "box", tra(ROT, [radius + 10.0, 0.0, 0.0])));
        approx(v, c.volume, c.rtol).then_some(()).ok_or(format!("volume {v}, expected {}", c.volume))
    });
}

#[test]
fn boolean_inclusion_exclusion() {
    for_cases(|c| {
        let (mut r, radius) = build_with_radius(c);
        let (lo, hi) = mesh_of(&r, "s").bounding_box().unwrap();
        let centre = (lo + hi) * 0.5;
        let bv = cube(&mut r, "box", 2.0 * radius);
        let t = tra([0.4, 0.0, 0.0], [centre.x + 2.0 * radius, centre.y, centre.z]);
        let va = mesh_of(&r, "s").volume();
        let vu = bool_volume(&mut r, "u", Solid::union("u", "s", "box", t.clone()));
        let vi = bool_volume(&mut r, "i", Solid::intersection("i", "s", "box", t.clone()));
        let vs = bool_volume(&mut r, "d", Solid::subtraction("d", "s", "box", t));
        if vi <= 0.0 || vs <= 0.0 {
            return Err(format!("intersection {vi}, subtraction {vs}"));
        }
        if !approx(vu + vi, va + bv, IDENTITY) {
            return Err(format!("union + intersection {} != {}", vu + vi, va + bv));
        }
        if !approx(vs + vi, va, IDENTITY) {
            return Err(format!("subtraction + intersection {} != {va}", vs + vi));
        }
        Ok(())
    });
}
