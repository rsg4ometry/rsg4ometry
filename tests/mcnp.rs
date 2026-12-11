use rsg4ometry::math::{v3, Vec3};
use rsg4ometry::{fluka, mcnp};

const DECK: &str = "\
all surfaces
1  1 -7.874 -1          imp:n=1 $ rpp
2  0 -2                 imp:n=1 $ sph
3  2 0.1 -3 4 -5        imp:n=1 $ c/z between planes
4  0 -6                 imp:n=1 $ rcc
5  0 -7                 imp:n=1 $ trc
6  0 -8                 imp:n=1 $ rec
7  0 -9                 imp:n=1 $ ell
8  0 -10                imp:n=1 $ box
9  0 -11                imp:n=1 $ rhp
10 0 -12 -13 14         imp:n=1 $ one sheet cone, planes
11 0 -15                imp:n=1 $ torus
12 0 -16.1 -16.2 -16.3  imp:n=1 $ rcc facets
13 0 -17 #(-18)         imp:n=1 $ complement
14 0 -20 fill=1 (1)     imp:n=1 $ filled
15 0 -21 u=1            imp:n=1 $ inner
16 0 21 u=1             imp:n=1 $ rest of the universe
17 0 -22 trcl=(0 0 300) imp:n=1 $ moved sphere
18 0 -23 -24            imp:n=1 $ gq ∩ sq
19 0 -25                imp:n=1 $ wed
99 0 30                 imp:n=0 $ outside

1  rpp -10 10 -5 5 -2 2
2  s 100 0 0 10
3  c/z 0 100 5
4  pz 90
5  pz 110
6  rcc 200 0 0 0 0 20 5
7  trc 300 0 0 0 0 20 10 2
8  rec 400 0 0 0 0 10 8 0 0 3
9  ell 500 -10 0 500 10 0 15
10 box -600 0 0 10 0 0 0 20 0 0 0 30
11 rhp 0 -200 0 0 0 10 5 0 0
12 kz 300 0.25 -1
13 pz 300
14 pz 280
15 tz 0 0 -300 30 5 5
16 rcc 0 200 0 0 0 10 3
17 so 1000
18 so 990
20 rpp -400 -300 -50 50 -50 50
21 so 10
22 so 5
23 gq 1 1 1 0 0 0 0 0 0 -100
24 sq 0 0 0 0.5 0 0 0 0 0 0
25 wed 0 400 0 10 0 0 0 10 0 0 0 10
30 so 5000

m1 26000 1
m2 1001 2 8016 1
tr1 -350 0 0
";

fn region<'a>(f: &'a fluka::FlukaRegistry, cell: &str) -> &'a str {
    &f.regions.values().find(|r| r.comment.starts_with(&format!("cell {cell} ")) || r.comment == format!("cell {cell}")).unwrap().name
}

fn inside(f: &fluka::FlukaRegistry, cell: &str, p: Vec3) -> bool {
    f.region_contains(region(f, cell), p * 10.0).unwrap()
}

#[test]
fn deck_to_fluka() {
    let m = mcnp::read_str(DECK).unwrap();
    let c = mcnp::to_fluka(&m).unwrap();
    let f = &c.model;
    let cases: &[(&str, Vec3, Vec3)] = &[
        ("1", v3(9.0, 4.0, 1.0), v3(11.0, 0.0, 0.0)),
        ("2", v3(109.0, 0.0, 0.0), v3(111.0, 0.0, 0.0)),
        ("3", v3(4.0, 100.0, 100.0), v3(4.0, 100.0, 111.0)),
        ("4", v3(204.0, 0.0, 19.0), v3(206.0, 0.0, 10.0)),
        ("5", v3(309.0, 0.0, 1.0), v3(303.0, 0.0, 19.0)),
        ("6", v3(407.0, 0.0, 5.0), v3(400.0, 4.0, 5.0)),
        ("7", v3(500.0, 14.0, 0.0), v3(500.0, 0.0, 15.0)),
        ("8", v3(-591.0, 19.0, 29.0), v3(-589.0, 1.0, 1.0)),
        ("9", v3(4.9, -200.0, 5.0), v3(4.9, -197.0, 5.0)),
        ("10", v3(7.0, 0.0, 285.0), v3(8.0, 0.0, 285.0)),
        ("11", v3(34.0, 0.0, -300.0), v3(30.0, 0.0, -294.0)),
        ("12", v3(2.0, 202.0, 5.0), v3(0.0, 204.0, 5.0)),
        ("13", v3(995.0, 0.0, 0.0), v3(0.0, 0.0, 0.0)),
        ("17", v3(0.0, 0.0, 304.0), v3(0.0, 0.0, 6.0)),
        ("18", v3(-1.0, 0.0, 5.0), v3(1.0, 0.0, 5.0)),
        ("19", v3(1.0, 401.0, 5.0), v3(8.0, 408.0, 5.0)),
        ("14>15", v3(-345.0, 0.0, 0.0), v3(-330.0, 0.0, 0.0)),
        ("14>16", v3(-330.0, 0.0, 0.0), v3(-345.0, 0.0, 0.0)),
    ];
    for (cell, a, b) in cases {
        assert!(inside(f, cell, *a), "cell {cell}: {a:?} should be inside");
        assert!(!inside(f, cell, *b), "cell {cell}: {b:?} should be outside");
    }
    // filled universe clipped to the filling cell
    assert!(!inside(f, "14>16", v3(-200.0, 0.0, 0.0)));
    assert_eq!(f.material_of(region(f, "99")), Some("BLCKHOLE"));
    // water-like material from atom fractions, density from atom density
    let mname = f.material_of(region(f, "3")).unwrap();
    match &f.materials[mname] {
        fluka::FlukaMaterial::Compound { density, fractions, .. } => {
            assert_eq!(fractions.len(), 2);
            // 0.1 atoms/b-cm × 6.005 g/mol / 0.6022
            assert!((density - 0.1 * (2.0 * 1.0 + 16.0) / 3.0 / 0.602214076).abs() < 1e-3, "{density}");
        }
        m => panic!("{m:?}"),
    }
}

#[test]
fn write_read_roundtrip() {
    let m = mcnp::read_str(DECK).unwrap();
    let text = mcnp::write_string(&m).unwrap();
    let m2 = mcnp::read_str(&text).unwrap();
    assert_eq!(m.cells.len(), m2.cells.len());
    for (a, b) in m.cells.values().zip(m2.cells.values()) {
        assert_eq!(a.geometry, b.geometry);
        assert_eq!(a.fill, b.fill);
        assert_eq!(a.comment, b.comment);
    }
    for (a, b) in m.surfaces.values().zip(m2.surfaces.values()) {
        assert_eq!(a, b);
    }
}

#[test]
fn deck_to_geant4() {
    let m = mcnp::read_str("\
two boxes
1 1 -7.874 -1 imp:n=1
2 0 -2 1 imp:n=1
3 0 2 imp:n=0

1 rpp -1 1 -1 1 -1 1
2 so 10

m1 26000 1
").unwrap();
    let g = mcnp::to_geant4(&m, &Default::default()).unwrap().model;
    let v = rsg4ometry::analysis::solid_volume(&g, &g.logical_volumes["C1_lv"].solid, Default::default()).unwrap();
    assert!((v - 8000.0).abs() < 1.0, "{v}");
    assert_eq!(g.logical_volumes["C1_lv"].material, "M1_mat");
}

// ------------------------------------------------------------------ tests/mcnp/test_surfaces.py, test_cell.py

/// One cell `-1` bounded by surface 1 (`kind`, `params`) inside a large
/// sphere: the deck must write, read back unchanged and convert, and the
/// cell must hold `inner` and not `outer` (cm).
fn surface_case(kind: &str, params: &[f64], inner: Vec3, outer: Vec3) {
    let mut m = mcnp::McnpModel::new("surface test");
    m.add_surface(mcnp::Surface::new(1, kind, params.to_vec())).unwrap();
    m.add_surface(mcnp::Surface::new(2, "SO", vec![100.0])).unwrap();
    let s = |id: i64| mcnp::Geom::Surface { id, facet: None };
    m.add_cell(mcnp::Cell::new(1, 0, None, mcnp::Geom::And(vec![s(-1), s(-2)]))).unwrap();
    m.add_cell(mcnp::Cell::new(2, 0, None, mcnp::Geom::And(vec![s(1), s(-2)]))).unwrap();
    m.add_cell(mcnp::Cell::new(3, 0, None, s(2))).unwrap();
    let text = mcnp::write_string(&m).unwrap();
    let back = mcnp::read_str(&text).unwrap_or_else(|e| panic!("{kind}: {e}\n{text}"));
    assert_eq!(back.surfaces[&1], m.surfaces[&1], "{kind}: written {text}");
    let f = mcnp::to_fluka(&m).unwrap_or_else(|e| panic!("{kind}: {e}")).model;
    assert!(inside(&f, "1", inner), "{kind}: {inner:?} should be inside");
    assert!(!inside(&f, "1", outer), "{kind}: {outer:?} should be outside");
    assert!(inside(&f, "2", outer), "{kind}: {outer:?} should be in the other cell");
}

macro_rules! surface_cases {
    ($($name:ident: $kind:literal, [$($p:expr),*], $inner:expr, $outer:expr;)*) => {$(
        #[test]
        fn $name() {
            surface_case($kind, &[$($p as f64),*], $inner, $outer);
        }
    )*};
}

// Parameters as in pyg4ometry's tests (cones: t² = 25, lower sheet).
surface_cases! {
    surface_plane: "P", [1.1, 1.2, 1.3, 1.4], v3(0.0, 0.0, 0.0), v3(1.0, 1.0, 1.0);
    surface_plane_x: "PX", [1.1], v3(1.0, 0.0, 0.0), v3(1.2, 0.0, 0.0);
    surface_plane_y: "PY", [1.2], v3(0.0, 1.1, 0.0), v3(0.0, 1.3, 0.0);
    surface_plane_z: "PZ", [1.3], v3(0.0, 0.0, 1.2), v3(0.0, 0.0, 1.4);
    surface_sphere_o: "SO", [1.5], v3(1.4, 0.0, 0.0), v3(1.6, 0.0, 0.0);
    surface_sphere: "S", [1.1, 1.2, 1.3, 1.5], v3(1.1, 1.2, 2.7), v3(1.1, 1.2, 2.9);
    surface_sphere_x: "SX", [1.1, 1.5], v3(2.5, 0.0, 0.0), v3(2.7, 0.0, 0.0);
    surface_sphere_y: "SY", [1.2, 1.5], v3(0.0, 2.6, 0.0), v3(0.0, 2.8, 0.0);
    surface_sphere_z: "SZ", [1.3, 1.5], v3(0.0, 0.0, 2.7), v3(0.0, 0.0, 2.9);
    surface_cylinder_slash_x: "C/X", [1.2, 1.3, 1.5], v3(50.0, 1.2, 2.7), v3(50.0, 1.2, 2.9);
    surface_cylinder_slash_y: "C/Y", [1.1, 1.3, 1.5], v3(1.1, -50.0, 2.7), v3(1.1, -50.0, 2.9);
    surface_cylinder_slash_z: "C/Z", [1.1, 1.2, 1.5], v3(1.1, 2.6, 7.0), v3(1.1, 2.8, 7.0);
    surface_cylinder_x: "CX", [1.5], v3(50.0, 0.0, 1.4), v3(50.0, 0.0, 1.6);
    surface_cylinder_y: "CY", [1.5], v3(1.4, 50.0, 0.0), v3(1.6, 50.0, 0.0);
    surface_cylinder_z: "CZ", [1.5], v3(0.0, 1.4, 50.0), v3(0.0, 1.6, 50.0);
    surface_cone_slash_x: "K/X", [1.1, 1.2, 1.3, 25, -1], v3(0.1, 1.2, 5.9), v3(0.1, 1.2, 6.5);
    surface_cone_slash_y: "K/Y", [1.1, 1.2, 1.3, 25, -1], v3(5.9, 0.2, 1.3), v3(6.5, 0.2, 1.3);
    surface_cone_slash_z: "K/Z", [1.1, 1.2, 1.3, 25, -1], v3(1.1, 5.9, 0.3), v3(1.1, 6.5, 0.3);
    surface_cone_x: "KX", [1.1, 25, -1], v3(0.1, 0.0, 4.9), v3(0.1, 0.0, 5.1);
    surface_cone_y: "KY", [1.2, 25, -1], v3(4.9, 0.2, 0.0), v3(5.1, 0.2, 0.0);
    surface_cone_z: "KZ", [1.3, 25, -1], v3(0.0, 4.9, 0.3), v3(0.0, 5.1, 0.3);
}

/// `test_cell.py`: a cell made of six (here distinct) planes, given at
/// construction or added one by one, writes and reads back.
#[test]
fn cell_add_surfaces() {
    let mut m = mcnp::McnpModel::new("cell test");
    let planes = [("PX", -1.0), ("PX", 1.0), ("PY", -1.0), ("PY", 1.0), ("PZ", -1.0), ("PZ", 1.0)];
    let mut geometry = vec![];
    for (i, (kind, d)) in planes.iter().enumerate() {
        let id = i as i64 + 1;
        m.add_surface(mcnp::Surface::new(id, kind, vec![*d])).unwrap();
        geometry.push(mcnp::Geom::Surface { id: if *d < 0.0 { id } else { -id }, facet: None });
    }
    let mut built = mcnp::Geom::And(vec![]);
    for g in &geometry {
        if let mcnp::Geom::And(v) = &mut built {
            v.push(g.clone());
        }
    }
    assert_eq!(built, mcnp::Geom::And(geometry.clone()));
    m.add_cell(mcnp::Cell::new(1, 0, None, built)).unwrap();
    m.add_cell(mcnp::Cell::new(2, 0, None, mcnp::Geom::Complement(Box::new(mcnp::Geom::And(geometry))))).unwrap();
    let back = mcnp::read_str(&mcnp::write_string(&m).unwrap()).unwrap();
    assert_eq!(back.cells[&1].geometry, m.cells[&1].geometry);
    let mut s = vec![];
    back.cells[&1].geometry.surfaces(&mut s);
    assert_eq!(s, vec![1, 2, 3, 4, 5, 6]);
    let f = mcnp::to_fluka(&m).unwrap().model;
    assert!(inside(&f, "1", v3(0.5, -0.5, 0.9)));
    assert!(inside(&f, "2", v3(0.5, -0.5, 1.1)));
}
