//! Port of pyg4ometry's `tests/gdml/test_Define.py`: define upgrades,
//! expression parsing and evaluation, expression operators and functions,
//! quantities, variables, positions, rotations, scales and matrices.

use rsg4ometry::define::{Define, Vector};
use rsg4ometry::expr::{self, func, Expr};
use rsg4ometry::*;

fn reg() -> Registry {
    Registry::new()
}

/// Constant `name` = `v` in `r`, returned as an expression (as pyg4ometry
/// constants take part in expressions by name).
fn constant(r: &mut Registry, name: &str, v: impl Into<Expr>) -> Expr {
    r.add_constant(name, v).unwrap();
    Expr::from(name)
}

fn ev(r: &Registry, e: impl Into<Expr>) -> f64 {
    r.eval(&e.into()).unwrap()
}

fn ev_vec(r: &Registry, v: &Vector) -> [f64; 3] {
    [ev(r, &v.x), ev(r, &v.y), ev(r, &v.z)]
}

// ---------- upgrades ----------

#[test]
fn upgrade_to_string_expression() {
    let mut r = reg();
    assert_eq!(expr::format_fixed(10.0), "10.000000000000000");
    assert_eq!(r.upgrade_to_string_expression("10+10").unwrap(), "10+10");
    constant(&mut r, "x", 1);
    assert_eq!(r.upgrade_to_string_expression("10*x+10").unwrap(), "10*x+10");
    constant(&mut r, "c", "10");
    assert_eq!(r.upgrade_to_string_expression("c").unwrap(), "c");
    assert!(r.upgrade_to_string_expression("z").is_err());
}

#[test]
fn upgrade_to_vector() {
    let r = reg();
    let v = Vector::new(0, 0, 0, "mm");
    assert_eq!(ev_vec(&r, &v), [0.0; 3]);
    for unit in ["mm", "rad", ""] {
        assert_eq!(r.eval_vector(&Vector::new(0, 0, 0, unit)).unwrap().to_array(), [0.0; 3]);
    }
}

// ---------- expressions ----------

macro_rules! expr_tests {
    ($($name:ident: $e:expr => $v:expr;)*) => {$(
        #[test]
        fn $name() {
            let mut r = reg();
            let xc = constant(&mut r, "xc", $e);
            assert_eq!(ev(&r, &xc), $v);
        }
    )*};
}

expr_tests! {
    expression_int: 1 => 1.0;
    expression_float: 1.2345 => 1.2345;
    expression_scientific1: 1e3 => 1000.0;
    expression_scientific2: 1.2345e3 => 1234.5;
    expression_string_int: "1" => 1.0;
    expression_string_float: "1.2345" => 1.2345;
    expression_string_scientific1: "1E3" => 1000.0;
    expression_string_scientific2: "1.2345E3" => 1234.5;
    expression_operator_add_int_int: "1+2" => 3.0;
    expression_operator_add_int_float: "2.3456+1" => 3.3456;
    expression_operator_add_float_float: "1.2345+2.3456" => 3.5801;
    expression_operator_add_float_int: "1+2.3456" => 3.3456;
    expression_operator_sub_int_int: "1-2" => -1.0;
    expression_operator_sub_int_float: "1-2.3456" => -1.3456000000000001;
    expression_operator_sub_float_int: "2.3456-1" => 1.3456000000000001;
    func_abs: "abs(-1)" => 1.0;
}

// ---------- constants ----------

#[test]
fn constant_set_name() {
    let mut r = reg();
    constant(&mut r, "xc", "1");
    r.add_constant("yc", "2*xc").unwrap();
    r.rename_define("xc", "testName").unwrap();
    assert!(r.defines.contains_key("testName") && !r.defines.contains_key("xc"));
    // users of the constant follow the rename
    assert_eq!(r.defines["yc"], Define::Constant("2*testName".into()));
    assert_eq!(ev(&r, "yc"), 2.0);
}

fn xy(a: &str, b: &str) -> (Registry, Expr, Expr) {
    let mut r = reg();
    let x = constant(&mut r, "xc", a);
    let y = constant(&mut r, "yc", b);
    (r, x, y)
}

#[test]
fn constant_operators() {
    let (r, xc, yc) = xy("1", "2");
    assert_eq!(ev(&r, &xc + &yc), 3.0);
    assert_eq!(ev(&r, &xc + 10), 11.0);
    assert_eq!(ev(&r, 10.0 + &xc), 11.0);
    assert_eq!(ev(&r, &xc - &yc), -1.0);
    assert_eq!(ev(&r, &xc - 10), -9.0);
    assert_eq!(ev(&r, 10.0 - &xc), 9.0);

    let (r, xc, yc) = xy("5", "5");
    assert_eq!(ev(&r, &xc * &yc), 25.0);
    assert_eq!(ev(&r, &xc * 5), 25.0);
    assert_eq!(ev(&r, 5.0 * &xc), 25.0);

    let (r, xc, yc) = xy("5", "10");
    assert_eq!(ev(&r, &xc / &yc), 0.5);
    assert_eq!(ev(&r, &xc / 10), 0.5);
    assert_eq!(ev(&r, 10.0 / &xc), 2.0);
    assert_eq!(ev(&r, -&xc), -5.0);
    // precedence is kept: (xc - yc) * 2, not xc - yc*2
    assert_eq!(ev(&r, (&xc - &yc) * 2), -10.0);
    assert_eq!(ev(&r, -(&xc - &yc)), 5.0);
}

#[test]
fn constant_comparisons() {
    // pyg4ometry compares constants by value
    let mut r = reg();
    let (xc, yc, zc) = (constant(&mut r, "xc", "5"), constant(&mut r, "yc", "5"), constant(&mut r, "zc", "10"));
    let (x, y, z) = (ev(&r, &xc), ev(&r, &yc), ev(&r, &zc));
    assert!(x == y && x != z);
    assert!(x < z && z > x && x <= z && x <= y && z >= x && z >= y);
}

#[test]
fn constant_functions() {
    let mut r = reg();
    let xc = constant(&mut r, "xc", "0.1");
    for (e, v) in [
        (func::sin(&xc), 0.09983341664682815),
        (func::cos(&xc), 0.9950041652780257),
        (func::tan(&xc), 0.10033467208545055),
        (func::exp(&xc), 1.1051709180756477),
        (func::log(&xc), -2.3025850929940455),
        (func::sqrt(&xc), 0.31622776601683794),
        (func::asin(&xc), 0.1001674211615598),
        (func::acos(&xc), 1.4706289056333368),
        (func::atan(&xc), 0.09966865249116204),
    ] {
        assert!((ev(&r, &e) - v).abs() < 1e-14, "{e}");
    }
    assert_eq!(ev(&r, func::log10(&xc)), -1.0);
}

#[test]
fn pow_abs_power_min_max() {
    let mut r = reg();
    let xc = constant(&mut r, "xc", "2");
    assert_eq!(ev(&r, func::pow(&xc, 2)), 4.0);
    let mut r = reg();
    let xc = constant(&mut r, "xc", "-2");
    assert_eq!(ev(&r, func::abs(&xc)), 2.0);
    assert_eq!(ev(&r, xc.pow(2)), 4.0);
    assert_eq!(ev(&r, "xc^2"), 4.0);
    let mut r = reg();
    let (a, b) = (constant(&mut r, "a", "-2"), constant(&mut r, "b", "2"));
    assert_eq!(ev(&r, func::min(&a, &b)), -2.0);
    assert_eq!(ev(&r, func::max(&a, &b)), 2.0);
}

// ---------- quantity, variable, expression ----------

#[test]
fn quantity() {
    let mut r = reg();
    r.add_quantity("xq", "0.1", "kg", "mass").unwrap();
    // Geant4 internal mass unit: MeV/c^2. pyg4ometry's 6.241506363094027e23
    // uses CLHEP's old e_SI = 1.60217733e-19 C; Geant4 (and rsg4ometry)
    // now use the 2019 SI value 1.602176634e-19 C.
    let v = ev(&r, "xq");
    assert!((v / 6.241506363094027e23 - 1.0).abs() < 1e-6, "{v}");
    assert!((v / (0.1 * 1e6 / 1.602176634e-19) - 1.0).abs() < 1e-12, "{v}");
}

#[test]
fn variable_and_expression() {
    let mut r = reg();
    r.add_variable("xv", "0.1").unwrap();
    assert_eq!(ev(&r, "xv"), 0.1);
    r.add_expression("xe", "0.1").unwrap();
    assert_eq!(ev(&r, "xe"), 0.1);
    assert_eq!(r.defines["xv"].type_name(), "variable");
    assert_eq!(r.defines["xe"].type_name(), "expression");
}

// ---------- positions ----------

fn position(r: &mut Registry, name: &str, x: impl Into<Expr>, y: impl Into<Expr>, z: impl Into<Expr>) -> Vector {
    let v = Vector::new(x, y, z, "mm");
    r.add_define(name, Define::Position(v.clone())).unwrap();
    v
}

#[test]
fn position_set_name_and_get_item() {
    let mut r = reg();
    let v = position(&mut r, "p", "1", "2", "3");
    r.rename_define("p", "newName").unwrap();
    assert!(r.defines.contains_key("newName"));
    assert_eq!(v.exprs().iter().map(|e| ev(&r, *e)).collect::<Vec<_>>(), [1.0, 2.0, 3.0]);
    assert_eq!(v.exprs().len(), 3);
}

#[test]
fn position_constructors() {
    let mut r = reg();
    let p = |r: &mut Registry, x: Expr, y: Expr, z: Expr| {
        let v = position(r, "p", x, y, z);
        ev_vec(r, &v)
    };
    let all = |r: &mut Registry, xs: [Expr; 3]| {
        let [x, y, z] = xs;
        let v = p(r, x, y, z);
        r.defines.shift_remove("p");
        v
    };
    assert_eq!(all(&mut r, ["1".into(), "2".into(), "3".into()]), [1.0, 2.0, 3.0]);
    assert_eq!(all(&mut r, ["1".into(), "2".into(), 3.into()]), [1.0, 2.0, 3.0]);
    assert_eq!(all(&mut r, ["1".into(), 2.into(), "3".into()]), [1.0, 2.0, 3.0]);
    assert_eq!(all(&mut r, [1.into(), "2".into(), "3".into()]), [1.0, 2.0, 3.0]);
    for (i, val) in ["1", "2", "3"].iter().enumerate() {
        let name = format!("xc{i}");
        let xc = constant(&mut r, &name, *val);
        let mut xs: [Expr; 3] = ["1".into(), "2".into(), "3".into()];
        xs[i] = xc;
        assert_eq!(all(&mut r, xs.clone()), [1.0, 2.0, 3.0]);
        // constant referenced by name in a string
        xs[i] = Expr::from(name.as_str());
        assert_eq!(all(&mut r, xs), [1.0, 2.0, 3.0]);
    }
    // no unit
    let v = Vector::new("1", "2", "3", "");
    assert_eq!(r.eval_vector(&v).unwrap().to_array(), [1.0, 2.0, 3.0]);
}

#[test]
fn position_operators() {
    let mut r = reg();
    let v1 = position(&mut r, "v1", "1", "2", "3");
    let v2 = position(&mut r, "v2", "11", "12", "13");
    assert_eq!(ev_vec(&r, &(&v1 + &v2)), [12.0, 14.0, 16.0]);
    assert_eq!(ev_vec(&r, &(&v2 - &v1)), [10.0, 10.0, 10.0]);
    assert_eq!(ev_vec(&r, &(10.0 * &v1)), [10.0, 20.0, 30.0]);
    assert_eq!(ev_vec(&r, &(&v1 * 10.0)), [10.0, 20.0, 30.0]);
    let x = constant(&mut r, "x", "1.5");
    assert_eq!(ev_vec(&r, &(&x * &v1)), [1.5, 3.0, 4.5]);
    assert_eq!(ev_vec(&r, &(&v1 * &x)), [1.5, 3.0, 4.5]);
    assert_eq!(ev_vec(&r, &(&v1 / 10)), [0.1, 0.2, 0.3]);
    let x10 = constant(&mut r, "x10", "10.0");
    assert_eq!(ev_vec(&r, &(&v1 / &x10)), [0.1, 0.2, 0.3]);
}

// ---------- rotation, scale ----------

#[test]
fn rotation_and_scale() {
    let mut r = reg();
    r.add_rotation("r1", 1, 2, 3, "rad").unwrap();
    r.add_rotation("r2", 1, 2, 3, "deg").unwrap();
    r.add_rotation("r3", 1, 2, 3, "").unwrap();
    let v = |r: &Registry, n: &str| match &r.defines[n] {
        Define::Rotation(v) | Define::Scale(v) => r.eval_vector(v).unwrap().to_array(),
        _ => panic!(),
    };
    assert_eq!(v(&r, "r1"), [1.0, 2.0, 3.0]);
    let d = std::f64::consts::PI / 180.0;
    let r2 = v(&r, "r2");
    assert!((r2[0] - d).abs() < 1e-15 && (r2[2] - 3.0 * d).abs() < 1e-15);
    assert_eq!(v(&r, "r3"), [1.0, 2.0, 3.0]);
    r.add_scale("s1", 1, 2, 3).unwrap();
    assert_eq!(v(&r, "s1"), [1.0, 2.0, 3.0]);
    // repr
    assert!(format!("{:?}", r.defines["r1"]).contains("Rotation"));
}

// ---------- matrix ----------

fn matrix(r: &mut Registry, coldim: usize) {
    r.add_matrix("mat", coldim, (1..=10).map(Expr::from).collect()).unwrap();
}

#[test]
fn matrix_1x10() {
    let mut r = reg();
    matrix(&mut r, 1);
    let Define::Matrix { values, .. } = &r.defines["mat"] else { panic!() };
    assert_eq!(values.iter().map(|e| ev(&r, e)).collect::<Vec<_>>(), (1..=10).map(f64::from).collect::<Vec<_>>());
    assert_eq!(ev(&r, r.matrix_element("mat", &[9]).unwrap()), 10.0);
}

#[test]
fn matrix_2x5() {
    let mut r = reg();
    matrix(&mut r, 2);
    // pyg4ometry's Matrix(coldim=2) has 5 rows of 2
    assert_eq!(ev(&r, r.matrix_element("mat", &[0, 1]).unwrap()), 2.0);
    assert_eq!(ev(&r, r.matrix_element("mat", &[2, 0]).unwrap()), 5.0);
    let e = r.matrix_element("mat", &[0, 0]).unwrap();
    assert_eq!(e.as_str(), "mat[1,1]");
    assert!(r.matrix_element("mat", &[5, 0]).is_err());
    assert!(r.matrix_element("mat", &[0, 2]).is_err());
    assert!(format!("{:?}", r.defines["mat"]).contains("Matrix"));
}
