//! GDML `<define>` objects: constants, quantities, variables, expressions,
//! positions, rotations, scales and matrices.

use crate::expr::Expr;

/// Three expressions plus a unit (position, rotation or scale).
#[derive(Clone, Debug, PartialEq, Default)]
pub struct Vector {
    pub x: Expr,
    pub y: Expr,
    pub z: Expr,
    pub unit: String,
}

impl Vector {
    pub fn new(x: impl Into<Expr>, y: impl Into<Expr>, z: impl Into<Expr>, unit: &str) -> Self {
        Vector { x: x.into(), y: y.into(), z: z.into(), unit: unit.to_string() }
    }
    pub fn exprs(&self) -> [&Expr; 3] {
        [&self.x, &self.y, &self.z]
    }
    pub fn exprs_mut(&mut self) -> [&mut Expr; 3] {
        [&mut self.x, &mut self.y, &mut self.z]
    }
}

impl std::ops::Add<&Vector> for &Vector {
    type Output = Vector;
    fn add(self, o: &Vector) -> Vector {
        Vector { x: &self.x + &o.x, y: &self.y + &o.y, z: &self.z + &o.z, unit: self.unit.clone() }
    }
}
impl std::ops::Sub<&Vector> for &Vector {
    type Output = Vector;
    fn sub(self, o: &Vector) -> Vector {
        Vector { x: &self.x - &o.x, y: &self.y - &o.y, z: &self.z - &o.z, unit: self.unit.clone() }
    }
}
impl<T: Into<Expr>> std::ops::Mul<T> for &Vector {
    type Output = Vector;
    fn mul(self, f: T) -> Vector {
        let f = f.into();
        Vector { x: &self.x * &f, y: &self.y * &f, z: &self.z * &f, unit: self.unit.clone() }
    }
}
impl std::ops::Mul<&Vector> for f64 {
    type Output = Vector;
    fn mul(self, v: &Vector) -> Vector {
        v * self
    }
}
impl std::ops::Mul<&Vector> for &Expr {
    type Output = Vector;
    fn mul(self, v: &Vector) -> Vector {
        v * self
    }
}
impl<T: Into<Expr>> std::ops::Div<T> for &Vector {
    type Output = Vector;
    fn div(self, f: T) -> Vector {
        let f = f.into();
        Vector { x: &self.x / &f, y: &self.y / &f, z: &self.z / &f, unit: self.unit.clone() }
    }
}

/// A named define.
#[derive(Clone, Debug, PartialEq)]
pub enum Define {
    Constant(Expr),
    Variable(Expr),
    Expression(Expr),
    Quantity { value: Expr, unit: String, qtype: String },
    Position(Vector),
    Rotation(Vector),
    Scale(Vector),
    /// Matrix with `coldim` columns stored row-major.
    Matrix { coldim: usize, values: Vec<Expr> },
}

impl Define {
    pub fn type_name(&self) -> &'static str {
        match self {
            Define::Constant(_) => "constant",
            Define::Variable(_) => "variable",
            Define::Expression(_) => "expression",
            Define::Quantity { .. } => "quantity",
            Define::Position(_) => "position",
            Define::Rotation(_) => "rotation",
            Define::Scale(_) => "scale",
            Define::Matrix { .. } => "matrix",
        }
    }

    /// All expressions contained in the define.
    pub fn exprs(&self) -> Vec<&Expr> {
        match self {
            Define::Constant(e) | Define::Variable(e) | Define::Expression(e) => vec![e],
            Define::Quantity { value, .. } => vec![value],
            Define::Position(v) | Define::Rotation(v) | Define::Scale(v) => v.exprs().to_vec(),
            Define::Matrix { values, .. } => values.iter().collect(),
        }
    }
    pub fn exprs_mut(&mut self) -> Vec<&mut Expr> {
        match self {
            Define::Constant(e) | Define::Variable(e) | Define::Expression(e) => vec![e],
            Define::Quantity { value, .. } => vec![value],
            Define::Position(v) | Define::Rotation(v) | Define::Scale(v) => v.exprs_mut().into_iter().collect(),
            Define::Matrix { values, .. } => values.iter_mut().collect(),
        }
    }
}

/// Either a reference to a named position/rotation/scale define, or an
/// inline value (optionally named, as GDML allows).
#[derive(Clone, Debug, PartialEq)]
pub enum VecRef {
    Ref(String),
    Inline { name: Option<String>, v: Vector },
}

impl VecRef {
    pub fn inline(x: impl Into<Expr>, y: impl Into<Expr>, z: impl Into<Expr>, unit: &str) -> Self {
        VecRef::Inline { name: None, v: Vector::new(x, y, z, unit) }
    }
}

/// Position / rotation / scale triple used by physical volumes and
/// boolean solids.
#[derive(Clone, Debug, PartialEq, Default)]
pub struct Placement {
    pub position: Option<VecRef>,
    pub rotation: Option<VecRef>,
    pub scale: Option<VecRef>,
}

impl Placement {
    pub fn new() -> Self {
        Self::default()
    }
    pub fn with_position(mut self, x: impl Into<Expr>, y: impl Into<Expr>, z: impl Into<Expr>, unit: &str) -> Self {
        self.position = Some(VecRef::inline(x, y, z, unit));
        self
    }
    pub fn with_rotation(mut self, x: impl Into<Expr>, y: impl Into<Expr>, z: impl Into<Expr>, unit: &str) -> Self {
        self.rotation = Some(VecRef::inline(x, y, z, unit));
        self
    }
    pub fn with_scale(mut self, x: impl Into<Expr>, y: impl Into<Expr>, z: impl Into<Expr>) -> Self {
        self.scale = Some(VecRef::inline(x, y, z, ""));
        self
    }
    pub fn is_identity(&self) -> bool {
        self.position.is_none() && self.rotation.is_none() && self.scale.is_none()
    }
    pub fn refs_mut(&mut self) -> impl Iterator<Item = &mut VecRef> {
        self.position.iter_mut().chain(self.rotation.iter_mut()).chain(self.scale.iter_mut())
    }
    pub fn refs(&self) -> impl Iterator<Item = &VecRef> {
        self.position.iter().chain(self.rotation.iter()).chain(self.scale.iter())
    }
}
