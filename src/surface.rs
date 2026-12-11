//! Optical surfaces, skin surfaces and border surfaces.

use crate::expr::Expr;

#[derive(Clone, Debug, PartialEq)]
pub struct OpticalSurface {
    pub name: String,
    pub model: String,
    pub finish: String,
    pub surface_type: String,
    pub value: Expr,
    /// (property name, define reference)
    pub properties: Vec<(String, String)>,
}

impl OpticalSurface {
    pub fn new(name: &str, model: &str, finish: &str, surface_type: &str, value: impl Into<Expr>) -> Self {
        OpticalSurface {
            name: name.into(),
            model: model.into(),
            finish: finish.into(),
            surface_type: surface_type.into(),
            value: value.into(),
            properties: Vec::new(),
        }
    }
}

/// Surface attached to all boundaries of a logical volume.
#[derive(Clone, Debug, PartialEq)]
pub struct SkinSurface {
    pub name: String,
    pub surface_property: String,
    pub volume: String,
}

/// Surface between two physical volumes (ordered).
#[derive(Clone, Debug, PartialEq)]
pub struct BorderSurface {
    pub name: String,
    pub surface_property: String,
    pub pv1: String,
    pub pv2: String,
}
