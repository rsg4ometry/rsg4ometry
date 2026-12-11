//! Error type used throughout the crate.

use std::fmt;

/// All errors produced by rsg4ometry.
#[derive(Debug, thiserror::Error)]
pub enum Error {
    #[error("I/O error: {0}")]
    Io(#[from] std::io::Error),
    #[error("XML error: {0}")]
    Xml(String),
    #[error("expression error in `{expr}`: {msg}")]
    Expr { expr: String, msg: String },
    #[error("undefined {kind} `{name}`")]
    Undefined { kind: &'static str, name: String },
    #[error("duplicate {kind} name `{name}`")]
    Duplicate { kind: &'static str, name: String },
    #[error("invalid geometry: {0}")]
    Invalid(String),
    #[error("unsupported: {0}")]
    Unsupported(String),
}

impl Error {
    pub fn undefined(kind: &'static str, name: impl fmt::Display) -> Self {
        Error::Undefined { kind, name: name.to_string() }
    }
    pub fn expr(expr: impl fmt::Display, msg: impl fmt::Display) -> Self {
        Error::Expr { expr: expr.to_string(), msg: msg.to_string() }
    }
}

pub type Result<T> = std::result::Result<T, Error>;
