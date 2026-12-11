//! ROOT geometry (TGeo) import.
//!
//! A pure-Rust reader for ROOT files ([`io`]) deserialises the
//! `TGeoManager` stored in a file using the file's own streamer
//! information; [`to_registry`] converts the TGeo volume tree, shapes and
//! materials into a [`Registry`](crate::Registry), as pyg4ometry's
//! `io.ROOTTGeo.Reader` does with PyROOT.

pub mod io;
pub mod tgeo;

pub use tgeo::{read_file, to_registry, RootOptions};
