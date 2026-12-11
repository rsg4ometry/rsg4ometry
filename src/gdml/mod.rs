//! GDML input and output (pyg4ometry `gdml.Reader` / `gdml.Writer`).

mod reader;
mod xml;
mod writer;

pub use reader::{read_file, read_str};
pub use writer::{gmad_tester, write_file, write_gmad_tester, write_string};
