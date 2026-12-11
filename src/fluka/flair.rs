//! Flair project files (pyg4ometry `fluka.Flair`).

use crate::error::Result;
use std::path::Path;

/// Flair project: the input file, a default run and four geometry plots
/// (Z-X, Z-Y, X-Y and 3D).
const TEMPLATE: &str = "# flair project file
Version: 300
Mode: fluka
Input: _FLUKA_INPUT_FILENAME_
Page: Flair

# Run information
Run: <default>
End

# Plots information
Plot: Red
\tType: Geometry
\tbasisu: 0 0 1
\tbasisv: 1 0 0
\tcoord: Z-X
\textends: _EXTENDS_
\tlayer: Media
\tsubtype: Material
\ttitle: Geometry Z-X
End
Plot: Green
\tType: Geometry
\tbasisu: 0.836516 0.0173376 0.547668
\tbasisv: 0.224144 0.901221 -0.370891
\textends: _EXTENDS_
\tlayer: 3D
\tsubtype: Material
\ttitle: Geometry 3D
End
Plot: Blue
\tType: Geometry
\tbasisu: 0 0 1
\tcoord: Z-Y
\textends: _EXTENDS_
\tlayer: Media
\tsubtype: Material
\ttitle: Geometry Z-Y
End
Plot: Magenta
\tType: Geometry
\tcoord: X-Y
\textends: _EXTENDS_
\tlayer: Media
\tsubtype: Material
\ttitle: Geometry X-Y
End
";

/// A minimal flair project for a FLUKA input file, with geometry plots.
#[derive(Clone, Debug)]
pub struct Flair {
    pub input_file: String,
    /// Extent of the geometry (mm): sets the plot size (default 100 x 75 cm).
    pub extent: Option<(crate::Vec3, crate::Vec3)>,
}

impl Flair {
    pub fn new(input_file: impl AsRef<Path>, extent: Option<(crate::Vec3, crate::Vec3)>) -> Flair {
        Flair { input_file: input_file.as_ref().display().to_string(), extent }
    }

    /// The project file text.
    pub fn project(&self) -> String {
        let extends = match self.extent {
            Some((lo, hi)) => {
                let half = (hi - lo) * 0.05; // half size in cm
                let h = half.x.max(half.y).max(half.z).max(1e-3);
                format!("{} {}", crate::expr::format_f64(h), crate::expr::format_f64(h * 0.75))
            }
            None => "100 75".into(),
        };
        TEMPLATE.replace("_FLUKA_INPUT_FILENAME_", &self.input_file).replace("_EXTENDS_", &extends)
    }

    pub fn write(&self, path: impl AsRef<Path>) -> Result<()> {
        std::fs::write(path, self.project())?;
        Ok(())
    }
}
