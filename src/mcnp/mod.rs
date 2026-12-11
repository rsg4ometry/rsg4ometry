//! MCNP geometry and materials (pyg4ometry `mcnp`).
//!
//! * [`read_file`] / [`read_str`]: MCNP input decks (title, cell, surface
//!   and data blocks; comments, `$` comments, `&` and 5-blank
//!   continuations, `LIKE n BUT`, repeat notation `nR nI nJ nM`).
//! * [`write_file`] / [`write_string`]: MCNP input decks.
//! * [`to_fluka`] / [`from_fluka`]: conversion to and from the FLUKA
//!   model (surfaces and macrobodies ↔ bodies, cells ↔ regions, `U`/`FILL`
//!   /`TRCL` flattened).
//! * [`to_geant4`] / [`from_geant4`]: conversion to and from a Geant4
//!   registry (through FLUKA).
//!
//! Lengths in the model are kept in MCNP units (cm), as in the file.
//! Surfaces and macrobodies supported: `P PX PY PZ SO S SX SY SZ C/X C/Y
//! C/Z CX CY CZ K/X K/Y K/Z KX KY KZ SQ GQ TX TY TZ BOX RPP SPH RCC RHP HEX
//! REC TRC ELL WED ARB` (and macrobody facets `n.k` of RPP, BOX, RCC, REC,
//! TRC, RHP/HEX).

mod convert;
mod reader;
mod writer;

pub use convert::{from_fluka, from_geant4, to_fluka, to_geant4};
pub use reader::{expand_numbers, parse_geometry, read_file, read_str};
pub use writer::{write_file, write_string};

use crate::error::{Error, Result};
use crate::math::{v3, Affine, Mat3};
use indexmap::IndexMap;

/// Cell geometry expression.
#[derive(Clone, Debug, PartialEq)]
pub enum Geom {
    /// Signed surface number (`-n`: negative sense), optional macrobody
    /// facet (`n.k`).
    Surface { id: i64, facet: Option<u8> },
    /// `#n`: complement of cell `n`.
    CellComplement(i64),
    /// `#( ... )`
    Complement(Box<Geom>),
    /// Juxtaposition.
    And(Vec<Geom>),
    /// `:`
    Or(Vec<Geom>),
}

impl Geom {
    /// MCNP text of the expression.
    pub fn to_mcnp(&self) -> String {
        self.fmt(0)
    }

    fn fmt(&self, parent: u8) -> String {
        match self {
            Geom::Surface { id, facet } => match facet {
                Some(k) => format!("{id}.{k}"),
                None => id.to_string(),
            },
            Geom::CellComplement(n) => format!("#{n}"),
            Geom::Complement(g) => format!("#({})", g.fmt(0)),
            Geom::And(v) => {
                let s = v.iter().map(|g| g.fmt(2)).collect::<Vec<_>>().join(" ");
                if parent > 2 { format!("({s})") } else { s }
            }
            Geom::Or(v) => {
                let s = v.iter().map(|g| g.fmt(1)).collect::<Vec<_>>().join(":");
                if parent >= 1 { format!("({s})") } else { s }
            }
        }
    }

    /// Surfaces referenced (absolute numbers).
    pub fn surfaces(&self, out: &mut Vec<i64>) {
        match self {
            Geom::Surface { id, .. } => out.push(id.abs()),
            Geom::CellComplement(_) => {}
            Geom::Complement(g) => g.surfaces(out),
            Geom::And(v) | Geom::Or(v) => v.iter().for_each(|g| g.surfaces(out)),
        }
    }
}

/// A transformation given by number (`TRn`) or inline (`(...)`).
#[derive(Clone, Debug, PartialEq)]
pub enum TrSpec {
    Ref(i64),
    /// Values as on a `TR` card; `degrees` for the `*` form.
    Inline { values: Vec<f64>, degrees: bool },
}

/// `FILL=u (tr)`.
#[derive(Clone, Debug, PartialEq)]
pub struct Fill {
    pub universe: i64,
    pub transform: Option<TrSpec>,
}

/// A cell card.
#[derive(Clone, Debug, PartialEq)]
pub struct Cell {
    pub number: i64,
    /// Material number (0 = void).
    pub material: i64,
    /// Density: > 0 atoms/barn-cm, < 0 g/cm3.
    pub density: Option<f64>,
    pub geometry: Geom,
    pub universe: Option<i64>,
    pub fill: Option<Fill>,
    pub trcl: Option<TrSpec>,
    pub lat: Option<i64>,
    /// Neutron (or first given) importance.
    pub importance: Option<f64>,
    /// Other parameters, verbatim (keyword, value).
    pub params: Vec<(String, String)>,
    pub comment: String,
}

impl Cell {
    pub fn new(number: i64, material: i64, density: Option<f64>, geometry: Geom) -> Cell {
        Cell {
            number,
            material,
            density,
            geometry,
            universe: None,
            fill: None,
            trcl: None,
            lat: None,
            importance: None,
            params: Vec::new(),
            comment: String::new(),
        }
    }
}

/// A surface or macrobody card (parameters in cm).
#[derive(Clone, Debug, PartialEq)]
pub struct Surface {
    pub number: i64,
    /// `TRn` applied to the surface.
    pub transform: Option<i64>,
    /// Mnemonic, upper case (`PX`, `C/Z`, `RPP`, ...).
    pub kind: String,
    pub params: Vec<f64>,
    /// `*` (reflecting) or `+` (white) boundary prefix.
    pub boundary: Option<char>,
    pub comment: String,
}

impl Surface {
    pub fn new(number: i64, kind: &str, params: Vec<f64>) -> Surface {
        Surface { number, transform: None, kind: kind.to_ascii_uppercase(), params, boundary: None, comment: String::new() }
    }
}

/// A `TRn` card (displacement in cm).
#[derive(Clone, Debug, PartialEq)]
pub struct Transform {
    pub number: i64,
    pub values: Vec<f64>,
    pub degrees: bool,
}

impl Transform {
    /// Auxiliary → main coordinates, in mm.
    pub fn to_affine(&self) -> Result<Affine> {
        tr_affine(&self.values, self.degrees)
    }
}

/// Affine (mm) of `TR` card values `o1 o2 o3 [xx' yx' zx' xy' yy' zy' xz'
/// yz' zz'] [m]`: the transform from auxiliary to main coordinates.
pub fn tr_affine(values: &[f64], degrees: bool) -> Result<Affine> {
    if values.len() < 3 {
        return Err(Error::Invalid(format!("transformation needs a displacement, got {values:?}")));
    }
    let o = v3(values[0], values[1], values[2]) * 10.0;
    let rest = &values[3..];
    let (rot, m) = match rest.len() {
        0 => (None, 1.0),
        1 => (None, rest[0]),
        6 | 7 => (Some(&rest[..6]), rest.get(6).copied().unwrap_or(1.0)),
        9 | 10 => (Some(&rest[..9]), rest.get(9).copied().unwrap_or(1.0)),
        n => return Err(Error::Unsupported(format!("transformation with {n} rotation entries"))),
    };
    let m3 = match rot {
        None => Mat3::IDENTITY,
        Some(r) => {
            let c = |x: f64| if degrees { (x * std::f64::consts::PI / 180.0).cos() } else { x };
            let x = v3(c(r[0]), c(r[1]), c(r[2]));
            let y = v3(c(r[3]), c(r[4]), c(r[5]));
            // Gram-Schmidt (MCNP tolerates slightly non-orthogonal input)
            let x = x.normalized();
            let y = (y - x * x.dot(y)).normalized();
            let mut z = x.cross(y);
            if r.len() == 9 {
                let zg = v3(c(r[6]), c(r[7]), c(r[8]));
                if zg.dot(z) < 0.0 {
                    z = -z;
                }
            }
            Mat3::from_cols(x, y, z)
        }
    };
    if m < 0.0 {
        // displacement is the main origin in auxiliary coordinates
        Ok(Affine::new(m3, m3 * (-o)))
    } else {
        Ok(Affine::new(m3, o))
    }
}

/// Inverse of [`tr_affine`] for a rigid transform: `TR` values (cm).
pub fn affine_tr(a: &Affine) -> Vec<f64> {
    let t = a.t * 0.1;
    let m = a.m;
    let mut v = vec![t.x, t.y, t.z];
    if !m.is_identity(1e-12) {
        for c in 0..3 {
            let col = m.col(c);
            v.extend([col.x, col.y, col.z]);
        }
    }
    v
}

/// An `Mn` card.
#[derive(Clone, Debug, PartialEq, Default)]
pub struct Material {
    pub number: i64,
    /// (ZAID, fraction): > 0 atomic, < 0 mass fractions.
    pub components: Vec<(String, f64)>,
    /// Keywords such as `nlib=70c`, verbatim.
    pub keywords: Vec<String>,
    pub comment: String,
}

/// Z and A (0 = natural) of a ZAID such as `26000`, `92235.70c`.
pub fn parse_zaid(zaid: &str) -> Result<(u32, u32)> {
    let base = zaid.split('.').next().unwrap_or("");
    let n: u64 = base.parse().map_err(|_| Error::Invalid(format!("bad ZAID `{zaid}`")))?;
    let z = (n / 1000) as u32;
    let mut a = (n % 1000) as u32;
    // metastable states are encoded as A + 300 + 100 m (m = 1..4)
    if a > 300 && z > 0
        && let Some(m) = (1..=4).find(|m| a >= 300 + 100 * m && (z..=3 * z + 10).contains(&(a - 300 - 100 * m))) {
            a -= 300 + 100 * m;
        }
    if z == 0 {
        return Err(Error::Invalid(format!("bad ZAID `{zaid}`")));
    }
    Ok((z, a))
}

/// An MCNP input deck.
#[derive(Clone, Debug, Default)]
pub struct McnpModel {
    pub title: String,
    pub cells: IndexMap<i64, Cell>,
    pub surfaces: IndexMap<i64, Surface>,
    pub transforms: IndexMap<i64, Transform>,
    pub materials: IndexMap<i64, Material>,
    /// Data cards not interpreted (`MODE`, `SDEF`, tallies, ...).
    pub data_cards: Vec<String>,
}

impl McnpModel {
    pub fn new(title: &str) -> McnpModel {
        McnpModel { title: title.into(), ..Default::default() }
    }

    pub fn add_cell(&mut self, c: Cell) -> Result<()> {
        if self.cells.contains_key(&c.number) {
            return Err(Error::Duplicate { kind: "cell", name: c.number.to_string() });
        }
        self.cells.insert(c.number, c);
        Ok(())
    }

    pub fn add_surface(&mut self, s: Surface) -> Result<()> {
        if self.surfaces.contains_key(&s.number) {
            return Err(Error::Duplicate { kind: "surface", name: s.number.to_string() });
        }
        self.surfaces.insert(s.number, s);
        Ok(())
    }

    /// Resolve a transformation reference to an affine (mm).
    pub fn transform(&self, t: &TrSpec) -> Result<Affine> {
        match t {
            TrSpec::Ref(n) => self.transforms.get(n).ok_or_else(|| Error::undefined("transformation", format!("TR{n}")))?.to_affine(),
            TrSpec::Inline { values, degrees } => {
                if values.len() == 1 {
                    let n = values[0] as i64;
                    return self.transform(&TrSpec::Ref(n));
                }
                tr_affine(values, *degrees)
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tr_rotation() {
        // x' along y, y' along -x: 90° about z
        let a = tr_affine(&[1.0, 2.0, 3.0, 0.0, 1.0, 0.0, -1.0, 0.0, 0.0, 0.0, 0.0, 1.0], false).unwrap();
        let p = a.apply(v3(10.0, 0.0, 0.0));
        assert!((p - v3(10.0, 30.0, 30.0)).length() < 1e-9, "{p:?}");
        let b = tr_affine(&[0.0, 0.0, 0.0, 90.0, 0.0, 90.0, 180.0, 90.0, 90.0, 90.0, 90.0, 0.0], true).unwrap();
        assert!((b.apply(v3(1.0, 0.0, 0.0)) - v3(0.0, 1.0, 0.0)).length() < 1e-9);
        let back = tr_affine(&affine_tr(&a), false).unwrap();
        assert!((back.apply(v3(1.0, 2.0, 3.0)) - a.apply(v3(1.0, 2.0, 3.0))).length() < 1e-9);
    }

    #[test]
    fn zaid() {
        assert_eq!(parse_zaid("26000").unwrap(), (26, 0));
        assert_eq!(parse_zaid("92235.70c").unwrap(), (92, 235));
        assert_eq!(parse_zaid("1001.80c").unwrap(), (1, 1));
    }
}
