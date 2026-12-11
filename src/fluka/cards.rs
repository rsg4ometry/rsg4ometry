//! FLUKA run cards (pyg4ometry `FlukaRegistry.addBeam`, `addUsrBin`, ...).
//!
//! Cards that FLUKA expects before the geometry (`DEFAULTS`, `BEAM`,
//! `BEAMPOS`, `GLOBAL`) go to [`FlukaRegistry::pre_cards`], all others to
//! [`FlukaRegistry::cards`] (written after `GEOEND`).

use super::{Card, FlukaMaterial, FlukaRegistry};

/// FLUKA low energy neutron cross sections (FLUKA manual, "available
/// cross sections"): (FLUKA name, Z, identifier 1 (A or a negative
/// natural-composition code), temperature K).
pub const LOW_ENERGY_NEUTRON_DATA: &[(&str, i32, i32, i32)] = &[
    ("HYDROGEN", 1, -2, 296),
    ("HYDROGEN", 1, -3, 296),
    ("HYDROGEN", 1, -5, 296),
    ("HYDROGEN", 1, -2, 87),
    ("HYDROGEN", 1, -5, 4),
    ("HYDROGEN", 1, -5, 430),
    ("HYDROG-1", 1, 1, 296),
    ("HYDROG-1", 1, 11, 296),
    ("HYDROG-1", 1, 31, 296),
    ("HYDROG-1", 1, 1, 87),
    ("DEUTERIU", 1, 2, 296),
    ("DEUTERIU", 1, 32, 296),
    ("DEUTERIU", 1, 2, 87),
    ("LITHIUM", 3, -2, 296),
    ("LITHIUM", 3, -2, 87),
    ("LITHIU-6", 3, 6, 296),
    ("LITHIU-6", 3, 6, 87),
    ("LITHIU-7", 3, 7, 296),
    ("LITHIU-7", 3, 7, 87),
    ("CARBON", 6, -2, 296),
    ("CARBON", 6, -2, 87),
    ("CARBON", 6, -2, 4),
    ("CARBON", 6, -2, 430),
    ("CARBON", 6, -3, 296),
    ("MAGNESIU", 12, -2, 296),
    ("MAGNESIU", 12, -2, 87),
    ("ALUMINUM", 13, 27, 296),
    ("ALUMINUM", 13, 27, 87),
    ("ALUMINUM", 13, 27, 4),
    ("ALUMINUM", 13, 27, 430),
    ("ALUMINUM", 13, 1027, 296),
    ("ALUMINUM", 13, 1027, 87),
    ("ALUMINUM", 13, 1027, 4),
    ("ALUMINUM", 13, 1027, 430),
    ("COPPER", 29, -2, 296),
    ("COPPER", 29, -2, 87),
    ("COPPER", 29, -2, 4),
    ("COPPER", 29, -2, 430),
    ("COPPER", 29, -4, 296),
    ("COPPER", 29, -4, 87),
    ("COPPER", 29, -4, 4),
    ("COPPER", 29, -4, 430),
    ("IRON", 26, -2, 296),
    ("IRON", 26, -2, 87),
    ("IRON", 26, -2, 4),
    ("IRON", 26, -2, 430),
    ("IRON", 26, -4, 296),
    ("IRON", 26, -4, 87),
    ("IRON", 26, -4, 4),
    ("IRON", 26, -4, 430),
    ("IRON", 26, -8, 296),
    ("IRON", 26, -8, 87),
    ("IRON", 26, -8, 4),
    ("GOLD", 79, 197, 296),
    ("GOLD", 79, 197, 87),
    ("GOLD", 79, 1197, 296),
    ("GOLD", 79, 1197, 87),
    ("GOLD", 79, 2197, 296),
    ("LEAD", 82, -2, 296),
    ("LEAD", 82, -2, 87),
    ("LEAD", 82, -4, 296),
    ("LEAD", 82, -4, 87),
    ("208-PB", 82, 208, 296),
    ("IRON", 26, -8, 430),
    ("208-PB", 82, 1208, 296),
];

/// The `LOW-MAT` identifiers (Z, A identifier, temperature) for an element
/// or isotope, as pyg4ometry `multiGroupNeutronCrossSections.findMaterial`:
/// the entry with the mass number, else the natural composition (-2), at
/// the temperature if available, else the first one.
pub fn find_low_energy_neutron_data(z: i32, a: i32, t: i32) -> Option<(i32, i32, i32)> {
    let by_z: Vec<_> = LOW_ENERGY_NEUTRON_DATA.iter().filter(|r| r.1 == z).collect();
    let mut by_a: Vec<_> = by_z.iter().filter(|r| r.2 == a).collect();
    if by_a.is_empty() {
        by_a = by_z.iter().filter(|r| r.2 == -2).collect();
    }
    let r = by_a.iter().find(|r| r.3 == t).or(by_a.first())?;
    Some((r.1, r.2, r.3))
}

fn num(v: f64) -> String {
    format!("{v:?}")
}

fn card(keyword: &str, whats: &[Option<f64>], sdum: Option<&str>) -> Card {
    let mut c = Card::new(keyword);
    for (i, w) in whats.iter().enumerate() {
        c.whats[i] = w.map(num);
    }
    c.sdum = sdum.map(str::to_string);
    c
}

/// `USRBIN` binning (pyg4ometry `addUsrBin` defaults: energy deposition in
/// a 10 x 10 x 10 Cartesian mesh from -1 to 1 cm on unit -21).
#[derive(Clone, Debug, PartialEq)]
pub struct UsrBin {
    pub name: String,
    pub mesh: f64,
    pub particle: String,
    pub lun: f64,
    pub max: [f64; 3],
    pub min: [f64; 3],
    pub nbins: [f64; 3],
}

impl UsrBin {
    pub fn new(name: &str) -> UsrBin {
        UsrBin {
            name: name.into(),
            mesh: 0.0,
            particle: "ENERGY".into(),
            lun: -21.0,
            max: [1.0; 3],
            min: [-1.0; 3],
            nbins: [10.0; 3],
        }
    }
}

/// `USRBDX` boundary crossing estimator (pyg4ometry `addUsrBdx`).
#[derive(Clone, Debug, PartialEq)]
pub struct UsrBdx {
    pub name: String,
    pub binning: i32,
    pub scoring_direction: i32,
    pub scoring_type: i32,
    pub particle: String,
    pub region1: String,
    pub region2: String,
    pub area: f64,
    pub lun: f64,
    pub max_ke: Option<f64>,
    pub min_ke: Option<f64>,
    pub n_ke_bins: Option<f64>,
    pub max_solid_angle: Option<f64>,
    pub min_solid_angle: Option<f64>,
    pub n_solid_angle_bins: Option<f64>,
}

impl FlukaRegistry {
    /// Add a card: before the geometry for `TITLE`, `DEFAULTS`, `GLOBAL`,
    /// `BEAM`, `BEAMPOS`, after it otherwise.
    pub fn add_card(&mut self, c: Card) {
        if matches!(c.keyword.as_str(), "TITLE" | "DEFAULTS" | "GLOBAL" | "BEAM" | "BEAMPOS") {
            self.pre_cards.push(c);
        } else {
            self.cards.push(c);
        }
    }

    /// `DEFAULTS` (pyg4ometry's default set is `EM-CASCA`).
    pub fn add_defaults(&mut self, default: &str) {
        self.add_card(card("DEFAULTS", &[], Some(default)));
    }

    /// `BEAM`: momentum or kinetic energy (GeV), spread, divergence, widths
    /// and particle (pyg4ometry defaults: 0.1, 0, 0.1, 0, -1, ELECTRON).
    #[allow(clippy::too_many_arguments)]
    pub fn add_beam(&mut self, energy: f64, spread: f64, divergence: f64, width_x: f64, width_y: f64, annular: f64, particle: &str) {
        self.add_card(card("BEAM", &[Some(energy), Some(spread), Some(divergence), Some(width_x), Some(width_y), Some(annular)], Some(particle)));
    }

    /// `BEAM` with pyg4ometry's defaults for everything but the energy.
    pub fn add_beam_energy(&mut self, energy: f64, particle: &str) {
        self.add_beam(energy, 0.1, 0.0, 0.1, 0.0, -1.0, particle);
    }

    /// `BEAMPOS`: position (cm) and direction cosines.
    pub fn add_beam_pos(&mut self, x: f64, y: f64, z: f64, xdc: f64, ydc: f64) {
        self.add_card(card("BEAMPOS", &[Some(x), Some(y), Some(z), Some(xdc), Some(ydc)], None));
    }

    /// `LOW-MAT` for one material.
    pub fn add_low_mat(&mut self, material: &str, id1: f64, id2: f64, id3: f64) {
        let mut c = Card::new("LOW-MAT");
        c.whats[0] = Some(material.into());
        c.whats[1] = Some(num(id1));
        c.whats[2] = Some(num(id2));
        c.whats[3] = Some(num(id3));
        self.add_card(c);
    }

    /// `LOW-MAT` for every single-element material with low energy neutron
    /// data (at 296 K); returns the materials without data.
    pub fn add_low_mat_all_materials(&mut self) -> Vec<String> {
        let mut missing = vec![];
        let mats: Vec<_> = self.materials.values().cloned().collect();
        for m in mats {
            if let FlukaMaterial::Element { name, z, atomic_mass, mass_number, .. } = m {
                let a = mass_number.or(atomic_mass).unwrap_or(-2.0).round() as i32;
                match find_low_energy_neutron_data(z.round() as i32, a, 296) {
                    Some((i, j, k)) => self.add_low_mat(&name, i as f64, j as f64, k as f64),
                    None => missing.push(name),
                }
            }
        }
        missing
    }

    /// `LOW-PWXS` (point-wise cross sections) for a range of materials.
    pub fn add_low_pwxs(&mut self, what1: f64, lower: Option<&str>, upper: Option<&str>) {
        let mut c = card("LOW-PWXS", &[Some(what1)], None);
        c.whats[3] = lower.map(str::to_string);
        c.whats[4] = upper.map(str::to_string);
        self.add_card(c);
    }

    /// Two `USRBIN` cards.
    pub fn add_usrbin(&mut self, b: &UsrBin) {
        let mut c1 = card("USRBIN", &[Some(b.mesh), None, Some(b.lun), Some(b.max[0]), Some(b.max[1]), Some(b.max[2])], Some(&b.name));
        c1.whats[1] = Some(b.particle.clone());
        let c2 = card("USRBIN", &[Some(b.min[0]), Some(b.min[1]), Some(b.min[2]), Some(b.nbins[0]), Some(b.nbins[1]), Some(b.nbins[2])], Some("&"));
        self.add_card(c1);
        self.add_card(c2);
    }

    /// Two `USRBDX` cards.
    pub fn add_usrbdx(&mut self, b: &UsrBdx) {
        let mut c1 = Card::new("USRBDX");
        c1.whats = [
            Some(num((b.binning + 10 * b.scoring_direction + 100 * b.scoring_type) as f64)),
            Some(b.particle.clone()),
            Some(num(b.lun)),
            Some(b.region1.clone()),
            Some(b.region2.clone()),
            Some(num(b.area)),
        ];
        c1.sdum = Some(b.name.clone());
        let c2 = card("USRBDX", &[b.max_ke, b.min_ke, b.n_ke_bins, b.max_solid_angle, b.min_solid_angle, b.n_solid_angle_bins], Some("&"));
        self.add_card(c1);
        self.add_card(c2);
    }

    pub fn add_usricall(&mut self) {
        self.add_card(Card::new("USRICALL"));
    }

    pub fn add_usrocall(&mut self) {
        self.add_card(Card::new("USROCALL"));
    }

    /// `USERDUMP` (pyg4ometry defaults: 100, 70, -1).
    pub fn add_usrdump(&mut self, mgdraw: f64, lun: f64, option: f64) {
        self.add_card(card("USERDUMP", &[Some(mgdraw), Some(lun), Some(option)], None));
    }

    /// `RANDOMIZ` (pyg4ometry defaults: unit 1, seed 54217137).
    pub fn add_randomiz(&mut self, lun: f64, seed: f64) {
        self.add_card(card("RANDOMIZ", &[Some(lun), Some(seed)], None));
    }

    /// `START`: number of primaries, time limit, core dump, output per history.
    pub fn add_start(&mut self, primaries: f64, time_limit: Option<f64>, core_dump: Option<f64>, each_history: Option<f64>) {
        self.add_card(card("START", &[Some(primaries), None, time_limit, core_dump, each_history], None));
    }

    /// `PHOTONUC` for materials `low..=high` in steps of `step`.
    pub fn add_photonuc(&mut self, what1: f64, low: &str, high: &str, step: f64, sdum: &str) {
        self.add_range_card("PHOTONUC", [Some(what1), None, None], low, high, step, Some(sdum));
    }

    pub fn add_muphoton(&mut self, what1: f64, low: &str, high: &str, step: f64) {
        self.add_range_card("MUPHOTON", [Some(what1), None, None], low, high, step, None);
    }

    pub fn add_pairbrem(&mut self, what: [f64; 3], low: &str, high: &str, step: f64) {
        self.add_range_card("PAIRBREM", what.map(Some), low, high, step, None);
    }

    /// `DELTARAY` (pyg4ometry's SDUM default: `NOPRINT`).
    pub fn add_deltaray(&mut self, what: [f64; 3], low: &str, high: &str, step: f64, sdum: &str) {
        self.add_range_card("DELTARAY", what.map(Some), low, high, step, Some(sdum));
    }

    /// `IONFLUCT` (pyg4ometry's SDUM default: `PRIM-ION`).
    pub fn add_ionfluct(&mut self, what: [f64; 3], low: &str, high: &str, step: f64, sdum: &str) {
        self.add_range_card("IONFLUCT", what.map(Some), low, high, step, Some(sdum));
    }

    fn add_range_card(&mut self, keyword: &str, what: [Option<f64>; 3], low: &str, high: &str, step: f64, sdum: Option<&str>) {
        let mut c = card(keyword, &what, sdum.filter(|s| !s.is_empty()));
        c.whats[3] = Some(low.into());
        c.whats[4] = Some(high.into());
        c.whats[5] = Some(num(step));
        self.add_card(c);
    }
}
