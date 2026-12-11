//! Subset of the Geant4 NIST database: all elements (Z = 1..98) with
//! their mean molar masses and the densities of the `G4_{symbol}` elemental
//! materials, plus densities of commonly used `G4_` compound materials.
//!
//! Material compositions are not needed for GDML: Geant4 resolves any
//! `G4_` name itself. Densities are used for mass computations.

/// (Z, symbol, name, A [g/mole], density of `G4_{symbol}` [g/cm3])
pub const ELEMENTS: &[(u32, &str, &str, f64, f64)] = &[
    (1, "H", "Hydrogen", 1.00794, 8.3748e-05),
    (2, "He", "Helium", 4.002602, 0.000166322),
    (3, "Li", "Lithium", 6.941, 0.534),
    (4, "Be", "Beryllium", 9.012182, 1.848),
    (5, "B", "Boron", 10.811, 2.37),
    (6, "C", "Carbon", 12.0107, 2.0),
    (7, "N", "Nitrogen", 14.0067, 0.0011652),
    (8, "O", "Oxygen", 15.9994, 0.00133151),
    (9, "F", "Fluorine", 18.9984032, 0.00158029),
    (10, "Ne", "Neon", 20.1797, 0.000838505),
    (11, "Na", "Sodium", 22.98977, 0.971),
    (12, "Mg", "Magnesium", 24.305, 1.74),
    (13, "Al", "Aluminium", 26.981538, 2.699),
    (14, "Si", "Silicon", 28.0855, 2.33),
    (15, "P", "Phosphorus", 30.973761, 2.2),
    (16, "S", "Sulfur", 32.065, 2.0),
    (17, "Cl", "Chlorine", 35.453, 0.00299473),
    (18, "Ar", "Argon", 39.948, 0.00166201),
    (19, "K", "Potassium", 39.0983, 0.862),
    (20, "Ca", "Calcium", 40.078, 1.55),
    (21, "Sc", "Scandium", 44.95591, 2.989),
    (22, "Ti", "Titanium", 47.867, 4.54),
    (23, "V", "Vanadium", 50.9415, 6.11),
    (24, "Cr", "Chromium", 51.9961, 7.18),
    (25, "Mn", "Manganese", 54.938049, 7.44),
    (26, "Fe", "Iron", 55.845, 7.874),
    (27, "Co", "Cobalt", 58.9332, 8.9),
    (28, "Ni", "Nickel", 58.6934, 8.902),
    (29, "Cu", "Copper", 63.546, 8.96),
    (30, "Zn", "Zinc", 65.39, 7.133),
    (31, "Ga", "Gallium", 69.723, 5.904),
    (32, "Ge", "Germanium", 72.64, 5.323),
    (33, "As", "Arsenic", 74.9216, 5.73),
    (34, "Se", "Selenium", 78.96, 4.5),
    (35, "Br", "Bromine", 79.904, 0.0070721),
    (36, "Kr", "Krypton", 83.8, 0.00347832),
    (37, "Rb", "Rubidium", 85.4678, 1.532),
    (38, "Sr", "Strontium", 87.62, 2.54),
    (39, "Y", "Yttrium", 88.90585, 4.469),
    (40, "Zr", "Zirconium", 91.224, 6.506),
    (41, "Nb", "Niobium", 92.90638, 8.57),
    (42, "Mo", "Molybdenum", 95.94, 10.22),
    (43, "Tc", "Technetium", 97.907216, 11.5),
    (44, "Ru", "Ruthenium", 101.07, 12.41),
    (45, "Rh", "Rhodium", 102.9055, 12.41),
    (46, "Pd", "Palladium", 106.42, 12.02),
    (47, "Ag", "Silver", 107.8682, 10.5),
    (48, "Cd", "Cadmium", 112.411, 8.65),
    (49, "In", "Indium", 114.818, 7.31),
    (50, "Sn", "Tin", 118.71, 7.31),
    (51, "Sb", "Antimony", 121.76, 6.691),
    (52, "Te", "Tellurium", 127.6, 6.24),
    (53, "I", "Iodine", 126.90447, 4.93),
    (54, "Xe", "Xenon", 131.293, 0.00548536),
    (55, "Cs", "Caesium", 132.90545, 1.873),
    (56, "Ba", "Barium", 137.327, 3.5),
    (57, "La", "Lanthanum", 138.9055, 6.154),
    (58, "Ce", "Cerium", 140.116, 6.657),
    (59, "Pr", "Praseodymium", 140.90765, 6.71),
    (60, "Nd", "Neodymium", 144.24, 6.9),
    (61, "Pm", "Promethium", 144.912744, 7.22),
    (62, "Sm", "Samarium", 150.36, 7.46),
    (63, "Eu", "Europium", 151.964, 5.243),
    (64, "Gd", "Gadolinium", 157.25, 7.9004),
    (65, "Tb", "Terbium", 158.92534, 8.229),
    (66, "Dy", "Dysprosium", 162.5, 8.55),
    (67, "Ho", "Holmium", 164.93032, 8.795),
    (68, "Er", "Erbium", 167.259, 9.066),
    (69, "Tm", "Thulium", 168.93421, 9.321),
    (70, "Yb", "Ytterbium", 173.04, 6.73),
    (71, "Lu", "Lutetium", 174.967, 9.84),
    (72, "Hf", "Hafnium", 178.49, 13.31),
    (73, "Ta", "Tantalum", 180.9479, 16.654),
    (74, "W", "Tungsten", 183.84, 19.3),
    (75, "Re", "Rhenium", 186.207, 21.02),
    (76, "Os", "Osmium", 190.23, 22.57),
    (77, "Ir", "Iridium", 192.217, 22.42),
    (78, "Pt", "Platinum", 195.078, 21.45),
    (79, "Au", "Gold", 196.96655, 19.32),
    (80, "Hg", "Mercury", 200.59, 13.546),
    (81, "Tl", "Thallium", 204.3833, 11.72),
    (82, "Pb", "Lead", 207.2, 11.35),
    (83, "Bi", "Bismuth", 208.98038, 9.747),
    (84, "Po", "Polonium", 208.982416, 9.32),
    (85, "At", "Astatine", 209.987131, 9.32),
    (86, "Rn", "Radon", 222.01757, 0.00900662),
    (87, "Fr", "Francium", 223.019731, 1.0),
    (88, "Ra", "Radium", 226.025403, 5.0),
    (89, "Ac", "Actinium", 227.027747, 10.07),
    (90, "Th", "Thorium", 232.0381, 11.72),
    (91, "Pa", "Protactinium", 231.03588, 15.37),
    (92, "U", "Uranium", 238.02891, 18.95),
    (93, "Np", "Neptunium", 237.048167, 20.25),
    (94, "Pu", "Plutonium", 244.064198, 19.84),
    (95, "Am", "Americium", 243.061373, 13.67),
    (96, "Cm", "Curium", 247.070347, 13.51),
    (97, "Bk", "Berkelium", 247.070299, 14.0),
    (98, "Cf", "Californium", 251.07958, 10.0),
];

/// Densities (g/cm3) of frequently used NIST compound materials.
pub const COMPOUNDS: &[(&str, f64)] = &[
    ("G4_Galactic", 1e-25),
    ("G4_AIR", 0.00120479),
    ("G4_WATER", 1.0),
    ("G4_WATER_VAPOR", 0.000756182),
    ("G4_STAINLESS-STEEL", 8.0),
    ("G4_CONCRETE", 2.3),
    ("G4_BRASS", 8.52),
    ("G4_BRONZE", 8.82),
    ("G4_GLASS_PLATE", 2.4),
    ("G4_GLASS_LEAD", 6.22),
    ("G4_PYREX_GLASS", 2.23),
    ("G4_SILICON_DIOXIDE", 2.32),
    ("G4_KAPTON", 1.42),
    ("G4_MYLAR", 1.4),
    ("G4_POLYETHYLENE", 0.94),
    ("G4_POLYSTYRENE", 1.06),
    ("G4_POLYPROPYLENE", 0.9),
    ("G4_PLEXIGLASS", 1.19),
    ("G4_TEFLON", 2.2),
    ("G4_NYLON-6-6", 1.14),
    ("G4_PLASTIC_SC_VINYLTOLUENE", 1.032),
    ("G4_PbWO4", 8.28),
    ("G4_BGO", 7.13),
    ("G4_CESIUM_IODIDE", 4.51),
    ("G4_SODIUM_IODIDE", 3.667),
    ("G4_LITHIUM_FLUORIDE", 2.635),
    ("G4_BARIUM_FLUORIDE", 4.89),
    ("G4_CALCIUM_FLUORIDE", 3.18),
    ("G4_lAr", 1.396),
    ("G4_lH2", 0.0708),
    ("G4_lN2", 0.807),
    ("G4_lO2", 1.141),
    ("G4_lKr", 2.418),
    ("G4_lXe", 2.953),
    ("G4_GRAPHITE", 2.21),
    ("G4_CARBON_DIOXIDE", 0.00184212),
    ("G4_METHANE", 0.000667151),
    ("G4_BONE_COMPACT_ICRU", 1.85),
    ("G4_BONE_CORTICAL_ICRP", 1.92),
    ("G4_MUSCLE_SKELETAL_ICRP", 1.05),
    ("G4_TISSUE_SOFT_ICRP", 1.03),
    ("G4_LUNG_ICRP", 1.05),
    ("G4_ADIPOSE_TISSUE_ICRP", 0.95),
    ("G4_BLOOD_ICRP", 1.06),
    ("G4_BRAIN_ICRP", 1.04),
    ("G4_SKIN_ICRP", 1.09),
    ("G4_A-150_TISSUE", 1.127),
    ("G4_ALUMINUM_OXIDE", 3.97),
    ("G4_FERRIC_OXIDE", 5.2),
    ("G4_LEAD_OXIDE", 9.53),
    ("G4_GALLIUM_ARSENIDE", 5.31),
    ("G4_PARAFFIN", 0.93),
    ("G4_POLYVINYL_CHLORIDE", 1.3),
    ("G4_POLYCARBONATE", 1.2),
    ("G4_CELLULOSE_CELLOPHANE", 1.42),
    ("G4_PHOTO_EMULSION", 3.815),
    ("G4_Pyrex_Glass", 2.23),
    ("G4_KEVLAR", 1.44),
    ("G4_DACRON", 1.4),
    ("G4_NEOPRENE", 1.23),
];

/// Look up an element by symbol (e.g. `"Fe"`).
pub fn element_by_symbol(sym: &str) -> Option<&'static (u32, &'static str, &'static str, f64, f64)> {
    ELEMENTS.iter().find(|e| e.1 == sym)
}

/// Look up an element by atomic number.
pub fn element_by_z(z: u32) -> Option<&'static (u32, &'static str, &'static str, f64, f64)> {
    ELEMENTS.get((z as usize).wrapping_sub(1))
}

/// Density in g/cm3 of a NIST material (`G4_Fe`, `G4_AIR`, ...), if known.
pub fn material_density(name: &str) -> Option<f64> {
    if let Some(sym) = name.strip_prefix("G4_")
        && let Some(e) = element_by_symbol(sym) {
            return Some(e.4);
        }
    COMPOUNDS.iter().find(|c| c.0 == name).map(|c| c.1)
}

/// True if the name refers to a NIST material known by Geant4.
pub fn is_nist_material(name: &str) -> bool {
    name.starts_with("G4_")
}

/// Elemental composition (Z, mass fraction) of NIST compound materials,
/// as defined by Geant4's `G4NistMaterialBuilder`.
pub const COMPOSITIONS: &[(&str, &[(u32, f64)])] = &[
    ("G4_Galactic", &[(1, 1.0)]),
    ("G4_AIR", &[(6, 0.000124), (7, 0.755268), (8, 0.231781), (18, 0.012827)]),
    ("G4_WATER", &[(1, 0.111894), (8, 0.888106)]),
    ("G4_WATER_VAPOR", &[(1, 0.111894), (8, 0.888106)]),
    ("G4_STAINLESS-STEEL", &[(26, 0.746213), (24, 0.169001), (28, 0.084786)]),
    (
        "G4_CONCRETE",
        &[
            (1, 0.01),
            (6, 0.001),
            (8, 0.529107),
            (11, 0.016),
            (12, 0.002),
            (13, 0.033872),
            (14, 0.337021),
            (19, 0.013),
            (20, 0.044),
            (26, 0.014),
        ],
    ),
    ("G4_BRASS", &[(29, 0.62), (30, 0.35), (82, 0.03)]),
    ("G4_BRONZE", &[(29, 0.89), (30, 0.09), (82, 0.02)]),
    ("G4_GLASS_PLATE", &[(8, 0.4598), (11, 0.0964411), (14, 0.336553), (20, 0.107205)]),
    ("G4_GLASS_LEAD", &[(8, 0.156453), (14, 0.080866), (22, 0.008092), (33, 0.002651), (82, 0.751938)]),
    ("G4_PYREX_GLASS", &[(5, 0.0400639), (8, 0.539561), (11, 0.0281909), (13, 0.011644), (14, 0.377219), (19, 0.00332099)]),
    ("G4_Pyrex_Glass", &[(5, 0.0400639), (8, 0.539561), (11, 0.0281909), (13, 0.011644), (14, 0.377219), (19, 0.00332099)]),
    ("G4_SILICON_DIOXIDE", &[(14, 0.467435), (8, 0.532565)]),
    ("G4_KAPTON", &[(1, 0.026362), (6, 0.691133), (7, 0.07327), (8, 0.209235)]),
    ("G4_MYLAR", &[(1, 0.041959), (6, 0.625017), (8, 0.333025)]),
    ("G4_POLYETHYLENE", &[(1, 0.143711), (6, 0.856289)]),
    ("G4_POLYSTYRENE", &[(1, 0.077418), (6, 0.922582)]),
    ("G4_POLYPROPYLENE", &[(1, 0.143711), (6, 0.856289)]),
    ("G4_PLEXIGLASS", &[(1, 0.080538), (6, 0.599848), (8, 0.319614)]),
    ("G4_TEFLON", &[(6, 0.240183), (9, 0.759817)]),
    ("G4_NYLON-6-6", &[(1, 0.097976), (6, 0.636856), (7, 0.123779), (8, 0.141389)]),
    ("G4_PLASTIC_SC_VINYLTOLUENE", &[(1, 0.085), (6, 0.915)]),
    ("G4_PbWO4", &[(82, 0.455347), (74, 0.404011), (8, 0.140642)]),
    ("G4_BGO", &[(83, 0.671054), (32, 0.17482), (8, 0.154126)]),
    ("G4_CESIUM_IODIDE", &[(55, 0.511549), (53, 0.488451)]),
    ("G4_SODIUM_IODIDE", &[(11, 0.153373), (53, 0.846627)]),
    ("G4_LITHIUM_FLUORIDE", &[(3, 0.267585), (9, 0.732415)]),
    ("G4_BARIUM_FLUORIDE", &[(56, 0.783287), (9, 0.216713)]),
    ("G4_CALCIUM_FLUORIDE", &[(20, 0.513341), (9, 0.486659)]),
    ("G4_lAr", &[(18, 1.0)]),
    ("G4_lH2", &[(1, 1.0)]),
    ("G4_lN2", &[(7, 1.0)]),
    ("G4_lO2", &[(8, 1.0)]),
    ("G4_lKr", &[(36, 1.0)]),
    ("G4_lXe", &[(54, 1.0)]),
    ("G4_GRAPHITE", &[(6, 1.0)]),
    ("G4_CARBON_DIOXIDE", &[(6, 0.272916), (8, 0.727084)]),
    ("G4_METHANE", &[(1, 0.251306), (6, 0.748694)]),
    ("G4_ALUMINUM_OXIDE", &[(13, 0.529251), (8, 0.470749)]),
    ("G4_FERRIC_OXIDE", &[(26, 0.699433), (8, 0.300567)]),
    ("G4_LEAD_OXIDE", &[(82, 0.928318), (8, 0.071682)]),
    ("G4_GALLIUM_ARSENIDE", &[(31, 0.482019), (33, 0.517981)]),
    ("G4_PARAFFIN", &[(1, 0.148605), (6, 0.851395)]),
    ("G4_POLYVINYL_CHLORIDE", &[(1, 0.048382), (6, 0.384361), (17, 0.567257)]),
    ("G4_POLYCARBONATE", &[(1, 0.055491), (6, 0.755751), (8, 0.188758)]),
    ("G4_CELLULOSE_CELLOPHANE", &[(1, 0.062162), (6, 0.444462), (8, 0.493376)]),
    ("G4_KEVLAR", &[(1, 0.042294), (6, 0.705622), (7, 0.117555), (8, 0.134529)]),
    ("G4_DACRON", &[(1, 0.041959), (6, 0.625017), (8, 0.333025)]),
    ("G4_NEOPRENE", &[(1, 0.05692), (6, 0.542646), (17, 0.400434)]),
];

/// Elemental mass fractions `(Z, fraction)` of a NIST material, if known
/// (single elements `G4_Fe` and the compounds in [`COMPOSITIONS`]).
pub fn composition(name: &str) -> Option<Vec<(u32, f64)>> {
    if let Some(sym) = name.strip_prefix("G4_")
        && let Some(e) = element_by_symbol(sym) {
            return Some(vec![(e.0, 1.0)]);
        }
    COMPOSITIONS.iter().find(|c| c.0 == name).map(|c| c.1.to_vec())
}

// ------------------------------------------------------------------ full database

/// Isotopic and compositional NIST data as shipped with pyg4ometry
/// (`nist_elements.txt`, `nist_materials.txt`, extracted from Geant4
/// 10.7 by BDSIM).
const NIST_ELEMENTS_TXT: &str = include_str!("data/nist_elements.txt");
const NIST_MATERIALS_TXT: &str = include_str!("data/nist_materials.txt");

/// A NIST element: `G4_<symbol>` with its isotopes.
#[derive(Clone, Debug, PartialEq)]
pub struct NistElement {
    pub z: u32,
    pub name: String,
    /// Density of the elemental material (g/cm3).
    pub density: f64,
    /// Mean excitation energy (eV).
    pub ionisation: f64,
    /// (number of nucleons, molar mass g/mole, abundance)
    pub isotopes: Vec<(u32, f64, f64)>,
    pub state: String,
}

/// A NIST compound material.
#[derive(Clone, Debug, PartialEq)]
pub struct NistMaterial {
    pub name: String,
    /// g/cm3
    pub density: f64,
    /// Mean excitation energy (eV).
    pub ionisation: f64,
    /// (Z, number of atoms (approximate), mass fraction)
    pub elements: Vec<(u32, u32, f64)>,
    pub state: String,
}

/// An entry of the NIST database.
#[derive(Clone, Debug, PartialEq)]
pub enum NistEntry {
    Element(NistElement),
    Material(NistMaterial),
}

/// Names are made safe as in pyg4ometry (`,` → `_`).
fn safe_name(n: &str) -> String {
    n.replace(',', "_")
}

/// The full NIST database (pyg4ometry `getNistMaterialDict`), keyed by
/// name, elements first.
pub fn database() -> &'static indexmap::IndexMap<String, NistEntry> {
    static DB: std::sync::OnceLock<indexmap::IndexMap<String, NistEntry>> = std::sync::OnceLock::new();
    DB.get_or_init(|| {
        let mut db = indexmap::IndexMap::new();
        let data_lines = |t: &'static str| t.lines().filter(|l| !l.starts_with('#') && !l.trim().is_empty()).collect::<Vec<_>>();
        let lines = data_lines(NIST_ELEMENTS_TXT);
        let mut i = 0;
        while i < lines.len() {
            let f: Vec<&str> = lines[i].split_whitespace().collect();
            i += 1;
            if f.first() != Some(&"element") || f.len() < 7 {
                continue;
            }
            let niso: usize = f[5].parse().unwrap_or(0);
            let mut isotopes = Vec::new();
            for _ in 0..niso {
                let g: Vec<&str> = lines[i].split_whitespace().collect();
                i += 1;
                isotopes.push((g[0].parse().unwrap_or(0), g[2].parse().unwrap_or(0.0), g[1].parse().unwrap_or(0.0)));
            }
            let name = safe_name(f[2]);
            db.insert(
                name.clone(),
                NistEntry::Element(NistElement {
                    z: f[1].parse().unwrap_or(0),
                    name,
                    density: f[3].parse().unwrap_or(0.0),
                    ionisation: f[4].parse().unwrap_or(0.0),
                    isotopes,
                    state: f[6].to_string(),
                }),
            );
        }
        let lines = data_lines(NIST_MATERIALS_TXT);
        let mut i = 0;
        while i < lines.len() {
            let f: Vec<&str> = lines[i].split_whitespace().collect();
            i += 1;
            if f.first() != Some(&"material") || f.len() < 6 {
                continue;
            }
            let ncom: usize = f[1].parse().unwrap_or(0);
            let mut elements = Vec::new();
            for _ in 0..ncom {
                let g: Vec<&str> = lines[i].split_whitespace().collect();
                i += 1;
                elements.push((g[1].parse().unwrap_or(0), g[2].parse().unwrap_or(0), g[3].parse().unwrap_or(0.0)));
            }
            let name = safe_name(f[2]);
            db.insert(
                name.clone(),
                NistEntry::Material(NistMaterial {
                    name,
                    density: f[3].parse().unwrap_or(0.0),
                    ionisation: f[4].parse().unwrap_or(0.0),
                    elements,
                    state: f[5].to_string(),
                }),
            );
        }
        db
    })
}

/// Look up a NIST element or material by name (`G4_H`, `G4_CONCRETE`).
pub fn lookup(name: &str) -> Option<&'static NistEntry> {
    database().get(name)
}

/// The NIST element with atomic number `z`.
pub fn element_with_z(z: u32) -> Option<&'static NistElement> {
    database().values().find_map(|e| match e {
        NistEntry::Element(el) if el.z == z => Some(el),
        _ => None,
    })
}

/// Names of all NIST materials (pyg4ometry `getNistMaterialList`).
pub fn material_names() -> Vec<&'static str> {
    database().keys().map(|k| k.as_str()).collect()
}
