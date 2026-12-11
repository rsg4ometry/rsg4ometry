//! CLHEP system of units and mathematical constants, as known to the
//! Geant4 GDML expression evaluator.
//!
//! Internal units are the Geant4 ones: millimetre, nanosecond, MeV,
//! positron charge, kelvin, mole, candela, radian.

use std::f64::consts::PI;

const E_SI: f64 = 1.602176634e-19;

/// Look up a unit or built-in constant by name.
pub fn lookup(name: &str) -> Option<f64> {
    // derived base quantities
    let meter = 1000.0;
    let second = 1.0e9;
    let ev = 1.0e-6;
    let joule = ev / E_SI;
    let kilogram = joule * second * second / (meter * meter);
    let coulomb = 1.0 / E_SI;
    let ampere = coulomb / second;
    let volt = 1.0e-6;
    let newton = joule / meter;
    let pascal = newton / (meter * meter);
    let tesla = volt * second / (meter * meter);
    let weber = volt * second;
    let deg = PI / 180.0;
    let v = match name {
        // mathematical constants
        "pi" => PI,
        "twopi" => 2.0 * PI,
        "halfpi" => PI / 2.0,
        "pi2" => PI * PI,
        "e" => std::f64::consts::E,
        #[allow(clippy::approx_constant)]
        "gamma" => 0.577_215_664_901_532_9,
        // length
        "mm" | "millimeter" | "millimetre" => 1.0,
        "mm2" | "millimeter2" => 1.0,
        "mm3" | "millimeter3" => 1.0,
        "cm" | "centimeter" | "centimetre" => 10.0,
        "cm2" | "centimeter2" => 100.0,
        "cm3" | "centimeter3" => 1000.0,
        "m" | "meter" | "metre" => meter,
        "m2" | "meter2" => meter * meter,
        "m3" | "meter3" => meter * meter * meter,
        "km" | "kilometer" => 1000.0 * meter,
        "km2" => 1.0e12,
        "km3" => 1.0e18,
        "um" | "micrometer" | "micron" => 1.0e-3,
        "nm" | "nanometer" => 1.0e-6,
        "angstrom" => 1.0e-7,
        "fermi" | "fm" => 1.0e-12,
        "pc" | "parsec" => 3.0856775807e+16 * meter,
        "barn" => 1.0e-28 * meter * meter,
        "millibarn" => 1.0e-31 * meter * meter,
        "microbarn" => 1.0e-34 * meter * meter,
        "nanobarn" => 1.0e-37 * meter * meter,
        "picobarn" => 1.0e-40 * meter * meter,
        "liter" | "L" => 1.0e6,
        "dL" => 1.0e5,
        "cL" => 1.0e4,
        "mL" => 1.0e3,
        // angle
        "rad" | "radian" => 1.0,
        "mrad" | "milliradian" => 1.0e-3,
        "urad" | "microradian" => 1.0e-6,
        "deg" | "degree" => deg,
        "sr" | "steradian" => 1.0,
        // time
        "ns" | "nanosecond" => 1.0,
        "s" | "second" => second,
        "ms" | "millisecond" => 1.0e-3 * second,
        "us" | "microsecond" => 1.0e-6 * second,
        "ps" | "picosecond" => 1.0e-12 * second,
        "minute" => 60.0 * second,
        "hour" => 3600.0 * second,
        "day" => 86400.0 * second,
        "year" => 365.0 * 86400.0 * second,
        "Hz" | "hertz" => 1.0 / second,
        "kHz" | "kilohertz" => 1.0e3 / second,
        "MHz" | "megahertz" => 1.0e6 / second,
        // charge / energy
        "eplus" => 1.0,
        "e_SI" => E_SI,
        "coulomb" | "C" => coulomb,
        "eV" | "electronvolt" => ev,
        "keV" | "kiloelectronvolt" => 1.0e-3,
        "MeV" | "megaelectronvolt" => 1.0,
        "GeV" | "gigaelectronvolt" => 1.0e3,
        "TeV" | "teraelectronvolt" => 1.0e6,
        "PeV" | "petaelectronvolt" => 1.0e9,
        "joule" | "J" => joule,
        // mass
        "kg" | "kilogram" => kilogram,
        "g" | "gram" => 1.0e-3 * kilogram,
        "mg" | "milligram" => 1.0e-6 * kilogram,
        "mole" | "mol" => 1.0,
        // power, force, pressure
        "watt" | "W" => joule / second,
        "newton" | "N" => newton,
        "pascal" | "Pa" | "hep_pascal" => pascal,
        "bar" => 1.0e5 * pascal,
        "atmosphere" | "atm" => 101325.0 * pascal,
        // electric
        "ampere" | "A" => ampere,
        "milliampere" | "mA" => 1.0e-3 * ampere,
        "microampere" => 1.0e-6 * ampere,
        "nanoampere" => 1.0e-9 * ampere,
        "megavolt" => 1.0,
        "kilovolt" => 1.0e-3,
        "volt" | "V" => volt,
        "ohm" => volt / ampere,
        "farad" | "F" => coulomb / volt,
        "millifarad" | "mF" => 1.0e-3 * coulomb / volt,
        "microfarad" | "uF" => 1.0e-6 * coulomb / volt,
        "nanofarad" | "nF" => 1.0e-9 * coulomb / volt,
        "picofarad" | "pF" => 1.0e-12 * coulomb / volt,
        "weber" | "Wb" => weber,
        "tesla" | "T" => tesla,
        "gauss" | "Gs" => 1.0e-4 * tesla,
        "kilogauss" | "kGs" => 1.0e-1 * tesla,
        "henry" | "H" => weber / ampere,
        // temperature, amount, radioactivity, dose, light
        "kelvin" | "K" => 1.0,
        "becquerel" | "Bq" => 1.0 / second,
        "kilobecquerel" | "kBq" => 1.0e3 / second,
        "megabecquerel" | "MBq" => 1.0e6 / second,
        "curie" | "Ci" => 3.7e10 / second,
        "millicurie" | "mCi" => 3.7e7 / second,
        "microcurie" | "uCi" => 3.7e4 / second,
        "gray" | "Gy" => joule / kilogram,
        "candela" | "cd" => 1.0,
        "lumen" | "lm" => 1.0,
        "lux" | "lx" => 1.0 / (meter * meter),
        // dimensionless
        "perCent" | "percent" => 0.01,
        "perThousand" => 0.001,
        "perMillion" => 1.0e-6,
        // physical constants (CLHEP)
        "c_light" => 299_792_458.0 * meter / second,
        "c_squared" => (299_792_458.0 * meter / second).powi(2),
        "h_Planck" => 6.62607015e-34 * joule * second,
        "hbar_Planck" => 6.62607015e-34 * joule * second / (2.0 * PI),
        "electron_charge" => -1.0,
        "Avogadro" => 6.02214076e+23,
        "k_Boltzmann" => 8.617333e-11,
        "electron_mass_c2" => 0.510_998_95,
        "proton_mass_c2" => 938.272_088_16,
        "neutron_mass_c2" => 939.565_420_52,
        "amu_c2" => 931.494_102_42,
        _ => return None,
    };
    Some(v)
}

/// Evaluate a unit string such as `"mm"`, `"g/cm3"` or `"deg"`.
/// An empty string evaluates to 1.
pub fn unit_value(unit: &str) -> crate::Result<f64> {
    let u = unit.trim();
    if u.is_empty() {
        return Ok(1.0);
    }
    if let Some(v) = lookup(u) {
        return Ok(v);
    }
    crate::expr::eval_str(u, &crate::expr::UnitsContext)
}

pub const DEFAULT_LUNIT: &str = "mm";
pub const DEFAULT_AUNIT: &str = "rad";
