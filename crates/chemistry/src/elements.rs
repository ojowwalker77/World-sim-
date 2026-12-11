//! Chemical elements and their standard atomic weights.
//!
//! Source: IUPAC Commission on Isotopic Abundances and Atomic Weights
//! (CIAAW), *Abridged Standard Atomic Weights 2024*,
//! <https://www.ciaaw.org/abridged-atomic-weights.htm>, retrieved 2026-12-11.
//! Abridged values are those of the full table (Prohaska et al., Pure Appl.
//! Chem. 94 (2022) 573–600, and later CIAAW revisions) rounded to at most
//! five significant figures, which covers the natural variability of
//! isotopic composition in normal terrestrial materials.
//!
//! A relative atomic mass Aᵣ becomes a molar mass through the molar mass
//! constant, M = Aᵣ M_u, with M_u from CODATA 2022 (no longer exactly
//! 1 g/mol since the 2019 SI redefinition).

use worldsim_units::prelude::MolarMass;
use worldsim_units::si::molar_mass::kilogram_per_mole;

/// A chemical element.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Element {
    /// Symbol with standard capitalisation ("Ar", not "AR").
    pub symbol: &'static str,
    /// English name.
    pub name: &'static str,
    /// Atomic number Z.
    pub atomic_number: u32,
    /// Abridged standard atomic weight Aᵣ (dimensionless).
    pub atomic_weight: f64,
    /// Its stated uncertainty (dimensionless).
    pub atomic_weight_uncertainty: f64,
}

impl Element {
    /// Molar mass, M = Aᵣ M_u, in kg mol⁻¹.
    pub fn molar_mass_si(&self) -> f64 {
        self.atomic_weight * molar_mass_constant()
    }

    /// Molar mass as a typed quantity.
    pub fn molar_mass(&self) -> MolarMass {
        MolarMass::new::<kilogram_per_mole>(self.molar_mass_si())
    }
}

/// Molar mass constant M_u (CODATA 2022), kg mol⁻¹.
pub fn molar_mass_constant() -> f64 {
    worldsim_constants::get("molar mass constant")
        .expect("CODATA entry")
        .value
}

/// Elements with transcribed CIAAW 2024 abridged atomic weights. Extend this
/// table (with the same source) when a mechanism needs another element.
pub const ELEMENTS: &[Element] = &[
    Element {
        symbol: "H",
        name: "hydrogen",
        atomic_number: 1,
        atomic_weight: 1.0080,
        atomic_weight_uncertainty: 0.0002,
    },
    Element {
        symbol: "He",
        name: "helium",
        atomic_number: 2,
        atomic_weight: 4.0026,
        atomic_weight_uncertainty: 0.0001,
    },
    Element {
        symbol: "C",
        name: "carbon",
        atomic_number: 6,
        atomic_weight: 12.011,
        atomic_weight_uncertainty: 0.002,
    },
    Element {
        symbol: "N",
        name: "nitrogen",
        atomic_number: 7,
        atomic_weight: 14.007,
        atomic_weight_uncertainty: 0.001,
    },
    Element {
        symbol: "O",
        name: "oxygen",
        atomic_number: 8,
        atomic_weight: 15.999,
        atomic_weight_uncertainty: 0.001,
    },
    Element {
        symbol: "Ne",
        name: "neon",
        atomic_number: 10,
        atomic_weight: 20.180,
        atomic_weight_uncertainty: 0.001,
    },
    Element {
        symbol: "S",
        name: "sulfur",
        atomic_number: 16,
        atomic_weight: 32.06,
        atomic_weight_uncertainty: 0.02,
    },
    Element {
        symbol: "Cl",
        name: "chlorine",
        atomic_number: 17,
        atomic_weight: 35.45,
        atomic_weight_uncertainty: 0.01,
    },
    Element {
        symbol: "Ar",
        name: "argon",
        atomic_number: 18,
        atomic_weight: 39.95,
        atomic_weight_uncertainty: 0.16,
    },
];

/// Looks up an element by symbol, ignoring case (CHEMKIN files write "AR").
pub fn element(symbol: &str) -> Option<&'static Element> {
    ELEMENTS
        .iter()
        .find(|e| e.symbol.eq_ignore_ascii_case(symbol.trim()))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lookup_is_case_insensitive() {
        assert_eq!(element("AR").unwrap().atomic_number, 18);
        assert_eq!(element("o").unwrap().symbol, "O");
        assert!(element("Xx").is_none());
    }

    #[test]
    fn molar_mass_uses_the_molar_mass_constant() {
        let o = element("O").unwrap();
        // M_u = 1.000 000 001 05 × 10⁻³ kg/mol (CODATA 2022).
        assert!((o.molar_mass_si() - 15.999e-3 * 1.000_000_001_05).abs() < 1e-18);
    }
}
