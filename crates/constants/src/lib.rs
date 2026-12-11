//! Fundamental physical constants: the 2022 CODATA recommended values.
//!
//! Source: P. J. Mohr, E. Tiesinga, D. B. Newell, B. N. Taylor,
//! "CODATA Recommended Values of the Fundamental Physical Constants: 2022",
//! Rev. Mod. Phys. 97, 025002 (2025), as published by NIST at
//! <https://physics.nist.gov/cuu/Constants/>.
//!
//! The full table ([`CODATA_2022`]) is generated at build time from the
//! vendored NIST file `data/codata-2022-allascii.txt`, whose SHA-256 is
//! pinned in `build.rs`. Nothing in the table is typed by hand.
//!
//! [`si`] gives the seven SI defining constants (exact since 20 May 2019,
//! BIPM SI Brochure 9th ed.). [`typed`] gives commonly used constants as
//! dimensioned quantities. Constants that are exact but printed truncated
//! by NIST (for example the Stefan–Boltzmann constant) are computed here
//! from the defining constants, so they carry full `f64` precision.

pub use worldsim_units as units;

/// One entry of the CODATA listing.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Constant {
    /// Quantity name exactly as NIST prints it.
    pub name: &'static str,
    /// Value in the listed unit, as the nearest `f64` to the printed digits.
    pub value: f64,
    /// Printed value with digit-group spaces and any "..." removed.
    pub value_text: &'static str,
    /// Standard uncertainty in the listed unit; 0 for exact values.
    pub uncertainty: f64,
    /// True when NIST lists the value as exact.
    pub exact: bool,
    /// True when an exact value is printed truncated ("...").
    pub truncated: bool,
    /// Size of one unit in the last printed digit.
    pub resolution: f64,
    /// Unit as NIST prints it (empty for dimensionless numbers).
    pub unit: &'static str,
}

impl Constant {
    /// Relative standard uncertainty, u/|value|.
    pub fn relative_uncertainty(&self) -> f64 {
        self.uncertainty / self.value.abs()
    }
}

include!(concat!(env!("OUT_DIR"), "/codata_2022.rs"));

/// Looks up a constant by its exact NIST name.
pub fn get(name: &str) -> Option<&'static Constant> {
    CODATA_2022.iter().find(|c| c.name == name)
}

fn value(name: &str) -> f64 {
    get(name)
        .unwrap_or_else(|| panic!("no CODATA 2022 entry named {name:?}"))
        .value
}

/// The seven SI defining constants (exact by definition, SI Brochure 9th ed.).
pub mod si {
    /// Hyperfine transition frequency of caesium-133, Δν_Cs, in Hz.
    pub const DELTA_NU_CS: f64 = 9_192_631_770.0;
    /// Speed of light in vacuum, c, in m s⁻¹.
    pub const C: f64 = 299_792_458.0;
    /// Planck constant, h, in J s.
    pub const H: f64 = 6.626_070_15e-34;
    /// Elementary charge, e, in C.
    pub const E: f64 = 1.602_176_634e-19;
    /// Boltzmann constant, k, in J K⁻¹.
    pub const K: f64 = 1.380_649e-23;
    /// Avogadro constant, N_A, in mol⁻¹.
    pub const N_A: f64 = 6.022_140_76e23;
    /// Luminous efficacy of 540 THz radiation, K_cd, in lm W⁻¹.
    pub const K_CD: f64 = 683.0;
}

/// Exact constants derived from the defining constants, at full `f64` precision.
pub mod exact {
    use super::si;
    use std::f64::consts::PI;

    /// Reduced Planck constant ħ = h / 2π, J s.
    pub fn hbar() -> f64 {
        si::H / (2.0 * PI)
    }
    /// Molar gas constant R = N_A k, J mol⁻¹ K⁻¹.
    pub fn molar_gas_constant() -> f64 {
        si::N_A * si::K
    }
    /// Faraday constant F = N_A e, C mol⁻¹.
    pub fn faraday() -> f64 {
        si::N_A * si::E
    }
    /// Stefan–Boltzmann constant σ = 2π⁵k⁴ / (15 h³ c²), W m⁻² K⁻⁴.
    pub fn stefan_boltzmann() -> f64 {
        2.0 * PI.powi(5) * si::K.powi(4) / (15.0 * si::H.powi(3) * si::C.powi(2))
    }
    /// Josephson constant K_J = 2e / h, Hz V⁻¹.
    pub fn josephson() -> f64 {
        2.0 * si::E / si::H
    }
    /// von Klitzing constant R_K = h / e², Ω.
    pub fn von_klitzing() -> f64 {
        si::H / (si::E * si::E)
    }
    /// Second radiation constant c₂ = hc / k, m K.
    pub fn second_radiation_constant() -> f64 {
        si::H * si::C / si::K
    }
    /// Magnetic flux quantum Φ₀ = h / 2e, Wb.
    pub fn flux_quantum() -> f64 {
        si::H / (2.0 * si::E)
    }
}

/// Common constants as dimensioned quantities (values stored in SI base units).
pub mod typed {
    use super::{exact, si, value};
    use std::marker::PhantomData;
    use worldsim_units::derived::*;
    use worldsim_units::prelude::*;

    /// Builds any SI quantity from its value in coherent SI base units.
    fn si_value<D, U>(v: f64) -> uom::si::Quantity<D, U, f64>
    where
        D: uom::si::Dimension + ?Sized,
        U: uom::si::Units<f64> + ?Sized,
    {
        uom::si::Quantity {
            dimension: PhantomData,
            units: PhantomData,
            value: v,
        }
    }

    /// Speed of light in vacuum, c (exact).
    pub fn speed_of_light() -> Velocity {
        si_value(si::C)
    }
    /// Planck constant, h (exact).
    pub fn planck() -> Action {
        si_value(si::H)
    }
    /// Reduced Planck constant, ħ (exact).
    pub fn reduced_planck() -> Action {
        si_value(exact::hbar())
    }
    /// Elementary charge, e (exact).
    pub fn elementary_charge() -> ElectricCharge {
        si_value(si::E)
    }
    /// Boltzmann constant, k (exact).
    pub fn boltzmann() -> HeatCapacity {
        si_value(si::K)
    }
    /// Avogadro constant, N_A (exact).
    pub fn avogadro() -> PerAmount {
        si_value(si::N_A)
    }
    /// Molar gas constant, R = N_A k (exact).
    pub fn molar_gas_constant() -> MolarHeatCapacity {
        si_value(exact::molar_gas_constant())
    }
    /// Faraday constant, F = N_A e (exact).
    pub fn faraday() -> MolarCharge {
        si_value(exact::faraday())
    }
    /// Stefan–Boltzmann constant, σ (exact).
    pub fn stefan_boltzmann() -> StefanBoltzmannCoefficient {
        si_value(exact::stefan_boltzmann())
    }
    /// Newtonian constant of gravitation, G (measured, u_r = 2.2e-5).
    pub fn gravitation() -> GravitationalCoefficient {
        si_value(value("Newtonian constant of gravitation"))
    }
    /// Vacuum electric permittivity, ε₀ (measured since 2019).
    pub fn vacuum_permittivity() -> ElectricPermittivity {
        si_value(value("vacuum electric permittivity"))
    }
    /// Vacuum magnetic permeability, μ₀ (measured since 2019).
    pub fn vacuum_permeability() -> MagneticPermeability {
        si_value(value("vacuum mag. permeability"))
    }
    /// Electron mass, m_e.
    pub fn electron_mass() -> Mass {
        si_value(value("electron mass"))
    }
    /// Proton mass, m_p.
    pub fn proton_mass() -> Mass {
        si_value(value("proton mass"))
    }
    /// Neutron mass, m_n.
    pub fn neutron_mass() -> Mass {
        si_value(value("neutron mass"))
    }
    /// Atomic mass constant, m_u = m(¹²C)/12.
    pub fn atomic_mass_constant() -> Mass {
        si_value(value("atomic mass constant"))
    }
    /// Bohr radius, a₀.
    pub fn bohr_radius() -> Length {
        si_value(value("Bohr radius"))
    }
    /// Rydberg constant, R∞.
    pub fn rydberg() -> ReciprocalLength {
        si_value(value("Rydberg constant"))
    }
    /// Standard acceleration of gravity, g_n (exact by convention).
    pub fn standard_gravity() -> Acceleration {
        si_value(value("standard acceleration of gravity"))
    }
    /// Standard atmosphere, 101 325 Pa (exact by convention).
    pub fn standard_atmosphere() -> Pressure {
        si_value(value("standard atmosphere"))
    }
    /// Standard-state pressure, 100 kPa (exact by convention, IUPAC).
    pub fn standard_state_pressure() -> Pressure {
        si_value(value("standard-state pressure"))
    }
}

/// Dimensionless constants.
pub mod dimensionless {
    use super::value;

    /// Fine-structure constant, α.
    pub fn fine_structure() -> f64 {
        value("fine-structure constant")
    }
    /// Proton–electron mass ratio, m_p / m_e.
    pub fn proton_electron_mass_ratio() -> f64 {
        value("proton-electron mass ratio")
    }
}
