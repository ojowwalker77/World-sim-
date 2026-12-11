//! Equations of state: the closure p = p(ρ, e) of the Euler equations.
//!
//! The flow solver only talks to the [`EquationOfState`] trait, so a real
//! fluid model (for example IAPWS-95 water from the thermodynamics crate) can
//! replace the ideal gas without touching the numerics.
//!
//! Kernel units: ρ in kg m⁻³, specific internal energy e in J kg⁻¹,
//! p in Pa, c in m s⁻¹, T in K.

use worldsim_constants::typed::molar_gas_constant;
use worldsim_units::prelude::*;
use worldsim_units::si::specific_heat_capacity::joule_per_kilogram_kelvin;

/// Thermodynamic closure used by the flow solver.
///
/// Every method takes and returns coherent SI values (see module docs).
/// Implementations must be thread safe and pure.
pub trait EquationOfState: Sync {
    /// Pressure p(ρ, e), Pa.
    fn pressure(&self, rho: f64, e: f64) -> f64;
    /// Specific internal energy e(ρ, p), J kg⁻¹.
    fn specific_internal_energy(&self, rho: f64, p: f64) -> f64;
    /// Isentropic sound speed c = √((∂p/∂ρ)_s), m s⁻¹.
    fn sound_speed(&self, rho: f64, p: f64) -> f64;
    /// Temperature T(ρ, p), K.
    fn temperature(&self, rho: f64, p: f64) -> f64;
    /// Isobaric specific heat capacity c_p(ρ, p), J kg⁻¹ K⁻¹. Used to build
    /// the thermal conductivity from a Prandtl number.
    fn cp(&self, rho: f64, p: f64) -> f64;
    /// Isochoric specific heat capacity c_v(ρ, p), J kg⁻¹ K⁻¹. Used for the
    /// thermal diffusivity in the explicit time-step limit.
    fn cv(&self, rho: f64, p: f64) -> f64;
}

/// Calorically perfect ideal gas: p = ρ R_s T, e = c_v T with constant
/// c_v, hence p = (γ − 1) ρ e and c = √(γ p / ρ).
///
/// Source: Anderson, *Modern Compressible Flow*, 3rd ed., McGraw-Hill (2003),
/// §1.4 and §7.5; Toro, *Riemann Solvers and Numerical Methods for Fluid
/// Dynamics*, 3rd ed., Springer (2009), §1.2.4.
///
/// Validity: dilute gases where intermolecular forces are negligible
/// (compressibility factor Z ≈ 1) and the heat capacity does not change with
/// temperature (no vibrational excitation, dissociation or ionisation).
/// For a diatomic gas γ = 7/5 follows from equipartition with three
/// translational and two rotational degrees of freedom (Anderson §16.7).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct IdealGas {
    gamma: f64,
    /// Specific gas constant R_s = R / M, J kg⁻¹ K⁻¹.
    r_specific: f64,
}

impl IdealGas {
    /// Ideal gas with ratio of specific heats `gamma` and molar mass `molar_mass`.
    /// R_s = R / M with R the CODATA 2022 molar gas constant.
    pub fn new(gamma: f64, molar_mass: MolarMass) -> Self {
        let r = molar_gas_constant().value / molar_mass.value;
        Self::with_specific_gas_constant(
            gamma,
            SpecificHeatCapacity::new::<joule_per_kilogram_kelvin>(r),
        )
    }

    /// Ideal gas with ratio of specific heats `gamma` and specific gas
    /// constant R_s.
    pub fn with_specific_gas_constant(gamma: f64, r_specific: SpecificHeatCapacity) -> Self {
        assert!(
            gamma > 1.0,
            "ratio of specific heats must exceed 1, got {gamma}"
        );
        assert!(
            r_specific.value > 0.0,
            "specific gas constant must be positive"
        );
        Self {
            gamma,
            r_specific: r_specific.value,
        }
    }

    /// Ratio of specific heats γ = c_p / c_v.
    pub fn gamma(&self) -> f64 {
        self.gamma
    }

    /// Specific gas constant R_s.
    pub fn specific_gas_constant(&self) -> SpecificHeatCapacity {
        SpecificHeatCapacity::new::<joule_per_kilogram_kelvin>(self.r_specific)
    }
}

impl EquationOfState for IdealGas {
    fn pressure(&self, rho: f64, e: f64) -> f64 {
        (self.gamma - 1.0) * rho * e
    }
    fn specific_internal_energy(&self, rho: f64, p: f64) -> f64 {
        p / ((self.gamma - 1.0) * rho)
    }
    fn sound_speed(&self, rho: f64, p: f64) -> f64 {
        (self.gamma * p / rho).sqrt()
    }
    fn temperature(&self, rho: f64, p: f64) -> f64 {
        p / (rho * self.r_specific)
    }
    fn cp(&self, _rho: f64, _p: f64) -> f64 {
        self.gamma * self.r_specific / (self.gamma - 1.0)
    }
    fn cv(&self, _rho: f64, _p: f64) -> f64 {
        self.r_specific / (self.gamma - 1.0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use worldsim_units::si::molar_mass::gram_per_mole;

    #[test]
    fn ideal_gas_relations_are_consistent() {
        // Molar mass of N₂ from IUPAC 2021 standard atomic weight of N (14.007).
        let gas = IdealGas::new(1.4, MolarMass::new::<gram_per_mole>(28.014));
        let (rho, p) = (1.2, 101_325.0);
        let e = gas.specific_internal_energy(rho, p);
        assert!((gas.pressure(rho, e) - p).abs() < 1e-9 * p);
        let t = gas.temperature(rho, p);
        let rs = gas.specific_gas_constant().value;
        assert!((p - rho * rs * t).abs() < 1e-9 * p);
        // c² = γ R_s T for an ideal gas.
        let c = gas.sound_speed(rho, p);
        assert!((c * c - 1.4 * rs * t).abs() < 1e-9 * c * c);
        // c_p − c_v = R_s (Mayer's relation), with e = c_v T.
        let cv = e / t;
        assert!((gas.cv(rho, p) - cv).abs() < 1e-9 * cv);
        assert!((gas.cp(rho, p) - cv - rs).abs() < 1e-9 * rs);
    }
}
