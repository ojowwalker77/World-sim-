//! Ideal-gas mixture properties.
//!
//! Equation of state p = ρ R T / W̄ (W̄ the mean molar mass); mixture
//! properties are mole- or mass-weighted sums of the pure-species
//! standard-state properties (ideal mixing: no excess enthalpy or heat
//! capacity; the entropy of mixing enters through the chemical potentials
//! μₖ = G°ₖ + RT ln(xₖ p/p°)).

use crate::mechanism::Mechanism;
use crate::thermo::gas_constant;
use worldsim_units::prelude::*;
use worldsim_units::si::{
    available_energy::joule_per_kilogram, mass_density::kilogram_per_cubic_meter,
    molar_mass::kilogram_per_mole, pressure::pascal,
    specific_heat_capacity::joule_per_kilogram_kelvin, thermodynamic_temperature::kelvin,
};

impl Mechanism {
    /// Mole fractions from (species name, relative amount) pairs,
    /// normalised to sum to one. Panics on an unknown name.
    pub fn mole_fractions(&self, amounts: &[(&str, f64)]) -> Vec<f64> {
        let mut x = vec![0.0; self.species.len()];
        for (name, v) in amounts {
            let k = self
                .species_index(name)
                .unwrap_or_else(|| panic!("unknown species {name}"));
            x[k] += v;
        }
        let s: f64 = x.iter().sum();
        assert!(s > 0.0, "amounts must not all be zero");
        x.iter_mut().for_each(|v| *v /= s);
        x
    }

    /// Mean molar mass W̄ = Σ xₖ Wₖ (kg mol⁻¹) from mole fractions.
    pub fn mean_molar_mass_x(&self, x: &[f64]) -> f64 {
        x.iter()
            .zip(&self.species)
            .map(|(x, s)| x * s.molar_mass)
            .sum()
    }

    /// Mean molar mass W̄ = 1 / Σ (Yₖ/Wₖ) (kg mol⁻¹) from mass fractions.
    pub fn mean_molar_mass_y(&self, y: &[f64]) -> f64 {
        1.0 / y
            .iter()
            .zip(&self.species)
            .map(|(y, s)| y / s.molar_mass)
            .sum::<f64>()
    }

    /// Mass fractions Yₖ = xₖ Wₖ / W̄.
    pub fn x_to_y(&self, x: &[f64]) -> Vec<f64> {
        let w = self.mean_molar_mass_x(x);
        x.iter()
            .zip(&self.species)
            .map(|(x, s)| x * s.molar_mass / w)
            .collect()
    }

    /// Mole fractions xₖ = Yₖ W̄ / Wₖ.
    pub fn y_to_x(&self, y: &[f64]) -> Vec<f64> {
        let w = self.mean_molar_mass_y(y);
        y.iter()
            .zip(&self.species)
            .map(|(y, s)| y * w / s.molar_mass)
            .collect()
    }

    /// Molar concentrations Cₖ = xₖ p/(RT) (mol m⁻³) at T (K), p (Pa).
    pub fn concentrations_x(&self, t: f64, p: f64, x: &[f64]) -> Vec<f64> {
        let c = p / (gas_constant() * t);
        x.iter().map(|x| x * c).collect()
    }

    /// Molar enthalpy of the mixture Σ xₖ H°ₖ (J mol⁻¹) at T (K).
    pub fn enthalpy_mole(&self, t: f64, x: &[f64]) -> f64 {
        let rt = gas_constant() * t;
        x.iter()
            .zip(&self.species)
            .map(|(x, s)| x * s.thermo.h_rt(t) * rt)
            .sum()
    }

    /// Specific enthalpy Σ Yₖ H°ₖ/Wₖ (J kg⁻¹) at T (K).
    pub fn enthalpy_mass(&self, t: f64, y: &[f64]) -> f64 {
        let rt = gas_constant() * t;
        y.iter()
            .zip(&self.species)
            .map(|(y, s)| y * s.thermo.h_rt(t) * rt / s.molar_mass)
            .sum()
    }

    /// Specific isobaric heat capacity Σ Yₖ c°ₚ,ₖ/Wₖ (J kg⁻¹ K⁻¹) at T (K).
    pub fn cp_mass(&self, t: f64, y: &[f64]) -> f64 {
        let r = gas_constant();
        y.iter()
            .zip(&self.species)
            .map(|(y, s)| y * s.thermo.cp_r(t) * r / s.molar_mass)
            .sum()
    }

    /// Molar entropy of the mixture (J mol⁻¹ K⁻¹) at T (K), p (Pa):
    /// Σ xₖ (S°ₖ − R ln(xₖ p/p°)).
    pub fn entropy_mole(&self, t: f64, p: f64, x: &[f64]) -> f64 {
        let r = gas_constant();
        let p0 = self.reference_pressure;
        x.iter()
            .zip(&self.species)
            .filter(|(x, _)| **x > 0.0)
            .map(|(x, s)| x * r * (s.thermo.s_r(t) - (x * p / p0).ln()))
            .sum()
    }
}

/// A homogeneous ideal-gas mixture state: temperature, pressure and
/// composition (mole fractions, dimensionless, summing to one).
#[derive(Debug, Clone, PartialEq)]
pub struct GasState {
    /// Temperature.
    pub temperature: ThermodynamicTemperature,
    /// Pressure.
    pub pressure: Pressure,
    /// Mole fractions, in the order of the mechanism's species.
    pub mole_fractions: Vec<f64>,
}

impl GasState {
    /// Mean molar mass.
    pub fn mean_molar_mass(&self, mech: &Mechanism) -> MolarMass {
        MolarMass::new::<kilogram_per_mole>(mech.mean_molar_mass_x(&self.mole_fractions))
    }

    /// Mass density ρ = p W̄ / (RT).
    pub fn density(&self, mech: &Mechanism) -> MassDensity {
        let t = self.temperature.get::<kelvin>();
        let p = self.pressure.get::<pascal>();
        MassDensity::new::<kilogram_per_cubic_meter>(
            p * mech.mean_molar_mass_x(&self.mole_fractions) / (gas_constant() * t),
        )
    }

    /// Specific enthalpy (including enthalpies of formation).
    pub fn enthalpy_mass(&self, mech: &Mechanism) -> AvailableEnergy {
        let y = mech.x_to_y(&self.mole_fractions);
        AvailableEnergy::new::<joule_per_kilogram>(
            mech.enthalpy_mass(self.temperature.get::<kelvin>(), &y),
        )
    }

    /// Specific isobaric heat capacity (frozen composition).
    pub fn cp_mass(&self, mech: &Mechanism) -> SpecificHeatCapacity {
        let y = mech.x_to_y(&self.mole_fractions);
        SpecificHeatCapacity::new::<joule_per_kilogram_kelvin>(
            mech.cp_mass(self.temperature.get::<kelvin>(), &y),
        )
    }

    /// Element amounts per mole of mixture: bᵢ = Σₖ aᵢₖ xₖ.
    pub fn element_amounts(&self, mech: &Mechanism) -> Vec<f64> {
        mech.element_matrix()
            .iter()
            .map(|row| {
                row.iter()
                    .zip(&self.mole_fractions)
                    .map(|(a, x)| a * x)
                    .sum()
            })
            .collect()
    }
}
