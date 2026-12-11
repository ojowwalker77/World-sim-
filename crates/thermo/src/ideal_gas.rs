//! The ideal gas: p V = n R_m T, and Dalton's law for mixtures.
//!
//! An ideal gas is the zero-density limit of every real fluid: point
//! particles without interactions. It is exact as ρ → 0 and a good
//! approximation when the compressibility factor Z = p/(ρRT) is close to 1
//! (for real fluids Z − 1 ≈ Bρ, with B the second virial coefficient; see
//! [`crate::HelmholtzFluid::second_virial_coefficient`]). The caloric part
//! (c_p°(T)) is species-specific and comes from the ideal part φ° of each
//! species' equation of state, not from this module.
//!
//! Sources: R_m = N_A k and k from CODATA 2022 (exact in the 2019 SI);
//! e.g. Atkins & de Paula, *Physical Chemistry*, 11th ed. (2018), §1A–1B.
//! Model card: `docs/models/ideal-gas.md`.

use worldsim_constants::typed;
use worldsim_units::derived::PerAmount;
use worldsim_units::prelude::*;

/// Molar gas constant R_m = N_A k (exact, CODATA 2022).
pub fn molar_gas_constant() -> MolarHeatCapacity {
    typed::molar_gas_constant()
}

/// Specific gas constant R = R_m / M of a species of molar mass M.
pub fn specific_gas_constant(molar_mass: MolarMass) -> SpecificHeatCapacity {
    molar_gas_constant() / molar_mass
}

/// Pressure of n moles in volume V at temperature T: p = n R_m T / V.
pub fn pressure(
    amount: AmountOfSubstance,
    temperature: ThermodynamicTemperature,
    volume: Volume,
) -> Pressure {
    amount * molar_gas_constant() * temperature / volume
}

/// Mass density at (p, T) for molar mass M: ρ = p M / (R_m T).
pub fn density(
    pressure: Pressure,
    temperature: ThermodynamicTemperature,
    molar_mass: MolarMass,
) -> MassDensity {
    pressure * molar_mass / (molar_gas_constant() * temperature)
}

/// Molar volume V_m = R_m T / p.
pub fn molar_volume(pressure: Pressure, temperature: ThermodynamicTemperature) -> MolarVolume {
    molar_gas_constant() * temperature / pressure
}

/// Number density n = p / (k T) (molecules per cubic metre).
pub fn number_density(
    pressure: Pressure,
    temperature: ThermodynamicTemperature,
) -> VolumetricNumberDensity {
    // `into` converts the generic quantity kind to the number-density kind.
    (pressure / (typed::boltzmann() * temperature)).into()
}

/// Avogadro constant N_A (exact), re-exported for mole/molecule conversions.
pub fn avogadro() -> PerAmount {
    typed::avogadro()
}

/// Partial pressures of an ideal-gas mixture by Dalton's law: pᵢ = xᵢ p.
/// `mole_fractions` must be non-negative and sum to 1 within 1e-12.
pub fn partial_pressures(total: Pressure, mole_fractions: &[f64]) -> Option<Vec<Pressure>> {
    let sum: f64 = mole_fractions.iter().sum();
    if mole_fractions.iter().any(|x| !(0.0..=1.0).contains(x)) || (sum - 1.0).abs() > 1e-12 {
        return None;
    }
    Some(mole_fractions.iter().map(|&x| total * x).collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    use worldsim_units::si::{
        amount_of_substance::mole, mass_density::kilogram_per_cubic_meter,
        molar_mass::kilogram_per_mole, molar_volume::cubic_meter_per_mole, pressure::pascal,
        specific_heat_capacity::joule_per_kilogram_kelvin, thermodynamic_temperature::kelvin,
        volume::cubic_meter, volumetric_number_density::per_cubic_meter,
    };

    /// CODATA value and the relative tolerance it supports: these two
    /// entries are exact but printed truncated to 10 digits ("...").
    fn codata(name: &str) -> (f64, f64) {
        let c = worldsim_constants::get(name).unwrap();
        (c.value, if c.truncated { 1e-9 } else { 1e-14 })
    }

    #[test]
    fn molar_volume_matches_codata_at_standard_conditions() {
        // CODATA lists the ideal-gas molar volume at 273.15 K and 101.325 kPa.
        let v = molar_volume(
            Pressure::new::<pascal>(101_325.0),
            ThermodynamicTemperature::new::<kelvin>(273.15),
        );
        let (want, tol) = codata("molar volume of ideal gas (273.15 K, 101.325 kPa)");
        assert!((v.get::<cubic_meter_per_mole>() / want - 1.0).abs() < tol);
    }

    #[test]
    fn number_density_matches_loschmidt_constant() {
        let n = number_density(
            Pressure::new::<pascal>(101_325.0),
            ThermodynamicTemperature::new::<kelvin>(273.15),
        );
        let (want, tol) = codata("Loschmidt constant (273.15 K, 101.325 kPa)");
        assert!((n.get::<per_cubic_meter>() / want - 1.0).abs() < tol);
    }

    #[test]
    fn gas_law_round_trips() {
        let m = MolarMass::new::<kilogram_per_mole>(0.028_013_4); // N₂
        let t = ThermodynamicTemperature::new::<kelvin>(300.0);
        let p = pressure(
            AmountOfSubstance::new::<mole>(2.0),
            t,
            Volume::new::<cubic_meter>(0.05),
        );
        // p = 2 · 8.314 462 618… · 300 / 0.05
        let want = 2.0 * worldsim_constants::exact::molar_gas_constant() * 300.0 / 0.05;
        assert!((p.get::<pascal>() / want - 1.0).abs() < 1e-15);
        let rho = density(p, t, m).get::<kilogram_per_cubic_meter>();
        assert!((rho - 2.0 * 0.028_013_4 / 0.05).abs() < 1e-13);
        let r = specific_gas_constant(m).get::<joule_per_kilogram_kelvin>();
        assert!(
            (r * 0.028_013_4 / worldsim_constants::exact::molar_gas_constant() - 1.0).abs() < 1e-15
        );
    }

    #[test]
    fn dalton_partial_pressures_sum_to_total() {
        let p = Pressure::new::<pascal>(1e5);
        let parts = partial_pressures(p, &[0.78, 0.21, 0.01]).unwrap();
        let sum: f64 = parts.iter().map(|q| q.get::<pascal>()).sum();
        assert!((sum - 1e5).abs() < 1e-9);
        assert!(partial_pressures(p, &[0.5, 0.6]).is_none());
        assert!(partial_pressures(p, &[1.2, -0.2]).is_none());
    }
}
