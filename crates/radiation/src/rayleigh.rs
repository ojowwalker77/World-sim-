//! Rayleigh scattering by dry air molecules.
//!
//! Follows Bodhaine, Wood, Dutton & Slusser, "On Rayleigh optical depth
//! calculations", J. Atmos. Oceanic Technol. 16, 1854–1861 (1999),
//! doi:10.1175/1520-0426(1999)016<1854:ORODC>2.0.CO;2:
//!
//! - refractive index of standard air (Peck & Reeder, J. Opt. Soc. Am. 62,
//!   958 (1972)), Bodhaine eq. 18, scaled to other CO₂ amounts with eq. 19:
//!   ```text
//!   (n₃₀₀ − 1)·10⁸ = 8060.51 + 2480990/(132.274 − λ⁻²) + 17455.7/(39.32957 − λ⁻²)   (λ in µm)
//!   (n − 1) = (n₃₀₀ − 1) [1 + 0.54 (C − 0.0003)]                                 (C in mol/mol)
//!   ```
//! - King correction factors of Bates (1984), Bodhaine eqs. 5, 6, 23:
//!   F(N₂) = 1.034 + 3.17·10⁻⁴ λ⁻², F(O₂) = 1.096 + 1.385·10⁻³ λ⁻² + 1.448·10⁻⁴ λ⁻⁴,
//!   F(Ar) = 1.00, F(CO₂) = 1.15, volume-weighted with 78.084 % N₂, 20.946 % O₂,
//!   0.934 % Ar and C·100 % CO₂;
//! - scattering cross section per molecule (eq. 22)
//!   ```text
//!   σ = 24 π³ (n² − 1)² / (λ⁴ N_s² (n² + 2)²) · F_air
//!   ```
//!   with N_s the number density of the air the refractive index refers to
//!   (288.15 K, 1013.25 hPa), here p/(kT) from the CODATA constants;
//! - optical depth of a layer of pressure thickness Δp (eq. 25 in SI):
//!   τ = σ Δp N_A / (m_a g), with m_a = (15.0556 C + 28.9595) g mol⁻¹ the
//!   mean molar mass of dry air (Bodhaine's linear fit to eq. 17).
//!
//! The angular distribution is the Rayleigh phase function with
//! depolarisation, whose asymmetry parameter is zero, so in a two-stream
//! model Rayleigh scattering enters only through τ and single-scattering
//! albedo 1.
//!
//! Model card: `docs/models/radiative-transfer.md`.

use std::f64::consts::PI;
use worldsim_constants::si;

/// Volume percentages of N₂, O₂ and Ar in dry air used by Bodhaine et al.
/// (1999), eq. 23.
const PERCENT_N2: f64 = 78.084;
const PERCENT_O2: f64 = 20.946;
const PERCENT_AR: f64 = 0.934;

/// Temperature and pressure of "standard air" for the refractive index
/// (Peck & Reeder 1972; Bodhaine et al. 1999, §2): 15 °C, 1013.25 hPa.
const STANDARD_AIR_T: f64 = 288.15;
const STANDARD_AIR_P: f64 = 101_325.0;

/// Refractivity n − 1 of dry air at 288.15 K and 1013.25 hPa
/// (`lambda` in m, `co2` volume mixing ratio in mol/mol).
pub fn refractivity(lambda: f64, co2: f64) -> f64 {
    let inv2 = 1.0 / (lambda * 1e6).powi(2); // λ⁻² in µm⁻²
    let n300 = 1e-8 * (8060.51 + 2_480_990.0 / (132.274 - inv2) + 17455.7 / (39.32957 - inv2));
    n300 * (1.0 + 0.54 * (co2 - 0.0003))
}

/// King correction factor F_air of dry air (Bates 1984 via Bodhaine eq. 23).
pub fn king_factor(lambda: f64, co2: f64) -> f64 {
    let inv2 = 1.0 / (lambda * 1e6).powi(2);
    let f_n2 = 1.034 + 3.17e-4 * inv2;
    let f_o2 = 1.096 + 1.385e-3 * inv2 + 1.448e-4 * inv2 * inv2;
    let c = 100.0 * co2;
    (PERCENT_N2 * f_n2 + PERCENT_O2 * f_o2 + PERCENT_AR * 1.00 + c * 1.15)
        / (PERCENT_N2 + PERCENT_O2 + PERCENT_AR + c)
}

/// Rayleigh scattering cross section per molecule of dry air, m²
/// (`lambda` in m, `co2` in mol/mol).
pub fn cross_section(lambda: f64, co2: f64) -> f64 {
    let n = 1.0 + refractivity(lambda, co2);
    let n2 = n * n;
    let ns = STANDARD_AIR_P / (si::K * STANDARD_AIR_T);
    24.0 * PI.powi(3) * (n2 - 1.0).powi(2) / (lambda.powi(4) * ns * ns * (n2 + 2.0).powi(2))
        * king_factor(lambda, co2)
}

/// Mean molar mass of dry air, kg mol⁻¹, as a function of the CO₂ volume
/// mixing ratio (Bodhaine et al. 1999, §4, linear fit to their eq. 17).
pub fn dry_air_molar_mass(co2: f64) -> f64 {
    (15.0556 * co2 + 28.9595) * 1e-3
}

/// Rayleigh optical depth of a layer of dry air of pressure thickness `dp`
/// (Pa) under gravity `g` (m s⁻²): τ = σ Δp N_A / (m_a g).
pub fn optical_depth(lambda: f64, co2: f64, dp: f64, g: f64) -> f64 {
    cross_section(lambda, co2) * dp * si::N_A / (dry_air_molar_mass(co2) * g)
}

/// Effective gravity of the Rayleigh-scattering column used by Bodhaine et
/// al. (1999) eqs. 10, 11 and 26: g at the mass-weighted height
/// z_c = 0.73737 z + 5517.56 m above a site at height `z` (m) and latitude
/// `lat` (rad), from the Smithsonian Meteorological Tables (List 1968).
/// Returns m s⁻². Used to reproduce their published optical depths.
pub fn bodhaine_column_gravity(lat: f64, z: f64) -> f64 {
    let c2 = (2.0 * lat).cos();
    let g0 = 980.6160 * (1.0 - 0.002637 * c2 + 0.0000059 * c2 * c2);
    let zc = 0.73737 * z + 5517.56;
    let g = g0 - (3.085462e-4 + 2.27e-7 * c2) * zc + (7.254e-11 + 1.0e-13 * c2) * zc * zc
        - (1.517e-17 + 6e-20 * c2) * zc * zc * zc;
    g * 1e-2
}
