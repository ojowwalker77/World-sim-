//! The Earth's atmosphere as one call: planet constants, dry air, and the
//! primitive-equation core with all of its moist physics switched on, ready
//! for a climate loop (surface coupling and radiation are added by the
//! caller).
//!
//! - Radius: the mean radius R₁ = (2a + b)/3 = 6 371 008.7714 m of the
//!   Geodetic Reference System 1980 (H. Moritz, "Geodetic Reference System
//!   1980", J. Geodesy 74, 128–133 (2000), Table: derived geometric
//!   constants).
//! - Rotation: ω = 7.292 115 × 10⁻⁵ rad s⁻¹, a GRS80 defining constant
//!   (Moritz 2000).
//! - Gravity: the standard acceleration of gravity g_n = 9.806 65 m s⁻²
//!   (exact by convention; `worldsim-constants`), uniform on the sphere as
//!   the shallow-atmosphere equations assume.
//! - Dry air: R_d = R/M_a with R from CODATA 2022 and M_a = 28.965 46 g
//!   mol⁻¹ of the CIPM-2007 composition (Picard et al., Metrologia 45, 149
//!   (2008)); c_p the ideal-gas heat capacity of the Lemmon et al. (2000)
//!   air equation of state at 273.15 K (1003.68 J kg⁻¹ K⁻¹). Over
//!   200–310 K it varies by −0.13 % to +0.16 %, which the constant-c_p
//!   core neglects.
//!
//! Model card: `docs/models/primitive-equations.md` (Earth preset).

use crate::boundary_layer::BoundaryLayer;
use crate::clouds::{SimpleIce, WarmRain};
use crate::convection::BettsMiller;
use crate::primitive::{DryAir, Moisture, PrimitiveEquations};
use crate::sphere::Planet;
use worldsim_constants::{exact, typed};
use worldsim_thermo::humid_air::DRY_AIR_MOLAR_MASS;
use worldsim_units::prelude::*;
use worldsim_units::si::{
    angular_velocity::radian_per_second, length::meter,
    specific_heat_capacity::joule_per_kilogram_kelvin, thermodynamic_temperature::kelvin,
};

/// GRS80 mean radius R₁, m (Moritz 2000).
pub const MEAN_RADIUS: f64 = 6_371_008.771_4;

/// GRS80 angular velocity ω, rad s⁻¹ (Moritz 2000).
pub const ANGULAR_VELOCITY: f64 = 7.292_115e-5;

/// Temperature at which the constant dry-air c_p is evaluated, K.
pub const CP_REFERENCE_TEMPERATURE: f64 = 273.15;

/// Reference temperature of the semi-implicit scheme, K (above the
/// atmosphere's temperatures, as stability requires; Simmons, Hoskins &
/// Burridge 1978).
pub const SEMI_IMPLICIT_REFERENCE: f64 = 300.0;

/// Ideal-gas part of the Lemmon et al. (2000) equation of state for air
/// (J. Phys. Chem. Ref. Data 29, 331–385, Eq. 24 and Table 12; as
/// transcribed in CoolProp's `Air.json`): reducing temperature T_j and the
/// coefficients N₁…N₁₃ that enter c_p⁰.
const LEMMON_TJ: f64 = 132.6312;
/// Power terms N_i τ^(i−4) of α⁰ (i = 1, 2, 3, 6; the τ⁰ and τ¹ terms
/// do not reach c_p⁰): (N_i, exponent).
const LEMMON_POWER: [(f64, f64); 4] = [
    (6.057_194e-8, -3.0),
    (-2.102_747_69e-5, -2.0),
    (-1.588_607_16e-4, -1.0),
    (-1.953_634_2e-4, 1.5),
];
/// N₇ (coefficient of ln τ).
const LEMMON_LOG_TAU: f64 = 2.490_888_032;
/// Planck–Einstein terms N ln[1 − exp(−θτ)]: (N₈, N₁₁) and (N₉, N₁₂).
const LEMMON_EINSTEIN: [(f64, f64); 2] = [(0.791_309_509, 25.363_65), (0.212_236_768, 16.907_41)];
/// N₁₀ ln[2/3 + exp(N₁₃ τ)].
const LEMMON_GENERALIZED: (f64, f64) = (-0.197_938_904, 87.312_79);

/// The Earth as a sphere/// The Earth as a sphere: GRS80 mean radius and rotation, standard gravity.
pub fn planet() -> Planet {
    Planet::new(
        Length::new::<meter>(MEAN_RADIUS),
        AngularVelocity::new::<radian_per_second>(ANGULAR_VELOCITY),
        typed::standard_gravity(),
    )
}

/// Ideal-gas isobaric heat capacity of dry air at T (K), J kg⁻¹ K⁻¹:
/// c_p⁰ = (R/M_a)(1 − τ² ∂²α⁰/∂τ²) with the Lemmon et al. (2000) α⁰,
/// τ = T_j/T. Valid for the correlation's 60–2000 K.
pub fn dry_air_heat_capacity(t: f64) -> f64 {
    let tau = LEMMON_TJ / t;
    // c_v⁰/R = −τ² α⁰_ττ, term by term.
    let mut cv = LEMMON_LOG_TAU;
    for (n, k) in LEMMON_POWER {
        cv -= n * k * (k - 1.0) * tau.powf(k);
    }
    for (n, theta) in LEMMON_EINSTEIN {
        let x = theta * tau;
        let e = (-x).exp();
        cv += n * x * x * e / ((1.0 - e) * (1.0 - e));
    }
    let (n, theta) = LEMMON_GENERALIZED;
    let (c, x) = (2.0 / 3.0, theta * tau);
    // ∂²/∂τ² ln(c + e^{θτ}) = θ² c e^{θτ}/(c + e^{θτ})²; with e^{−θτ}
    // to avoid overflow: θ² c e^{−θτ}/(c e^{−θτ} + 1)².
    let e = (-x).exp();
    cv -= n * x * x * c * e / ((c * e + 1.0) * (c * e + 1.0));
    (1.0 + cv) * exact::molar_gas_constant() / DRY_AIR_MOLAR_MASS
}

/// Dry air: R_d = R/M_a and c_p at [`CP_REFERENCE_TEMPERATURE`].
pub fn dry_air() -> DryAir {
    DryAir::new(
        SpecificHeatCapacity::new::<joule_per_kilogram_kelvin>(
            exact::molar_gas_constant() / DRY_AIR_MOLAR_MASS,
        ),
        SpecificHeatCapacity::new::<joule_per_kilogram_kelvin>(dry_air_heat_capacity(
            CP_REFERENCE_TEMPERATURE,
        )),
    )
}

/// The Earth's atmosphere at truncation T on σ half levels `half_levels`:
/// - water vapour with cloud liquid, cloud ice and snow (Kessler warm rain
///   with the WSM3 ice phase), carried on the grid by the conservative,
///   monotone transport;
/// - semi-implicit time stepping about 300 K;
/// - the Holtslag–Boville boundary layer (with its surface layer) and
///   simplified Betts–Miller convection.
///
/// Radiation (`RadiativeHeating`) and the surface (`set_surface`) are
/// added by the caller; the humidity starts at zero.
pub fn atmosphere(truncation: usize, half_levels: &[f64]) -> PrimitiveEquations {
    PrimitiveEquations::new(truncation, planet(), dry_air(), half_levels)
        .with_moisture(
            Moisture::water_vapour()
                .with_clouds(WarmRain::default().with_ice(SimpleIce::default())),
        )
        .with_grid_point_water()
        .with_semi_implicit(ThermodynamicTemperature::new::<kelvin>(
            SEMI_IMPLICIT_REFERENCE,
        ))
        .with_forcing(BoundaryLayer::new())
        .with_forcing(BettsMiller::default())
}
