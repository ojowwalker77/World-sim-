//! Moist-air thermodynamics for atmosphere models: saturation vapour
//! pressure over liquid water and over ice, latent heats of vaporisation
//! and sublimation, the enhancement factor of water vapour in air, and
//! saturation specific humidity.
//!
//! ```text
//! e_s,liq(T):  Wagner–Pruß (IAPWS SR1-86) for T ≥ 273.16 K;
//!              Murphy & Koop (2005) eq. 10 for supercooled water below
//! e_s,ice(T):  IAPWS R14-08 sublimation curve
//! L = T (v_vap − v_cond) de_s/dT          (Clausius–Clapeyron, exact)
//! v_vap = R_v T/e_s + B_ww(T)             (IAPWS-95 second virial)
//! ln f = v_c (p − e_s)/(R T) + B_ww e_s/(R T)
//!        − (p/(R T)) [2(x_v B_ww + x_a B_aw) − B_m]
//! B_m = x_a² B_aa + 2 x_a x_v B_aw + x_v² B_ww,   x_v = f e_s/p
//! q_s = ε e/(p − (1 − ε) e),   e = f e_s,   ε = M_w/M_a
//! ```
//!
//! The enhancement factor follows from equal chemical potential of water
//! in the condensed phase (Poynting correction with molar volume v_c) and
//! in the gas mixture, with second virial coefficients for water–water
//! (IAPWS-95), air–air (Lemmon et al. 2000 equation of state) and
//! air–water (Harvey & Huang 2007, as adopted by IAPWS for humid air).
//! Third virial terms, dissolved air and liquid compressibility are
//! neglected; against the full ASHRAE RP-1485 treatment that changes f by
//! at most 1.5e-4 up to 1 atm and 4e-4 at 0.3 MPa (the checked limit).
//!
//! Sources:
//! - W. Wagner, A. Pruß, *J. Phys. Chem. Ref. Data* **22**, 783 (1993)
//!   (IAPWS SR1-86(1992) saturation equations).
//! - IAPWS R14-08(2011), sublimation pressure of ice Ih.
//! - D. M. Murphy, T. Koop, *Q. J. R. Meteorol. Soc.* **131**, 1539 (2005),
//!   doi:10.1256/qj.04.94.
//! - A. H. Harvey, P. H. Huang, *Int. J. Thermophys.* **28**, 556 (2007),
//!   doi:10.1007/s10765-007-0197-8 (B_aw).
//! - E. W. Lemmon, R. T. Jacobsen, S. G. Penoncello, D. G. Friend,
//!   *J. Phys. Chem. Ref. Data* **29**, 331 (2000) (dry air; B_aa).
//! - A. Picard, R. S. Davis, M. Gläser, K. Fujii, *Metrologia* **45**, 149
//!   (2008) (CIPM-2007; molar mass of dry air).
//! - R. W. Hyland, *J. Res. NBS* **79A**, 551 (1975) (enhancement factor
//!   tables used for verification).
//!
//! Model card: `docs/models/humid-air.md`.

use crate::fluid::ThermoError;
use crate::iapws95::{saturation_densities_aux_si, saturation_pressure_aux_slope_si, WATER};
use crate::ice::{ice_ih_si, TRIPLE_POINT_TEMPERATURE};
use crate::ideal_gas::molar_gas_constant;
use crate::phase::sublimation_pressure_slope_si;
use worldsim_units::prelude::*;
use worldsim_units::si::{
    available_energy::joule_per_kilogram, molar_heat_capacity::joule_per_kelvin_mole,
    pressure::pascal, ratio::ratio, thermodynamic_temperature::kelvin,
};

/// Molar mass of dry air, kg/mol: CIPM-2007 (Picard et al. 2008) for
/// x_CO₂ = 0.0004, the value IAPWS and TEOS-10 use for humid air. This is
/// the M_a of every function in this module.
pub const DRY_AIR_MOLAR_MASS: f64 = 0.028_965_46;
/// Molar mass of the Lemmon et al. (2000) reference composition of dry
/// air, kg/mol (used by that equation of state only).
pub const DRY_AIR_MOLAR_MASS_LEMMON2000: f64 = 0.028_958_6;

/// Lowest temperature of the Murphy–Koop supercooled-water equation, K.
pub const MIN_TEMPERATURE_LIQUID: f64 = 123.0;
/// Lowest temperature of the R14-08 sublimation equation, K.
pub const MIN_TEMPERATURE_ICE: f64 = 50.0;
/// Temperature range of B_aw as adopted by IAPWS for humid air, K.
pub const ENHANCEMENT_TEMPERATURE_RANGE: (f64, f64) = (193.0, 473.0);
/// Highest total pressure accepted for the enhancement factor, Pa. The
/// second-virial truncation agrees with the full RP-1485 treatment to
/// 1.5e-4 up to 1 atm and 4e-4 at 0.3 MPa, but only to 2e-3 at 1 MPa.
pub const ENHANCEMENT_MAX_PRESSURE: f64 = 3.0e5;

#[inline]
fn r_molar() -> f64 {
    molar_gas_constant().get::<joule_per_kelvin_mole>()
}

/// Murphy & Koop (2005) eq. 10: ln e and d ln e/dT over supercooled water.
#[inline]
fn murphy_koop_liquid(t: f64) -> (f64, f64) {
    let a = 54.842_763 - 6763.22 / t - 4.210 * t.ln() + 0.000_367 * t;
    let da = 6763.22 / (t * t) - 4.210 / t + 0.000_367;
    let b = 53.878 - 1331.22 / t - 9.445_23 * t.ln() + 0.014_025 * t;
    let db = 1331.22 / (t * t) - 9.445_23 / t + 0.014_025;
    let th = (0.0415 * (t - 218.8)).tanh();
    let dth = 0.0415 * (1.0 - th * th);
    (a + th * b, da + dth * b + th * db)
}

/// Saturation vapour pressure over liquid water and its slope
/// (Pa, Pa/K), without range checks.
#[inline]
pub fn saturation_vapor_pressure_liquid_slope_si(t: f64) -> (f64, f64) {
    if t >= TRIPLE_POINT_TEMPERATURE {
        saturation_pressure_aux_slope_si(t)
    } else {
        let (lne, dlne) = murphy_koop_liquid(t);
        let e = lne.exp();
        (e, e * dlne)
    }
}

/// Saturation vapour pressure over liquid water (supercooled below
/// 273.16 K), Pa, without range checks.
#[inline]
pub fn saturation_vapor_pressure_liquid_si(t: f64) -> f64 {
    saturation_vapor_pressure_liquid_slope_si(t).0
}

/// Saturation vapour pressure over ice Ih (IAPWS R14-08), Pa, without
/// range checks.
#[inline]
pub fn saturation_vapor_pressure_ice_si(t: f64) -> f64 {
    sublimation_pressure_slope_si(t).0
}

/// Specific volume of saturated vapour from the IAPWS-95 second virial
/// coefficient, v = R_v T/e + B (m³/kg).
#[inline]
fn vapor_volume_si(t: f64, e: f64) -> f64 {
    let b = WATER.second_virial_coefficient_si(t);
    WATER.specific_gas_constant * t / e + b
}

/// Lowest temperature at which the liquid volume is evaluated, K: the
/// homogeneous ice-nucleation limit of bulk water at 0.1 MPa (about
/// 235 K; Kanno, Speedy & Angell, Science 189, 880 (1975)), below which
/// no liquid density is measured.
pub const LIQUID_VOLUME_MIN_TEMPERATURE: f64 = 235.0;

/// Specific volume of liquid water on the saturation line (SR1-86
/// auxiliary density), m³/kg. Below 273.16 K the correlation is
/// extrapolated, and below [`LIQUID_VOLUME_MIN_TEMPERATURE`] it is held at
/// its value there: the extrapolated polynomial crosses zero at 185.9 K
/// (ρ′ = 980, 644, 5.6 kg m⁻³ at 240, 200, 186 K), which made the
/// enhancement factor and L_v diverge. The liquid volume enters only the
/// Poynting term of f (v′(p − e_s)/RT < 3 × 10⁻⁴ for p ≤ 0.3 MPa) and
/// L_v (v′/v″ < 10⁻⁸ below 235 K), so the held value is immaterial there.
#[inline]
fn liquid_volume_si(t: f64) -> f64 {
    1.0 / saturation_densities_aux_si(t.max(LIQUID_VOLUME_MIN_TEMPERATURE)).0
}

/// Latent heat of vaporisation (J/kg) by Clausius–Clapeyron, without range
/// checks.
#[inline]
pub fn latent_heat_vaporization_si(t: f64) -> f64 {
    let (e, de) = saturation_vapor_pressure_liquid_slope_si(t);
    t * (vapor_volume_si(t, e) - liquid_volume_si(t)) * de
}

/// Latent heat of sublimation of ice Ih (J/kg) by Clausius–Clapeyron,
/// without range checks.
#[inline]
pub fn latent_heat_sublimation_si(t: f64) -> f64 {
    let (e, de) = sublimation_pressure_slope_si(t);
    let v_ice = ice_ih_si(t, e).v_si();
    t * (vapor_volume_si(t, e) - v_ice) * de
}

/// Second virial coefficient of dry air (Lemmon et al. 2000 equation of
/// state, zero-density limit), m³/mol.
#[inline]
pub fn dry_air_second_virial_si(t: f64) -> f64 {
    let tau = 132.6312 / t;
    let s = 0.118_160_747_229 + 0.713_116_392_079 * tau.powf(0.33)
        - 1.618_241_920_67 * tau.powf(1.01)
        - 0.101_365_037_912 * tau.powf(1.6)
        - 0.146_629_609_713 * tau.powf(3.6)
        + 0.014_828_789_197_8 * tau.powf(3.5);
    s / 10_447.7
}

/// Air–water cross second virial coefficient (Harvey & Huang 2007),
/// m³/mol.
#[inline]
pub fn air_water_second_virial_si(t: f64) -> f64 {
    let x = t / 100.0;
    1e-6 * (66.5687 * x.powf(-0.237) - 238.834 * x.powf(-1.048) - 176.755 * x.powf(-3.183))
}

#[inline]
fn enhancement(t: f64, p: f64, e_s: f64, v_c_molar: f64) -> f64 {
    let rt = r_molar() * t;
    let b_ww = WATER.second_virial_coefficient_si(t) * WATER.molar_mass;
    let b_aa = dry_air_second_virial_si(t);
    let b_aw = air_water_second_virial_si(t);
    let fixed = v_c_molar * (p - e_s) / rt + b_ww * e_s / rt;
    let mut f = 1.0;
    for _ in 0..8 {
        let xv = (f * e_s / p).min(1.0);
        let xa = 1.0 - xv;
        let bm = xa * xa * b_aa + 2.0 * xa * xv * b_aw + xv * xv * b_ww;
        f = (fixed - p / rt * (2.0 * (xv * b_ww + xa * b_aw) - bm)).exp();
    }
    f
}

/// Enhancement factor f = x_v p/e_s of water vapour in air saturated over
/// liquid water, at temperature `t` (K) and total pressure `p` (Pa),
/// without range checks.
#[inline]
pub fn enhancement_factor_liquid_si(t: f64, p: f64) -> f64 {
    let e_s = saturation_vapor_pressure_liquid_si(t);
    enhancement(t, p, e_s, liquid_volume_si(t) * WATER.molar_mass)
}

/// Enhancement factor over ice Ih, without range checks.
#[inline]
pub fn enhancement_factor_ice_si(t: f64, p: f64) -> f64 {
    let e_s = saturation_vapor_pressure_ice_si(t);
    enhancement(t, p, e_s, ice_ih_si(t, p).v_si() * WATER.molar_mass)
}

/// ε = M_w/M_a with the CIPM-2007 dry-air molar mass.
pub fn molar_mass_ratio() -> f64 {
    WATER.molar_mass / DRY_AIR_MOLAR_MASS
}

/// Saturation specific humidity q_s = ε e/(p − (1 − ε) e) with
/// e = f e_s (enhancement included), over ice if `over_ice`, without range
/// checks.
#[inline]
pub fn saturation_specific_humidity_si(t: f64, p: f64, over_ice: bool) -> f64 {
    let e = if over_ice {
        enhancement_factor_ice_si(t, p) * saturation_vapor_pressure_ice_si(t)
    } else {
        enhancement_factor_liquid_si(t, p) * saturation_vapor_pressure_liquid_si(t)
    };
    let eps = molar_mass_ratio();
    eps * e / (p - (1.0 - eps) * e)
}

fn outside(t: f64, p: f64) -> ThermoError {
    ThermoError::OutsideValidity {
        temperature: t,
        pressure: p,
    }
}

fn check_liquid(t: f64) -> Result<(), ThermoError> {
    if (MIN_TEMPERATURE_LIQUID..WATER.critical_temperature).contains(&t) {
        Ok(())
    } else {
        Err(outside(t, f64::NAN))
    }
}

fn check_ice(t: f64) -> Result<(), ThermoError> {
    if (MIN_TEMPERATURE_ICE..=TRIPLE_POINT_TEMPERATURE).contains(&t) {
        Ok(())
    } else {
        Err(outside(t, f64::NAN))
    }
}

fn check_mixture(t: f64, p: f64, e_s: f64) -> Result<(), ThermoError> {
    let (lo, hi) = ENHANCEMENT_TEMPERATURE_RANGE;
    if (lo..=hi).contains(&t) && p > e_s && p <= ENHANCEMENT_MAX_PRESSURE {
        Ok(())
    } else {
        Err(outside(t, p))
    }
}

/// Saturation vapour pressure over liquid water, 123 K ≤ T < T_c
/// (supercooled below 273.16 K).
pub fn saturation_vapor_pressure_liquid(
    t: ThermodynamicTemperature,
) -> Result<Pressure, ThermoError> {
    let t = t.get::<kelvin>();
    check_liquid(t)?;
    Ok(Pressure::new::<pascal>(
        saturation_vapor_pressure_liquid_si(t),
    ))
}

/// Saturation vapour pressure over ice Ih, 50 K ≤ T ≤ 273.16 K.
pub fn saturation_vapor_pressure_ice(t: ThermodynamicTemperature) -> Result<Pressure, ThermoError> {
    let t = t.get::<kelvin>();
    check_ice(t)?;
    Ok(Pressure::new::<pascal>(saturation_vapor_pressure_ice_si(t)))
}

/// Latent heat of vaporisation, 123 K ≤ T ≤ 373.15 K (the second-virial
/// vapour volume is verified to that temperature).
pub fn latent_heat_vaporization(
    t: ThermodynamicTemperature,
) -> Result<AvailableEnergy, ThermoError> {
    let t = t.get::<kelvin>();
    if !(MIN_TEMPERATURE_LIQUID..=373.15).contains(&t) {
        return Err(outside(t, f64::NAN));
    }
    Ok(AvailableEnergy::new::<joule_per_kilogram>(
        latent_heat_vaporization_si(t),
    ))
}

/// Latent heat of sublimation of ice Ih, 50 K ≤ T ≤ 273.16 K.
pub fn latent_heat_sublimation(
    t: ThermodynamicTemperature,
) -> Result<AvailableEnergy, ThermoError> {
    let t = t.get::<kelvin>();
    check_ice(t)?;
    Ok(AvailableEnergy::new::<joule_per_kilogram>(
        latent_heat_sublimation_si(t),
    ))
}

/// Enhancement factor over liquid water, 193 K ≤ T ≤ 473 K,
/// e_s < p ≤ 0.3 MPa.
pub fn enhancement_factor_liquid(
    t: ThermodynamicTemperature,
    p: Pressure,
) -> Result<Ratio, ThermoError> {
    let (t, p) = (t.get::<kelvin>(), p.get::<pascal>());
    check_liquid(t)?;
    check_mixture(t, p, saturation_vapor_pressure_liquid_si(t))?;
    Ok(Ratio::new::<ratio>(enhancement_factor_liquid_si(t, p)))
}

/// Enhancement factor over ice Ih, 193 K ≤ T ≤ 273.16 K, e_s < p ≤ 0.3 MPa.
pub fn enhancement_factor_ice(
    t: ThermodynamicTemperature,
    p: Pressure,
) -> Result<Ratio, ThermoError> {
    let (t, p) = (t.get::<kelvin>(), p.get::<pascal>());
    check_ice(t)?;
    check_mixture(t, p, saturation_vapor_pressure_ice_si(t))?;
    Ok(Ratio::new::<ratio>(enhancement_factor_ice_si(t, p)))
}

/// Saturation specific humidity (kg water vapour per kg moist air), with
/// the enhancement factor, over liquid water or ice.
pub fn saturation_specific_humidity(
    t: ThermodynamicTemperature,
    p: Pressure,
    over_ice: bool,
) -> Result<Ratio, ThermoError> {
    let (tt, pp) = (t.get::<kelvin>(), p.get::<pascal>());
    if over_ice {
        enhancement_factor_ice(t, p)?;
    } else {
        enhancement_factor_liquid(t, p)?;
    }
    Ok(Ratio::new::<ratio>(saturation_specific_humidity_si(
        tt, pp, over_ice,
    )))
}
