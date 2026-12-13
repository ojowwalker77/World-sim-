//! Specific enthalpies of water substance in the reference shared with the
//! surface models: liquid water at its triple point has u = s = 0
//! (IAPWS-95, TEOS-10 and IAPWS-06 all use it), so h_l(T_t, p_t) = p_t v
//! ≈ 0.61 J kg⁻¹. Evaluated at the standard pressure 101 325 Pa, as the
//! surface books them.
//!
//! - Liquid: the TEOS-10 / IAPWS-09 Gibbs function of pure water,
//!   h = g − T ∂g/∂T ([`worldsim_thermo::seawater::water_part_si`]).
//! - Ice: IAPWS-06 ice Ih ([`worldsim_thermo::ice::ice_ih`]); above the
//!   triple-point temperature (melting snow) evaluated at 273.16 K.
//! - Vapour: the model's ideal vapour, h_v(T) = h_l(T_t) + L_v(T_t) +
//!   c_p,v (T − T_t), with L_v from `humid_air` (Clausius–Clapeyron on the
//!   IAPWS saturation curve). Its slope is the model's c_p,v, so the
//!   vapour term of E_R is a constant per kg and the dynamics conserve
//!   E_R as they conserve E. Away from the triple point h_v − h_l differs
//!   from L_v(T) by (c_p,v + c_l − dL_v/dT)-type terms (≲ 1 kJ/kg over the
//!   atmosphere's range); that difference shows up, per kg condensed, in
//!   the reported precipitation enthalpy.
//!
//! The model's total energy E counts vapour as c_p,v T and condensate as
//! dry air (c_p T, inside the 1 − q of c_p,m), so the energy in this
//! reference is E_R = E + Σ m [q (h_v − c_p,v T) + (q_c, q_i)(h_l, h_i − c_p T)]
//! ([`crate::primitive::PrimitiveEquations::water_reference_energy`]).
//!
//! Model card: `docs/models/primitive-equations.md` (energy reference).

use worldsim_thermo::humid_air;
use worldsim_thermo::ice::{ice_ih, TRIPLE_POINT_TEMPERATURE};
use worldsim_thermo::seawater::{water_part_si, STANDARD_PRESSURE};
use worldsim_units::prelude::*;
use worldsim_units::si::thermodynamic_temperature::kelvin;
use worldsim_units::si::{available_energy::joule_per_kilogram, pressure::pascal};

/// Specific enthalpy of liquid water at T (K) and 101 325 Pa, J kg⁻¹.
pub fn liquid(t: f64) -> f64 {
    let d = water_part_si(t, STANDARD_PRESSURE);
    d.g - t * d.g_t
}

/// Specific enthalpy of ice Ih at T (K, at most 273.16) and 101 325 Pa,
/// J kg⁻¹.
pub fn ice(t: f64) -> f64 {
    let t = t.min(TRIPLE_POINT_TEMPERATURE);
    ice_ih(
        ThermodynamicTemperature::new::<kelvin>(t),
        Pressure::new::<pascal>(STANDARD_PRESSURE),
    )
    .expect("ice Ih state in range")
    .enthalpy()
    .get::<joule_per_kilogram>()
}

/// Specific enthalpy of water vapour at T (K), J kg⁻¹, for the model's
/// ideal vapour of constant heat capacity `cp_vapour`:
/// h_v(T) = h_l(T_t) + L_v(T_t) + c_p,v (T − T_t), anchored at the triple
/// point to the liquid and the latent heat of vaporisation there. Within
/// the model it moves with T exactly as E counts vapour (c_p,v T), so
/// E_R is an invariant of the adiabatic dynamics. Against saturated
/// IAPWS-95 vapour it differs by −0.37 kJ/kg at the triple point (the
/// Clausius–Clapeyron L_v there) and −0.18 to +0.59 kJ/kg at 280–300 K.
pub fn vapour(t: f64, cp_vapour: f64) -> f64 {
    let tt = TRIPLE_POINT_TEMPERATURE;
    liquid(tt) + humid_air::latent_heat_vaporization_si(tt) + cp_vapour * (t - tt)
}
