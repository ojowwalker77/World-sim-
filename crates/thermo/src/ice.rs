//! Ice Ih: the IAPWS-06 Gibbs function g(T, p) and every property from it.
//!
//! ```text
//! g(T, p) = g₀(p) − s₀ T_t τ + T_t Re Σ_{k=1,2} r_k [ (t_k − τ) ln(t_k − τ)
//!           + (t_k + τ) ln(t_k + τ) − 2 t_k ln t_k − τ²/t_k ]
//! g₀(p) = Σ_{k=0}^{4} g₀ₖ (π − π₀)ᵏ,   r₂(p) = Σ_{k=0}^{2} r₂ₖ (π − π₀)ᵏ,
//! τ = T/T_t,  π = p/p_t,  π₀ = p₀/p_t
//! ```
//!
//! with complex constants t₁, t₂, r₁, r₂ₖ. The constant s₀ is the
//! "IAPWS-95 consistent" value, so g of ice and g of liquid water and vapour
//! from IAPWS-95 share one reference state and can be compared directly to
//! find phase equilibria.
//!
//! Sources:
//! - IAPWS R10-06(2009), *Revised Release on the Equation of State 2006 for
//!   H₂O Ice Ih*, <https://www.iapws.org/relguide/Ice-2009.html>.
//! - R. Feistel, W. Wagner, *J. Phys. Chem. Ref. Data* **35**, 1021 (2006),
//!   doi:10.1063/1.2183324.
//!
//! Model card: `docs/models/ice-ih.md`.

use crate::fluid::ThermoError;
use worldsim_units::derived::PressureCoefficient;
use worldsim_units::prelude::*;
use worldsim_units::si::{
    available_energy::joule_per_kilogram, compressibility_coefficient::per_pascal,
    mass_density::kilogram_per_cubic_meter, pressure::pascal,
    specific_heat_capacity::joule_per_kilogram_kelvin, specific_volume::cubic_meter_per_kilogram,
    temperature_coefficient::per_kelvin, thermodynamic_temperature::kelvin,
    velocity::meter_per_second,
};

/// Triple-point temperature T_t, K.
pub const TRIPLE_POINT_TEMPERATURE: f64 = 273.16;
/// Triple-point pressure p_t used by IAPWS-06 and R14-08, Pa (experimental).
pub const TRIPLE_POINT_PRESSURE: f64 = 611.657;
/// Normal pressure p₀, Pa.
const P0: f64 = 101_325.0;
/// Highest pressure of the IAPWS-06 validity range, Pa.
pub const MAX_PRESSURE: f64 = 210.0e6;

/// s₀, J kg⁻¹ K⁻¹ (IAPWS-95-consistent value).
const S0: f64 = -0.332733756492168e4;
/// g₀ₖ, J kg⁻¹.
const G0: [f64; 5] = [
    -0.632020233335886e6,
    0.655022213658955,
    -0.189369929326131e-7,
    0.339746123271053e-14,
    -0.556464869058991e-21,
];
/// t₁ (dimensionless).
const T1: C = C(0.368017112855051e-1, 0.510878114959572e-1);
/// r₁, J kg⁻¹ K⁻¹.
const R1: C = C(0.447050716285388e2, 0.656876847463481e2);
/// t₂ (dimensionless).
const T2: C = C(0.337315741065416, 0.335449415919309);
/// r₂ₖ, J kg⁻¹ K⁻¹.
const R2: [C; 3] = [
    C(-0.725974574329220e2, -0.781008427112870e2),
    C(-0.557107698030123e-4, 0.464578634580806e-4),
    C(0.234801409215913e-10, -0.285651142904972e-10),
];

/// Minimal complex arithmetic for the Gibbs function (principal-branch log).
#[derive(Debug, Clone, Copy, PartialEq)]
struct C(f64, f64);

impl C {
    fn re(x: f64) -> C {
        C(x, 0.0)
    }
    fn add(self, o: C) -> C {
        C(self.0 + o.0, self.1 + o.1)
    }
    fn sub(self, o: C) -> C {
        C(self.0 - o.0, self.1 - o.1)
    }
    fn mul(self, o: C) -> C {
        C(self.0 * o.0 - self.1 * o.1, self.0 * o.1 + self.1 * o.0)
    }
    fn scale(self, s: f64) -> C {
        C(self.0 * s, self.1 * s)
    }
    fn inv(self) -> C {
        let d = self.0 * self.0 + self.1 * self.1;
        C(self.0 / d, -self.1 / d)
    }
    fn ln(self) -> C {
        C(self.0.hypot(self.1).ln(), self.1.atan2(self.0))
    }
}

/// The bracket of the r_k term and its first two τ-derivatives:
/// K = (t − τ)ln(t − τ) + (t + τ)ln(t + τ) − 2t ln t − τ²/t,
/// K_τ = −ln(t − τ) + ln(t + τ) − 2τ/t,  K_ττ = 1/(t − τ) + 1/(t + τ) − 2/t.
fn bracket(t: C, tau: f64) -> (C, C, C) {
    let tm = t.sub(C::re(tau));
    let tp = t.add(C::re(tau));
    let k = tm
        .mul(tm.ln())
        .add(tp.mul(tp.ln()))
        .sub(t.mul(t.ln()).scale(2.0))
        .sub(t.inv().scale(tau * tau));
    let k_t = tp.ln().sub(tm.ln()).sub(t.inv().scale(2.0 * tau));
    let k_tt = tm.inv().add(tp.inv()).sub(t.inv().scale(2.0));
    (k, k_t, k_tt)
}

/// An ice Ih state (T, p) with g and its derivatives (SI kernel values).
#[derive(Debug, Clone, Copy)]
pub struct IceState {
    t: f64,
    p: f64,
    /// g, J kg⁻¹
    g: f64,
    /// (∂g/∂T)_p, J kg⁻¹ K⁻¹
    g_t: f64,
    /// (∂g/∂p)_T, m³ kg⁻¹
    g_p: f64,
    /// ∂²g/∂T², J kg⁻¹ K⁻²
    g_tt: f64,
    /// ∂²g/∂T∂p, m³ kg⁻¹ K⁻¹
    g_tp: f64,
    /// ∂²g/∂p², m³ kg⁻¹ Pa⁻¹
    g_pp: f64,
}

/// Ice Ih from IAPWS-06, checked against its validity range
/// (0 < T ≤ 273.16 K, 0 < p ≤ 210 MPa). States outside the ice Ih
/// stability field but inside this box are metastable ice; use
/// [`crate::phase::stable_phase`] to find which phase is stable.
pub fn ice_ih(
    temperature: ThermodynamicTemperature,
    pressure: Pressure,
) -> Result<IceState, ThermoError> {
    let t = temperature.get::<kelvin>();
    let p = pressure.get::<pascal>();
    if !(t > 0.0 && t <= TRIPLE_POINT_TEMPERATURE && p > 0.0 && p <= MAX_PRESSURE) {
        return Err(ThermoError::OutsideValidity {
            temperature: t,
            pressure: p,
        });
    }
    Ok(ice_ih_si(t, p))
}

/// IAPWS-06 without range checks (equilibrium solvers step slightly past
/// the box while iterating).
pub(crate) fn ice_ih_si(t: f64, p: f64) -> IceState {
    let tt = TRIPLE_POINT_TEMPERATURE;
    let tau = t / tt;
    let dp = (p - P0) / TRIPLE_POINT_PRESSURE; // π − π₀
    let pt = TRIPLE_POINT_PRESSURE;

    let mut g0 = 0.0;
    let mut g0_p = 0.0;
    let mut g0_pp = 0.0;
    for (k, &c) in G0.iter().enumerate() {
        let kf = k as f64;
        g0 += c * dp.powi(k as i32);
        if k >= 1 {
            g0_p += c * kf * dp.powi(k as i32 - 1) / pt;
        }
        if k >= 2 {
            g0_pp += c * kf * (kf - 1.0) * dp.powi(k as i32 - 2) / (pt * pt);
        }
    }
    let r2 = R2[0].add(R2[1].scale(dp)).add(R2[2].scale(dp * dp));
    let r2_p = R2[1].add(R2[2].scale(2.0 * dp)).scale(1.0 / pt);
    let r2_pp = R2[2].scale(2.0 / (pt * pt));

    let (k1, k1_t, k1_tt) = bracket(T1, tau);
    let (k2, k2_t, k2_tt) = bracket(T2, tau);

    let g = g0 - S0 * tt * tau + tt * R1.mul(k1).add(r2.mul(k2)).0;
    // d/dT = (1/T_t) d/dτ
    let g_t = -S0 + R1.mul(k1_t).add(r2.mul(k2_t)).0;
    let g_tt = R1.mul(k1_tt).add(r2.mul(k2_tt)).0 / tt;
    let g_p = g0_p + tt * r2_p.mul(k2).0;
    let g_tp = r2_p.mul(k2_t).0;
    let g_pp = g0_pp + tt * r2_pp.mul(k2).0;
    IceState {
        t,
        p,
        g,
        g_t,
        g_p,
        g_tt,
        g_tp,
        g_pp,
    }
}

impl IceState {
    pub(crate) fn t_si(&self) -> f64 {
        self.t
    }
    pub(crate) fn p_si(&self) -> f64 {
        self.p
    }
    pub(crate) fn g_si(&self) -> f64 {
        self.g
    }
    pub(crate) fn s_si(&self) -> f64 {
        -self.g_t
    }
    pub(crate) fn h_si(&self) -> f64 {
        self.g - self.t * self.g_t
    }
    pub(crate) fn v_si(&self) -> f64 {
        self.g_p
    }
    pub(crate) fn cp_si(&self) -> f64 {
        -self.t * self.g_tt
    }

    /// Temperature.
    pub fn temperature(&self) -> ThermodynamicTemperature {
        ThermodynamicTemperature::new::<kelvin>(self.t)
    }
    /// Pressure.
    pub fn pressure(&self) -> Pressure {
        Pressure::new::<pascal>(self.p)
    }
    /// Specific Gibbs energy g.
    pub fn gibbs_energy(&self) -> AvailableEnergy {
        AvailableEnergy::new::<joule_per_kilogram>(self.g)
    }
    /// Specific volume v = (∂g/∂p)_T.
    pub fn specific_volume(&self) -> SpecificVolume {
        SpecificVolume::new::<cubic_meter_per_kilogram>(self.g_p)
    }
    /// Density ρ = 1/v.
    pub fn density(&self) -> MassDensity {
        MassDensity::new::<kilogram_per_cubic_meter>(1.0 / self.g_p)
    }
    /// Specific entropy s = −(∂g/∂T)_p.
    pub fn entropy(&self) -> SpecificHeatCapacity {
        SpecificHeatCapacity::new::<joule_per_kilogram_kelvin>(self.s_si())
    }
    /// Specific enthalpy h = g − T(∂g/∂T)_p.
    pub fn enthalpy(&self) -> AvailableEnergy {
        AvailableEnergy::new::<joule_per_kilogram>(self.h_si())
    }
    /// Specific internal energy u = g − T g_T − p g_p.
    pub fn internal_energy(&self) -> AvailableEnergy {
        AvailableEnergy::new::<joule_per_kilogram>(self.h_si() - self.p * self.g_p)
    }
    /// Specific Helmholtz energy f = g − p g_p.
    pub fn helmholtz_energy(&self) -> AvailableEnergy {
        AvailableEnergy::new::<joule_per_kilogram>(self.g - self.p * self.g_p)
    }
    /// Specific isobaric heat capacity c_p = −T g_TT.
    pub fn isobaric_heat_capacity(&self) -> SpecificHeatCapacity {
        SpecificHeatCapacity::new::<joule_per_kilogram_kelvin>(self.cp_si())
    }
    /// Cubic expansion coefficient α = g_Tp / g_p.
    pub fn thermal_expansion_coefficient(&self) -> TemperatureCoefficient {
        TemperatureCoefficient::new::<per_kelvin>(self.g_tp / self.g_p)
    }
    /// Isothermal compressibility κ_T = −g_pp / g_p.
    pub fn isothermal_compressibility(&self) -> CompressibilityCoefficient {
        CompressibilityCoefficient::new::<per_pascal>(-self.g_pp / self.g_p)
    }
    /// Isentropic compressibility κ_s = (g_Tp² − g_TT g_pp)/(g_p g_TT).
    pub fn isentropic_compressibility(&self) -> CompressibilityCoefficient {
        CompressibilityCoefficient::new::<per_pascal>(
            (self.g_tp * self.g_tp - self.g_tt * self.g_pp) / (self.g_p * self.g_tt),
        )
    }
    /// Pressure coefficient β = (∂p/∂T)_v = −g_Tp / g_pp.
    pub fn pressure_coefficient(&self) -> PressureCoefficient {
        PressureCoefficient {
            dimension: core::marker::PhantomData,
            units: core::marker::PhantomData,
            value: -self.g_tp / self.g_pp,
        }
    }
    /// Thermodynamic bulk sound speed √(K_s/ρ) = 1/√(ρ κ_s). This is not
    /// the speed of elastic waves in solid ice, which also depends on the
    /// shear modulus (not part of IAPWS-06).
    pub fn bulk_sound_speed(&self) -> Velocity {
        let ks = self.isentropic_compressibility().get::<per_pascal>();
        Velocity::new::<meter_per_second>((self.g_p / ks).sqrt())
    }
}
