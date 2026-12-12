//! Seawater from TEOS-10: the IAPWS-08 Gibbs function of seawater, every
//! thermodynamic property derived from it, Conservative Temperature, the
//! freezing temperature against ice Ih, and the 75-term density used by
//! ocean models ([`roquet`]).
//!
//! ```text
//! g(S_A, t, p) = g^W(t, p) + g^S(S_A, t, p)                       [J/kg]
//! g^W = Σ_jk g_jk y^j z^k                       (IAPWS-09, 41 terms)
//! g^S = Σ_jk g_1jk x² ln x · y^j z^k + Σ_{i≥2,jk} g_ijk x^i y^j z^k
//!                                               (IAPWS-08, 64 terms)
//! x² = S_A / S_u,  S_u = 40 u_PS,  u_PS = 35.16504/35 g/kg,
//! y = (T − 273.15 K)/40 K,  z = (p − 101 325 Pa)/10⁸ Pa
//! ```
//!
//! g^W is the IAPWS-09 polynomial fitted to IAPWS-95 for the oceanographic
//! range (it is what TEOS-10 and the GSW toolbox use); g^S is the IAPWS-08
//! saline part. Properties follow from derivatives: v = g_p, s = −g_T,
//! h = g − T g_T, c_p = −T g_TT, μ_W = g − S_A g_S, and so on.
//!
//! Conservative Temperature Θ is potential enthalpy divided by the fixed
//! c_p⁰ = 3991.867 957 119 63 J kg⁻¹ K⁻¹: Θ = h(S_A, θ, p₀)/c_p⁰, with the
//! potential temperature θ from s(S_A, θ, p₀) = s(S_A, t, p). Θ is
//! conserved under turbulent mixing far better than θ or t (McDougall
//! 2003), which is why ocean models carry Θ as their heat variable. In this crate Θ is carried as a thermodynamic temperature
//! (273.15 K + Θ in °C).
//!
//! Units: salinity is Absolute Salinity S_A as a mass fraction (kg of sea
//! salt per kg of seawater, as [`Ratio`]); pressure is absolute (the
//! oceanographic "sea pressure" is p − 101 325 Pa).
//!
//! Sources:
//! - IAPWS R13-08, *Release on the IAPWS Formulation 2008 for the
//!   Thermodynamic Properties of Seawater* (2008).
//! - IAPWS SR7-09, *Supplementary Release on a Computationally Efficient
//!   Thermodynamic Formulation for Liquid Water for Oceanographic Use* (2009).
//! - R. Feistel, *Deep-Sea Res. I* **55**, 1639 (2008),
//!   doi:10.1016/j.dsr.2008.07.004.
//! - IOC, SCOR, IAPSO, *The international thermodynamic equation of
//!   seawater – 2010* (TEOS-10 manual), Manuals and Guides 56, UNESCO.
//! - T. J. McDougall, *J. Phys. Oceanogr.* **33**, 945 (2003)
//!   (Conservative Temperature).
//!
//! Model card: `docs/models/seawater-teos10.md`.

use crate::fluid::ThermoError;
use crate::ice::ice_ih_si;
use crate::solve::bracketed_from;
use worldsim_units::prelude::*;
use worldsim_units::si::{
    acceleration::meter_per_second_squared, available_energy::joule_per_kilogram,
    compressibility_coefficient::per_pascal, mass_density::kilogram_per_cubic_meter,
    pressure::pascal, ratio::ratio, specific_heat_capacity::joule_per_kilogram_kelvin,
    specific_volume::cubic_meter_per_kilogram, temperature_coefficient::per_kelvin,
    thermodynamic_temperature::kelvin, velocity::meter_per_second,
};

pub mod roquet;

/// Celsius zero, K (the offset in y = (T − 273.15 K)/40 K).
pub const CELSIUS_ZERO: f64 = 273.15;
/// Standard pressure p₀ (one standard atmosphere), Pa.
pub const STANDARD_PRESSURE: f64 = 101_325.0;
/// Standard Ocean Reference Salinity S_SO = 35.165 04 g/kg, as a mass fraction.
pub const STANDARD_OCEAN_SALINITY: f64 = 0.035_165_04;
/// u_PS = 35.165 04/35 g/kg: Reference Salinity per unit Practical Salinity,
/// as a mass fraction.
pub const PRACTICAL_SALINITY_UNIT: f64 = STANDARD_OCEAN_SALINITY / 35.0;
/// c_p⁰, J kg⁻¹ K⁻¹: the exact constant that defines Conservative
/// Temperature (TEOS-10 manual, eq. 3.3.3).
pub const CP0: f64 = 3_991.867_957_119_63;
/// Lowest temperature of the IAPWS-08 validity envelope, K.
pub const MIN_TEMPERATURE: f64 = 261.0;
/// Highest temperature of the IAPWS-08 validity envelope, K.
pub const MAX_TEMPERATURE: f64 = 353.0;
/// Highest Absolute Salinity of the IAPWS-08 validity envelope (120 g/kg).
pub const MAX_SALINITY: f64 = 0.120;
/// Highest sea pressure (p − p₀) of the validity envelope, Pa (10 000 dbar).
pub const MAX_SEA_PRESSURE: f64 = 100.0e6;

/// 1/S_u in (g/kg)⁻¹, S_u = 40 u_PS.
const SFAC_G: f64 = 1.0 / (40.0 * PRACTICAL_SALINITY_UNIT * 1000.0);

#[rustfmt::skip]
mod tables;
use tables::{SALINE, WATER};

/// The IAPWS-08 x² ln x coefficients g_1jk (only j ∈ {0, 1}, k = 0), J/kg.
const SALINE_LOG: [(i32, f64); 2] = [(0, 5812.81456626732), (1, 851.226734946706)];

/// g and its first and second partial derivatives in SI units:
/// S_A as a mass fraction, T in K, p in Pa (absolute).
///
/// This is a documented f64 kernel; the typed interface is
/// [`SeawaterState`].
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct GibbsDerivatives {
    /// g, J kg⁻¹
    pub g: f64,
    /// ∂g/∂S_A, J kg⁻¹
    pub g_s: f64,
    /// ∂g/∂T, J kg⁻¹ K⁻¹
    pub g_t: f64,
    /// ∂g/∂p, m³ kg⁻¹
    pub g_p: f64,
    /// ∂²g/∂S_A², J kg⁻¹
    pub g_ss: f64,
    /// ∂²g/∂S_A∂T, J kg⁻¹ K⁻¹
    pub g_st: f64,
    /// ∂²g/∂S_A∂p, m³ kg⁻¹
    pub g_sp: f64,
    /// ∂²g/∂T², J kg⁻¹ K⁻²
    pub g_tt: f64,
    /// ∂²g/∂T∂p, m³ kg⁻¹ K⁻¹
    pub g_tp: f64,
    /// ∂²g/∂p², m³ kg⁻¹ Pa⁻¹
    pub g_pp: f64,
}

impl std::ops::Add for GibbsDerivatives {
    type Output = Self;
    fn add(self, o: Self) -> Self {
        GibbsDerivatives {
            g: self.g + o.g,
            g_s: self.g_s + o.g_s,
            g_t: self.g_t + o.g_t,
            g_p: self.g_p + o.g_p,
            g_ss: self.g_ss + o.g_ss,
            g_st: self.g_st + o.g_st,
            g_sp: self.g_sp + o.g_sp,
            g_tt: self.g_tt + o.g_tt,
            g_tp: self.g_tp + o.g_tp,
            g_pp: self.g_pp + o.g_pp,
        }
    }
}

/// v⁰ … v⁸ (the tables use exponents up to 7).
#[inline]
fn powers(v: f64) -> [f64; 9] {
    let mut p = [1.0; 9];
    for n in 1..9 {
        p[n] = p[n - 1] * v;
    }
    p
}

/// y^j and its first two derivatives with respect to y (0 where j is
/// too small, so 0⁰ terms behave), from the power table of y.
#[inline]
fn mono(pw: &[f64; 9], j: i32) -> (f64, f64, f64) {
    let ju = j as usize;
    let jf = j as f64;
    let p0 = pw[ju];
    let p1 = if j >= 1 { jf * pw[ju - 1] } else { 0.0 };
    let p2 = if j >= 2 {
        jf * (jf - 1.0) * pw[ju - 2]
    } else {
        0.0
    };
    (p0, p1, p2)
}

/// Scaling of the reduced derivatives: d/dT = (1/40) d/dy,
/// d/dp = 10⁻⁸ d/dz, d/dS_A = 1000 d/dS_g (S_g in g/kg).
const DY: f64 = 1.0 / 40.0;
const DZ: f64 = 1.0e-8;
const DS: f64 = 1000.0;

/// The IAPWS-09 pure-water Gibbs function g^W(T, p) (SR7-09 eq. 1), with
/// derivatives. No range checks.
pub fn water_part_si(t: f64, p: f64) -> GibbsDerivatives {
    let y = (t - CELSIUS_ZERO) * DY;
    let z = (p - STANDARD_PRESSURE) * DZ;
    let (yp, zp) = (powers(y), powers(z));
    let mut d = GibbsDerivatives::default();
    for &(j, k, c) in WATER.iter() {
        let (yj, yj1, yj2) = mono(&yp, j);
        let (zk, zk1, zk2) = mono(&zp, k);
        d.g += c * yj * zk;
        d.g_t += c * yj1 * zk;
        d.g_p += c * yj * zk1;
        d.g_tt += c * yj2 * zk;
        d.g_tp += c * yj1 * zk1;
        d.g_pp += c * yj * zk2;
    }
    d.g_t *= DY;
    d.g_p *= DZ;
    d.g_tt *= DY * DY;
    d.g_tp *= DY * DZ;
    d.g_pp *= DZ * DZ;
    d
}

/// The IAPWS-08 saline Gibbs function g^S(S_A, T, p) (R13-08 eq. 4), with
/// derivatives. No range checks. At S_A = 0 g^S and its T and p
/// derivatives vanish, while g_S → −∞ and g_SS → +∞ (the ideal-solution
/// logarithm).
pub fn saline_part_si(sa: f64, t: f64, p: f64) -> GibbsDerivatives {
    let sg = sa * 1000.0; // g/kg
    let x2 = SFAC_G * sg;
    let x = x2.sqrt();
    let y = (t - CELSIUS_ZERO) * DY;
    let z = (p - STANDARD_PRESSURE) * DZ;
    let (xp, yp, zp) = (powers(x), powers(y), powers(z));
    let mut d = GibbsDerivatives::default();
    // Polynomial part. x^i = x2^(i/2): ∂/∂S_g = (i/2) SFAC x^(i−2),
    // ∂²/∂S_g² = (i/2)(i/2 − 1) SFAC² x^(i−4).
    for &(i, j, k, c) in SALINE.iter() {
        let h = i as f64 / 2.0;
        let xi = xp[i as usize];
        let xs = h * SFAC_G * xp[i as usize - 2];
        let xss = match i {
            2 => 0.0,
            3 => h * (h - 1.0) * SFAC_G * SFAC_G / x,
            _ => h * (h - 1.0) * SFAC_G * SFAC_G * xp[i as usize - 4],
        };
        let (yj, yj1, yj2) = mono(&yp, j);
        let (zk, zk1, zk2) = mono(&zp, k);
        d.g += c * xi * yj * zk;
        d.g_s += c * xs * yj * zk;
        d.g_ss += c * xss * yj * zk;
        d.g_st += c * xs * yj1 * zk;
        d.g_sp += c * xs * yj * zk1;
        d.g_t += c * xi * yj1 * zk;
        d.g_p += c * xi * yj * zk1;
        d.g_tt += c * xi * yj2 * zk;
        d.g_tp += c * xi * yj1 * zk1;
        d.g_pp += c * xi * yj * zk2;
    }
    // x² ln x part: ∂/∂S_g = SFAC (ln x + ½), ∂²/∂S_g² = SFAC/(2 S_g).
    let lnx = x.ln();
    for &(j, c) in SALINE_LOG.iter() {
        let (yj, yj1, yj2) = mono(&yp, j);
        if x > 0.0 {
            d.g += c * x2 * lnx * yj;
            d.g_t += c * x2 * lnx * yj1;
            d.g_tt += c * x2 * lnx * yj2;
        }
        d.g_s += c * SFAC_G * (lnx + 0.5) * yj;
        d.g_st += c * SFAC_G * (lnx + 0.5) * yj1;
        d.g_ss += c * SFAC_G * yj / (2.0 * sg);
    }
    d.g_s *= DS;
    d.g_ss *= DS * DS;
    d.g_st *= DS * DY;
    d.g_sp *= DS * DZ;
    d.g_t *= DY;
    d.g_p *= DZ;
    d.g_tt *= DY * DY;
    d.g_tp *= DY * DZ;
    d.g_pp *= DZ * DZ;
    d
}

/// The TEOS-10 Gibbs function g = g^W + g^S, with derivatives. No range
/// checks.
pub fn gibbs_si(sa: f64, t: f64, p: f64) -> GibbsDerivatives {
    water_part_si(t, p) + saline_part_si(sa, t, p)
}

/// A seawater state (S_A, T, p) with g and its derivatives.
#[derive(Debug, Clone, Copy)]
pub struct SeawaterState {
    sa: f64,
    t: f64,
    p: f64,
    d: GibbsDerivatives,
}

fn check(sa: f64, t: f64, p: f64) -> Result<(), ThermoError> {
    if !(sa.is_finite() && (0.0..=MAX_SALINITY).contains(&sa)) {
        return Err(ThermoError::InvalidInput(
            "Absolute Salinity outside 0..120 g/kg (IAPWS-08 validity)",
        ));
    }
    let sea = p - STANDARD_PRESSURE;
    if !(t.is_finite()
        && p.is_finite()
        && (MIN_TEMPERATURE..=MAX_TEMPERATURE).contains(&t)
        && p > 0.0
        && sea <= MAX_SEA_PRESSURE)
    {
        return Err(ThermoError::OutsideValidity {
            temperature: t,
            pressure: p,
        });
    }
    Ok(())
}

fn sa_si(sa: Ratio) -> f64 {
    sa.get::<ratio>()
}

/// Seawater at Absolute Salinity `sa` (mass fraction), in-situ
/// temperature `t` and absolute pressure `p`, checked against the IAPWS-08
/// validity envelope (0 ≤ S_A ≤ 120 g/kg, 261 K ≤ T ≤ 353 K, sea pressure
/// ≤ 100 MPa). The release is most accurate in its oceanographic range
/// (S_A ≤ 42 g/kg, freezing point ≤ t ≤ 40 °C); see the model card for
/// the narrower subranges where the outer envelope is validated.
pub fn state(
    sa: Ratio,
    t: ThermodynamicTemperature,
    p: Pressure,
) -> Result<SeawaterState, ThermoError> {
    let (sa, t, p) = (sa_si(sa), t.get::<kelvin>(), p.get::<pascal>());
    check(sa, t, p)?;
    Ok(state_si(sa, t, p))
}

/// [`state`] without range checks (SI: mass fraction, K, Pa).
pub fn state_si(sa: f64, t: f64, p: f64) -> SeawaterState {
    SeawaterState {
        sa,
        t,
        p,
        d: gibbs_si(sa, t, p),
    }
}

impl SeawaterState {
    /// g and its derivatives (SI kernel values).
    pub fn gibbs_derivatives(&self) -> GibbsDerivatives {
        self.d
    }
    /// Absolute Salinity S_A.
    pub fn absolute_salinity(&self) -> Ratio {
        Ratio::new::<ratio>(self.sa)
    }
    /// In-situ temperature.
    pub fn temperature(&self) -> ThermodynamicTemperature {
        ThermodynamicTemperature::new::<kelvin>(self.t)
    }
    /// Absolute pressure.
    pub fn pressure(&self) -> Pressure {
        Pressure::new::<pascal>(self.p)
    }
    /// Specific Gibbs energy g.
    pub fn gibbs_energy(&self) -> AvailableEnergy {
        AvailableEnergy::new::<joule_per_kilogram>(self.d.g)
    }
    /// Specific volume v = g_p.
    pub fn specific_volume(&self) -> SpecificVolume {
        SpecificVolume::new::<cubic_meter_per_kilogram>(self.d.g_p)
    }
    /// Density ρ = 1/g_p.
    pub fn density(&self) -> MassDensity {
        MassDensity::new::<kilogram_per_cubic_meter>(self.density_si())
    }
    pub(crate) fn density_si(&self) -> f64 {
        1.0 / self.d.g_p
    }
    /// Specific entropy s = −g_T.
    pub fn entropy(&self) -> SpecificHeatCapacity {
        SpecificHeatCapacity::new::<joule_per_kilogram_kelvin>(-self.d.g_t)
    }
    pub(crate) fn enthalpy_si(&self) -> f64 {
        self.d.g - self.t * self.d.g_t
    }
    /// Specific enthalpy h = g − T g_T.
    pub fn enthalpy(&self) -> AvailableEnergy {
        AvailableEnergy::new::<joule_per_kilogram>(self.enthalpy_si())
    }
    /// Specific internal energy u = g − T g_T − p g_p (p absolute).
    pub fn internal_energy(&self) -> AvailableEnergy {
        AvailableEnergy::new::<joule_per_kilogram>(self.enthalpy_si() - self.p * self.d.g_p)
    }
    /// Specific Helmholtz energy f = g − p g_p.
    pub fn helmholtz_energy(&self) -> AvailableEnergy {
        AvailableEnergy::new::<joule_per_kilogram>(self.d.g - self.p * self.d.g_p)
    }
    pub(crate) fn cp_si(&self) -> f64 {
        -self.t * self.d.g_tt
    }
    /// Isobaric heat capacity c_p = −T g_TT.
    pub fn isobaric_heat_capacity(&self) -> SpecificHeatCapacity {
        SpecificHeatCapacity::new::<joule_per_kilogram_kelvin>(self.cp_si())
    }
    /// Sound speed w = g_p √(g_TT / (g_Tp² − g_TT g_pp)).
    pub fn sound_speed(&self) -> Velocity {
        let d = &self.d;
        let w = d.g_p * (d.g_tt / (d.g_tp * d.g_tp - d.g_tt * d.g_pp)).sqrt();
        Velocity::new::<meter_per_second>(w)
    }
    /// Thermal expansion coefficient at constant in-situ temperature
    /// derivative, α^t = g_Tp/g_p.
    pub fn thermal_expansion_coefficient(&self) -> TemperatureCoefficient {
        TemperatureCoefficient::new::<per_kelvin>(self.d.g_tp / self.d.g_p)
    }
    /// Haline contraction coefficient at constant in-situ temperature,
    /// β^t = −g_Sp/g_p, per unit mass fraction (GSW's kg/g value × 1000).
    pub fn haline_contraction_coefficient(&self) -> Ratio {
        Ratio::new::<ratio>(-self.d.g_sp / self.d.g_p)
    }
    /// Isothermal compressibility κ_T = −g_pp/g_p.
    pub fn isothermal_compressibility(&self) -> CompressibilityCoefficient {
        CompressibilityCoefficient::new::<per_pascal>(-self.d.g_pp / self.d.g_p)
    }
    /// Isentropic compressibility κ_s = (g_Tp² − g_TT g_pp)/(g_p g_TT).
    pub fn isentropic_compressibility(&self) -> CompressibilityCoefficient {
        let d = &self.d;
        CompressibilityCoefficient::new::<per_pascal>(
            (d.g_tp * d.g_tp - d.g_tt * d.g_pp) / (d.g_p * d.g_tt),
        )
    }
    pub(crate) fn chemical_potential_water_si(&self) -> f64 {
        if self.sa == 0.0 {
            self.d.g
        } else {
            self.d.g - self.sa * self.d.g_s
        }
    }
    /// Chemical potential of water in seawater μ_W = g − S_A g_S (per unit
    /// mass of water).
    pub fn chemical_potential_water(&self) -> AvailableEnergy {
        AvailableEnergy::new::<joule_per_kilogram>(self.chemical_potential_water_si())
    }
    /// Relative chemical potential μ = g_S = μ_S − μ_W (per unit mass
    /// fraction; GSW's J/g value × 1000). −∞ for pure water.
    pub fn relative_chemical_potential(&self) -> AvailableEnergy {
        AvailableEnergy::new::<joule_per_kilogram>(self.d.g_s)
    }
    /// Potential temperature θ referenced to absolute pressure `p_ref`:
    /// the temperature this parcel would have if moved to `p_ref` without
    /// exchanging heat or salt (equal entropy).
    pub fn potential_temperature(
        &self,
        p_ref: Pressure,
    ) -> Result<ThermodynamicTemperature, ThermoError> {
        let pr = p_ref.get::<pascal>();
        let sea = pr - STANDARD_PRESSURE;
        if !(pr > 0.0 && sea <= MAX_SEA_PRESSURE) {
            return Err(ThermoError::OutsideValidity {
                temperature: self.t,
                pressure: pr,
            });
        }
        let th = potential_temperature_si(self.sa, self.t, self.p, pr)?;
        Ok(ThermodynamicTemperature::new::<kelvin>(th))
    }
    /// Conservative Temperature Θ = h(S_A, θ, p₀)/c_p⁰, as 273.15 K + Θ.
    pub fn conservative_temperature(&self) -> Result<ThermodynamicTemperature, ThermoError> {
        let ct = conservative_temperature_si(self.sa, self.t, self.p)?;
        Ok(ThermodynamicTemperature::new::<kelvin>(ct))
    }
}

/// Potential temperature, SI kernel: θ with s(S_A, θ, p_ref) = s(S_A, t, p),
/// by Newton's method on entropy (ds/dθ = −g_TT = c_p/θ > 0).
pub fn potential_temperature_si(sa: f64, t: f64, p: f64, p_ref: f64) -> Result<f64, ThermoError> {
    let s0 = -gibbs_si(sa, t, p).g_t;
    let mut th = t;
    for _ in 0..50 {
        let d = gibbs_si(sa, th, p_ref);
        let step = (-d.g_t - s0) / (-d.g_tt);
        th -= step;
        if step.abs() <= 1e-12 * th {
            return Ok(th);
        }
    }
    Err(ThermoError::NoConvergence("seawater potential temperature"))
}

/// Potential enthalpy h⁰ = h(S_A, θ, p₀), J/kg.
fn potential_enthalpy_si(sa: f64, theta: f64) -> GibbsDerivatives {
    gibbs_si(sa, theta, STANDARD_PRESSURE)
}

/// Conservative Temperature from potential temperature (both in K).
pub fn conservative_from_potential_si(sa: f64, theta: f64) -> f64 {
    let d = potential_enthalpy_si(sa, theta);
    CELSIUS_ZERO + (d.g - theta * d.g_t) / CP0
}

/// Conservative Temperature (K) from in-situ temperature (K) and absolute
/// pressure (Pa), SI kernel.
pub fn conservative_temperature_si(sa: f64, t: f64, p: f64) -> Result<f64, ThermoError> {
    let theta = potential_temperature_si(sa, t, p, STANDARD_PRESSURE)?;
    Ok(conservative_from_potential_si(sa, theta))
}

/// Potential temperature (referenced to p₀) from Conservative Temperature,
/// SI kernel: Newton on c_p⁰ Θ = h(S_A, θ, p₀), dh/dθ = c_p(S_A, θ, p₀).
pub fn potential_from_conservative_si(sa: f64, ct: f64) -> Result<f64, ThermoError> {
    let target = (ct - CELSIUS_ZERO) * CP0;
    let mut th = ct;
    for _ in 0..50 {
        let d = potential_enthalpy_si(sa, th);
        let h = d.g - th * d.g_t;
        let cp = -th * d.g_tt;
        let step = (h - target) / cp;
        th -= step;
        if step.abs() <= 1e-12 * th {
            return Ok(th);
        }
    }
    Err(ThermoError::NoConvergence(
        "seawater potential from Conservative Temperature",
    ))
}

/// In-situ temperature (K) from Conservative Temperature (K) at absolute
/// pressure `p` (Pa), SI kernel.
pub fn temperature_from_conservative_si(sa: f64, ct: f64, p: f64) -> Result<f64, ThermoError> {
    let theta = potential_from_conservative_si(sa, ct)?;
    potential_temperature_si(sa, theta, STANDARD_PRESSURE, p)
}

/// Conservative Temperature Θ (as 273.15 K + Θ) of seawater at
/// (S_A, t, p).
pub fn conservative_temperature(
    sa: Ratio,
    t: ThermodynamicTemperature,
    p: Pressure,
) -> Result<ThermodynamicTemperature, ThermoError> {
    state(sa, t, p)?.conservative_temperature()
}

/// In-situ temperature from Conservative Temperature `ct` (273.15 K + Θ) at
/// absolute pressure `p`.
pub fn temperature_from_conservative(
    sa: Ratio,
    ct: ThermodynamicTemperature,
    p: Pressure,
) -> Result<ThermodynamicTemperature, ThermoError> {
    let (sa, ct, p) = (sa_si(sa), ct.get::<kelvin>(), p.get::<pascal>());
    check(sa, ct, p)?;
    let t = temperature_from_conservative_si(sa, ct, p)?;
    check(sa, t, p)?;
    Ok(ThermodynamicTemperature::new::<kelvin>(t))
}

/// Reference Salinity S_R = u_PS · S_P from Practical Salinity (PSS-78,
/// dimensionless). S_R equals Absolute Salinity for seawater of Reference
/// Composition; real ocean water differs by the Absolute Salinity Anomaly
/// δS_A (typically < 0.03 g/kg, from silicate and nutrients), which needs
/// the McDougall et al. (2012) atlas and is not applied here.
pub fn reference_salinity_from_practical(sp: f64) -> Ratio {
    Ratio::new::<ratio>(PRACTICAL_SALINITY_UNIT * sp)
}

/// Freezing temperature of air-free seawater: the temperature at which
/// ice Ih (IAPWS-06) and the water in seawater have equal chemical
/// potential, g^Ih(T, p) = μ_W(S_A, T, p) (TEOS-10 manual, sec. 3.33).
/// Sea ice forms from pure H₂O, so salt lowers the freezing point (about
/// −1.919 °C at S_A = 35.165 g/kg and the surface). Dissolved air lowers it
/// by a few more millikelvin at saturation; that is not modelled here.
pub fn freezing_temperature(
    sa: Ratio,
    p: Pressure,
) -> Result<ThermodynamicTemperature, ThermoError> {
    let (sa, p) = (sa_si(sa), p.get::<pascal>());
    check(sa, CELSIUS_ZERO, p)?;
    let t = freezing_temperature_si(sa, p)?;
    check(sa, t, p)?;
    Ok(ThermodynamicTemperature::new::<kelvin>(t))
}

/// [`freezing_temperature`], SI kernel (mass fraction, Pa → K).
pub fn freezing_temperature_si(sa: f64, p: f64) -> Result<f64, ThermoError> {
    // d/dT (μ_W − g_Ih) = −s_W + s_Ih = −(h_W − h_Ih)/T < 0 on the
    // equilibrium line (melting absorbs heat), so the root is bracketed.
    // Start near the answer: about −55 K per unit S_A and −75 mK/MPa
    // (TEOS-10 manual, fig. 3.33 slopes); Newton then needs 2–3 steps.
    let guess = 273.1525 - 55.0 * sa - 7.5e-8 * (p - STANDARD_PRESSURE);
    bracketed_from(
        |t| {
            let sw = state_si(sa, t, p);
            let ice = ice_ih_si(t, p);
            let mu = sw.chemical_potential_water_si() - ice.g_si();
            // ∂μ_W/∂T = g_T − S_A g_ST
            let dmu = sw.d.g_t - if sa == 0.0 { 0.0 } else { sa * sw.d.g_st };
            Ok((mu, Some(dmu + ice.s_si())))
        },
        240.0,
        275.0,
        guess,
        1e-14,
        "seawater freezing temperature",
    )
}

/// Buoyancy (upward acceleration) of a parcel of density ρ relative to a
/// reference density ρ_ref in gravity g: b = −g (ρ − ρ_ref)/ρ_ref, with ρ
/// from the 75-term expression at (S_A, Θ, p).
pub fn buoyancy(
    sa: Ratio,
    ct: ThermodynamicTemperature,
    p: Pressure,
    rho_ref: MassDensity,
    g: Acceleration,
) -> Result<Acceleration, ThermoError> {
    let rho = roquet::density(sa, ct, p)?.get::<kilogram_per_cubic_meter>();
    let r0 = rho_ref.get::<kilogram_per_cubic_meter>();
    let g = g.get::<meter_per_second_squared>();
    Ok(Acceleration::new::<meter_per_second_squared>(
        -g * (rho - r0) / r0,
    ))
}
