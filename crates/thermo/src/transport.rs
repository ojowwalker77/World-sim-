//! Transport properties of water and ice: the IAPWS formulations for the
//! viscosity (R12-08) and thermal conductivity (R15-11) of fluid water,
//! including their critical enhancements, and the thermal conductivity of
//! ice Ih.
//!
//! ```text
//! μ = μ* μ̄₀(T̄) μ̄₁(T̄, ρ̄) μ̄₂(T̄, ρ̄),            μ* = 1 µPa s
//! μ̄₀ = 100 √T̄ / Σ_{i=0}^{3} H_i/T̄^i
//! μ̄₁ = exp[ρ̄ Σ_{i=0}^{5} Σ_{j=0}^{6} H_ij (1/T̄ − 1)^i (ρ̄ − 1)^j]
//! μ̄₂ = exp(x_μ Y(ξ))                                (critical region)
//! λ = λ* [λ̄₀(T̄) λ̄₁(T̄, ρ̄) + λ̄₂(T̄, ρ̄)],          λ* = 1 mW/(m K)
//! λ̄₀ = √T̄ / Σ_{k=0}^{4} L_k/T̄^k
//! λ̄₁ = exp[ρ̄ Σ_{i=0}^{4} Σ_{j=0}^{5} L_ij (1/T̄ − 1)^i (ρ̄ − 1)^j]
//! λ̄₂ = Λ ρ̄ c̄_p T̄ / μ̄ · Z(y)                       (critical region)
//! T̄ = T/T_c, ρ̄ = ρ/ρ_c (IAPWS-95 critical constants)
//! ```
//!
//! The critical enhancements need (∂ρ/∂p)_T, c_p and c_p/c_v, which come
//! from IAPWS-95 (`iapws95::WATER`), as both releases prescribe for
//! scientific use. The correlation length is
//! ξ = ξ₀ (Δχ̄/Γ₀)^(ν/γ), Δχ̄ = ρ̄ [ζ̄(T̄, ρ̄) − ζ̄(T̄_R, ρ̄) T̄_R/T̄],
//! ζ̄ = (p_c/ρ_c)(∂ρ/∂p)_T, T̄_R = 1.5.
//!
//! Sources:
//! - IAPWS R12-08, *Release on the IAPWS Formulation 2008 for the Viscosity
//!   of Ordinary Water Substance*; M. L. Huber et al., *J. Phys. Chem. Ref.
//!   Data* **38**, 101 (2009), doi:10.1063/1.3088050.
//! - IAPWS R15-11, *Release on the IAPWS Formulation 2011 for the Thermal
//!   Conductivity of Ordinary Water Substance*; M. L. Huber et al.,
//!   *J. Phys. Chem. Ref. Data* **41**, 033102 (2012), doi:10.1063/1.4738955.
//! - Seawater conductivity: IAPWS G10-15, *Guideline on the Thermal
//!   Conductivity of Seawater* (2015).
//! - Seawater viscosity: M. H. Sharqawy, J. H. Lienhard V, S. M. Zubair,
//!   *Desalin. Water Treat.* **16**, 354 (2010), eq. 22 (salinity ratio,
//!   0–180 °C, 0–150 g/kg, ±1.5 %).
//! - Ice Ih: E. Carnahan, N. S. Wolfenbarger, J. S. Jordan, M. A. Hesse,
//!   *Earth Planet. Sci. Lett.* **563**, 116886 (2021),
//!   doi:10.1016/j.epsl.2021.116886, fitted to the data compiled in
//!   Wolfenbarger et al., *Data in Brief* **36**, 107079 (2021).
//!
//! Model card: `docs/models/water-transport.md`.

use crate::fluid::ThermoError;
use crate::iapws95::WATER;
use crate::ice::{TRIPLE_POINT_PRESSURE, TRIPLE_POINT_TEMPERATURE};
use crate::phase::melting_temperature;
use worldsim_units::prelude::*;
use worldsim_units::si::{
    dynamic_viscosity::pascal_second, mass_density::kilogram_per_cubic_meter, pressure::pascal,
    ratio::ratio, thermal_conductivity::watt_per_meter_kelvin, thermodynamic_temperature::kelvin,
};

const TC: f64 = 647.096;
const RHOC: f64 = 322.0;
const PC: f64 = 22.064e6;
/// Specific gas constant used by R15-11 for c̄_p = c_p/R, J/(kg K).
const R_LAMBDA: f64 = 461.518_05;

/// R12-08 Table 1: H_i.
const H0: [f64; 4] = [1.67752, 2.20462, 0.636_656_4, -0.241_605];
/// R12-08 Table 2: (i, j, H_ij).
#[rustfmt::skip]
const H1: [(i32, i32, f64); 21] = [
    (0, 0, 5.200_94e-1), (1, 0, 8.508_95e-2), (2, 0, -1.083_74), (3, 0, -2.895_55e-1),
    (0, 1, 2.225_31e-1), (1, 1, 9.991_15e-1), (2, 1, 1.887_97), (3, 1, 1.266_13),
    (5, 1, 1.205_73e-1),
    (0, 2, -2.813_78e-1), (1, 2, -9.068_51e-1), (2, 2, -7.724_79e-1), (3, 2, -4.898_37e-1),
    (4, 2, -2.570_40e-1),
    (0, 3, 1.619_13e-1), (1, 3, 2.573_99e-1),
    (0, 4, -3.253_72e-2), (3, 4, 6.984_52e-2),
    (4, 5, 8.721_02e-3),
    (3, 6, -4.356_73e-3), (5, 6, -5.932_64e-4),
];

/// R15-11 Table 1: L_k.
const L0: [f64; 5] = [
    2.443_221e-3,
    1.323_095e-2,
    6.770_357e-3,
    -3.454_586e-3,
    4.096_266e-4,
];
/// R15-11 Table 2: L_ij, i = 0..4 (rows), j = 0..5 (columns).
#[rustfmt::skip]
const L1: [[f64; 6]; 5] = [
    [1.603_973_57, -0.646_013_523, 0.111_443_906, 0.102_997_357, -0.050_412_363_4, 0.006_098_592_58],
    [2.337_718_42, -2.788_437_78, 1.536_161_67, -0.463_045_512, 0.083_282_701_9, -0.007_192_012_45],
    [2.196_505_29, -4.545_807_85, 3.557_772_44, -1.409_449_78, 0.275_418_278, -0.020_593_881_6],
    [-1.210_513_78, 1.608_129_89, -0.621_178_141, 0.071_637_322_4, 0.0, 0.0],
    [-2.720_337_0, 4.575_863_31, -3.183_692_45, 1.116_834_8, -0.192_683_05, 0.012_913_842],
];

// Critical-region constants (R12-08 Table 3; R15-11 Table 3).
const X_MU: f64 = 0.068;
const QC_INV_NM: f64 = 1.9;
const QD_INV_NM: f64 = 1.1;
const NU: f64 = 0.630;
const GAMMA: f64 = 1.239;
const XI0_NM: f64 = 0.13;
const GAMMA0: f64 = 0.06;
const TR_BAR: f64 = 1.5;
const LAMBDA_CAP: f64 = 177.851_4;
/// q̄_D⁻¹ for the conductivity enhancement, nm (R15-11 Table 3; differs
/// from the viscosity value).
const QD_INV_LAMBDA_NM: f64 = 0.40;

/// Dilute-gas viscosity μ̄₀ (R12-08 eq. 11).
fn mu0(tb: f64) -> f64 {
    let s: f64 = H0
        .iter()
        .enumerate()
        .map(|(i, h)| h / tb.powi(i as i32))
        .sum();
    100.0 * tb.sqrt() / s
}

/// Finite-density viscosity factor μ̄₁ (R12-08 eq. 12).
fn mu1(tb: f64, rb: f64) -> f64 {
    let a = 1.0 / tb - 1.0;
    let b = rb - 1.0;
    let s: f64 = H1.iter().map(|&(i, j, h)| h * a.powi(i) * b.powi(j)).sum();
    (rb * s).exp()
}

/// Dilute-gas conductivity λ̄₀ (R15-11 eq. 16).
fn lambda0(tb: f64) -> f64 {
    let s: f64 = L0
        .iter()
        .enumerate()
        .map(|(k, l)| l / tb.powi(k as i32))
        .sum();
    tb.sqrt() / s
}

/// Finite-density conductivity factor λ̄₁ (R15-11 eq. 17).
fn lambda1(tb: f64, rb: f64) -> f64 {
    let a = 1.0 / tb - 1.0;
    let b = rb - 1.0;
    let mut s = 0.0;
    for (i, row) in L1.iter().enumerate() {
        for (j, l) in row.iter().enumerate() {
            s += l * a.powi(i as i32) * b.powi(j as i32);
        }
    }
    (rb * s).exp()
}

/// ζ̄ = (p_c/ρ_c)(∂ρ/∂p)_T from IAPWS-95 at (T, ρ).
fn zeta_bar(t: f64, rho: f64) -> f64 {
    PC / RHOC / WATER.state_si(t, rho).dp_drho_t_si()
}

/// Correlation length ξ in nm (R12-08 eqs. 20–21; R15-11 eqs. 21–22).
fn correlation_length_nm(t: f64, rho: f64) -> f64 {
    let tb = t / TC;
    let rb = rho / RHOC;
    let dchi = rb * (zeta_bar(t, rho) - zeta_bar(TR_BAR * TC, rho) * TR_BAR / tb);
    if dchi.is_nan() || dchi <= 0.0 {
        return 0.0;
    }
    XI0_NM * (dchi / GAMMA0).powf(NU / GAMMA)
}

/// Critical viscosity enhancement μ̄₂ = exp(x_μ Y) (R12-08 eqs. 14–19).
fn mu2(xi: f64) -> f64 {
    let qc = 1.0 / QC_INV_NM;
    let qd = 1.0 / QD_INV_NM;
    let y = if xi <= 0.381_701_641_6 {
        // eq. 15 (small-ξ expansion)
        qc / 5.0
            * xi
            * (qd * xi).powi(5)
            * (1.0 - qc * xi + (qc * xi).powi(2) - 765.0 / 504.0 * (qd * xi).powi(2))
    } else {
        let psi = (1.0 / (1.0 + (qd * xi).powi(2)).sqrt()).acos(); // eq. 17
        let w = ((qc * xi - 1.0) / (qc * xi + 1.0)).abs().sqrt() * (psi / 2.0).tan(); // eq. 19
        let lw = if qc * xi > 1.0 {
            ((1.0 + w) / (1.0 - w)).ln()
        } else {
            2.0 * w.abs().atan()
        }; // eq. 18
        let c = qc * xi;
        (3.0 * psi).sin() / 12.0 - (2.0 * psi).sin() / (4.0 * c)
            + (1.0 - 1.25 * c * c) / (c * c) * psi.sin()
            - ((1.0 - 1.5 * c * c) * psi - (c * c - 1.0).abs().powf(1.5) * lw) / c.powi(3)
    };
    (X_MU * y).exp()
}

/// Viscosity of fluid water at (T, ρ) without range checks, Pa s.
/// `critical` selects whether the critical enhancement μ̄₂ is included
/// (R12-08 allows μ̄₂ = 1 for industrial use; it differs from 1 by more
/// than 0.01 % only within about 645.9–650.8 K and 245–405 kg/m³).
pub fn viscosity_si(t: f64, rho: f64, critical: bool) -> f64 {
    let tb = t / TC;
    let rb = rho / RHOC;
    let m2 = if critical {
        mu2(correlation_length_nm(t, rho))
    } else {
        1.0
    };
    1e-6 * mu0(tb) * mu1(tb, rb) * m2
}

/// Thermal conductivity of fluid water at (T, ρ) without range checks,
/// W/(m K). With `critical`, adds λ̄₂ from IAPWS-95 properties and the
/// full R12-08 viscosity.
pub fn thermal_conductivity_si(t: f64, rho: f64, critical: bool) -> f64 {
    let tb = t / TC;
    let rb = rho / RHOC;
    let mut l = lambda0(tb) * lambda1(tb, rb);
    if critical && rho > 0.0 {
        let xi = correlation_length_nm(t, rho);
        let y = xi / QD_INV_LAMBDA_NM; // y = q̄_D ξ, eq. 20
        if y >= 1.2e-7 {
            let st = WATER.state_si(t, rho);
            let cp = st.cp_si();
            let kappa = cp / st.cv_si();
            let z = 2.0 / (std::f64::consts::PI * y)
                * (((1.0 - 1.0 / kappa) * y.atan() + y / kappa)
                    - (1.0 - (-1.0 / (1.0 / y + y * y / (3.0 * rb * rb))).exp())); // eq. 19
            let mub = viscosity_si(t, rho, true) / 1e-6;
            l += LAMBDA_CAP * rb * (cp / R_LAMBDA) * tb / mub * z; // eq. 18
        }
    }
    1e-3 * l
}

/// The R12-08 validity range, used for both releases: fluid states with
/// 0 < p ≤ p_t and 273.16 K ≤ T ≤ 1173.15 K; p_t ≤ p ≤ 300 MPa and
/// T_m ≤ T ≤ 1173.15 K; up to 350 MPa to 873.15 K; up to 500 MPa to
/// 433.15 K; up to 1000 MPa to 373.15 K (T_m: melting temperature).
fn check_range(t: f64, rho: f64) -> Result<(), ThermoError> {
    if !(t.is_finite() && rho.is_finite() && rho > 0.0) {
        return Err(ThermoError::InvalidInput(
            "temperature or density not finite and positive",
        ));
    }
    let p = WATER.state_si(t, rho).pressure_si();
    let outside = ThermoError::OutsideValidity {
        temperature: t,
        pressure: p,
    };
    let t_max = if p <= 300e6 {
        1173.15
    } else if p <= 350e6 {
        873.15
    } else if p <= 500e6 {
        433.15
    } else if p <= 1000e6 {
        373.15
    } else {
        return Err(outside);
    };
    let t_min = if p <= TRIPLE_POINT_PRESSURE {
        TRIPLE_POINT_TEMPERATURE
    } else {
        melting_temperature(Pressure::new::<pascal>(p))?
            .1
            .get::<kelvin>()
    };
    // Allow rounding-level slack at the melting line.
    if !(p > 0.0 && t >= t_min * (1.0 - 1e-12) && t <= t_max) {
        return Err(outside);
    }
    Ok(())
}

/// Viscosity of fluid water (IAPWS R12-08, with the critical
/// enhancement) at temperature `t` and density `rho`, checked against the
/// release's validity range.
pub fn water_viscosity(
    t: ThermodynamicTemperature,
    rho: MassDensity,
) -> Result<DynamicViscosity, ThermoError> {
    let (t, rho) = (t.get::<kelvin>(), rho.get::<kilogram_per_cubic_meter>());
    check_range(t, rho)?;
    Ok(DynamicViscosity::new::<pascal_second>(viscosity_si(
        t, rho, true,
    )))
}

/// Thermal conductivity of fluid water (IAPWS R15-11, with the critical
/// enhancement) at temperature `t` and density `rho`, checked against the
/// R12-08 validity range.
pub fn water_thermal_conductivity(
    t: ThermodynamicTemperature,
    rho: MassDensity,
) -> Result<ThermalConductivity, ThermoError> {
    let (t, rho) = (t.get::<kelvin>(), rho.get::<kilogram_per_cubic_meter>());
    check_range(t, rho)?;
    Ok(ThermalConductivity::new::<watt_per_meter_kelvin>(
        thermal_conductivity_si(t, rho, true),
    ))
}

/// Lowest temperature of the ice Ih conductivity fit, K.
pub const ICE_CONDUCTIVITY_MIN_TEMPERATURE: f64 = 30.0;

/// Thermal conductivity of ice Ih, k = 612 W m⁻¹ / T (Carnahan et al.
/// 2021, fitted to the compiled measurements of polycrystalline ice Ih
/// from 30 K to the melting point; most data sets lie within 10 % of it).
/// Without range checks.
#[inline]
pub fn ice_ih_thermal_conductivity_si(t: f64) -> f64 {
    612.0 / t
}

/// [`ice_ih_thermal_conductivity_si`], checked to 30 K ≤ T ≤ 273.16 K.
pub fn ice_ih_thermal_conductivity(
    t: ThermodynamicTemperature,
) -> Result<ThermalConductivity, ThermoError> {
    let t = t.get::<kelvin>();
    if !(ICE_CONDUCTIVITY_MIN_TEMPERATURE..=TRIPLE_POINT_TEMPERATURE).contains(&t) {
        return Err(ThermoError::OutsideValidity {
            temperature: t,
            pressure: f64::NAN,
        });
    }
    Ok(ThermalConductivity::new::<watt_per_meter_kelvin>(
        ice_ih_thermal_conductivity_si(t),
    ))
}

// ---------------------------------------------------------------------
// Seawater.

/// Sharqawy et al. (2010) eq. 22 salinity factor 1 + A S + B S²
/// (S in kg/kg, t in °C), the ratio μ_sw/μ_w at the same T and p.
#[inline]
fn seawater_viscosity_ratio(sa: f64, t: f64) -> f64 {
    let tc = t - 273.15;
    let a = 1.540_913_604 + 1.998_111_720_8e-2 * tc - 9.520_386_586_4e-5 * tc * tc;
    let b = 7.973_931_822_3 - 7.561_456_888_1e-2 * tc + 4.723_701_107_4e-4 * tc * tc;
    1.0 + a * sa + b * sa * sa
}

/// IAPWS G10-15 salinity correction Δλ = λ_sw − λ_w, W/(m K)
/// (S in kg/kg, T in K, p in Pa).
#[inline]
pub fn seawater_conductivity_excess_si(sa: f64, t: f64, p: f64) -> f64 {
    let pm = p * 1e-6;
    let a1 = -7.180_891e-5 + 1.831_971e-7 * pm;
    let a2 = 1.048_077e-3 - 4.494_722e-6 * pm;
    let b1 = 1.463_375e-1 + 9.208_586e-4 * pm;
    let b2 = -3.086_908e-3 + 1.798_489e-5 * pm;
    let a = a1 * (a2 * (t - 273.15)).exp();
    let b = b1 * (b2 * (t - 273.15)).exp();
    a * (1000.0 * sa).powf(1.0 + b)
}

/// Pure-water density for the seawater transport kernels: the IAPWS-09
/// polynomial (fast, oceanographic range), as IAPWS G10-15 sec. 7
/// prescribes for oceanographic use.
#[inline]
fn ocean_water_density_si(t: f64, p: f64) -> f64 {
    1.0 / crate::seawater::water_part_si(t, p).g_p
}

/// Viscosity of seawater (Pa s) for ocean models, without range checks:
/// μ_w(T, ρ_w) from IAPWS R12-08 (no critical term) with ρ_w from
/// IAPWS-09, times the Sharqawy et al. (2010) salinity ratio.
/// `sa` mass fraction, `t` K, `p` absolute Pa.
#[inline]
pub fn seawater_viscosity_si(sa: f64, t: f64, p: f64) -> f64 {
    viscosity_si(t, ocean_water_density_si(t, p), false) * seawater_viscosity_ratio(sa, t)
}

/// Thermal conductivity of seawater (W/(m K)) for ocean models, without
/// range checks: λ_w from IAPWS R15-11 with λ̄₂ = 0 and ρ_w from IAPWS-09
/// (IAPWS G10-15 sec. 7), plus the G10-15 salinity term.
#[inline]
pub fn seawater_thermal_conductivity_si(sa: f64, t: f64, p: f64) -> f64 {
    thermal_conductivity_si(t, ocean_water_density_si(t, p), false)
        + seawater_conductivity_excess_si(sa, t, p)
}

fn pure_water_liquid_density(t: f64, p: f64) -> Result<f64, ThermoError> {
    WATER.branch_density_si(t, p, true)
}

/// Viscosity of seawater at Absolute Salinity `sa`, temperature `t` and
/// absolute pressure `p`: μ_w(T, p) from IAPWS R12-08 with IAPWS-95
/// density, times the Sharqawy et al. (2010) ratio. Checked to
/// 0 ≤ S ≤ 150 g/kg, 273.15–453.15 K (the correlation's range) and
/// p ≤ 100 MPa. The salinity ratio was fitted at 0.1 MPa (or saturation
/// pressure); at higher pressure only μ_w carries the pressure effect.
pub fn seawater_viscosity(
    sa: Ratio,
    t: ThermodynamicTemperature,
    p: Pressure,
) -> Result<DynamicViscosity, ThermoError> {
    let (s, t, p) = (sa.get::<ratio>(), t.get::<kelvin>(), p.get::<pascal>());
    if !(0.0..=0.150).contains(&s) {
        return Err(ThermoError::InvalidInput("salinity outside 0..150 g/kg"));
    }
    if !((273.15..=453.15).contains(&t) && p > 0.0 && p <= 100e6) {
        return Err(ThermoError::OutsideValidity {
            temperature: t,
            pressure: p,
        });
    }
    let rho = pure_water_liquid_density(t, p)?;
    Ok(DynamicViscosity::new::<pascal_second>(
        viscosity_si(t, rho, false) * seawater_viscosity_ratio(s, t),
    ))
}

/// Thermal conductivity of seawater (IAPWS G10-15): λ_w(T, p) from IAPWS
/// R15-11 with IAPWS-95 density (critical term included, negligible in
/// this range) plus the salinity term. Checked to the guideline's range:
/// 273.15–523.15 K, p ≤ 140 MPa, 0 ≤ S ≤ 0.17 kg/kg, liquid.
pub fn seawater_thermal_conductivity(
    sa: Ratio,
    t: ThermodynamicTemperature,
    p: Pressure,
) -> Result<ThermalConductivity, ThermoError> {
    let (s, t, p) = (sa.get::<ratio>(), t.get::<kelvin>(), p.get::<pascal>());
    if !(0.0..=0.17).contains(&s) {
        return Err(ThermoError::InvalidInput("salinity outside 0..0.17 kg/kg"));
    }
    if !((273.15..=523.15).contains(&t) && p > 0.0 && p <= 140e6) {
        return Err(ThermoError::OutsideValidity {
            temperature: t,
            pressure: p,
        });
    }
    let rho = pure_water_liquid_density(t, p)?;
    Ok(ThermalConductivity::new::<watt_per_meter_kelvin>(
        thermal_conductivity_si(t, rho, true) + seawater_conductivity_excess_si(s, t, p),
    ))
}
