//! The 75-term polynomial for the specific volume of seawater in terms of
//! Absolute Salinity, Conservative Temperature and pressure (Roquet et al.
//! 2015), and the density, thermal expansion and haline contraction
//! coefficients that follow from it.
//!
//! ```text
//! v(S_A, Θ, p) = Σ v_ijk ξ^i y^j z^k                              [m³/kg]
//! ξ = √((S_A + 24 g/kg)/S_u),  y = Θ/40 °C,  z = (p − p₀)/10⁸ Pa
//! ```
//!
//! This is TEOS-10's "computationally efficient" density for ocean models:
//! a fit to the full Gibbs function ([`super::state`]) over the
//! oceanographic "funnel" ([`in_funnel`]), where it reproduces the exact
//! specific volume to within the uncertainty of the density measurements
//! the Gibbs function was itself fitted to. Θ is carried as
//! 273.15 K + Θ °C.
//!
//! Sources:
//! - F. Roquet, G. Madec, T. J. McDougall, P. M. Barker, *Ocean Modelling*
//!   **90**, 29 (2015), doi:10.1016/j.ocemod.2015.04.002.
//! - Coefficients as distributed in the GSW Oceanographic Toolbox (GSW-C
//!   3.06, `gsw_specvol`), expanded from its Horner form.
//!
//! Model card: `docs/models/seawater-teos10.md`.

use super::{
    conservative_temperature_si, freezing_temperature_si, CELSIUS_ZERO, MAX_SEA_PRESSURE,
    PRACTICAL_SALINITY_UNIT, STANDARD_PRESSURE,
};
use crate::fluid::ThermoError;
use worldsim_units::prelude::*;
use worldsim_units::si::{
    mass_density::kilogram_per_cubic_meter, pressure::pascal, ratio::ratio,
    specific_volume::cubic_meter_per_kilogram, temperature_coefficient::per_kelvin,
    thermodynamic_temperature::kelvin,
};

/// Highest Absolute Salinity of the fit, as a mass fraction (42 g/kg).
pub const MAX_SALINITY: f64 = 0.042;
/// Highest Conservative Temperature of the fit, K (40 °C).
pub const MAX_CONSERVATIVE_TEMPERATURE: f64 = CELSIUS_ZERO + 40.0;
/// Lowest Conservative Temperature accepted by the checked functions, K
/// (−5 °C, below the freezing point of any seawater in the fit range).
pub const MIN_CONSERVATIVE_TEMPERATURE: f64 = CELSIUS_ZERO - 5.0;

/// 1/S_u in (g/kg)⁻¹.
const SFAC_G: f64 = 1.0 / (40.0 * PRACTICAL_SALINITY_UNIT * 1000.0);
/// The salinity offset ΔS = 24 g/kg inside the square root, scaled: ΔS/S_u.
const OFFSET: f64 = 24.0 * SFAC_G;

/// v_ijk for ξ^i y^j z^k, m³/kg (Roquet et al. 2015, as in GSW-C 3.06).
#[rustfmt::skip]
const SPECVOL: [(i32, i32, i32, f64); 75] = [
    (0, 0, 0, 1.0769995862e-3),
    (0, 0, 1, -6.0799143809e-5),
    (0, 0, 2, 9.9856169219e-6),
    (0, 0, 3, -1.1309361437e-6),
    (0, 0, 4, 1.0531153080e-7),
    (0, 0, 5, -1.2647261286e-8),
    (0, 0, 6, 1.9613503930e-9),
    (0, 1, 0, -1.5649734675e-5),
    (0, 1, 1, 1.8505765429e-5),
    (0, 1, 2, -1.1736386731e-6),
    (0, 1, 3, -3.6527006553e-7),
    (0, 1, 4, 3.1454099902e-7),
    (0, 2, 0, 2.7762106484e-5),
    (0, 2, 1, -1.1716606853e-5),
    (0, 2, 2, 2.1305028740e-6),
    (0, 2, 3, 2.8695905159e-7),
    (0, 3, 0, -1.6521159259e-5),
    (0, 3, 1, 7.9279656173e-6),
    (0, 3, 2, -4.6132540037e-7),
    (0, 4, 0, 6.9111322702e-6),
    (0, 4, 1, -3.4102187482e-6),
    (0, 4, 2, -6.3352916514e-8),
    (0, 5, 0, -8.0539615540e-7),
    (0, 5, 1, 5.0736766814e-7),
    (0, 6, 0, 2.0543094268e-7),
    (1, 0, 0, -3.1038981976e-4),
    (1, 0, 1, 2.4262468747e-5),
    (1, 0, 2, -5.8484432984e-7),
    (1, 0, 3, 3.6310188515e-7),
    (1, 0, 4, -1.1147125423e-7),
    (1, 1, 0, 3.5009599764e-5),
    (1, 1, 1, -9.5677088156e-6),
    (1, 1, 2, -5.5699154557e-6),
    (1, 1, 3, -2.7295696237e-7),
    (1, 2, 0, -3.7435842344e-5),
    (1, 2, 1, -2.3678308361e-7),
    (1, 2, 2, 3.9137387080e-7),
    (1, 3, 0, 2.4141479483e-5),
    (1, 3, 1, -3.4558773655e-6),
    (1, 3, 2, 7.7618888092e-9),
    (1, 4, 0, -8.7595873154e-6),
    (1, 4, 1, 1.2956717783e-6),
    (1, 5, 0, -3.3052758900e-7),
    (2, 0, 0, 6.6928067038e-4),
    (2, 0, 1, -3.4792460974e-5),
    (2, 0, 2, -4.8122251597e-6),
    (2, 0, 3, 1.6746303780e-8),
    (2, 1, 0, -4.3592678561e-5),
    (2, 1, 1, 1.1100834765e-5),
    (2, 1, 2, 5.4620748834e-6),
    (2, 2, 0, 3.5907822760e-5),
    (2, 2, 1, 2.9283346295e-6),
    (2, 2, 2, -6.5731104067e-7),
    (2, 3, 0, -1.4353633048e-5),
    (2, 3, 1, 3.1655306078e-7),
    (2, 4, 0, 4.3703680598e-6),
    (3, 0, 0, -8.5047933937e-4),
    (3, 0, 1, 3.7470777305e-5),
    (3, 0, 2, 4.9263106998e-6),
    (3, 1, 0, 3.4532461828e-5),
    (3, 1, 1, -9.8447117844e-6),
    (3, 1, 2, -1.3544185627e-6),
    (3, 2, 0, -1.8698584187e-5),
    (3, 2, 1, -4.8826139200e-7),
    (3, 3, 0, 2.2863324556e-6),
    (4, 0, 0, 5.8086069943e-4),
    (4, 0, 1, -1.7322218612e-5),
    (4, 0, 2, -1.7811974727e-6),
    (4, 1, 0, -1.1959409788e-5),
    (4, 1, 1, 2.5909225260e-6),
    (4, 2, 0, 3.8595339244e-6),
    (5, 0, 0, -2.1092370507e-4),
    (5, 0, 1, 3.0927427253e-6),
    (5, 1, 0, 1.3864594581e-6),
    (6, 0, 0, 3.1932457305e-5),
];

/// Specific volume and its partial derivatives, SI kernel.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SpecvolDerivatives {
    /// v, m³ kg⁻¹
    pub v: f64,
    /// ∂v/∂S_A (S_A as mass fraction), m³ kg⁻¹
    pub v_s: f64,
    /// ∂v/∂Θ, m³ kg⁻¹ K⁻¹
    pub v_ct: f64,
    /// ∂v/∂p, m³ kg⁻¹ Pa⁻¹
    pub v_p: f64,
}

impl SpecvolDerivatives {
    /// ρ = 1/v, kg m⁻³.
    pub fn density(&self) -> f64 {
        1.0 / self.v
    }
    /// α^Θ = (1/v) ∂v/∂Θ, K⁻¹.
    pub fn alpha(&self) -> f64 {
        self.v_ct / self.v
    }
    /// β^Θ = −(1/v) ∂v/∂S_A, per unit mass fraction.
    pub fn beta(&self) -> f64 {
        -self.v_s / self.v
    }
}

#[inline]
/// The 75-term specific volume and its first derivatives, without range
/// checks: `sa` mass fraction, `ct` Conservative Temperature in K, `p`
/// absolute pressure in Pa.
pub fn specvol_si(sa: f64, ct: f64, p: f64) -> SpecvolDerivatives {
    let xs = (SFAC_G * sa * 1000.0 + OFFSET).sqrt();
    let ys = (ct - CELSIUS_ZERO) * 0.025;
    let z = (p - STANDARD_PRESSURE) * 1e-8;
    let (mut v, mut vx, mut vy, mut vz) = (0.0, 0.0, 0.0, 0.0);
    for &(i, j, k, c) in SPECVOL.iter() {
        let xi = xs.powi(i);
        let yj = ys.powi(j);
        let zk = z.powi(k);
        v += c * xi * yj * zk;
        if i > 0 {
            vx += c * i as f64 * xs.powi(i - 1) * yj * zk;
        }
        if j > 0 {
            vy += c * j as f64 * xi * ys.powi(j - 1) * zk;
        }
        if k > 0 {
            vz += c * k as f64 * xi * yj * z.powi(k - 1);
        }
    }
    SpecvolDerivatives {
        v,
        // dξ/dS_A = 1000 SFAC/(2ξ)
        v_s: vx * 1000.0 * SFAC_G / (2.0 * xs),
        v_ct: vy * 0.025,
        v_p: vz * 1e-8,
    }
}

#[inline]
/// Density from the 75-term expression, without range checks (SI:
/// mass fraction, K, Pa → kg/m³).
pub fn density_si(sa: f64, ct: f64, p: f64) -> f64 {
    1.0 / specvol_si(sa, ct, p).v
}

#[inline]
/// Specific volume (m³/kg), α^Θ (1/K) and β^Θ (per unit mass fraction)
/// from the 75-term expression, without range checks (SI: mass fraction,
/// K, Pa). Allocation-free, for per-cell use in flow solvers.
pub fn specvol_alpha_beta_si(sa: f64, ct: f64, p: f64) -> (f64, f64, f64) {
    let d = specvol_si(sa, ct, p);
    (d.v, d.alpha(), d.beta())
}

fn check(sa: f64, ct: f64, p: f64) -> Result<(), ThermoError> {
    if !(sa.is_finite() && (0.0..=MAX_SALINITY).contains(&sa)) {
        return Err(ThermoError::InvalidInput(
            "Absolute Salinity outside 0..42 g/kg (75-term fit range)",
        ));
    }
    let sea = p - STANDARD_PRESSURE;
    if !(ct.is_finite()
        && p.is_finite()
        && (MIN_CONSERVATIVE_TEMPERATURE..=MAX_CONSERVATIVE_TEMPERATURE).contains(&ct)
        && (0.0..=MAX_SEA_PRESSURE).contains(&sea))
    {
        return Err(ThermoError::OutsideValidity {
            temperature: ct,
            pressure: p,
        });
    }
    Ok(())
}

/// Density of seawater from the 75-term expression at Absolute Salinity
/// `sa`, Conservative Temperature `ct` (273.15 K + Θ) and absolute
/// pressure `p`. Checked against 0 ≤ S_A ≤ 42 g/kg, −5 °C ≤ Θ ≤ 40 °C and
/// 0 ≤ sea pressure ≤ 100 MPa; the fit's stated accuracy holds inside
/// [`in_funnel`].
pub fn density(
    sa: Ratio,
    ct: ThermodynamicTemperature,
    p: Pressure,
) -> Result<MassDensity, ThermoError> {
    Ok(density_alpha_beta(sa, ct, p)?.0)
}

/// Density, thermal expansion coefficient α^Θ (with respect to Θ) and
/// haline contraction coefficient β^Θ (with respect to S_A at constant Θ,
/// per unit mass fraction: GSW's kg/g value × 1000), as for [`density`].
pub fn density_alpha_beta(
    sa: Ratio,
    ct: ThermodynamicTemperature,
    p: Pressure,
) -> Result<(MassDensity, TemperatureCoefficient, Ratio), ThermoError> {
    let (sa, ct, p) = (sa.get::<ratio>(), ct.get::<kelvin>(), p.get::<pascal>());
    check(sa, ct, p)?;
    let d = specvol_si(sa, ct, p);
    Ok((
        MassDensity::new::<kilogram_per_cubic_meter>(d.density()),
        TemperatureCoefficient::new::<per_kelvin>(d.alpha()),
        Ratio::new::<ratio>(d.beta()),
    ))
}

/// Specific volume from the 75-term expression, as for [`density`].
pub fn specific_volume(
    sa: Ratio,
    ct: ThermodynamicTemperature,
    p: Pressure,
) -> Result<SpecificVolume, ThermoError> {
    let (s, c, pp) = (sa.get::<ratio>(), ct.get::<kelvin>(), p.get::<pascal>());
    check(s, c, pp)?;
    Ok(SpecificVolume::new::<cubic_meter_per_kilogram>(
        specvol_si(s, c, pp).v,
    ))
}

/// Whether (S_A, Θ, p) lies in the oceanographic "funnel" over which the
/// 75-term fit was made and its error quoted (Roquet et al. 2015; GSW
/// `gsw_infunnel`): sea pressure ≤ 8000 dbar, 0 ≤ S_A ≤ 42 g/kg, Θ above
/// the air-free freezing Θ, and the deep-water bounds of McDougall et al.
/// (2003). Arguments in SI (mass fraction, K, Pa absolute).
pub fn in_funnel(sa: f64, ct: f64, p: f64) -> bool {
    let db = (p - STANDARD_PRESSURE) * 1e-4; // sea pressure, dbar
    let sg = sa * 1000.0;
    let ct_c = ct - CELSIUS_ZERO;
    let ct_freezing = |pdb: f64| -> f64 {
        let pa = STANDARD_PRESSURE + pdb * 1e4;
        freezing_temperature_si(sa, pa)
            .and_then(|tf| conservative_temperature_si(sa, tf, pa))
            .map(|c| c - CELSIUS_ZERO)
            .unwrap_or(f64::NAN)
    };
    // Θ below the freezing Θ (or no freezing point found) is outside.
    let below_freezing = |pdb: f64| {
        let cf = ct_freezing(pdb);
        cf.is_nan() || ct_c < cf
    };
    let mid = (500.0..6500.0).contains(&db);
    !(db > 8000.0
        || !(0.0..=42.0).contains(&sg)
        || (db < 500.0 && below_freezing(db))
        || (mid && sg < db * 5e-3 - 2.5)
        || (mid && ct_c > 31.666_666_666_666_67 - db * 3.333_333_333_333_334e-3)
        || (db >= 500.0 && below_freezing(500.0))
        || (db >= 6500.0 && sg < 30.0)
        || (db >= 6500.0 && ct_c > 10.0))
}
