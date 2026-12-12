//! Freezing and thawing inside a flow cell: the thermodynamic equilibrium of
//! seawater (or pure water) and ice Ih at given pressure, bulk specific
//! enthalpy and bulk Absolute Salinity, with the derivatives an implicit
//! flow solver needs.
//!
//! A cell holds mass fractions w_i of ice Ih and w_b = 1 − w_i of brine
//! (seawater). Ice forms from pure H₂O, so all salt stays in the brine:
//!
//! ```text
//! S_bulk = w_b S_b                                  (salt conservation)
//! h      = w_b h_sw(S_b, T, p) + (1 − w_b) h_Ih(T, p)  (enthalpy)
//! μ_W(S_b, T, p) = g_Ih(T, p)        (equilibrium, when ice is present)
//! ```
//!
//! with μ_W = g − S_A ∂g/∂S_A the chemical potential of water in seawater
//! (TEOS-10, IAPWS-08 + IAPWS-09) and g_Ih the IAPWS-06 Gibbs function of
//! ice. The last line makes T the freezing temperature of the brine,
//! T = T_f(S_b, p) ([`crate::seawater::freezing_temperature_si`]). This is
//! the problem McDougall et al. (2014) solve in GSW's
//! `gsw_frazil_properties`, which is the reference oracle here.
//!
//! Given (S_bulk, h, p):
//! - if h ≥ h_sw(S_bulk, T_f(S_bulk, p), p) the cell is all liquid and T
//!   solves h_sw(S_bulk, T, p) = h;
//! - otherwise it is a mush and the single unknown is the brine salinity
//!   S_b ∈ (S_bulk, 120 g/kg]: T = T_f(S_b), w_b = S_bulk/S_b and h(S_b)
//!   decreases monotonically in S_b;
//! - for pure water (S_bulk = 0) the mush sits at T_f(0, p) with a liquid
//!   fraction linear in h, and below the enthalpy of ice at T_f the cell is
//!   all ice with T from h_Ih(T, p) = h.
//!
//! Derivatives come from implicit differentiation of these relations (no
//! finite differences): with T′ = dT_f/dS_b = S_b g_SS / (g_T − S_b g_ST + s_Ih),
//!
//! ```text
//! dh/dS_b = −(S_bulk/S_b²)(h_sw − h_Ih) + w_b (h_sw,S + c_p,sw T′) + w_i c_p,Ih T′
//! ∂T/∂h   = T′ / (dh/dS_b),   ∂w_b/∂h = −(S_bulk/S_b²) / (dh/dS_b)
//! ```
//!
//! and with respect to S_bulk at fixed h through ∂h/∂S_bulk|_{S_b} =
//! (h_sw − h_Ih)/S_b.
//!
//! Limits: the brine stays inside IAPWS-08 (S_b ≤ 120 g/kg, T ≥ 261 K);
//! colder mushes, where real sea ice precipitates mirabilite (below about
//! −8.2 °C) and other salts, are refused rather than extrapolated. Dissolved
//! air is ignored (it lowers T_f by a few mK at saturation).
//!
//! Pure water uses the IAPWS-09 liquid of TEOS-10, a fit to IAPWS-95 for the
//! oceanographic range; it is the cheap path for liquid water and ice (no
//! density iteration). Against the IAPWS-95 [`crate::phase::equilibrium_ph`]
//! it differs as recorded in the model card.
//!
//! Sources:
//! - IOC, SCOR, IAPSO, *The international thermodynamic equation of
//!   seawater – 2010* (TEOS-10 manual), sec. 3.33 (freezing) and appendix
//!   A.20 (sea ice), Manuals and Guides 56, UNESCO.
//! - R. Feistel, E. Hagen, *Cold Reg. Sci. Technol.* **28**, 83 (1998),
//!   doi:10.1016/S0165-232X(98)00014-7 (sea-ice thermodynamics from Gibbs
//!   functions).
//! - T. J. McDougall, P. M. Barker, R. Feistel, B. K. Galton-Fenzi,
//!   *J. Phys. Oceanogr.* **44**, 1751 (2014), doi:10.1175/JPO-D-13-0253.1
//!   (melting of ice and sea ice into seawater, frazil ice formation).
//! - IAPWS R10-06 (ice Ih), R13-08 (seawater), SR7-09 (IAPWS-09 water).
//!
//! Model card: `docs/models/sea-ice-equilibrium.md`.

use crate::fluid::ThermoError;
use crate::ice::{ice_ih_si, IceState};
use crate::seawater::{
    freezing_temperature_si, state_si, MAX_SALINITY, MAX_SEA_PRESSURE, MAX_TEMPERATURE,
    STANDARD_PRESSURE,
};
use crate::solve::{bracketed, bracketed_from};
use worldsim_units::prelude::*;
use worldsim_units::si::{
    available_energy::joule_per_kilogram, pressure::pascal, ratio::ratio,
    thermodynamic_temperature::kelvin,
};

/// Which phases a cell holds.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SeaIceRegime {
    /// Seawater (or water) only, at or above its freezing temperature.
    Liquid,
    /// Ice Ih and brine in equilibrium at the brine's freezing temperature.
    Mushy,
    /// Ice Ih only (pure water, S_bulk = 0, below the freezing enthalpy).
    Ice,
}

/// The equilibrium of a cell at (S_bulk, h, p), with derivatives at fixed
/// pressure. SI values: K, mass fractions (kg/kg), J/kg.
#[derive(Debug, Clone, Copy)]
pub struct SeaIceEquilibrium {
    /// Phases present.
    pub regime: SeaIceRegime,
    /// Temperature T, K.
    pub temperature: f64,
    /// Absolute Salinity of the liquid (brine) S_b, kg/kg. Equals S_bulk
    /// when liquid; 0 for pure water.
    pub brine_salinity: f64,
    /// Liquid (brine) mass fraction w_b; the ice mass fraction is 1 − w_b.
    pub brine_fraction: f64,
    /// ∂T/∂h at fixed (S_bulk, p), K kg J⁻¹. 1/c_p in one phase, 0 in a
    /// pure-water mush.
    pub dt_dh: f64,
    /// ∂w_b/∂h at fixed (S_bulk, p), kg J⁻¹.
    pub dbrine_fraction_dh: f64,
    /// ∂S_b/∂h at fixed (S_bulk, p), kg J⁻¹.
    pub dbrine_salinity_dh: f64,
    /// ∂T/∂S_bulk at fixed (h, p), K. NaN for all-ice pure water, where any
    /// salt would make brine (the function has a corner there).
    pub dt_dsbulk: f64,
    /// ∂w_b/∂S_bulk at fixed (h, p). NaN for all-ice pure water.
    pub dbrine_fraction_dsbulk: f64,
    /// ∂S_b/∂S_bulk at fixed (h, p). NaN for all-ice pure water.
    pub dbrine_salinity_dsbulk: f64,
}

impl SeaIceEquilibrium {
    /// Temperature.
    pub fn temperature(&self) -> ThermodynamicTemperature {
        ThermodynamicTemperature::new::<kelvin>(self.temperature)
    }
    /// Absolute Salinity of the brine.
    pub fn brine_salinity(&self) -> Ratio {
        Ratio::new::<ratio>(self.brine_salinity)
    }
    /// Liquid (brine) mass fraction.
    pub fn brine_fraction(&self) -> Ratio {
        Ratio::new::<ratio>(self.brine_fraction)
    }
    /// Ice Ih mass fraction 1 − w_b.
    pub fn ice_fraction(&self) -> Ratio {
        Ratio::new::<ratio>(1.0 - self.brine_fraction)
    }
    /// Apparent heat capacity ∂h/∂T at fixed (S_bulk, p), J kg⁻¹ K⁻¹: c_p
    /// in one phase, the sensible plus latent heat per kelvin in a saline
    /// mush, +∞ in a pure-water mush.
    pub fn apparent_heat_capacity_si(&self) -> f64 {
        if self.dt_dh == 0.0 {
            f64::INFINITY
        } else {
            1.0 / self.dt_dh
        }
    }
}

fn check_inputs(s_bulk: f64, h: f64, p: f64) -> Result<(), ThermoError> {
    if !(s_bulk.is_finite() && (0.0..MAX_SALINITY).contains(&s_bulk)) {
        return Err(ThermoError::InvalidInput(
            "bulk Absolute Salinity outside 0..120 g/kg",
        ));
    }
    if !h.is_finite() {
        return Err(ThermoError::InvalidInput("bulk enthalpy must be finite"));
    }
    if !(p.is_finite() && p > 0.0 && p - STANDARD_PRESSURE <= MAX_SEA_PRESSURE) {
        return Err(ThermoError::OutsideValidity {
            temperature: f64::NAN,
            pressure: p,
        });
    }
    Ok(())
}

/// Salinity used to evaluate S → 0⁺ limits: the omitted terms are
/// O(√S) ≈ 10⁻⁶ relative.
const SALT_LIMIT: f64 = 1e-12;

/// Brine (seawater at S_b, T) and ice at T, with the freezing-curve slope.
struct Mush {
    t: f64,
    w_b: f64,
    h: f64,
    dh_dsb: f64,
    dt_dsb: f64,
    h_b: f64,
    h_i: f64,
}

/// Seawater enthalpy, ∂h/∂S_A, c_p at (S, T, p).
fn sw_h(s: f64, t: f64, p: f64) -> (f64, f64, f64) {
    let sw = state_si(s, t, p);
    let d = sw.gibbs_derivatives();
    (d.g - t * d.g_t, d.g_s - t * d.g_st, -t * d.g_tt)
}

/// dT_f/dS_A along the freezing curve at (S, T_f, p):
/// S g_SS / (g_T − S g_ST + s_Ih). Finite as S → 0 (S g_SS tends to a
/// constant from the x² ln x term).
fn freezing_slope(s: f64, t: f64, p: f64, ice: &IceState) -> f64 {
    let d = state_si(s, t, p).gibbs_derivatives();
    (s * d.g_ss) / (d.g_t - s * d.g_st + ice.s_si())
}

/// The mush at brine salinity `s_b` and temperature `t` (on the freezing
/// curve when called from a converged state), with the derivatives of its
/// bulk enthalpy and the residual of the equilibrium condition.
fn mush_eval(s_bulk: f64, s_b: f64, t: f64, p: f64) -> (Mush, [f64; 5]) {
    let d = state_si(s_b, t, p).gibbs_derivatives();
    let ice = ice_ih_si(t, p);
    let h_b = d.g - t * d.g_t;
    let h_bs = d.g_s - t * d.g_st;
    let cp_b = -t * d.g_tt;
    let h_i = ice.h_si();
    let cp_i = ice.cp_si();
    let w_b = s_bulk / s_b;
    // F1 = μ_W − g_Ih and its partials in S_b and T.
    let f1 = d.g - s_b * d.g_s - ice.g_si();
    let f1_s = -s_b * d.g_ss;
    let f1_t = d.g_t - s_b * d.g_st + ice.s_si();
    let dt_dsb = -f1_s / f1_t;
    // Partials of the bulk enthalpy at fixed T, then at fixed S_b.
    let h_s = -(s_bulk / (s_b * s_b)) * (h_b - h_i) + w_b * h_bs;
    let h_t = w_b * cp_b + (1.0 - w_b) * cp_i;
    let m = Mush {
        t,
        w_b,
        h: w_b * h_b + (1.0 - w_b) * h_i,
        dh_dsb: h_s + h_t * dt_dsb,
        dt_dsb,
        h_b,
        h_i,
    };
    (m, [f1, f1_s, f1_t, h_s, h_t])
}

fn mush_at(s_bulk: f64, s_b: f64, p: f64) -> Result<Mush, ThermoError> {
    let t = freezing_temperature_si(s_b, p)?;
    Ok(mush_eval(s_bulk, s_b, t, p).0)
}

/// Newton on (S_b, T) for μ_W(S_b, T) = g_Ih(T) and h(S_b, T) = h from a
/// guess. None if it leaves (S_bulk, 120 g/kg] or does not converge; the
/// caller then falls back to the bracketed one-dimensional solve.
fn mush_newton(s_bulk: f64, h: f64, p: f64, mut s_b: f64, mut t: f64) -> Option<(f64, Mush)> {
    for _ in 0..30 {
        let (m, [f1, f1_s, f1_t, h_s, h_t]) = mush_eval(s_bulk, s_b, t, p);
        let f2 = m.h - h;
        let det = f1_s * h_t - f1_t * h_s;
        if !(det.is_finite() && det != 0.0) {
            return None;
        }
        let ds = (-f1 * h_t + f1_t * f2) / det;
        let dt = (-f2 * f1_s + h_s * f1) / det;
        s_b += ds;
        t += dt;
        if !(s_b > s_bulk && s_b <= MAX_SALINITY && t.is_finite()) {
            return None;
        }
        if ds.abs() <= 1e-15 * s_b && dt.abs() <= 1e-14 * t {
            return Some((s_b, mush_eval(s_bulk, s_b, t, p).0));
        }
    }
    None
}

/// Above this temperature no seawater at p > 0 freezes (the highest
/// freezing point, pure water near zero pressure, is 273.160 01 K).
const T_WARM: f64 = 273.17;

/// All liquid: h_sw(S_bulk, T, p) = h with T in [lo, hi].
fn liquid(
    s_bulk: f64,
    h: f64,
    p: f64,
    lo: f64,
    hi: f64,
    guess: f64,
) -> Result<SeaIceEquilibrium, ThermoError> {
    // Newton from the guess (h is smooth and convex enough in T that it
    // converges in 2–4 steps); bracketed fallback if it leaves [lo, hi].
    let mut t = guess.clamp(lo, hi);
    let mut done = false;
    for _ in 0..20 {
        let (hh, _, cp) = sw_h(s_bulk, t, p);
        let dt = (h - hh) / cp;
        t += dt;
        if !(t >= lo && t <= hi) {
            break;
        }
        if dt.abs() <= 1e-14 * t {
            done = true;
            break;
        }
    }
    if !done {
        let (h_hi, _, _) = sw_h(s_bulk, hi, p);
        if h > h_hi {
            return Err(ThermoError::OutsideValidity {
                temperature: hi,
                pressure: p,
            });
        }
        t = bracketed_from(
            |t| {
                let (hh, _, cp) = sw_h(s_bulk, t, p);
                Ok((hh - h, Some(cp)))
            },
            lo,
            hi,
            guess,
            1e-14,
            "seawater temperature from enthalpy",
        )?;
    }
    let (_, h_s, cp) = sw_h(s_bulk, t, p);
    Ok(SeaIceEquilibrium {
        regime: SeaIceRegime::Liquid,
        temperature: t,
        brine_salinity: s_bulk,
        brine_fraction: 1.0,
        dt_dh: 1.0 / cp,
        dbrine_fraction_dh: 0.0,
        dbrine_salinity_dh: 0.0,
        dt_dsbulk: -h_s / cp,
        dbrine_fraction_dsbulk: 0.0,
        dbrine_salinity_dsbulk: 1.0,
    })
}

/// The cell equilibrium from bulk Absolute Salinity, bulk specific enthalpy
/// and absolute pressure. See the module documentation.
pub fn sea_ice_equilibrium(
    bulk_salinity: Ratio,
    enthalpy: AvailableEnergy,
    pressure: Pressure,
) -> Result<SeaIceEquilibrium, ThermoError> {
    sea_ice_equilibrium_si(
        bulk_salinity.get::<ratio>(),
        enthalpy.get::<joule_per_kilogram>(),
        pressure.get::<pascal>(),
    )
}

/// [`sea_ice_equilibrium`], SI kernel (kg/kg, J/kg, Pa).
pub fn sea_ice_equilibrium_si(
    s_bulk: f64,
    h: f64,
    p: f64,
) -> Result<SeaIceEquilibrium, ThermoError> {
    check_inputs(s_bulk, h, p)?;
    // No seawater freezes above T_WARM, so a warmer enthalpy is liquid
    // without solving for the freezing point (the common ocean case).
    let (h_w, _, cp_w) = sw_h(s_bulk, T_WARM, p);
    if h >= h_w {
        return liquid(
            s_bulk,
            h,
            p,
            T_WARM,
            MAX_TEMPERATURE,
            T_WARM + (h - h_w) / cp_w,
        );
    }
    let t_f = freezing_temperature_si(s_bulk, p)?;
    let (h_f, _, cp_f) = sw_h(s_bulk, t_f, p);
    if h >= h_f {
        return liquid(s_bulk, h, p, t_f, T_WARM, t_f + (h - h_f) / cp_f);
    }

    if s_bulk == 0.0 {
        let ice_f = ice_ih_si(t_f, p);
        let h_i = ice_f.h_si();
        if h >= h_i {
            // Pure-water mush at the melting point.
            let latent = h_f - h_i;
            let w_b = (h - h_i) / latent;
            // Derivatives in S_bulk: the S_bulk → 0⁺ limit of the saline
            // mush (S_b = S_bulk/w_b, T = T_f(0) + T′ S_b).
            let dt_ds = freezing_slope(SALT_LIMIT, t_f, p, &ice_f);
            return Ok(SeaIceEquilibrium {
                regime: SeaIceRegime::Mushy,
                temperature: t_f,
                brine_salinity: 0.0,
                brine_fraction: w_b,
                dt_dh: 0.0,
                dbrine_fraction_dh: 1.0 / latent,
                dbrine_salinity_dh: 0.0,
                dt_dsbulk: dt_ds / w_b,
                dbrine_fraction_dsbulk: dsbulk_fraction_limit(w_b, dt_ds, h_f, h_i, t_f, p),
                dbrine_salinity_dsbulk: 1.0 / w_b,
            });
        }
        // All ice.
        let lo = 1e-3;
        if ice_ih_si(lo, p).h_si() > h {
            return Err(ThermoError::InvalidInput(
                "enthalpy below that of ice at 0 K",
            ));
        }
        let t = bracketed(
            |t| {
                let i = ice_ih_si(t, p);
                Ok((i.h_si() - h, Some(i.cp_si())))
            },
            lo,
            t_f,
            1e-14,
            "ice temperature from enthalpy",
        )?;
        let cp = ice_ih_si(t, p).cp_si();
        return Ok(SeaIceEquilibrium {
            regime: SeaIceRegime::Ice,
            temperature: t,
            brine_salinity: 0.0,
            brine_fraction: 0.0,
            dt_dh: 1.0 / cp,
            dbrine_fraction_dh: 0.0,
            dbrine_salinity_dh: 0.0,
            dt_dsbulk: f64::NAN,
            dbrine_fraction_dsbulk: f64::NAN,
            dbrine_salinity_dsbulk: f64::NAN,
        });
    }

    // Saline mush. Guess: the ice fraction that the latent heat at T_f
    // alone would make, and T moved along the freezing curve's tangent.
    let ice_f = ice_ih_si(t_f, p);
    let w_i0 = ((h_f - h) / (h_f - ice_f.h_si())).clamp(0.0, 0.9);
    let s_b0 = (s_bulk / (1.0 - w_i0)).min(MAX_SALINITY);
    let t0 = t_f + freezing_slope(s_bulk, t_f, p, &ice_f) * (s_b0 - s_bulk);
    let (s_b, m) = match mush_newton(s_bulk, h, p, s_b0.max(s_bulk * (1.0 + 1e-9)), t0) {
        Some(r) => r,
        None => {
            let s_max = MAX_SALINITY;
            let cold = mush_at(s_bulk, s_max, p)?;
            if h < cold.h {
                return Err(ThermoError::InvalidInput(
                    "mush colder than the TEOS-10 brine range (brine above 120 g/kg; salts precipitate)",
                ));
            }
            let s_b = bracketed(
                |s| {
                    let m = mush_at(s_bulk, s, p)?;
                    Ok((m.h - h, Some(m.dh_dsb)))
                },
                s_bulk,
                s_max,
                1e-14,
                "brine salinity from enthalpy",
            )?;
            (s_b, mush_at(s_bulk, s_b, p)?)
        }
    };
    let dsb_dh = 1.0 / m.dh_dsb;
    let dwb_dsb = -s_bulk / (s_b * s_b);
    // ∂h/∂S_bulk at fixed S_b, then S_b(S_bulk) at fixed h.
    let dh_dsbulk = (m.h_b - m.h_i) / s_b;
    let dsb_dsbulk = -dh_dsbulk / m.dh_dsb;
    Ok(SeaIceEquilibrium {
        regime: SeaIceRegime::Mushy,
        temperature: m.t,
        brine_salinity: s_b,
        brine_fraction: m.w_b,
        dt_dh: m.dt_dsb * dsb_dh,
        dbrine_fraction_dh: dwb_dsb * dsb_dh,
        dbrine_salinity_dh: dsb_dh,
        dt_dsbulk: m.dt_dsb * dsb_dsbulk,
        dbrine_fraction_dsbulk: 1.0 / s_b + dwb_dsb * dsb_dsbulk,
        dbrine_salinity_dsbulk: dsb_dsbulk,
    })
}

/// ∂w_b/∂S_bulk at fixed h in the S_bulk → 0⁺ limit of a pure-water mush
/// with liquid fraction w_b at T_f(0, p): the salt goes into the liquid
/// (dS_b = dS_bulk/w_b) and lowers T by T′ dS_b; the sensible and mixing
/// enthalpy change is paid by melting or freezing. ∂h_sw/∂S_A stays finite
/// as S_A → 0 (the x² ln x term is pure entropy of mixing).
fn dsbulk_fraction_limit(w_b: f64, dt_ds: f64, h_w: f64, h_i: f64, t: f64, p: f64) -> f64 {
    let (_, h_bs, cp_b) = sw_h(SALT_LIMIT, t, p);
    let cp_i = ice_ih_si(t, p).cp_si();
    let dt = dt_ds / w_b;
    // h = w_b h_b(S_b, T) + (1 − w_b) h_i(T) fixed, S_b = S_bulk/w_b:
    // 0 = dw_b (h_b − h_i) + w_b (h_bS dS_b + c_p,b dT) + (1 − w_b) c_p,i dT.
    let sensible = w_b * (h_bs / w_b + cp_b * dt) + (1.0 - w_b) * cp_i * dt;
    -sensible / (h_w - h_i)
}

/// Bulk specific enthalpy of a cell at equilibrium temperature `t` (K),
/// bulk salinity and pressure: the inverse of [`sea_ice_equilibrium_si`]
/// in T (for initialising fields from temperature). Pure water at its
/// melting temperature is ambiguous (any ice fraction) and returns the
/// all-liquid enthalpy.
pub fn bulk_enthalpy_si(s_bulk: f64, t: f64, p: f64) -> Result<f64, ThermoError> {
    check_inputs(s_bulk, 0.0, p)?;
    let t_f = freezing_temperature_si(s_bulk, p)?;
    if t >= t_f {
        if t > MAX_TEMPERATURE {
            return Err(ThermoError::OutsideValidity {
                temperature: t,
                pressure: p,
            });
        }
        return Ok(sw_h(s_bulk, t, p).0);
    }
    if s_bulk == 0.0 {
        if t <= 0.0 {
            return Err(ThermoError::InvalidInput("temperature must be positive"));
        }
        return Ok(ice_ih_si(t, p).h_si());
    }
    let s_b = brine_salinity_si(t, p)?;
    Ok(mush_at(s_bulk, s_b, p)?.h)
}

/// Absolute Salinity of brine in equilibrium with ice Ih at temperature `t`
/// (K) and pressure `p` (Pa): the inverse of the freezing curve,
/// T_f(S_b, p) = t, for S_b in [0, 120 g/kg].
pub fn brine_salinity_si(t: f64, p: f64) -> Result<f64, ThermoError> {
    let t0 = freezing_temperature_si(0.0, p)?;
    let t1 = freezing_temperature_si(MAX_SALINITY, p)?;
    if !(t <= t0 && t >= t1) {
        return Err(ThermoError::OutsideValidity {
            temperature: t,
            pressure: p,
        });
    }
    bracketed(
        |s| {
            let tf = freezing_temperature_si(s, p)?;
            let slope = if s > 0.0 {
                Some(freezing_slope(s, tf, p, &ice_ih_si(tf, p)))
            } else {
                None
            };
            Ok((tf - t, slope))
        },
        0.0,
        MAX_SALINITY,
        1e-14,
        "brine salinity from temperature",
    )
}
