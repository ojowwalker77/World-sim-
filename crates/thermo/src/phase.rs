//! Phases of water: melting and sublimation curves, ice–liquid and
//! ice–vapour equilibrium, the stable phase at (T, p), and the (p, h)
//! equilibrium that drives melting, freezing, boiling and condensing.
//!
//! Two independent IAPWS formulations meet here:
//! - IAPWS R14-08(2011), *Revised Release on the Pressure along the Melting
//!   and Sublimation Curves of Ordinary Water Substance*
//!   (<https://www.iapws.org/relguide/MeltSub.html>); W. Wagner, T. Riethmann,
//!   R. Feistel, A. H. Harvey, *J. Phys. Chem. Ref. Data* **40**, 043103
//!   (2011), doi:10.1063/1.3657937. Correlations p_m(T) for ice Ih, III, V,
//!   VI, VII and p_sub(T) for ice Ih.
//! - Equal specific Gibbs energy between IAPWS-06 ice Ih and IAPWS-95 fluid
//!   water (both share one reference state). This is the thermodynamically
//!   consistent equilibrium used for phase decisions with ice Ih; R14-08 is
//!   the independent check, and the only source for the high-pressure ices,
//!   which have melting curves but no IAPWS property formulation.
//!
//! Model card: `docs/models/water-phases.md`.

use crate::fluid::{HelmholtzFluid, State, ThermoError, TwoPhase};
use crate::iapws95::WATER;
use crate::ice::{ice_ih_si, IceState, TRIPLE_POINT_PRESSURE, TRIPLE_POINT_TEMPERATURE};
use crate::solve::bracketed;
use worldsim_units::prelude::*;
use worldsim_units::si::{
    available_energy::joule_per_kilogram, pressure::pascal, thermodynamic_temperature::kelvin,
};

/// Ice phases with an IAPWS melting curve.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum IcePhase {
    /// Ordinary hexagonal ice.
    Ih,
    /// Ice III.
    III,
    /// Ice V.
    V,
    /// Ice VI.
    VI,
    /// Ice VII.
    VII,
}

/// Ice Ih–ice III–liquid triple point (R14-08): 251.165 K, 208.566 MPa.
pub const IH_III_LIQUID: (f64, f64) = (251.165, 208.566e6);
/// Ice III–V–liquid triple point: 256.164 K, 350.1 MPa.
pub const III_V_LIQUID: (f64, f64) = (256.164, 350.1e6);
/// Ice V–VI–liquid triple point: 273.31 K, 632.4 MPa.
pub const V_VI_LIQUID: (f64, f64) = (273.31, 632.4e6);
/// Ice VI–VII–liquid triple point: 355 K, 2216 MPa.
pub const VI_VII_LIQUID: (f64, f64) = (355.0, 2216.0e6);
/// Highest temperature of the ice VII melting curve, K.
const VII_T_MAX: f64 = 715.0;

fn melting_pressure_si(ice: IcePhase, t: f64) -> Option<f64> {
    let (tt, pt) = (TRIPLE_POINT_TEMPERATURE, TRIPLE_POINT_PRESSURE);
    match ice {
        IcePhase::Ih if (IH_III_LIQUID.0..=tt).contains(&t) => {
            let th = t / tt;
            let a = [0.119539337e7, 0.808183159e5, 0.333826860e4];
            let b = [0.300000e1, 0.257500e2, 0.103750e3];
            let s: f64 = a.iter().zip(b).map(|(a, b)| a * (1.0 - th.powf(b))).sum();
            Some(pt * (1.0 + s))
        }
        IcePhase::III if (IH_III_LIQUID.0..=III_V_LIQUID.0).contains(&t) => {
            let th = t / IH_III_LIQUID.0;
            Some(IH_III_LIQUID.1 * (1.0 - 0.299948 * (1.0 - th.powi(60))))
        }
        IcePhase::V if (III_V_LIQUID.0..=V_VI_LIQUID.0).contains(&t) => {
            let th = t / III_V_LIQUID.0;
            Some(III_V_LIQUID.1 * (1.0 - 1.18721 * (1.0 - th.powi(8))))
        }
        IcePhase::VI if (V_VI_LIQUID.0..=VI_VII_LIQUID.0).contains(&t) => {
            let th = t / V_VI_LIQUID.0;
            Some(V_VI_LIQUID.1 * (1.0 - 1.07476 * (1.0 - th.powf(4.6))))
        }
        IcePhase::VII if (VI_VII_LIQUID.0..=VII_T_MAX).contains(&t) => {
            let th = t / VI_VII_LIQUID.0;
            let ln = 0.173683e1 * (1.0 - 1.0 / th) - 0.544606e-1 * (1.0 - th.powi(5))
                + 0.806106e-7 * (1.0 - th.powi(22));
            Some(VI_VII_LIQUID.1 * ln.exp())
        }
        _ => None,
    }
}

/// Melting pressure p_m(T) of the given ice (IAPWS R14-08), inside that
/// ice's temperature range: Ih 251.165–273.16 K, III 251.165–256.164 K,
/// V 256.164–273.31 K, VI 273.31–355 K, VII 355–715 K.
pub fn melting_pressure(
    ice: IcePhase,
    temperature: ThermodynamicTemperature,
) -> Result<Pressure, ThermoError> {
    let t = temperature.get::<kelvin>();
    melting_pressure_si(ice, t)
        .map(Pressure::new::<pascal>)
        .ok_or(ThermoError::OutsideValidity {
            temperature: t,
            pressure: f64::NAN,
        })
}

/// R14-08 sublimation curve coefficients a_i, b_i.
const SUB_A: [f64; 3] = [-0.212144006e2, 0.273203819e2, -0.610598130e1];
const SUB_B: [f64; 3] = [0.333333333e-2, 0.120666667e1, 0.170333333e1];

fn sublimation_pressure_si(t: f64) -> Option<f64> {
    if !(50.0..=TRIPLE_POINT_TEMPERATURE).contains(&t) {
        return None;
    }
    Some(sublimation_pressure_slope_si(t).0)
}

/// R14-08 sublimation pressure and its slope (Pa, Pa/K), unchecked:
/// ln(p/p_t) = θ⁻¹ Σ a_i θ^{b_i}, θ = T/T_t, so
/// d ln p/dT = T_t⁻¹ Σ a_i (b_i − 1) θ^{b_i − 2}.
pub(crate) fn sublimation_pressure_slope_si(t: f64) -> (f64, f64) {
    let th = t / TRIPLE_POINT_TEMPERATURE;
    let s: f64 = SUB_A
        .iter()
        .zip(SUB_B)
        .map(|(a, b)| a * th.powf(b - 1.0))
        .sum();
    let ds: f64 = SUB_A
        .iter()
        .zip(SUB_B)
        .map(|(a, b)| a * (b - 1.0) * th.powf(b - 2.0))
        .sum();
    let p = TRIPLE_POINT_PRESSURE * s.exp();
    (p, p * ds / TRIPLE_POINT_TEMPERATURE)
}

/// Sublimation pressure p_sub(T) of ice Ih (IAPWS R14-08), 50–273.16 K.
pub fn sublimation_pressure(
    temperature: ThermodynamicTemperature,
) -> Result<Pressure, ThermoError> {
    let t = temperature.get::<kelvin>();
    sublimation_pressure_si(t)
        .map(Pressure::new::<pascal>)
        .ok_or(ThermoError::OutsideValidity {
            temperature: t,
            pressure: f64::NAN,
        })
}

fn melting_temperature_si(p: f64) -> Result<(IcePhase, f64), ThermoError> {
    let (ice, t_lo, t_hi) = if p < TRIPLE_POINT_PRESSURE {
        return Err(ThermoError::InvalidInput(
            "no melting below the triple-point pressure",
        ));
    } else if p <= IH_III_LIQUID.1 {
        (IcePhase::Ih, IH_III_LIQUID.0, TRIPLE_POINT_TEMPERATURE)
    } else if p <= III_V_LIQUID.1 {
        (IcePhase::III, IH_III_LIQUID.0, III_V_LIQUID.0)
    } else if p <= V_VI_LIQUID.1 {
        (IcePhase::V, III_V_LIQUID.0, V_VI_LIQUID.0)
    } else if p <= VI_VII_LIQUID.1 {
        (IcePhase::VI, V_VI_LIQUID.0, VI_VII_LIQUID.0)
    } else if p <= melting_pressure_si(IcePhase::VII, VII_T_MAX).unwrap_or(0.0) {
        (IcePhase::VII, VI_VII_LIQUID.0, VII_T_MAX)
    } else {
        return Err(ThermoError::OutsideValidity {
            temperature: f64::NAN,
            pressure: p,
        });
    };
    // Each segment is monotonic in T: decreasing for Ih, increasing above.
    let rising = ice != IcePhase::Ih;
    let (mut a, mut b) = (t_lo, t_hi);
    for _ in 0..200 {
        let m = 0.5 * (a + b);
        let pm = melting_pressure_si(ice, m).expect("inside segment");
        if (pm < p) == rising {
            a = m;
        } else {
            b = m;
        }
    }
    Ok((ice, 0.5 * (a + b)))
}

/// Melting temperature at pressure p from the R14-08 correlations, and
/// which ice melts there. Covers 611.657 Pa (triple point) to the end of the
/// ice VII curve (715 K, about 20 GPa).
pub fn melting_temperature(
    pressure: Pressure,
) -> Result<(IcePhase, ThermodynamicTemperature), ThermoError> {
    melting_temperature_si(pressure.get::<pascal>())
        .map(|(ice, t)| (ice, ThermodynamicTemperature::new::<kelvin>(t)))
}

// ---------------------------------------------------------------------------
// Equilibria from equal Gibbs energy (IAPWS-06 + IAPWS-95).

fn water() -> &'static HelmholtzFluid {
    &WATER
}

fn liquid_si(t: f64, p: f64) -> Result<State<'static>, ThermoError> {
    let w = water();
    Ok(w.state_si(t, w.branch_density_si(t, p, true)?))
}

fn vapor_si(t: f64, p: f64) -> Result<State<'static>, ThermoError> {
    let w = water();
    Ok(w.state_si(t, w.branch_density_si(t, p, false)?))
}

/// Ice Ih and liquid water in equilibrium (same T, p and g).
#[derive(Debug, Clone, Copy)]
pub struct IceLiquid {
    /// The ice Ih phase.
    pub ice: IceState,
    /// The liquid phase.
    pub liquid: State<'static>,
}

impl IceLiquid {
    /// Melting temperature.
    pub fn temperature(&self) -> ThermodynamicTemperature {
        self.ice.temperature()
    }
    /// Specific enthalpy of fusion h_liquid − h_ice.
    pub fn enthalpy_of_fusion(&self) -> AvailableEnergy {
        self.liquid.enthalpy() - self.ice.enthalpy()
    }
}

/// Ice Ih and water vapour in equilibrium.
#[derive(Debug, Clone, Copy)]
pub struct IceVapor {
    /// The ice Ih phase.
    pub ice: IceState,
    /// The vapour phase.
    pub vapor: State<'static>,
}

impl IceVapor {
    /// Sublimation pressure.
    pub fn pressure(&self) -> Pressure {
        self.ice.pressure()
    }
    /// Specific enthalpy of sublimation h_vapour − h_ice.
    pub fn enthalpy_of_sublimation(&self) -> AvailableEnergy {
        self.vapor.enthalpy() - self.ice.enthalpy()
    }
}

fn ice_liquid_si(p: f64) -> Result<IceLiquid, ThermoError> {
    if !(TRIPLE_POINT_PRESSURE..=IH_III_LIQUID.1).contains(&p) {
        return Err(ThermoError::InvalidInput(
            "ice Ih melts only between 611.657 Pa and 208.566 MPa",
        ));
    }
    let (_, t0) = melting_temperature_si(p)?;
    // f(T) = g_ice − g_liquid rises through zero at the melting point
    // (∂f/∂T = s_liquid − s_ice > 0). The R14-08 value is within ~0.1 K.
    let f = |t: f64| -> Result<(f64, Option<f64>), ThermoError> {
        let ice = ice_ih_si(t, p);
        let liq = liquid_si(t, p)?;
        Ok((
            ice.g_si() - liq.gibbs_si(),
            Some(liq.entropy_si() - ice.s_si()),
        ))
    };
    let t = bracketed(f, t0 - 0.5, t0 + 0.5, 1e-14, "melting temperature")?;
    Ok(IceLiquid {
        ice: ice_ih_si(t, p),
        liquid: liquid_si(t, p)?,
    })
}

/// Ice Ih–liquid equilibrium at pressure p (611.657 Pa ≤ p ≤ 208.566 MPa),
/// from g_ice(T, p) = g_liquid(T, p).
pub fn ice_liquid_equilibrium(pressure: Pressure) -> Result<IceLiquid, ThermoError> {
    ice_liquid_si(pressure.get::<pascal>())
}

fn ice_vapor_si(t: f64) -> Result<IceVapor, ThermoError> {
    if !(water().validity.t_min..=TRIPLE_POINT_TEMPERATURE).contains(&t) {
        return Err(ThermoError::OutsideValidity {
            temperature: t,
            pressure: f64::NAN,
        });
    }
    let p0 = sublimation_pressure_si(t).expect("in range");
    // f(p) = g_ice − g_vapour falls through zero (∂f/∂p = v_ice − v_vap < 0).
    let f = |p: f64| -> Result<(f64, Option<f64>), ThermoError> {
        let ice = ice_ih_si(t, p);
        let vap = vapor_si(t, p)?;
        Ok((
            ice.g_si() - vap.gibbs_si(),
            Some(ice.v_si() - 1.0 / vap.density_si()),
        ))
    };
    let p = bracketed(f, 0.98 * p0, 1.02 * p0, 1e-14, "sublimation pressure")?;
    Ok(IceVapor {
        ice: ice_ih_si(t, p),
        vapor: vapor_si(t, p)?,
    })
}

/// Ice Ih–vapour equilibrium at temperature T (251.165 K ≤ T ≤ 273.16 K,
/// the overlap of IAPWS-06 and the IAPWS-95 range used here), from
/// g_ice(T, p) = g_vapour(T, p).
pub fn ice_vapor_equilibrium(
    temperature: ThermodynamicTemperature,
) -> Result<IceVapor, ThermoError> {
    ice_vapor_si(temperature.get::<kelvin>())
}

/// Sublimation temperature at pressure p by equal Gibbs energy (inverse of
/// [`ice_vapor_equilibrium`]).
fn sublimation_temperature_si(p: f64) -> Result<IceVapor, ThermoError> {
    let t_lo = water().validity.t_min;
    let p_lo = ice_vapor_si(t_lo)?.ice.p_si();
    let p_hi = ice_vapor_si(TRIPLE_POINT_TEMPERATURE)?.ice.p_si();
    if !(p_lo..=p_hi).contains(&p) {
        return Err(ThermoError::OutsideValidity {
            temperature: f64::NAN,
            pressure: p,
        });
    }
    // Clausius–Clapeyron slope dp/dT = Δh/(T Δv) is exact on the curve.
    let t = bracketed(
        |t| {
            let iv = ice_vapor_si(t)?;
            let dv = 1.0 / iv.vapor.density_si() - iv.ice.v_si();
            let dh = iv.vapor.enthalpy_si() - iv.ice.h_si();
            Ok((iv.ice.p_si() - p, Some(dh / (t * dv))))
        },
        t_lo,
        TRIPLE_POINT_TEMPERATURE,
        1e-14,
        "sublimation temperature",
    )?;
    ice_vapor_si(t)
}

// ---------------------------------------------------------------------------
// Stable phase at (T, p).

/// The thermodynamically stable phase at (T, p).
#[derive(Debug, Clone, Copy)]
pub enum StablePhase {
    /// Ice Ih.
    IceIh(IceState),
    /// Liquid water (T < T_c, ρ > ρ_c).
    Liquid(State<'static>),
    /// Water vapour (T < T_c and ρ < ρ_c, or T ≥ T_c and p < p_c).
    Vapor(State<'static>),
    /// Supercritical fluid (T ≥ T_c and p ≥ p_c).
    Supercritical(State<'static>),
}

fn classify(s: State<'static>) -> StablePhase {
    let w = water();
    let t = s.temperature().get::<kelvin>();
    if t < w.critical_temperature {
        if s.density_si() > w.critical_density {
            StablePhase::Liquid(s)
        } else {
            StablePhase::Vapor(s)
        }
    } else if s.pressure_si() >= w.critical_pressure {
        StablePhase::Supercritical(s)
    } else {
        StablePhase::Vapor(s)
    }
}

/// The stable phase of water at temperature T and pressure p.
///
/// - Ice Ih against fluid water: lowest Gibbs energy (IAPWS-06 vs IAPWS-95),
///   for 251.165 K ≤ T < 273.16 K and p ≤ 208.566 MPa. Below 251.165 K the
///   ice–vapour boundary is the R14-08 sublimation curve; vapour there is
///   outside the fluid model's range and returns `OutsideValidity`.
/// - Above 208.566 MPa: below the R14-08 melting curve the stable phase is a
///   high-pressure ice without a property formulation
///   ([`ThermoError::UnsupportedIcePhase`]); above it, fluid.
/// - Solid–solid transitions are not modelled: near the top of the ice Ih
///   pressure range at low temperature, nature may have ice II instead.
pub fn stable_phase(
    temperature: ThermodynamicTemperature,
    pressure: Pressure,
) -> Result<StablePhase, ThermoError> {
    let t = temperature.get::<kelvin>();
    let p = pressure.get::<pascal>();
    if !(t > 0.0 && p > 0.0) {
        return Err(ThermoError::InvalidInput("T and p must be positive"));
    }
    let w = water();
    let fluid = || -> Result<StablePhase, ThermoError> {
        w.region(temperature, pressure)?;
        Ok(classify(w.state_tp_si(t, p)?))
    };
    if p > IH_III_LIQUID.1 {
        return match melting_temperature_si(p) {
            Ok((_, tm)) if t < tm => Err(ThermoError::UnsupportedIcePhase),
            Ok(_) => fluid(),
            // Beyond the ice VII curve: no ice data; fluid where in range.
            Err(_) => fluid(),
        };
    }
    if t >= TRIPLE_POINT_TEMPERATURE {
        return fluid();
    }
    if t < w.validity.t_min {
        // Only ice or vapour; vapour properties are outside the fluid range.
        return match sublimation_pressure_si(t) {
            Some(psub) if p < psub => Err(ThermoError::OutsideValidity {
                temperature: t,
                pressure: p,
            }),
            // Below 50 K p_sub < 10⁻⁴⁰ Pa: ice at any positive pressure.
            _ => Ok(StablePhase::IceIh(ice_ih_si(t, p))),
        };
    }
    let ice = ice_ih_si(t, p);
    let f = match w.state_tp_si(t, p) {
        Ok(s) => s,
        // Exactly on the metastable liquid–vapour curve: either branch has
        // the same g.
        Err(ThermoError::AmbiguousPhase) => liquid_si(t, p)?,
        Err(e) => return Err(e),
    };
    if ice.g_si() <= f.gibbs_si() {
        Ok(StablePhase::IceIh(ice))
    } else {
        Ok(classify(f))
    }
}

// ---------------------------------------------------------------------------
// (p, h) equilibrium.

/// The equilibrium of 1 kg of water at pressure p with specific enthalpy h:
/// what a closed system at constant pressure reaches after heat is added or
/// removed (the enthalpy method for melting and boiling).
#[derive(Debug, Clone, Copy)]
pub enum PhEquilibrium {
    /// All ice Ih.
    IceIh(IceState),
    /// Ice and liquid at the melting temperature; `liquid_fraction` is the
    /// liquid mass fraction.
    IceLiquid {
        /// The coexisting phases.
        phases: IceLiquid,
        /// Liquid mass fraction.
        liquid_fraction: f64,
    },
    /// Ice and vapour at the sublimation temperature (p below the triple
    /// point); `vapor_fraction` is the vapour mass fraction.
    IceVapor {
        /// The coexisting phases.
        phases: IceVapor,
        /// Vapour mass fraction.
        vapor_fraction: f64,
    },
    /// One fluid phase (liquid, vapour or supercritical).
    Fluid(State<'static>),
    /// Liquid and vapour at the saturation temperature.
    LiquidVapor(TwoPhase<'static>),
}

impl PhEquilibrium {
    /// Equilibrium temperature.
    pub fn temperature(&self) -> ThermodynamicTemperature {
        match self {
            PhEquilibrium::IceIh(i) => i.temperature(),
            PhEquilibrium::IceLiquid { phases, .. } => phases.temperature(),
            PhEquilibrium::IceVapor { phases, .. } => phases.ice.temperature(),
            PhEquilibrium::Fluid(s) => s.temperature(),
            PhEquilibrium::LiquidVapor(tp) => tp.temperature(),
        }
    }

    /// Ice Ih mass fraction.
    pub fn ice_fraction(&self) -> f64 {
        match self {
            PhEquilibrium::IceIh(_) => 1.0,
            PhEquilibrium::IceLiquid {
                liquid_fraction, ..
            } => 1.0 - liquid_fraction,
            PhEquilibrium::IceVapor { vapor_fraction, .. } => 1.0 - vapor_fraction,
            PhEquilibrium::Fluid(_) | PhEquilibrium::LiquidVapor(_) => 0.0,
        }
    }

    /// ∂T/∂h at fixed p, K kg J⁻¹: 1/c_p in a single phase, 0 on a
    /// two-phase plateau (the latent heat goes into the phase fractions).
    pub fn dt_dh_si(&self) -> f64 {
        match self {
            PhEquilibrium::IceIh(i) => 1.0 / i.cp_si(),
            PhEquilibrium::Fluid(s) => 1.0 / s.cp_si(),
            _ => 0.0,
        }
    }

    /// ∂(ice fraction)/∂h at fixed p, kg J⁻¹: −1/(h_other − h_ice) on an
    /// ice–liquid or ice–vapour plateau, 0 elsewhere.
    pub fn dice_fraction_dh_si(&self) -> f64 {
        match self {
            PhEquilibrium::IceLiquid { phases, .. } => {
                -1.0 / (phases.liquid.enthalpy_si() - phases.ice.h_si())
            }
            PhEquilibrium::IceVapor { phases, .. } => {
                -1.0 / (phases.vapor.enthalpy_si() - phases.ice.h_si())
            }
            _ => 0.0,
        }
    }

    /// Vapour mass fraction ∂/∂h at fixed p on a liquid–vapour or
    /// ice–vapour plateau, kg J⁻¹ (0 elsewhere).
    pub fn dvapor_fraction_dh_si(&self) -> f64 {
        match self {
            PhEquilibrium::LiquidVapor(tp) => {
                1.0 / (tp.saturation.vapor.enthalpy_si() - tp.saturation.liquid.enthalpy_si())
            }
            PhEquilibrium::IceVapor { .. } => -self.dice_fraction_dh_si(),
            _ => 0.0,
        }
    }
}

/// T on one fluid branch with h(T, p) = h, for T in [lo, hi].
fn fluid_t_from_h(
    p: f64,
    h: f64,
    lo: f64,
    hi: f64,
    liquid: bool,
) -> Result<State<'static>, ThermoError> {
    let w = water();
    let state = |t: f64| -> Result<State<'static>, ThermoError> {
        Ok(w.state_si(t, w.branch_density_si(t, p, liquid)?))
    };
    let t = bracketed(
        |t| {
            let s = state(t)?;
            Ok((s.enthalpy_si() - h, Some(s.cp_si())))
        },
        lo,
        hi,
        1e-14,
        "temperature from (p, h)",
    )?;
    state(t)
}

/// Ice Ih with h(T, p) = h, for T in (0, hi].
fn ice_t_from_h(p: f64, h: f64, hi: f64) -> Result<IceState, ThermoError> {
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
        hi,
        1e-14,
        "ice temperature from (p, h)",
    )?;
    Ok(ice_ih_si(t, p))
}

/// The equilibrium at pressure p and specific enthalpy h, across ice Ih,
/// liquid and vapour.
///
/// Phase boundaries along the isobar come from equal Gibbs energy (melting,
/// sublimation) and the IAPWS-95 saturation curve (boiling). Between the
/// boundaries the temperature solves h(T, p) = h. Covered: p ≥ p_sub(251.165 K)
/// (about 98 Pa) up to the fluid range; above 208.566 MPa only fluid states
/// (a state colder than the high-pressure melting curve returns
/// [`ThermoError::UnsupportedIcePhase`]).
pub fn equilibrium_ph(
    pressure: Pressure,
    enthalpy: AvailableEnergy,
) -> Result<PhEquilibrium, ThermoError> {
    let p = pressure.get::<pascal>();
    let h = enthalpy.get::<joule_per_kilogram>();
    if !(p > 0.0 && h.is_finite()) {
        return Err(ThermoError::InvalidInput("p must be positive and h finite"));
    }
    let w = water();
    let t_top = w.validity.t_max_extrapolated;
    if p > w.validity.p_max_extrapolated {
        return Err(ThermoError::OutsideValidity {
            temperature: f64::NAN,
            pressure: p,
        });
    }

    if p < TRIPLE_POINT_PRESSURE {
        // Ice → ice + vapour at T_sub(p) → vapour.
        let iv = sublimation_temperature_si(p)?;
        let t_sub = iv.ice.t_si();
        let (hi_ice, h_vap) = (iv.ice.h_si(), iv.vapor.enthalpy_si());
        return if h < hi_ice {
            Ok(PhEquilibrium::IceIh(ice_t_from_h(p, h, t_sub)?))
        } else if h <= h_vap {
            Ok(PhEquilibrium::IceVapor {
                phases: iv,
                vapor_fraction: (h - hi_ice) / (h_vap - hi_ice),
            })
        } else {
            Ok(PhEquilibrium::Fluid(fluid_t_from_h(
                p, h, t_sub, t_top, false,
            )?))
        };
    }

    // Lowest fluid temperature on this isobar: the melting point.
    let t_fluid_min = if p <= IH_III_LIQUID.1 {
        let il = ice_liquid_si(p)?;
        let (h_ice, h_liq) = (il.ice.h_si(), il.liquid.enthalpy_si());
        if h < h_ice {
            return Ok(PhEquilibrium::IceIh(ice_t_from_h(p, h, il.ice.t_si())?));
        }
        if h <= h_liq {
            return Ok(PhEquilibrium::IceLiquid {
                phases: il,
                liquid_fraction: (h - h_ice) / (h_liq - h_ice),
            });
        }
        il.ice.t_si()
    } else {
        // High-pressure ices have no property model: refuse states colder
        // than their melting curve.
        let tm = match melting_temperature_si(p) {
            Ok((_, tm)) => tm.max(w.validity.t_min),
            Err(_) => w.validity.t_min,
        };
        if h < water_h_at(tm, p)? {
            return Err(ThermoError::UnsupportedIcePhase);
        }
        return Ok(PhEquilibrium::Fluid(fluid_t_from_h(p, h, tm, t_top, true)?));
    };

    if p < w.critical_pressure {
        let sat = w.saturation_at_pressure(pressure)?;
        let t_sat = sat.temperature().get::<kelvin>();
        let (hl, hv) = (sat.liquid.enthalpy_si(), sat.vapor.enthalpy_si());
        if h < hl {
            Ok(PhEquilibrium::Fluid(fluid_t_from_h(
                p,
                h,
                t_fluid_min,
                t_sat,
                true,
            )?))
        } else if h <= hv {
            Ok(PhEquilibrium::LiquidVapor(
                sat.mixture((h - hl) / (hv - hl))?,
            ))
        } else {
            Ok(PhEquilibrium::Fluid(fluid_t_from_h(
                p, h, t_sat, t_top, false,
            )?))
        }
    } else {
        Ok(PhEquilibrium::Fluid(fluid_t_from_h(
            p,
            h,
            t_fluid_min,
            t_top,
            true,
        )?))
    }
}

fn water_h_at(t: f64, p: f64) -> Result<f64, ThermoError> {
    Ok(water().state_tp_si(t, p)?.enthalpy_si())
}
