//! IAPWS-95: the IAPWS Formulation 1995 for the thermodynamic properties of
//! ordinary water substance for general and scientific use.
//!
//! Sources:
//! - IAPWS R6-95(2018), *Revised Release on the IAPWS Formulation 1995 for
//!   the Thermodynamic Properties of Ordinary Water Substance for General
//!   and Scientific Use* (2018), <https://www.iapws.org/relguide/IAPWS95-2018.pdf>.
//!   Ideal-part constants n₁°, n₂° are the 2018 values (changed in the 2016
//!   revision so that u and s of the saturated liquid at the triple point
//!   are exactly zero).
//! - W. Wagner and A. Pruß, *J. Phys. Chem. Ref. Data* **31**, 387 (2002),
//!   doi:10.1063/1.1461829: the paper behind the release.
//! - IAPWS SR1-86(1992), *Revised Supplementary Release on Saturation
//!   Properties of Ordinary Water Substance*; W. Wagner and A. Pruß,
//!   *J. Phys. Chem. Ref. Data* **22**, 783 (1993): auxiliary saturation
//!   equations, used here only as solver starting values.
//!
//! Model card: `docs/models/iapws95-water.md`.

use crate::fluid::{HelmholtzFluid, Validity};
use crate::helmholtz::{IdealPart, ResidualTerm};
use worldsim_units::prelude::*;
use worldsim_units::si::{
    mass_density::kilogram_per_cubic_meter, pressure::pascal, thermodynamic_temperature::kelvin,
};

/// Critical temperature T_c, K (also the reducing temperature).
pub const CRITICAL_TEMPERATURE: f64 = 647.096;
/// Critical density ρ_c, kg m⁻³ (also the reducing density).
pub const CRITICAL_DENSITY: f64 = 322.0;
/// Critical pressure p_c, Pa.
pub const CRITICAL_PRESSURE: f64 = 22.064e6;
/// Specific gas constant R of the formulation, J kg⁻¹ K⁻¹.
///
/// IAPWS fixes R = 0.461 518 05 kJ kg⁻¹ K⁻¹, from the molar gas constant
/// 8.314 371 J mol⁻¹ K⁻¹ (the value when the equation was fitted) and
/// M = 18.015 268 g mol⁻¹. The release says to use this value with the
/// equation rather than a newer R_m: the coefficients were fitted with it.
pub const SPECIFIC_GAS_CONSTANT: f64 = 461.518_05;
/// Molar mass of VSMOW water, kg mol⁻¹.
pub const MOLAR_MASS: f64 = 0.018_015_268;
/// Triple-point temperature, K.
pub const TRIPLE_POINT_TEMPERATURE: f64 = 273.16;

/// Planck–Einstein terms (nᵢ°, γᵢ°), i = 4..8 (release Table 1).
const PLANCK_EINSTEIN: [(f64, f64); 5] = [
    (0.012436, 1.28728967),
    (0.97315, 3.53734222),
    (1.2795, 7.74073708),
    (0.96956, 9.24437796),
    (0.24873, 27.5075105),
];

/// Residual part, terms 1–56 (release Table 2). Terms 1–51 are power
/// terms (1–7 without and 8–51 with the exp(−δᶜ) factor, c written as l),
/// 52–54 Gaussian bell-shaped terms, 55–56 non-analytic critical terms.
#[rustfmt::skip]
const RESIDUAL: [ResidualTerm; 56] = [
    ResidualTerm::Power { n: 0.012533547935523, d: 1, t: -0.5, l: 0 }, // 1
    ResidualTerm::Power { n: 7.8957634722828, d: 1, t: 0.875, l: 0 }, // 2
    ResidualTerm::Power { n: -8.7803203303561, d: 1, t: 1.0, l: 0 }, // 3
    ResidualTerm::Power { n: 0.31802509345418, d: 2, t: 0.5, l: 0 }, // 4
    ResidualTerm::Power { n: -0.26145533859358, d: 2, t: 0.75, l: 0 }, // 5
    ResidualTerm::Power { n: -0.0078199751687981, d: 3, t: 0.375, l: 0 }, // 6
    ResidualTerm::Power { n: 0.0088089493102134, d: 4, t: 1.0, l: 0 }, // 7
    ResidualTerm::Power { n: -0.66856572307965, d: 1, t: 4.0, l: 1 }, // 8
    ResidualTerm::Power { n: 0.20433810950965, d: 1, t: 6.0, l: 1 }, // 9
    ResidualTerm::Power { n: -6.6212605039687e-05, d: 1, t: 12.0, l: 1 }, // 10
    ResidualTerm::Power { n: -0.19232721156002, d: 2, t: 1.0, l: 1 }, // 11
    ResidualTerm::Power { n: -0.25709043003438, d: 2, t: 5.0, l: 1 }, // 12
    ResidualTerm::Power { n: 0.16074868486251, d: 3, t: 4.0, l: 1 }, // 13
    ResidualTerm::Power { n: -0.040092828925807, d: 4, t: 2.0, l: 1 }, // 14
    ResidualTerm::Power { n: 3.9343422603254e-07, d: 4, t: 13.0, l: 1 }, // 15
    ResidualTerm::Power { n: -7.5941377088144e-06, d: 5, t: 9.0, l: 1 }, // 16
    ResidualTerm::Power { n: 0.00056250979351888, d: 7, t: 3.0, l: 1 }, // 17
    ResidualTerm::Power { n: -1.5608652257135e-05, d: 9, t: 4.0, l: 1 }, // 18
    ResidualTerm::Power { n: 1.1537996422951e-09, d: 10, t: 11.0, l: 1 }, // 19
    ResidualTerm::Power { n: 3.6582165144204e-07, d: 11, t: 4.0, l: 1 }, // 20
    ResidualTerm::Power { n: -1.3251180074668e-12, d: 13, t: 13.0, l: 1 }, // 21
    ResidualTerm::Power { n: -6.2639586912454e-10, d: 15, t: 1.0, l: 1 }, // 22
    ResidualTerm::Power { n: -0.10793600908932, d: 1, t: 7.0, l: 2 }, // 23
    ResidualTerm::Power { n: 0.017611491008752, d: 2, t: 1.0, l: 2 }, // 24
    ResidualTerm::Power { n: 0.22132295167546, d: 2, t: 9.0, l: 2 }, // 25
    ResidualTerm::Power { n: -0.40247669763528, d: 2, t: 10.0, l: 2 }, // 26
    ResidualTerm::Power { n: 0.58083399985759, d: 3, t: 10.0, l: 2 }, // 27
    ResidualTerm::Power { n: 0.0049969146990806, d: 4, t: 3.0, l: 2 }, // 28
    ResidualTerm::Power { n: -0.031358700712549, d: 4, t: 7.0, l: 2 }, // 29
    ResidualTerm::Power { n: -0.74315929710341, d: 4, t: 10.0, l: 2 }, // 30
    ResidualTerm::Power { n: 0.4780732991548, d: 5, t: 10.0, l: 2 }, // 31
    ResidualTerm::Power { n: 0.020527940895948, d: 6, t: 6.0, l: 2 }, // 32
    ResidualTerm::Power { n: -0.13636435110343, d: 6, t: 10.0, l: 2 }, // 33
    ResidualTerm::Power { n: 0.014180634400617, d: 7, t: 10.0, l: 2 }, // 34
    ResidualTerm::Power { n: 0.0083326504880713, d: 9, t: 1.0, l: 2 }, // 35
    ResidualTerm::Power { n: -0.029052336009585, d: 9, t: 2.0, l: 2 }, // 36
    ResidualTerm::Power { n: 0.038615085574206, d: 9, t: 3.0, l: 2 }, // 37
    ResidualTerm::Power { n: -0.020393486513704, d: 9, t: 4.0, l: 2 }, // 38
    ResidualTerm::Power { n: -0.0016554050063734, d: 9, t: 8.0, l: 2 }, // 39
    ResidualTerm::Power { n: 0.0019955571979541, d: 10, t: 6.0, l: 2 }, // 40
    ResidualTerm::Power { n: 0.00015870308324157, d: 10, t: 9.0, l: 2 }, // 41
    ResidualTerm::Power { n: -1.638856834253e-05, d: 12, t: 8.0, l: 2 }, // 42
    ResidualTerm::Power { n: 0.043613615723811, d: 3, t: 16.0, l: 3 }, // 43
    ResidualTerm::Power { n: 0.034994005463765, d: 4, t: 22.0, l: 3 }, // 44
    ResidualTerm::Power { n: -0.076788197844621, d: 4, t: 23.0, l: 3 }, // 45
    ResidualTerm::Power { n: 0.022446277332006, d: 5, t: 23.0, l: 3 }, // 46
    ResidualTerm::Power { n: -6.2689710414685e-05, d: 14, t: 10.0, l: 4 }, // 47
    ResidualTerm::Power { n: -5.5711118565645e-10, d: 3, t: 50.0, l: 6 }, // 48
    ResidualTerm::Power { n: -0.19905718354408, d: 6, t: 44.0, l: 6 }, // 49
    ResidualTerm::Power { n: 0.31777497330738, d: 6, t: 46.0, l: 6 }, // 50
    ResidualTerm::Power { n: -0.11841182425981, d: 6, t: 50.0, l: 6 }, // 51
    ResidualTerm::Gaussian { n: -31.306260323435, d: 3, t: 0.0, alpha: 20.0, beta: 150.0, gamma: 1.21, epsilon: 1.0 }, // 52
    ResidualTerm::Gaussian { n: 31.546140237781, d: 3, t: 1.0, alpha: 20.0, beta: 150.0, gamma: 1.21, epsilon: 1.0 }, // 53
    ResidualTerm::Gaussian { n: -2521.3154341695, d: 3, t: 4.0, alpha: 20.0, beta: 250.0, gamma: 1.25, epsilon: 1.0 }, // 54
    ResidualTerm::NonAnalytic { n: -0.14874640856724, a: 3.5, b: 0.85, big_b: 0.2, big_c: 28.0, big_d: 700.0, big_a: 0.32, beta: 0.3 }, // 55
    ResidualTerm::NonAnalytic { n: 0.31806110878444, a: 3.5, b: 0.95, big_b: 0.2, big_c: 32.0, big_d: 800.0, big_a: 0.32, beta: 0.3 }, // 56
];

/// The IAPWS-95 equation of state for H₂O.
pub static WATER: HelmholtzFluid = HelmholtzFluid {
    name: "H2O, IAPWS-95 (R6-95(2018))",
    specific_gas_constant: SPECIFIC_GAS_CONSTANT,
    molar_mass: MOLAR_MASS,
    reducing_temperature: CRITICAL_TEMPERATURE,
    reducing_density: CRITICAL_DENSITY,
    critical_temperature: CRITICAL_TEMPERATURE,
    critical_density: CRITICAL_DENSITY,
    critical_pressure: CRITICAL_PRESSURE,
    triple_point_temperature: TRIPLE_POINT_TEMPERATURE,
    ideal: IdealPart {
        // Release Table 1, n₁° and n₂° (2018 values), n₃°.
        a1: -8.3204464837497,
        a2: 6.6832105275932,
        a3: 3.00632,
        planck_einstein: &PLANCK_EINSTEIN,
    },
    residual: &RESIDUAL,
    validity: Validity {
        // Release, range of validity: the stable fluid region from the melting
        // curve to 1273 K at pressures to 1000 MPa. 251.165 K is the lowest
        // temperature on the melting curve (ice Ih–III–liquid triple point).
        // Reasonable extrapolation: to 5000 K and 100 GPa.
        t_min: 251.165,
        t_max: 1273.0,
        p_max: 1.0e9,
        t_max_extrapolated: 5000.0,
        p_max_extrapolated: 1.0e11,
    },
    saturation_guess: saturation_densities_aux_si,
    saturation_pressure_guess: saturation_pressure_aux_si,
};

/// Auxiliary-equation coefficients (Wagner & Pruß 1993; IAPWS SR1-86(1992)).
mod aux {
    /// Vapour pressure: aᵢ, exponents 1, 1.5, 3, 3.5, 4, 7.5.
    pub const A: [(f64, f64); 6] = [
        (-7.85951783, 1.0),
        (1.84408259, 1.5),
        (-11.7866497, 3.0),
        (22.6807411, 3.5),
        (-15.9618719, 4.0),
        (1.80122502, 7.5),
    ];
    /// Saturated liquid density: bᵢ, exponents 1/3 … 110/3.
    pub const B: [(f64, f64); 6] = [
        (1.99274064, 1.0 / 3.0),
        (1.09965342, 2.0 / 3.0),
        (-0.510839303, 5.0 / 3.0),
        (-1.75493479, 16.0 / 3.0),
        (-45.5170352, 43.0 / 3.0),
        (-6.74694450e5, 110.0 / 3.0),
    ];
    /// Saturated vapour density: cᵢ, exponents 2/6 … 71/6.
    pub const C: [(f64, f64); 6] = [
        (-2.03150240, 2.0 / 6.0),
        (-2.68302940, 4.0 / 6.0),
        (-5.38626492, 8.0 / 6.0),
        (-17.2991605, 18.0 / 6.0),
        (-44.7586581, 37.0 / 6.0),
        (-63.9201063, 71.0 / 6.0),
    ];
}

fn theta(t: f64) -> f64 {
    1.0 - t / CRITICAL_TEMPERATURE
}

pub(crate) fn saturation_pressure_aux_si(t: f64) -> f64 {
    let th = theta(t);
    let s: f64 = aux::A.iter().map(|&(a, e)| a * th.powf(e)).sum();
    CRITICAL_PRESSURE * (CRITICAL_TEMPERATURE / t * s).exp()
}

/// The auxiliary vapour pressure and its slope dp_σ/dT (Pa, Pa/K):
/// ln p_σ = ln p_c + (T_c/T) S(θ), θ = 1 − T/T_c, so
/// d ln p_σ/dT = −(T_c/T²) S − S′(θ)/T.
pub(crate) fn saturation_pressure_aux_slope_si(t: f64) -> (f64, f64) {
    let th = theta(t);
    let s: f64 = aux::A.iter().map(|&(a, e)| a * th.powf(e)).sum();
    let ds: f64 = aux::A.iter().map(|&(a, e)| a * e * th.powf(e - 1.0)).sum();
    let p = CRITICAL_PRESSURE * (CRITICAL_TEMPERATURE / t * s).exp();
    let dlnp = -CRITICAL_TEMPERATURE / (t * t) * s - ds / t;
    (p, p * dlnp)
}

pub(crate) fn saturation_densities_aux_si(t: f64) -> (f64, f64) {
    let th = theta(t);
    let l: f64 = 1.0 + aux::B.iter().map(|&(b, e)| b * th.powf(e)).sum::<f64>();
    let v: f64 = aux::C.iter().map(|&(c, e)| c * th.powf(e)).sum();
    (CRITICAL_DENSITY * l, CRITICAL_DENSITY * v.exp())
}

/// Auxiliary saturation equations of IAPWS SR1-86(1992). They are
/// independent correlations, consistent with IAPWS-95 to within their own
/// uncertainty; the engine uses them only as starting values. For
/// saturation properties use [`HelmholtzFluid::saturation_at_temperature`].
pub mod auxiliary {
    use super::*;

    /// Vapour pressure p_σ(T). Valid from 273.16 K to T_c.
    pub fn saturation_pressure(temperature: ThermodynamicTemperature) -> Pressure {
        Pressure::new::<pascal>(saturation_pressure_aux_si(temperature.get::<kelvin>()))
    }

    /// Saturated liquid density ρ′(T).
    pub fn saturated_liquid_density(temperature: ThermodynamicTemperature) -> MassDensity {
        let (l, _) = saturation_densities_aux_si(temperature.get::<kelvin>());
        MassDensity::new::<kilogram_per_cubic_meter>(l)
    }

    /// Saturated vapour density ρ″(T).
    pub fn saturated_vapor_density(temperature: ThermodynamicTemperature) -> MassDensity {
        let (_, v) = saturation_densities_aux_si(temperature.get::<kelvin>());
        MassDensity::new::<kilogram_per_cubic_meter>(v)
    }
}
