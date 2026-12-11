//! Equilibrium thermodynamics of fluids.
//!
//! - [`helmholtz`]: the reduced Helmholtz free energy φ(δ, τ) of a
//!   multiparameter fundamental equation of state and its derivatives. This
//!   is the real-gas foundation: any fluid with a reference equation of this
//!   form (IAPWS-95, Span–Wagner CO₂, GERG-2008 pure components, ...) is a
//!   coefficient table.
//! - [`fluid`]: every equilibrium property from φ (p, u, h, s, g, c_v, c_p,
//!   w, μ_JT, κ_T, α_v, B), states from (T, ρ) and (T, p), vapour–liquid
//!   saturation by the Maxwell criterion, two-phase mixtures.
//! - [`iapws95`]: IAPWS-95 for ordinary water.
//! - [`ideal_gas`]: the ideal-gas law and Dalton's law with the CODATA 2022
//!   molar gas constant.
//!
//! ```
//! use worldsim_thermo::iapws95::WATER;
//! use worldsim_units::prelude::*;
//! use worldsim_units::si::{pressure::pascal, thermodynamic_temperature::kelvin};
//!
//! let sat = WATER
//!     .saturation_at_pressure(Pressure::new::<pascal>(101_325.0))
//!     .unwrap();
//! // Normal boiling point of VSMOW water on ITS-90, from IAPWS-95: 373.124 K.
//! assert!((sat.temperature().get::<kelvin>() - 373.124).abs() < 5e-4);
//! ```
//!
//! Model cards: `docs/models/iapws95-water.md`, `docs/models/ideal-gas.md`.

pub mod fluid;
pub mod helmholtz;
pub mod iapws95;
pub mod ideal_gas;

pub use fluid::{
    Equilibrium, HelmholtzFluid, Region, Saturation, State, ThermoError, TwoPhase, Validity,
};
