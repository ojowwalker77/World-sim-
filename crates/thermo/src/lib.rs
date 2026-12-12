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
//! - [`ice`]: ice Ih from the IAPWS-06 Gibbs function.
//! - [`phase`]: melting and sublimation curves (IAPWS R14-08), ice–liquid
//!   and ice–vapour equilibrium by equal Gibbs energy, the stable phase at
//!   (T, p), and the (p, h) equilibrium across ice, liquid and vapour. The
//!   fluid-only (ρ, u) equilibrium for flow solvers is
//!   [`HelmholtzFluid::equilibrium_rho_u`].
//! - [`seawater`]: TEOS-10 seawater: the IAPWS-08/IAPWS-09 Gibbs function
//!   and every property from it, Conservative Temperature, freezing against
//!   ice Ih, and the 75-term density and buoyancy for ocean models
//!   ([`seawater::roquet`]).
//! - [`sea_ice`]: freeze/thaw in flow cells: the equilibrium of water or
//!   seawater with ice Ih from (p, h, S_bulk), with derivatives.
//! - [`transport`]: viscosity (IAPWS R12-08) and thermal conductivity
//!   (IAPWS R15-11) of water with critical enhancements, and ice Ih
//!   conductivity.
//! - [`humid_air`]: saturation vapour pressure over water and ice, latent
//!   heats, the enhancement factor and saturation specific humidity for
//!   atmosphere models.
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
//! Model cards: `docs/models/iapws95-water.md`, `docs/models/ice-ih.md`,
//! `docs/models/water-phases.md`, `docs/models/seawater-teos10.md`,
//! `docs/models/water-transport.md`, `docs/models/sea-ice-equilibrium.md`,
//! `docs/models/ideal-gas.md`.

pub mod fluid;
pub mod helmholtz;
pub mod humid_air;
pub mod iapws95;
pub mod ice;
pub mod ideal_gas;
pub mod phase;
pub mod sea_ice;
pub mod seawater;
mod solve;
pub mod transport;

pub use fluid::{
    Equilibrium, HelmholtzFluid, Region, Saturation, State, ThermoError, TwoPhase, Validity,
};
