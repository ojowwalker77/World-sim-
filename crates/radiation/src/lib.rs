//! Atmospheric radiative transfer for world-sim.
//!
//! - [`planck`]: black-body emission (Planck's law, band integrals,
//!   Stefan–Boltzmann) from the CODATA constants.
//! - [`rayleigh`]: Rayleigh scattering cross sections and optical depths of
//!   dry air (Bodhaine et al. 1999).
//! - [`solar`]: solar position, Earth–Sun distance, top-of-atmosphere
//!   insolation and its exact time average.
//! - [`longwave`]: thermal emission and absorption in a non-scattering
//!   atmosphere with angular quadrature and linear-in-τ sources.
//! - [`shortwave`]: two-stream multiple scattering (Meador–Weaver with
//!   Zdunkowski PIFM coefficients), delta scaling and the adding method.
//! - [`column`]: per-column fluxes and heating rates, the interface used
//!   by the atmosphere core.
//! - [`standard_atmosphere`]: the U.S. Standard Atmosphere, 1976.
//! - [`quadrature`]: Gauss–Legendre rules.
//!
//! Gas absorption (HITRAN line-by-line and a k-distribution) plugs into
//! [`column::LongwaveOptics`] and [`column::ShortwaveOptics`].
//!
//! Model card: `docs/models/radiative-transfer.md`.

pub mod column;
pub mod longwave;
pub mod planck;
pub mod quadrature;
pub mod rayleigh;
pub mod shortwave;
pub mod solar;
pub mod standard_atmosphere;
