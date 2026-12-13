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
//! - [`solar_spectrum`]: the TSIS-1 HSRS solar spectrum, 115 nm to 200 µm.
//! - [`column`]: per-column fluxes and heating rates, the interface used
//!   by the atmosphere core.
//! - [`standard_atmosphere`]: the U.S. Standard Atmosphere, 1976.
//! - [`hitran`]: HITRAN line parameters, isotopologues and TIPS-2025
//!   partition sums.
//! - [`lineshape`]: Faddeeva function, Voigt, Doppler and Lorentz profiles.
//! - [`lbl`]: line-by-line absorption cross sections.
//! - [`lbl_longwave`]: line-by-line longwave reference fluxes of a column.
//! - [`multigrid`]: multigrid summation of many lines on a fine grid.
//! - [`continuum`]: the MT_CKD 4.3 water-vapour continuum.
//! - [`continua`]: the MT_CKD 4.3 CO₂, O₃, O₂ and N₂ continua.
//! - [`ckdmip`]: the CKDMIP benchmark profiles and reference fluxes.
//! - [`quadrature`]: Gauss–Legendre rules.
//!
//! Gas absorption (line-by-line reference here, a k-distribution next)
//! plugs into [`column::LongwaveOptics`] and [`column::ShortwaveOptics`].
//!
//! Model cards: `docs/models/radiative-transfer.md`,
//! `docs/models/gas-absorption.md`.

pub mod aerosol_optics;
pub mod afgl;
pub mod ckd_model;
pub mod ckdmip;
pub mod cloud_optics;
pub mod column;
pub mod continua;
pub mod continuum;
pub mod effective_radius;
pub mod hitran;
pub mod lbl;
pub mod lbl_longwave;
pub mod lineshape;
pub mod longwave;
pub mod multigrid;
pub mod planck;
pub mod quadrature;
pub mod rayleigh;
pub mod shortwave;
pub mod solar;
pub mod solar_spectrum;
pub mod standard_atmosphere;
pub mod tripleclouds;
