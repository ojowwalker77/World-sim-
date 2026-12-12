//! Physically based spectral renderer for looking at world-sim scenes.
//!
//! The picture is computed from the same physics as the engine, with no
//! look-tuned parameters: the Sun's position and spectrum, the atmosphere's
//! scattering, water's refractive index (IAPWS R9-97 on IAPWS-95 density)
//! and absorption, metals' optical constants and paints' measured
//! reflectances drive a spectral Monte Carlo solution of the light
//! transport equation. The camera is a thin lens that can photograph the
//! world as a scale model, which is what gives tilt-shift photographs
//! their "miniature" look.
//!
//! - [`spectrum`]: wavelengths, the CIE 1931 observer, sRGB, ColorChecker
//!   reflectances.
//! - [`optics`]: Fresnel equations, water, gold.
//! - [`sky`]: Sun and skylight from `worldsim-radiation`.
//! - [`camera`]: the thin-lens miniature camera.
//! - [`geometry`]: triangles and the bounding-volume hierarchy.
//! - [`material`], [`integrator`]: surfaces and the path tracer.
//! - [`image`]: exposure, tone curve, PNG.
//! - [`diorama`]: a procedural riverside town to look at.
//!
//! Model card: `docs/models/spectral-rendering.md`.

pub mod aerosol;
pub mod camera;
pub mod diorama;
pub mod geometry;
pub mod image;
pub mod integrator;
pub mod material;
pub mod math;
pub mod mie;
pub mod optics;
pub mod sky;
pub mod spectrum;
pub mod waves;
