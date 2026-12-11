//! Solid mechanics and materials for world-sim.
//!
//! - [`tensor`]: symmetric tensors and stiffness matrices in Voigt notation.
//! - [`elastic`]: Hooke's law for isotropic and anisotropic (crystal)
//!   solids, Voigt–Reuss–Hill averages, Christoffel wave speeds.
//! - [`fem`]: finite elements for thermoelastic statics, heat conduction,
//!   elastic waves and frictionless contact in 2-D and axisymmetry.
//! - [`analytic`]: closed-form elasticity solutions used as verification
//!   references.
//! - [`plasticity`]: J2, Drucker–Prager and Mohr–Coulomb return mapping.
//! - [`materials`]: measured properties of minerals and rocks with sources.
//!
//! Model card: `docs/models/linear-elasticity.md`.

pub mod analytic;
pub mod elastic;
pub mod fem;
pub mod materials;
pub mod plasticity;
pub mod tensor;
