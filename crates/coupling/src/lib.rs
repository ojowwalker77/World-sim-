//! Multiphysics coupling: how world-sim's single-physics modules exchange
//! mass, energy and momentum and advance together in time.
//!
//! The pieces, each with a model card under `docs/models/`:
//!
//! - [`splitting`]: operator splitting of a coupled evolution
//!   dy/dt = A(y) + B(y) + … into sub-steps of single-physics solvers
//!   (Lie–Trotter, order 1; Strang, order 2; Yoshida/Suzuki triple jump,
//!   order 4). Model card: `operator-splitting.md`.
//! - [`budget`]: bookkeeping that proves a coupled run conserves a quantity:
//!   change of total inventory = what crossed the outer boundary.
//! - [`conduction`]: a 1-D finite-volume heat-conduction participant with
//!   exact discrete energy accounting at its boundaries.
//! - [`conduction2d`]: the same for a 2-D rectangular block.
//! - [`interface`]: conjugate heat transfer between two bodies through a
//!   shared interface, monolithic or partitioned (Dirichlet–Neumann,
//!   staggered or iterated to convergence), with the energy that crosses
//!   the interface handed over as one number so it is conserved exactly.
//!   Model card: `conjugate-heat-transfer.md`.
//! - [`phase_change`]: melting and freezing of a pure substance by a
//!   conservative enthalpy method in mass (Lagrangian) coordinates, coupled
//!   to real equations of state (IAPWS-06 ice, IAPWS-95 water). Model card:
//!   `stefan-melting.md`.
//! - [`thermoelastic`]: transient heat conduction feeding quasi-static
//!   thermal stress in the `worldsim-solids` finite elements, with checks
//!   that the dropped coupling and inertia terms are negligible. Model
//!   card: `thermal-shock.md`.
//! - [`fluid_solid`]: conjugate heat transfer between a Boussinesq fluid
//!   (`worldsim-fluids`) and a conducting solid wall, with the interface
//!   heat handed over exactly. Model card: `conjugate-convection.md`.
//! - [`flame`]: a freely propagating laminar premixed flame, coupling
//!   detailed kinetics and thermochemistry, mixture-averaged transport and
//!   low-Mach ideal-gas flow; the burning velocity is its eigenvalue. Model
//!   card: `premixed-flame.md`.
//! - [`surface`]: the lower boundary of the atmosphere: the skin energy
//!   balance over land (a soil conduction column, or [`ground`] with soil
//!   water, ice and a Kelvin surface humidity) and ocean (a TEOS-10 slab
//!   mixed layer), with implicit fluxes and exact energy and water
//!   hand-over. Model card: `surface-energy-balance.md`.
//! - [`sea_ice`]: thermodynamic sea ice on a slab ocean: an implicit
//!   enthalpy column that freezes out of the mixed layer, melts at both
//!   faces and drains back, conserving energy, water and salt exactly.
//!   Model card: `sea-ice.md`.
//! - [`snow`]: a layered snowpack (conduction, melt and refreezing,
//!   liquid water and runoff, settling, penetrating sunlight, wet-snow
//!   grain growth), solved together with the soil of a land column.
//!   Model card: `snow.md`.
//! - [`soil`]: thermal and hydraulic properties of a soil from its sand,
//!   clay and organic content (CLM5: Cosby, Clapp–Hornberger, Johansen/
//!   Farouki, de Vries). Model card: `soil-properties.md`.
//! - [`soil_water`]: vertical water flow in soil by the Richards equation
//!   (mixed form, exact water balance), with infiltration-excess runoff,
//!   supply-limited evaporation and free or water-table drainage. Model
//!   card: `soil-water.md`.
//! - [`ground`]: soil water and heat together, with pore water freezing
//!   and thawing ("freezing = drying", Dall'Amico et al. 2011), exact
//!   water and energy balance. Model card: `frozen-ground.md`.
//! - [`surface_runoff`]: rain, infiltration, Hortonian runoff and run-on:
//!   planar shallow-water flow (`worldsim_fluids::shallow_water`) over a
//!   field of Richards soil columns, with a closed volume ledger. Model
//!   card: `surface-runoff-infiltration.md`.
//! - [`climate`]: the global atmosphere stepped over the planet's surface,
//!   with the global water budget. Model card: `climate-loop.md`.
//! - [`atmosphere_surface`]: runs land and sea-ice tiles under the global
//!   atmosphere (`worldsim_fluids::primitive`), exchanging fluxes and
//!   implicit corrections each step. Model card:
//!   `surface-energy-balance.md`.
//! - [`analytic`]: exact solutions used as references (two bodies in
//!   contact, the two-phase Neumann solution, the quenched cylinder) and
//!   the error and Bessel functions.
//!
//! Kernels work in coherent SI base units on `f64` (K, W m⁻¹ K⁻¹, kg m⁻³,
//! J kg⁻¹ K⁻¹, s, m, J m⁻², W m⁻²); typed constructors convert from
//! `worldsim-units` quantities at the edges.

pub mod analytic;
pub mod atmosphere_surface;
pub mod budget;
pub mod climate;
pub mod conduction;
pub mod conduction2d;
pub mod earth;
mod enthalpy_column;
pub mod flame;
pub mod fluid_solid;
pub mod ground;
pub mod interface;
pub mod phase_change;
pub mod sea_ice;
pub mod snow;
pub mod soil;
pub mod soil_water;
pub mod splitting;
pub mod surface;
pub mod surface_runoff;
pub mod thermoelastic;
