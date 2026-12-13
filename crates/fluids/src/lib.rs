//! Compressible fluid dynamics for world-sim.
//!
//! A conservative finite-volume solver for the Euler and Navier–Stokes
//! equations, with pluggable equations of state ([`eos`]), transport
//! properties ([`transport`]) and source terms ([`solver::SourceTerm`]), plus
//! the exact Riemann solver used as a verification reference ([`riemann`]).
//!
//! Model card: `docs/models/compressible-flow.md`.

pub mod boundary_layer;
pub mod boussinesq;
pub mod cloud_cover;
pub mod clouds;
pub mod convection;
pub mod earth;
pub mod eos;
pub mod flux;
pub mod grid;
pub mod poisson;
pub mod primitive;
pub mod radiative_heating;
pub mod riemann;
pub mod shallow_water;
pub mod solver;
pub mod sphere;
pub mod surface_layer;
pub mod tracer_transport;
pub mod transport;
pub mod water_enthalpy;

pub use boussinesq::{
    Boussinesq, BoussinesqFluid, BuoyancyModel, LinearEquationOfState, Side as BoussinesqSide,
    Smagorinsky, Teos10Seawater, Thermal,
};
pub use eos::{EquationOfState, IdealGas};
pub use flux::Limiter;
pub use grid::Grid;
pub use riemann::{ExactRiemann, Side};
pub use solver::{
    Boundary, FlowSolver, NonPhysicalState, Primitive, SourceTerm, Totals, UniformGravity,
};
pub use transport::{ConstantTransport, Sutherland, Transport};
