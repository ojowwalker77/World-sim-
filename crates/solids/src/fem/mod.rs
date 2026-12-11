//! Finite-element machinery for solids: meshes, shape functions, the
//! skyline direct solver, and the elasticity, heat-conduction, elastic-wave
//! and contact models built on them.

pub mod contact;
pub mod dofs;
pub mod dynamics;
pub mod elasticity;
pub mod fracture;
pub mod heat;
pub mod mesh;
pub mod plastic;
pub mod shape;
pub mod skyline;

pub use contact::{solve_contact, ContactError, ContactSolution};
pub use dynamics::ExplicitDynamics;
pub use elasticity::{
    Analysis, ElasticProblem, ElasticSolution, ErrorNorms, ThermoelasticMaterial,
};
pub use heat::{HeatProblem, ThermalMaterial, Transient};
pub use mesh::{Mesh, Side};
pub use plastic::{PlasticError, PlasticProblem, StepReport};
