//! Finite-element machinery for solids: meshes, shape functions, the
//! skyline direct solver, and the elasticity, heat-conduction, elastic-wave,
//! contact, plasticity, fracture and finite-strain models built on them.

pub mod contact;
pub mod dofs;
pub mod dynamics;
pub mod elasticity;
pub mod fracture;
pub mod heat;
pub mod hyperelastic;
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
pub use hyperelastic::{HyperelasticError, HyperelasticProblem, HyperelasticStep, NeoHookean};
pub use mesh::{Mesh, Side};
pub use plastic::{PlasticError, PlasticProblem, StepReport};
