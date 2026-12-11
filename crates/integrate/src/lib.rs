//! Numerical integrators for ordinary differential equations.
//!
//! Every integrator declares its properties in an [`IntegratorInfo`]: order
//! of accuracy, whether it is symplectic and time-reversible, whether it
//! controls its own error, and the published source of its coefficients.
//! These claims are checked by the test suite (observed convergence order,
//! long-run energy behaviour, time reversibility).
//!
//! The kernels work on `f64` slices whose entries are in coherent SI base
//! units; the model layer (for example `worldsim-mechanics`) is responsible
//! for converting typed quantities to and from that state vector.
//!
//! Two problem shapes are supported:
//!
//! - [`OdeSystem`]: a general first-order system y' = f(t, y), integrated by
//!   [`Rk4`] (fixed step) or [`DormandPrince54`] (adaptive, error-controlled).
//! - [`StiffOdeSystem`]: a stiff system y' = f(t, y) that also supplies its
//!   Jacobian, integrated by the Rosenbrock method [`Rodas4`].
//! - [`SeparableHamiltonian`]: H(q, p) = T(p) + V(q), integrated by the
//!   symplectic splitting methods [`StormerVerlet`] and [`Yoshida4`].

mod dopri;
pub mod linalg;
mod rk4;
mod rodas;
mod symplectic;

pub use dopri::{AdaptiveStats, DormandPrince54, IntegrationError, StepControl, Tolerance};
pub use rk4::Rk4;
pub use rodas::{Rodas4, RodasControl, RosenbrockStats, StiffOdeSystem};
pub use symplectic::{StormerVerlet, Yoshida4};

/// Declared properties of an integrator.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct IntegratorInfo {
    /// Short name.
    pub name: &'static str,
    /// Order of the global error, p: error = O(hᵖ).
    pub order: u32,
    /// Preserves the symplectic two-form of Hamiltonian flows.
    pub symplectic: bool,
    /// Integrating forward by h then backward by h returns to the start
    /// (up to rounding).
    pub time_reversible: bool,
    /// Estimates its local error and adapts the step size.
    pub adaptive: bool,
    /// Where the method and its coefficients come from.
    pub reference: &'static str,
}

/// A first-order system y' = f(t, y).
pub trait OdeSystem {
    /// Length of the state vector.
    fn dim(&self) -> usize;
    /// Writes f(t, y) into `dydt`.
    fn rhs(&self, t: f64, y: &[f64], dydt: &mut [f64]);
}

/// A separable Hamiltonian H(q, p) = T(p) + V(q), autonomous in time.
///
/// Equations of motion: q' = ∂T/∂p, p' = −∂V/∂q.
pub trait SeparableHamiltonian {
    /// Number of generalized coordinates (length of q and of p).
    fn dof(&self) -> usize;
    /// Writes ∂T/∂p (the velocity, q') into `out`.
    fn dt_dp(&self, p: &[f64], out: &mut [f64]);
    /// Writes −∂V/∂q (the generalized force, p') into `out`.
    fn force(&self, q: &[f64], out: &mut [f64]);
}

/// Adapter: any [`SeparableHamiltonian`] is also an [`OdeSystem`] with state
/// y = (q, p), so it can be integrated by non-symplectic methods for comparison.
pub struct AsOde<'a, H: SeparableHamiltonian + ?Sized>(pub &'a H);

impl<H: SeparableHamiltonian + ?Sized> OdeSystem for AsOde<'_, H> {
    fn dim(&self) -> usize {
        2 * self.0.dof()
    }
    fn rhs(&self, _t: f64, y: &[f64], dydt: &mut [f64]) {
        let n = self.0.dof();
        let (q, p) = y.split_at(n);
        let (dq, dp) = dydt.split_at_mut(n);
        self.0.dt_dp(p, dq);
        self.0.force(q, dp);
    }
}
