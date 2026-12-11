//! Symplectic splitting methods for separable Hamiltonians.

use crate::{IntegratorInfo, SeparableHamiltonian};

/// Störmer–Verlet in velocity (kick–drift–kick) form.
///
/// ```text
/// p½ = pₙ + (h/2) F(qₙ)
/// qₙ₊₁ = qₙ + h ∂T/∂p(p½)
/// pₙ₊₁ = p½ + (h/2) F(qₙ₊₁)
/// ```
///
/// Second order, symplectic and symmetric (time-reversible). Its energy
/// error stays bounded, with no secular drift, over exponentially long times
/// (backward error analysis; Hairer, Lubich & Wanner, Acta Numerica 12
/// (2003) 399–450, Theorem 8.1). It conserves exactly (up to rounding) every
/// quadratic invariant of the form qᵀCp, which includes angular momentum
/// under central forces.
#[derive(Debug, Default, Clone)]
pub struct StormerVerlet {
    f: Vec<f64>,
    v: Vec<f64>,
}

impl StormerVerlet {
    /// Declared properties.
    pub const INFO: IntegratorInfo = IntegratorInfo {
        name: "Störmer–Verlet (velocity form)",
        order: 2,
        symplectic: true,
        time_reversible: true,
        adaptive: false,
        reference: "Hairer, Lubich & Wanner, Acta Numerica 12 (2003) 399-450",
    };

    /// Creates the integrator with empty scratch space.
    pub fn new() -> Self {
        Self::default()
    }

    /// Advances (q, p) by one step of size `h` (negative `h` integrates backward).
    pub fn step<H: SeparableHamiltonian + ?Sized>(
        &mut self,
        sys: &H,
        q: &mut [f64],
        p: &mut [f64],
        h: f64,
    ) {
        let n = sys.dof();
        assert!(q.len() == n && p.len() == n, "state length must equal dof");
        self.f.resize(n, 0.0);
        self.v.resize(n, 0.0);

        sys.force(q, &mut self.f);
        for (pi, fi) in p.iter_mut().zip(&self.f) {
            *pi += 0.5 * h * fi;
        }
        sys.dt_dp(p, &mut self.v);
        for (qi, vi) in q.iter_mut().zip(&self.v) {
            *qi += h * vi;
        }
        sys.force(q, &mut self.f);
        for (pi, fi) in p.iter_mut().zip(&self.f) {
            *pi += 0.5 * h * fi;
        }
    }
}

/// Fourth-order symplectic integrator by symmetric composition of
/// Störmer–Verlet ("triple jump"): steps of w₁h, w₀h, w₁h with
///
/// ```text
/// w₁ = 1 / (2 − 2^(1/3)),   w₀ = −2^(1/3) / (2 − 2^(1/3))
/// ```
///
/// H. Yoshida, "Construction of higher order symplectic integrators",
/// Phys. Lett. A 150 (1990) 262–268.
#[derive(Debug, Default, Clone)]
pub struct Yoshida4 {
    inner: StormerVerlet,
}

impl Yoshida4 {
    /// Declared properties.
    pub const INFO: IntegratorInfo = IntegratorInfo {
        name: "Yoshida 4th-order composition",
        order: 4,
        symplectic: true,
        time_reversible: true,
        adaptive: false,
        reference: "Yoshida, Phys. Lett. A 150 (1990) 262-268",
    };

    /// Composition weights (w₁, w₀).
    pub fn weights() -> (f64, f64) {
        let cbrt2 = 2f64.cbrt();
        let w1 = 1.0 / (2.0 - cbrt2);
        let w0 = -cbrt2 / (2.0 - cbrt2);
        (w1, w0)
    }

    /// Creates the integrator.
    pub fn new() -> Self {
        Self::default()
    }

    /// Advances (q, p) by one step of size `h`.
    pub fn step<H: SeparableHamiltonian + ?Sized>(
        &mut self,
        sys: &H,
        q: &mut [f64],
        p: &mut [f64],
        h: f64,
    ) {
        let (w1, w0) = Self::weights();
        self.inner.step(sys, q, p, w1 * h);
        self.inner.step(sys, q, p, w0 * h);
        self.inner.step(sys, q, p, w1 * h);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn yoshida_weights_satisfy_order_conditions() {
        let (w1, w0) = Yoshida4::weights();
        // Consistency: 2 w1 + w0 = 1. Third-order condition: 2 w1³ + w0³ = 0.
        assert!((2.0 * w1 + w0 - 1.0).abs() < 1e-15);
        assert!((2.0 * w1.powi(3) + w0.powi(3)).abs() < 1e-14);
    }
}
