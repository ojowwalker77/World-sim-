//! One-dimensional linear harmonic oscillator (mass on an ideal spring).
//!
//! H(q, p) = p² / (2m) + k q² / 2, so q' = p/m, p' = −k q.
//! Exact solution with ω = √(k/m):
//!
//! ```text
//! q(t) = q₀ cos ωt + (p₀ / (m ω)) sin ωt
//! p(t) = p₀ cos ωt − m ω q₀ sin ωt
//! ```
//!
//! Reference: Goldstein, Poole & Safko, *Classical Mechanics*, 3rd ed. (2002),
//! §8.6. Model card: `docs/models/harmonic-oscillator.md`.

use worldsim_integrate::SeparableHamiltonian;
use worldsim_units::derived::Stiffness;
use worldsim_units::prelude::*;

/// Mass `m` on a linear spring of stiffness `k` (Hooke's law, F = −k q).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HarmonicOscillator {
    m: f64,
    k: f64,
}

impl HarmonicOscillator {
    /// Creates the model. Panics unless mass and stiffness are positive and finite.
    pub fn new(mass: Mass, stiffness: Stiffness) -> Self {
        let (m, k) = (mass.value, stiffness.value);
        assert!(m > 0.0 && m.is_finite(), "mass must be positive");
        assert!(k > 0.0 && k.is_finite(), "stiffness must be positive");
        Self { m, k }
    }

    /// Angular frequency ω = √(k/m).
    pub fn angular_frequency(&self) -> AngularVelocity {
        AngularVelocity {
            dimension: std::marker::PhantomData,
            units: std::marker::PhantomData,
            value: (self.k / self.m).sqrt(),
        }
    }

    /// Total energy H(q, p) in joules, for state values in SI (m, kg m s⁻¹).
    pub fn energy_si(&self, q: f64, p: f64) -> f64 {
        p * p / (2.0 * self.m) + 0.5 * self.k * q * q
    }

    /// Exact state (q, p) at time `t` (s) from (q₀, p₀) at t = 0, in SI.
    pub fn exact_si(&self, q0: f64, p0: f64, t: f64) -> (f64, f64) {
        let w = (self.k / self.m).sqrt();
        let (s, c) = (w * t).sin_cos();
        (q0 * c + p0 / (self.m * w) * s, p0 * c - self.m * w * q0 * s)
    }
}

impl SeparableHamiltonian for HarmonicOscillator {
    fn dof(&self) -> usize {
        1
    }
    fn dt_dp(&self, p: &[f64], out: &mut [f64]) {
        out[0] = p[0] / self.m;
    }
    fn force(&self, q: &[f64], out: &mut [f64]) {
        out[0] = -self.k * q[0];
    }
}
