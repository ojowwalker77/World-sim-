//! The classical fourth-order Runge–Kutta method.

use crate::{IntegratorInfo, OdeSystem};

/// Classical Runge–Kutta method of order 4 (Kutta, 1901).
///
/// ```text
/// k₁ = f(t, y)
/// k₂ = f(t + h/2, y + h k₁/2)
/// k₃ = f(t + h/2, y + h k₂/2)
/// k₄ = f(t + h, y + h k₃)
/// yₙ₊₁ = y + h (k₁ + 2k₂ + 2k₃ + k₄) / 6
/// ```
///
/// Not symplectic: on Hamiltonian problems its energy error drifts
/// secularly. Reference: Hairer, Nørsett & Wanner, *Solving Ordinary
/// Differential Equations I*, 2nd ed., Springer (1993), §II.1, Table 1.2.
#[derive(Debug, Default, Clone)]
pub struct Rk4 {
    k: [Vec<f64>; 4],
    tmp: Vec<f64>,
}

impl Rk4 {
    /// Declared properties.
    pub const INFO: IntegratorInfo = IntegratorInfo {
        name: "classical Runge-Kutta 4",
        order: 4,
        symplectic: false,
        time_reversible: false,
        adaptive: false,
        reference: "Hairer, Norsett & Wanner, Solving ODEs I (1993), Sec. II.1",
    };

    /// Creates the integrator.
    pub fn new() -> Self {
        Self::default()
    }

    /// Advances y from t to t + h.
    pub fn step<S: OdeSystem + ?Sized>(&mut self, sys: &S, t: f64, y: &mut [f64], h: f64) {
        let n = sys.dim();
        assert_eq!(y.len(), n, "state length must equal dim");
        for k in &mut self.k {
            k.resize(n, 0.0);
        }
        self.tmp.resize(n, 0.0);
        let [k1, k2, k3, k4] = &mut self.k;

        sys.rhs(t, y, k1);
        for i in 0..n {
            self.tmp[i] = y[i] + 0.5 * h * k1[i];
        }
        sys.rhs(t + 0.5 * h, &self.tmp, k2);
        for i in 0..n {
            self.tmp[i] = y[i] + 0.5 * h * k2[i];
        }
        sys.rhs(t + 0.5 * h, &self.tmp, k3);
        for i in 0..n {
            self.tmp[i] = y[i] + h * k3[i];
        }
        sys.rhs(t + h, &self.tmp, k4);
        for i in 0..n {
            y[i] += h / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
        }
    }
}
