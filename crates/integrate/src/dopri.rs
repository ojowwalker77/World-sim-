//! Dormand–Prince 5(4) embedded Runge–Kutta method with step-size control.

use crate::{IntegratorInfo, OdeSystem};

// Butcher tableau: J. R. Dormand & P. J. Prince, "A family of embedded
// Runge-Kutta formulae", J. Comput. Appl. Math. 6 (1980) 19-26; as tabulated
// in Hairer, Norsett & Wanner, Solving ODEs I, 2nd ed. (1993), Table II.5.2.
const C: [f64; 7] = [0.0, 1.0 / 5.0, 3.0 / 10.0, 4.0 / 5.0, 8.0 / 9.0, 1.0, 1.0];
const A2: [f64; 1] = [1.0 / 5.0];
const A3: [f64; 2] = [3.0 / 40.0, 9.0 / 40.0];
const A4: [f64; 3] = [44.0 / 45.0, -56.0 / 15.0, 32.0 / 9.0];
const A5: [f64; 4] = [
    19372.0 / 6561.0,
    -25360.0 / 2187.0,
    64448.0 / 6561.0,
    -212.0 / 729.0,
];
const A6: [f64; 5] = [
    9017.0 / 3168.0,
    -355.0 / 33.0,
    46732.0 / 5247.0,
    49.0 / 176.0,
    -5103.0 / 18656.0,
];
/// 5th-order weights; also row 7 of A (first-same-as-last property).
const B: [f64; 7] = [
    35.0 / 384.0,
    0.0,
    500.0 / 1113.0,
    125.0 / 192.0,
    -2187.0 / 6784.0,
    11.0 / 84.0,
    0.0,
];
/// 4th-order embedded weights b̂.
const BHAT: [f64; 7] = [
    5179.0 / 57600.0,
    0.0,
    7571.0 / 16695.0,
    393.0 / 640.0,
    -92097.0 / 339200.0,
    187.0 / 2100.0,
    1.0 / 40.0,
];

/// Error tolerances: each component is scaled by atol + rtol·max(|y₀|, |y₁|).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Tolerance {
    /// Absolute tolerance, in the units of the state components.
    pub atol: f64,
    /// Relative tolerance.
    pub rtol: f64,
}

/// Step-size controller parameters (Hairer, Nørsett & Wanner, §II.4).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StepControl {
    /// Safety factor `fac` in h_new = h · fac · (1/err)^(1/5).
    pub safety: f64,
    /// Largest allowed growth factor per step.
    pub fac_max: f64,
    /// Smallest allowed shrink factor per step.
    pub fac_min: f64,
    /// Give up after this many steps.
    pub max_steps: usize,
}

impl Default for StepControl {
    fn default() -> Self {
        Self {
            safety: 0.9,
            fac_max: 5.0,
            fac_min: 0.2,
            max_steps: 10_000_000,
        }
    }
}

/// Work done by an adaptive integration.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct AdaptiveStats {
    /// Accepted steps.
    pub accepted: usize,
    /// Rejected steps.
    pub rejected: usize,
    /// Right-hand-side evaluations.
    pub rhs_evals: usize,
}

/// Why an adaptive integration stopped early.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum IntegrationError {
    /// The step size fell below the resolution of t.
    StepTooSmall {
        /// Time reached.
        t: f64,
    },
    /// `StepControl::max_steps` was exceeded.
    TooManySteps {
        /// Time reached.
        t: f64,
    },
    /// The state became NaN or infinite.
    NonFinite {
        /// Time reached.
        t: f64,
    },
}

/// Dormand–Prince 5(4): explicit Runge–Kutta pair with 7 stages (6 new
/// evaluations per step thanks to FSAL), propagating the 5th-order solution
/// and using the embedded 4th-order solution to estimate the local error.
#[derive(Debug, Default, Clone)]
pub struct DormandPrince54 {
    k: [Vec<f64>; 7],
    tmp: Vec<f64>,
    y1: Vec<f64>,
    /// Controller parameters.
    pub control: StepControl,
}

impl DormandPrince54 {
    /// Declared properties.
    pub const INFO: IntegratorInfo = IntegratorInfo {
        name: "Dormand-Prince 5(4)",
        order: 5,
        symplectic: false,
        time_reversible: false,
        adaptive: true,
        reference: "Dormand & Prince, J. Comput. Appl. Math. 6 (1980) 19-26",
    };

    /// Creates the integrator with default step control.
    pub fn new() -> Self {
        Self::default()
    }

    fn resize(&mut self, n: usize) {
        for k in &mut self.k {
            k.resize(n, 0.0);
        }
        self.tmp.resize(n, 0.0);
        self.y1.resize(n, 0.0);
    }

    /// Computes stages 2..7 given k[0] = f(t, y); writes the 5th-order
    /// solution to `self.y1`, k[6] = f(t+h, y1), and returns the scaled
    /// error norm (or the raw error vector norm when `tol` is None).
    fn attempt<S: OdeSystem + ?Sized>(
        &mut self,
        sys: &S,
        t: f64,
        y: &[f64],
        h: f64,
        tol: Option<Tolerance>,
    ) -> f64 {
        let n = y.len();
        let rows: [&[f64]; 5] = [&A2, &A3, &A4, &A5, &A6];
        for (s, row) in rows.iter().enumerate() {
            let stage = s + 1;
            for i in 0..n {
                let mut acc = 0.0;
                for (j, a) in row.iter().enumerate() {
                    acc += a * self.k[j][i];
                }
                self.tmp[i] = y[i] + h * acc;
            }
            sys.rhs(t + C[stage] * h, &self.tmp, &mut self.k[stage]);
        }
        for i in 0..n {
            let mut acc = 0.0;
            for (j, b) in B.iter().enumerate().take(6) {
                acc += b * self.k[j][i];
            }
            self.y1[i] = y[i] + h * acc;
        }
        sys.rhs(t + h, &self.y1, &mut self.k[6]);

        let mut sum = 0.0;
        for i in 0..n {
            let mut e = 0.0;
            for j in 0..7 {
                e += (B[j] - BHAT[j]) * self.k[j][i];
            }
            let e = h * e;
            let sc = match tol {
                Some(t) => t.atol + t.rtol * y[i].abs().max(self.y1[i].abs()),
                None => 1.0,
            };
            sum += (e / sc).powi(2);
        }
        (sum / n as f64).sqrt()
    }

    /// One step of fixed size `h` with no error control (used to verify the
    /// order of the method). Advances y from t to t + h.
    pub fn step_fixed<S: OdeSystem + ?Sized>(&mut self, sys: &S, t: f64, y: &mut [f64], h: f64) {
        let n = sys.dim();
        assert_eq!(y.len(), n, "state length must equal dim");
        self.resize(n);
        sys.rhs(t, y, &mut self.k[0]);
        self.attempt(sys, t, y, h, None);
        y.copy_from_slice(&self.y1);
    }

    /// Integrates y from `t0` to `t_end` with error control, landing exactly
    /// on `t_end`. `h0` is the first trial step; if None it is chosen by the
    /// algorithm of Hairer, Nørsett & Wanner (§II.4, p. 169).
    pub fn integrate<S: OdeSystem + ?Sized>(
        &mut self,
        sys: &S,
        t0: f64,
        y: &mut [f64],
        t_end: f64,
        tol: Tolerance,
        h0: Option<f64>,
    ) -> Result<AdaptiveStats, IntegrationError> {
        let n = sys.dim();
        assert_eq!(y.len(), n, "state length must equal dim");
        assert!(tol.atol >= 0.0 && tol.rtol >= 0.0 && tol.atol + tol.rtol > 0.0);
        self.resize(n);
        let mut stats = AdaptiveStats::default();
        let dir = if t_end >= t0 { 1.0 } else { -1.0 };
        let mut t = t0;
        if t == t_end {
            return Ok(stats);
        }

        sys.rhs(t, y, &mut self.k[0]);
        stats.rhs_evals += 1;
        let mut h = match h0 {
            Some(h) => h.abs() * dir,
            None => {
                let h = self.initial_step(sys, t, y, tol, dir);
                stats.rhs_evals += 1;
                h
            }
        };
        let mut last_rejected = false;

        loop {
            if stats.accepted + stats.rejected >= self.control.max_steps {
                return Err(IntegrationError::TooManySteps { t });
            }
            let remaining = t_end - t;
            let last = (h - remaining) * dir >= 0.0;
            if last {
                h = remaining;
            }
            if t + h == t {
                return Err(IntegrationError::StepTooSmall { t });
            }

            let err = self.attempt(sys, t, y, h, Some(tol));
            stats.rhs_evals += 6;
            if !err.is_finite() {
                return Err(IntegrationError::NonFinite { t });
            }

            let fac_max = if last_rejected {
                1.0
            } else {
                self.control.fac_max
            };
            let factor = if err == 0.0 {
                fac_max
            } else {
                (self.control.safety * err.powf(-0.2)).clamp(self.control.fac_min, fac_max)
            };

            if err <= 1.0 {
                stats.accepted += 1;
                t = if last { t_end } else { t + h };
                y.copy_from_slice(&self.y1);
                // First-same-as-last: f(t+h, y1) is the next step's k1.
                let (first, rest) = self.k.split_at_mut(6);
                first[0].copy_from_slice(&rest[0]);
                if last {
                    return Ok(stats);
                }
                last_rejected = false;
            } else {
                stats.rejected += 1;
                last_rejected = true;
            }
            h *= factor;
        }
    }

    fn initial_step<S: OdeSystem + ?Sized>(
        &mut self,
        sys: &S,
        t: f64,
        y: &[f64],
        tol: Tolerance,
        dir: f64,
    ) -> f64 {
        let n = y.len() as f64;
        let norm = |v: &[f64]| -> f64 {
            (v.iter()
                .zip(y)
                .map(|(vi, yi)| (vi / (tol.atol + tol.rtol * yi.abs())).powi(2))
                .sum::<f64>()
                / n)
                .sqrt()
        };
        let d0 = norm(y);
        let d1 = norm(&self.k[0]);
        let h0 = if d0 < 1e-5 || d1 < 1e-5 {
            1e-6
        } else {
            0.01 * d0 / d1
        };
        for i in 0..y.len() {
            self.tmp[i] = y[i] + dir * h0 * self.k[0][i];
        }
        sys.rhs(t + dir * h0, &self.tmp, &mut self.k[1]);
        let diff: Vec<f64> = self.k[1]
            .iter()
            .zip(&self.k[0])
            .map(|(a, b)| a - b)
            .collect();
        let d2 = norm(&diff) / h0;
        let h1 = if d1.max(d2) <= 1e-15 {
            (h0 * 1e-3).max(1e-6)
        } else {
            (0.01 / d1.max(d2)).powf(1.0 / 5.0)
        };
        dir * (100.0 * h0).min(h1)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tableau_satisfies_basic_order_conditions() {
        // Row sums of A equal c.
        let rows: [&[f64]; 5] = [&A2, &A3, &A4, &A5, &A6];
        for (s, row) in rows.iter().enumerate() {
            let sum: f64 = row.iter().sum();
            assert!((sum - C[s + 1]).abs() < 1e-14, "row {}", s + 2);
        }
        // Weights sum to one; b·c = 1/2; b·c² = 1/3; b·c³ = 1/4; b·c⁴ = 1/5.
        for (weights, max_k) in [(&B, 5), (&BHAT, 4)] {
            for k in 0..max_k {
                let lhs: f64 = weights.iter().zip(C).map(|(b, c)| b * c.powi(k)).sum();
                assert!((lhs - 1.0 / (k as f64 + 1.0)).abs() < 1e-14, "k={k}");
            }
        }
    }
}
