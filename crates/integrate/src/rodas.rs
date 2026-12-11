//! RODAS: a stiffly accurate, L-stable Rosenbrock method of order 4(3).
//!
//! Method and coefficients: E. Hairer & G. Wanner, *Solving Ordinary
//! Differential Equations II: Stiff and Differential-Algebraic Problems*,
//! 2nd ed., Springer (1996), §VI.4, as implemented in
//! Hairer's Fortran code `rodas.f` (subroutine `ROCOE`, METH = 1), retrieved
//! from <https://www.unige.ch/~hairer/prog/stiff/rodas.f> on 2026-12-11. The
//! coefficients below are copied digit for digit from that file.
//!
//! The method is written in Hairer's transformed form. With
//! E = (1/(hγ)) I − J, J = ∂f/∂y and f_t = ∂f/∂t, the six stages are
//!
//! ```text
//! E k₁ = f(t, y)                                   + h d₁ f_t
//! E kᵢ = f(t + cᵢh, y + Σⱼ aᵢⱼ kⱼ) + Σⱼ (cᵢⱼ/h) kⱼ + h dᵢ f_t   (i = 2..4)
//! E k₅ = f(t + h, y₅) + Σⱼ (c₅ⱼ/h) kⱼ,   y₅ = y + Σⱼ a₅ⱼ kⱼ
//! E k₆ = f(t + h, y₅ + k₅) + Σⱼ (c₆ⱼ/h) kⱼ
//! y₁ = y₅ + k₅ + k₆
//! ```
//!
//! y₅ + k₅ is the embedded third-order solution, so k₆ is the local error
//! estimate. Both solutions are stiffly accurate, which makes the method
//! suited to chemical kinetics, where fast modes relax to a slow manifold.

use crate::linalg::{DenseMatrix, Lu};
use crate::{AdaptiveStats, IntegrationError, IntegratorInfo, OdeSystem, Tolerance};

const GAMMA: f64 = 0.25;
const C2: f64 = 0.386;
const C3: f64 = 0.21;
const C4: f64 = 0.63;
const D1: f64 = 0.25;
const D2: f64 = -0.1043;
const D3: f64 = 0.1035;
const D4: f64 = -0.362_000_000_000_002_3e-1;
const A21: f64 = 0.1544e1;
const A31: f64 = 0.946_678_528_081_582_6;
const A32: f64 = 0.255_701_169_898_328_4;
const A41: f64 = 0.331_482_518_706_852_1e1;
const A42: f64 = 0.289_612_401_597_220_1e1;
const A43: f64 = 0.998_641_913_997_781_7;
const A51: f64 = 0.122_122_450_922_664_1e1;
const A52: f64 = 0.601_913_448_128_862_9e1;
const A53: f64 = 0.125_370_833_293_208_7e2;
const A54: f64 = -0.687_886_036_105_895;
const C21: f64 = -0.56688e1;
const C31: f64 = -0.243_009_335_683_387_5e1;
const C32: f64 = -0.206_359_915_709_191_5;
const C41: f64 = -0.107_352_905_815_137_5;
const C42: f64 = -0.959_456_225_102_335_5e1;
const C43: f64 = -0.204_702_861_480_961_6e2;
const C51: f64 = 0.749_644_331_396_764_7e1;
const C52: f64 = -0.102_468_043_146_435_2e2;
const C53: f64 = -0.339_999_035_281_990_5e2;
const C54: f64 = 0.117_089_089_320_616e2;
const C61: f64 = 0.808_324_679_592_152_2e1;
const C62: f64 = -0.798_113_298_806_489_3e1;
const C63: f64 = -0.315_215_943_287_437_1e2;
const C64: f64 = 0.163_193_054_312_313_6e2;
const C65: f64 = -0.605_881_823_883_405_4e1;

/// An ODE system for an implicit (stiff) integrator: it also provides the
/// Jacobian ∂f/∂y.
pub trait StiffOdeSystem: OdeSystem {
    /// Writes J = ∂f/∂y at (t, y) into `jac` (already sized dim × dim),
    /// given f0 = f(t, y).
    ///
    /// The default uses one-sided differences with increment
    /// δᵢ = √(u · max(10⁻⁵, |yᵢ|)), u the unit roundoff, exactly as in
    /// Hairer's `rodas.f`. Override it with the analytic Jacobian when one
    /// is available.
    fn jacobian(&self, t: f64, y: &[f64], f0: &[f64], jac: &mut DenseMatrix) {
        let n = y.len();
        let mut yp = y.to_vec();
        let mut fp = vec![0.0; n];
        for j in 0..n {
            let delta = (f64::EPSILON * y[j].abs().max(1e-5)).sqrt();
            yp[j] = y[j] + delta;
            self.rhs(t, &yp, &mut fp);
            for i in 0..n {
                jac.set(i, j, (fp[i] - f0[i]) / delta);
            }
            yp[j] = y[j];
        }
    }

    /// Writes ∂f/∂t at (t, y) into `dfdt`, given f0 = f(t, y). Not called
    /// when [`StiffOdeSystem::is_autonomous`] is true.
    ///
    /// The default is the one-sided difference of `rodas.f`, increment
    /// √(u · max(10⁻⁵, |t|)).
    fn time_derivative(&self, t: f64, y: &[f64], f0: &[f64], dfdt: &mut [f64]) {
        let delta = (f64::EPSILON * t.abs().max(1e-5)).sqrt();
        self.rhs(t + delta, y, dfdt);
        for (d, f) in dfdt.iter_mut().zip(f0) {
            *d = (*d - f) / delta;
        }
    }

    /// True when f does not depend on t, so ∂f/∂t = 0 need not be computed.
    fn is_autonomous(&self) -> bool {
        false
    }
}

/// Step-size controller of [`Rodas4`] (defaults from `rodas.f`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RodasControl {
    /// Safety factor in h_new = h · safety · err^(−1/4).
    pub safety: f64,
    /// Largest growth factor per step.
    pub fac_max: f64,
    /// Smallest shrink factor per step.
    pub fac_min: f64,
    /// Largest allowed step (absolute value); infinite by default.
    pub h_max: f64,
    /// Give up after this many attempted steps.
    pub max_steps: usize,
}

impl Default for RodasControl {
    fn default() -> Self {
        Self {
            safety: 0.9,
            fac_max: 6.0,
            fac_min: 0.2,
            h_max: f64::INFINITY,
            max_steps: 1_000_000,
        }
    }
}

/// Work done by a Rosenbrock integration.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct RosenbrockStats {
    /// Step counters (accepted, rejected, right-hand-side evaluations).
    pub steps: AdaptiveStats,
    /// Jacobian evaluations.
    pub jacobians: usize,
    /// LU factorisations of the iteration matrix.
    pub factorizations: usize,
}

/// RODAS 4(3) Rosenbrock integrator (see the module documentation).
#[derive(Debug, Default, Clone)]
pub struct Rodas4 {
    /// Step-size controller.
    pub control: RodasControl,
    k: [Vec<f64>; 6],
    f0: Vec<f64>,
    ft: Vec<f64>,
    tmp: Vec<f64>,
    rhs: Vec<f64>,
    y1: Vec<f64>,
    jac: DenseMatrix,
}

impl Rodas4 {
    /// Declared properties.
    pub const INFO: IntegratorInfo = IntegratorInfo {
        name: "RODAS 4(3)",
        order: 4,
        symplectic: false,
        time_reversible: false,
        adaptive: true,
        reference: "Hairer & Wanner, Solving ODEs II, 2nd ed. (1996), sec. VI.4; rodas.f",
    };

    /// Creates the integrator with default step control.
    pub fn new() -> Self {
        Self::default()
    }

    fn resize(&mut self, n: usize) {
        for k in &mut self.k {
            k.resize(n, 0.0);
        }
        for v in [
            &mut self.f0,
            &mut self.ft,
            &mut self.tmp,
            &mut self.rhs,
            &mut self.y1,
        ] {
            v.resize(n, 0.0);
        }
        if self.jac.n() != n {
            self.jac.reset(n);
        }
    }

    /// Evaluates f0 = f(t, y), J and (if needed) ∂f/∂t at the step start.
    fn linearise<S: StiffOdeSystem + ?Sized>(
        &mut self,
        sys: &S,
        t: f64,
        y: &[f64],
        stats: &mut RosenbrockStats,
    ) {
        sys.rhs(t, y, &mut self.f0);
        stats.steps.rhs_evals += 1;
        sys.jacobian(t, y, &self.f0, &mut self.jac);
        stats.jacobians += 1;
        if sys.is_autonomous() {
            self.ft.iter_mut().for_each(|v| *v = 0.0);
        } else {
            sys.time_derivative(t, y, &self.f0, &mut self.ft);
            stats.steps.rhs_evals += 1;
        }
    }

    /// Computes the six stages for step h from the current linearisation;
    /// writes the 4th-order solution into `self.y1` and returns k₆ (the
    /// local error estimate) in `self.k[5]`. Fails if E is singular.
    fn attempt<S: StiffOdeSystem + ?Sized>(
        &mut self,
        sys: &S,
        t: f64,
        y: &[f64],
        h: f64,
        stats: &mut RosenbrockStats,
    ) -> Result<(), ()> {
        let n = y.len();
        let mut e = self.jac.clone();
        let fac = 1.0 / (h * GAMMA);
        for v in e.as_mut_slice() {
            *v = -*v;
        }
        for i in 0..n {
            e.set(i, i, e.get(i, i) + fac);
        }
        let lu = Lu::factor(e).map_err(|_| ())?;
        stats.factorizations += 1;

        let a: [&[f64]; 4] = [&[A21], &[A31, A32], &[A41, A42, A43], &[A51, A52, A53, A54]];
        let c: [&[f64]; 5] = [
            &[C21],
            &[C31, C32],
            &[C41, C42, C43],
            &[C51, C52, C53, C54],
            &[C61, C62, C63, C64, C65],
        ];
        let tc = [C2, C3, C4, 1.0, 1.0];
        let d = [D2, D3, D4, 0.0, 0.0];

        // Stage 1.
        for i in 0..n {
            self.rhs[i] = self.f0[i] + h * D1 * self.ft[i];
        }
        lu.solve_in_place(&mut self.rhs);
        self.k[0].copy_from_slice(&self.rhs);

        // Stages 2..6.
        for s in 1..6 {
            if s < 5 {
                for i in 0..n {
                    let mut acc = y[i];
                    for (j, aij) in a[s - 1].iter().enumerate() {
                        acc += aij * self.k[j][i];
                    }
                    self.tmp[i] = acc;
                }
            } else {
                // Embedded solution y₅ + k₅.
                for i in 0..n {
                    self.tmp[i] += self.k[4][i];
                }
            }
            sys.rhs(t + tc[s - 1] * h, &self.tmp, &mut self.rhs);
            stats.steps.rhs_evals += 1;
            for i in 0..n {
                let mut acc = self.rhs[i] + h * d[s - 1] * self.ft[i];
                for (j, cij) in c[s - 1].iter().enumerate() {
                    acc += cij / h * self.k[j][i];
                }
                self.rhs[i] = acc;
            }
            lu.solve_in_place(&mut self.rhs);
            self.k[s].copy_from_slice(&self.rhs);
        }
        for i in 0..n {
            self.y1[i] = self.tmp[i] + self.k[5][i];
        }
        Ok(())
    }

    /// One step of fixed size `h` with no error control (used to verify the
    /// order of the method). Advances y from t to t + h.
    pub fn step_fixed<S: StiffOdeSystem + ?Sized>(
        &mut self,
        sys: &S,
        t: f64,
        y: &mut [f64],
        h: f64,
    ) {
        let n = sys.dim();
        assert_eq!(y.len(), n, "state length must equal dim");
        self.resize(n);
        let mut stats = RosenbrockStats::default();
        self.linearise(sys, t, y, &mut stats);
        self.attempt(sys, t, y, h, &mut stats)
            .expect("iteration matrix is singular");
        y.copy_from_slice(&self.y1);
    }

    /// Integrates y from `t0` to `t_end` with error control, landing exactly
    /// on `t_end`.
    pub fn integrate<S: StiffOdeSystem + ?Sized>(
        &mut self,
        sys: &S,
        t0: f64,
        y: &mut [f64],
        t_end: f64,
        tol: Tolerance,
        h0: Option<f64>,
    ) -> Result<RosenbrockStats, IntegrationError> {
        self.integrate_observed(sys, t0, y, t_end, tol, h0, |_, _| {})
    }

    /// As [`Rodas4::integrate`], calling `observer(t, y)` after every
    /// accepted step (and once at `t0`).
    #[allow(clippy::too_many_arguments)]
    pub fn integrate_observed<S, F>(
        &mut self,
        sys: &S,
        t0: f64,
        y: &mut [f64],
        t_end: f64,
        tol: Tolerance,
        h0: Option<f64>,
        mut observer: F,
    ) -> Result<RosenbrockStats, IntegrationError>
    where
        S: StiffOdeSystem + ?Sized,
        F: FnMut(f64, &[f64]),
    {
        let n = sys.dim();
        assert_eq!(y.len(), n, "state length must equal dim");
        assert!(
            tol.atol > 0.0 && tol.rtol > 0.0,
            "tolerances must be positive"
        );
        self.resize(n);
        let mut stats = RosenbrockStats::default();
        let dir = if t_end >= t0 { 1.0 } else { -1.0 };
        let mut t = t0;
        observer(t, y);
        if t == t_end {
            return Ok(stats);
        }
        let ctl = self.control;
        let mut h = match h0 {
            Some(h) => h.abs(),
            None => self.initial_step(sys, t, y, tol, t_end, &mut stats),
        }
        .min(ctl.h_max)
        .min((t_end - t0).abs())
            * dir;
        let mut last_rejected = false;
        let mut need_linearise = true;

        loop {
            if stats.steps.accepted + stats.steps.rejected >= ctl.max_steps {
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
            if need_linearise {
                self.linearise(sys, t, y, &mut stats);
                need_linearise = false;
            }
            if self.attempt(sys, t, y, h, &mut stats).is_err() {
                // Singular iteration matrix: halve the step (as rodas.f does).
                stats.steps.rejected += 1;
                h *= 0.5;
                last_rejected = true;
                continue;
            }
            let mut sum = 0.0;
            for i in 0..n {
                let sk = tol.atol + tol.rtol * y[i].abs().max(self.y1[i].abs());
                sum += (self.k[5][i] / sk).powi(2);
            }
            let err = (sum / n as f64).sqrt();
            if !err.is_finite() {
                // Treat overflow in a trial step as a failed step.
                stats.steps.rejected += 1;
                h *= ctl.fac_min;
                last_rejected = true;
                continue;
            }
            let fac_max = if last_rejected { 1.0 } else { ctl.fac_max };
            let factor = if err == 0.0 {
                fac_max
            } else {
                (ctl.safety * err.powf(-0.25)).clamp(ctl.fac_min, fac_max)
            };
            if err <= 1.0 {
                stats.steps.accepted += 1;
                t = if last { t_end } else { t + h };
                y.copy_from_slice(&self.y1);
                if y.iter().any(|v| !v.is_finite()) {
                    return Err(IntegrationError::NonFinite { t });
                }
                observer(t, y);
                if last {
                    return Ok(stats);
                }
                need_linearise = true;
                last_rejected = false;
            } else {
                stats.steps.rejected += 1;
                last_rejected = true;
            }
            h = (h * factor).abs().min(ctl.h_max) * dir;
        }
    }

    /// Initial step: h = 0.01 ‖y‖/‖f‖ in the weighted RMS norm (first
    /// stage of Hairer, Nørsett & Wanner I, §II.4), bounded by 10⁻⁶ when
    /// either norm is tiny, and never larger than the interval.
    fn initial_step<S: StiffOdeSystem + ?Sized>(
        &mut self,
        sys: &S,
        t: f64,
        y: &[f64],
        tol: Tolerance,
        t_end: f64,
        stats: &mut RosenbrockStats,
    ) -> f64 {
        sys.rhs(t, y, &mut self.tmp);
        stats.steps.rhs_evals += 1;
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
        let d1 = norm(&self.tmp);
        let h = if d0 < 1e-5 || d1 < 1e-5 {
            1e-6
        } else {
            0.01 * d0 / d1
        };
        h.min((t_end - t).abs())
    }
}
