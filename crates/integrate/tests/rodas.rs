//! Verification of the RODAS 4(3) Rosenbrock integrator.

use worldsim_integrate::linalg::DenseMatrix;
use worldsim_integrate::{OdeSystem, Rodas4, StiffOdeSystem, Tolerance};
use worldsim_verify::assert_order;

/// y' = cos(t) y, y(0) = 1, exact y = exp(sin t). Non-autonomous, so the
/// ∂f/∂t terms of the method are exercised.
struct ExpSin;
impl OdeSystem for ExpSin {
    fn dim(&self) -> usize {
        1
    }
    fn rhs(&self, t: f64, y: &[f64], dydt: &mut [f64]) {
        dydt[0] = t.cos() * y[0];
    }
}
impl StiffOdeSystem for ExpSin {
    fn jacobian(&self, t: f64, _y: &[f64], _f0: &[f64], jac: &mut DenseMatrix) {
        jac.set(0, 0, t.cos());
    }
    fn time_derivative(&self, t: f64, y: &[f64], _f0: &[f64], dfdt: &mut [f64]) {
        dfdt[0] = -t.sin() * y[0];
    }
}

/// Robertson's chemical kinetics problem (H. H. Robertson, 1966), the
/// classic stiff benchmark of Hairer & Wanner II, §IV.1.
struct Robertson;
impl OdeSystem for Robertson {
    fn dim(&self) -> usize {
        3
    }
    fn rhs(&self, _t: f64, y: &[f64], d: &mut [f64]) {
        d[0] = -0.04 * y[0] + 1e4 * y[1] * y[2];
        d[1] = 0.04 * y[0] - 1e4 * y[1] * y[2] - 3e7 * y[1] * y[1];
        d[2] = 3e7 * y[1] * y[1];
    }
}
impl StiffOdeSystem for Robertson {
    fn jacobian(&self, _t: f64, y: &[f64], _f0: &[f64], j: &mut DenseMatrix) {
        let rows = [
            [-0.04, 1e4 * y[2], 1e4 * y[1]],
            [0.04, -1e4 * y[2] - 6e7 * y[1], -1e4 * y[1]],
            [0.0, 6e7 * y[1], 0.0],
        ];
        for (i, r) in rows.iter().enumerate() {
            for (k, v) in r.iter().enumerate() {
                j.set(i, k, *v);
            }
        }
    }
    fn is_autonomous(&self) -> bool {
        true
    }
}

/// Same problem, Jacobian left to the default finite differences.
struct RobertsonFd;
impl OdeSystem for RobertsonFd {
    fn dim(&self) -> usize {
        3
    }
    fn rhs(&self, t: f64, y: &[f64], d: &mut [f64]) {
        Robertson.rhs(t, y, d)
    }
}
impl StiffOdeSystem for RobertsonFd {
    fn is_autonomous(&self) -> bool {
        true
    }
}

/// Prothero–Robinson: y' = λ(y − sin t) + cos t, exact y = sin t, λ ≪ 0.
struct ProtheroRobinson(f64);
impl OdeSystem for ProtheroRobinson {
    fn dim(&self) -> usize {
        1
    }
    fn rhs(&self, t: f64, y: &[f64], d: &mut [f64]) {
        d[0] = self.0 * (y[0] - t.sin()) + t.cos();
    }
}
impl StiffOdeSystem for ProtheroRobinson {}

#[test]
fn rodas_is_fourth_order() {
    let t_end: f64 = 2.0;
    let exact = t_end.sin().exp();
    let mut steps = Vec::new();
    let mut errors = Vec::new();
    for n in [40, 80, 160, 320] {
        let h = t_end / n as f64;
        let mut y = [1.0];
        let mut m = Rodas4::new();
        for i in 0..n {
            m.step_fixed(&ExpSin, i as f64 * h, &mut y, h);
        }
        steps.push(h);
        errors.push((y[0] - exact).abs());
    }
    assert_order("RODAS", &steps, &errors, Rodas4::INFO.order as f64, 0.3);
}

/// Reference: SciPy 1.18.1 `solve_ivp(method="Radau", rtol=1e-13,
/// atol=1e-22)`, agreeing to 13 digits with the value
/// y₁(40) = 0.7158270687193 quoted by Hairer & Wanner II, §IV.10.
const ROBERTSON_T40: [f64; 3] = [
    0.715_827_068_719_406_9,
    9.185_534_764_557_768e-6,
    0.284_163_745_745_831,
];
const ROBERTSON_T4E5: [f64; 3] = [
    0.004_938_274_520_980_009,
    1.984_994_087_954_439_4e-8,
    0.995_061_705_629_086_1,
];

#[test]
fn robertson_matches_reference_and_conserves_mass() {
    for (t_end, reference) in [(40.0, ROBERTSON_T40), (4e5, ROBERTSON_T4E5)] {
        let mut y = [1.0, 0.0, 0.0];
        let tol = Tolerance {
            atol: 1e-14,
            rtol: 1e-10,
        };
        let stats = Rodas4::new()
            .integrate(&Robertson, 0.0, &mut y, t_end, tol, None)
            .unwrap();
        for i in 0..3 {
            let rel = (y[i] - reference[i]).abs() / reference[i];
            assert!(
                rel < 1e-7,
                "t={t_end} y[{i}]={} ref {} rel {rel:e}",
                y[i],
                reference[i]
            );
        }
        // The Jacobian's columns sum to zero, so every stage preserves
        // y₁ + y₂ + y₃ exactly; only rounding remains.
        assert!((y.iter().sum::<f64>() - 1.0).abs() < 1e-13, "{y:?}");
        // Explicit methods need |hλ| ≲ 3 with λ ≈ −10⁴ here, i.e. more than
        // 10⁹ steps to reach t = 4·10⁵; a stiff solver needs a few thousand.
        assert!(stats.steps.accepted < 10_000, "{stats:?}");
    }
}

#[test]
fn finite_difference_jacobian_gives_the_same_answer() {
    let tol = Tolerance {
        atol: 1e-14,
        rtol: 1e-10,
    };
    let mut y = [1.0, 0.0, 0.0];
    Rodas4::new()
        .integrate(&RobertsonFd, 0.0, &mut y, 40.0, tol, None)
        .unwrap();
    for i in 0..3 {
        let rel = (y[i] - ROBERTSON_T40[i]).abs() / ROBERTSON_T40[i];
        assert!(rel < 1e-7, "y[{i}] rel {rel:e}");
    }
}

#[test]
fn stiff_prothero_robinson_is_stable_with_large_steps() {
    let tol = Tolerance {
        atol: 1e-10,
        rtol: 1e-8,
    };
    let mut y = [0.0];
    let stats = Rodas4::new()
        .integrate(&ProtheroRobinson(-1e8), 0.0, &mut y, 10.0, tol, None)
        .unwrap();
    assert!(
        (y[0] - 10f64.sin()).abs() < 1e-7,
        "{} vs {}",
        y[0],
        10f64.sin()
    );
    // An explicit method would need |hλ| < ~3, i.e. > 10⁸ steps.
    assert!(stats.steps.accepted < 2000, "{stats:?}");
}
