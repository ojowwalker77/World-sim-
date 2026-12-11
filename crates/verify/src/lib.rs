//! Verification tools shared by every model's test suite.
//!
//! Practice follows Oberkampf & Roy, *Verification and Validation in
//! Scientific Computing*, Cambridge University Press (2010), ch. 5–6:
//! a method of order p must show error ∝ hᵖ when the step is refined,
//! and invariants must behave as theory predicts over long runs.

/// Observed order of convergence between successive refinements.
///
/// `steps` and `errors` are paired: errors[i] is the error with step
/// steps[i]. Returns log(e_i / e_{i+1}) / log(h_i / h_{i+1}) for each pair.
pub fn observed_orders(steps: &[f64], errors: &[f64]) -> Vec<f64> {
    assert_eq!(steps.len(), errors.len());
    steps
        .windows(2)
        .zip(errors.windows(2))
        .map(|(h, e)| (e[0] / e[1]).ln() / (h[0] / h[1]).ln())
        .collect()
}

/// Asserts that every observed order is within `slack` of `expected`.
pub fn assert_order(name: &str, steps: &[f64], errors: &[f64], expected: f64, slack: f64) {
    let orders = observed_orders(steps, errors);
    for (i, p) in orders.iter().enumerate() {
        assert!(
            (p - expected).abs() <= slack,
            "{name}: observed order {p:.3} at refinement {i} (expected {expected} ± {slack}); \
             steps {steps:?}, errors {errors:?}"
        );
    }
}

/// Summary of how a conserved quantity behaved over a run.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DriftReport {
    /// Largest |I(t) − I(0)| / |I(0)| seen.
    pub max_rel_error: f64,
    /// Least-squares slope of the relative error against sample index,
    /// times the number of samples: the secular change over the whole run.
    pub secular_change: f64,
    /// Mean relative error over the first tenth of the run.
    pub early_mean_abs: f64,
    /// Mean relative error over the last tenth of the run.
    pub late_mean_abs: f64,
}

impl DriftReport {
    /// Ratio of late to early mean error. Near 1 for bounded oscillation,
    /// large for secular drift.
    pub fn growth(&self) -> f64 {
        self.late_mean_abs / self.early_mean_abs.max(f64::MIN_POSITIVE)
    }
}

/// Analyses samples of a quantity that should be conserved.
pub fn drift(initial: f64, samples: &[f64]) -> DriftReport {
    assert!(samples.len() >= 20, "need at least 20 samples");
    let rel: Vec<f64> = samples
        .iter()
        .map(|v| (v - initial) / initial.abs())
        .collect();
    let n = rel.len() as f64;
    let max_rel_error = rel.iter().fold(0.0f64, |m, r| m.max(r.abs()));
    let mean_x = (n - 1.0) / 2.0;
    let mean_y = rel.iter().sum::<f64>() / n;
    let (mut sxy, mut sxx) = (0.0, 0.0);
    for (i, r) in rel.iter().enumerate() {
        let dx = i as f64 - mean_x;
        sxy += dx * (r - mean_y);
        sxx += dx * dx;
    }
    let tenth = rel.len() / 10;
    let mean_abs = |s: &[f64]| s.iter().map(|r| r.abs()).sum::<f64>() / s.len() as f64;
    DriftReport {
        max_rel_error,
        secular_change: sxy / sxx * n,
        early_mean_abs: mean_abs(&rel[..tenth]),
        late_mean_abs: mean_abs(&rel[rel.len() - tenth..]),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn recovers_known_order() {
        let steps = [0.1, 0.05, 0.025];
        let errors: Vec<f64> = steps.iter().map(|h: &f64| 3.0 * h.powi(4)).collect();
        for p in observed_orders(&steps, &errors) {
            assert!((p - 4.0).abs() < 1e-12);
        }
    }

    #[test]
    fn distinguishes_oscillation_from_drift() {
        let osc: Vec<f64> = (0..1000)
            .map(|i| 1.0 + 1e-6 * (i as f64 * 0.1).sin())
            .collect();
        let lin: Vec<f64> = (0..1000).map(|i| 1.0 + 1e-9 * i as f64).collect();
        let o = drift(1.0, &osc);
        // A bounded oscillation over a non-integer number of cycles shows an
        // apparent trend of order amplitude / cycles, well below its amplitude.
        assert!(o.secular_change.abs() < 0.2 * o.max_rel_error, "{o:?}");
        assert!((drift(1.0, &lin).secular_change - 1e-6).abs() < 1e-9);
        assert!(drift(1.0, &lin).growth() > 10.0);
    }
}
