//! Convergence order of the splitting schemes on linear systems with
//! non-commuting operators, where every sub-flow and the coupled flow are
//! known exactly (matrix exponentials). The observed order must match the
//! declared one.

use worldsim_coupling::splitting::{Splitting, SubFlow};
use worldsim_verify::assert_order;

type M2 = [[f64; 2]; 2];

fn mul(a: &M2, b: &M2) -> M2 {
    let mut c = [[0.0; 2]; 2];
    for i in 0..2 {
        for j in 0..2 {
            for k in 0..2 {
                c[i][j] += a[i][k] * b[k][j];
            }
        }
    }
    c
}

fn apply(a: &M2, y: &[f64; 2]) -> [f64; 2] {
    [
        a[0][0] * y[0] + a[0][1] * y[1],
        a[1][0] * y[0] + a[1][1] * y[1],
    ]
}

/// exp(A) by scaling and squaring with a 30-term Taylor series (Moler &
/// Van Loan, SIAM Rev. 45 (2003) 3, method 3); far more accurate than the
/// splitting errors measured here.
fn expm(a: &M2) -> M2 {
    let norm = a.iter().flatten().map(|x| x.abs()).sum::<f64>();
    let s = (norm.log2().ceil().max(0.0) as i32) + 4;
    let scale = 0.5f64.powi(s);
    let b = [
        [a[0][0] * scale, a[0][1] * scale],
        [a[1][0] * scale, a[1][1] * scale],
    ];
    let mut sum = [[1.0, 0.0], [0.0, 1.0]];
    let mut term = sum;
    for k in 1..30 {
        term = mul(&term, &b);
        for row in term.iter_mut() {
            for x in row.iter_mut() {
                *x /= k as f64;
            }
        }
        for i in 0..2 {
            for j in 0..2 {
                sum[i][j] += term[i][j];
            }
        }
    }
    for _ in 0..s {
        sum = mul(&sum, &sum);
    }
    sum
}

fn scaled(a: &M2, h: f64) -> M2 {
    [[a[0][0] * h, a[0][1] * h], [a[1][0] * h, a[1][1] * h]]
}

/// The exact flow of y' = A y as a sub-flow.
struct Exact(M2);

impl SubFlow<[f64; 2]> for Exact {
    fn advance(&mut self, y: &mut [f64; 2], _t: f64, dt: f64) {
        *y = apply(&expm(&scaled(&self.0, dt)), y);
    }
}

fn error(scheme: Splitting, ops: &[M2], steps: usize, t_end: f64) -> f64 {
    let y0 = [1.0, 0.3];
    let mut sum = [[0.0; 2]; 2];
    for a in ops {
        for i in 0..2 {
            for j in 0..2 {
                sum[i][j] += a[i][j];
            }
        }
    }
    let exact = apply(&expm(&scaled(&sum, t_end)), &y0);
    let mut flows: Vec<Exact> = ops.iter().map(|a| Exact(*a)).collect();
    let mut refs: Vec<&mut dyn SubFlow<[f64; 2]>> = flows
        .iter_mut()
        .map(|f| f as &mut dyn SubFlow<[f64; 2]>)
        .collect();
    let h = t_end / steps as f64;
    let mut y = y0;
    for k in 0..steps {
        scheme.step(&mut refs, &mut y, k as f64 * h, h);
    }
    ((y[0] - exact[0]).powi(2) + (y[1] - exact[1]).powi(2)).sqrt()
}

/// Rotation (reversible) and anisotropic decay (dissipative) do not
/// commute: the setting of reaction–transport splitting.
const ROTATION: M2 = [[0.0, 1.0], [-1.0, 0.0]];
const DECAY: M2 = [[-0.3, 0.0], [0.0, -1.1]];
/// A shear, reversible.
const SHEAR: M2 = [[0.0, 0.0], [0.7, 0.0]];
/// A third operator for n-way Strang.
const SKEW: M2 = [[0.2, 0.5], [0.0, -0.4]];

fn study(scheme: Splitting, ops: &[M2], ns: &[usize], slack: f64) {
    let t_end = 2.0;
    let steps: Vec<f64> = ns.iter().map(|&n| t_end / n as f64).collect();
    let errors: Vec<f64> = ns.iter().map(|&n| error(scheme, ops, n, t_end)).collect();
    assert_order(
        scheme.info().name,
        &steps,
        &errors,
        scheme.info().order as f64,
        slack,
    );
}

#[test]
fn expm_matches_rotation() {
    let r = expm(&scaled(&ROTATION, 0.9));
    assert!((r[0][0] - 0.9f64.cos()).abs() < 1e-15);
    assert!((r[0][1] - 0.9f64.sin()).abs() < 1e-15);
}

#[test]
fn lie_is_first_order() {
    study(Splitting::Lie, &[ROTATION, DECAY], &[16, 32, 64, 128], 0.05);
}

#[test]
fn strang_is_second_order() {
    study(
        Splitting::Strang,
        &[ROTATION, DECAY],
        &[8, 16, 32, 64],
        0.05,
    );
}

#[test]
fn strang_with_three_operators_is_second_order() {
    study(
        Splitting::Strang,
        &[ROTATION, DECAY, SKEW],
        &[8, 16, 32, 64],
        0.05,
    );
}

#[test]
fn triple_jump_is_fourth_order_for_reversible_flows() {
    assert!(Splitting::TripleJump.info().backward_substeps);
    study(
        Splitting::TripleJump,
        &[ROTATION, SHEAR],
        &[4, 8, 16, 32],
        0.1,
    );
}

#[test]
fn commuting_operators_split_exactly() {
    // Two diagonal (commuting) decays: every scheme is exact.
    let a: M2 = [[-0.3, 0.0], [0.0, -1.1]];
    let b: M2 = [[-0.7, 0.0], [0.0, 0.2]];
    for s in [Splitting::Lie, Splitting::Strang, Splitting::TripleJump] {
        assert!(error(s, &[a, b], 3, 2.0) < 1e-14, "{:?}", s);
    }
}
