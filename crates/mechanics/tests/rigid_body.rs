//! M2b gate: the free rigid body against exact solutions.

use worldsim_integrate::{DormandPrince54, OdeSystem, Tolerance};
use worldsim_mechanics::rigid::{mat_vec, orthogonality_error, IDENTITY};
use worldsim_mechanics::{RigidBody, RigidState};
use worldsim_units::prelude::*;
use worldsim_units::si::moment_of_inertia::kilogram_square_meter;
use worldsim_verify::{assert_order, drift};

fn body(i1: f64, i2: f64, i3: f64) -> RigidBody {
    let k = MomentOfInertia::new::<kilogram_square_meter>;
    RigidBody::new(k(i1), k(i2), k(i3))
}

fn norm(v: [f64; 3]) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

fn dist(a: [f64; 3], b: [f64; 3]) -> f64 {
    norm([a[0] - b[0], a[1] - b[1], a[2] - b[2]])
}

/// Solid uniform box 1 m × 2 m × 3 m of mass 6 kg: Iₖ = m(a² + b²)/12.
fn box_body() -> RigidBody {
    body(
        6.0 * (4.0 + 9.0) / 12.0,
        6.0 * (1.0 + 9.0) / 12.0,
        6.0 * (1.0 + 4.0) / 12.0,
    )
}

#[test]
fn rejects_unphysical_inertia() {
    let r = std::panic::catch_unwind(|| body(1.0, 1.0, 3.0));
    assert!(r.is_err(), "I3 > I1 + I2 is impossible for a real body");
}

#[test]
fn symmetric_top_matches_exact_precession_with_order_two() {
    let top = body(2.0, 2.0, 1.0);
    let l0 = [0.3, 0.0, 1.0];
    let t_end = 20.0;
    let err = |h: f64| {
        let n = (t_end / h).round() as usize;
        let mut s = RigidState {
            orientation: IDENTITY,
            l_body: l0,
        };
        let mut worst = 0.0f64;
        for i in 1..=n {
            top.step(&mut s, h);
            worst = worst.max(dist(s.l_body, top.symmetric_top_exact(l0, i as f64 * h)));
        }
        worst
    };
    let hs = [0.1, 0.05, 0.025, 0.0125];
    let es: Vec<f64> = hs.iter().map(|&h| err(h)).collect();
    assert_order("symmetric top", &hs, &es, 2.0, 0.15);
}

/// Asymmetric body, L² > 2EI₂ (rotation near the axis of largest moment),
/// starting where ω₂ = 0 as the exact solution assumes.
fn asymmetric_case() -> (RigidBody, [f64; 3], f64, f64) {
    let b = box_body(); // I = (6.5, 5, 2.5): reorder so I₁ < I₂ < I₃.
    let b = body(b.inertia[2], b.inertia[1], b.inertia[0]); // (2.5, 5, 6.5)
    let w0 = [0.4, 0.0, 1.0];
    let l0 = [b.inertia[0] * w0[0], 0.0, b.inertia[2] * w0[2]];
    let e = b.energy(l0);
    let l2 = l0.iter().map(|x| x * x).sum::<f64>();
    (b, l0, e, l2)
}

#[test]
fn asymmetric_body_matches_jacobi_elliptic_solution() {
    let (b, l0, e, l2) = asymmetric_case();
    assert!(l2 > 2.0 * e * b.inertia[1]);
    // The exact solution satisfies Euler's equations (finite-difference check).
    for i in 0..100 {
        let t = 0.37 * i as f64;
        let h = 1e-5;
        let w = b.asymmetric_exact_omega(e, l2, t);
        let wp = b.asymmetric_exact_omega(e, l2, t + h);
        let wm = b.asymmetric_exact_omega(e, l2, t - h);
        let l = [
            b.inertia[0] * w[0],
            b.inertia[1] * w[1],
            b.inertia[2] * w[2],
        ];
        let rhs = b.euler_rhs(l);
        for k in 0..3 {
            let dl = b.inertia[k] * (wp[k] - wm[k]) / (2.0 * h);
            assert!(
                (dl - rhs[k]).abs() < 1e-7,
                "t={t} k={k}: {dl} vs {}",
                rhs[k]
            );
        }
    }
    // Initial condition matches.
    let w_exact = b.asymmetric_exact_omega(e, l2, 0.0);
    let w0 = b.omega(l0);
    assert!(dist(w_exact, w0) < 1e-14, "{w_exact:?} vs {w0:?}");

    // Splitting integrator converges to it with order 2.
    let t_end = 30.0;
    let err = |h: f64| {
        let n = (t_end / h).round() as usize;
        let mut s = RigidState {
            orientation: IDENTITY,
            l_body: l0,
        };
        let mut worst = 0.0f64;
        for i in 1..=n {
            b.step(&mut s, h);
            let w = b.asymmetric_exact_omega(e, l2, i as f64 * h);
            worst = worst.max(dist(b.omega(s.l_body), w));
        }
        worst
    };
    let hs = [0.02, 0.01, 0.005, 0.0025];
    let es: Vec<f64> = hs.iter().map(|&h| err(h)).collect();
    assert_order("rigid splitting", &hs, &es, 2.0, 0.15);
}

#[test]
fn invariants_over_a_million_steps() {
    let (b, l0, e0, _) = asymmetric_case();
    let mut s = RigidState {
        orientation: IDENTITY,
        l_body: l0,
    };
    let ls0 = b.l_space(&s);
    let mut energies = Vec::new();
    let (mut worst_l, mut worst_orth, mut worst_ls) = (0.0f64, 0.0f64, 0.0f64);
    for i in 0..1_000_000 {
        b.step(&mut s, 0.01);
        if i % 1000 == 999 {
            energies.push(b.energy(s.l_body));
            worst_l = worst_l.max((norm(s.l_body) - norm(l0)).abs() / norm(l0));
            worst_orth = worst_orth.max(orthogonality_error(&s.orientation));
            worst_ls = worst_ls.max(dist(b.l_space(&s), ls0) / norm(ls0));
        }
    }
    let r = drift(e0, &energies);
    assert!(
        r.max_rel_error < 1e-3 && r.secular_change.abs() < 0.2 * r.max_rel_error,
        "{r:?}"
    );
    // Exactly preserved by every sub-flow, so only rounding accumulates.
    assert!(worst_l < 1e-11, "|L| drift {worst_l:e}");
    assert!(worst_orth < 1e-11, "orthogonality {worst_orth:e}");
    assert!(worst_ls < 1e-10, "space-frame L {worst_ls:e}");
}

/// Euler's equations plus orientation as a general ODE, for a reference
/// solution independent of the splitting method.
struct FullRigid(RigidBody);

impl OdeSystem for FullRigid {
    fn dim(&self) -> usize {
        12
    }
    fn rhs(&self, _t: f64, y: &[f64], d: &mut [f64]) {
        let l = [y[0], y[1], y[2]];
        let dl = self.0.euler_rhs(l);
        let w = self.0.omega(l);
        d[..3].copy_from_slice(&dl);
        // dR/dt = R ω̂, R stored row-major in y[3..12].
        for r in 0..3 {
            let row = [y[3 + 3 * r], y[4 + 3 * r], y[5 + 3 * r]];
            // (R ω̂)_{r,·} = row × ... : (row ω̂)_j = Σ_k row_k ω̂_{kj}
            d[3 + 3 * r] = row[1] * w[2] - row[2] * w[1];
            d[4 + 3 * r] = row[2] * w[0] - row[0] * w[2];
            d[5 + 3 * r] = row[0] * w[1] - row[1] * w[0];
        }
    }
}

#[test]
fn orientation_agrees_with_independent_ode_solution() {
    // Unstable intermediate-axis spin (Dzhanibekov effect): a stringent test,
    // since small errors grow exponentially near the separatrix.
    let b = body(2.5, 5.0, 6.5);
    let l0 = [0.01, 5.0, 0.02];
    // Growth rate near the intermediate axis: λ = ω₂ √((I₂−I₁)(I₃−I₂)/(I₁I₃))
    // ≈ 0.48 s⁻¹, so a 2×10⁻³ perturbation grows to order one in ≈ 13 s.
    let t_end = 30.0;
    let mut s = RigidState {
        orientation: IDENTITY,
        l_body: l0,
    };
    let h = 1e-4;
    let mut min_l2 = f64::INFINITY;
    for _ in 0..(t_end / h) as usize {
        b.step(&mut s, h);
        min_l2 = min_l2.min(s.l_body[1]);
    }
    let mut y = vec![0.0; 12];
    y[..3].copy_from_slice(&l0);
    for r in 0..3 {
        y[3 + 4 * r] = 1.0;
    }
    let tol = Tolerance {
        atol: 1e-14,
        rtol: 1e-13,
    };
    DormandPrince54::new()
        .integrate(&FullRigid(b), 0.0, &mut y, t_end, tol, None)
        .unwrap();
    let mut worst = 0.0f64;
    for r in 0..3 {
        for c in 0..3 {
            worst = worst.max((s.orientation[r][c] - y[3 + 3 * r + c]).abs());
        }
    }
    assert!(worst < 1e-5, "orientation difference {worst:e}");
    // The body actually flipped: L along the intermediate axis reversed sign
    // (from +5 to about −5) during the run.
    assert!(
        min_l2 < -4.9,
        "expected a Dzhanibekov flip, min L₂ = {min_l2}"
    );
    let _ = mat_vec(&s.orientation, [0.0, 1.0, 0.0]);
}
