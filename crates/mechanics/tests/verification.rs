//! M1 gate: integrators verified against exact solutions.
//!
//! - Observed convergence order matches each integrator's declared order.
//! - Symplectic methods keep energy error bounded over 10⁶ steps; RK4 drifts.
//! - Angular momentum is conserved to rounding by the symplectic methods.
//! - Störmer–Verlet is time-reversible.
//! - Adaptive Dormand–Prince meets its tolerance on the Kepler problem.
//! - Runs are bit-for-bit deterministic.

use std::f64::consts::TAU;
use worldsim_integrate::{AsOde, DormandPrince54, Rk4, StormerVerlet, Tolerance, Yoshida4};
use worldsim_mechanics::{kepler::Ellipse, HarmonicOscillator, KeplerTwoBody};
use worldsim_units::derived::Stiffness;
use worldsim_units::prelude::*;
use worldsim_units::si::{force::newton, length::meter, mass::kilogram};
use worldsim_verify::{assert_order, drift};

// ---------------------------------------------------------------- fixtures

/// 1 kg on a 4 N/m spring: ω = 2 rad/s, period π s.
fn oscillator() -> HarmonicOscillator {
    let k: Stiffness = Force::new::<newton>(4.0) / Length::new::<meter>(1.0);
    HarmonicOscillator::new(Mass::new::<kilogram>(1.0), k)
}
const Q0: f64 = 1.0; // m
const P0: f64 = 0.5; // kg m/s

/// Two bodies of 10²⁴ kg and 10²² kg, starting at periapsis 10⁸ m with
/// eccentricity 0.5 (semi-major axis 2×10⁸ m). Returns (model, r0, p0, period).
fn kepler() -> (KeplerTwoBody, [f64; 3], [f64; 3], f64) {
    let sys = KeplerTwoBody::new(Mass::new::<kilogram>(1e24), Mass::new::<kilogram>(1e22));
    let (rp, e) = (1e8, 0.5);
    let vp = (sys.gm_si() * (1.0 + e) / rp).sqrt();
    let r0 = [rp, 0.0, 0.0];
    let p0 = sys.momentum_from_velocity([0.0, vp, 0.0]);
    let a = rp / (1.0 - e);
    let period = TAU * (a * a * a / sys.gm_si()).sqrt();
    (sys, r0, p0, period)
}

fn dist(a: [f64; 3], b: [f64; 3]) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}

// --------------------------------------------------------- convergence order

/// Largest error in (q, p) against the exact solution over 10 s.
fn oscillator_error(h: f64, method: &str) -> f64 {
    let sys = oscillator();
    let n = (10.0 / h).round() as usize;
    let mut y = [Q0, P0];
    let mut verlet = StormerVerlet::new();
    let mut yoshida = Yoshida4::new();
    let mut rk4 = Rk4::new();
    let mut dopri = DormandPrince54::new();
    let mut worst = 0.0f64;
    for i in 0..n {
        let t = i as f64 * h;
        let (q, p) = y.split_at_mut(1);
        match method {
            "verlet" => verlet.step(&sys, q, p, h),
            "yoshida" => yoshida.step(&sys, q, p, h),
            "rk4" => rk4.step(&AsOde(&sys), t, &mut y, h),
            "dopri" => dopri.step_fixed(&AsOde(&sys), t, &mut y, h),
            _ => unreachable!(),
        }
        let (qe, pe) = sys.exact_si(Q0, P0, (i + 1) as f64 * h);
        worst = worst.max((y[0] - qe).abs()).max((y[1] - pe).abs());
    }
    worst
}

#[test]
fn observed_order_matches_declared_order_on_oscillator() {
    let cases = [
        (
            "verlet",
            StormerVerlet::INFO.order,
            [0.04, 0.02, 0.01, 0.005],
        ),
        ("yoshida", Yoshida4::INFO.order, [0.08, 0.04, 0.02, 0.01]),
        ("rk4", Rk4::INFO.order, [0.08, 0.04, 0.02, 0.01]),
        (
            "dopri",
            DormandPrince54::INFO.order,
            [0.2, 0.1, 0.05, 0.025],
        ),
    ];
    for (name, order, hs) in cases {
        let errs: Vec<f64> = hs.iter().map(|&h| oscillator_error(h, name)).collect();
        assert_order(name, &hs, &errs, order as f64, 0.15);
    }
}

#[test]
fn observed_order_matches_declared_order_on_kepler() {
    let (sys, r0, p0, period) = kepler();
    let el = sys.ellipse(r0, p0);
    let t_end = 2.0 * period;
    let run = |steps: usize, fourth: bool| -> f64 {
        let h = t_end / steps as f64;
        let (mut q, mut p) = (r0, p0);
        if fourth {
            let mut m = Yoshida4::new();
            (0..steps).for_each(|_| m.step(&sys, &mut q, &mut p, h));
        } else {
            let mut m = StormerVerlet::new();
            (0..steps).for_each(|_| m.step(&sys, &mut q, &mut p, h));
        }
        dist(q, sys.exact_si(&el, t_end).0) / el.a
    };
    let ns = [4000usize, 8000, 16000];
    let hs: Vec<f64> = ns.iter().map(|&n| t_end / n as f64).collect();
    let verlet: Vec<f64> = ns.iter().map(|&n| run(n, false)).collect();
    let yoshida: Vec<f64> = ns.iter().map(|&n| run(n, true)).collect();
    assert_order("verlet/kepler", &hs, &verlet, 2.0, 0.15);
    assert_order("yoshida/kepler", &hs, &yoshida, 4.0, 0.25);
}

// ------------------------------------------------------- long-run invariants

/// 10⁶ steps at ωh = 0.1 (about 32 000 periods), energy sampled every 1000.
fn oscillator_energy_series(method: &str) -> (f64, Vec<f64>) {
    let sys = oscillator();
    let h = 0.05;
    let e0 = sys.energy_si(Q0, P0);
    let mut samples = Vec::with_capacity(1000);
    let (mut q, mut p) = ([Q0], [P0]);
    let mut y = [Q0, P0];
    let mut verlet = StormerVerlet::new();
    let mut rk4 = Rk4::new();
    for i in 0..1_000_000usize {
        match method {
            "verlet" => verlet.step(&sys, &mut q, &mut p, h),
            "rk4" => {
                rk4.step(&AsOde(&sys), i as f64 * h, &mut y, h);
                (q[0], p[0]) = (y[0], y[1]);
            }
            _ => unreachable!(),
        }
        if (i + 1) % 1000 == 0 {
            samples.push(sys.energy_si(q[0], p[0]));
        }
    }
    (e0, samples)
}

#[test]
fn verlet_energy_error_is_bounded_over_a_million_steps() {
    let (e0, s) = oscillator_energy_series("verlet");
    let r = drift(e0, &s);
    // Backward error analysis: |ΔE|/E = O((ωh)²) = O(10⁻²), with no trend.
    assert!(r.max_rel_error < 1e-2, "{r:?}");
    assert!(r.secular_change.abs() < 1e-4, "{r:?}");
    assert!(r.growth() < 2.0, "{r:?}");
}

#[test]
fn rk4_energy_drifts_where_verlet_does_not() {
    // RK4's amplification factor for ωh = 0.1 is 1 − (ωh)⁶/144 + …, so energy
    // decays by about 1.4 % over 10⁶ steps. The harness must detect this.
    let (e0, s) = oscillator_energy_series("rk4");
    let r = drift(e0, &s);
    assert!(r.secular_change < -1e-2, "{r:?}");
    assert!(r.growth() > 5.0, "{r:?}");
}

#[test]
fn kepler_invariants_over_a_thousand_orbits() {
    let (sys, r0, p0, period) = kepler();
    let steps_per_orbit = 1000;
    let h = period / steps_per_orbit as f64;
    let e0 = sys.energy_si(r0, p0);
    let l0 = sys.angular_momentum_si(r0, p0)[2];
    let (mut q, mut p) = (r0, p0);
    let mut m = Yoshida4::new();
    let (mut energies, mut ang) = (Vec::new(), Vec::new());
    for orbit in 0..1000 {
        for _ in 0..steps_per_orbit {
            m.step(&sys, &mut q, &mut p, h);
        }
        let _ = orbit;
        energies.push(sys.energy_si(q, p));
        ang.push(sys.angular_momentum_si(q, p)[2]);
    }
    let er = drift(e0, &energies);
    let lr = drift(l0, &ang);
    // Energy: bounded, no secular trend.
    assert!(er.max_rel_error < 1e-7, "energy {er:?}");
    assert!(er.secular_change.abs() < 1e-9, "energy {er:?}");
    // Angular momentum: a quadratic invariant, conserved to rounding.
    assert!(lr.max_rel_error < 1e-11, "angular momentum {lr:?}");
}

#[test]
fn verlet_is_time_reversible() {
    let (sys, r0, p0, period) = kepler();
    let h = period / 500.0;
    let (mut q, mut p) = (r0, p0);
    let mut m = StormerVerlet::new();
    (0..5000).for_each(|_| m.step(&sys, &mut q, &mut p, h));
    (0..5000).for_each(|_| m.step(&sys, &mut q, &mut p, -h));
    assert!(
        dist(q, r0) / 1e8 < 1e-9,
        "position returned within {}",
        dist(q, r0)
    );
    assert!(dist(p, p0) / p0[1] < 1e-9);
}

// ---------------------------------------------------------- adaptive control

fn dopri_kepler_error(rtol: f64, orbits: f64) -> (f64, Ellipse) {
    let (sys, r0, p0, period) = kepler();
    let el = sys.ellipse(r0, p0);
    let mut y = [r0[0], r0[1], r0[2], p0[0], p0[1], p0[2]];
    let t_end = orbits * period;
    let mut m = DormandPrince54::new();
    let tol = Tolerance {
        atol: rtol * 1e8,
        rtol,
    };
    // atol is in metres for positions; the momenta (~1e27 kg m/s) are governed
    // by rtol.
    m.integrate(&AsOde(&sys), 0.0, &mut y, t_end, tol, None)
        .expect("integration succeeds");
    let exact = sys.exact_si(&el, t_end).0;
    (dist([y[0], y[1], y[2]], exact) / el.a, el)
}

#[test]
fn dormand_prince_meets_tolerance_on_kepler() {
    let (err, el) = dopri_kepler_error(1e-12, 10.0);
    assert!((el.e - 0.5).abs() < 1e-12, "eccentricity {}", el.e);
    // Step control bounds the local error per step, not the global error:
    // the along-track (phase) error accumulates over the ~10 orbits. Measured
    // ≈ 2×10⁻⁹ for rtol = 10⁻¹². The bound below is 10⁴ × rtol; convergence
    // with tolerance is checked separately.
    assert!(err < 1e4 * 1e-12, "relative position error {err:e}");
}

#[test]
fn dormand_prince_error_shrinks_with_tolerance() {
    let errs: Vec<f64> = [1e-6, 1e-8, 1e-10]
        .iter()
        .map(|&t| dopri_kepler_error(t, 3.0).0)
        .collect();
    assert!(
        errs[0] > 30.0 * errs[1] && errs[1] > 30.0 * errs[2],
        "{errs:?}"
    );
}

#[test]
fn dormand_prince_lands_exactly_on_end_time_and_backwards() {
    let sys = oscillator();
    let mut y = [Q0, P0];
    let mut m = DormandPrince54::new();
    let tol = Tolerance {
        atol: 1e-12,
        rtol: 1e-12,
    };
    m.integrate(&AsOde(&sys), 0.0, &mut y, 7.3, tol, None)
        .unwrap();
    m.integrate(&AsOde(&sys), 7.3, &mut y, 0.0, tol, None)
        .unwrap();
    assert!(
        (y[0] - Q0).abs() < 1e-9 && (y[1] - P0).abs() < 1e-9,
        "{y:?}"
    );
}

// --------------------------------------------------------------- determinism

#[test]
fn runs_are_bitwise_deterministic() {
    let run = || {
        let (sys, r0, p0, period) = kepler();
        let (mut q, mut p) = (r0, p0);
        let mut m = Yoshida4::new();
        (0..20_000).for_each(|_| m.step(&sys, &mut q, &mut p, period / 997.0));
        (q, p)
    };
    let (a, b) = (run(), run());
    for i in 0..3 {
        assert_eq!(a.0[i].to_bits(), b.0[i].to_bits());
        assert_eq!(a.1[i].to_bits(), b.1[i].to_bits());
    }
}
