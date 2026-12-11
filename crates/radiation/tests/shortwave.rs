//! Two-stream scattering against direct numerical solution of the
//! two-stream equations, conservation laws and the adding identity.

use worldsim_radiation::shortwave::*;

/// Solves the two-stream boundary-value problem of one homogeneous layer by
/// shooting with classical RK4 (independent of the closed forms): per unit
/// horizontal direct flux at the top, returns (R_dir, T_dir_dif).
fn shoot(tau: f64, ssa: f64, g: f64, mu0: f64) -> (f64, f64) {
    let g1 = 2.0 - ssa * (1.25 + 0.75 * g);
    let g2 = 0.75 * ssa * (1.0 - g);
    let g3 = 0.5 - 0.75 * g * mu0;
    let g4 = 1.0 - g3;
    let rhs = |t: f64, y: [f64; 2], src: f64| {
        let s = src * (-t / mu0).exp() / mu0;
        [
            g1 * y[0] - g2 * y[1] - ssa * g3 * s,
            g2 * y[0] - g1 * y[1] + ssa * g4 * s,
        ]
    };
    let integrate = |y0: [f64; 2], src: f64| {
        let n = 20_000;
        let h = tau / n as f64;
        let mut y = y0;
        for i in 0..n {
            let t = i as f64 * h;
            let k1 = rhs(t, y, src);
            let k2 = rhs(
                t + h / 2.0,
                [y[0] + h / 2.0 * k1[0], y[1] + h / 2.0 * k1[1]],
                src,
            );
            let k3 = rhs(
                t + h / 2.0,
                [y[0] + h / 2.0 * k2[0], y[1] + h / 2.0 * k2[1]],
                src,
            );
            let k4 = rhs(t + h, [y[0] + h * k3[0], y[1] + h * k3[1]], src);
            for j in 0..2 {
                y[j] += h / 6.0 * (k1[j] + 2.0 * k2[j] + 2.0 * k3[j] + k4[j]);
            }
        }
        y
    };
    // F↓(0) = 0; find F↑(0) = c so that F↑(τ) = 0 (black, non-emitting below).
    let p = integrate([0.0, 0.0], 1.0);
    let h = integrate([1.0, 0.0], 0.0);
    let c = -p[0] / h[0];
    (c, p[1] + c * h[1])
}

/// Diffuse R, T by shooting with an incident diffuse flux 1 from above.
fn shoot_diffuse(tau: f64, ssa: f64, g: f64) -> (f64, f64) {
    let g1 = 2.0 - ssa * (1.25 + 0.75 * g);
    let g2 = 0.75 * ssa * (1.0 - g);
    let f = |y: [f64; 2]| [g1 * y[0] - g2 * y[1], g2 * y[0] - g1 * y[1]];
    let run = |y0: [f64; 2]| {
        let n = 20_000;
        let h = tau / n as f64;
        let mut y = y0;
        for _ in 0..n {
            let k1 = f(y);
            let k2 = f([y[0] + h / 2.0 * k1[0], y[1] + h / 2.0 * k1[1]]);
            let k3 = f([y[0] + h / 2.0 * k2[0], y[1] + h / 2.0 * k2[1]]);
            let k4 = f([y[0] + h * k3[0], y[1] + h * k3[1]]);
            for j in 0..2 {
                y[j] += h / 6.0 * (k1[j] + 2.0 * k2[j] + 2.0 * k3[j] + k4[j]);
            }
        }
        y
    };
    let a = run([0.0, 1.0]);
    let b = run([1.0, 0.0]);
    let c = -a[0] / b[0];
    (c, a[1] + c * b[1])
}

#[test]
fn closed_forms_match_numerical_solution() {
    for &(tau, ssa, g, mu0) in &[
        (0.1, 1.0, 0.0, 0.5),
        (1.0, 0.9, 0.0, 0.8),
        (2.0, 0.99, 0.7, 0.3),
        (0.5, 0.5, 0.4, 1.0),
        (5.0, 0.999, 0.85, 0.6),
        (0.01, 0.2, 0.1, 0.05),
    ] {
        let l = layer_response(tau, ssa, g, mu0);
        let (r_dir, t_dir) = shoot(tau, ssa, g, mu0);
        let (r, t) = shoot_diffuse(tau, ssa, g);
        assert!(
            (l.r_dir - r_dir).abs() < 1e-10,
            "R_dir {tau} {ssa} {g} {mu0}: {} vs {r_dir}",
            l.r_dir
        );
        assert!(
            (l.t_dir_dif - t_dir).abs() < 1e-10,
            "T_dir {tau} {ssa} {g} {mu0}: {} vs {t_dir}",
            l.t_dir_dif
        );
        assert!(
            (l.r_dif - r).abs() < 1e-10,
            "R {tau} {ssa} {g}: {} vs {r}",
            l.r_dif
        );
        assert!(
            (l.t_dif - t).abs() < 1e-10,
            "T {tau} {ssa} {g}: {} vs {t}",
            l.t_dif
        );
        assert!((l.t_dir_dir - (-tau / mu0).exp()).abs() < 1e-15);
    }
}

/// Conservative scattering (ω = 1) loses no energy: R + T = 1 for diffuse
/// light and R_dir + T_dir + e^{−τ/μ₀} = 1 for the beam.
#[test]
fn conservative_scattering_conserves_energy() {
    for &tau in &[1e-6, 1e-3, 0.3, 3.0, 30.0, 300.0] {
        for &g in &[0.0, 0.5, 0.85] {
            for &mu0 in &[0.05, 0.4, 1.0] {
                let l = layer_response(tau, 1.0, g, mu0);
                assert!(
                    (l.r_dif + l.t_dif - 1.0).abs() < 1e-12,
                    "diffuse τ={tau} g={g}"
                );
                let s = l.r_dir + l.t_dir_dif + l.t_dir_dir;
                assert!(
                    (s - 1.0).abs() < 1e-12,
                    "direct τ={tau} g={g} μ₀={mu0}: {s}"
                );
            }
        }
    }
}

/// With ω < 1 energy is absorbed, never created, and a thick conservative
/// layer reflects everything.
#[test]
fn absorption_bounds_and_thick_limit() {
    for &tau in &[0.01, 1.0, 10.0] {
        for &w in &[0.0, 0.5, 0.99] {
            let l = layer_response(tau, w, 0.3, 0.5);
            assert!(l.r_dir >= 0.0 && l.t_dir_dif >= 0.0 && l.r_dif >= 0.0 && l.t_dif >= 0.0);
            assert!(l.r_dir + l.t_dir_dif + l.t_dir_dir <= 1.0 + 1e-15);
        }
    }
    let l = layer_response(1e4, 1.0, 0.0, 0.5);
    assert!((l.r_dir - 1.0).abs() < 1e-3 && (l.r_dif - 1.0).abs() < 1e-3);
}

/// Pure absorption: the beam follows Beer–Lambert exactly and nothing is
/// scattered.
#[test]
fn pure_absorption_is_beer_lambert() {
    let taus = [0.1, 0.4, 0.05, 1.2];
    let mu0 = 0.6;
    let layers: Vec<_> = taus
        .iter()
        .map(|&t| layer_response(t, 0.0, 0.0, mu0))
        .collect();
    let n = taus.len() + 1;
    let (mut up, mut dn, mut dir, mut a, mut b) = (
        vec![0.0; n],
        vec![0.0; n],
        vec![0.0; n],
        vec![0.0; n],
        vec![0.0; n],
    );
    adding(
        &layers,
        1000.0 * mu0,
        0.0,
        0.0,
        &mut up,
        &mut dn,
        &mut dir,
        &mut a,
        &mut b,
    );
    let mut cum = 0.0;
    for k in 0..n {
        let exact = 1000.0 * mu0 * (-cum / mu0).exp();
        assert!((dir[k] - exact).abs() < 1e-12 * 1000.0);
        assert!((dn[k] - dir[k]).abs() < 1e-12 && up[k].abs() < 1e-12);
        if k < taus.len() {
            cum += taus[k];
        }
    }
}

/// The two-stream solution of a homogeneous layer is reproduced exactly by
/// adding N identical sublayers (the adding identity), for any surface.
#[test]
fn adding_sublayers_reproduces_single_layer() {
    let (tau, w, g, mu0) = (2.0, 0.95, 0.6, 0.45);
    let (alb_dir, alb_dif) = (0.3, 0.2);
    let one = |n: usize| {
        let layers = vec![layer_response(tau / n as f64, w, g, mu0); n];
        let m = n + 1;
        let (mut up, mut dn, mut dir, mut a, mut b) = (
            vec![0.0; m],
            vec![0.0; m],
            vec![0.0; m],
            vec![0.0; m],
            vec![0.0; m],
        );
        adding(
            &layers, 1.0, alb_dir, alb_dif, &mut up, &mut dn, &mut dir, &mut a, &mut b,
        );
        (up[0], dn[n], up[n])
    };
    let reference = one(1);
    for n in [2usize, 3, 10, 64] {
        let r = one(n);
        assert!((r.0 - reference.0).abs() < 1e-13, "n={n} top up");
        assert!((r.1 - reference.1).abs() < 1e-13, "n={n} bottom down");
        assert!((r.2 - reference.2).abs() < 1e-13, "n={n} bottom up");
    }
}

/// With a reflecting surface and a conservative atmosphere, everything that
/// is not absorbed by the surface leaves the top: S = F↑(top) + (F↓ − F↑)(surface).
#[test]
fn column_energy_balance_with_surface() {
    let mu0 = 0.7;
    let layers: Vec<_> = [0.3, 1.5, 0.2, 4.0]
        .iter()
        .map(|&t| layer_response(t, 1.0, 0.75, mu0))
        .collect();
    let n = layers.len() + 1;
    let (mut up, mut dn, mut dir, mut a, mut b) = (
        vec![0.0; n],
        vec![0.0; n],
        vec![0.0; n],
        vec![0.0; n],
        vec![0.0; n],
    );
    adding(
        &layers, 500.0, 0.15, 0.25, &mut up, &mut dn, &mut dir, &mut a, &mut b,
    );
    let absorbed_surface = dn[n - 1] - up[n - 1];
    assert!((500.0 - up[0] - absorbed_surface).abs() < 1e-10);
    // Net flux is the same at every level (no absorption in the air).
    for k in 0..n {
        assert!(
            ((dn[k] - up[k]) - absorbed_surface).abs() < 1e-10,
            "level {k}"
        );
    }
}

/// Delta scaling keeps the forward-peak fraction unscattered: it leaves
/// ω τ (1 − g) (the "backscatter" optical depth) unchanged, and is the
/// identity for g = 0.
#[test]
fn delta_scaling_identities() {
    assert_eq!(delta_scale(2.0, 0.9, 0.0), (2.0, 0.9, 0.0));
    let (tau, w, g) = (3.0, 0.97, 0.8);
    let (t2, w2, g2) = delta_scale(tau, w, g);
    assert!((t2 * w2 * (1.0 - g2) - tau * w * (1.0 - g)).abs() < 1e-14);
    // Absorption optical depth (1 − ω)τ is unchanged.
    assert!((t2 * (1.0 - w2) - tau * (1.0 - w)).abs() < 1e-14);
}
