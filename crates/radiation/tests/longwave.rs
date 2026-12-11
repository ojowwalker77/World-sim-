//! Thermal radiative transfer against exact solutions.

mod common;
use common::e3;
use std::f64::consts::PI;
use worldsim_radiation::longwave::*;

/// Runs the solver with the layer source at each layer's optical midpoint
/// given by `b_mid`, half-level sources `b`.
fn run_mid(
    quad: &AngularQuadrature,
    tau: &[f64],
    b_mid: &[f64],
    b: &[f64],
    bs: f64,
    eps: f64,
    top: f64,
) -> (Vec<f64>, Vec<f64>) {
    let n = tau.len() + 1;
    let (mut up, mut dn, mut s) = (vec![0.0; n], vec![0.0; n], vec![0.0; n]);
    fluxes_no_scattering(quad, tau, b_mid, b, bs, eps, top, &mut up, &mut dn, &mut s);
    (up, dn)
}

/// As [`run_mid`] with the layer source the mean of its half-level sources
/// (exact for a source linear in τ).
fn run(
    quad: &AngularQuadrature,
    tau: &[f64],
    b: &[f64],
    bs: f64,
    eps: f64,
    top: f64,
) -> (Vec<f64>, Vec<f64>) {
    let mid: Vec<f64> = b.windows(2).map(|w| 0.5 * (w[0] + w[1])).collect();
    run_mid(quad, tau, &mid, b, bs, eps, top)
}

/// An isothermal slab over a black surface at 0 K emits πB(1 − 2E₃(τ)) up
/// and down (Liou 2002, eq. 4.2.x; Goody & Yung 1989, §2.4). The Gauss
/// quadrature error falls as the angle count grows: measured worst case over
/// τ ∈ [10⁻³, 10] is 2.5·10⁻³ πB with 3 angles, 6·10⁻⁵ with 8 and 3·10⁻⁷
/// with 32.
#[test]
fn isothermal_slab_emission_is_exponential_integral() {
    let b = 100.0;
    let mut worst = Vec::new();
    for n in [1usize, 2, 3, 4, 8, 16, 32] {
        let q = AngularQuadrature::gauss(n);
        let mut err: f64 = 0.0;
        for &tau in &[1e-3, 0.01, 0.1, 0.3, 1.0, 3.0, 10.0] {
            // Split into uneven sublayers: an isothermal slab is exact for any split.
            let taus = [0.1 * tau, 0.25 * tau, 0.65 * tau];
            let (up, dn) = run(&q, &taus, &[b; 4], 0.0, 1.0, 0.0);
            let exact = PI * b * (1.0 - 2.0 * e3(tau));
            err = err.max((up[0] - exact).abs()).max((dn[3] - exact).abs());
        }
        worst.push(err / (PI * b));
    }
    assert!(worst[2] < 3e-3, "3 angles: {:e}", worst[2]);
    assert!(worst[6] < 5e-7, "32 angles: {:e}", worst[6]);
    for w in worst.windows(2).skip(1) {
        assert!(w[1] < w[0], "error must fall with more angles: {worst:?}");
    }
}

/// A source linear in τ is represented exactly by the linear-in-τ layer
/// solution for any layering, and for two or more Gauss angles the
/// emergent flux of a semi-infinite atmosphere with B = a + bτ is exactly
/// π(a + 2b/3) (Eddington–Barbier; Chandrasekhar 1960, §11).
#[test]
fn linear_source_is_exact() {
    let (a, slope) = (50.0, 30.0);
    let mut tau = Vec::new();
    let mut levels = vec![0.0];
    // Uneven layers down to τ = 60 (e^{−60/μ} is below rounding).
    let mut t = 0.0;
    let mut dt = 0.01;
    while t < 60.0 {
        tau.push(dt);
        t += dt;
        levels.push(t);
        dt *= 1.37;
    }
    let b: Vec<f64> = levels.iter().map(|t| a + slope * t).collect();
    for n in [2usize, 3, 5] {
        let q = AngularQuadrature::gauss(n);
        let (up, _) = run(&q, &tau, &b, b[b.len() - 1], 1.0, 0.0);
        let exact = PI * (a + 2.0 * slope / 3.0);
        assert!(
            ((up[0] - exact) / exact).abs() < 1e-13,
            "n={n}: {} vs {exact}",
            up[0]
        );
    }
}

/// For a source quadratic in τ the layer discretisation converges at second
/// order. Exact per angle: ∫₀ᵀ t² e^{−t/μ} dt/μ = 2μ² − e^{−T/μ}(T² + 2μT + 2μ²).
#[test]
fn second_order_convergence_in_layer_thickness() {
    let total = 2.0;
    let q = AngularQuadrature::gauss(4);
    let (mu, w) = worldsim_radiation::quadrature::gauss_legendre_unit(4);
    let exact: f64 = mu
        .iter()
        .zip(&w)
        .map(|(&m, &w)| {
            2.0 * PI
                * w
                * m
                * (2.0 * m * m
                    - (-total / m).exp() * (total * total + 2.0 * m * total + 2.0 * m * m))
        })
        .sum();
    let mut steps = Vec::new();
    let mut errors = Vec::new();
    for n in [8usize, 16, 32, 64, 128] {
        let h = total / n as f64;
        let tau = vec![h; n];
        let b: Vec<f64> = (0..=n).map(|i| (i as f64 * h).powi(2)).collect();
        let mid: Vec<f64> = (0..n).map(|i| ((i as f64 + 0.5) * h).powi(2)).collect();
        let (up, _) = run_mid(&q, &tau, &mid, &b, 0.0, 1.0, 0.0);
        steps.push(h);
        errors.push((up[0] - exact).abs());
    }
    worldsim_verify::assert_order("linear-in-τ source", &steps, &errors, 2.0, 0.1);
}

/// Thermodynamic equilibrium: an isothermal atmosphere over a surface at
/// the same temperature, bathed in black-body radiation from above, has
/// πB in both directions everywhere, for any optical depths and any
/// surface emissivity.
#[test]
fn thermodynamic_equilibrium_is_preserved() {
    let b = 123.0;
    let q = AngularQuadrature::gauss(5);
    for eps in [1.0, 0.9, 0.3] {
        let tau = [0.0, 1e-6, 0.05, 2.0, 40.0];
        let (up, dn) = run(&q, &tau, &[b; 6], b, eps, b);
        for k in 0..6 {
            assert!((up[k] / (PI * b) - 1.0).abs() < 1e-14, "eps={eps} up[{k}]");
            assert!((dn[k] / (PI * b) - 1.0).abs() < 1e-14, "eps={eps} dn[{k}]");
        }
    }
}

/// A transparent atmosphere passes the surface emission unchanged, and a
/// grey surface reflects (1 − ε) of the downward flux.
#[test]
fn surface_emission_and_reflection() {
    let q = AngularQuadrature::gauss(3);
    let (bs, eps) = (100.0, 0.95);
    let (up, _) = run(&q, &[0.0, 0.0], &[0.0; 3], bs, eps, 0.0);
    assert!((up[0] - PI * eps * bs).abs() < 1e-12);
    // Black-body sky radiance from above, transparent air: F↑ = ε πB_s + (1 − ε) πB_sky.
    let bsky = 40.0;
    let (up, dn) = run(&q, &[0.0], &[0.0; 2], bs, eps, bsky);
    assert!((dn[1] - PI * bsky).abs() < 1e-12);
    assert!((up[0] - PI * (eps * bs + (1.0 - eps) * bsky)).abs() < 1e-12);
}
