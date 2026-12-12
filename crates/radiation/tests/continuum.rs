//! MT_CKD 4.3 water-vapour continuum against AER's own Fortran
//! (`mt_ckd_h2o_absco`, built from github.com/AER-RC/MT_CKD) and identities.

use worldsim_radiation::continuum::*;
use worldsim_radiation::lbl::Conditions;

fn cond(p_hpa: f64, t: f64, x: f64) -> Conditions {
    Conditions {
        temperature: t,
        pressure: p_hpa * 100.0,
        partial_pressure: x * p_hpa * 100.0,
    }
}

/// Relative difference allowed by MT_CKD's own approximations of the
/// radiation term R = ν tanh(c₂ν/2T): the Fortran uses c₂ = 1.4387752 cm K
/// (CODATA 1998, 1.2·10⁻⁶ below CODATA 2022), the series 0.5 x ν for
/// x = c₂ν/T ≤ 0.01 and R = ν for x > 10. We evaluate tanh exactly. The
/// interpolation mixes node values, so a stencil touching a branch node
/// inherits its difference.
fn allowed(nu_cm: f64, t: f64) -> f64 {
    let c2 = 1.438_776_877;
    let dnu = 10.0;
    let mut worst: f64 = 3e-6; // constants and print precision (12 digits)
    for k in -2..=3 {
        let node = ((nu_cm / dnu).floor() + k as f64) * dnu;
        let x = c2 * node / t;
        if x > 10.0 {
            // tanh(x/2) vs 1.
            worst = worst.max(2.0 * (-x).exp() * 1.2);
        } else if x <= 0.01 {
            // tanh(x/2) vs x/2 (the Fortran takes this branch for every
            // node at or below 0, too): relative x²/12.
            worst = worst.max(x * x / 12.0 * 1.2);
        }
    }
    worst
}

#[test]
fn matches_aer_fortran() {
    let mt = mt_ckd_h2o();
    let mut case: Option<Conditions> = None;
    let mut t = 0.0;
    let mut checked = 0;
    let mut worst = 0.0f64;
    for l in include_str!("data/mt_ckd_reference.txt").lines() {
        if l.starts_with('#') {
            continue;
        }
        let f: Vec<f64> = l
            .split_whitespace()
            .filter(|s| *s != "case")
            .map(|s| s.parse().unwrap())
            .collect();
        if l.starts_with("case") {
            case = Some(cond(f[0], f[1], f[2]));
            t = f[1];
            continue;
        }
        let (nu_cm, s_ref, f_ref) = (f[0], f[1] * 1e-4, f[2] * 1e-4);
        let (s, fo) = mt.cross_sections(nu_cm * 100.0, case.unwrap());
        let tol = allowed(nu_cm, t);
        for (ours, theirs, what) in [(s, s_ref, "self"), (fo, f_ref, "foreign")] {
            let rel = ((ours - theirs) / theirs).abs();
            assert!(
                rel <= tol,
                "{what} at {nu_cm} cm-1, T={t}: {ours:e} vs {theirs:e} (rel {rel:e} > {tol:e})"
            );
            worst = worst.max(rel / tol);
        }
        checked += 1;
    }
    assert!(checked > 5000, "only {checked} points checked");
    eprintln!("MT_CKD: {checked} points, worst rel/tol = {worst:.3}");
}

/// On a node the interpolation returns the node value, which is the
/// formula of the module documentation evaluated directly.
#[test]
fn node_values_follow_the_formula() {
    let mt = mt_ckd_h2o();
    let (p_ref, t_ref) = mt.reference_state();
    assert_eq!(p_ref, 101_300.0);
    assert_eq!(t_ref, 296.0);
    assert_eq!(mt.version(), "4.3");
    let c = cond(700.0, 265.0, 0.005);
    for j in [3usize, 50, 100, 117, 400, 1000, 1999] {
        let (nu, cs, cf, n) = mt.node(j);
        let rho = (c.pressure / p_ref) * (t_ref / c.temperature);
        let r = radiation_term(nu, c.temperature);
        let x = c.partial_pressure / c.pressure;
        let s_exp = cs * (t_ref / c.temperature).powf(n) * x * rho * r;
        let f_exp = cf * (1.0 - x) * rho * r;
        let (s, f) = mt.cross_sections(nu, c);
        assert!(((s - s_exp) / s_exp).abs() < 1e-13, "node {j}");
        assert!(((f - f_exp) / f_exp).abs() < 1e-13, "node {j}");
    }
}

#[test]
fn interpolation_weights() {
    for p in [0.0, 0.1, 0.37, 0.5, 0.93] {
        let w = xint_weights(p);
        // Exact for polynomials up to degree two on nodes −1, 0, 1, 2.
        let xs = [-1.0, 0.0, 1.0, 2.0];
        for deg in 0..3 {
            let v: f64 = (0..4).map(|i| w[i] * f64::powi(xs[i], deg)).sum();
            assert!((v - p.powi(deg)).abs() < 1e-15, "p={p} deg={deg}");
        }
    }
    assert_eq!(xint_weights(0.0), [0.0, 1.0, 0.0, 0.0]);
}

#[test]
fn radiation_term_limits() {
    // R → ν for c₂ν/T ≫ 1 and → c₂ν²/2T for c₂ν/T ≪ 1.
    let c2 = worldsim_constants::exact::second_radiation_constant();
    let nu = 1e6; // 10 000 cm⁻¹
    assert!((radiation_term(nu, 300.0) / nu - 1.0).abs() < 1e-15);
    let nu = 10.0; // 0.1 cm⁻¹
    let t = 300.0;
    let lim = c2 * nu * nu / (2.0 * t);
    // Next term: −(c₂ν/T)²/12 ≈ −1.9·10⁻⁸.
    assert!((radiation_term(nu, t) / lim - 1.0).abs() < 3e-8);
}

#[test]
fn zero_outside_the_table_and_additive() {
    let mt = mt_ckd_h2o();
    let c = cond(1013.0, 296.0, 0.01);
    let (lo, hi) = mt.range();
    assert_eq!(mt.cross_sections(hi + 1.0, c), (0.0, 0.0));
    assert_eq!(mt.cross_sections(lo - 1.0, c), (0.0, 0.0));
    // Adding twice doubles; an unordered grid gives the same values.
    let grid = [150_000.0, 1_000.0, 80_000.5, 1_999_000.0];
    let mut s = [0.0; 4];
    let mut f = [0.0; 4];
    mt.add_cross_sections(c, &grid, &mut s, &mut f);
    for (k, &nu) in grid.iter().enumerate() {
        let (s1, f1) = mt.cross_sections(nu, c);
        assert!((s[k] - s1).abs() <= 1e-15 * s1.abs());
        assert!((f[k] - f1).abs() <= 1e-15 * f1.abs());
    }
    mt.add_cross_sections(c, &grid, &mut s, &mut f);
    let (s1, _) = mt.cross_sections(grid[0], c);
    assert!((s[0] / s1 - 2.0).abs() < 1e-14);
}

/// Self continuum scales with water vapour density squared per unit
/// volume, i.e. linearly in x·ρ per molecule; foreign with (1 − x)·ρ.
#[test]
fn density_scaling() {
    let mt = mt_ckd_h2o();
    let nu = 100_000.0; // 1000 cm⁻¹, in the window
    let (s1, f1) = mt.cross_sections(nu, cond(1000.0, 280.0, 0.01));
    let (s2, f2) = mt.cross_sections(nu, cond(500.0, 280.0, 0.02));
    // x ρ: 0.01·1000 = 0.02·500 → equal self; (1 − x) ρ halves (nearly).
    assert!((s1 / s2 - 1.0).abs() < 1e-13);
    assert!((f2 / f1 - 0.5 * 0.98 / 0.99).abs() < 1e-13);
}
