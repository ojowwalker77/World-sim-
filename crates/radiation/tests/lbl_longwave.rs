//! Line-by-line longwave fluxes: exact limits on synthetic lines.

use std::f64::consts::PI;

use worldsim_radiation::hitran::{molecule, Line};
use worldsim_radiation::lbl_longwave::*;
use worldsim_radiation::planck::radiance_wavenumber;

fn line(m: u8, nu_cm: f64, s_cm: f64) -> Line {
    Line {
        molecule: m,
        iso: 1,
        nu: nu_cm * 100.0,
        sw: s_cm * 1e-2,
        a: 0.0,
        gamma_air: 0.07 * 100.0 / 101_325.0,
        gamma_self: 0.3 * 100.0 / 101_325.0,
        elower: 500.0 * 100.0,
        n_air: 0.7,
        delta_air: 0.0,
    }
}

/// 1000–1010 cm⁻¹ at 0.0005 cm⁻¹ in two blocks, one band.
fn settings() -> Settings {
    let mut s = Settings::ckdmip();
    s.ranges = vec![Range {
        start: 100_000.0,
        end: 101_000.0,
        step: 0.05,
    }];
    s.block = 500.0;
    s.band_edges = vec![100_000.0, 101_000.0];
    s.budget = 0.0;
    s.threads = 2;
    s
}

fn column(t_layers: &[f64], t_half: &[f64], h2o: f64, co2: f64) -> Column {
    let dp = 101_325.0 / t_layers.len() as f64;
    let total = dp / (9.80665 * 0.02897) * 6.022_140_76e23;
    let layers = t_layers
        .iter()
        .enumerate()
        .map(|(k, &t)| Layer {
            pressure: dp * (k as f64 + 0.5),
            temperature: t,
            amounts: [h2o * total, co2 * total, 0.0, 0.0, 0.0, 0.0, 0.0],
            total,
        })
        .collect();
    Column {
        layers,
        t_half: t_half.to_vec(),
        t_surface: t_half[t_half.len() - 1],
        emissivity: 1.0,
    }
}

/// Midpoint-rule Planck flux over the output grid.
fn planck_flux(s: &Settings, t: f64) -> f64 {
    let r = s.ranges[0];
    let n = ((r.end - r.start) / r.step).round() as usize;
    (0..n)
        .map(|j| PI * radiance_wavenumber(r.start + (j as f64 + 0.5) * r.step, t) * r.step)
        .sum()
}

fn lines() -> Vec<Line> {
    vec![
        line(molecule::H2O, 1003.0, 1e-20),
        line(molecule::H2O, 1004.5, 3e-22),
        line(molecule::CO2, 1006.2, 2e-21),
        line(molecule::CO2, 1012.0, 5e-21), // outside, wing only
    ]
}

#[test]
fn isothermal_column_is_black_body_at_every_level() {
    // Kirchhoff: with the surface and all layers at one temperature the
    // upward flux is πB everywhere, whatever the absorption.
    let s = settings();
    let t = 270.0;
    let col = column(&[t; 3], &[t; 4], 0.01, 4e-4);
    let (f, _) = fluxes(&lines(), &col, &s);
    let b = planck_flux(&s, t);
    for &u in &f[0].total_up() {
        assert!(((u - b) / b).abs() < 1e-12, "{u} {b}");
    }
    assert_eq!(f[0].total_dn()[0], 0.0);
}

#[test]
fn transparent_column_passes_surface_emission() {
    let s = settings();
    let col = column(&[200.0, 250.0], &[190.0, 220.0, 290.0], 0.0, 0.0);
    let (f, _) = fluxes(&lines(), &col, &s);
    let b = planck_flux(&s, 290.0);
    let up = f[0].total_up();
    assert!(((up[0] - b) / b).abs() < 1e-12);
    assert!(f[0].total_dn().iter().all(|&d| d == 0.0));
}

#[test]
fn weak_line_removes_two_pi_b_times_its_area() {
    // A cold (at 100 K emitting 10⁻⁴ of the surface's B) thin layer above
    // a warm surface: the outgoing
    // flux Σ 2π wᵢ μᵢ B e^{−τ/μᵢ} loses 2πB ∫τ dν in the weak limit (the
    // Gauss weights 2π wᵢ μᵢ divided by μᵢ sum to 2π).
    let s = settings();
    let mut col = column(&[100.0], &[100.0, 100.0], 1e-9, 0.0);
    col.t_surface = 300.0;
    let l = line(molecule::H2O, 1005.0, 1e-21);
    let (f, _) = fluxes(&[l], &col, &s);
    let (f0, _) = fluxes(&[], &col, &s);
    let deficit = f0[0].total_up()[0] - f[0].total_up()[0];
    // Area within the 1000–1010 cm⁻¹ output range, less the pedestal
    // (Lorentz; the Doppler core is 10³ times narrower than the range).
    let layer = &col.layers[0];
    let g = l.lorentz_hwhm(100.0, layer.pressure, layer.pressure * 1e-9);
    let (half_range, cut) = (500.0, 2500.0);
    let fraction =
        2.0 / PI * (half_range / g).atan() - 2.0 * half_range * g / (PI * (cut * cut + g * g));
    let area = layer.amounts[0] * l.intensity(100.0) * fraction;
    let expected = 2.0 * PI * radiance_wavenumber(l.nu, 300.0) * area;
    // Remaining: second-order τ term (τ_peak ~ 10⁻⁴), layer emission
    // (10⁻⁴), curvature of B over the range.
    assert!(
        ((deficit - expected) / expected).abs() < 2e-4,
        "{deficit} {expected}"
    );
}

#[test]
fn scenario_scaling_matches_changed_amounts() {
    let mut s = settings();
    s.scenarios = vec![[1.0; GROUPS], [1.0, 2.0, 1.0, 1.0], [1.0, 0.0, 1.0, 1.0]];
    let t_l = [220.0, 260.0, 285.0];
    let t_h = [210.0, 240.0, 275.0, 295.0];
    // Self-broadening equal to air broadening, so that only the amounts
    // differ between the two ways.
    let lines: Vec<Line> = lines()
        .into_iter()
        .map(|l| Line {
            gamma_self: l.gamma_air,
            ..l
        })
        .collect();
    let (f, _) = fluxes(&lines, &column(&t_l, &t_h, 0.005, 4e-4), &s);
    let mut s1 = s.clone();
    s1.scenarios = vec![[1.0; GROUPS]];
    for (sc, co2) in [(1usize, 8e-4), (2, 0.0)] {
        let (g, _) = fluxes(&lines, &column(&t_l, &t_h, 0.005, co2), &s1);
        for (a, b) in f[sc].total_up().iter().zip(g[0].total_up()) {
            assert!(((a - b) / b).abs() < 1e-12, "scenario {sc}: {a} {b}");
        }
    }
}
