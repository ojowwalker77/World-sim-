//! Verification of black-body emission against exact identities and the
//! CODATA 2022 derived constants.

use std::f64::consts::PI;
use worldsim_constants::{exact, get};
use worldsim_radiation::planck::*;
use worldsim_units::prelude::*;
use worldsim_units::si::{
    heat_flux_density::watt_per_square_meter, reciprocal_length::reciprocal_meter,
    thermodynamic_temperature::kelvin,
};

/// π ∫₀^∞ B dν̃ = σT⁴ (Stefan–Boltzmann), with σ the CODATA value.
#[test]
fn total_emission_is_stefan_boltzmann() {
    // σ is exact but NIST prints it truncated to 10 digits; compare with the
    // full-precision value and with the printed digits at their resolution.
    let printed = get("Stefan-Boltzmann constant").unwrap();
    for &t in &[3.0, 200.0, 288.15, 1000.0, 5772.0] {
        let total = PI * band_radiance(0.0, f64::INFINITY, t);
        let expected = exact::stefan_boltzmann() * t.powi(4);
        assert!(
            ((total - expected) / expected).abs() < 1e-14,
            "T={t}: {total} vs {expected}"
        );
        let p = printed.value * t.powi(4);
        assert!(((total - p) / p).abs() < printed.resolution / printed.value);
    }
}

/// The band integral matches direct quadrature of the spectral radiance
/// (Gauss–Legendre, 40 panels × 20 nodes per band) and bands add up.
#[test]
fn band_integral_matches_quadrature_of_spectral_radiance() {
    let (x, w) = worldsim_radiation::quadrature::gauss_legendre_unit(20);
    let t = 255.0;
    // Wavenumber bands in cm⁻¹ typical of a longwave k-distribution.
    let edges_cm = [
        10.0, 350.0, 500.0, 630.0, 700.0, 820.0, 980.0, 1080.0, 1180.0, 1390.0, 1480.0, 1800.0,
        2080.0, 3250.0,
    ];
    let mut sum = 0.0;
    for e in edges_cm.windows(2) {
        let (a, b) = (e[0] * 100.0, e[1] * 100.0);
        let n = 40;
        let h = (b - a) / n as f64;
        let mut q = 0.0;
        for i in 0..n {
            for (xi, wi) in x.iter().zip(&w) {
                q += wi * h * radiance_wavenumber(a + h * (i as f64 + xi), t);
            }
        }
        let band = band_radiance(a, b, t);
        assert!(((band - q) / q).abs() < 1e-12, "band {e:?}: {band} vs {q}");
        sum += band;
    }
    let whole = band_radiance(1000.0, 325_000.0, t);
    assert!(((sum - whole) / whole).abs() < 1e-13);
}

/// Peaks of B_λ and B_ν (per frequency) reproduce the CODATA Wien
/// displacement constants, found here by maximising our functions.
#[test]
fn wien_displacement_constants() {
    let t = 5772.0;
    // Bisection on the sign of the central-difference slope: the slope is
    // smooth and changes sign at the peak; with h = 1e-6 m the difference bias
    // (~h²) and rounding (~ε/h) both stay below 1e-11
    // (a value-based search would only reach ~√ε).
    let argmax = |f: &dyn Fn(f64) -> f64, mut a: f64, mut b: f64| {
        for _ in 0..200 {
            let m = 0.5 * (a + b);
            let h = m * 1e-6;
            if f(m + h) > f(m - h) {
                a = m;
            } else {
                b = m;
            }
        }
        0.5 * (a + b)
    };
    let lam = argmax(&|l| radiance_wavelength(l, t), 1e-7, 3e-6);
    // NIST prints these exact constants truncated: allow the last printed
    // digit plus 1e-10 relative for locating the peak.
    let wl = get("Wien wavelength displacement law constant").unwrap();
    let b = wl.value;
    assert!(
        (lam * t - b).abs() < wl.resolution + 1e-10 * b,
        "{} vs {b}",
        lam * t
    );
    // Per unit frequency B_ν = B_ν̃ / c, so its peak is the B_ν̃ peak.
    let nu_tilde = argmax(&|n| radiance_wavenumber(n, t), 1e4, 1e7);
    let freq = nu_tilde * worldsim_constants::si::C;
    let wf = get("Wien frequency displacement law constant").unwrap();
    let bf = wf.value;
    assert!(
        (freq / t - bf).abs() < wf.resolution + 1e-10 * bf,
        "{} vs {bf}",
        freq / t
    );
}

/// B_λ dλ = B_ν̃ dν̃ with ν̃ = 1/λ.
#[test]
fn wavelength_and_wavenumber_forms_agree() {
    for &(lam, t) in &[(0.5e-6, 5772.0), (10e-6, 288.0), (15e-6, 220.0)] {
        let a = radiance_wavelength(lam, t);
        let b = radiance_wavenumber(1.0 / lam, t) / (lam * lam);
        assert!(((a - b) / b).abs() < 1e-13);
    }
}

/// The first radiation constant for spectral radiance, c₁L = 2hc², is the
/// prefactor of B_λ (CODATA lists it separately).
#[test]
fn first_radiation_constant() {
    let c1l = get("first radiation constant for spectral radiance")
        .unwrap()
        .value;
    let (lam, t) = (1e-6, 1000.0);
    let x = exact::second_radiation_constant() / (lam * t);
    let b = c1l / lam.powi(5) / x.exp_m1();
    assert!(((radiance_wavelength(lam, t) - b) / b).abs() < 1e-9);
}

#[test]
fn typed_interface() {
    let t = ThermodynamicTemperature::new::<kelvin>(300.0);
    let all = band_flux(
        ReciprocalLength::new::<reciprocal_meter>(0.0),
        ReciprocalLength::new::<reciprocal_meter>(f64::INFINITY),
        t,
    );
    let sb = black_body_flux(t);
    assert!(
        (all.get::<watt_per_square_meter>() / sb.get::<watt_per_square_meter>() - 1.0).abs()
            < 1e-14
    );
    assert!((band_fraction(0.0, f64::INFINITY, 300.0) - 1.0).abs() < 1e-15);
}
