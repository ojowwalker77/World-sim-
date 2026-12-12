//! Line shapes: the Faddeeva function against mpmath, and Voigt profile
//! limits and normalisation.

use num_complex::Complex64;
use worldsim_radiation::lineshape::*;

fn reference() -> Vec<(f64, f64, f64, f64)> {
    include_str!("data/faddeeva_mpmath.txt")
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| {
            let v: Vec<f64> = l.split_whitespace().map(|s| s.parse().unwrap()).collect();
            (v[0], v[1], v[2], v[3])
        })
        .collect()
}

/// Against mpmath (40 digits) on 1992 points, x ∈ ±[10⁻⁶, 10⁴], y ∈ [0, 10³]:
/// |w| to 2·10⁻¹⁴ relative everywhere; Re w (the Voigt profile) to 10⁻¹⁴
/// absolute everywhere and to 2·10⁻⁹ relative wherever y ≥ 10⁻⁵ or |x| ≥ 6
/// (y = 10⁻⁵ is a Lorentz width 10⁻⁵ of the Doppler width, reached only
/// above ~0.1 Pa).
#[test]
fn faddeeva_matches_mpmath() {
    for (x, y, re, im) in reference() {
        let w = faddeeva(Complex64::new(x, y));
        let mag = (re * re + im * im).sqrt();
        let e = ((w.re - re).powi(2) + (w.im - im).powi(2)).sqrt() / mag;
        assert!(e < 2e-14, "|w| at x={x} y={y}: {e:e}");
        assert!((w.re - re).abs() < 1e-14, "Re w abs at x={x} y={y}");
        if re != 0.0 && (y >= 1e-5 || x.abs() >= 6.0) {
            let er = ((w.re - re) / re).abs();
            assert!(
                er < 2e-9,
                "Re w rel at x={x} y={y}: {er:e} ({} vs {re})",
                w.re
            );
        }
    }
}

/// The Voigt profile is normalised, tends to the Gaussian as γ_L → 0 and to
/// the Lorentzian as α_D → 0, and its far wing is Lorentzian.
#[test]
fn voigt_limits_and_normalisation() {
    // Normalisation by quadrature over ±2000 half widths plus the analytic
    // Lorentz tail beyond (the wing is Lorentzian there to < 1e-6).
    let (ad, gl) = (1.0, 0.3);
    let (x, w) = worldsim_radiation::quadrature::gauss_legendre_unit(20);
    let (a, b) = (-2000.0, 2000.0);
    let n = 40_000;
    let h = (b - a) / n as f64;
    let mut s = 0.0;
    for i in 0..n {
        for (xi, wi) in x.iter().zip(&w) {
            s += wi * h * voigt(a + h * (i as f64 + xi), ad, gl);
        }
    }
    let tail = 2.0 * (0.5 - (b / gl).atan() / std::f64::consts::PI);
    assert!((s + tail - 1.0).abs() < 1e-9, "area {}", s + tail);
    // Gaussian limit.
    for d in [0.0, 0.5, 1.0, 2.0, 3.0] {
        let g = gauss(d, 1.0);
        assert!(
            (voigt(d, 1.0, 1e-12) - g).abs() < 1e-11 * gauss(0.0, 1.0),
            "{d}"
        );
    }
    // Lorentzian limit (Doppler width 1e-7 of the Lorentz width).
    for d in [0.0, 0.5, 3.0, 30.0] {
        let l = lorentz(d, 1.0);
        assert!(((voigt(d, 1e-7, 1.0) - l) / l).abs() < 1e-9, "{d}");
    }
    // Far wing: a Lorentzian convolved with a Gaussian of variance
    // σ² = α_D²/(2 ln 2) is L + (σ²/2) L'' + …, so
    // g_V → γ/(π Δ²) (1 + 3α_D²/(2 ln2 Δ²)).
    let (ad, gl, d) = (1.0, 1e-3, 1e3);
    let v = voigt(d, ad, gl);
    let l = gl / (std::f64::consts::PI * d * d)
        * (1.0 + 3.0 * ad * ad / (2.0 * std::f64::consts::LN_2 * d * d));
    assert!(((v - l) / l).abs() < 1e-9, "{v} vs {l}");
}

/// Doppler width of the CO₂ 667 cm⁻¹ band centre at 296 K:
/// α_D = ν₀/c √(2RT ln2/M) = 6.20·10⁻⁴ cm⁻¹ (independently from k and the
/// molecular mass: ν₀ √(2kT ln2/m)/c with m = M/N_A).
#[test]
fn doppler_width() {
    let nu0 = 667.38e2; // m⁻¹
    let m = 43.98983e-3;
    let ad = doppler_hwhm(nu0, 296.0, m);
    let k = worldsim_constants::si::K;
    let mm = m / worldsim_constants::si::N_A;
    let alt =
        nu0 * (2.0 * k * 296.0 * std::f64::consts::LN_2 / mm).sqrt() / worldsim_constants::si::C;
    assert!(((ad - alt) / alt).abs() < 1e-14);
    assert!((ad / 100.0 - 6.20e-4).abs() < 0.01e-4, "{}", ad / 100.0);
}
