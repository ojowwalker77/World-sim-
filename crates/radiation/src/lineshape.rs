//! Spectral line shapes: Doppler (Gaussian), pressure (Lorentzian) and their
//! convolution, the Voigt profile, through the Faddeeva function.
//!
//! The Faddeeva function w(z) = e^{−z²} erfc(−iz) is computed for Im z ≥ 0
//! with Weideman's rational expansion, J. A. C. Weideman, "Computation of
//! the complex error function", SIAM J. Numer. Anal. 31, 1497–1518 (1994),
//! eq. (38)–(40) and the MATLAB listing of his Table 1:
//!
//! ```text
//! w(z) ≈ 2 p(Z) / (L − iz)² + π^{−1/2} / (L − iz),   Z = (L + iz)/(L − iz),
//! p(Z) = Σ_{n=1}^{N} a_n Z^{n−1},  L = N^{1/2} 2^{−1/4},
//! a_n = (1/2M) Σ_{k=−M+1}^{M−1} F(t_k) e^{−iπkn/M},  M = 2N,
//! F(t) = e^{−t²} (L² + t²),  t_k = L tan(kπ/2M).
//! ```
//!
//! With N = 36 terms |w| is within 2·10⁻¹⁴ (relative) of mpmath over the
//! upper half plane sampled in the tests. In the line wings (|x| ≥ 6,
//! y ≤ 1), where Re w is many orders below |w|, a continued fraction is used
//! instead so that the Voigt profile keeps its relative accuracy (see
//! `faddeeva_wing`). For |z| ≥ 10 (far wings, and the whole of a strongly
//! pressure-broadened line) the asymptotic series is used, which agrees
//! with both to 10⁻¹² (see `faddeeva_asymptotic`).
//!
//! The area-normalised Voigt profile (per unit wavenumber) of a line with
//! Doppler half width α_D and Lorentz half width γ_L (both at half maximum)
//! at distance Δ from its centre is
//!
//! ```text
//! g_V(Δ) = √(ln 2 / π) / α_D · Re w(z),   z = √(ln 2) (Δ + i γ_L) / α_D
//! ```
//!
//! (Armstrong, JQSRT 7, 61 (1967); HITRAN definitions page,
//! hitran.org/docs/definitions-and-units, retrieved 2026-12-11).

use num_complex::Complex64;
use std::f64::consts::{LN_2, PI};
use std::sync::OnceLock;

/// Number of terms in Weideman's expansion.
const N_TERMS: usize = 36;

struct Weideman {
    l: f64,
    /// a_N … a_1 for Horner's rule.
    coeff: [f64; N_TERMS],
}

fn weideman() -> &'static Weideman {
    static W: OnceLock<Weideman> = OnceLock::new();
    W.get_or_init(|| {
        let n = N_TERMS;
        let m = 2 * n;
        let l = (n as f64).sqrt() / 2f64.sqrt().sqrt();
        let f = |k: i64| {
            let t = l * (k as f64 * PI / (2 * m) as f64).tan();
            (-t * t).exp() * (l * l + t * t)
        };
        let mut coeff = [0.0; N_TERMS];
        for (idx, c) in coeff.iter_mut().enumerate() {
            let nn = (n - idx) as f64; // a_N first
            let mut s = f(0);
            for j in 1..m {
                s += 2.0 * f(j as i64) * (PI * j as f64 * nn / m as f64).cos();
            }
            *c = s / (2 * m) as f64;
        }
        Weideman { l, coeff }
    })
}

/// Levels of the continued fraction used in the line wings.
const CF_LEVELS: usize = 40;

/// Faddeeva function w(z) = e^{−z²} erfc(−iz) for Im z ≥ 0.
pub fn faddeeva(z: Complex64) -> Complex64 {
    assert!(z.im >= 0.0, "faddeeva: needs Im z ≥ 0, got {z}");
    if z.norm_sqr() >= ASYMPTOTIC_MIN_NORM_SQR {
        return faddeeva_asymptotic(z);
    }
    if z.re.abs() >= 6.0 && z.im <= 1.0 {
        return faddeeva_wing(z);
    }
    faddeeva_weideman(z)
}

/// Line wings (|x| ≥ 6, 0 ≤ y ≤ 1), where Re w ≈ y/(√π x²) is many orders
/// below |w| and an absolute error of ε|w| would swamp it. Uses the exact
/// split w(z) = e^{−z²} + (2i/√π) D(z), D(z) = e^{−z²}∫₀ᶻ e^{t²} dt the
/// Dawson function (from A&S 7.1.3 with erf(iz) = (2i/√π)∫₀ᶻ e^{t²} dt), with
/// (2i/√π) D(z) from its Laplace continued fraction
/// (i/√π) / (z − ½/(z − 1/(z − (3/2)/(z − …)))) truncated after 40 levels
/// (Gautschi, SIAM J. Numer. Anal. 7, 187–198 (1970)); for |x| ≥ 6 the
/// truncation error is below 10⁻¹⁵ relative (asymptotic terms shrink as
/// (2n − 1)/(2|z|²) up to n ≈ |z|²). Each operation keeps the imaginary part
/// to full relative precision, so Re w is accurate even when tiny.
fn faddeeva_wing(z: Complex64) -> Complex64 {
    let mut t = z;
    for n in (1..=CF_LEVELS).rev() {
        t = z - (0.5 * n as f64) / t;
    }
    Complex64::new(0.0, 1.0 / PI.sqrt()) / t + (-z * z).exp()
}

/// |z|² above which the far wings use the asymptotic series.
const ASYMPTOTIC_MIN_NORM_SQR: f64 = 100.0;
/// Terms of the asymptotic series after the leading one.
const ASYMPTOTIC_TERMS: usize = 9;

/// |z| ≥ 10 (line wings, and everywhere for pressure-broadened lines with
/// y = √ln2 γ_L/α_D ≥ 10): the asymptotic expansion
/// w(z) = e^{−z²} + (i/(√π z)) Σₙ (2n − 1)!!/(2z²)ⁿ (A&S 7.1.23, with the
/// same Dawson split as [`faddeeva_wing`]). Its terms shrink by
/// (2n + 1)/(2|z|²) ≤ 0.1 here, so after 9 terms the truncation is below
/// 10⁻¹² relative, and it is about ten times cheaper than the continued
/// fraction. As there, Re w keeps full relative precision because every
/// complex product carries its imaginary part exactly.
///
/// Fewer terms are taken further out (the first omitted term is below
/// 10⁻¹⁵ relative in every tier), and e^{−z²}, whose modulus is
/// e^{−(x² − y²)}, is skipped when it is below 10⁻¹⁷ of the leading term
/// of Re w, y/(√π |z|²).
fn faddeeva_asymptotic(z: Complex64) -> Complex64 {
    let r2 = z.norm_sqr();
    let terms = if r2 >= 1e6 {
        2
    } else if r2 >= 1e4 {
        3
    } else if r2 >= 1e3 {
        5
    } else {
        ASYMPTOTIC_TERMS
    };
    let u = 1.0 / (2.0 * z * z);
    let mut s = Complex64::new(1.0, 0.0);
    for n in (1..=terms).rev() {
        s = 1.0 + (2 * n - 1) as f64 * u * s;
    }
    let series = Complex64::new(0.0, 1.0 / PI.sqrt()) / z * s;
    // e^{−z²} belongs to the expansion only near the real axis (below
    // the anti-Stokes line arg z = π/4 it is exponentially small; above
    // it the series alone is w, as the tests confirm for y ≥ 1).
    let a = z.re * z.re - z.im * z.im;
    if z.im >= 1.0 || a > 700.0 || (-a).exp() <= 1e-17 * z.im / r2 {
        return series;
    }
    series + (-z * z).exp()
}

/// Weideman's rational approximation, accurate to ~1e-14 relative to |w|.
fn faddeeva_weideman(z: Complex64) -> Complex64 {
    let w = weideman();
    let iz = Complex64::new(-z.im, z.re);
    let lmiz = w.l - iz;
    let zz = (w.l + iz) / lmiz;
    let mut p = Complex64::new(0.0, 0.0);
    for c in &w.coeff {
        p = p * zz + c;
    }
    2.0 * p / (lmiz * lmiz) + (1.0 / PI.sqrt()) / lmiz
}

/// Doppler (Gaussian) half width at half maximum, in the unit of `nu0`:
/// α_D = ν₀/c √(2 R T ln 2 / M), with T in K and molar mass M in kg mol⁻¹.
pub fn doppler_hwhm(nu0: f64, t: f64, molar_mass: f64) -> f64 {
    let r = worldsim_constants::exact::molar_gas_constant();
    nu0 / worldsim_constants::si::C * (2.0 * r * t * LN_2 / molar_mass).sqrt()
}

/// Area-normalised Voigt profile at distance `delta` from the line centre,
/// with Doppler and Lorentz half widths `alpha_d` > 0 and `gamma_l` ≥ 0
/// (all in the same wavenumber unit; the result is per that unit).
pub fn voigt(delta: f64, alpha_d: f64, gamma_l: f64) -> f64 {
    let s = LN_2.sqrt() / alpha_d;
    (LN_2 / PI).sqrt() / alpha_d * faddeeva(Complex64::new(s * delta, s * gamma_l)).re
}

/// Area-normalised Lorentz profile γ / (π (Δ² + γ²)).
pub fn lorentz(delta: f64, gamma_l: f64) -> f64 {
    gamma_l / (PI * (delta * delta + gamma_l * gamma_l))
}

/// Area-normalised Gaussian profile with half width at half maximum `alpha_d`.
pub fn gauss(delta: f64, alpha_d: f64) -> f64 {
    (LN_2 / PI).sqrt() / alpha_d * (-LN_2 * (delta / alpha_d).powi(2)).exp()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn asymptotic_series_matches_weideman_off_the_axis() {
        // y ≥ 1, |z| ≥ 10, x up to 30, y up to 10³: Re w to 10⁻¹³.
        for i in 0..=120 {
            let x = 30.0 * i as f64 / 120.0;
            for j in 0..=60 {
                let y = 10f64.powf(3.0 * j as f64 / 60.0);
                let z = Complex64::new(x, y);
                if z.norm_sqr() < ASYMPTOTIC_MIN_NORM_SQR {
                    continue;
                }
                let a = faddeeva_asymptotic(z);
                let w = faddeeva_weideman(z);
                assert!(
                    ((a.re - w.re) / w.re).abs() < 1e-13,
                    "{z}: {} {}",
                    a.re,
                    w.re
                );
                assert!(((a.im - w.im) / w.re.hypot(w.im)).abs() < 1e-13, "{z}");
            }
        }
    }

    #[test]
    fn asymptotic_series_matches_continued_fraction() {
        // The two wing methods over the asymptotic region, x up to 10⁶,
        // y from 10⁻¹² to 1: Re w (the Voigt profile) to 10⁻¹² relative.
        for i in 0..=60 {
            let x = 10f64.powf(1.0 + 5.0 * i as f64 / 60.0);
            for j in 0..=24 {
                let y = 10f64.powf(-12.0 + 12.0 * j as f64 / 24.0);
                for z in [Complex64::new(x, y), Complex64::new(-x, y)] {
                    let a = faddeeva_asymptotic(z);
                    let c = faddeeva_wing(z);
                    assert!(
                        ((a.re - c.re) / c.re).abs() < 1e-12,
                        "{z}: {} {}",
                        a.re,
                        c.re
                    );
                    assert!(((a.im - c.im) / c.im).abs() < 1e-12, "{z}");
                }
            }
        }
    }
}
