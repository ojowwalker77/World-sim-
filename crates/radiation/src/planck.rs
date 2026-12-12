//! Thermal emission of a black body: Planck's law and its band integrals.
//!
//! Spectral radiance per unit wavenumber ν̃ (m⁻¹):
//!
//! ```text
//! B_ν̃(T) = 2 h c² ν̃³ / (exp(c₂ ν̃ / T) − 1)        W m⁻² sr⁻¹ / m⁻¹
//! ```
//!
//! per unit wavelength λ (m):
//!
//! ```text
//! B_λ(T) = 2 h c² λ⁻⁵ / (exp(c₂ / (λ T)) − 1)      W m⁻² sr⁻¹ / m
//! ```
//!
//! with h, c and k the SI defining constants and c₂ = hc/k the second
//! radiation constant (all from `worldsim-constants`, CODATA 2022). The
//! radiance integrated over a wavenumber band is
//!
//! ```text
//! ∫_{ν̃₁}^{ν̃₂} B_ν̃ dν̃ = (2 k⁴ T⁴ / (h³ c²)) [G(x₁) − G(x₂)],  x = c₂ ν̃ / T,
//! G(x) = ∫_x^∞ t³ / (eᵗ − 1) dt,
//! ```
//!
//! and G(0) = π⁴/15 gives the Stefan–Boltzmann law, π∫B dν̃ = σT⁴.
//! G is evaluated with the exponential series of Widger & Woodall,
//! Bull. Am. Meteorol. Soc. 57, 1217–1219 (1976):
//! G(x) = Σₙ e^{−nx} (x³/n + 3x²/n² + 6x/n³ + 6/n⁴), and, for small x, by
//! the complement G(x) = π⁴/15 − ∫₀ˣ t³/(eᵗ−1) dt, whose integrand is
//! expanded in Bernoulli numbers, t/(eᵗ−1) = Σ B_m t^m / m!
//! (Abramowitz & Stegun 23.1.1), convergent for |t| < 2π.
//!
//! Model card: `docs/models/radiative-transfer.md`.

use std::f64::consts::PI;
use worldsim_constants::{exact, si};
use worldsim_units::prelude::*;
use worldsim_units::si::{
    heat_flux_density::watt_per_square_meter, reciprocal_length::reciprocal_meter,
    thermodynamic_temperature::kelvin,
};

/// G(0) = ∫₀^∞ t³/(eᵗ−1) dt = π⁴/15 = Γ(4) ζ(4).
pub const G_ZERO: f64 = PI * PI * PI * PI / 15.0;

/// Spectral radiance per unit wavenumber, W m⁻² sr⁻¹ per m⁻¹
/// (wavenumber `nu` in m⁻¹, temperature `t` in K).
pub fn radiance_wavenumber(nu: f64, t: f64) -> f64 {
    let x = exact::second_radiation_constant() * nu / t;
    2.0 * si::H * si::C * si::C * nu * nu * nu / x.exp_m1()
}

/// Spectral radiance per unit wavelength, W m⁻² sr⁻¹ per m
/// (wavelength `lambda` in m, temperature `t` in K).
pub fn radiance_wavelength(lambda: f64, t: f64) -> f64 {
    let x = exact::second_radiation_constant() / (lambda * t);
    2.0 * si::H * si::C * si::C / lambda.powi(5) / x.exp_m1()
}

/// Bernoulli numbers B₀ … B₃₀ (odd ones beyond B₁ vanish), exact rationals
/// from Abramowitz & Stegun Table 23.2.
const BERNOULLI_EVEN: [f64; 16] = [
    1.0,
    1.0 / 6.0,
    -1.0 / 30.0,
    1.0 / 42.0,
    -1.0 / 30.0,
    5.0 / 66.0,
    -691.0 / 2730.0,
    7.0 / 6.0,
    -3617.0 / 510.0,
    43867.0 / 798.0,
    -174611.0 / 330.0,
    854513.0 / 138.0,
    -236364091.0 / 2730.0,
    8553103.0 / 6.0,
    -23749461029.0 / 870.0,
    8615841276005.0 / 14322.0,
];

/// ∫₀ˣ t³/(eᵗ−1) dt by the Bernoulli expansion (|x| < 2π; used for x ≤ 2).
fn lower_integral_series(x: f64) -> f64 {
    // t³ · t/(eᵗ−1) / t = Σ B_m t^{m+2}/m!  ⇒ ∫₀ˣ = Σ B_m x^{m+3} / (m! (m+3)).
    // m = 0 and m = 1 (B₁ = −1/2) first, then even m ≥ 2.
    let x3 = x * x * x;
    let mut sum = x3 / 3.0 - 0.5 * x3 * x / 4.0;
    let mut fact = 1.0; // m!
    let mut pow = x3; // x^{m+3} / x^3 · x^3
    for (j, b) in BERNOULLI_EVEN.iter().enumerate().skip(1) {
        let m = 2 * j;
        fact *= ((m - 1) * m) as f64;
        pow = if j == 1 { x3 * x * x } else { pow * x * x };
        sum += b * pow / (fact * (m + 3) as f64);
    }
    sum
}

/// G(x) = ∫ₓ^∞ t³/(eᵗ−1) dt for x ≥ 0 (dimensionless).
pub fn planck_tail(x: f64) -> f64 {
    assert!(x >= 0.0, "planck_tail needs x ≥ 0, got {x}");
    if x <= 2.0 {
        return G_ZERO - lower_integral_series(x);
    }
    // Widger & Woodall (1976) series; terms fall like e^{−nx}.
    let n_max = (2.0 + 40.0 / x) as usize;
    let mut sum = 0.0;
    for n in (1..=n_max).rev() {
        let nf = n as f64;
        let t = 1.0 / nf;
        sum += (-nf * x).exp()
            * (x * x * x * t + 3.0 * x * x * t * t + 6.0 * x * t * t * t + 6.0 * t * t * t * t);
    }
    sum
}

/// Radiance integrated over the wavenumber band [ν̃₁, ν̃₂] (m⁻¹),
/// W m⁻² sr⁻¹. Exact up to the series truncation (≲ 1e-15 relative).
pub fn band_radiance(nu1: f64, nu2: f64, t: f64) -> f64 {
    assert!(nu2 >= nu1 && nu1 >= 0.0, "band must satisfy 0 ≤ ν̃₁ ≤ ν̃₂");
    let c2 = exact::second_radiation_constant();
    let k = si::K;
    let scale = 2.0 * k.powi(4) * t.powi(4) / (si::H.powi(3) * si::C * si::C);
    if nu2.is_infinite() {
        return scale * planck_tail(c2 * nu1 / t);
    }
    scale * (planck_tail(c2 * nu1 / t) - planck_tail(c2 * nu2 / t))
}

/// Fraction of the total black-body emission at temperature `t` that lies
/// in the band [ν̃₁, ν̃₂] (m⁻¹).
pub fn band_fraction(nu1: f64, nu2: f64, t: f64) -> f64 {
    let c2 = exact::second_radiation_constant();
    let hi = if nu2.is_infinite() {
        0.0
    } else {
        planck_tail(c2 * nu2 / t)
    };
    (planck_tail(c2 * nu1 / t) - hi) / G_ZERO
}

/// Hemispheric flux πB integrated over a wavenumber band, typed.
pub fn band_flux(
    nu1: ReciprocalLength,
    nu2: ReciprocalLength,
    t: ThermodynamicTemperature,
) -> HeatFluxDensity {
    HeatFluxDensity::new::<watt_per_square_meter>(
        PI * band_radiance(
            nu1.get::<reciprocal_meter>(),
            nu2.get::<reciprocal_meter>(),
            t.get::<kelvin>(),
        ),
    )
}

/// Total hemispheric emission of a black body, σT⁴.
pub fn black_body_flux(t: ThermodynamicTemperature) -> HeatFluxDensity {
    HeatFluxDensity::new::<watt_per_square_meter>(
        exact::stefan_boltzmann() * t.get::<kelvin>().powi(4),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Composite Gauss–Legendre reference for ∫ₐᵇ t³/(eᵗ−1) dt (independent
    /// of both series).
    fn quad(a: f64, b: f64) -> f64 {
        let (x, w) = crate::quadrature::gauss_legendre_unit(20);
        let n = 400;
        let h = (b - a) / n as f64;
        let mut s = 0.0;
        for i in 0..n {
            for (xi, wi) in x.iter().zip(&w) {
                let t = a + h * (i as f64 + xi);
                s += wi * h * t * t * t / t.exp_m1();
            }
        }
        s
    }

    #[test]
    fn series_agree_at_crossover_and_with_quadrature() {
        for &x in &[0.01, 0.3, 1.0, 1.9, 2.0, 2.1, 5.0, 12.0] {
            let reference = quad(x, 60.0) + 60f64.powi(3) * (-60f64).exp(); // tail beyond 60 ≈ 1e-21
            let g = planck_tail(x);
            assert!(
                (g - reference).abs() < 1e-13 * G_ZERO,
                "x={x}: {g} vs {reference}"
            );
        }
        // Both branches evaluated at the same x agree.
        let x = 2.0;
        let mut ww = 0.0;
        for n in 1..200 {
            let nf = n as f64;
            ww += (-nf * x).exp()
                * (x.powi(3) / nf
                    + 3.0 * x * x / nf.powi(2)
                    + 6.0 * x / nf.powi(3)
                    + 6.0 / nf.powi(4));
        }
        assert!((ww - (G_ZERO - lower_integral_series(x))).abs() < 1e-14);
    }
}
