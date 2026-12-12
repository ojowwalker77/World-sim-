//! Thermal (longwave) radiative transfer in a non-scattering plane-parallel
//! atmosphere.
//!
//! For clear sky in the thermal infrared, molecular scattering is negligible
//! (Rayleigh cross sections fall as λ⁻⁴ and are ~10⁻⁶ of absorption there;
//! Liou, *An Introduction to Atmospheric Radiation*, 2nd ed. (2002), §4.1).
//! The radiance along a direction with zenith cosine μ then obeys
//!
//! ```text
//! μ dI/dτ = I − B(τ)          (upward,   τ increasing downward)
//! −μ dI/dτ = I − B(τ)         (downward)
//! ```
//!
//! Within each layer the Planck source is taken piecewise linear in optical
//! depth through three values: the half-level source at the top, the layer
//! source B(T_layer) at the optical midpoint, and the half-level source at
//! the bottom (the "linear-in-τ" idea of Wiscombe, JQSRT 16, 637 (1976) and
//! Clough, Iacono & Moncet, J. Geophys. Res. 97, 15761 (1992), applied to
//! each half layer). Using the layer temperature itself matters: if only
//! half-level sources were used, a layer's own temperature would enter its
//! heating only through interpolation to its faces, leaving a
//! two-grid-interval mode with almost no radiative damping. For a source
//! linear in τ across a slant path t = Δτ/μ the transfer has the exact solution
//!
//! ```text
//! I_out = I_in e^{−t} + B_out (1 − f) + B_in (f − e^{−t}),   f = (1 − e^{−t}) / t,
//! ```
//!
//! with B_in and B_out the source at the entry and exit faces. The flux is
//! F = 2π ∫₀¹ I(μ) μ dμ, evaluated with Gauss–Legendre quadrature in μ on
//! [0, 1]. Unlike the single "diffusivity factor" 1.66 used by many climate
//! models (Elsasser 1942), the quadrature converges to the exact angular
//! integral (for an isothermal layer, to the exponential integral 2E₃(τ))
//! as the number of angles grows; see the model card for the error at the
//! default three angles.
//!
//! The surface emits ε B_s and reflects the downward flux Lambertianly with
//! reflectance 1 − ε (Kirchhoff's law for an opaque grey surface).
//!
//! Model card: `docs/models/radiative-transfer.md`.

use crate::quadrature::gauss_legendre_unit;
use std::f64::consts::PI;

/// Fractions (1 − f) and (f − e^{−t}) of the exit and entry source
/// that a layer of slant optical depth `t` contributes, and e^{−t}.
/// Series for small t avoid cancellation.
#[inline]
pub(crate) fn linear_source_weights(t: f64) -> (f64, f64, f64) {
    let e = (-t).exp();
    if t < 0.1 {
        // 1 − f = Σ (−1)^{n+1} tⁿ/(n+1)!,   f − e^{−t} = Σ (−1)^{n+1} n tⁿ/(n+1)!
        let mut w_out = 0.0;
        let mut w_in = 0.0;
        let mut tn = 1.0;
        let mut fact = 1.0; // (n+1)!
        for n in 1..=9 {
            tn *= t;
            fact *= (n + 1) as f64;
            let sign = if n % 2 == 1 { 1.0 } else { -1.0 };
            w_out += sign * tn / fact;
            w_in += sign * n as f64 * tn / fact;
        }
        (w_out, w_in, e)
    } else {
        let f = -(-t).exp_m1() / t;
        (1.0 - f, f - e, e)
    }
}

/// Angular quadrature for hemispheric flux integrals.
#[derive(Debug, Clone)]
pub struct AngularQuadrature {
    mu: Vec<f64>,
    /// 2π w_i μ_i, so that F = Σ weight_i I_i.
    weight: Vec<f64>,
}

impl AngularQuadrature {
    /// Gauss–Legendre rule with `n` zenith cosines on (0, 1).
    pub fn gauss(n: usize) -> Self {
        let (mu, w) = gauss_legendre_unit(n);
        let weight = mu.iter().zip(&w).map(|(m, wi)| 2.0 * PI * wi * m).collect();
        Self { mu, weight }
    }

    /// One angle at μ = 1/`d` (diffusivity factor `d`, e.g. 1.66), with
    /// weight π so that F = π I.
    pub fn diffusivity(d: f64) -> Self {
        Self {
            mu: vec![1.0 / d],
            weight: vec![PI],
        }
    }

    /// Number of angles.
    pub fn len(&self) -> usize {
        self.mu.len()
    }

    /// True if there are no angles.
    pub fn is_empty(&self) -> bool {
        self.mu.is_empty()
    }

    /// Zenith cosines.
    pub fn mu(&self) -> &[f64] {
        &self.mu
    }

    /// Flux weights 2π wᵢ μᵢ (F = Σ weightᵢ Iᵢ).
    pub fn weight(&self) -> &[f64] {
        &self.weight
    }
}

impl Default for AngularQuadrature {
    /// Three Gauss angles: the emission of an isothermal layer is within
    /// 2.5·10⁻³ πB of the exact πB(1 − 2E₃(τ)) for every τ (see tests;
    /// the single 1.66 diffusivity angle is off by up to 2.9·10⁻²).
    fn default() -> Self {
        Self::gauss(3)
    }
}

/// Upward and downward thermal fluxes for one spectral interval.
///
/// - `tau[k]`: absorption optical depth of layer k (top to bottom), K layers;
/// - `b_layer[k]`: Planck radiance (band-integrated, W m⁻² sr⁻¹) of layer
///   k's temperature, placed at the layer's optical midpoint, K values;
/// - `b_half[k]`: Planck radiance at half level k, K+1 values, k = 0 at
///   the top;
/// - `b_surface`: Planck radiance of the surface; `emissivity` its
///   emissivity;
/// - `radiance_top`: isotropic downward radiance incident at the top
///   (0 for space);
/// - `flux_up`, `flux_dn` (K+1): fluxes in W m⁻², *added* to on return;
/// - `scratch` (K+1): work array.
#[allow(clippy::too_many_arguments)]
pub fn fluxes_no_scattering(
    quad: &AngularQuadrature,
    tau: &[f64],
    b_layer: &[f64],
    b_half: &[f64],
    b_surface: f64,
    emissivity: f64,
    radiance_top: f64,
    flux_up: &mut [f64],
    flux_dn: &mut [f64],
    scratch: &mut [f64],
) {
    let nk = tau.len();
    assert_eq!(b_half.len(), nk + 1);
    assert_eq!(b_layer.len(), nk);
    assert!(flux_up.len() == nk + 1 && flux_dn.len() == nk + 1 && scratch.len() == nk + 1);
    // Downward sweep, storing each angle's radiance; the surface needs the
    // total downward flux before any upward sweep, so do all downward first.
    let mut dn_surface = 0.0;
    for (&mu, &w) in quad.mu.iter().zip(&quad.weight) {
        let mut i = radiance_top;
        flux_dn[0] += w * i;
        for k in 0..nk {
            let (w_out, w_in, e) = linear_source_weights(0.5 * tau[k] / mu);
            i = i * e + b_layer[k] * w_out + b_half[k] * w_in;
            i = i * e + b_half[k + 1] * w_out + b_layer[k] * w_in;
            flux_dn[k + 1] += w * i;
        }
        dn_surface += w * i;
    }
    let i_surface = emissivity * b_surface + (1.0 - emissivity) * dn_surface / PI;
    for (&mu, &w) in quad.mu.iter().zip(&quad.weight) {
        let mut i = i_surface;
        scratch[nk] = i;
        for k in (0..nk).rev() {
            let (w_out, w_in, e) = linear_source_weights(0.5 * tau[k] / mu);
            i = i * e + b_layer[k] * w_out + b_half[k + 1] * w_in;
            i = i * e + b_half[k] * w_out + b_layer[k] * w_in;
            scratch[k] = i;
        }
        for k in 0..=nk {
            flux_up[k] += w * scratch[k];
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn source_weights_continuous_across_series_switch() {
        for &t in &[0.0999999, 0.1, 0.1000001] {
            let (a, b, _) = linear_source_weights(t);
            let f = -(-t).exp_m1() / t;
            assert!((a - (1.0 - f)).abs() < 1e-15);
            assert!((b - (f - (-t).exp())).abs() < 1e-15);
        }
    }
}
