//! Solar (shortwave) radiative transfer with multiple scattering: the
//! two-stream approximation and the adding method.
//!
//! **Two-stream equations** (Meador & Weaver, J. Atmos. Sci. 37, 630–643
//! (1980)) for diffuse fluxes F↑, F↓ in a layer of optical depth τ,
//! single-scattering albedo ω and asymmetry parameter g, illuminated by a
//! direct beam whose flux through a horizontal plane is S(τ) = S₀ e^{−τ/μ₀}:
//!
//! ```text
//! dF↑/dτ =  γ₁ F↑ − γ₂ F↓ − ω γ₃ S/μ₀
//! dF↓/dτ =  γ₂ F↑ − γ₁ F↓ + ω γ₄ S/μ₀
//! ```
//!
//! with the "practical improved flux method" coefficients of Zdunkowski,
//! Welch & Korb, Beitr. Phys. Atmos. 53, 147–166 (1980), which is exact for
//! isotropic diffuse radiance and has the smallest errors among the classical
//! two-stream closures for absorbing and scattering layers (King &
//! Harshvardhan, J. Atmos. Sci. 43, 784–801 (1986)); it is the closure used
//! by ECMWF's ecRad (Hogan & Bozzo, JAMES 10, 1990 (2018)):
//!
//! ```text
//! γ₁ = 2 − ω (5 + 3g)/4,  γ₂ = 3ω (1 − g)/4,  γ₃ = (2 − 3g μ₀)/4,  γ₄ = 1 − γ₃.
//! ```
//!
//! The diffuse reflectance and transmittance of a homogeneous layer are
//! Meador & Weaver eqs. 25–26 with k = √(γ₁² − γ₂²):
//!
//! ```text
//! R = γ₂ (1 − e^{−2kτ}) / (k + γ₁ + (k − γ₁) e^{−2kτ}),
//! T = 2k e^{−kτ}        / (k + γ₁ + (k − γ₁) e^{−2kτ}).
//! ```
//!
//! The response to the direct beam is built here from the particular
//! solution F↑ = A e^{−τ/μ₀}, F↓ = B e^{−τ/μ₀} plus the homogeneous solution
//! that cancels its boundary values, which the diffuse R and T give exactly:
//!
//! ```text
//! R_dir = A − R B − T A e^{−τ/μ₀},    T_dir = B e^{−τ/μ₀} − T B − R A e^{−τ/μ₀}.
//! ```
//!
//! **Delta scaling** (Joseph, Wiscombe & Weinman, J. Atmos. Sci. 33,
//! 2452–2459 (1976)): the forward peak of the phase function, fraction
//! f = g², is treated as unscattered: τ' = (1 − ωf)τ, ω' = (1 − f)ω/(1 − ωf),
//! g' = (g − f)/(1 − f). Rayleigh scattering has g = 0 and is unchanged.
//!
//! **Adding** (e.g. Shonk & Hogan, J. Climate 21, 2352 (2008), §2): the
//! albedo of the atmosphere below each half level is accumulated upward from
//! the surface, then fluxes are found downward, which handles any number of
//! layers exactly within the two-stream model.
//!
//! Model card: `docs/models/radiative-transfer.md`.

/// Optical properties of a layer after optional delta scaling.
#[inline]
pub fn delta_scale(tau: f64, ssa: f64, g: f64) -> (f64, f64, f64) {
    let f = g * g;
    let wf = ssa * f;
    let tau_s = (1.0 - wf) * tau;
    let ssa_s = if wf < 1.0 {
        (1.0 - f) * ssa / (1.0 - wf)
    } else {
        ssa
    };
    let g_s = if f < 1.0 { (g - f) / (1.0 - f) } else { 0.0 };
    (tau_s, ssa_s, g_s)
}

/// Reflection and transmission of one homogeneous layer.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct LayerResponse {
    /// Diffuse reflectance R.
    pub r_dif: f64,
    /// Diffuse transmittance T.
    pub t_dif: f64,
    /// Diffuse reflectance to the direct beam (per unit horizontal direct flux in).
    pub r_dir: f64,
    /// Diffuse transmittance to the direct beam (scattered, leaving the bottom).
    pub t_dir_dif: f64,
    /// Direct-beam transmittance e^{−τ/μ₀}.
    pub t_dir_dir: f64,
}

/// Two-stream response of a layer (PIFM coefficients), `mu0` > 0.
pub fn layer_response(tau: f64, ssa: f64, g: f64, mu0: f64) -> LayerResponse {
    let gamma1 = 2.0 - ssa * (1.25 + 0.75 * g);
    let gamma2 = 0.75 * ssa * (1.0 - g);
    let gamma3 = 0.5 - 0.75 * g * mu0;
    let gamma4 = 1.0 - gamma3;
    // k² = (γ₁ − γ₂)(γ₁ + γ₂) with γ₁ − γ₂ = 2(1 − ω) written out, so k is
    // exactly 0 for conservative scattering instead of a rounding residue.
    let k = (2.0 * (1.0 - ssa) * (gamma1 + gamma2)).max(0.0).sqrt();
    let t_dir_dir = (-tau / mu0).exp();
    // Meador & Weaver eqs. 25–26 with the denominator rearranged as
    // k(1 + e²) + γ₁(1 − e²) and 1 − e² = −expm1(−2kτ): free of cancellation
    // as k → 0, where R → γ₂τ/(1 + γ₁τ) and T → 1/(1 + γ₁τ).
    let (r_dif, t_dif) = if k * tau > 1e-12 {
        let e = (-k * tau).exp();
        let one_minus_e2 = -(-2.0 * k * tau).exp_m1();
        let denom = k * (1.0 + e * e) + gamma1 * one_minus_e2;
        (gamma2 * one_minus_e2 / denom, 2.0 * k * e / denom)
    } else {
        (
            gamma2 * tau / (1.0 + gamma1 * tau),
            1.0 / (1.0 + gamma1 * tau),
        )
    };
    if ssa == 0.0 {
        return LayerResponse {
            r_dif,
            t_dif,
            r_dir: 0.0,
            t_dir_dif: 0.0,
            t_dir_dir,
        };
    }
    // Particular solution (γ₁ + 1/μ₀) A − γ₂ B = ω γ₃/μ₀ ;  γ₂ A − (γ₁ − 1/μ₀) B = −ω γ₄/μ₀.
    // Determinant 1/μ₀² − k²: when k μ₀ = 1 the particular solution is
    // resonant; nudge μ₀ by a relative 1e-9 (a flux change ≲ 1e-9).
    let mut m = mu0;
    if ((k * m) - 1.0).abs() < 1e-9 {
        m *= 1.0 + 1e-9 * if k * m > 1.0 { 1.0 } else { -1.0 };
    }
    let inv = 1.0 / m;
    let det = -(gamma1 + inv) * (gamma1 - inv) + gamma2 * gamma2;
    let rhs1 = ssa * gamma3 * inv;
    let rhs2 = -ssa * gamma4 * inv;
    let a = (rhs1 * -(gamma1 - inv) - (-gamma2) * rhs2) / det;
    let b = ((gamma1 + inv) * rhs2 - gamma2 * rhs1) / det;
    let d = (-tau / m).exp();
    LayerResponse {
        r_dif,
        t_dif,
        r_dir: a - r_dif * b - t_dif * a * d,
        t_dir_dif: b * d - t_dif * b - r_dif * a * d,
        t_dir_dir,
    }
}

/// Fluxes for one spectral interval by the adding method.
///
/// `layers` (K) are the layer responses top to bottom; `direct_top` the
/// direct flux through a horizontal plane at the top (S₀ μ₀); `albedo_dir`
/// and `albedo_dif` the surface albedos. Fluxes (K+1) are *added* to.
/// `alb_dif` and `alb_dir` are K+1 scratch arrays.
#[allow(clippy::too_many_arguments)]
pub fn adding(
    layers: &[LayerResponse],
    direct_top: f64,
    albedo_dir: f64,
    albedo_dif: f64,
    flux_up: &mut [f64],
    flux_dn: &mut [f64],
    flux_dn_direct: &mut [f64],
    alb_dif: &mut [f64],
    alb_dir: &mut [f64],
) {
    let nk = layers.len();
    alb_dif[nk] = albedo_dif;
    alb_dir[nk] = albedo_dir;
    for k in (0..nk).rev() {
        let l = &layers[k];
        let factor = 1.0 / (1.0 - alb_dif[k + 1] * l.r_dif);
        alb_dif[k] = l.r_dif + l.t_dif * l.t_dif * alb_dif[k + 1] * factor;
        alb_dir[k] = l.r_dir
            + (l.t_dir_dir * alb_dir[k + 1] + l.t_dir_dif * alb_dif[k + 1]) * l.t_dif * factor;
    }
    let mut s = direct_top;
    let mut v = 0.0; // diffuse downward
    flux_dn_direct[0] += s;
    flux_dn[0] += s;
    flux_up[0] += alb_dir[0] * s;
    for k in 0..nk {
        let l = &layers[k];
        let s_next = s * l.t_dir_dir;
        let v_next = (l.t_dif * v + l.t_dir_dif * s + l.r_dif * alb_dir[k + 1] * s_next)
            / (1.0 - l.r_dif * alb_dif[k + 1]);
        let u_next = alb_dif[k + 1] * v_next + alb_dir[k + 1] * s_next;
        flux_dn_direct[k + 1] += s_next;
        flux_dn[k + 1] += s_next + v_next;
        flux_up[k + 1] += u_next;
        s = s_next;
        v = v_next;
    }
}
