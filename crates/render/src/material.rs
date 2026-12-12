//! Surface materials, each defined by measured optical data.

use std::f64::consts::PI;

use crate::math::Vec3;
use crate::optics::{fresnel_conductor, MetalIndex, Water};
use crate::spectrum::Tabulated;
use crate::waves::WaveField;

/// How a surface scatters light.
#[derive(Debug, Clone)]
pub enum Material {
    /// Lambertian reflector with a measured spectral reflectance (e.g. a
    /// ColorChecker patch for a paint).
    Diffuse(Tabulated),
    /// Metal with tabulated optical constants and a GGX (Trowbridge–Reitz)
    /// microfacet roughness α (Walter, Marschner, Li & Torrance,
    /// "Microfacet models for refraction through rough surfaces", EGSR 2007).
    Metal {
        /// Complex refractive index n + i k.
        index: MetalIndex,
        /// GGX roughness α (RMS microfacet slope / √2).
        alpha: f64,
    },
    /// The free surface of a body of liquid water, its mean plane given by
    /// the geometry (normal up) and its slopes by an optional wind-wave
    /// field; the volume below absorbs with water's absorption coefficient.
    Water {
        /// The water's optical properties.
        water: Box<Water>,
        /// Wind waves on the surface (flat if `None`).
        waves: Option<std::sync::Arc<WaveField>>,
        /// River flow from the engine's shallow-water solver: its surface
        /// slope tilts the mean surface (scene x, z = solver x, y). Flat
        /// mean surface where `None` or outside the solver's domain.
        flow: Option<std::sync::Arc<worldsim_fluids::shallow_water::WaterField>>,
    },
    /// A smooth glass pane in front of an unlit interior: Fresnel
    /// reflection with refractive index n(λ); the transmitted light is
    /// absorbed inside (rooms are not modelled).
    Glass(Tabulated),
    /// A surface that absorbs everything (for tests).
    Black,
}

/// GGX normal distribution D(h) for cos θ_h = `c`.
pub fn ggx_d(c: f64, alpha: f64) -> f64 {
    if c <= 0.0 {
        return 0.0;
    }
    let a2 = alpha * alpha;
    let t = c * c * (a2 - 1.0) + 1.0;
    a2 / (PI * t * t)
}

/// Smith masking G₁ for GGX at direction cosine `c`.
pub fn ggx_g1(c: f64, alpha: f64) -> f64 {
    if c <= 0.0 {
        return 0.0;
    }
    let tan2 = (1.0 - c * c) / (c * c);
    2.0 / (1.0 + (1.0 + alpha * alpha * tan2).sqrt())
}

/// Microfacet normal sampled from D(h) cos θ_h (Walter et al. 2007,
/// eq. 35–36), in the local frame (+z = normal).
pub fn ggx_sample(u1: f64, u2: f64, alpha: f64) -> Vec3 {
    let tan2 = alpha * alpha * u1 / (1.0 - u1);
    let cos = 1.0 / (1.0 + tan2).sqrt();
    let sin = (1.0 - cos * cos).max(0.0).sqrt();
    let phi = 2.0 * PI * u2;
    Vec3::new(sin * phi.cos(), sin * phi.sin(), cos)
}

/// Cook–Torrance GGX BRDF value f_r(wi, wo) cos θ_i of a metal, local frame.
pub fn metal_brdf_cos(wi: Vec3, wo: Vec3, alpha: f64, n: f64, k: f64) -> f64 {
    if wi.z <= 0.0 || wo.z <= 0.0 {
        return 0.0;
    }
    let h = (wi + wo).normalize();
    let f = fresnel_conductor(wi.dot(h), n, k);
    f * ggx_d(h.z, alpha) * ggx_g1(wi.z, alpha) * ggx_g1(wo.z, alpha) / (4.0 * wo.z)
}
