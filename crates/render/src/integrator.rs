//! Spectral path tracing with hero-wavelength sampling.
//!
//! Each camera path carries four wavelengths (Wilkie, Nawaz, Droske, Weidlich
//! & Hanika, "Hero wavelength spectral sampling", Comput. Graph. Forum
//! 33(4), 123 (2014)): a uniformly drawn hero λ and three rotations of it
//! across [380, 720] nm. The estimator of the pixel's tristimulus value is
//! (Δλ / 4) Σ_j L(λ_j) (x̄, ȳ, z̄)(λ_j). The light transport equation is solved
//! by Monte Carlo path tracing (Kajiya, "The rendering equation",
//! SIGGRAPH 1986) with next-event estimation toward the Sun and unbiased
//! Russian roulette.

use crate::camera::ThinLens;
use crate::geometry::Bvh;
use crate::material::{ggx_g1, ggx_sample, metal_brdf_cos, Material};
use crate::math::{cosine_hemisphere, Frame, Ray, Rng, Vec3};
use crate::optics::fresnel_dielectric;
use crate::sky::Sky;
use crate::spectrum::{cie1931, LAMBDA_MAX, LAMBDA_MIN};

/// Wavelengths per path.
pub const HERO: usize = 4;

/// What surrounds the scene.
#[derive(Debug, Clone)]
pub enum Environment {
    /// The engine's sky: sunlight and single-scattered skylight.
    Sky(Box<Sky>),
    /// Uniform radiance (W m⁻² sr⁻¹ nm⁻¹) from every direction, no Sun
    /// (used for the furnace test).
    Uniform(f64),
}

/// A scene ready to render.
#[derive(Debug, Clone)]
pub struct Scene {
    /// Geometry.
    pub bvh: Bvh,
    /// Materials, indexed by triangle material ids.
    pub materials: Vec<Material>,
    /// Surroundings.
    pub environment: Environment,
}

/// Offset to leave a surface without self-intersection, m (scenes are
/// modelled at full scale with features ≥ 0.1 m).
const EPS: f64 = 1e-4;
const MAX_DEPTH: usize = 64;

fn sky_radiance(env: &Environment, d: Vec3, l: f64, with_sun: bool) -> f64 {
    match env {
        Environment::Uniform(v) => *v,
        Environment::Sky(sky) => {
            let mut v = sky.radiance(d, l);
            if with_sun && sky.in_sun(d) {
                v += sky.sun_radiance.at(l);
            }
            v
        }
    }
}

/// Uniform direction within the cone of half-angle cosine `cos_max` around `axis`.
fn sample_cone(axis: Vec3, cos_max: f64, u1: f64, u2: f64) -> Vec3 {
    let c = 1.0 - u1 * (1.0 - cos_max);
    let s = (1.0 - c * c).max(0.0).sqrt();
    let phi = std::f64::consts::TAU * u2;
    Frame::new(axis).to_world(Vec3::new(s * phi.cos(), s * phi.sin(), c))
}

impl Scene {
    /// Radiance L(λ_j) (W m⁻² sr⁻¹ nm⁻¹) arriving along `ray` at the four
    /// wavelengths `lambdas`; entries may be zero after a dispersive event.
    pub fn radiance(&self, mut ray: Ray, lambdas: [f64; HERO], rng: &mut Rng) -> [f64; HERO] {
        let mut beta = [1.0; HERO];
        let mut out = [0.0; HERO];
        let mut sun_on_miss = true;
        let mut in_water: Option<usize> = None; // material id of the water body
        let mut collapsed = false; // only the hero wavelength is still carried
        for depth in 0..MAX_DEPTH {
            let Some(hit) = self.bvh.intersect(&ray, EPS, f64::INFINITY) else {
                for j in 0..HERO {
                    if beta[j] != 0.0 {
                        out[j] += beta[j]
                            * sky_radiance(&self.environment, ray.dir, lambdas[j], sun_on_miss);
                    }
                }
                break;
            };
            let tri = &self.bvh.triangles[hit.triangle];
            let p = ray.origin + ray.dir * hit.t;
            if let Some(w) = in_water {
                if let Material::Water { water, .. } = &self.materials[w] {
                    for j in 0..HERO {
                        beta[j] *= (-water.absorption.at(lambdas[j]) * hit.t).exp();
                    }
                }
            }
            let ng = tri.normal;
            let n = if ng.dot(ray.dir) < 0.0 { ng } else { -ng };
            match &self.materials[tri.material as usize] {
                Material::Black => break,
                Material::Diffuse(albedo) => {
                    let a: [f64; HERO] = lambdas.map(|l| albedo.at(l));
                    self.sun_nee(p, n, in_water, &lambdas, rng, |wi| {
                        let c = wi.dot(n);
                        (c > 0.0).then(|| a.map(|x| x * c / std::f64::consts::PI))
                    })
                    .iter()
                    .enumerate()
                    .for_each(|(j, v)| out[j] += beta[j] * v);
                    let d = Frame::new(n).to_world(cosine_hemisphere(rng.uniform(), rng.uniform()));
                    for j in 0..HERO {
                        beta[j] *= a[j];
                    }
                    ray = Ray {
                        origin: p + n * EPS,
                        dir: d,
                    };
                    sun_on_miss = false;
                }
                Material::Metal { index, alpha } => {
                    let frame = Frame::new(n);
                    let wo = frame.to_local(-ray.dir);
                    let nk: [(f64, f64); HERO] = lambdas.map(|l| index.at(l));
                    let alpha = *alpha;
                    self.sun_nee(p, n, in_water, &lambdas, rng, |wi| {
                        let wl = frame.to_local(wi);
                        (wl.z > 0.0)
                            .then(|| nk.map(|(nn, kk)| metal_brdf_cos(wl, wo, alpha, nn, kk)))
                    })
                    .iter()
                    .enumerate()
                    .for_each(|(j, v)| out[j] += beta[j] * v);
                    let h = ggx_sample(rng.uniform(), rng.uniform(), alpha);
                    let wi = (-wo).reflect(h);
                    if wi.z <= 0.0 || wo.z <= 0.0 {
                        break;
                    }
                    // Weight f cos / pdf = F G₁(i) G₁(o) |o·h| / (cos_o cos_h).
                    let oh = wo.dot(h);
                    let g = ggx_g1(wi.z, alpha) * ggx_g1(wo.z, alpha) * oh / (wo.z * h.z);
                    for j in 0..HERO {
                        beta[j] *= crate::optics::fresnel_conductor(oh, nk[j].0, nk[j].1) * g;
                    }
                    ray = Ray {
                        origin: p + n * EPS,
                        dir: frame.to_world(wi),
                    };
                    sun_on_miss = false;
                }
                Material::Glass(index) => {
                    let cos_i = ray.dir.dot(n).abs();
                    for j in 0..HERO {
                        beta[j] *= fresnel_dielectric(cos_i, 1.0, index.at(lambdas[j]));
                    }
                    ray = Ray {
                        origin: p + n * EPS,
                        dir: ray.dir.reflect(n),
                    };
                }
                Material::Water { water, waves, flow } => {
                    // Mean surface: geometric normal (up), tilted by the
                    // river's surface slope ∇η from the flow solver. Facet
                    // normal: the wave slopes added to it (the surface is
                    // η + ζ, so its slopes add).
                    let entering = ray.dir.dot(ng) < 0.0;
                    let up = if entering { ng } else { -ng };
                    let (mut sx, mut sz) = (0.0, 0.0);
                    if let Some(s) = flow.as_ref().and_then(|f| f.sample(p.x, p.z)) {
                        if s.wet {
                            (sx, sz) = (s.surface_gradient[0], s.surface_gradient[1]);
                        }
                    }
                    let mean_slopes = (sx, sz);
                    if let Some(w) = waves {
                        let (wx, wz) = w.slope_sample(p.x, p.z, rng);
                        sx += wx;
                        sz += wz;
                    }
                    let mut m = if waves.is_some() || mean_slopes != (0.0, 0.0) {
                        let f = Vec3::new(-sx, 1.0, -sz).normalize();
                        if ng.y >= 0.0 {
                            f
                        } else {
                            -f
                        }
                    } else {
                        ng
                    };
                    if !entering {
                        m = -m;
                    }
                    // A facet turned away from the ray is hidden behind its
                    // neighbours: fall back to the mean surface.
                    if ray.dir.dot(m) >= 0.0 {
                        m = up;
                    }
                    let cos_i = -ray.dir.dot(m);
                    let eta: [f64; HERO] = lambdas.map(|l| water.refractive_index.at(l));
                    let f = |j: usize| {
                        if entering {
                            fresnel_dielectric(cos_i, 1.0, eta[j])
                        } else {
                            fresnel_dielectric(cos_i, eta[j], 1.0)
                        }
                    };
                    let fr: [f64; HERO] = [f(0), f(1), f(2), f(3)];
                    // Leaving direction pushed back to the right side of the
                    // mean plane: a ray a facet sends into the surface
                    // meets it again; it is mirrored in the mean plane
                    // (second reflection at near-grazing incidence).
                    let keep_side = |d: Vec3, side: Vec3| {
                        if d.dot(side) > 0.0 {
                            d
                        } else {
                            (d - side * (2.0 * d.dot(side))).normalize()
                        }
                    };
                    if rng.uniform() < fr[0] {
                        for j in 0..HERO {
                            beta[j] *= fr[j] / fr[0];
                        }
                        let dir = keep_side(ray.dir.reflect(m), up);
                        ray = Ray {
                            origin: p + up * EPS,
                            dir,
                        };
                    } else {
                        // Refraction disperses: keep the hero wavelength only.
                        let (n1, n2) = if entering {
                            (1.0, eta[0])
                        } else {
                            (eta[0], 1.0)
                        };
                        let r = n1 / n2;
                        let sin2_t = r * r * (1.0 - cos_i * cos_i);
                        let cos_t = (1.0 - sin2_t).sqrt();
                        let dir =
                            keep_side((ray.dir * r + m * (r * cos_i - cos_t)).normalize(), -up);
                        beta[0] *= r * r;
                        if !collapsed {
                            beta[0] *= HERO as f64;
                            beta.iter_mut().skip(1).for_each(|b| *b = 0.0);
                            collapsed = true;
                        }
                        ray = Ray {
                            origin: p - up * EPS,
                            dir,
                        };
                        in_water = if entering {
                            Some(tri.material as usize)
                        } else {
                            None
                        };
                    }
                }
            }
            // Russian roulette (unbiased) after a few bounces.
            if depth >= 3 {
                let m = beta.iter().cloned().fold(0.0, f64::max);
                let q = m.min(0.95);
                if q <= 0.0 || rng.uniform() >= q {
                    break;
                }
                beta.iter_mut().for_each(|b| *b /= q);
            }
            if beta.iter().all(|&b| b == 0.0) {
                break;
            }
        }
        out
    }

    /// Next-event estimate of direct sunlight at `p` with shading normal
    /// `n`: Σ over the Sun of f_r cos / pdf times the Sun's radiance.
    /// `brdf_cos(wi)` returns f_r cos θ_i at the four wavelengths. Inside
    /// water the sunlight arrives refracted through the flat free surface.
    fn sun_nee(
        &self,
        p: Vec3,
        n: Vec3,
        in_water: Option<usize>,
        lambdas: &[f64; HERO],
        rng: &mut Rng,
        brdf_cos: impl Fn(Vec3) -> Option<[f64; HERO]>,
    ) -> [f64; HERO] {
        let (u1, u2) = (rng.uniform(), rng.uniform());
        let Environment::Sky(sky) = &self.environment else {
            return [0.0; HERO];
        };
        let origin = p + n * EPS;
        match in_water {
            None => {
                let wi = sample_cone(sky.sun_dir, sky.sun_cos_radius, u1, u2);
                let Some(f) = brdf_cos(wi) else {
                    return [0.0; HERO];
                };
                if self
                    .bvh
                    .occluded(&Ray { origin, dir: wi }, EPS, f64::INFINITY)
                {
                    return [0.0; HERO];
                }
                // pdf = 1 / Ω_sun; L_sun Ω_sun = E_sun.
                let mut out = [0.0; HERO];
                for j in 0..HERO {
                    out[j] = f[j] * sky.sun_irradiance.at(lambdas[j]);
                }
                out
            }
            Some(w) => {
                let Material::Water { water, .. } = &self.materials[w] else {
                    return [0.0; HERO];
                };
                // The beam inside the water, refracted at the hero λ through
                // a horizontal surface (normal +y).
                let s = sky.sun_dir;
                let cos_i = s.y;
                if cos_i <= 0.0 {
                    return [0.0; HERO];
                }
                let eta = water.refractive_index.at(lambdas[0]);
                let r = 1.0 / eta;
                let cos_t = (1.0 - r * r * (1.0 - cos_i * cos_i)).sqrt();
                // Direction toward the Sun inside the water.
                let up_w = Vec3::new(s.x * r, cos_t, s.z * r).normalize();
                let Some(f) = brdf_cos(up_w) else {
                    return [0.0; HERO];
                };
                let ray = Ray { origin, dir: up_w };
                let Some(hit) = self.bvh.intersect(&ray, EPS, f64::INFINITY) else {
                    return [0.0; HERO];
                };
                let tri = &self.bvh.triangles[hit.triangle];
                if tri.material as usize != w || tri.normal.y < 0.999 {
                    return [0.0; HERO];
                }
                let q = origin + up_w * hit.t;
                if self.bvh.occluded(
                    &Ray {
                        origin: q + Vec3::UP * EPS,
                        dir: s,
                    },
                    EPS,
                    f64::INFINITY,
                ) {
                    return [0.0; HERO];
                }
                // Beam power through the surface: E_h,water = E_h,air T, so the
                // beam-normal irradiance in water is E_n cos_i T / cos_t.
                let mut out = [0.0; HERO];
                // Inside water the path already carries the hero λ alone.
                out[0] = f[0]
                    * sky.sun_irradiance.at(lambdas[0])
                    * cos_i
                    * (1.0 - fresnel_dielectric(cos_i, 1.0, eta))
                    / cos_t
                    * (-water.absorption.at(lambdas[0]) * hit.t).exp();
                out
            }
        }
    }
}

/// Image size and sampling.
#[derive(Debug, Clone, Copy)]
pub struct RenderSettings {
    /// Width in pixels.
    pub width: usize,
    /// Height in pixels.
    pub height: usize,
    /// Paths per pixel.
    pub samples: usize,
    /// Seed of the deterministic random streams.
    pub seed: u64,
    /// Worker threads (results do not depend on it).
    pub threads: usize,
}

/// A rendered image: CIE XYZ radiance (W m⁻² sr⁻¹ weighted by x̄, ȳ, z̄)
/// per pixel, row-major from the top-left.
#[derive(Debug, Clone)]
pub struct Image {
    /// Width in pixels.
    pub width: usize,
    /// Height in pixels.
    pub height: usize,
    /// XYZ per pixel.
    pub xyz: Vec<[f64; 3]>,
}

/// Renders `scene` through `camera`.
pub fn render(scene: &Scene, camera: &ThinLens, s: RenderSettings) -> Image {
    use std::sync::atomic::{AtomicUsize, Ordering};
    let cmf = cie1931();
    let span = LAMBDA_MAX - LAMBDA_MIN;
    let next = AtomicUsize::new(0);
    let rows: Vec<Vec<[f64; 3]>> = {
        let mut done: Vec<(usize, Vec<[f64; 3]>)> = std::thread::scope(|sc| {
            let handles: Vec<_> = (0..s.threads.max(1))
                .map(|_| {
                    sc.spawn(|| {
                        let mut mine = Vec::new();
                        loop {
                            let y = next.fetch_add(1, Ordering::Relaxed);
                            if y >= s.height {
                                break;
                            }
                            let mut row = vec![[0.0; 3]; s.width];
                            for (x, px) in row.iter_mut().enumerate() {
                                let mut rng = Rng::new(s.seed, (y * s.width + x) as u64);
                                let mut acc = [0.0; 3];
                                for _ in 0..s.samples {
                                    let fx =
                                        2.0 * (x as f64 + rng.uniform()) / s.width as f64 - 1.0;
                                    let fy =
                                        1.0 - 2.0 * (y as f64 + rng.uniform()) / s.height as f64;
                                    let ray = camera.ray(fx, fy, rng.uniform(), rng.uniform());
                                    let hero = LAMBDA_MIN + span * rng.uniform();
                                    let lambdas: [f64; HERO] = std::array::from_fn(|j| {
                                        LAMBDA_MIN
                                            + (hero - LAMBDA_MIN + span * j as f64 / HERO as f64)
                                                % span
                                    });
                                    let l = scene.radiance(ray, lambdas, &mut rng);
                                    for j in 0..HERO {
                                        let c = cmf.xyz(lambdas[j]);
                                        for k in 0..3 {
                                            acc[k] += l[j] * c[k];
                                        }
                                    }
                                }
                                let w = span / (HERO * s.samples) as f64;
                                *px = acc.map(|a| a * w);
                            }
                            mine.push((y, row));
                        }
                        mine
                    })
                })
                .collect();
            handles
                .into_iter()
                .flat_map(|h| h.join().expect("render thread"))
                .collect()
        });
        done.sort_by_key(|r| r.0);
        done.into_iter().map(|r| r.1).collect()
    };
    Image {
        width: s.width,
        height: s.height,
        xyz: rows.into_iter().flatten().collect(),
    }
}
