//! Light for the live view, from the engine's Sun and sky
//! (`worldsim_render::sky`): the same spectral sky the reference path
//! tracer uses, reduced to the few numbers a real-time picture needs.
//!
//! Everything is computed spectrally and only then turned into display
//! RGB (CIE 1931 → linear sRGB), so colours of lit surfaces are exact
//! products of measured reflectance and the engine's light at each
//! wavelength:
//!
//! - per material, the radiance of a white-lit Lambertian surface under
//!   the direct Sun, (1/π) ∫ ρ(λ) E_sun(λ) (per unit cos θ), and under the
//!   sky's horizontal irradiance, (1/π) ∫ ρ(λ) E_sky(λ);
//! - the sky's radiance in every direction (an equirectangular map), with
//!   the lower half closed by the town's ground lit by Sun and sky, and
//!   the irradiance that sky and ground give a surface of any orientation
//!   (an irradiance map: ∫ L max(0, n·ω) dω for a grid of normals n);
//! - water: refractive index (IAPWS R9-97), Fresnel, and the colour of the
//!   river bed seen through a path of water (Beer–Lambert with Pope & Fry
//!   absorption, spectrally);
//! - gold: Fresnel reflectance at normal incidence from Johnson & Christy.
//!
//! Exposure is an incident-light meter reading: EV₁₀₀ = log₂(E_v / C) with
//! the illuminance E_v on a horizontal plane and the calibration constant
//! C = 250 lx s of a flat receptor (ISO 2720:1974). All radiances are
//! divided by the saturation luminance L_max = 1.2 · 2^EV₁₀₀ cd m⁻² (see
//! `worldsim_render::image`), so 1.0 in the returned RGB just saturates.

use worldsim_radiation::solar::julian_date;
use worldsim_render::aerosol::{AerosolLayer, PARIS};
use worldsim_render::math::Vec3;
use worldsim_render::optics::{fresnel_conductor, gold, Water};
use worldsim_render::sky::{Sky, SunPlacement};
use worldsim_render::spectrum::{cie1931, colorchecker, xyz_to_linear_srgb, Tabulated, K_M};
use worldsim_units::prelude::{Pressure, ThermodynamicTemperature};
use worldsim_units::si::{pressure::pascal, thermodynamic_temperature::kelvin};

/// Material slots of the live view (the first twelve are the reference
/// diorama's, `worldsim_render::diorama::mat`).
pub mod mat {
    pub use worldsim_render::diorama::mat::*;
    /// Meadow on the valley floor and hills.
    pub const GRASS: u32 = 12;
    /// Number of slots.
    pub const COUNT: usize = 13;
}

/// Measured reflectance of each diffuse slot (None for gold, water and
/// glass, which are not Lambertian).
pub fn reflectance(m: u32) -> Option<Tabulated> {
    let name = match m {
        mat::GROUND => "neutral 5 (.70 D)",
        mat::WALL_A => "neutral 8 (.23 D)",
        mat::WALL_B => "light skin",
        mat::ROOF_A => "black 2 (1.5 D)",
        mat::ROOF_B => "neutral 3.5 (1.05 D)",
        mat::STONE => "neutral 6.5 (.44 D)",
        mat::BED => "dark skin",
        mat::FOLIAGE | mat::GRASS => "foliage",
        mat::WHITE => "white 9.5 (.05 D)",
        _ => return None,
    };
    Some(colorchecker(name))
}

/// Where and when: the reference renders' place (45° N, 10° E) and date.
#[derive(Debug, Clone, Copy)]
pub struct Moment {
    /// Calendar date (year, month, day).
    pub date: (i32, u32, u32),
    /// Clock time, hours (UTC + `utc_offset`).
    pub local_hours: f64,
    /// Offset of the clock from UTC, hours (2 for Central European
    /// Summer Time).
    pub utc_offset: f64,
    /// Latitude, rad.
    pub latitude: f64,
    /// East longitude, rad.
    pub longitude: f64,
    /// Aerosol optical depth at 440 nm (AERONET Paris model; 0: clear).
    pub aerosol_tau440: f64,
}

impl Default for Moment {
    fn default() -> Self {
        Self {
            date: (2026, 9, 21),
            local_hours: 18.5,
            utc_offset: 2.0,
            latitude: 45f64.to_radians(),
            longitude: 10f64.to_radians(),
            aerosol_tau440: 0.26,
        }
    }
}

impl Moment {
    /// Julian date (UT).
    pub fn julian_date(&self) -> f64 {
        let (y, m, d) = self.date;
        julian_date(y, m, d, 0, 0, 0.0) + (self.local_hours - self.utc_offset) / 24.0
    }

    /// Where the Sun is, in scene coordinates.
    pub fn placement(&self) -> SunPlacement {
        SunPlacement {
            latitude: self.latitude,
            longitude: self.longitude,
            julian_date: self.julian_date(),
            scene_heading: 0.0,
        }
    }
}

/// Width of the equirectangular sky map, pixels (height is half).
pub const SKY_W: usize = 128;
/// Height of the sky map.
pub const SKY_H: usize = 64;
/// Width of the irradiance map (height is half).
pub const IRR_W: usize = 32;
/// Height of the irradiance map.
pub const IRR_H: usize = 16;
/// Path lengths of the water transmittance table: L_i = (2^i − 1)/2 m.
pub const WATER_TABLE: usize = 12;

/// Light of one moment, in display units (1.0 saturates).
#[derive(Debug, Clone)]
pub struct Lighting {
    /// Unit vector toward the Sun.
    pub sun_dir: Vec3,
    /// Sun elevation, deg.
    pub sun_elevation_deg: f64,
    /// Exposure value of the meter reading.
    pub ev100: f64,
    /// Horizontal illuminance, lx.
    pub illuminance: f64,
    /// Per slot: radiance of the surface lit by the direct Sun at normal
    /// incidence, linear sRGB.
    pub sun_lit: Vec<[f64; 3]>,
    /// Per slot: radiance of a horizontal surface lit by the sky alone.
    pub sky_lit: Vec<[f64; 3]>,
    /// Direct-beam irradiance normal to the Sun, as the radiance of a
    /// perfect diffuser times π (for specular terms: L = f · E).
    pub sun_irradiance: [f64; 3],
    /// Irradiance of sky and ground (luminance) on a surface facing each
    /// direction of an IRR_W × IRR_H equirectangular grid (as the sky
    /// map), relative to a horizontal surface facing up.
    pub irradiance_map: Vec<f64>,
    /// Sky radiance, row-major from the zenith (row 0) to the nadir;
    /// column c at azimuth 2π (c + ½)/W from +x toward +z.
    pub sky_map: Vec<[f64; 3]>,
    /// Refractive index of the water at 550 nm.
    pub water_n: f64,
    /// Fraction of the bed's sunlit colour left after a path L_i of water.
    pub water_transmittance: Vec<[f64; 3]>,
    /// Gold's reflectance at normal incidence, under this sunlight.
    pub gold_f0: [f64; 3],
}

fn rgb_of(spectrum: impl Fn(f64) -> f64, scale: f64) -> [f64; 3] {
    let xyz = cie1931().integrate(spectrum);
    xyz_to_linear_srgb(xyz.map(|v| v * scale))
}

/// Linear interpolation in a spectral table given on `lambdas`.
fn interp(lambdas: &[f64], values: &[f64], l: f64) -> f64 {
    let step = lambdas[1] - lambdas[0];
    let f = ((l - lambdas[0]) / step).clamp(0.0, (lambdas.len() - 1) as f64);
    let i = (f as usize).min(lambdas.len() - 2);
    let t = f - i as f64;
    values[i] * (1.0 - t) + values[i + 1] * t
}

impl Lighting {
    /// Light of `moment`, water at `water_temperature` K.
    pub fn new(moment: &Moment, water_temperature: f64) -> Self {
        let aerosol = (moment.aerosol_tau440 > 0.0).then(|| haze(moment.aerosol_tau440));
        Self::with_aerosol(moment, aerosol.as_ref(), water_temperature)
    }

    /// As [`Lighting::new`] with the aerosol layer given (it does not
    /// depend on the time of day, so callers can keep it).
    pub fn with_aerosol(
        moment: &Moment,
        aerosol: Option<&AerosolLayer>,
        water_temperature: f64,
    ) -> Self {
        let place = moment.placement();
        let sky = Sky::with_aerosol(place.direction(), place.distance_au(), aerosol);
        Self::from_sky(&sky, water_temperature)
    }

    /// Light from an engine sky.
    pub fn from_sky(sky: &Sky, water_temperature: f64) -> Self {
        let lambdas = Sky::lambdas();
        let nl = lambdas.len();
        let sun = sky.sun_dir;
        let mu_s = sun.y.max(0.0);
        // Horizontal sky irradiance per wavelength: ∫ L cos θ dω over the
        // upper hemisphere (midpoint rule in elevation and azimuth).
        let (ne, na) = (64, 128);
        let mut e_sky = vec![0.0; nl];
        for ie in 0..ne {
            let el = (ie as f64 + 0.5) / ne as f64 * 0.5 * std::f64::consts::PI;
            let dw = (0.5 * std::f64::consts::PI / ne as f64)
                * (std::f64::consts::TAU / na as f64)
                * el.cos();
            for ia in 0..na {
                let az = (ia as f64 + 0.5) / na as f64 * std::f64::consts::TAU;
                let d = Vec3::new(el.cos() * az.cos(), el.sin(), el.cos() * az.sin());
                for (j, &l) in lambdas.iter().enumerate() {
                    e_sky[j] += sky.radiance(d, l) * el.sin() * dw;
                }
            }
        }
        let e_sun: Vec<f64> = lambdas.iter().map(|&l| sky.sun_irradiance.at(l)).collect();
        let e_sun_l = |l: f64| interp(&lambdas, &e_sun, l);
        let e_sky_l = |l: f64| interp(&lambdas, &e_sky, l);
        let e_v = K_M * cie1931().integrate(|l| e_sun_l(l) * mu_s + e_sky_l(l))[1];
        // ISO 2720 incident meter, C = 250; a camera's longest exposure
        // stops it at EV −4 (night).
        let ev100 = (e_v / 2.5).max(1e-9).log2().max(-4.0);
        let l_max = 1.2 * 2f64.powf(ev100);
        let scale = K_M / l_max;
        let inv_pi = 1.0 / std::f64::consts::PI;
        let mut sun_lit = Vec::with_capacity(mat::COUNT);
        let mut sky_lit = Vec::with_capacity(mat::COUNT);
        for m in 0..mat::COUNT as u32 {
            let r = reflectance(m).unwrap_or_else(|| Tabulated::constant(0.0));
            sun_lit.push(rgb_of(|l| r.at(l) * e_sun_l(l) * inv_pi, scale));
            sky_lit.push(rgb_of(|l| r.at(l) * e_sky_l(l) * inv_pi, scale));
        }
        let sun_irradiance = rgb_of(e_sun_l, scale);
        // Ground closing the lower hemisphere: the town's streets lit by
        // Sun and sky.
        let street = reflectance(mat::GROUND).expect("street reflectance");
        let ground = |l: f64| street.at(l) * (e_sun_l(l) * mu_s + e_sky_l(l)) * inv_pi;
        let ground_rgb = rgb_of(ground, scale);
        let ground_y = K_M * cie1931().integrate(ground)[1] / l_max;
        // Sky map, and its luminance with solid angles for the irradiance.
        let mut sky_map = Vec::with_capacity(SKY_W * SKY_H);
        let mut texels: Vec<(Vec3, f64)> = Vec::with_capacity(SKY_W * SKY_H);
        let cmf = cie1931();
        let cmf_at: Vec<[f64; 3]> = lambdas.iter().map(|&l| cmf.xyz(l)).collect();
        let dl = lambdas[1] - lambdas[0];
        for r in 0..SKY_H {
            let theta = (r as f64 + 0.5) / SKY_H as f64 * std::f64::consts::PI;
            let dw = (std::f64::consts::PI / SKY_H as f64)
                * (std::f64::consts::TAU / SKY_W as f64)
                * theta.sin();
            for c in 0..SKY_W {
                let phi = (c as f64 + 0.5) / SKY_W as f64 * std::f64::consts::TAU;
                let d = Vec3::new(
                    theta.sin() * phi.cos(),
                    theta.cos(),
                    theta.sin() * phi.sin(),
                );
                let (rgb, lum) = if d.y >= 0.0 {
                    let mut xyz = [0.0; 3];
                    for (j, &l) in lambdas.iter().enumerate() {
                        let v = sky.radiance(d, l) * dl;
                        for k in 0..3 {
                            xyz[k] += v * cmf_at[j][k];
                        }
                    }
                    let xyz = xyz.map(|v| v * scale);
                    (xyz_to_linear_srgb(xyz), xyz[1])
                } else {
                    (ground_rgb, ground_y)
                };
                sky_map.push(rgb);
                texels.push((d, lum * dw));
            }
        }
        let irradiance =
            |n: Vec3| -> f64 { texels.iter().map(|(d, w)| w * n.dot(*d).max(0.0)).sum() };
        let up = irradiance(Vec3::UP);
        let irradiance_map = (0..IRR_W * IRR_H)
            .map(|k| {
                // No light at all (deep night): no shading by orientation.
                if up > 1e-12 {
                    irradiance(map_direction(k % IRR_W, k / IRR_W, IRR_W, IRR_H)) / up
                } else {
                    0.0
                }
            })
            .collect();
        // Water.
        let water = Water::new(
            ThermodynamicTemperature::new::<kelvin>(water_temperature),
            Pressure::new::<pascal>(101_325.0),
        );
        let water_n = water.refractive_index.at(550.0);
        let bed = reflectance(mat::BED).expect("bed reflectance");
        let lit_bed = |l: f64| bed.at(l) * (e_sun_l(l) + e_sky_l(l));
        let base = rgb_of(lit_bed, 1.0);
        let water_transmittance = (0..WATER_TABLE)
            .map(|i| {
                let path = 0.5 * (2f64.powi(i as i32) - 1.0);
                let t = rgb_of(|l| lit_bed(l) * (-water.absorption.at(l) * path).exp(), 1.0);
                // Ratios of display primaries, which can exceed 1 where the
                // colour-matching functions' negative lobes lose light that
                // water absorbs; water never adds light, so clamp.
                [0, 1, 2].map(|k| {
                    if base[k] > 0.0 {
                        (t[k] / base[k]).clamp(0.0, 1.0)
                    } else {
                        0.0
                    }
                })
            })
            .collect();
        let au = gold();
        let f0 = |l: f64| {
            let (n, k) = au.at(l);
            fresnel_conductor(1.0, n, k)
        };
        let white = rgb_of(|l| e_sun_l(l) + e_sky_l(l), 1.0);
        let gold_rgb = rgb_of(|l| f0(l) * (e_sun_l(l) + e_sky_l(l)), 1.0);
        let gold_f0 = [0, 1, 2].map(|k| {
            if white[k] > 0.0 {
                (gold_rgb[k] / white[k]).clamp(0.0, 1.0)
            } else {
                0.0
            }
        });
        Self {
            sun_dir: sun,
            sun_elevation_deg: sun.y.asin().to_degrees(),
            ev100,
            illuminance: e_v,
            sun_lit,
            sky_lit,
            sun_irradiance,
            irradiance_map,
            sky_map,
            water_n,
            water_transmittance,
            gold_f0,
        }
    }
}

/// The haze of the reference renders: AERONET Paris aerosol (Dubovik et
/// al. 2002) with optical depth `tau440` at 440 nm and a 1500 m scale
/// height, on the sky's wavelengths.
pub fn haze(tau440: f64) -> AerosolLayer {
    AerosolLayer::new(&PARIS, tau440, 1500.0, &Sky::lambdas())
}

/// Direction at the centre of texel (c, r) of a `w` × `h`
/// equirectangular map: row 0 at the zenith, azimuth from +x toward +z.
pub fn map_direction(c: usize, r: usize, w: usize, h: usize) -> Vec3 {
    let theta = (r as f64 + 0.5) / h as f64 * std::f64::consts::PI;
    let phi = (c as f64 + 0.5) / w as f64 * std::f64::consts::TAU;
    Vec3::new(
        theta.sin() * phi.cos(),
        theta.cos(),
        theta.sin() * phi.sin(),
    )
}

/// Bilinear sample of an equirectangular map of scalars at direction `d`
/// (as the page's shader samples it).
pub fn sample_map(map: &[f64], w: usize, h: usize, d: Vec3) -> f64 {
    let theta = d.y.clamp(-1.0, 1.0).acos();
    let phi = d.z.atan2(d.x).rem_euclid(std::f64::consts::TAU);
    let u = phi / std::f64::consts::TAU * w as f64 - 0.5;
    let v = (theta / std::f64::consts::PI * h as f64 - 0.5).clamp(0.0, (h - 1) as f64);
    let (c0, r0) = (u.floor(), v.floor().min((h - 2) as f64));
    let (fu, fv) = (u - c0, v - r0);
    let at = |c: f64, r: f64| map[r as usize * w + (c as i64).rem_euclid(w as i64) as usize];
    (1.0 - fv) * ((1.0 - fu) * at(c0, r0) + fu * at(c0 + 1.0, r0))
        + fv * ((1.0 - fu) * at(c0, r0 + 1.0) + fu * at(c0 + 1.0, r0 + 1.0))
}
