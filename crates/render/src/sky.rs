//! Sunlight and skylight from the engine's Sun and atmosphere.
//!
//! - Sun direction: USNO low-precision solar position and hour angle
//!   (`worldsim_radiation::solar`).
//! - Sunlight above the atmosphere: the TSIS-1 HSRS spectrum
//!   (`worldsim_radiation::solar_spectrum`) scaled by (1 au / R)².
//! - Air: the U.S. Standard Atmosphere 1976 number density
//!   (`worldsim_radiation::standard_atmosphere`), Rayleigh cross sections of
//!   Bodhaine et al. (1999) (`worldsim_radiation::rayleigh`), on a
//!   spherical Earth.
//! - Direct sunlight at the ground: Beer–Lambert along the slant path
//!   through the spherical atmosphere (no air-mass formula needed).
//! - Skylight: single Rayleigh scattering of the attenuated sunlight with
//!   the depolarisation-corrected Rayleigh phase function (Chandrasekhar,
//!   *Radiative Transfer* (1960), §I.18), attenuated on the way to the
//!   observer, integrated along each view ray.
//!
//! - Aerosol (optional): AERONET-retrieved size distributions and refractive
//!   indices turned into τ(λ), ω₀(λ) and P(Θ, λ) by Mie theory
//!   ([`crate::aerosol`]), exponential in height; it scatters with the
//!   molecules and dims and reddens the direct Sun.
//!
//! Model card: `docs/models/spectral-rendering.md` (ozone and multiple
//! scattering are listed there as missing).

use std::f64::consts::PI;

use worldsim_constants::si;
use worldsim_radiation::{rayleigh, solar, solar_spectrum, standard_atmosphere};

use crate::aerosol::AerosolLayer;
use crate::math::Vec3;
use crate::spectrum::{Tabulated, LAMBDA_MAX, LAMBDA_MIN};

/// Mean radius of the Earth, m (IUGG mean radius R₁; Moritz, "Geodetic
/// Reference System 1980", J. Geodesy 74, 128 (2000)).
pub const EARTH_RADIUS: f64 = 6_371_008.8;
/// Top of the modelled atmosphere, m (upper limit of the 1976 standard).
pub const ATMOSPHERE_TOP: f64 = 86_000.0;
/// Nominal solar radius, m (IAU 2015 Resolution B3).
pub const SOLAR_RADIUS: f64 = 6.957e8;
/// Astronomical unit, m (IAU 2012 Resolution B2, exact).
pub const AU: f64 = 1.495_978_707e11;
/// CO₂ volume mixing ratio used for the air's refractivity, mol/mol
/// (NOAA GML global annual mean for 2024, 422.8 ppm).
pub const CO2: f64 = 422.8e-6;

/// Where and when the scene is lit.
#[derive(Debug, Clone, Copy)]
pub struct SunPlacement {
    /// Latitude, rad (north positive).
    pub latitude: f64,
    /// East longitude, rad.
    pub longitude: f64,
    /// Julian date (UT).
    pub julian_date: f64,
    /// Rotation of the scene's +x axis from geographic east toward north,
    /// rad (0: +x east, −z north).
    pub scene_heading: f64,
}

impl SunPlacement {
    /// Unit vector toward the Sun in scene coordinates (+y up).
    pub fn direction(&self) -> Vec3 {
        let pos = solar::solar_position(self.julian_date);
        let h = solar::hour_angle(self.julian_date, self.longitude);
        let (sd, cd) = pos.declination.sin_cos();
        let (sp, cp) = self.latitude.sin_cos();
        let east = -cd * h.sin();
        let north = cp * sd - sp * cd * h.cos();
        let up = sp * sd + cp * cd * h.cos();
        let (s, c) = self.scene_heading.sin_cos();
        // Scene x = east rotated by heading; scene −z = north rotated.
        let x = c * east + s * north;
        let n = -s * east + c * north;
        Vec3::new(x, up, -n).normalize()
    }

    /// Earth–Sun distance, au.
    pub fn distance_au(&self) -> f64 {
        solar::solar_position(self.julian_date).distance_au
    }
}

/// Air number density, m⁻³, of the 1976 standard atmosphere tabulated
/// every 100 m, with log-linear interpolation.
#[derive(Debug, Clone)]
struct Density {
    ln_n: Vec<f64>,
}

const DZ: f64 = 100.0;

impl Density {
    fn new() -> Self {
        let n = (ATMOSPHERE_TOP / DZ) as usize + 1;
        let ln_n = (0..n)
            .map(|i| {
                let (t, p) = standard_atmosphere::state_at_altitude(i as f64 * DZ);
                (p / (si::K * t)).ln()
            })
            .collect();
        Self { ln_n }
    }
    fn at(&self, z: f64) -> f64 {
        if z >= ATMOSPHERE_TOP {
            return 0.0;
        }
        let s = (z.max(0.0)) / DZ;
        let i = (s.floor() as usize).min(self.ln_n.len() - 2);
        let f = s - i as f64;
        (self.ln_n[i] * (1.0 - f) + self.ln_n[i + 1] * f).exp()
    }
}

/// Distance from a point at radius `r` along a direction with cosine `mu`
/// to the local vertical to the sphere of radius `big_r` (outward exit).
fn exit_distance(r: f64, mu: f64, big_r: f64) -> f64 {
    let disc = r * r * (mu * mu - 1.0) + big_r * big_r;
    -r * mu + disc.max(0.0).sqrt()
}

/// Whether a ray from radius `r` with cosine `mu` hits the ground sphere.
fn hits_ground(r: f64, mu: f64) -> bool {
    mu < 0.0 && r * r * (mu * mu - 1.0) + EARTH_RADIUS * EARTH_RADIUS >= 0.0
}

/// Number of quadrature nodes along a slant path.
const PATH_STEPS: usize = 96;

impl Density {
    /// Columns from altitude `z` along a direction of cosine `mu` to the
    /// vertical, to the top of the atmosphere: air number column (m⁻²) and
    /// the fraction of the vertical aerosol column crossed (profile
    /// e^(−z/H)/H, scale height `h_a`; 0 without aerosol). `None` if the
    /// path meets the ground. Trapezoidal rule on nodes clustered
    /// quadratically toward the start, where the air is densest.
    fn columns(&self, z: f64, mu: f64, h_a: Option<f64>) -> Option<(f64, f64)> {
        let r = EARTH_RADIUS + z;
        if hits_ground(r, mu) {
            return None;
        }
        let aer = |zz: f64| h_a.map_or(0.0, |h| (-zz.max(0.0) / h).exp() / h);
        let len = exit_distance(r, mu, EARTH_RADIUS + ATMOSPHERE_TOP);
        let (mut acc, mut acc_a) = (0.0, 0.0);
        let mut prev_s = 0.0;
        let (mut prev_n, mut prev_a) = (self.at(z), aer(z));
        for i in 1..=PATH_STEPS {
            let u = i as f64 / PATH_STEPS as f64;
            let s = len * u * u;
            let rr = (r * r + s * s + 2.0 * r * s * mu).sqrt();
            let zz = rr - EARTH_RADIUS;
            let (n, f) = (self.at(zz), aer(zz));
            acc += 0.5 * (n + prev_n) * (s - prev_s);
            acc_a += 0.5 * (f + prev_a) * (s - prev_s);
            prev_s = s;
            prev_n = n;
            prev_a = f;
        }
        Some((acc, acc_a))
    }

    fn column(&self, z: f64, mu: f64) -> Option<f64> {
        self.columns(z, mu, None).map(|c| c.0)
    }
}

/// Vertical air column above sea level, m⁻², by the same quadrature the
/// renderer uses (for verification against hydrostatics).
pub fn vertical_column() -> f64 {
    Density::new().column(0.0, 1.0).expect("upward")
}

/// Wavelength step of the sky table, nm.
const SKY_DL: f64 = 5.0;
const N_ELEV: usize = 48;
const N_AZ: usize = 48;

/// Rayleigh phase function with molecular depolarisation (Chandrasekhar
/// 1960): P(Θ) = 3 / (4 (1 + 2γ)) [(1 + 3γ) + (1 − γ) cos²Θ] / (4π),
/// γ = ρ / (2 − ρ), with the depolarisation ratio ρ from the King factor
/// F = (6 + 3ρ) / (6 − 7ρ). Normalised to 1 over the sphere.
pub fn rayleigh_phase(cos_theta: f64, king: f64) -> f64 {
    let rho = 6.0 * (king - 1.0) / (3.0 + 7.0 * king);
    let g = rho / (2.0 - rho);
    3.0 / (4.0 * (1.0 + 2.0 * g)) * ((1.0 + 3.0 * g) + (1.0 - g) * cos_theta * cos_theta)
        / (4.0 * PI)
}

/// The sky seen from the ground at one instant: the Sun and the
/// single-scattered skylight, as spectral radiances in W m⁻² sr⁻¹ nm⁻¹.
#[derive(Debug, Clone)]
pub struct Sky {
    /// Unit vector toward the Sun's centre.
    pub sun_dir: Vec3,
    /// Cosine of the Sun's angular radius.
    pub sun_cos_radius: f64,
    /// Solid angle of the solar disk, sr.
    pub sun_solid_angle: f64,
    /// Radiance of the solar disk at the ground (uniform disk).
    pub sun_radiance: Tabulated,
    /// Direct-beam irradiance at the ground on a surface normal to the Sun.
    pub sun_irradiance: Tabulated,
    /// Sky radiance [elevation][relative azimuth][wavelength].
    table: Vec<f64>,
    n_lambda: usize,
}

/// A node on a view path: distance, air density, aerosol profile and the
/// (air, aerosol) columns toward the Sun, if the Sun is not occulted.
type PathNode = (f64, f64, f64, Option<(f64, f64)>);

fn elevation_of(i: usize) -> f64 {
    let u = i as f64 / (N_ELEV - 1) as f64;
    0.5 * PI * u * u
}

impl Sky {
    /// Sky at the placement's time and place, seen from sea level.
    pub fn new(place: &SunPlacement) -> Self {
        Self::with_sun(place.direction(), place.distance_au())
    }

    /// Sky with the Sun toward unit vector `sun_dir` at `r_au` au, clear
    /// (molecular scattering only).
    pub fn with_sun(sun_dir: Vec3, r_au: f64) -> Self {
        Self::with_aerosol(sun_dir, r_au, None)
    }

    /// Sky with the Sun toward `sun_dir` at `r_au` au and an optional
    /// aerosol layer, whose optics must be tabulated on [`Sky::lambdas`].
    pub fn with_aerosol(sun_dir: Vec3, r_au: f64, aerosol: Option<&AerosolLayer>) -> Self {
        let density = Density::new();
        let lambdas = Self::lambdas();
        let n_lambda = lambdas.len();
        if let Some(a) = aerosol {
            assert_eq!(
                a.optics.len(),
                n_lambda,
                "aerosol optics on the sky's wavelengths"
            );
        }
        let h_a = aerosol.map(|a| a.scale_height);
        let sigma: Vec<f64> = lambdas
            .iter()
            .map(|l| rayleigh::cross_section(l * 1e-9, CO2))
            .collect();
        let king: Vec<f64> = lambdas
            .iter()
            .map(|l| rayleigh::king_factor(l * 1e-9, CO2))
            .collect();
        let tau_a: Vec<f64> = (0..n_lambda)
            .map(|j| aerosol.map_or(0.0, |a| a.optics[j].tau_ext))
            .collect();
        let tau_a_sca: Vec<f64> = (0..n_lambda)
            .map(|j| aerosol.map_or(0.0, |a| a.optics[j].tau_ext * a.optics[j].omega0))
            .collect();
        // Top-of-atmosphere spectral irradiance, W m⁻² nm⁻¹, averaged over
        // each SKY_DL bin of the 1-nm HSRS.
        let hsrs = solar_spectrum::tsis1_hsrs();
        let e_toa = |l: f64| -> f64 {
            hsrs.band_wavelength((l - 0.5 * SKY_DL) * 1e-9, (l + 0.5 * SKY_DL) * 1e-9)
                / SKY_DL
                / (r_au * r_au)
        };
        let e0: Vec<f64> = lambdas.iter().map(|&l| e_toa(l)).collect();

        let sin_radius = SOLAR_RADIUS / (r_au * AU);
        let sun_cos_radius = (1.0 - sin_radius * sin_radius).sqrt();
        let sun_solid_angle = 2.0 * PI * (1.0 - sun_cos_radius);
        let col_sun_ground = density.columns(0.0, sun_dir.y, h_a);
        let trans: Vec<f64> = (0..n_lambda)
            .map(|j| col_sun_ground.map_or(0.0, |(c, a)| (-sigma[j] * c - tau_a[j] * a).exp()))
            .collect();
        let sun_irradiance = Tabulated::new(
            LAMBDA_MIN,
            SKY_DL,
            (0..n_lambda).map(|i| e0[i] * trans[i]).collect(),
        );
        let sun_radiance = Tabulated::new(
            LAMBDA_MIN,
            SKY_DL,
            (0..n_lambda)
                .map(|i| e0[i] * trans[i] / sun_solid_angle)
                .collect(),
        );

        // Single scattering along each view ray from the ground.
        let sun_elev = sun_dir.y.clamp(-1.0, 1.0).asin();
        let mut table = vec![0.0; N_ELEV * N_AZ * n_lambda];
        let r0 = EARTH_RADIUS;
        let aer = |zz: f64| h_a.map_or(0.0, |h| (-zz.max(0.0) / h).exp() / h);
        let mut sum_r = vec![0.0; n_lambda];
        let mut sum_a = vec![0.0; n_lambda];
        for ie in 0..N_ELEV {
            let elev = elevation_of(ie).max(1e-4);
            for ia in 0..N_AZ {
                let az = PI * ia as f64 / (N_AZ - 1) as f64;
                // View and sun directions in a local frame (x toward the
                // Sun's azimuth, y up).
                let v = Vec3::new(elev.cos() * az.cos(), elev.sin(), elev.cos() * az.sin());
                let s = Vec3::new(sun_elev.cos(), sun_elev.sin(), 0.0);
                let cos_theta = v.dot(s);
                let len = exit_distance(r0, v.y, EARTH_RADIUS + ATMOSPHERE_TOP);
                sum_r.iter_mut().for_each(|x| *x = 0.0);
                sum_a.iter_mut().for_each(|x| *x = 0.0);
                let (mut cv, mut cva) = (0.0, 0.0);
                // (s, n, f_aer, sun columns)
                let mut prev: Option<PathNode> = None;
                for k in 0..=PATH_STEPS {
                    let u = k as f64 / PATH_STEPS as f64;
                    let sd = len * u * u;
                    let pos = Vec3::new(v.x * sd, r0 + v.y * sd, v.z * sd);
                    let r = pos.length();
                    let up = pos / r;
                    let z = r - EARTH_RADIUS;
                    let (n, fa) = (density.at(z), aer(z));
                    let col_sun = density.columns(z, up.dot(s), h_a);
                    if let Some((ps, pn, pfa, pcs)) = prev {
                        let ds = sd - ps;
                        let (pcv, pcva) = (cv, cva);
                        cv += 0.5 * (n + pn) * ds;
                        cva += 0.5 * (fa + pfa) * ds;
                        // Trapezoid on the integrands (n, f) e^{−τ(view + sun)}.
                        for j in 0..n_lambda {
                            let t = |c: Option<(f64, f64)>, v_air: f64, v_aer: f64| {
                                c.map_or(0.0, |(sa, sb)| {
                                    (-sigma[j] * (v_air + sa) - tau_a[j] * (v_aer + sb)).exp()
                                })
                            };
                            let t0 = t(pcs, pcv, pcva);
                            let t1 = t(col_sun, cv, cva);
                            sum_r[j] += 0.5 * (pn * t0 + n * t1) * ds;
                            sum_a[j] += 0.5 * (pfa * t0 + fa * t1) * ds;
                        }
                    }
                    prev = Some((sd, n, fa, col_sun));
                }
                let base = (ie * N_AZ + ia) * n_lambda;
                for j in 0..n_lambda {
                    let p_a = aerosol.map_or(0.0, |a| a.optics[j].phase(cos_theta));
                    table[base + j] = e0[j]
                        * (sum_r[j] * sigma[j] * rayleigh_phase(cos_theta, king[j])
                            + sum_a[j] * tau_a_sca[j] * p_a);
                }
            }
        }
        Self {
            sun_dir,
            sun_cos_radius,
            sun_solid_angle,
            sun_radiance,
            sun_irradiance,
            table,
            n_lambda,
        }
    }

    /// Wavelengths of the sky's spectral tables, nm.
    pub fn lambdas() -> Vec<f64> {
        let n = ((LAMBDA_MAX - LAMBDA_MIN) / SKY_DL).round() as usize + 1;
        (0..n).map(|i| LAMBDA_MIN + SKY_DL * i as f64).collect()
    }

    /// Sky radiance (without the solar disk) toward unit direction `d`
    /// at wavelength `lambda` nm. Directions below the horizon return the
    /// horizon value (scenes close the lower hemisphere with ground).
    pub fn radiance(&self, d: Vec3, lambda: f64) -> f64 {
        let elev = d.y.clamp(0.0, 1.0).asin();
        // Relative azimuth in [0, π].
        let sh = Vec3::new(self.sun_dir.x, 0.0, self.sun_dir.z);
        let dh = Vec3::new(d.x, 0.0, d.z);
        let (ls, ld) = (sh.length(), dh.length());
        let cos_az = if ls > 1e-12 && ld > 1e-12 {
            (sh.dot(dh) / (ls * ld)).clamp(-1.0, 1.0)
        } else {
            1.0
        };
        let az = cos_az.acos();
        let fe = ((elev / (0.5 * PI)).sqrt() * (N_ELEV - 1) as f64).min((N_ELEV - 1) as f64);
        let fa = (az / PI * (N_AZ - 1) as f64).min((N_AZ - 1) as f64);
        let fl = ((lambda - LAMBDA_MIN) / SKY_DL).clamp(0.0, (self.n_lambda - 1) as f64);
        let (ie, ia, il) = (
            (fe as usize).min(N_ELEV - 2),
            (fa as usize).min(N_AZ - 2),
            (fl as usize).min(self.n_lambda - 2),
        );
        let (te, ta, tl) = (fe - ie as f64, fa - ia as f64, fl - il as f64);
        let mut acc = 0.0;
        for (de, we) in [(0, 1.0 - te), (1, te)] {
            for (da, wa) in [(0, 1.0 - ta), (1, ta)] {
                for (dl, wl) in [(0, 1.0 - tl), (1, tl)] {
                    acc += we
                        * wa
                        * wl
                        * self.table[((ie + de) * N_AZ + ia + da) * self.n_lambda + il + dl];
                }
            }
        }
        acc
    }

    /// Whether direction `d` lies within the solar disk.
    pub fn in_sun(&self, d: Vec3) -> bool {
        d.dot(self.sun_dir) >= self.sun_cos_radius
    }
}
