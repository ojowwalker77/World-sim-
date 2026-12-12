//! Sun, sky and camera against analytic results.

use std::f64::consts::PI;

use worldsim_radiation::{rayleigh, solar, standard_atmosphere};
use worldsim_render::aerosol::{AerosolLayer, PARIS};
use worldsim_render::camera::MiniatureCamera;
use worldsim_render::math::Vec3;
use worldsim_render::sky::*;

fn close(a: f64, b: f64, tol: f64, what: &str) {
    assert!((a - b).abs() <= tol, "{what}: {a} vs {b} (tol {tol})");
}

#[test]
fn vertical_air_column_is_hydrostatic() {
    // ∫ n dz = p₀ N_A / (M₀ g) up to the variation of g with height
    // (≈ 2 z̄ / R ≈ 0.2 % at the mass-weighted height).
    let n = vertical_column();
    let hydro = standard_atmosphere::P0 * worldsim_constants::si::N_A
        / (standard_atmosphere::M0 * standard_atmosphere::G0);
    close(n / hydro, 1.0, 5e-3, "column / hydrostatic");
}

#[test]
fn sun_direction_matches_solar_geometry() {
    for (y, mo, d, h) in [(2026, 3, 20, 9), (2026, 6, 21, 12), (2026, 12, 21, 15)] {
        let place = SunPlacement {
            latitude: 45f64.to_radians(),
            longitude: 10f64.to_radians(),
            julian_date: solar::julian_date(y, mo, d, h, 0, 0.0),
            scene_heading: 0.0,
        };
        let s = place.direction();
        close(s.length(), 1.0, 1e-12, "unit");
        let mu = solar::cos_zenith(place.julian_date, place.latitude, place.longitude);
        close(s.y, mu, 1e-12, "cos zenith");
        // Morning Sun in the east (+x), afternoon Sun in the west.
        let ha = solar::hour_angle(place.julian_date, place.longitude);
        assert_eq!(s.x > 0.0, ha < 0.0, "east/west");
    }
    // Noon at 45° N on the June solstice: Sun due south (+z).
    let jd = solar::julian_date(2026, 6, 21, 11, 20, 0.0);
    let place = SunPlacement {
        latitude: 45f64.to_radians(),
        longitude: 10f64.to_radians(),
        julian_date: jd,
        scene_heading: 0.0,
    };
    assert!(place.direction().z > 0.0);
}

/// Rayleigh optical depth of the whole vertical column at `l` nm.
fn tau(l: f64) -> f64 {
    rayleigh::cross_section(l * 1e-9, CO2) * vertical_column()
}

#[test]
fn direct_sun_follows_beer_lambert() {
    // High Sun: the plane-parallel air mass 1/μ overestimates the spherical
    // one by ≈ (H/R)(1 − μ²)/(2μ²) ≈ 4e-4 at μ = 0.8 (H ≈ 8 km), which
    // changes T by ≲ 2e-4 for τ ≤ 0.4.
    let mu: f64 = 0.8;
    let sun = Vec3::new((1.0 - mu * mu).sqrt(), mu, 0.0);
    let sky = Sky::with_sun(sun, 1.0);
    let top = Sky::with_sun(Vec3::new(0.0, 1.0, 0.0), 1.0);
    for l in [400.0, 550.0, 700.0] {
        let t = sky.sun_irradiance.at(l) / top.sun_irradiance.at(l);
        let expect = (-tau(l) / mu + tau(l)).exp();
        close(t / expect, 1.0, 4e-4, "transmittance ratio");
    }
    // Low Sun is redder: transmittance ratio red/blue grows.
    let low = Sky::with_sun(Vec3::new(0.99, 0.141, 0.0).normalize(), 1.0);
    let r_low = low.sun_irradiance.at(650.0) / low.sun_irradiance.at(450.0);
    let r_top = top.sun_irradiance.at(650.0) / top.sun_irradiance.at(450.0);
    assert!(r_low > 1.5 * r_top, "{r_low} vs {r_top}");
    // The solar disk: 959.6″ ± 1.7 % over the year (IAU nominal radius).
    close(
        sky.sun_cos_radius.acos().to_degrees() * 3600.0,
        959.2,
        1.0,
        "angular radius",
    );
}

#[test]
fn zenith_sky_single_scattering_closed_form() {
    // Sun and view at the zenith (plane-parallel limit, scattering angle 0):
    // L = E₀ P(0) τ e^{−τ}, exact for single scattering in a horizontally
    // uniform atmosphere.
    let sky = Sky::with_sun(Vec3::new(0.0, 1.0, 0.0), 1.0);
    let up = Vec3::new(0.0, 1.0, 0.0);
    for l in [400.0, 500.0, 650.0] {
        let t = tau(l);
        let e0 = sky.sun_irradiance.at(l) * t.exp();
        let p = rayleigh_phase(1.0, rayleigh::king_factor(l * 1e-9, CO2));
        let expect = e0 * p * t * (-t).exp();
        close(sky.radiance(up, l) / expect, 1.0, 2e-3, "zenith radiance");
    }
}

#[test]
fn rayleigh_phase_is_normalised() {
    for king in [1.0, 1.048, 1.06] {
        let n = 2000;
        let s: f64 = (0..n)
            .map(|i| {
                let mu = -1.0 + 2.0 * (i as f64 + 0.5) / n as f64;
                rayleigh_phase(mu, king) * 2.0 * PI * (2.0 / n as f64)
            })
            .sum();
        close(s, 1.0, 1e-6, "∫P dΩ");
    }
    // F = 1 (no depolarisation) gives the classical 3/(16π)(1 + cos²Θ).
    close(
        rayleigh_phase(0.3, 1.0),
        3.0 / (16.0 * PI) * 1.09,
        1e-15,
        "classical",
    );
}

fn camera() -> MiniatureCamera {
    MiniatureCamera {
        scale: 1000.0,
        focal_length: 0.05,
        f_number: 4.0,
        sensor_width: 0.036,
        focus_distance: 0.4,
        position: Vec3::new(0.0, 0.0, 0.0),
        look_at: Vec3::new(0.0, 0.0, -1.0),
    }
}

#[test]
fn thin_lens_focuses_and_blurs_as_the_lens_equation_says() {
    let cam = camera();
    let lens = cam.lens(1.5);
    let s = lens.focus_distance;
    close(s, 400.0, 1e-12, "focus distance scales with the model");
    close(
        lens.aperture_radius,
        0.5 * 50.0 / 4.0,
        1e-12,
        "aperture radius f/2N",
    );
    // Every ray through one image point meets the others on the focus plane.
    let at = |r: &worldsim_render::math::Ray, z: f64| {
        let t = z / -r.dir.z;
        r.origin + r.dir * t
    };
    let rays: Vec<_> = (0..64)
        .map(|i| {
            lens.ray(
                0.0,
                0.0,
                (i % 8) as f64 / 8.0 + 0.01,
                (i / 8) as f64 / 8.0 + 0.01,
            )
        })
        .collect();
    let p0 = at(&rays[0], s);
    for r in &rays {
        close((at(r, s) - p0).length(), 0.0, 1e-9, "sharp at focus");
    }
    // Blur disk of a point at distance z: on the object side its diameter is
    // A |z − s| / s; projected to the sensor (magnification v/z) it is the
    // classical circle of confusion c = A f |z − s| / (z (s − f)).
    let a = 2.0 * lens.aperture_radius;
    for z in [250.0, 600.0] {
        let mut max_r: f64 = 0.0;
        for r in &rays {
            max_r = max_r.max((at(r, z) - at(&lens.ray(0.0, 0.0, 0.5, 0.5), z)).length());
        }
        let diameter = 2.0 * max_r;
        // The 8×8 lens grid reaches 0.9375 of the rim of the concentric map.
        let expect = a * (z - s).abs() / s;
        assert!(
            diameter <= expect * (1.0 + 1e-9) && diameter > 0.85 * expect,
            "{diameter} vs {expect}"
        );
        let f = lens.focal_length;
        let v = f * s / (s - f);
        let c_sensor = expect * v / z;
        close(
            c_sensor,
            a * f * (z - s).abs() / (z * (s - f)),
            1e-9,
            "CoC on sensor",
        );
    }
}

#[test]
fn chief_ray_projection_round_trips() {
    let lens = camera().lens(2.0);
    for (x, y) in [(0.0, 0.0), (0.5, -0.3), (-0.9, 0.9)] {
        let r = lens.ray(x, y, 0.5, 0.5);
        let p = r.origin + r.dir * 731.0;
        let (px, py) = lens.project(p);
        close(px, x, 1e-12, "x");
        close(py, y, 1e-12, "y");
    }
}

#[test]
fn aerosol_dims_the_sun_by_its_optical_depth_and_brightens_the_aureole() {
    // AERONET Paris model (Dubovik et al. 2002) at τ(440) = 0.5, 1.5 km
    // scale height. With the Sun overhead the extra extinction of the
    // direct beam is exactly exp(−τ_a(λ)) of the layer's Mie optics.
    let layer = AerosolLayer::new(&PARIS, 0.5, 1500.0, &Sky::lambdas());
    let zenith = Vec3::new(0.0, 1.0, 0.0);
    let clear = Sky::with_sun(zenith, 1.0);
    let hazy = Sky::with_aerosol(zenith, 1.0, Some(&layer));
    for o in layer.optics.iter().step_by(10) {
        let t = hazy.sun_irradiance.at(o.lambda) / clear.sun_irradiance.at(o.lambda);
        close(t, (-o.tau_ext).exp(), 2e-3, "aerosol transmittance");
    }
    // Aerosol extinction falls with wavelength (Ångström > 0): the low Sun
    // gets redder still.
    let low = Vec3::new(0.99, 0.141, 0.0).normalize();
    let (c, h) = (
        Sky::with_sun(low, 1.0),
        Sky::with_aerosol(low, 1.0, Some(&layer)),
    );
    let red = |s: &Sky| s.sun_irradiance.at(650.0) / s.sun_irradiance.at(450.0);
    assert!(red(&h) > 1.3 * red(&c), "{} vs {}", red(&h), red(&c));
    // Strong forward scattering (g ≈ 0.7): the sky 5° from the Sun is many
    // times brighter than the clear sky there, while the sky opposite the
    // Sun gains much less.
    // Low Sun (elevation ≈ 8°): look 5° above it, and toward the
    // antisolar side at the same elevation.
    let up5 = (low.y.asin() + 5.0_f64.to_radians()).sin_cos();
    let near = Vec3::new(up5.1, up5.0, 0.0);
    let far = Vec3::new(-up5.1, up5.0, 0.0);
    let gain = |d: Vec3| h.radiance(d, 550.0) / c.radiance(d, 550.0);
    assert!(
        gain(near) > 3.0 * gain(far),
        "{} vs {}",
        gain(near),
        gain(far)
    );
    // Antisolar, the haze dims the beam along its long slant path more than
    // its weak backscatter adds (single scattering only).
    assert!(gain(far) < 1.0, "{}", gain(far));
}
