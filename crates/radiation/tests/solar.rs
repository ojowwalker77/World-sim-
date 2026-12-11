//! Solar position and insolation against USNO ephemeris data and exact
//! integrals.

use std::f64::consts::PI;
use worldsim_radiation::solar::*;

fn jd(y: i32, mo: u32, d: u32, h: u32, mi: u32) -> f64 {
    julian_date(y, mo, d, h, mi, 0.0)
}

#[test]
fn julian_dates_from_meeus() {
    // Meeus (1998), Examples 7.a and 7.b and the J2000 epoch.
    assert_eq!(julian_date(2000, 1, 1, 12, 0, 0.0), J2000);
    assert!((julian_date(1957, 10, 4, 19, 26, 24.0) - 2_436_116.31).abs() < 1e-9);
    assert!((julian_date(1987, 6, 19, 12, 0, 0.0) - 2_446_966.0).abs() < 1e-9);
}

/// Times of the 2024 equinoxes and solstices from the USNO (Earth's
/// Seasons, aa.usno.navy.mil/api/seasons?year=2024): the apparent longitude
/// passes 0°, 90°, 180°, 270° there. The 1′ accuracy of the formulas is
/// about 25 minutes of time; we allow one hour.
#[test]
fn equinoxes_and_solstices_2024() {
    let events = [
        (jd(2024, 3, 20, 3, 6), 0.0),
        (jd(2024, 6, 20, 20, 51), 90.0),
        (jd(2024, 9, 22, 12, 44), 180.0),
        (jd(2024, 12, 21, 9, 20), 270.0),
    ];
    for (t, target) in events {
        let lon = |t: f64| {
            let l = solar_position(t).ecliptic_longitude.to_degrees();
            (l - target + 180.0).rem_euclid(360.0) - 180.0
        };
        // Bisection for the crossing within ±2 days.
        let (mut a, mut b) = (t - 2.0, t + 2.0);
        for _ in 0..60 {
            let m = 0.5 * (a + b);
            if lon(m) < 0.0 {
                a = m;
            } else {
                b = m;
            }
        }
        let err_hours = (0.5 * (a + b) - t) * 24.0;
        assert!(
            err_hours.abs() < 1.0,
            "longitude {target}: {err_hours:.2} h"
        );
    }
    // Declination at the June solstice is the obliquity, 23.44°.
    let dec = solar_position(jd(2024, 6, 20, 20, 51))
        .declination
        .to_degrees();
    assert!((dec - 23.4392).abs() < 0.02, "{dec}");
}

/// Earth–Sun distance extremes in 2024: perihelion 0.98331 au on Jan 3
/// (147 100 632 km), aphelion 1.01673 au on Jul 5 (152 099 969 km)
/// (USNO dates; distances from NASA's thesuntoday.org, 1 au = 149 597 870 700 m).
/// The formulas omit the Moon's pull on Earth (±3·10⁻⁵ au), so 1.5·10⁻⁴ au.
#[test]
fn perihelion_and_aphelion_2024() {
    let au_km = 149_597_870.7;
    let mut min = (f64::MAX, 0.0);
    let mut max = (0.0, 0.0);
    let start = jd(2024, 1, 1, 0, 0);
    for i in 0..(366 * 24) {
        let t = start + i as f64 / 24.0;
        let r = solar_position(t).distance_au;
        if r < min.0 {
            min = (r, t);
        }
        if r > max.0 {
            max = (r, t);
        }
    }
    assert!(
        (min.0 - 147_100_632.0 / au_km).abs() < 1.5e-4,
        "perihelion {}",
        min.0
    );
    assert!(
        (max.0 - 152_099_969.0 / au_km).abs() < 1.5e-4,
        "aphelion {}",
        max.0
    );
    assert!((min.1 - jd(2024, 1, 3, 0, 38)).abs() < 3.0);
    assert!((max.1 - jd(2024, 7, 5, 5, 6)).abs() < 3.0);
}

/// The analytic time average equals brute-force averaging of max(0, cos θ₀)
/// over the same interval (declination frozen at mid-interval in both).
#[test]
fn mean_cos_zenith_matches_brute_force() {
    let cases = [
        (jd(2024, 3, 1, 5, 0), 3.0 / 24.0, 40f64, -100f64), // sunrise inside interval
        (jd(2024, 6, 21, 0, 0), 1.0, 80.0, 10.0),           // polar day
        (jd(2024, 12, 21, 0, 0), 1.0, 80.0, 10.0),          // polar night
        (jd(2024, 9, 1, 10, 0), 0.5 / 24.0, -33.9, 18.4),   // short step, daytime
        (jd(2024, 1, 15, 0, 0), 2.3, 0.0, 0.0),             // several days
    ];
    for (t1, len, lat_d, lon_d) in cases {
        let (lat, lon) = (lat_d.to_radians(), lon_d.to_radians());
        let m = mean_cos_zenith(t1, t1 + len, lat, lon);
        let dec = solar_position(t1 + 0.5 * len).declination;
        let h1 = hour_angle(t1, lon);
        let n = 200_000;
        let (mut s, mut lit) = (0.0, 0.0);
        for i in 0..n {
            let h = h1 + 2.0 * PI * len * (i as f64 + 0.5) / n as f64;
            let mu = lat.sin() * dec.sin() + lat.cos() * dec.cos() * h.cos();
            if mu > 0.0 {
                s += mu;
                lit += 1.0;
            }
        }
        let frac = lit / n as f64;
        let mean = if lit > 0.0 { s / lit } else { 0.0 };
        assert!(
            (m.sunlit_fraction - frac).abs() < 1e-4,
            "{lat_d}: {} vs {frac}",
            m.sunlit_fraction
        );
        assert!((m.cos_zenith_sunlit * m.sunlit_fraction - mean * frac).abs() < 1e-6);
    }
}

/// Over one full day the time average gives Berger's (1978) daily mean.
#[test]
fn daily_average_is_berger_daily_insolation() {
    for (mo, lat_d) in [
        (3u32, 0.0f64),
        (6, 45.0),
        (6, 90.0),
        (12, -90.0),
        (9, -60.0),
        (12, 70.0),
    ] {
        let t = jd(2024, mo, 15, 0, 0);
        let lat = lat_d.to_radians();
        let m = mean_cos_zenith(t - 0.5, t + 0.5, lat, 0.0);
        let q = daily_mean_insolation(t, lat);
        assert!(
            (m.mean_horizontal_flux() - q).abs() < 1e-9 * 1361.0,
            "{mo} {lat_d}: {} vs {q}",
            m.mean_horizontal_flux()
        );
    }
    // Equator at equinox: S/π (1 au/R)².
    let t = jd(2024, 3, 20, 3, 6);
    let r = solar_position(t).distance_au;
    assert!((daily_mean_insolation(t, 0.0) - 1361.0 / PI / (r * r)).abs() < 0.05);
}

/// Annual-mean insolation at the top of the atmosphere averaged over the
/// globe is S₀/4 times ⟨(1 au/R)²⟩ = S₀/(4√(1−e²)) with e = 0.01671.
#[test]
fn global_annual_mean_is_quarter_solar_constant() {
    let start = jd(2024, 1, 1, 0, 0);
    let (nlat, ndays) = (90, 365);
    let mut total = 0.0;
    let (x, w) = worldsim_radiation::quadrature::gauss_legendre(nlat);
    for d in 0..ndays {
        let t = start + d as f64 + 0.5;
        for (xi, wi) in x.iter().zip(&w) {
            total += wi * daily_mean_insolation(t, xi.asin());
        }
    }
    let mean = total / (2.0 * ndays as f64);
    let e: f64 = 0.01671;
    let expected = 1361.0 / 4.0 / (1.0 - e * e).sqrt();
    assert!((mean - expected).abs() < 0.05, "{mean} vs {expected}");
}

#[test]
fn instantaneous_cos_zenith_at_local_noon() {
    // At apparent noon the hour angle is 0 and cos θ₀ = cos(φ − δ).
    let t0 = jd(2024, 6, 20, 12, 0);
    let lon = 0.0;
    let eqt = solar_position(t0).equation_of_time_hours;
    let noon = t0 - eqt / 24.0;
    let lat = 52f64.to_radians();
    let dec = solar_position(noon).declination;
    assert!((cos_zenith(noon, lat, lon) - (lat - dec).cos()).abs() < 1e-6);
    assert!(hour_angle(noon, lon).abs() < 1e-4);
    assert!(
        (toa_normal_flux(noon) - 1361.0 / solar_position(noon).distance_au.powi(2)).abs() < 1e-12
    );
}
