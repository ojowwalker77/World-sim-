//! Where the Sun is and how much sunlight reaches the top of the atmosphere.
//!
//! **Solar position** uses the low-precision formulas of *The Astronomical
//! Almanac* (page C5) as published by the U.S. Naval Observatory
//! (<https://aa.usno.navy.mil/faq/sun_approx>, retrieved 2026-12-11), with
//! D = JD − 2451545.0 days from J2000.0:
//!
//! ```text
//! g = 357.529 + 0.98560028 D            mean anomaly (deg)
//! q = 280.459 + 0.98564736 D            mean longitude (deg)
//! L = q + 1.915 sin g + 0.020 sin 2g    apparent ecliptic longitude (deg)
//! R = 1.00014 − 0.01671 cos g − 0.00014 cos 2g     distance (au)
//! e = 23.439 − 0.00000036 D             obliquity (deg)
//! sin δ = sin e sin L,  tan α = cos e sin L / cos L,  EoT = q/15 − α (h)
//! ```
//!
//! accurate to about 1′ within two centuries of 2000 (USNO, compared with
//! JPL DE405). The geometry is then exact spherical trigonometry:
//! cos θ₀ = sin φ sin δ + cos φ cos δ cos h, with h the local hour angle
//! from apparent solar time.
//!
//! **Irradiance**: the top-of-atmosphere flux on a surface normal to the
//! beam is S₀ (1 au / R)², with S₀ = 1361 W m⁻², the nominal total solar
//! irradiance of IAU 2015 Resolution B3 (Prša et al., Astron. J. 152, 41
//! (2016)), consistent with the TIM/SORCE measurement 1360.8 ± 0.5 W m⁻²
//! (Kopp & Lean, Geophys. Res. Lett. 38, L01706 (2011)). Solar-cycle
//! variation (≈ 0.1 %) is not modelled.
//!
//! **Time averaging**: a model that calls radiation every few dynamics
//! steps needs the mean insolation over the interval, not a snapshot.
//! [`mean_cos_zenith`] integrates max(0, cos θ₀) analytically over hour
//! angle with δ held at its mid-interval value (δ changes < 0.5° per day),
//! returning the mean cos θ₀ over the sunlit part and the sunlit fraction.
//! For a whole day this reduces to the classical daily-mean insolation
//! Q = (S₀/π)(1 au/R)² (h₀ sin φ sin δ + cos φ cos δ sin h₀),
//! cos h₀ = −tan φ tan δ (Berger, J. Atmos. Sci. 35, 2362–2367 (1978)).

use std::f64::consts::PI;

/// Nominal total solar irradiance at 1 au, W m⁻² (IAU 2015 Resolution B3).
pub const NOMINAL_SOLAR_IRRADIANCE: f64 = 1361.0;

/// Julian date of J2000.0 (2000 January 1, 12h).
pub const J2000: f64 = 2_451_545.0;

/// Julian date of a Gregorian calendar date and UT time, by Meeus,
/// *Astronomical Algorithms*, 2nd ed. (1998), eq. 7.1.
pub fn julian_date(year: i32, month: u32, day: u32, hour: u32, minute: u32, second: f64) -> f64 {
    let (mut y, mut m) = (year as f64, month as f64);
    if month <= 2 {
        y -= 1.0;
        m += 12.0;
    }
    let a = (y / 100.0).floor();
    let b = 2.0 - a + (a / 4.0).floor();
    let day_frac = day as f64 + (hour as f64 + minute as f64 / 60.0 + second / 3600.0) / 24.0;
    (365.25 * (y + 4716.0)).floor() + (30.6001 * (m + 1.0)).floor() + day_frac + b - 1524.5
}

/// Apparent position of the Sun at one instant.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SolarPosition {
    /// Declination δ, rad.
    pub declination: f64,
    /// Apparent ecliptic longitude L, rad, in [0, 2π).
    pub ecliptic_longitude: f64,
    /// Earth–Sun distance in astronomical units.
    pub distance_au: f64,
    /// Equation of time (apparent minus mean solar time), hours, in [−12, 12).
    pub equation_of_time_hours: f64,
}

/// Solar position at Julian date `jd` (UT).
pub fn solar_position(jd: f64) -> SolarPosition {
    let d = jd - J2000;
    let g = (357.529 + 0.985_600_28 * d).rem_euclid(360.0).to_radians();
    let q = (280.459 + 0.985_647_36 * d).rem_euclid(360.0);
    let l = (q + 1.915 * g.sin() + 0.020 * (2.0 * g).sin())
        .rem_euclid(360.0)
        .to_radians();
    let r = 1.00014 - 0.01671 * g.cos() - 0.00014 * (2.0 * g).cos();
    let e = (23.439 - 0.000_000_36 * d).to_radians();
    let ra = (e.cos() * l.sin()).atan2(l.cos()).rem_euclid(2.0 * PI);
    let dec = (e.sin() * l.sin()).asin();
    let eqt = (q / 15.0 - ra.to_degrees() / 15.0 + 12.0).rem_euclid(24.0) - 12.0;
    SolarPosition {
        declination: dec,
        ecliptic_longitude: l,
        distance_au: r,
        equation_of_time_hours: eqt,
    }
}

/// Local hour angle of the Sun, rad (0 at apparent noon, positive in the
/// afternoon), at Julian date `jd` and east longitude `lon` (rad).
pub fn hour_angle(jd: f64, lon: f64) -> f64 {
    let pos = solar_position(jd);
    let ut_hours = ((jd - 0.5).fract() + 1.0).fract() * 24.0;
    let solar_time = ut_hours + lon.to_degrees() / 15.0 + pos.equation_of_time_hours;
    ((solar_time - 12.0) * 15.0).to_radians()
}

/// Cosine of the solar zenith angle at an instant (may be negative at night),
/// for latitude `lat` and east longitude `lon` in rad.
pub fn cos_zenith(jd: f64, lat: f64, lon: f64) -> f64 {
    let dec = solar_position(jd).declination;
    lat.sin() * dec.sin() + lat.cos() * dec.cos() * hour_angle(jd, lon).cos()
}

/// Top-of-atmosphere solar flux normal to the beam, W m⁻², at Julian date `jd`.
pub fn toa_normal_flux(jd: f64) -> f64 {
    NOMINAL_SOLAR_IRRADIANCE / solar_position(jd).distance_au.powi(2)
}

/// Sunrise hour angle h₀ ∈ [0, π] for latitude `lat` and declination `dec`
/// (0 in polar night, π in polar day).
pub fn sunrise_hour_angle(lat: f64, dec: f64) -> f64 {
    let a = lat.sin() * dec.sin();
    let b = lat.cos() * dec.cos();
    if b <= 0.0 {
        return if a > 0.0 { PI } else { 0.0 };
    }
    let c = -a / b;
    if c >= 1.0 {
        0.0
    } else if c <= -1.0 {
        PI
    } else {
        c.acos()
    }
}

/// Mean of cos θ₀ over the sunlit part of an interval, and the sunlit
/// fraction of the interval.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MeanInsolation {
    /// Mean cos θ₀ over the sunlit time (0 if never sunlit).
    pub cos_zenith_sunlit: f64,
    /// Fraction of the interval with the Sun above the horizon.
    pub sunlit_fraction: f64,
    /// Top-of-atmosphere flux normal to the beam at mid-interval, W m⁻².
    pub normal_flux: f64,
}

impl MeanInsolation {
    /// Mean flux on a horizontal surface at the top of the atmosphere over
    /// the interval, W m⁻²: S cos θ₀ (sunlit) × sunlit fraction.
    pub fn mean_horizontal_flux(&self) -> f64 {
        self.normal_flux * self.cos_zenith_sunlit * self.sunlit_fraction
    }
}

/// Exact integral of max(0, a + b cos h) and of the indicator {a + b cos h > 0}
/// from −π to x ∈ [−π, π], given the sunrise hour angle h₀.
fn partial(a: f64, b: f64, h0: f64, x: f64) -> (f64, f64) {
    if x <= -h0 {
        (0.0, 0.0)
    } else if x >= h0 {
        (2.0 * (a * h0 + b * h0.sin()), 2.0 * h0)
    } else {
        (a * (x + h0) + b * (x.sin() + h0.sin()), x + h0)
    }
}

/// Integrals over (−∞-anchored) hour angle of max(0, μ) and of sunlit time.
fn cumulative(a: f64, b: f64, h0: f64, h: f64) -> (f64, f64) {
    let periods = ((h + PI) / (2.0 * PI)).floor();
    let x = h - periods * 2.0 * PI;
    let (per_mu, per_t) = partial(a, b, h0, PI);
    let (pm, pt) = partial(a, b, h0, x.min(PI));
    (periods * per_mu + pm, periods * per_t + pt)
}

/// Time-averaged insolation between Julian dates `jd1` < `jd2` at latitude
/// `lat` and east longitude `lon` (rad). Declination and distance are taken
/// at the interval midpoint; the hour-angle integral is exact.
pub fn mean_cos_zenith(jd1: f64, jd2: f64, lat: f64, lon: f64) -> MeanInsolation {
    assert!(jd2 > jd1, "interval must have positive length");
    let mid = 0.5 * (jd1 + jd2);
    let pos = solar_position(mid);
    let a = lat.sin() * pos.declination.sin();
    let b = lat.cos() * pos.declination.cos();
    let h0 = sunrise_hour_angle(lat, pos.declination);
    let h1 = hour_angle(jd1, lon);
    // Hour angle advances 2π per (apparent) solar day; over one interval
    // the equation-of-time drift (< 30 s/day) is neglected.
    let h2 = h1 + 2.0 * PI * (jd2 - jd1);
    let (m1, t1) = cumulative(a, b, h0, h1);
    let (m2, t2) = cumulative(a, b, h0, h2);
    let lit = t2 - t1;
    let span = h2 - h1;
    MeanInsolation {
        cos_zenith_sunlit: if lit > 0.0 { (m2 - m1) / lit } else { 0.0 },
        sunlit_fraction: lit / span,
        normal_flux: NOMINAL_SOLAR_IRRADIANCE / pos.distance_au.powi(2),
    }
}

/// Daily-mean top-of-atmosphere insolation on a horizontal surface, W m⁻²
/// (Berger 1978): (S/π)(h₀ sin φ sin δ + cos φ cos δ sin h₀).
pub fn daily_mean_insolation(jd: f64, lat: f64) -> f64 {
    let pos = solar_position(jd);
    let h0 = sunrise_hour_angle(lat, pos.declination);
    NOMINAL_SOLAR_IRRADIANCE / pos.distance_au.powi(2) / PI
        * (h0 * lat.sin() * pos.declination.sin() + lat.cos() * pos.declination.cos() * h0.sin())
}
