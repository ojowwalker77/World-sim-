//! Effective radii of cloud droplets and ice particles diagnosed from the
//! model state, as in the ECMWF IFS (ecRad's `ifs/liquid_effective_radius`
//! option 2 and `ifs/ice_effective_radius` option 3, the operational
//! defaults; ecRad commit 646ee28).
//!
//! **Liquid** (Martin, Johnson & Spice, J. Atmos. Sci. 51, 1823 (1994)):
//! the droplet number N follows from the CCN number C (cm⁻³) by Martin's
//! fits, N = −1.15·10⁻³C² + 0.963C + 5.30 over sea and
//! N = −2.10·10⁻⁴C² + 0.568C − 27.9 over land, and
//! r_e³ = 3 L / (4π ρ_w N k) with L the in-cloud liquid water content and
//! k = (r_v/r_e)³ = 0.77 (maritime) or 0.69 (continental). With rain water
//! R in the layer, Wood (Q. J. R. Meteorol. Soc. 126, 3309 (2000), eq. 19)
//! uses L + R and multiplies by (1 + R/L)^(2/3) / (1 + 0.2 (0.222/k)^(1/3) R/L).
//! Bounded to 4–30 µm, as the IFS. Defaults C = 50 cm⁻³ over sea and
//! 900 cm⁻³ over land (IFS `RCCNSEA`, `RCCNLND`).
//!
//! **Ice** (Sun & Rikus, Q. J. R. Meteorol. Soc. 125, 3037 (1999),
//! corrected by Sun, Q. J. R. Meteorol. Soc. 127, 267 (2001)): effective
//! diameter D_e = (1.2351 + 0.0105 T_c)(a + b (T − 83.15 K)) µm with
//! a = 45.8966 I^0.2214, b = 0.7957 I^0.2535, I the in-cloud ice (plus
//! snow) water content in g m⁻³ and T_c the temperature in °C; bounded
//! below by D_min = 20 + (60 − 20) cos φ µm (smaller particles towards the
//! poles, IFS `NMINICE` = 1, `RMINICE` = 60) and above by 155 µm. Radius
//! r_e = (3√3/8) D_e (IFS `RRE2DE` = 0.64952, the hexagonal-column ratio
//! of Sun 2001). Without ice the IFS default is 80 µm × 0.64952.
//!
//! The IFS truncates the exponents 1/3 and 2/3 to 0.333 and 0.666 and
//! uses 273.16 K for 0 °C; here the exact values are used (radii differ by
//! < 0.3 %). Air density ρ = p / (R_d T) with R_d from the CODATA gas
//! constant and the dry-air molar mass.
//!
//! Model card: `docs/models/cloud-optics.md`.

use crate::column::Column;

/// Liquid water density used by Martin et al. (1994), kg m⁻³.
const RHO_WATER: f64 = 1000.0;
/// Bounds of the liquid effective radius, m (IFS).
const LIQUID_MIN: f64 = 4e-6;
const LIQUID_MAX: f64 = 30e-6;
/// Smallest cloud fraction treated as cloud (IFS).
const MIN_FRACTION: f64 = 0.001;
/// Ice effective radius over effective diameter, 3√3/8.
pub const ICE_RADIUS_PER_DIAMETER: f64 = 0.649_519_052_838_329;
/// Celsius zero, K.
const T0: f64 = 273.15;

/// Where a column's droplets form: the land fraction (≥ 0.5 counts as
/// land, as the IFS) and the cloud condensation nuclei number, cm⁻³
/// (`None` for the IFS defaults).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DropletSource {
    /// Land fraction of the grid box, 0–1.
    pub land_fraction: f64,
    /// CCN number concentration, cm⁻³.
    pub ccn: Option<f64>,
}

impl DropletSource {
    /// IFS default CCN number over sea, cm⁻³.
    pub const CCN_SEA: f64 = 50.0;
    /// IFS default CCN number over land, cm⁻³.
    pub const CCN_LAND: f64 = 900.0;

    /// Cloud droplet number (cm⁻³) and the cube of the volume-to-effective
    /// radius ratio k (Martin et al. 1994).
    pub fn droplet_number(&self) -> (f64, f64) {
        if self.land_fraction < 0.5 {
            let c = self.ccn.unwrap_or(Self::CCN_SEA);
            (-1.15e-3 * c * c + 0.963 * c + 5.30, 0.77)
        } else {
            let c = self.ccn.unwrap_or(Self::CCN_LAND);
            (-2.10e-4 * c * c + 0.568 * c - 27.9, 0.69)
        }
    }
}

/// Liquid effective radius (m) from in-cloud liquid and rain water
/// contents (kg m⁻³), Martin et al. (1994) with Wood's (2000) rain
/// adjustment.
pub fn liquid(lwc: f64, rwc: f64, source: &DropletSource) -> f64 {
    if lwc + rwc <= 0.0 {
        return LIQUID_MIN;
    }
    let (n_cm3, k) = source.droplet_number();
    let n = n_cm3 * 1e6;
    if n <= 0.0 {
        return LIQUID_MAX;
    }
    let wood = if lwc > 0.0 {
        let r = rwc / lwc;
        (1.0 + r).powf(2.0 / 3.0) / (1.0 + 0.2 * (0.222 / k).cbrt() * r)
    } else {
        1.0
    };
    let re = wood * (3.0 * (lwc + rwc) / (4.0 * std::f64::consts::PI * RHO_WATER * n * k)).cbrt();
    re.clamp(LIQUID_MIN, LIQUID_MAX)
}

/// Ice effective radius (m) from the in-cloud ice (plus snow) water
/// content (kg m⁻³), temperature (K) and sine of latitude, Sun (2001).
pub fn ice(iwc: f64, temperature: f64, sin_latitude: f64) -> f64 {
    if iwc <= 0.0 {
        return 80e-6 * ICE_RADIUS_PER_DIAMETER;
    }
    let i = iwc * 1e3; // g m⁻³
    let a = 45.8966 * i.powf(0.2214);
    let b = 0.7957 * i.powf(0.2535);
    let d = (1.2351 + 0.0105 * (temperature - T0)) * (a + b * (temperature - 83.15));
    let cos_lat = (1.0 - sin_latitude * sin_latitude).max(0.0).sqrt();
    let d_min = 20.0 + (60.0 - 20.0) * cos_lat;
    d.clamp(d_min, 155.0) * 1e-6 * ICE_RADIUS_PER_DIAMETER
}

/// Effective radii (m) of every layer of `col` from its cloud fraction and
/// grid-box mean liquid and ice water paths (kg m⁻²; rain and snow may be
/// included in them or left out): (liquid, ice). Layer pressure is the
/// midpoint (p_k + p_k+1)/2.
pub fn diagnose(
    col: &Column,
    fraction: &[f64],
    liquid_water_path: &[f64],
    ice_water_path: &[f64],
    source: &DropletSource,
    sin_latitude: f64,
) -> (Vec<f64>, Vec<f64>) {
    let nk = col.t_layer.len();
    for a in [fraction, liquid_water_path, ice_water_path] {
        assert_eq!(a.len(), nk, "cloud fields must have K values");
    }
    let mut re_liquid = vec![0.0; nk];
    let mut re_ice = vec![0.0; nk];
    let r_d = worldsim_constants::si::K * worldsim_constants::si::N_A
        / crate::rayleigh::dry_air_molar_mass(col.gases.co2);
    for k in 0..nk {
        let cf = fraction[k];
        let t = col.t_layer[k];
        let dp = col.p_half[k + 1] - col.p_half[k];
        let p = 0.5 * (col.p_half[k] + col.p_half[k + 1]);
        let rho = p / (r_d * t);
        // In-cloud content: path·g/Δp is the mixing ratio, times ρ / c.
        let content = |w: f64| w * col.gravity / dp * rho / cf;
        let cloudy = cf >= MIN_FRACTION;
        re_liquid[k] = if cloudy && liquid_water_path[k] > 0.0 {
            liquid(content(liquid_water_path[k]), 0.0, source)
        } else {
            LIQUID_MIN
        };
        re_ice[k] = if cloudy && ice_water_path[k] > 0.0 {
            ice(content(ice_water_path[k]), t, sin_latitude)
        } else {
            ice(0.0, t, sin_latitude)
        };
    }
    (re_liquid, re_ice)
}

#[cfg(test)]
mod tests {
    use super::*;

    const SEA: DropletSource = DropletSource {
        land_fraction: 0.0,
        ccn: None,
    };
    const LAND: DropletSource = DropletSource {
        land_fraction: 1.0,
        ccn: None,
    };

    /// Martin's fits at the IFS default CCN: 50.6 droplets cm⁻³ over sea,
    /// 313 over land; a marine stratocumulus with 0.3 g m⁻³ has
    /// r_e ≈ 12 µm (Martin et al. 1994 observed 10–14 µm in maritime
    /// stratocumulus), the continental one ≈ 6.9 µm.
    #[test]
    fn martin_droplet_numbers_and_radii() {
        let (n, k) = SEA.droplet_number();
        assert!((n - 50.575).abs() < 1e-9 && k == 0.77);
        let (n, _) = LAND.droplet_number();
        assert!((n - (-2.10e-4 * 810_000.0 + 0.568 * 900.0 - 27.9)).abs() < 1e-9);
        let rs = liquid(0.3e-3, 0.0, &SEA);
        let rl = liquid(0.3e-3, 0.0, &LAND);
        let want = (3.0 * 0.3e-3 / (4.0 * std::f64::consts::PI * 1000.0 * 50.575e6 * 0.77)).cbrt();
        assert!((rs - want).abs() < 1e-15);
        assert!((rs - 12.25e-6).abs() < 0.01e-6, "{rs}");
        assert!((rl - 6.92e-6).abs() < 0.01e-6, "{rl}");
        // r_e ∝ L^(1/3).
        let r8 = liquid(8.0 * 0.05e-3, 0.0, &SEA);
        let r1 = liquid(0.05e-3, 0.0, &SEA);
        assert!((r8 / r1 - 2.0).abs() < 1e-12);
    }

    #[test]
    fn liquid_radius_is_bounded_and_rain_enlarges_it() {
        assert_eq!(liquid(1e-9, 0.0, &SEA), 4e-6);
        assert_eq!(liquid(50e-3, 0.0, &SEA), 30e-6);
        assert_eq!(liquid(0.0, 0.0, &SEA), 4e-6);
        let dry = liquid(0.2e-3, 0.0, &SEA);
        let wet = liquid(0.2e-3, 0.05e-3, &SEA);
        assert!(wet > dry);
        // Given CCN overrides the default.
        let polluted = DropletSource {
            land_fraction: 0.0,
            ccn: Some(300.0),
        };
        assert!(liquid(0.2e-3, 0.0, &polluted) < dry);
    }

    /// Sun (2001) at −40 °C and 0.01 g m⁻³: D_e = 0.8151 (45.8966 ·
    /// 0.01^0.2214 + 0.7957 · 0.01^0.2535 · 150 K) = 43.8 µm, r_e =
    /// 28.4 µm (at the pole, where the lower bound is 20 µm); D_e grows
    /// with temperature and ice content, and is bounded.
    #[test]
    fn sun_ice_radius() {
        let r = ice(0.01e-3, T0 - 40.0, 1.0);
        let d = (1.2351 - 0.42)
            * (45.8966 * 0.01f64.powf(0.2214)
                + 0.7957 * 0.01f64.powf(0.2535) * (T0 - 40.0 - 83.15));
        assert!((r - d * 1e-6 * ICE_RADIUS_PER_DIAMETER).abs() < 1e-15);
        assert!((d - 43.77).abs() < 0.01, "{d}");
        assert!(ice(0.01e-3, T0 - 20.0, 1.0) > r);
        assert!(ice(0.1e-3, T0 - 40.0, 1.0) > r);
        // Very cold, thin ice: the latitude-dependent minimum, 60 µm at
        // the equator, 20 µm at the poles.
        let eq = ice(1e-9, T0 - 80.0, 0.0);
        let pole = ice(1e-9, T0 - 80.0, 1.0);
        assert!((eq - 60e-6 * ICE_RADIUS_PER_DIAMETER).abs() < 1e-15);
        assert!((pole - 20e-6 * ICE_RADIUS_PER_DIAMETER).abs() < 1e-15);
        assert!((ice(1.0, T0, 0.0) - 155e-6 * ICE_RADIUS_PER_DIAMETER).abs() < 1e-15);
        assert!((ICE_RADIUS_PER_DIAMETER - 3.0 * 3f64.sqrt() / 8.0).abs() < 1e-15);
    }
}
