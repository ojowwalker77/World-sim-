//! The U.S. Standard Atmosphere, 1976, from the surface to 86 km.
//!
//! Source: *U.S. Standard Atmosphere, 1976*, NOAA-S/T 76-1562 (NOAA, NASA,
//! USAF, Washington DC, 1976), Part 1, §1.2–1.3. Below 86 km the standard
//! is *defined* by a piecewise-linear molecular-scale temperature T_M(H)
//! in geopotential altitude H and hydrostatic equilibrium of a perfect gas
//! of constant molar mass:
//!
//! ```text
//! H = r₀ Z / (r₀ + Z)                                   (eq. 18)
//! T_M = T_M,b + L_M,b (H − H_b)                          (eq. 23)
//! P = P_b [T_M,b / T_M]^{g₀′ M₀ / (R* L_M,b)}            (L ≠ 0, eq. 33a)
//! P = P_b exp[−g₀′ M₀ (H − H_b) / (R* T_M,b)]            (L = 0, eq. 33b)
//! ```
//!
//! with the standard's own adopted constants (Table 2): g₀′ = 9.80665 m² s⁻²
//! m′⁻¹, r₀ = 6 356 766 m, M₀ = 28.9644 kg kmol⁻¹, R* = 8.31432·10³
//! J kmol⁻¹ K⁻¹ (the 1976 value; CODATA 2022 R differs by 2·10⁻⁶ relative,
//! but the standard is defined with this one), P₀ = 101 325 Pa,
//! T₀ = 288.15 K. The layer table is Table 4.
//!
//! Kinetic temperature T equals T_M below 80 km; between 80 and 86 km
//! T = T_M M/M₀ with M/M₀ falling to 0.999579 (Table 8). This module returns
//! T_M, so kinetic temperature above 80 km is high by at most 0.042 %.

/// g₀′, m² s⁻² m′⁻¹ (1976 standard, Table 2).
pub const G0: f64 = 9.80665;
/// Effective Earth radius r₀ for geopotential altitude, m (Table 2).
pub const R0: f64 = 6_356_766.0;
/// Sea-level mean molar mass M₀, kg mol⁻¹ (Table 2).
pub const M0: f64 = 28.9644e-3;
/// Gas constant R* adopted by the 1976 standard, J mol⁻¹ K⁻¹ (Table 2).
pub const R_STAR: f64 = 8.31432;
/// Sea-level pressure P₀, Pa.
pub const P0: f64 = 101_325.0;
/// Sea-level temperature T₀, K.
pub const T0: f64 = 288.15;

/// Base geopotential altitudes H_b (m′) and lapse rates L_M,b (K/m′) of the
/// seven layers below 84.852 km′ (Table 4).
const LAYERS: [(f64, f64); 7] = [
    (0.0, -0.0065),
    (11_000.0, 0.0),
    (20_000.0, 0.001),
    (32_000.0, 0.0028),
    (47_000.0, 0.0),
    (51_000.0, -0.0028),
    (71_000.0, -0.002),
];
/// Top of the defined region, geopotential m′ (86 km geometric).
pub const H_TOP: f64 = 84_852.0;

/// Geopotential altitude H (m′) of geometric altitude `z` (m).
pub fn geopotential_altitude(z: f64) -> f64 {
    R0 * z / (R0 + z)
}

/// Geometric altitude Z (m) of geopotential altitude `h` (m′).
pub fn geometric_altitude(h: f64) -> f64 {
    R0 * h / (R0 - h)
}

/// Base temperature and pressure of each layer, computed from the
/// definition (not tabulated).
fn bases() -> [(f64, f64); 7] {
    let mut out = [(T0, P0); 7];
    for i in 1..7 {
        let (hb, l) = LAYERS[i - 1];
        let (tb, pb) = out[i - 1];
        let dh = LAYERS[i].0 - hb;
        out[i] = layer_state(tb, pb, l, dh);
    }
    out
}

fn layer_state(tb: f64, pb: f64, l: f64, dh: f64) -> (f64, f64) {
    let gmr = G0 * M0 / R_STAR;
    if l == 0.0 {
        (tb, pb * (-gmr * dh / tb).exp())
    } else {
        let t = tb + l * dh;
        (t, pb * (tb / t).powf(gmr / l))
    }
}

/// Molecular-scale temperature (K) and pressure (Pa) at geopotential
/// altitude `h` (m′), 0 ≤ h ≤ 84 852.
pub fn state_at_geopotential(h: f64) -> (f64, f64) {
    assert!(
        (0.0..=H_TOP).contains(&h),
        "1976 standard defined here for 0 ≤ H ≤ {H_TOP} m′, got {h}"
    );
    let b = bases();
    let i = LAYERS.iter().rposition(|(hb, _)| h >= *hb).unwrap_or(0);
    let (hb, l) = LAYERS[i];
    layer_state(b[i].0, b[i].1, l, h - hb)
}

/// Molecular-scale temperature (K) and pressure (Pa) at geometric altitude
/// `z` (m), 0 ≤ z ≤ 86 km.
pub fn state_at_altitude(z: f64) -> (f64, f64) {
    state_at_geopotential(geopotential_altitude(z).min(H_TOP))
}

/// Temperature (K) at pressure `p` (Pa), P(H_TOP) ≤ p ≤ P₀, by inverting the
/// monotone P(H) with bisection to 1e-9 m′.
pub fn temperature_at_pressure(p: f64) -> f64 {
    let (_, p_top) = state_at_geopotential(H_TOP);
    assert!(
        p <= P0 && p >= p_top,
        "pressure {p} Pa outside the 1976 standard below 86 km"
    );
    let (mut lo, mut hi) = (0.0, H_TOP);
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        if state_at_geopotential(mid).1 > p {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    state_at_geopotential(0.5 * (lo + hi)).0
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Base temperatures and pressures printed in Table 4 of the standard.
    #[test]
    fn layer_bases_match_table_4() {
        let table = [
            (0.0, 288.15, 101_325.0),
            (11_000.0, 216.65, 22_632.06),
            (20_000.0, 216.65, 5_474.889),
            (32_000.0, 228.65, 868.0187),
            (47_000.0, 270.65, 110.9063),
            (51_000.0, 270.65, 66.93887),
            (71_000.0, 214.65, 3.956420),
            (84_852.0, 186.946, 0.3734),
        ];
        for (h, t, p) in table {
            let (tc, pc) = state_at_geopotential(h);
            assert!((tc - t).abs() < 1e-3, "T at {h}: {tc} vs {t}");
            let tol = if h == 84_852.0 { 2e-4 } else { 2e-6 };
            assert!(((pc - p) / p).abs() < tol, "P at {h}: {pc} vs {p}");
        }
    }

    #[test]
    fn altitude_conversion_round_trips() {
        let z = 86_000.0;
        let h = geopotential_altitude(z);
        assert!((h - 84_852.05).abs() < 0.01, "{h}");
        assert!((geometric_altitude(h) - z).abs() < 1e-6);
    }

    #[test]
    fn pressure_inversion() {
        for &h in &[0.0, 5_000.0, 15_000.0, 40_000.0, 80_000.0] {
            let (t, p) = state_at_geopotential(h);
            assert!((temperature_at_pressure(p) - t).abs() < 1e-6);
        }
    }
}
