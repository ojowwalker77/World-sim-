//! Rayleigh scattering against Bodhaine et al. (1999), Table 3
//! (dry air, 360 ppm CO₂; cross sections and optical depths printed to 5
//! significant digits).

use worldsim_radiation::rayleigh::*;

/// (λ µm, σ cm², τ at sea level 45° N 1013.25 hPa, King factor).
const TABLE3: [(f64, f64, f64, f64); 13] = [
    (0.250, 1.2610e-25, 2.7137e+00, 1.06308),
    (0.300, 5.6525e-26, 1.2164e+00, 1.05643),
    (0.350, 2.9289e-26, 6.3031e-01, 1.05312),
    (0.400, 1.6738e-26, 3.6022e-01, 1.05126),
    (0.450, 1.0274e-26, 2.2111e-01, 1.05011),
    (0.500, 6.6614e-27, 1.4336e-01, 1.04935),
    (0.550, 4.5105e-27, 9.7069e-02, 1.04882),
    (0.600, 3.1640e-27, 6.8092e-02, 1.04844),
    (0.650, 2.2856e-27, 4.9188e-02, 1.04815),
    (0.700, 1.6926e-27, 3.6424e-02, 1.04793),
    (0.800, 9.8642e-28, 2.1228e-02, 1.04762),
    (0.900, 6.1339e-28, 1.3200e-02, 1.04742),
    (1.000, 4.0132e-28, 8.6366e-03, 1.04728),
];
const CO2: f64 = 360e-6;

#[test]
fn king_factor_matches_table_3() {
    for (lam, _, _, f) in TABLE3 {
        let ours = king_factor(lam * 1e-6, CO2);
        assert!((ours - f).abs() < 6e-6, "λ={lam}: {ours} vs {f}");
    }
}

/// Cross sections agree to the printed precision (half a unit in the 5th
/// digit is 1e-4 relative). The paper's N_s (2.546899e19 cm⁻³, from the 1986
/// Avogadro constant and molar volume) differs from p/(kT) with CODATA 2022
/// by 3e-6, well inside that.
#[test]
fn cross_section_matches_table_3() {
    for (lam, sigma_cm2, _, _) in TABLE3 {
        let ours = cross_section(lam * 1e-6, CO2) * 1e4;
        let rel = (ours - sigma_cm2) / sigma_cm2;
        assert!(
            rel.abs() < 1.2e-4,
            "λ={lam}: {ours:e} vs {sigma_cm2:e} ({rel:e})"
        );
    }
}

/// Optical depth of the whole atmosphere at sea level, 45° N, 1013.25 hPa,
/// with Bodhaine's effective column gravity (eqs. 10, 11, 26).
#[test]
fn optical_depth_matches_table_3() {
    let g = bodhaine_column_gravity(45f64.to_radians(), 0.0);
    for (lam, _, tau, _) in TABLE3 {
        let ours = optical_depth(lam * 1e-6, CO2, 101_325.0, g);
        let rel = (ours - tau) / tau;
        assert!(rel.abs() < 1.2e-4, "λ={lam}: {ours} vs {tau} ({rel:e})");
    }
}

/// Bodhaine's linear molar-mass fit reproduces the composition-weighted
/// value they tabulate for 360 ppm (Table 1: 28.96491 g/mol).
#[test]
fn molar_mass_of_dry_air() {
    assert!((dry_air_molar_mass(CO2) * 1e3 - 28.96491).abs() < 2e-5);
}

/// Away from absorption lines σ ∝ λ⁻⁴ up to the dispersion of n and F:
/// the local slope d ln σ / d ln λ lies between −4.3 and −4.0 in the visible.
#[test]
fn wavelength_dependence_near_inverse_fourth_power() {
    for lam in [0.4e-6, 0.55e-6, 0.7e-6] {
        let h = 1e-3;
        let s = (cross_section(lam * (1.0 + h), CO2).ln()
            - cross_section(lam * (1.0 - h), CO2).ln())
            / (2.0 * h);
        assert!(s < -4.0 && s > -4.3, "slope {s} at {lam}");
    }
}
