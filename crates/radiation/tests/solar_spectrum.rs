//! TSIS-1 HSRS solar spectrum: data integrity, published integrals and
//! exact band integration.

use worldsim_radiation::solar::NOMINAL_SOLAR_IRRADIANCE;
use worldsim_radiation::solar_spectrum::tsis1_hsrs;

#[test]
fn covers_115_nm_to_200_um() {
    let s = tsis1_hsrs();
    assert_eq!(s.len(), 199_885);
    let (lo, hi) = s.range();
    assert!((lo - 115e-9).abs() < 1e-15 && (hi - 200_000e-9).abs() < 1e-12);
}

/// Coddington et al. (2021), §4.1: the HSRS integral over 202–2730 nm is
/// within 0.2 % of the TSIS-1 SIM/CSIM spectrum's 1324.94 W m⁻².
#[test]
fn observed_range_integral_matches_tsis_sim() {
    let e = tsis1_hsrs().band_wavelength(202e-9, 2730e-9);
    assert!((e / 1324.94 - 1.0).abs() < 2e-3, "{e}");
}

/// The full-spectrum integral is the total solar irradiance: within the
/// HSRS's 0.3 % of TIM's 1360.8 ± 0.5 W m⁻² (Kopp & Lean 2011) and of the
/// IAU nominal 1361 W m⁻² used by [`worldsim_radiation::solar`].
#[test]
fn total_is_the_total_solar_irradiance() {
    let total = tsis1_hsrs().total();
    assert!((total / 1360.8 - 1.0).abs() < 3e-3, "{total}");
    assert!((total / NOMINAL_SOLAR_IRRADIANCE - 1.0).abs() < 3e-3);
    // Sum of the vendored bins (computed independently from the file).
    assert!((total - 1_361.489_168_507_577).abs() < 1e-6, "{total}");
}

#[test]
fn band_integrals_partition_the_total() {
    let s = tsis1_hsrs();
    // An irregular wavenumber partition from 0 to beyond 115 nm.
    let mut edges = vec![0.0];
    let mut nu = 10.0;
    while nu < 9.0e6 {
        edges.push(nu);
        nu = nu * 1.137 + 33.3;
    }
    edges.push(9.0e6);
    let sum: f64 = edges
        .windows(2)
        .map(|w| s.band_wavenumber(w[0], w[1]))
        .sum();
    assert!((sum / s.total() - 1.0).abs() < 1e-13, "{sum}");
    // Within a bin the integral is linear in the interval.
    let (lo, hi, e, _) = s.bin(500);
    let part = s.band_wavelength(lo + 0.25 * (hi - lo), lo + 0.75 * (hi - lo));
    assert!((part - 0.5 * e * (hi - lo)).abs() < 1e-12 * e * (hi - lo));
}

#[test]
fn per_wavenumber_is_consistent_with_per_wavelength() {
    let s = tsis1_hsrs();
    // A narrow band inside one bin: E_ν dν = E_λ dλ.
    let lambda = 550.3e-9;
    let nu = 1.0 / lambda;
    let dnu = 1e-3 * nu * 1e-4;
    let band = s.band_wavenumber(nu - dnu, nu + dnu);
    let approx = s.per_wavenumber(nu) * 2.0 * dnu;
    assert!((band / approx - 1.0).abs() < 1e-6);
    assert_eq!(s.per_wavelength(1e-9), 0.0);
    // Irradiance and uncertainty are positive throughout.
    for i in (0..s.len()).step_by(997) {
        let (_, _, e, u) = s.bin(i);
        assert!(e > 0.0 && u > 0.0);
    }
}
