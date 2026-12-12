//! Verification of the Xu & Randall (1996) cloud-cover diagnostic
//! (docs/models/cloud-cover.md).

use worldsim_fluids::cloud_cover::XuRandall;
use worldsim_fluids::primitive::ColumnState;
use worldsim_thermo::humid_air;

/// (R, l, q*, C) from an independent transcription of the Xu–Randall
/// branch of NOAA UFS `sgscloud_radpre.F90` (Python, at points where its
/// clamps are inactive): tools/oracles/cloud_cover_xu_randall.py.
const UFS: [(f64, f64, f64, f64); 8] = [
    (0.9, 0.0001, 0.01, 0.2489148758827475),
    (0.5, 1e-05, 0.02, 0.007992274863673172),
    (0.99, 1e-05, 0.004, 0.1328132554637143),
    (0.7, 0.0005, 0.015, 0.4632530958400234),
    (0.95, 2e-06, 0.0003, 0.04458412345237668),
    (0.3, 1e-06, 0.01, 0.0008412698421764417),
    (0.999, 0.0001, 0.02, 0.8653599396486411),
    (0.8, 0.001, 0.001, 0.9443108238950167),
];

#[test]
fn matches_the_ufs_implementation() {
    // Pre-registered: 1e-13 relative (same formula, different code).
    let xr = XuRandall::default();
    for (r, l, qs, c) in UFS {
        let got = xr.fraction(r, l, qs);
        assert!(((got - c) / c).abs() < 1e-13, "{r} {l} {qs}: {got} vs {c}");
    }
}

#[test]
fn limits_and_monotonicity() {
    let xr = XuRandall::default();
    // Saturated or supersaturated: overcast, with or without condensate.
    assert_eq!(xr.fraction(1.0, 0.0, 0.01), 1.0);
    assert_eq!(xr.fraction(1.2, 1e-4, 0.01), 1.0);
    // No condensate below saturation: clear.
    assert_eq!(xr.fraction(0.95, 0.0, 0.01), 0.0);
    assert_eq!(xr.fraction(0.0, 1e-4, 0.01), 0.0);
    // Bounded by R^p, approached for abundant condensate.
    let c = xr.fraction(0.6, 1.0, 0.01);
    assert!((c - 0.6_f64.powf(0.25)).abs() < 1e-15);
    // Increases with condensate and with humidity.
    let mut last = 0.0;
    for i in 1..200 {
        let c = xr.fraction(0.8, 1e-7 * i as f64, 0.01);
        assert!(c > last && c <= 0.8_f64.powf(0.25));
        last = c;
    }
    let mut last = 0.0;
    for i in 1..1000 {
        let c = xr.fraction(i as f64 / 1000.0, 1e-5, 0.01);
        assert!(c > last && c < 1.0, "{i} {c}");
        last = c;
    }
}

#[test]
fn layer_uses_the_phase_of_the_condensate() {
    let xr = XuRandall::default();
    let (t, p) = (258.15, 6.0e4);
    let ql = humid_air::saturation_specific_humidity_si(t, p, false);
    let qi = humid_air::saturation_specific_humidity_si(t, p, true);
    let q = 0.97 * qi;
    // Liquid only: R over liquid.
    let a = xr.layer(t, p, q, 2e-5, 0.0);
    assert_eq!(a, xr.fraction(q / ql, 2e-5, ql));
    // Ice only: R over ice.
    let b = xr.layer(t, p, q, 0.0, 2e-5);
    assert_eq!(b, xr.fraction(q / qi, 2e-5, qi));
    // Half and half: the condensate-weighted saturation.
    let qm = 0.5 * (ql + qi);
    let c = xr.layer(t, p, q, 1e-5, 1e-5);
    assert!((c - xr.fraction(q / qm, 2e-5, qm)).abs() < 1e-15);
    assert!(a < c && c < b);
    // Ice-supersaturated clear air below freezing is overcast (R ≥ 1 over
    // ice); the same humidity above freezing over liquid is not.
    assert_eq!(xr.layer(t, p, 1.01 * qi, 0.0, 0.0), 1.0);
    let w = 285.0;
    let qw = humid_air::saturation_specific_humidity_si(w, p, false);
    assert_eq!(xr.layer(w, p, 0.99 * qw, 0.0, 0.0), 0.0);
    // Negative condensate (from transport) counts as none.
    assert_eq!(xr.layer(w, p, 0.99 * qw, -1e-6, -1e-6), 0.0);
}

#[test]
fn column_water_paths_are_layer_masses() {
    // q Δp/g per layer, Δp from the σ half levels; fraction per layer.
    let sigma_half = [0.0, 0.2, 0.5, 0.8, 1.0];
    let sigma = [0.1, 0.35, 0.65, 0.9];
    let (ps, g) = (1.0e5, 9.80665);
    let t = [220.0, 250.0, 275.0, 290.0];
    let q: Vec<f64> = t
        .iter()
        .zip(&sigma)
        .map(|(t, s)| 0.98 * humid_air::saturation_specific_humidity_si(*t, s * ps, *t < 273.16))
        .collect();
    let qc = [0.0, 1e-5, 2e-4, 0.0];
    let qi = [3e-6, 5e-5, 0.0, 0.0];
    let zero = [0.0; 4];
    let height = [16e3, 8e3, 3.5e3, 0.8e3];
    let cp = [1004.0; 4];
    let col = ColumnState {
        time: 0.0,
        dt: 0.0,
        lat: 0.0,
        lon: 0.0,
        sigma: &sigma,
        sigma_half: &sigma_half,
        ps,
        u: &zero,
        v: &zero,
        t: &t,
        q: &q,
        cloud_water: &qc,
        cloud_ice: &qi,
        cp: &cp,
        gravity: g,
        r_dry: 287.0,
        cp_dry: 1004.0,
        virtual_factor: 0.608,
        cp_vapour_excess: 850.0,
        height: &height,
        surface: None,
    };
    let xr = XuRandall::default();
    let out = xr.column(&col);
    for k in 0..4 {
        let mass = (sigma_half[k + 1] - sigma_half[k]) * ps / g;
        assert!((out.liquid_water_path[k] - qc[k] * mass).abs() <= 1e-15 * mass);
        assert!((out.ice_water_path[k] - qi[k] * mass).abs() <= 1e-15 * mass);
        let f = xr.layer(t[k], sigma[k] * ps, q[k], qc[k], qi[k]);
        assert_eq!(out.fraction[k], f);
    }
    // Cloudy where there is condensate, clear where there is none.
    assert!(out.fraction[..3].iter().all(|f| *f > 0.0 && *f < 1.0));
    assert_eq!(out.fraction[3], 0.0);
    // A model without cloud species: empty slices give zero paths.
    let dry = ColumnState {
        cloud_water: &[],
        cloud_ice: &[],
        ..col
    };
    let out = xr.column(&dry);
    assert!(out.liquid_water_path.iter().all(|x| *x == 0.0));
    assert!(out.fraction.iter().all(|x| *x == 0.0));
}
