//! Soil properties from texture. Model card: `docs/models/soil-properties.md`
//! (tolerances registered there).

use worldsim_coupling::soil::{dry_mineral_conductivity, SoilTexture};
use worldsim_thermo::seawater::{gibbs_si, STANDARD_PRESSURE as P0};
use worldsim_thermo::transport::seawater_thermal_conductivity_si;

#[test]
fn mineral_hydraulics_follow_cosby_regressions() {
    let soil = SoilTexture::new(40.0, 20.0, 0.0);
    let h = soil.hydraulics(0.0);
    // CLM eqs. 7.91, 7.93, 7.96, 7.99 (mm → m, mm/s → m/s).
    let porosity = 0.489 - 0.00126 * 40.0;
    let b = 2.91 + 0.159 * 20.0;
    let psi = -10.0 * 10f64.powf(1.88 - 0.0131 * 40.0) * 1e-3;
    let k = 0.0070556 * 10f64.powf(-0.884 + 0.0153 * 40.0) * 1e-3;
    eprintln!("loam: θ_sat {porosity:.4}, B {b:.3}, ψ_sat {psi:.4} m, k_sat {k:.3e} m/s");
    for (x, y) in [
        (h.porosity, porosity),
        (h.b, b),
        (h.psi_sat, psi),
        (h.k_sat, k),
    ] {
        assert!(((x - y) / y).abs() < 1e-14, "{x} vs {y}");
    }
    // ψ(θ_sat) = ψ_sat, k(θ_sat) = k_sat; both scale as the CH power laws.
    assert_eq!(h.matric_potential(porosity), psi);
    assert!(((h.conductivity(porosity) - k) / k).abs() < 1e-14);
    let half = h.conductivity(0.5 * porosity) / k;
    assert!((half - 0.5f64.powf(2.0 * b + 3.0)).abs() < 1e-15);
}

#[test]
fn organic_soil_takes_peat_properties() {
    let peat = SoilTexture::new(40.0, 20.0, 1.0).hydraulics(0.0);
    assert!((peat.porosity - 0.93).abs() < 1e-15);
    assert!((peat.b - 2.7).abs() < 1e-15);
    assert!((peat.psi_sat + 10.1e-3).abs() < 1e-15);
    assert!((peat.k_sat - 0.28e-3).abs() < 1e-15);
    // Below the percolation threshold the mineral and organic paths are in
    // series (CLM eq. 7.98 with f_perc = 0).
    let mixed = SoilTexture::new(40.0, 20.0, 0.3).hydraulics(0.0);
    let k_min = 0.0070556e-3 * 10f64.powf(-0.884 + 0.0153 * 40.0);
    let series = 1.0 / (0.7 / k_min + 0.3 / 0.28e-3);
    assert!(((mixed.k_sat - series) / series).abs() < 1e-14);
}

#[test]
fn conductivity_spans_dry_to_saturated() {
    let t = 283.15;
    for soil in [
        SoilTexture::new(92.0, 3.0, 0.0),
        SoilTexture::new(40.0, 20.0, 0.0),
        SoilTexture::new(10.0, 60.0, 0.0),
    ] {
        let th = soil.thermal(0.0);
        let n = th.porosity;
        let dry = soil.thermal_conductivity(0.0, 0.0, 0.0, t).unwrap();
        let sat = soil.thermal_conductivity(0.0, n, 0.0, t).unwrap();
        let lw = seawater_thermal_conductivity_si(0.0, t, P0);
        let lsat = th.solid_conductivity.powf(1.0 - n) * lw.powf(n);
        assert_eq!(dry, th.dry_conductivity);
        assert!(((sat - lsat) / lsat).abs() < 1e-14);
        // Monotonic in water content; frozen saturated soil conducts more.
        let mut last = dry;
        for i in 1..=20 {
            let k = soil
                .thermal_conductivity(0.0, n * i as f64 / 20.0, 0.0, t)
                .unwrap();
            assert!(k >= last);
            last = k;
        }
        let frozen = soil.thermal_conductivity(0.0, 0.0, n, 263.15).unwrap();
        assert!(frozen > sat);
        // Heat capacity of saturated soil: solids plus IAPWS water.
        let c = soil.heat_capacity(0.0, n, 0.0, t).unwrap();
        let g = gibbs_si(0.0, t, P0);
        let expect = th.solid_heat_capacity * (1.0 - n) + n * (-t * g.g_tt) / g.g_p;
        assert!(((c - expect) / expect).abs() < 1e-14);
        eprintln!(
            "sand {} clay {}: λ dry {dry:.3}, sat {sat:.3}, frozen {frozen:.3} W/m/K, C_sat {:.3e}",
            soil.sand, soil.clay, c
        );
    }
}

/// Measured dry conductivity of three soils (Xiong et al. 2023, Sci. Rep.
/// 13:10684, Table 1 and text; 20 °C, needle probe) against the
/// Johansen dry-soil relation at their measured bulk densities.
#[test]
fn dry_conductivity_against_measurements() {
    let soils = [
        ("XK-02 sand", 1650.0, 0.21),
        ("NS-06 sandy loam", 1320.0, 0.19),
        ("BC-03 silty clay loam", 1330.0, 0.17),
    ];
    for (name, rho_d, measured) in soils {
        let k = dry_mineral_conductivity(rho_d);
        let err = (k - measured) / measured;
        eprintln!(
            "{name}: model {k:.3} vs measured {measured} W/m/K ({:+.1}%)",
            100.0 * err
        );
        assert!(err.abs() < 0.25);
    }
}
