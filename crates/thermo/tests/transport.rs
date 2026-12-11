//! Water viscosity (IAPWS R12-08) and thermal conductivity (IAPWS R15-11)
//! against the releases' check tables, plus ice Ih conductivity.

use worldsim_thermo::transport::{
    ice_ih_thermal_conductivity, thermal_conductivity_si, viscosity_si, water_thermal_conductivity,
    water_viscosity,
};
use worldsim_units::prelude::*;
use worldsim_units::si::{
    dynamic_viscosity::pascal_second, mass_density::kilogram_per_cubic_meter,
    thermal_conductivity::watt_per_meter_kelvin, thermodynamic_temperature::kelvin,
};

/// |got − table| ≤ half a unit in the last printed decimal place.
#[track_caller]
fn printed(decimals: i32, what: &str, got: f64, table: f64) {
    let tol = 0.5 * 10f64.powi(-decimals);
    assert!(
        (got - table).abs() <= tol * (1.0 + 1e-9),
        "{what}: got {got:.10}, table {table} (±{tol:e})"
    );
}

/// R12-08 Table 4 (μ̄₂ = 1), μ in µPa s, printed to 6 decimals.
#[test]
fn r12_08_table4_viscosity_without_critical_enhancement() {
    let table = [
        (298.15, 998.0, 889.735100),
        (298.15, 1200.0, 1437.649467),
        (373.15, 1000.0, 307.883622),
        (433.15, 1.0, 14.538324),
        (433.15, 1000.0, 217.685358),
        (873.15, 1.0, 32.619287),
        (873.15, 100.0, 35.802262),
        (873.15, 600.0, 77.430195),
        (1173.15, 1.0, 44.217245),
        (1173.15, 100.0, 47.640433),
        (1173.15, 400.0, 64.154608),
    ];
    for (t, rho, mu) in table {
        printed(
            6,
            &format!("mu({t}, {rho})"),
            viscosity_si(t, rho, false) * 1e6,
            mu,
        );
    }
}

/// R12-08 Table 5: the critical region at T = 647.35 K, with μ̄₂ from
/// IAPWS-95 (∂ρ/∂p)_T.
#[test]
fn r12_08_table5_viscosity_critical_region() {
    let table = [
        (122.0, 25.520677),
        (222.0, 31.337589),
        (272.0, 36.228143),
        (322.0, 42.961579),
        (372.0, 45.688204),
        (422.0, 49.436256),
    ];
    for (rho, mu) in table {
        printed(
            6,
            &format!("mu(647.35, {rho})"),
            viscosity_si(647.35, rho, true) * 1e6,
            mu,
        );
    }
}

/// R15-11 Table 4 (λ̄₂ = 0), λ in mW/(m K).
#[test]
fn r15_11_table4_conductivity_without_critical_enhancement() {
    let table = [
        (298.15, 0.0, 18.4341883, 7),
        (298.15, 998.0, 607.712868, 6),
        (298.15, 1200.0, 799.038144, 6),
        (873.15, 0.0, 79.1034659, 7),
    ];
    for (t, rho, l, d) in table {
        printed(
            d,
            &format!("lambda({t}, {rho})"),
            thermal_conductivity_si(t, rho, false) * 1e3,
            l,
        );
    }
}

/// R15-11 Table 5: the critical region at T = 647.35 K, with λ̄₂.
#[test]
fn r15_11_table5_conductivity_critical_region() {
    let table = [
        (1.0, 51.9298924, 7),
        (122.0, 130.922885, 6),
        (222.0, 367.787459, 6),
        (272.0, 757.959776, 6),
        (322.0, 1443.75556, 5),
        (372.0, 650.319402, 6),
        (422.0, 448.883487, 6),
        (750.0, 600.961346, 6),
    ];
    for (rho, l, d) in table {
        printed(
            d,
            &format!("lambda(647.35, {rho})"),
            thermal_conductivity_si(647.35, rho, true) * 1e3,
            l,
        );
    }
}

/// Away from the critical point the enhancements are negligible: μ̄₂ = 1
/// to < 0.0051 % (R12-08) and λ̄₂ small in liquid at ambient conditions.
#[test]
fn enhancements_vanish_far_from_critical_point() {
    for (t, rho) in [
        (298.15, 997.0),
        (373.15, 958.0),
        (500.0, 5.0),
        (900.0, 50.0),
    ] {
        let a = viscosity_si(t, rho, true);
        let b = viscosity_si(t, rho, false);
        assert!(((a - b) / b).abs() < 5.1e-5, "mu2 at ({t}, {rho})");
        let a = thermal_conductivity_si(t, rho, true);
        let b = thermal_conductivity_si(t, rho, false);
        assert!(
            ((a - b) / b).abs() < 2e-2,
            "lambda2 at ({t}, {rho}): {}",
            (a - b) / b
        );
    }
}

#[test]
fn checked_interfaces_and_ranges() {
    let tk = |t: f64| ThermodynamicTemperature::new::<kelvin>(t);
    let rho = |r: f64| MassDensity::new::<kilogram_per_cubic_meter>(r);
    // Liquid water at 25 °C, 1 atm (ρ = 997.047 kg/m³): μ ≈ 0.890 mPa s,
    // λ ≈ 0.607 W/(m K).
    let mu = water_viscosity(tk(298.15), rho(997.047))
        .unwrap()
        .get::<pascal_second>();
    assert!((mu - 8.90e-4).abs() < 1e-6, "{mu}");
    let k = water_thermal_conductivity(tk(298.15), rho(997.047))
        .unwrap()
        .get::<watt_per_meter_kelvin>();
    assert!((k - 0.6067).abs() < 1e-3, "{k}");
    // Above 1173.15 K, and at 2 GPa: outside.
    assert!(water_viscosity(tk(1200.0), rho(1.0)).is_err());
    assert!(water_viscosity(tk(373.15), rho(1300.0)).is_err());
    // Ice Ih: 612/T, 2.24 W/(m K) at the melting point.
    let ki = ice_ih_thermal_conductivity(tk(273.15))
        .unwrap()
        .get::<watt_per_meter_kelvin>();
    assert!((ki - 612.0 / 273.15).abs() < 1e-15);
    assert!(ice_ih_thermal_conductivity(tk(280.0)).is_err());
    assert!(ice_ih_thermal_conductivity(tk(20.0)).is_err());
}

mod seawater {
    use worldsim_thermo::transport::{
        seawater_conductivity_excess_si, seawater_thermal_conductivity,
        seawater_thermal_conductivity_si, seawater_viscosity, seawater_viscosity_si,
        thermal_conductivity_si, viscosity_si,
    };
    use worldsim_units::prelude::*;
    use worldsim_units::si::{
        dynamic_viscosity::pascal_second, pressure::pascal, ratio::ratio,
        thermal_conductivity::watt_per_meter_kelvin, thermodynamic_temperature::kelvin,
    };

    fn args(s: f64, t: f64, p: f64) -> (Ratio, ThermodynamicTemperature, Pressure) {
        (
            Ratio::new::<ratio>(s),
            ThermodynamicTemperature::new::<kelvin>(t),
            Pressure::new::<pascal>(p),
        )
    }

    /// IAPWS G10-15 Table 2: λ_w, λ and λ − λ_w, printed to 9 decimals
    /// (W/(m K)). Tolerance: half a unit of the last printed digit.
    #[test]
    fn g10_15_table2() {
        let table = [
            (0.035, 293.15, 0.1, 0.598011575, 0.593825535, -0.004186040),
            (0.035, 293.15, 120.0, 0.656010299, 0.651692949, -0.004317350),
            (0.035, 333.15, 0.1, 0.650999590, 0.646875533, -0.004124057),
            (0.035, 333.15, 120.0, 0.706748952, 0.702484548, -0.004264405),
            (0.100, 293.15, 0.1, 0.598011575, 0.584191754, -0.013819821),
            (0.100, 373.15, 1.0, 0.677721421, 0.664627314, -0.013094107),
            (0.120, 293.15, 0.1, 0.598011575, 0.581006273, -0.017005302),
            (0.120, 293.15, 120.0, 0.656010299, 0.635815483, -0.020194816),
            (0.120, 333.15, 120.0, 0.706748952, 0.687026483, -0.019722469),
        ];
        let tol = 0.5e-9 * (1.0 + 1e-9);
        for (s, t, pm, lw, l, dl) in table {
            let p = pm * 1e6;
            let d = seawater_conductivity_excess_si(s, t, p);
            assert!(
                (d - dl).abs() <= tol,
                "dlambda({s},{t},{pm}): {d:.12} vs {dl}"
            );
            let (sa, tt, pp) = args(s, t, p);
            let total = seawater_thermal_conductivity(sa, tt, pp)
                .unwrap()
                .get::<watt_per_meter_kelvin>();
            let (_, tt0, _) = args(0.0, t, p);
            let water = seawater_thermal_conductivity(Ratio::new::<ratio>(0.0), tt0, pp)
                .unwrap()
                .get::<watt_per_meter_kelvin>();
            assert!(
                (water - lw).abs() <= tol,
                "lambda_w({t},{pm}): {water:.12} vs {lw}"
            );
            assert!(
                (total - l).abs() <= tol,
                "lambda({s},{t},{pm}): {total:.12} vs {l}"
            );
        }
    }

    /// Sharqawy et al. (2010) eq. 22 total viscosity at 0.1 MPa, with their
    /// own pure-water fit (an IAPWS-2008 fit), against ours with IAPWS
    /// R12-08 for μ_w. Same salinity ratio, so the difference is the μ_w
    /// fit; bound 0.5 % (their ±1.5 % accuracy is for the data).
    #[test]
    fn viscosity_matches_sharqawy_2010() {
        let sharqawy = |t: f64, s: f64| {
            let tc = t - 273.15;
            let mu_w = 4.284_432_447_7e-5
                + 1.0 / (1.570_038_646_4e-1 * (tc + 6.499_262_005e1).powi(2) - 9.129_649_665_7e1);
            let a = 1.540_913_604 + 1.998_111_720_8e-2 * tc - 9.520_386_586_4e-5 * tc * tc;
            let b = 7.973_931_822_3 - 7.561_456_888_1e-2 * tc + 4.723_701_107_4e-4 * tc * tc;
            mu_w * (1.0 + a * s + b * s * s)
        };
        let mut worst = 0.0f64;
        for t in [274.15, 283.15, 293.15, 313.15, 333.15, 353.15] {
            for s in [0.0, 0.01, 0.035, 0.07, 0.1, 0.15] {
                let (sa, tt, pp) = args(s, t, 101_325.0);
                let mu = seawater_viscosity(sa, tt, pp)
                    .unwrap()
                    .get::<pascal_second>();
                let r = sharqawy(t, s);
                worst = worst.max(((mu - r) / r).abs());
            }
        }
        eprintln!("seawater viscosity vs Sharqawy 2010: {worst:.2e}");
        assert!(worst < 5e-3);
    }

    /// The fast ocean kernels (IAPWS-09 density) against the checked
    /// functions (IAPWS-95 density) over the ocean range; bound 1e-6.
    #[test]
    fn ocean_kernels_match_checked_functions() {
        let mut worst = 0.0f64;
        for t in [271.15, 273.15, 283.15, 298.15, 313.15] {
            for pm in [0.101325, 10.0, 50.0, 100.0] {
                for s in [0.0, 0.035, 0.042] {
                    let p = pm * 1e6;
                    if t < 273.15 {
                        continue;
                    }
                    let (sa, tt, pp) = args(s, t, p);
                    let a = seawater_viscosity(sa, tt, pp)
                        .unwrap()
                        .get::<pascal_second>();
                    let b = seawater_viscosity_si(s, t, p);
                    worst = worst.max(((a - b) / a).abs());
                    let a = seawater_thermal_conductivity(sa, tt, pp)
                        .unwrap()
                        .get::<watt_per_meter_kelvin>();
                    let b = seawater_thermal_conductivity_si(s, t, p);
                    worst = worst.max(((a - b) / a).abs());
                }
            }
        }
        eprintln!("ocean kernels vs checked: {worst:.2e}");
        assert!(worst < 1e-6);
    }

    /// At S = 0 the seawater functions reduce to pure water.
    #[test]
    fn zero_salinity_is_pure_water() {
        assert_eq!(seawater_conductivity_excess_si(0.0, 293.15, 1e5), 0.0);
        let rho = 998.207;
        let a = seawater_viscosity_si(0.0, 293.15, 101_325.0);
        let b = viscosity_si(293.15, rho, false);
        assert!(((a - b) / b).abs() < 1e-5);
        let a = seawater_thermal_conductivity_si(0.0, 293.15, 101_325.0);
        let b = thermal_conductivity_si(293.15, rho, false);
        assert!(((a - b) / b).abs() < 1e-5);
        let (sa, tt, pp) = args(0.2, 293.15, 1e5);
        assert!(seawater_thermal_conductivity(sa, tt, pp).is_err());
        assert!(seawater_viscosity(sa, tt, pp).is_err());
    }
}
