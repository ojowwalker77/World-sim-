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
