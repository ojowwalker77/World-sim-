//! Ice Ih (IAPWS-06), melting and sublimation (IAPWS R14-08), and phase
//! equilibria between ice and fluid water.

use worldsim_thermo::iapws95::WATER;
use worldsim_thermo::ice::{ice_ih, TRIPLE_POINT_PRESSURE, TRIPLE_POINT_TEMPERATURE};
use worldsim_thermo::phase::{
    equilibrium_ph, ice_liquid_equilibrium, ice_vapor_equilibrium, melting_pressure,
    melting_temperature, stable_phase, sublimation_pressure, IcePhase, PhEquilibrium, StablePhase,
    IH_III_LIQUID, III_V_LIQUID, VI_VII_LIQUID, V_VI_LIQUID,
};
use worldsim_thermo::{Equilibrium, ThermoError};
use worldsim_units::prelude::*;
use worldsim_units::si::{
    available_energy::joule_per_kilogram, compressibility_coefficient::per_pascal,
    mass_density::kilogram_per_cubic_meter, pressure::pascal,
    specific_heat_capacity::joule_per_kilogram_kelvin, specific_volume::cubic_meter_per_kilogram,
    temperature_coefficient::per_kelvin, thermodynamic_temperature::kelvin,
};

fn tk(t: f64) -> ThermodynamicTemperature {
    ThermodynamicTemperature::new::<kelvin>(t)
}
fn pa(p: f64) -> Pressure {
    Pressure::new::<pascal>(p)
}
fn jkg(h: f64) -> AvailableEnergy {
    AvailableEnergy::new::<joule_per_kilogram>(h)
}

/// |got − table| ≤ one unit in the `n`-th significant digit of `table`.
#[track_caller]
fn digits(n: i32, what: &str, got: f64, table: f64) {
    let ulp = 10f64.powi(table.abs().log10().floor() as i32 - (n - 1));
    assert!(
        (got - table).abs() <= ulp,
        "{what}: got {got:.14e}, table {table:.12e} (allowed {ulp:.1e})"
    );
}

#[test]
fn iapws06_verification_table() {
    // IAPWS R10-06(2009) Table 6, in SI base units. Printed values carry
    // 9–12 significant digits; each is checked to its last printed digit.
    let a = ice_ih(tk(273.16), pa(611.657)).unwrap();
    digits(
        9,
        "g(Tt)",
        a.gibbs_energy().get::<joule_per_kilogram>(),
        0.611784135,
    );
    digits(
        12,
        "ρ(Tt)",
        a.density().get::<kilogram_per_cubic_meter>(),
        916.709492200,
    );
    digits(
        12,
        "h(Tt)",
        a.enthalpy().get::<joule_per_kilogram>(),
        -0.333444253966e6,
    );
    digits(
        12,
        "s(Tt)",
        a.entropy().get::<joule_per_kilogram_kelvin>(),
        -0.122069433940e4,
    );
    digits(
        12,
        "cp(Tt)",
        a.isobaric_heat_capacity()
            .get::<joule_per_kilogram_kelvin>(),
        0.209678431622e4,
    );
    digits(
        12,
        "u(Tt)",
        a.internal_energy().get::<joule_per_kilogram>(),
        -0.333444921197e6,
    );
    digits(
        8,
        "f(Tt)",
        a.helmholtz_energy().get::<joule_per_kilogram>(),
        -0.55446875e-1,
    );
    digits(
        12,
        "α(Tt)",
        a.thermal_expansion_coefficient().get::<per_kelvin>(),
        0.159863102566e-3,
    );
    digits(
        12,
        "β(Tt)",
        a.pressure_coefficient().value,
        0.135714764659e7,
    );
    digits(
        12,
        "κT(Tt)",
        a.isothermal_compressibility().get::<per_pascal>(),
        0.117793449348e-9,
    );
    digits(
        12,
        "κs(Tt)",
        a.isentropic_compressibility().get::<per_pascal>(),
        0.114161597779e-9,
    );

    let b = ice_ih(tk(273.152519), pa(101_325.0)).unwrap();
    digits(
        11,
        "g(Tm)",
        b.gibbs_energy().get::<joule_per_kilogram>(),
        0.10134274069e3,
    );
    digits(
        12,
        "ρ(Tm)",
        b.density().get::<kilogram_per_cubic_meter>(),
        916.721463419,
    );
    digits(
        12,
        "h(Tm)",
        b.enthalpy().get::<joule_per_kilogram>(),
        -0.333354873637e6,
    );
    digits(
        12,
        "s(Tm)",
        b.entropy().get::<joule_per_kilogram_kelvin>(),
        -0.122076932550e4,
    );
    digits(
        12,
        "cp(Tm)",
        b.isobaric_heat_capacity()
            .get::<joule_per_kilogram_kelvin>(),
        0.209671391024e4,
    );
    digits(
        12,
        "u(Tm)",
        b.internal_energy().get::<joule_per_kilogram>(),
        -0.333465403393e6,
    );
    digits(
        9,
        "f(Tm)",
        b.helmholtz_energy().get::<joule_per_kilogram>(),
        -0.918701567e1,
    );
    digits(
        12,
        "α(Tm)",
        b.thermal_expansion_coefficient().get::<per_kelvin>(),
        0.159841589458e-3,
    );

    let c = ice_ih(tk(100.0), pa(100e6)).unwrap();
    digits(
        12,
        "g(100K)",
        c.gibbs_energy().get::<joule_per_kilogram>(),
        -0.222296513088e6,
    );
    digits(
        12,
        "ρ(100K)",
        c.density().get::<kilogram_per_cubic_meter>(),
        941.678203297,
    );
    digits(
        12,
        "h(100K)",
        c.enthalpy().get::<joule_per_kilogram>(),
        -0.483491635676e6,
    );
    digits(
        12,
        "s(100K)",
        c.entropy().get::<joule_per_kilogram_kelvin>(),
        -0.261195122589e4,
    );
    digits(
        12,
        "cp(100K)",
        c.isobaric_heat_capacity()
            .get::<joule_per_kilogram_kelvin>(),
        0.866333195517e3,
    );
    digits(
        12,
        "u(100K)",
        c.internal_energy().get::<joule_per_kilogram>(),
        -0.589685024936e6,
    );
    digits(
        12,
        "f(100K)",
        c.helmholtz_energy().get::<joule_per_kilogram>(),
        -0.328489902347e6,
    );
    digits(
        12,
        "α(100K)",
        c.thermal_expansion_coefficient().get::<per_kelvin>(),
        0.258495528207e-4,
    );
    digits(
        12,
        "κT(100K)",
        c.isothermal_compressibility().get::<per_pascal>(),
        0.886880048115e-10,
    );
}

#[test]
fn ice_grid_matches_independent_implementation() {
    // iapws package 1.5.5 (`_Ice`), generated by
    // tools/thermo/gen_iapws_ice_reference.py.
    let text = include_str!("data/iapws_pkg_ice_ih.csv");
    let mut n = 0;
    for line in text
        .lines()
        .filter(|l| !l.starts_with('#') && !l.starts_with("T_K"))
    {
        let r: Vec<f64> = line.split(',').map(|x| x.parse().unwrap()).collect();
        let s = ice_ih(tk(r[0]), pa(r[1])).unwrap();
        let tag = format!("T={} p={}", r[0], r[1]);
        // g, h, u pass through zero-ish values; floor of 1e-9 J/kg.
        let close = |what: &str, got: f64, want: f64, floor: f64| {
            assert!(
                (got - want).abs() <= 1e-11 * want.abs() + floor,
                "{tag} {what}: {got:e} vs {want:e}"
            );
        };
        close(
            "g",
            s.gibbs_energy().get::<joule_per_kilogram>(),
            r[2],
            1e-6,
        );
        close(
            "ρ",
            s.density().get::<kilogram_per_cubic_meter>(),
            r[3],
            0.0,
        );
        close("h", s.enthalpy().get::<joule_per_kilogram>(), r[4], 1e-6);
        close(
            "s",
            s.entropy().get::<joule_per_kilogram_kelvin>(),
            r[5],
            1e-9,
        );
        close(
            "cp",
            s.isobaric_heat_capacity()
                .get::<joule_per_kilogram_kelvin>(),
            r[6],
            0.0,
        );
        close(
            "u",
            s.internal_energy().get::<joule_per_kilogram>(),
            r[7],
            1e-6,
        );
        close(
            "α",
            s.thermal_expansion_coefficient().get::<per_kelvin>(),
            r[8],
            1e-20,
        );
        close(
            "κT",
            s.isothermal_compressibility().get::<per_pascal>(),
            r[9],
            0.0,
        );
        close(
            "κs",
            s.isentropic_compressibility().get::<per_pascal>(),
            r[10],
            0.0,
        );
        n += 1;
    }
    assert!(n >= 90);
}

#[test]
fn ice_properties_are_derivatives_of_g() {
    // s = −∂g/∂T, v = ∂g/∂p, c_p = T ∂s/∂T, α v = ∂v/∂T: central differences
    // with Richardson extrapolation must reproduce the analytic values.
    let g = |t: f64, p: f64| ice_ih(tk(t), pa(p)).unwrap();
    for (t, p) in [(100.0, 1e5), (200.0, 1e7), (260.0, 1e8), (273.0, 101_325.0)] {
        let rich = |f: &dyn Fn(f64) -> f64, h: f64| {
            let d = |h: f64| (f(h) - f(-h)) / (2.0 * h);
            (4.0 * d(h / 2.0) - d(h)) / 3.0
        };
        let s = g(t, p).entropy().get::<joule_per_kilogram_kelvin>();
        let ds = -rich(
            &|h| g(t + h, p).gibbs_energy().get::<joule_per_kilogram>(),
            0.1,
        );
        assert!((ds - s).abs() < 1e-7 * s.abs(), "s at {t},{p}: {ds} vs {s}");
        let v = g(t, p).specific_volume().get::<cubic_meter_per_kilogram>();
        let dv = rich(
            &|h| g(t, p + h).gibbs_energy().get::<joule_per_kilogram>(),
            1e4,
        );
        assert!((dv - v).abs() < 1e-8 * v, "v at {t},{p}: {dv} vs {v}");
        let cp = g(t, p)
            .isobaric_heat_capacity()
            .get::<joule_per_kilogram_kelvin>();
        let dcp = t * rich(
            &|h| g(t + h, p).entropy().get::<joule_per_kilogram_kelvin>(),
            0.1,
        );
        assert!((dcp - cp).abs() < 1e-7 * cp, "cp at {t},{p}: {dcp} vs {cp}");
        let a = g(t, p).thermal_expansion_coefficient().get::<per_kelvin>() * v;
        let da = rich(
            &|h| {
                g(t + h, p)
                    .specific_volume()
                    .get::<cubic_meter_per_kilogram>()
            },
            0.1,
        );
        assert!(
            (da - a).abs() < 1e-6 * a.abs(),
            "αv at {t},{p}: {da} vs {a}"
        );
    }
}

#[test]
fn ice_validity_range_is_enforced() {
    assert!(matches!(
        ice_ih(tk(280.0), pa(1e5)),
        Err(ThermoError::OutsideValidity { .. })
    ));
    assert!(matches!(
        ice_ih(tk(200.0), pa(3e8)),
        Err(ThermoError::OutsideValidity { .. })
    ));
    assert!(ice_ih(tk(1.0), pa(1e5)).is_ok());
}

#[test]
fn triple_point_shares_one_gibbs_energy() {
    // IAPWS-06 was referenced to IAPWS-95: at the triple point all three
    // phases have the same g. The residual reflects the 2 mPa difference
    // between the experimental p_t (611.657 Pa) and IAPWS-95's 611.655 Pa.
    let (t, p) = (TRIPLE_POINT_TEMPERATURE, TRIPLE_POINT_PRESSURE);
    let gi = ice_ih(tk(t), pa(p))
        .unwrap()
        .gibbs_energy()
        .get::<joule_per_kilogram>();
    let sat = WATER.saturation_at_temperature(tk(t)).unwrap();
    let gl = sat.liquid.gibbs_energy().get::<joule_per_kilogram>();
    let gv = sat.vapor.gibbs_energy().get::<joule_per_kilogram>();
    assert!((gi - gl).abs() < 1e-3, "g_ice {gi} g_liq {gl}");
    assert!((gi - gv).abs() < 1e-3, "g_ice {gi} g_vap {gv}");
}

#[test]
fn normal_melting_point_and_latent_heat() {
    // IAPWS-06 Table 6 uses T_m = 273.152519 K at 101 325 Pa, the IAPWS-95
    // consistent normal melting point.
    let il = ice_liquid_equilibrium(pa(101_325.0)).unwrap();
    let t = il.temperature().get::<kelvin>();
    assert!((t - 273.152519).abs() < 1e-6, "T_m = {t}");
    // Enthalpy of fusion: 333.4 kJ/kg (Feistel & Wagner 2006, §5).
    let lf = il.enthalpy_of_fusion().get::<joule_per_kilogram>();
    assert!((lf - 333.4e3).abs() < 0.1e3, "L_f = {lf}");
    // Ice floats: liquid is denser at the melting point.
    assert!(il.liquid.density() > il.ice.density());
}

#[test]
fn r14_08_check_values() {
    // R14-08(2011) Table 3, six significant digits.
    let m = |ice, t: f64| melting_pressure(ice, tk(t)).unwrap().get::<pascal>() / 1e6;
    digits(6, "p_m Ih 260 K", m(IcePhase::Ih, 260.0), 138.268);
    digits(6, "p_m III 254 K", m(IcePhase::III, 254.0), 268.685);
    digits(6, "p_m V 265 K", m(IcePhase::V, 265.0), 479.640);
    digits(6, "p_m VI 320 K", m(IcePhase::VI, 320.0), 1356.76);
    digits(6, "p_m VII 550 K", m(IcePhase::VII, 550.0), 6308.71);
    let ps = sublimation_pressure(tk(230.0)).unwrap().get::<pascal>();
    digits(6, "p_sub 230 K", ps, 8.94735);
}

#[test]
fn r14_08_curves_meet_at_the_triple_points() {
    // Each curve reaches its triple-point pressure; neighbours agree there.
    let m = |ice, t: f64| melting_pressure(ice, tk(t)).unwrap().get::<pascal>();
    let close = |a: f64, b: f64, what: &str| {
        assert!((a / b - 1.0).abs() < 2e-3, "{what}: {a} vs {b}");
    };
    close(
        m(IcePhase::Ih, IH_III_LIQUID.0),
        IH_III_LIQUID.1,
        "Ih at Ih–III–L",
    );
    close(
        m(IcePhase::III, III_V_LIQUID.0),
        III_V_LIQUID.1,
        "III at III–V–L",
    );
    close(m(IcePhase::V, V_VI_LIQUID.0), V_VI_LIQUID.1, "V at V–VI–L");
    close(
        m(IcePhase::VI, VI_VII_LIQUID.0),
        VI_VII_LIQUID.1,
        "VI at VI–VII–L",
    );
    assert_eq!(
        m(IcePhase::Ih, TRIPLE_POINT_TEMPERATURE),
        TRIPLE_POINT_PRESSURE
    );
    let ps = sublimation_pressure(tk(TRIPLE_POINT_TEMPERATURE))
        .unwrap()
        .get::<pascal>();
    assert!((ps - TRIPLE_POINT_PRESSURE).abs() < 1e-9 * ps);
    // melting_temperature inverts every segment.
    for (ice, t) in [
        (IcePhase::Ih, 262.0),
        (IcePhase::III, 253.0),
        (IcePhase::V, 270.0),
        (IcePhase::VI, 330.0),
        (IcePhase::VII, 600.0),
    ] {
        let (found, tm) = melting_temperature(pa(m(ice, t))).unwrap();
        assert_eq!(found, ice);
        assert!((tm.get::<kelvin>() - t).abs() < 1e-9, "{ice:?}: {tm:?}");
    }
}

#[test]
fn gibbs_equilibria_agree_with_r14_08() {
    // Two independent routes to the same curves: equal g from IAPWS-06 +
    // IAPWS-95, and the R14-08 correlations. R14-08 states its melting
    // pressures are consistent with IAPWS-95/IAPWS-06 within their
    // uncertainty. Measured: melting T within 0.5 mK from p_t to 208.566 MPa
    // (0.2 µK at 1 atm), sublimation p within 4.4e-5 from 251 K to 273 K.
    for p in [
        TRIPLE_POINT_PRESSURE,
        1e3,
        101_325.0,
        1e6,
        1e7,
        5e7,
        1e8,
        1.5e8,
        2e8,
        IH_III_LIQUID.1,
    ] {
        let t_gibbs = ice_liquid_equilibrium(pa(p))
            .unwrap()
            .temperature()
            .get::<kelvin>();
        let (_, t_r14) = melting_temperature(pa(p)).unwrap();
        let d = t_gibbs - t_r14.get::<kelvin>();
        assert!(
            d.abs() < 1e-3,
            "p = {p}: Gibbs {t_gibbs} vs R14-08 {t_r14:?}"
        );
    }
    for t in [251.165, 255.0, 260.0, 265.0, 270.0, 273.0, 273.16] {
        let p_gibbs = ice_vapor_equilibrium(tk(t))
            .unwrap()
            .pressure()
            .get::<pascal>();
        let p_r14 = sublimation_pressure(tk(t)).unwrap().get::<pascal>();
        assert!(
            (p_gibbs / p_r14 - 1.0).abs() < 1e-4,
            "T = {t}: {p_gibbs} vs {p_r14}"
        );
    }
}

#[test]
fn melting_curve_obeys_clausius_clapeyron_with_negative_slope() {
    // dp/dT = Δh/(T Δv) < 0 for ice Ih: ice is less dense than water, so
    // pressure lowers the melting point (the regelation anomaly).
    for p in [1e5, 5e7, 1.5e8] {
        let il = ice_liquid_equilibrium(pa(p)).unwrap();
        let t = il.temperature().get::<kelvin>();
        let dp = 1e3;
        let tp = ice_liquid_equilibrium(pa(p + dp))
            .unwrap()
            .temperature()
            .get::<kelvin>();
        let tm = ice_liquid_equilibrium(pa(p - dp))
            .unwrap()
            .temperature()
            .get::<kelvin>();
        let slope = 2.0 * dp / (tp - tm);
        let dh = il.enthalpy_of_fusion().get::<joule_per_kilogram>();
        let dv = (il.liquid.specific_volume() - il.ice.specific_volume())
            .get::<cubic_meter_per_kilogram>();
        let cc = dh / (t * dv);
        assert!(cc < 0.0);
        assert!((slope / cc - 1.0).abs() < 1e-6, "p={p}: {slope} vs {cc}");
    }
}

#[test]
fn stable_phase_map() {
    let kind = |t: f64, p: f64| match stable_phase(tk(t), pa(p)) {
        Ok(StablePhase::IceIh(_)) => "ice Ih",
        Ok(StablePhase::Liquid(_)) => "liquid",
        Ok(StablePhase::Vapor(_)) => "vapour",
        Ok(StablePhase::Supercritical(_)) => "supercritical",
        Err(ThermoError::UnsupportedIcePhase) => "high-pressure ice",
        Err(ThermoError::OutsideValidity { .. }) => "outside",
        Err(e) => panic!("{t} {p}: {e}"),
    };
    assert_eq!(kind(263.15, 101_325.0), "ice Ih");
    assert_eq!(kind(283.15, 101_325.0), "liquid");
    assert_eq!(kind(263.15, 100.0), "vapour"); // p_sub(263.15 K) ≈ 260 Pa
    assert_eq!(kind(263.15, 300.0), "ice Ih");
    assert_eq!(kind(373.0, 101_325.0), "liquid");
    assert_eq!(kind(374.0, 101_325.0), "vapour");
    assert_eq!(kind(700.0, 3e7), "supercritical");
    assert_eq!(kind(272.0, 2e7), "liquid"); // pressure melting: T_m(20 MPa) ≈ 271.6 K
    assert_eq!(kind(271.0, 2e7), "ice Ih");
    assert_eq!(kind(290.0, 1e9), "high-pressure ice"); // ice VI below ≈ 300 K
    assert_eq!(kind(320.0, 1e9), "liquid");
    assert_eq!(kind(200.0, 1e5), "ice Ih");
    assert_eq!(kind(200.0, 1e-3), "outside"); // vapour below the fluid range
                                              // The boundary is exactly where the Gibbs energies cross.
    let tm = ice_liquid_equilibrium(pa(101_325.0))
        .unwrap()
        .temperature()
        .get::<kelvin>();
    assert_eq!(kind(tm - 1e-6, 101_325.0), "ice Ih");
    assert_eq!(kind(tm + 1e-6, 101_325.0), "liquid");
}

#[test]
fn heating_ice_to_steam_at_one_atmosphere() {
    // Walk h from cold ice to hot steam at 101 325 Pa. T must never fall,
    // stay flat on the two plateaus, and every state must return h.
    let p = 101_325.0;
    let h_start = ice_ih(tk(250.0), pa(p))
        .unwrap()
        .enthalpy()
        .get::<joule_per_kilogram>();
    let h_end = WATER
        .state_tp(tk(400.0), pa(p))
        .unwrap()
        .enthalpy()
        .get::<joule_per_kilogram>();
    let tm = 273.152519;
    let tb = WATER
        .saturation_at_pressure(pa(p))
        .unwrap()
        .temperature()
        .get::<kelvin>();
    let mut last_t = 0.0;
    let (mut saw_melt, mut saw_boil) = (false, false);
    let n = 400;
    for i in 0..=n {
        let h = h_start + (h_end - h_start) * i as f64 / n as f64;
        let eq = equilibrium_ph(pa(p), jkg(h)).unwrap();
        let t = eq.temperature().get::<kelvin>();
        assert!(t >= last_t - 1e-9, "T fell at h = {h}: {t} < {last_t}");
        last_t = t;
        let h_back = match eq {
            PhEquilibrium::IceIh(i) => i.enthalpy(),
            PhEquilibrium::IceLiquid {
                phases,
                liquid_fraction,
            } => {
                saw_melt = true;
                assert!((t - tm).abs() < 1e-6);
                phases.ice.enthalpy() * (1.0 - liquid_fraction)
                    + phases.liquid.enthalpy() * liquid_fraction
            }
            PhEquilibrium::LiquidVapor(tp) => {
                saw_boil = true;
                assert!((t - tb).abs() < 1e-9);
                tp.enthalpy()
            }
            PhEquilibrium::Fluid(s) => s.enthalpy(),
            PhEquilibrium::IceVapor { .. } => panic!("no sublimation above p_t"),
        }
        .get::<joule_per_kilogram>();
        assert!(
            (h_back - h).abs() < 1e-9 * h_end,
            "h round trip: {h_back} vs {h}"
        );
    }
    assert!(saw_melt && saw_boil);
}

#[test]
fn heating_ice_below_the_triple_point_sublimates() {
    // At 300 Pa (below p_t) ice turns straight into vapour.
    let p = 300.0;
    let h0 = ice_ih(tk(240.0), pa(p))
        .unwrap()
        .enthalpy()
        .get::<joule_per_kilogram>();
    let mut saw_sub = false;
    for i in 0..=100 {
        let h = h0 + 3.2e6 * i as f64 / 100.0;
        match equilibrium_ph(pa(p), jkg(h)).unwrap() {
            PhEquilibrium::IceVapor {
                phases,
                vapor_fraction,
            } => {
                saw_sub = true;
                assert!((0.0..=1.0).contains(&vapor_fraction));
                let ls = phases.enthalpy_of_sublimation().get::<joule_per_kilogram>();
                // ≈ 2.83 MJ/kg near 265 K.
                assert!((ls - 2.835e6).abs() < 0.01e6, "L_s = {ls}");
            }
            PhEquilibrium::IceIh(_) | PhEquilibrium::Fluid(_) => {}
            other => panic!("unexpected {other:?}"),
        }
    }
    assert!(saw_sub);
}

#[test]
fn high_pressure_cold_enthalpy_is_refused() {
    // At 500 MPa the liquid freezes to ice V near 262 K; colder enthalpies
    // have no property model.
    let p = 5e8;
    let h_liq = WATER
        .state_tp(tk(300.0), pa(p))
        .unwrap()
        .enthalpy()
        .get::<joule_per_kilogram>();
    assert!(matches!(
        equilibrium_ph(pa(p), jkg(h_liq)).unwrap(),
        PhEquilibrium::Fluid(_)
    ));
    assert!(matches!(
        equilibrium_ph(pa(p), jkg(h_liq - 2e5)),
        Err(ThermoError::UnsupportedIcePhase)
    ));
}

#[test]
fn density_internal_energy_round_trip() {
    // (ρ, u) → state → (ρ, u) for compressed liquid, vapour, supercritical
    // fluid and inside the vapour dome.
    let cases = [
        (300.0, 1000.0),
        (500.0, 1.0),
        (1500.0, 50.0),
        (373.15, 10.0), // two-phase
        (550.0, 300.0), // two-phase
        (647.0, 322.0), // near critical, two-phase
        (300.0, 997.0), // liquid near 1 atm
    ];
    for (t, rho) in cases {
        let target = match WATER
            .equilibrium(tk(t), MassDensity::new::<kilogram_per_cubic_meter>(rho))
            .unwrap()
        {
            Equilibrium::SinglePhase(s) => s.internal_energy(),
            Equilibrium::TwoPhase(tp) => tp.internal_energy(),
        };
        let eq = WATER
            .equilibrium_rho_u(MassDensity::new::<kilogram_per_cubic_meter>(rho), target)
            .unwrap_or_else(|e| panic!("{t} {rho}: {e}"));
        let (t_back, u_back) = match eq {
            Equilibrium::SinglePhase(s) => (s.temperature(), s.internal_energy()),
            Equilibrium::TwoPhase(tp) => (tp.temperature(), tp.internal_energy()),
        };
        assert!(
            (t_back.get::<kelvin>() - t).abs() < 1e-8 * t,
            "{t} {rho}: T {t_back:?}"
        );
        let du = (u_back - target).get::<joule_per_kilogram>();
        assert!(du.abs() < 1e-6, "{t} {rho}: Δu {du}");
    }
    // Colder than the triple point at this density: ice would form.
    let u_cold = WATER
        .state_tp(tk(280.0), pa(1e5))
        .unwrap()
        .internal_energy()
        - jkg(1e5);
    assert!(matches!(
        WATER.equilibrium_rho_u(MassDensity::new::<kilogram_per_cubic_meter>(1000.0), u_cold),
        Err(ThermoError::SolidPhase)
    ));
}
