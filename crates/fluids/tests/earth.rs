//! Verification of the Earth atmosphere preset.

use worldsim_fluids::earth;
use worldsim_fluids::primitive::PrimitiveEquations;
use worldsim_thermo::humid_air;
use worldsim_units::prelude::*;
use worldsim_units::si::time::second;

/// Ideal-gas c_p0 of air (Lemmon et al. 2000 via CoolProp 7.x, 'Cp0mass'),
/// tools/oracles/dry_air_cp_coolprop.py.
const COOLPROP_CP0: [(f64, f64); 5] = [
    (200.0, 1002.4048769562258),
    (250.0, 1003.0543324546384),
    (273.15, 1003.6821624422929),
    (300.0, 1004.7760912939265),
    (310.0, 1005.2991248098394),
];

#[test]
fn earth_constants() {
    let p = earth::planet();
    assert_eq!(p.radius, 6_371_008.771_4);
    assert_eq!(p.omega, 7.292_115e-5);
    assert_eq!(p.g, 9.806_65);
    // R_d = R/M_a, CODATA R and CIPM-2007 M_a.
    let air = earth::dry_air();
    assert!((air.r - 8.314_462_618_153_24 / 0.028_965_46).abs() < 1e-12);
}

#[test]
fn dry_air_heat_capacity_matches_lemmon_air() {
    // Our transcription of the Lemmon et al. (2000) ideal-gas part against
    // CoolProp's. CoolProp multiplies by Lemmon's R = 8.314 51, we by
    // CODATA's (5.8e-6 apart). Pre-registered: 1e-5.
    for (t, cp) in COOLPROP_CP0 {
        let ours = earth::dry_air_heat_capacity(t);
        eprintln!(
            "T = {t} K: c_p {ours:.4} vs {cp:.4} J/(kg K) ({:+.2e})",
            ours / cp - 1.0
        );
        assert!((ours / cp - 1.0).abs() < 1e-5);
    }
    let air = earth::dry_air();
    assert_eq!(air.cp, earth::dry_air_heat_capacity(273.15));
}

#[test]
fn earth_atmosphere_runs_with_long_steps_and_keeps_its_water() {
    // The preset at T21 L10 from a resting atmosphere with a pole-to-
    // equator temperature contrast and 80 % relative humidity below
    // σ = 0.3: it spins up winds, clouds and rain. Pre-registered: steps
    // at least 3× the RK4 limit, water (vapour + cloud + precipitation)
    // to 1e-12, no negative water beyond −1e-15, everything finite.
    let half = PrimitiveEquations::uniform_levels(10);
    let mut m = earth::atmosphere(21, &half);
    let t = |lat: f64, s: f64| (300.0 - 40.0 * lat.sin().powi(2)) * s.powf(0.19);
    m.initialize(|_, _| [1.0e5, 0.0], |_, lat, s| [0.0, 0.0, t(lat, s)]);
    m.initialize_humidity(|_, lat, s| {
        if s < 0.3 {
            0.0
        } else {
            let tt = t(lat, s);
            0.8 * humid_air::saturation_specific_humidity_si(tt, s * 1.0e5, tt < 273.16)
        }
    });
    let (w0, _, _) = m.water_budget();
    let dt = m.stable_time_step(1.0).value;
    // The RK4 limit of the same state (Lamb wave + wind).
    let mut rk4 = PrimitiveEquations::new(21, earth::planet(), earth::dry_air(), &half);
    rk4.initialize(|_, _| [1.0e5, 0.0], |_, lat, s| [0.0, 0.0, t(lat, s)]);
    let rk4_dt = rk4.stable_time_step(1.0).value;
    let steps = m.advance_to(Time::new::<second>(2.0 * 86_400.0), Time::new::<second>(dt));
    let (w1, fallen, _) = m.water_budget();
    let cloud = m.cloud_water() + m.cloud_ice();
    let water = (w1 + cloud + fallen - w0) / w0;
    let mut wmin = f64::MAX;
    let mut umax: f64 = 0.0;
    for k in 0..m.levels() {
        let l = m.level(k);
        for x in l.humidity.iter().chain(&l.cloud_water).chain(&l.cloud_ice) {
            wmin = wmin.min(*x);
        }
        for (u, v) in l.u.iter().zip(&l.v) {
            umax = umax.max(u.hypot(*v));
        }
    }
    eprintln!(
        "Earth preset T21 L10, 2 days: {steps} steps of {dt:.0} s (RK4 limit {rk4_dt:.0} s), \
         max wind {umax:.1} m/s, cloud {cloud:.3e} kg, precipitation {fallen:.3e} kg, \
         water {water:.2e}, min water {wmin:.1e}"
    );
    assert!(dt >= 3.0 * rk4_dt);
    assert!(umax.is_finite() && umax > 1.0 && fallen > 0.0);
    assert!(water.abs() < 1e-12 && wmin >= -1e-15, "{water} {wmin}");
}
