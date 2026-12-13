//! Verification of the warm-rain cloud microphysics (Kessler 1969 in the
//! form of Klemp & Wilhelmson 1978). Tolerances pre-registered in
//! `docs/models/clouds.md`.

use worldsim_fluids::clouds::{
    cloud_adjustment, evaporate_liquid, evaporation_rate, gamma, rain_content, terminal_velocity,
    MicrophysicsColumn, SimpleIce, WarmRain, HOMOGENEOUS_FREEZING,
};
use worldsim_fluids::primitive::Moisture;
use worldsim_thermo::humid_air;

const CPD: f64 = 1004.5;
const R: f64 = 287.0;

fn cpv() -> f64 {
    Moisture::water_vapour().cp_vapour
}

fn qs(t: f64, p: f64) -> f64 {
    humid_air::saturation_specific_humidity_si(t, p, false)
}

fn lv(t: f64) -> f64 {
    humid_air::latent_heat_vaporization_si(t)
}

#[test]
fn conversion_is_the_exact_solution_of_the_kessler_rate_equation() {
    // dr_c/dt = −k₁ max(r_c − a, 0) − k₂ r_r^0.875 r_c, integrated with
    // RK4 at 10⁻³ s (with the switch at a resolved by the small step).
    let w = WarmRain::default();
    let rk4 = |rc0: f64, rr: f64, dt: f64| {
        let f = |r: f64| {
            -w.autoconversion_rate * (r - w.autoconversion_threshold).max(0.0)
                - w.accretion_rate * rr.powf(0.875) * r
        };
        let n = (dt / 1e-3) as usize;
        let h = dt / n as f64;
        let mut r = rc0;
        for _ in 0..n {
            let k1 = f(r);
            let k2 = f(r + 0.5 * h * k1);
            let k3 = f(r + 0.5 * h * k2);
            let k4 = f(r + h * k3);
            r += h / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
        }
        r
    };
    for (rc, rr, dt) in [
        (3e-3, 0.0, 600.0),  // autoconversion only, stays above a
        (3e-3, 1e-4, 900.0), // crosses a during the step
        (1.5e-3, 1e-3, 300.0),
        (5e-4, 5e-4, 600.0), // below a: accretion only
        (2e-3, 2e-5, 60.0),
    ] {
        let exact = w.convert(rc, rr, dt);
        let num = rk4(rc, rr, dt);
        let err = ((exact - num) / num).abs();
        eprintln!("r_c {rc:e}, r_r {rr:e}, Δt {dt}: {exact:.6e} vs RK4 {num:.6e} ({err:.1e})");
        assert!(err < 1e-7, "{exact} {num}");
    }
    // Without rain, cloud water tends to the threshold and never below it.
    assert!(w.convert(5e-3, 0.0, 1e6) >= w.autoconversion_threshold);
}

#[test]
fn rates_match_the_dcmip_reference_code() {
    // The KW78 expressions written as in the DCMIP-2016 kessler.f90
    // (ρ in g cm⁻³ via r = 0.001ρ, p through pc = 3.8/p[hPa]).
    let (rho, rho0, p): (f64, f64, f64) = (0.9, 1.15, 80_000.0);
    let (qr, qv, qvs): (f64, f64, f64) = (1.2e-3, 6e-3, 9e-3); // mixing ratios
    let r = 0.001 * rho;
    let pc = 3.8 / (p / 100.0);
    let vel = 36.34 * (qr * r).powf(0.1364) * (rho0 / rho).sqrt();
    let ern = (1.6 + 124.9 * (r * qr).powf(0.2046)) * (r * qr).powf(0.525)
        / (2_550_000.0 * pc / (3.8 * qvs) + 540_000.0)
        * (qvs - qv)
        / (r * qvs);
    let v = terminal_velocity(rho * qr, rho, rho0);
    let e = evaporation_rate(rho * qr, rho, p, qv, qvs);
    eprintln!("V {v:.6} m/s (ref {vel:.6}), E {e:.6e} 1/s (ref {ern:.6e})");
    assert!(((v - vel) / vel).abs() < 1e-14);
    assert!(((e - ern) / ern).abs() < 1e-14);
    // The diagnostic rain content carries the flux it was derived from.
    for flux in [1e-6, 2.78e-4, 1e-2] {
        let x = rain_content(flux, rho, rho0);
        let back = x * terminal_velocity(x, rho, rho0);
        assert!(((back - flux) / flux).abs() < 1e-13);
    }
}

#[test]
fn cloud_adjustment_conserves_water_and_enthalpy() {
    let p = 85_000.0;
    // Supersaturated warm air condenses into cloud to exact saturation.
    let (t, q, qc) = (290.0, 1.2 * qs(290.0, 85_000.0), 2e-4);
    let (t1, q1, c1) = cloud_adjustment(t, p, q, qc, CPD, cpv(), false);
    let cpm = (1.0 - q) * CPD + q * cpv();
    assert!(((q1 - qs(t1, p)) / q1).abs() < 1e-14);
    assert!((q1 + c1 - q - qc).abs() < 1e-15 * q);
    let res = (cpm * (t1 - t) - lv(t1) * (q - q1)) / (cpm * (t1 - t));
    eprintln!(
        "condensing: ΔT {:.4} K, cloud {:.3e}, residual {res:.1e}",
        t1 - t,
        c1
    );
    assert!(t1 > t && res.abs() < 1e-10);
    // Small cloud in dry air evaporates completely.
    let (t, q, qc) = (285.0, 0.5 * qs(285.0, p), 1e-4);
    let (t1, q1, c1) = cloud_adjustment(t, p, q, qc, CPD, cpv(), false);
    let cpm = (1.0 - q) * CPD + q * cpv();
    assert_eq!(c1, 0.0);
    assert!((q1 - q - qc).abs() < 1e-15 * q);
    assert!(((cpm * (t - t1) - lv(t1) * qc) / (lv(t1) * qc)).abs() < 1e-12);
    // Large cloud in slightly dry air: evaporates to saturation, rest left.
    let (t, q, qc) = (285.0, 0.98 * qs(285.0, p), 2e-3);
    let (t1, q1, c1) = cloud_adjustment(t, p, q, qc, CPD, cpv(), false);
    assert!(c1 > 0.0 && t1 < t);
    assert!(((q1 - qs(t1, p)) / q1).abs() < 1e-14);
    assert!((q1 + c1 - q - qc).abs() < 1e-15 * q);
    // Negative cloud water (transport undershoot) is filled from vapour.
    let (t, q, qc) = (280.0, 0.5 * qs(280.0, p), -1e-6);
    let (t1, q1, c1) = cloud_adjustment(t, p, q, qc, CPD, cpv(), false);
    assert_eq!(c1, 0.0);
    assert!((q1 - (q + qc)).abs() < 1e-15 * q && t1 > t);
}

#[test]
fn rain_evaporation_stops_at_saturation() {
    let (t, p) = (288.0, 90_000.0);
    let q = 0.9 * qs(t, p);
    // Plenty of rain: the air ends saturated.
    let (t1, q1) = evaporate_liquid(t, p, q, 1e-2, CPD, cpv());
    assert!(((q1 - qs(t1, p)) / q1).abs() < 1e-14 && t1 < t);
    // Little rain: all of it evaporates.
    let (_, q2) = evaporate_liquid(t, p, q, 1e-5, CPD, cpv());
    assert!((q2 - q - 1e-5).abs() < 1e-15 * q);
    // Saturated air takes no water.
    assert_eq!(
        evaporate_liquid(t, p, qs(t, p), 1e-3, CPD, cpv()),
        (t, qs(t, p))
    );
}

/// A 20-layer column, 1000 to 100 hPa, temperature falling at 6.5 K/km
/// from 300 K, with a cloud layer between 800 and 500 hPa.
type Profiles = [Vec<f64>; 5];

fn column() -> Profiles {
    let n = 20;
    let half: Vec<f64> = (0..=n)
        .map(|i| 10_000.0 + 90_000.0 * i as f64 / n as f64)
        .collect();
    let p: Vec<f64> = half.windows(2).map(|w| 0.5 * (w[0] + w[1])).collect();
    let dp: Vec<f64> = half.windows(2).map(|w| w[1] - w[0]).collect();
    let t: Vec<f64> = p
        .iter()
        .map(|x| (300.0 * (x / 1e5).powf(R * 0.0065 / 9.80665)).max(200.0))
        .collect();
    let q: Vec<f64> = t
        .iter()
        .zip(&p)
        .map(|(&t, &p)| {
            if (50_000.0..80_000.0).contains(&p) {
                qs(t, p)
            } else {
                0.6 * qs(t, p)
            }
        })
        .collect();
    let qc: Vec<f64> = p
        .iter()
        .map(|&p| {
            if (50_000.0..80_000.0).contains(&p) {
                2.5e-3
            } else {
                0.0
            }
        })
        .collect();
    [p, dp, t, q, qc]
}

#[test]
fn column_conserves_water_rains_and_evaporates_below_cloud() {
    let [p, dp, mut t, mut q, mut qc] = column();
    let (t0, q0) = (t.clone(), q.clone());
    let g = 9.80665;
    let water = |q: &[f64], c: &[f64]| -> f64 {
        q.iter()
            .zip(c)
            .zip(&dp)
            .map(|((a, b), d)| (a + b) * d / g)
            .sum()
    };
    let w0 = water(&q, &qc);
    let col = MicrophysicsColumn {
        p: &p,
        dp: &dp,
        gravity: g,
        r_dry: R,
        virtual_factor: 1.0 / humid_air::molar_mass_ratio() - 1.0,
        cp_dry: CPD,
        cp_vapour: cpv(),
        dt: 600.0,
    };
    let mut fallen = 0.0;
    for _ in 0..6 {
        let out = WarmRain::default().column(&col, &mut t, &mut q, &mut qc, &mut []);
        fallen += (out.rain + out.snow) * col.dt;
    }
    let w1 = water(&q, &qc);
    let res = (w1 + fallen - w0) / w0;
    let below: f64 = (0..20)
        .filter(|&k| p[k] >= 80_000.0)
        .map(|k| (q[k] - q0[k]) * dp[k] / g)
        .sum();
    let cooled = (0..20).filter(|&k| p[k] >= 80_000.0).all(|k| t[k] < t0[k]);
    eprintln!(
        "1 h: surface precipitation {fallen:.3} kg/m², evaporated below cloud {below:.3} kg/m², \
         water residual {res:.1e}"
    );
    assert!(fallen > 0.1 && below > 0.0 && cooled);
    assert!(res.abs() < 1e-13, "{res}");
}

#[test]
fn gamma_function_matches_known_values() {
    let pi = std::f64::consts::PI;
    assert!((gamma(5.0) - 24.0).abs() < 1e-12);
    assert!((gamma(0.5) - pi.sqrt()).abs() < 1e-14);
    for x in [0.3, 1.41, 2.9, 4.41, 4.8] {
        assert!((gamma(x + 1.0) / (x * gamma(x)) - 1.0).abs() < 1e-13);
    }
    // Values quoted in the WSM3 code comments for the rain constants (to
    // their printed digits). The comments' snow values (12.0786, .8875) do
    // not match Γ(4.41) = 10.2754 or Γ(1.41) = 0.8868 and are not used:
    // the code computes the constants with its own gamma function.
    for (x, v) in [(4.8, 17.837825), (2.9, 1.8273)] {
        let rel = (gamma(x) - v).abs() / v;
        assert!(rel < 1e-4, "Γ({x}) = {} vs {v}", gamma(x));
    }
}

#[test]
fn snow_content_carries_its_flux() {
    let ice = SimpleIce::default();
    for (flux, t) in [(1e-6, 268.0), (1e-4, 255.0), (3e-3, 240.0)] {
        let x = ice.snow_content(flux, 0.9, t);
        let back = x * ice.snow_speed(x, 0.9, t);
        assert!(((back - flux) / flux).abs() < 1e-12);
    }
}

/// Column helper for the ice tests: 20 layers 1000–100 hPa at temperature
/// `t(p)`.
fn ice_column(t: impl Fn(f64) -> f64) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    let n = 20;
    let half: Vec<f64> = (0..=n)
        .map(|i| 10_000.0 + 90_000.0 * i as f64 / n as f64)
        .collect();
    let p: Vec<f64> = half.windows(2).map(|w| 0.5 * (w[0] + w[1])).collect();
    let dp: Vec<f64> = half.windows(2).map(|w| w[1] - w[0]).collect();
    let tt = p.iter().map(|&x| t(x)).collect();
    (p, dp, tt)
}

fn total_water(dp: &[f64], q: &[f64], qc: &[f64], qi: &[f64]) -> f64 {
    (0..dp.len())
        .map(|k| (q[k] + qc[k] + qi[k]) * dp[k] / 9.80665)
        .sum()
}

#[test]
fn mixed_phase_cloud_glaciates_and_snows_conserving_water() {
    // A supercooled liquid cloud (−15 °C, saturated over liquid) seeded
    // with a little ice: vapour deposits on the ice (supersaturated over
    // ice), the droplets evaporate (Wegener–Bergeron–Findeisen), the ice
    // aggregates to snow, and the snow rimes droplets.
    let (p, dp, mut t) = ice_column(|p| if p > 50_000.0 { 258.0 } else { 230.0 });
    let n = p.len();
    let mut q: Vec<f64> = (0..n).map(|k| qs(t[k], p[k])).collect();
    let mut qc = vec![0.0; n];
    let mut qi = vec![0.0; n];
    for k in 0..n {
        if (55_000.0..80_000.0).contains(&p[k]) {
            qc[k] = 3e-4;
            qi[k] = 1e-5;
        }
    }
    let (c0, i0) = (qc.iter().sum::<f64>(), qi.iter().sum::<f64>());
    let w0 = total_water(&dp, &q, &qc, &qi);
    let col = MicrophysicsColumn {
        p: &p,
        dp: &dp,
        gravity: 9.80665,
        r_dry: R,
        virtual_factor: 1.0 / humid_air::molar_mass_ratio() - 1.0,
        cp_dry: CPD,
        cp_vapour: cpv(),
        dt: 300.0,
    };
    let micro = WarmRain::default().with_ice(SimpleIce::default());
    let mut fallen = 0.0;
    let mut snow = 0.0;
    for _ in 0..24 {
        let out = micro.column(&col, &mut t, &mut q, &mut qc, &mut qi);
        fallen += (out.rain + out.snow) * col.dt;
        snow += out.snow * col.dt;
    }
    let w1 = total_water(&dp, &q, &qc, &qi);
    let res = (w1 + fallen - w0) / w0;
    let (c1, i1) = (qc.iter().sum::<f64>(), qi.iter().sum::<f64>());
    eprintln!(
        "2 h mixed-phase: liquid {c0:.2e} → {c1:.2e}, ice {i0:.2e} → {i1:.2e}, \
         snow at surface {snow:.3} kg/m², water residual {res:.1e}"
    );
    assert!(c1 < 0.5 * c0 && snow > 0.0);
    assert!(res.abs() < 1e-13, "{res}");
}

#[test]
fn droplets_freeze_below_minus_forty_and_ice_melts_above_zero() {
    let (p, dp, mut t) = ice_column(|p| if p < 30_000.0 { 225.0 } else { 285.0 });
    let n = p.len();
    let (cold, warm) = (2, 15);
    // Saturated over liquid in the warm layer, so the melt water stays as
    // cloud (no evaporative cooling on top of the melting).
    let mut q = vec![1e-6; n];
    q[warm] = qs(t[warm], p[warm]);
    let mut qc = vec![0.0; n];
    let mut qi = vec![0.0; n];
    qc[cold] = 1e-4;
    qi[warm] = 1e-4;
    let (tc, tw) = (t[cold], t[warm]);
    let col = MicrophysicsColumn {
        p: &p,
        dp: &dp,
        gravity: 9.80665,
        r_dry: R,
        virtual_factor: 1.0 / humid_air::molar_mass_ratio() - 1.0,
        cp_dry: CPD,
        cp_vapour: cpv(),
        dt: 1.0,
    };
    let w0 = total_water(&dp, &q, &qc, &qi);
    let out = WarmRain::default()
        .with_ice(SimpleIce::default())
        .column(&col, &mut t, &mut q, &mut qc, &mut qi);
    let w1 = total_water(&dp, &q, &qc, &qi);
    assert!(((w1 + (out.rain + out.snow) * col.dt - w0) / w0).abs() < 1e-13);
    assert!(tc < HOMOGENEOUS_FREEZING && qc[cold] == 0.0);
    assert!(t[cold] > tc && qi[warm] < 1e-12 && t[warm] < tw);
    // Melting 10⁻⁴ kg/kg of ice cools by L_f q_i/c_p,m; the cooled,
    // saturated layer then condenses a little vapour back (L_v Δq).
    let lf = humid_air::latent_heat_sublimation_si(tw) - humid_air::latent_heat_vaporization_si(tw);
    let q0 = qs(tw, p[warm]);
    let cpm = (1.0 - q0) * CPD + q0 * cpv();
    let budget = cpm * (t[warm] - tw) + lf * 1e-4 - lv(t[warm]) * (q0 - q[warm]);
    eprintln!(
        "melting: ΔT {:.5} K, melt term {:.5} K, re-condensed {:.2e}, enthalpy residual {:.1e}",
        t[warm] - tw,
        -lf * 1e-4 / cpm,
        q0 - q[warm],
        budget / (lf * 1e-4)
    );
    assert!((budget / (lf * 1e-4)).abs() < 1e-3);
}

/// Regression (Earth run, day 17): rain evaporating into a layer just
/// melted to exactly 273.16 K. The centred slope of the equilibrium
/// function straddled the Murphy–Koop / Wagner–Pruß join of e_s,liq there
/// and plain Newton jumped to 848 K and NaN. The result must be the
/// saturated equilibrium, conserving c_p,m T + L_v q to the tolerance of
/// the L_v jump (687 J/kg × Δq).
#[test]
fn evaporation_at_the_triple_point_reaches_saturation() {
    let p = 16.5 / 20.0 * 101_388.312_173_176_31;
    let (t0, q0, avail) = (273.16, 4.039_550_762_176_652e-3, 3.141_659_486_510_192e-4);
    let cpm = (1.0 - q0) * CPD + q0 * cpv();
    let (t1, q1) = evaporate_liquid(t0, p, q0, avail, CPD, cpv());
    assert!(t1.is_finite() && q1.is_finite(), "{t1} {q1}");
    assert!(q1 > q0 && q1 < q0 + avail, "q1 {q1}");
    assert!(
        (q1 - qs(t1, p)).abs() < 1e-12,
        "not saturated: {q1} vs {}",
        qs(t1, p)
    );
    let imbalance = cpm * (t1 - t0) + lv(t1) * (q1 - q0);
    assert!(imbalance.abs() < 700.0 * (q1 - q0), "energy {imbalance}");
}

/// The phase-switching saturation adjustment stays finite and saturated
/// around the triple point, where L and q_s change branch.
#[test]
fn saturation_adjustment_is_regular_across_the_triple_point() {
    use worldsim_fluids::primitive::saturation_adjustment;
    let p = 80_000.0;
    let mut t = 272.0;
    while t < 274.5 {
        for s in [1.0001, 1.01, 1.1, 1.5] {
            let q = s * humid_air::saturation_specific_humidity_si(t, p, t < 273.16);
            let (t1, q1) = saturation_adjustment(t, p, q, CPD, cpv());
            assert!(
                t1.is_finite() && q1.is_finite() && q1 < q && t1 > t,
                "{t} {s}: {t1} {q1}"
            );
        }
        t += 0.013;
    }
}
