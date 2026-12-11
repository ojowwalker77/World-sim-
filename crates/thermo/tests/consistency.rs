//! Thermodynamic consistency of the Helmholtz machinery, independent of any
//! reference table: analytic derivatives against finite differences (with
//! the observed convergence order), exact thermodynamic identities, the
//! Clausius–Clapeyron equation, the first law around a closed cycle, the
//! ideal-gas limit, and determinism.

use worldsim_thermo::helmholtz::{residual, Derivs};
use worldsim_thermo::iapws95::WATER;
use worldsim_thermo::{Equilibrium, Region, ThermoError};
use worldsim_units::prelude::*;
use worldsim_units::si::{
    available_energy::joule_per_kilogram, mass_density::kilogram_per_cubic_meter, pressure::pascal,
    specific_heat_capacity::joule_per_kilogram_kelvin, specific_volume::cubic_meter_per_kilogram,
    temperature_coefficient::per_kelvin, thermodynamic_temperature::kelvin,
    velocity::meter_per_second,
};
use worldsim_verify::assert_order;

fn tk(t: f64) -> ThermodynamicTemperature {
    ThermodynamicTemperature::new::<kelvin>(t)
}
fn rho(r: f64) -> MassDensity {
    MassDensity::new::<kilogram_per_cubic_meter>(r)
}
fn pa(p: f64) -> Pressure {
    Pressure::new::<pascal>(p)
}

/// (δ, τ) points: gas, liquid, supercritical, and near the critical point
/// where the non-analytic terms dominate.
/// (name, finite-difference estimate as a function of step, analytic value)
type Check = (&'static str, Box<dyn Fn(f64) -> f64>, f64);

const POINTS: [(f64, f64); 6] = [
    (0.01, 1.5),
    (3.1, 2.3),
    (2.6, 1.29),
    (0.5, 0.7),
    (1.1, 0.995),
    (0.93, 1.004),
];

fn full(delta: f64, tau: f64) -> Derivs {
    let mut d = WATER.ideal.eval(delta, tau);
    d += residual(WATER.residual, delta, tau);
    d
}

#[test]
fn analytic_derivatives_match_central_differences_at_second_order() {
    // Central differences have error C h² (Oberkampf & Roy 2010, §5.4); the
    // observed order must be 2 and the finest error must be small.
    for (d0, t0) in POINTS {
        let checks: [Check; 5] = [
            (
                "φ_δ",
                Box::new(move |h| (full(d0 + h, t0).phi - full(d0 - h, t0).phi) / (2.0 * h)),
                full(d0, t0).d,
            ),
            (
                "φ_τ",
                Box::new(move |h| (full(d0, t0 + h).phi - full(d0, t0 - h).phi) / (2.0 * h)),
                full(d0, t0).t,
            ),
            (
                "φ_δδ",
                Box::new(move |h| (full(d0 + h, t0).d - full(d0 - h, t0).d) / (2.0 * h)),
                full(d0, t0).dd,
            ),
            (
                "φ_ττ",
                Box::new(move |h| (full(d0, t0 + h).t - full(d0, t0 - h).t) / (2.0 * h)),
                full(d0, t0).tt,
            ),
            (
                "φ_δτ",
                Box::new(move |h| (full(d0, t0 + h).d - full(d0, t0 - h).d) / (2.0 * h)),
                full(d0, t0).dt,
            ),
        ];
        for (name, fd, exact) in checks {
            // Steps relative to the differentiated variable, so the gas
            // point (δ = 0.01) is resolved as well as the liquid.
            let base = if name == "φ_δ" || name == "φ_δδ" {
                d0
            } else {
                t0
            };
            let steps = [2e-4 * base, 1e-4 * base, 5e-5 * base];
            let errors: Vec<f64> = steps.iter().map(|&h| (fd(h) - exact).abs()).collect();
            let tag = format!("{name} at δ={d0} τ={t0}");
            // Slack 0.25: at the dense liquid point (τ^50 terms) rounding is
            // already 10 % of the finest error.
            assert_order(&tag, &steps, &errors, 2.0, 0.25);
            // Richardson extrapolation removes the h² term; what is left
            // (h⁴ and rounding) must be small next to the value.
            let richardson = (4.0 * fd(steps[2]) - fd(steps[1])) / 3.0;
            assert!(
                (richardson - exact).abs() < 1e-6 * exact.abs().max(1.0),
                "{tag}: Richardson {richardson} vs analytic {exact}"
            );
        }
    }
}

#[test]
fn exact_identities_hold() {
    for (t, r) in [
        (300.0, 996.556),
        (500.0, 4.532),
        (647.0, 358.0),
        (900.0, 870.769),
        (1000.0, 1.0),
    ] {
        let s = WATER.state(tk(t), rho(r));
        let h = s.enthalpy().get::<joule_per_kilogram>();
        let u = s.internal_energy().get::<joule_per_kilogram>();
        let e = s.entropy().get::<joule_per_kilogram_kelvin>();
        let g = s.gibbs_energy().get::<joule_per_kilogram>();
        let f = s.helmholtz_energy().get::<joule_per_kilogram>();
        let p = s.pressure().get::<pascal>();
        let scale = h.abs().max(t * e.abs());
        assert!(
            (h - (u + p / r)).abs() <= 1e-12 * scale,
            "h = u + p/ρ at {t}"
        );
        assert!(
            (g - (h - t * e)).abs() <= 1e-12 * scale,
            "g = h − Ts at {t}"
        );
        assert!(
            (f - (u - t * e)).abs() <= 1e-12 * scale,
            "f = u − Ts at {t}"
        );
        // Mayer relation: c_p − c_v = T α_v² / (ρ κ_T).
        let cp = s
            .isobaric_heat_capacity()
            .get::<joule_per_kilogram_kelvin>();
        let cv = s
            .isochoric_heat_capacity()
            .get::<joule_per_kilogram_kelvin>();
        let a = s.thermal_expansion_coefficient().get::<per_kelvin>();
        let k = s.isothermal_compressibility().value;
        assert!(
            ((cp - cv) - t * a * a / (r * k)).abs() <= 1e-10 * cp,
            "Mayer at {t}"
        );
        // w² = (c_p/c_v)/(ρ κ_T).
        let w = s.speed_of_sound().get::<meter_per_second>();
        assert!(
            (w * w - cp / cv / (r * k)).abs() <= 1e-10 * w * w,
            "w² at {t}"
        );
    }
}

#[test]
fn derived_properties_match_numerical_derivatives_of_the_state() {
    // c_p = (∂h/∂T)_p and w² = (∂p/∂ρ)_s evaluated with (T, p) states, so the
    // density solver is exercised too.
    for (t, p) in [
        (300.0, 1e5),
        (500.0, 1e5),
        (500.0, 1e7),
        (700.0, 3e7),
        (1000.0, 1e8),
    ] {
        let s = WATER.state_tp(tk(t), pa(p)).unwrap();
        let ht = 1e-3;
        let hp = WATER.state_tp(tk(t + ht), pa(p)).unwrap().enthalpy();
        let hm = WATER.state_tp(tk(t - ht), pa(p)).unwrap().enthalpy();
        let cp_num = (hp - hm).get::<joule_per_kilogram>() / (2.0 * ht);
        let cp = s
            .isobaric_heat_capacity()
            .get::<joule_per_kilogram_kelvin>();
        assert!(
            (cp_num - cp).abs() < 1e-6 * cp,
            "c_p at {t} K {p} Pa: {cp_num} vs {cp}"
        );

        // Joule–Thomson: μ = (∂T/∂p)_h = −(∂h/∂p)_T / c_p.
        let dp = 1e-4 * p;
        let hpp = WATER.state_tp(tk(t), pa(p + dp)).unwrap().enthalpy();
        let hpm = WATER.state_tp(tk(t), pa(p - dp)).unwrap().enthalpy();
        let dhdp = (hpp - hpm).get::<joule_per_kilogram>() / (2.0 * dp);
        let mu = s.joule_thomson_coefficient().value;
        assert!(
            (mu + dhdp / cp).abs() < 1e-6 * mu.abs() + 1e-12,
            "μ_JT at {t} K {p} Pa"
        );
    }
}

#[test]
fn clausius_clapeyron_holds_along_the_saturation_curve() {
    // dp_σ/dT = (h″ − h′) / (T (v″ − v′)), an exact consequence of equal
    // Gibbs energy in both phases.
    for t in [280.0, 373.15, 450.0, 550.0, 640.0] {
        let sat = WATER.saturation_at_temperature(tk(t)).unwrap();
        let dt = 1e-3;
        let pp = WATER
            .saturation_at_temperature(tk(t + dt))
            .unwrap()
            .pressure();
        let pm = WATER
            .saturation_at_temperature(tk(t - dt))
            .unwrap()
            .pressure();
        let slope = (pp - pm).get::<pascal>() / (2.0 * dt);
        let dh = sat.enthalpy_of_vaporization().get::<joule_per_kilogram>();
        let dv = (sat.vapor.specific_volume() - sat.liquid.specific_volume())
            .get::<cubic_meter_per_kilogram>();
        let cc = dh / (t * dv);
        assert!((slope - cc).abs() < 1e-7 * cc, "T={t}: {slope} vs {cc}");
    }
}

/// ∮ T ds − ∮ p dv around the rectangle [t0, t1] × [v0, v1] in the (T, v)
/// plane, each integral by composite Simpson with n intervals per side.
fn cycle_imbalance(t0: f64, t1: f64, v0: f64, v1: f64, n: usize) -> f64 {
    let state = |t: f64, v: f64| WATER.state(tk(t), rho(1.0 / v));
    // Path: (t0,v0)→(t1,v0)→(t1,v1)→(t0,v1)→(t0,v0). Integrand along each
    // side, as f(x) dx with x the varying coordinate.
    let simpson = |f: &dyn Fn(f64) -> f64, a: f64, b: f64| {
        let h = (b - a) / n as f64;
        let mut s = f(a) + f(b);
        for i in 1..n {
            s += f(a + i as f64 * h) * if i % 2 == 1 { 4.0 } else { 2.0 };
        }
        s * h / 3.0
    };
    let s_of = |t: f64, v: f64| state(t, v).entropy().get::<joule_per_kilogram_kelvin>();
    let p_of = |t: f64, v: f64| state(t, v).pressure().get::<pascal>();
    let cv_of = |t: f64, v: f64| {
        state(t, v)
            .isochoric_heat_capacity()
            .get::<joule_per_kilogram_kelvin>()
    };
    // ds = (c_v/T) dT at constant v, so T ds = c_v dT; at constant T, T ds
    // = T (∂s/∂v)_T dv = T (∂p/∂T)_v dv (Maxwell), but we integrate s
    // directly: ∫ T ds = T Δs on an isotherm.
    let heat = simpson(&|t| cv_of(t, v0), t0, t1) + t1 * (s_of(t1, v1) - s_of(t1, v0))
        - simpson(&|t| cv_of(t, v1), t0, t1)
        + t0 * (s_of(t0, v0) - s_of(t0, v1));
    // Work: p dv only on the isotherms.
    let work = simpson(&|v| p_of(t1, v), v0, v1) - simpson(&|v| p_of(t0, v), v0, v1);
    heat - work
}

#[test]
fn first_law_closes_around_a_cycle_at_fourth_order() {
    // Net heat equals net work over any closed cycle (∮ du = 0). Simpson's
    // rule has error ∝ h⁴, so the imbalance must fall at order 4. Cycle in
    // the supercritical gas: 700–900 K, v = 0.01–0.05 m³/kg.
    let ns = [16usize, 32, 64, 128];
    let errors: Vec<f64> = ns
        .iter()
        .map(|&n| cycle_imbalance(700.0, 900.0, 0.01, 0.05, n).abs())
        .collect();
    let steps: Vec<f64> = ns.iter().map(|&n| 1.0 / n as f64).collect();
    assert_order("first-law cycle, Simpson", &steps, &errors, 4.0, 0.3);
    let work_scale = 1e6 * 0.04; // ~MPa × Δv
    assert!(errors[3] < 1e-6 * work_scale, "{errors:?}");
}

#[test]
fn low_density_limit_is_the_virial_expansion() {
    // Z = 1 + Bρ + Cρ² + …, so (Z − 1)/ρ → B with error ∝ ρ (order 1).
    for t in [400.0, 700.0, 1200.0] {
        let b = WATER
            .second_virial_coefficient(tk(t))
            .get::<cubic_meter_per_kilogram>();
        let rhos = [1e-2, 5e-3, 2.5e-3];
        let errors: Vec<f64> = rhos
            .iter()
            .map(|&r| ((WATER.state(tk(t), rho(r)).compressibility_factor() - 1.0) / r - b).abs())
            .collect();
        assert_order(&format!("virial at {t} K"), &rhos, &errors, 1.0, 0.05);
    }
    // B(T) against CoolProp 8.1.0 (HEOS::Water, Bvirial / M at 10⁻⁶ mol
    // m⁻³), m³ kg⁻¹. CoolProp evaluates at a small but finite density, so
    // agreement is ~1e-10, not to rounding.
    for (t, want) in [
        (300.0, -0.06668228754125276),
        (500.0, -0.009413683925346509),
        (1000.0, -0.0011753917062823122),
    ] {
        let got = WATER
            .second_virial_coefficient(tk(t))
            .get::<cubic_meter_per_kilogram>();
        assert!((got - want).abs() < 1e-9 * want.abs(), "B({t}) = {got}");
    }
}

#[test]
fn two_phase_equilibrium_from_temperature_and_density() {
    // 1 kg of water in a 1 m³ rigid box at 373.15 K is mostly liquid with
    // some vapour; the lever rule recovers the overall volume.
    let eq = WATER.equilibrium(tk(373.15), rho(1.0)).unwrap();
    let Equilibrium::TwoPhase(tp) = eq else {
        panic!("expected two phases")
    };
    let v = tp.specific_volume().get::<cubic_meter_per_kilogram>();
    assert!((v - 1.0).abs() < 1e-12);
    assert!(tp.quality > 0.5 && tp.quality < 0.7, "x = {}", tp.quality);
    // h interpolates between the saturated phases.
    let h = tp.enthalpy();
    let hl = tp.saturation.liquid.enthalpy();
    let hv = tp.saturation.vapor.enthalpy();
    assert!(h > hl && h < hv);
    // Outside the dome: single phase.
    assert!(matches!(
        WATER.equilibrium(tk(373.15), rho(990.0)).unwrap(),
        Equilibrium::SinglePhase(_)
    ));
    assert!(matches!(
        WATER.equilibrium(tk(700.0), rho(300.0)).unwrap(),
        Equilibrium::SinglePhase(_)
    ));
}

#[test]
fn validity_range_is_enforced() {
    assert_eq!(WATER.region(tk(300.0), pa(1e5)), Ok(Region::Validated));
    assert_eq!(WATER.region(tk(2000.0), pa(1e5)), Ok(Region::Extrapolated));
    assert_eq!(WATER.region(tk(300.0), pa(5e9)), Ok(Region::Extrapolated));
    assert!(matches!(
        WATER.state_tp(tk(6000.0), pa(1e5)),
        Err(ThermoError::OutsideValidity { .. })
    ));
    assert!(matches!(
        WATER.state_tp(tk(240.0), pa(1e8)),
        Err(ThermoError::OutsideValidity { .. })
    ));
    assert!(matches!(
        WATER.saturation_at_temperature(tk(700.0)),
        Err(ThermoError::NotOnSaturationCurve { .. })
    ));
    assert!(matches!(
        WATER.saturation_at_temperature(tk(260.0)),
        Err(ThermoError::NotOnSaturationCurve { .. })
    ));
}

#[test]
fn bitwise_deterministic() {
    let run = || {
        let s = WATER.state_tp(tk(523.15), pa(4e6)).unwrap();
        let sat = WATER.saturation_at_pressure(pa(4e6)).unwrap();
        [
            s.density().value.to_bits(),
            s.speed_of_sound().value.to_bits(),
            sat.temperature().value.to_bits(),
            sat.liquid.density().value.to_bits(),
        ]
    };
    assert_eq!(run(), run());
}
