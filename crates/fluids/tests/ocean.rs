//! Verification of salinity transport and the pluggable equation of state
//! (linear and TEOS-10) in the Boussinesq solver.

use std::f64::consts::PI;
use worldsim_fluids::boussinesq::{
    Boussinesq, BoussinesqFluid, BuoyancyModel, LinearEquationOfState, Side, Teos10Seawater,
    Thermal,
};
use worldsim_thermo::seawater::roquet;
use worldsim_units::prelude::*;
use worldsim_units::si::{
    acceleration::meter_per_second_squared,
    diffusion_coefficient::square_meter_per_second as d_m2s,
    kinematic_viscosity::square_meter_per_second as k_m2s, length::meter,
    mass_density::kilogram_per_cubic_meter, pressure::pascal, ratio::ratio,
    temperature_coefficient::per_kelvin, thermodynamic_temperature::kelvin, time::second,
};
use worldsim_verify::observed_orders;

const G: f64 = 9.81;
/// Reference state: S_A = 35.16504 g/kg (standard ocean), Θ = 10 °C.
const SA0: f64 = 35.16504e-3;
const CT0: f64 = 283.15;

fn fluid(nu: f64, kappa: f64) -> BoussinesqFluid {
    BoussinesqFluid::new(
        KinematicViscosity::new::<k_m2s>(nu),
        DiffusionCoefficient::new::<d_m2s>(kappa),
        TemperatureCoefficient::new::<per_kelvin>(0.0),
        Acceleration::new::<meter_per_second_squared>(G),
        ThermodynamicTemperature::new::<kelvin>(CT0),
    )
}

fn m(v: f64) -> Length {
    Length::new::<meter>(v)
}

fn frac(v: f64) -> Ratio {
    Ratio::new::<ratio>(v)
}

fn kelvin_(v: f64) -> ThermodynamicTemperature {
    ThermodynamicTemperature::new::<kelvin>(v)
}

fn g() -> Acceleration {
    Acceleration::new::<meter_per_second_squared>(G)
}

/// Linear EOS with the TEOS-10 α and β of the reference state at the
/// surface.
fn linear_eos() -> LinearEquationOfState {
    let (_, alpha, beta) = roquet::specvol_alpha_beta_si(SA0, CT0, 101_325.0);
    LinearEquationOfState::new(
        g(),
        TemperatureCoefficient::new::<per_kelvin>(alpha),
        frac(beta),
        kelvin_(CT0),
        frac(SA0),
    )
}

/// Vertical x–z slice, periodic in x (length 2π), adiabatic, salt-tight
/// free-slip lid and bottom (height π), one periodic cell in y.
fn slice(n: usize) -> Boussinesq {
    let slip = Side::FreeSlip {
        thermal: Thermal::Adiabatic,
    };
    Boussinesq::new(
        [2 * n, 1, n],
        [m(2.0 * PI), m(1.0), m(PI)],
        [[Side::Periodic; 2], [Side::Periodic; 2], [slip; 2]],
        fluid(0.0, 0.0),
    )
    .with_salinity(DiffusionCoefficient::new::<d_m2s>(0.0))
}

/// Standing internal gravity wave in uniform stratification N, k = 1,
/// m = 2: w = W cos x sin 2z cos ωt, u = −2W sin x cos 2z cos ωt,
/// ω = N k/√(k²+m²) = N/√5
/// (linear, inviscid, non-diffusive Boussinesq; Gill 1982 §6.4; Vallis
/// 2017 §7.3). w vanishes on the lid and bottom, and with κ = 0 the
/// background gradient needs no boundary flux. The amplitude is so small
/// that the nonlinear terms (relative size W k/ω) are below the
/// discretisation error. Returns the maximum error of w after three quarters of a period,
/// relative to W.
fn internal_wave_error(
    n: usize,
    n_freq: f64,
    w_amp: f64,
    mut s: Boussinesq,
    ct: impl Fn(f64) -> f64,
    sa: impl Fn(f64) -> f64,
) -> f64 {
    let omega = n_freq / 5f64.sqrt();
    let exact_w = |x: [f64; 3], t: f64| w_amp * x[0].cos() * (2.0 * x[2]).sin() * (omega * t).cos();
    s.initialize(
        |x| {
            [
                -2.0 * w_amp * x[0].sin() * (2.0 * x[2]).cos(),
                0.0,
                w_amp * x[0].cos() * (2.0 * x[2]).sin(),
            ]
        },
        |x| ct(x[2]),
    );
    s.initialize_salinity(|x| frac(sa(x[2])));
    // Three quarters of a period: there cos ωt = 0, so a phase error δ
    // shows up linearly (at a full period it would enter as δ²/2).
    let period = 0.75 * 2.0 * PI / omega;
    // Fixed CFL on the wave frequency (the flow speed is negligible).
    let steps = 30 * n;
    let dt = Time::new::<second>(period / steps as f64);
    for _ in 0..steps {
        s.step(dt);
    }
    let h = PI / n as f64;
    let mut err: f64 = 0.0;
    for k in 1..n {
        for i in 1..=2 * n {
            let x = [(i as f64 - 0.5) * h, 0.5, k as f64 * h];
            err = err.max((s.velocity(2, [i, 1, k]) - exact_w(x, period)).abs());
        }
    }
    err / w_amp
}

#[test]
fn salt_stratified_internal_wave_converges_at_second_order() {
    // Salinity increasing downward with temperature uniform: N² = g β_S Γ
    // for S = S₀ + Γ (π − z).
    let eos = linear_eos();
    let n_freq = 0.01;
    let beta = roquet::specvol_alpha_beta_si(SA0, CT0, 101_325.0).2;
    let gamma = n_freq * n_freq / (G * beta);
    let ns = [8, 16, 32];
    let e: Vec<f64> = ns
        .iter()
        .map(|&n| {
            internal_wave_error(
                n,
                n_freq,
                1e-7,
                slice(n).with_equation_of_state(eos),
                |_| CT0,
                |z| SA0 + gamma * (PI - z),
            )
        })
        .collect();
    let hs: Vec<f64> = ns.iter().map(|&n| 1.0 / n as f64).collect();
    let orders = observed_orders(&hs, &e);
    eprintln!("salt internal wave: rel. errors {e:?}, orders {orders:?}");
    assert!(e[2] < 2.5e-2, "{e:?}");
    assert!(orders.iter().all(|p| (1.8..2.3).contains(p)), "{orders:?}");
}

#[test]
fn teos10_ocean_internal_wave_has_the_teos10_buoyancy_frequency() {
    // A 3 m slice 500 m below the surface, stratified in Conservative
    // Temperature (warmer above). With the full TEOS-10 density the wave
    // frequency must follow N² = g α^Θ dΘ/dz with α^Θ from TEOS-10 at the
    // slice's in-situ pressure (thermobaric α, not the surface value: the
    // surface α is 6 % smaller, which would put the phase off by about 14 %
    // of the amplitude at three quarters of a period, far above the
    // tolerance).
    let depth = 500.0;
    let rho_ref = 1027.0;
    let eos = Teos10Seawater::new(
        g(),
        MassDensity::new::<kilogram_per_cubic_meter>(rho_ref),
        m(PI + depth),
        None,
    );
    let p_mid = eos.pressure_si(0.5 * PI);
    let (_, alpha, _) = roquet::specvol_alpha_beta_si(SA0, CT0, p_mid);
    let (_, alpha_surface, _) = roquet::specvol_alpha_beta_si(SA0, CT0, 101_325.0);
    let n_freq = 1e-2;
    let dct = n_freq * n_freq / (G * alpha);
    let ns = [8, 16, 32];
    let e: Vec<f64> = ns
        .iter()
        .map(|&n| {
            internal_wave_error(
                n,
                n_freq,
                1e-7,
                slice(n).with_equation_of_state(eos),
                |z| CT0 + dct * (z - 0.5 * PI),
                |_| SA0,
            )
        })
        .collect();
    let hs: Vec<f64> = ns.iter().map(|&n| 1.0 / n as f64).collect();
    let orders = observed_orders(&hs, &e);
    eprintln!(
        "TEOS-10 internal wave at {depth} m: α = {alpha:.4e} (surface {alpha_surface:.4e}), rel. errors {e:?}, orders {orders:?}"
    );
    assert!(e[2] < 2.5e-2, "{e:?}");
    assert!(orders.iter().all(|p| (1.7..2.4).contains(p)), "{orders:?}");
}

#[test]
fn density_compensated_layers_stay_at_rest() {
    // Θ and S_A both increase upward with α dΘ/dz = β dS/dz: the density
    // (and buoyancy) is uniform, so a fluid at rest must stay at rest.
    let eos = linear_eos();
    let (_, alpha, beta) = roquet::specvol_alpha_beta_si(SA0, CT0, 101_325.0);
    let dct = 0.5;
    let dsa = alpha * dct / beta;
    let mut s = slice(16).with_equation_of_state(eos);
    s.initialize(|_| [0.0; 3], |x| CT0 + dct * x[2]);
    s.initialize_salinity(|x| frac(SA0 + dsa * x[2]));
    for _ in 0..100 {
        s.step(Time::new::<second>(1.0));
    }
    let ke = s.kinetic_energy();
    eprintln!("compensated layers: KE {ke:.3e}");
    assert!(ke < 1e-28, "{ke}");
}

#[test]
fn salt_is_conserved_and_linear_eos_without_salt_matches_the_default() {
    // A buoyant plume in a closed box with diffusion: salt is conserved to
    // rounding, and a linear EOS with β_S = 0 gives the same flow as the
    // built-in linear-in-T law.
    let run = |with_eos: bool| {
        let wall = Side::wall(Thermal::Adiabatic);
        let f = BoussinesqFluid::new(
            KinematicViscosity::new::<k_m2s>(1e-3),
            DiffusionCoefficient::new::<d_m2s>(1e-3),
            TemperatureCoefficient::new::<per_kelvin>(2e-4),
            g(),
            kelvin_(CT0),
        );
        let mut s = Boussinesq::new(
            [16, 1, 16],
            [m(1.0); 3],
            [[wall; 2], [Side::Periodic; 2], [wall; 2]],
            f,
        )
        .with_salinity(DiffusionCoefficient::new::<d_m2s>(5e-4));
        if with_eos {
            s = s.with_equation_of_state(LinearEquationOfState::new(
                g(),
                TemperatureCoefficient::new::<per_kelvin>(2e-4),
                frac(0.0),
                kelvin_(CT0),
                frac(SA0),
            ));
        }
        let blob = |x: [f64; 3]| (-((x[0] - 0.5).powi(2) + (x[2] - 0.3).powi(2)) / 0.01).exp();
        s.initialize(|_| [0.0; 3], |x| CT0 + 2.0 * blob(x));
        s.initialize_salinity(|x| frac(SA0 + 1e-3 * blob(x)));
        let s0 = s.salt_content();
        for _ in 0..200 {
            let dt = s.stable_time_step();
            s.step(dt);
        }
        let ds = (s.salt_content() - s0).abs() / s0;
        assert!(ds < 1e-13, "salt not conserved: {ds:e}");
        (s.velocity(2, [8, 1, 8]), s.kinetic_energy())
    };
    let (a, b) = (run(false), run(true));
    eprintln!("default {a:?}, linear EOS {b:?}");
    assert!(a.1 > 0.0);
    assert!((a.0 - b.0).abs() < 1e-10 * a.0.abs());
    assert!((a.1 - b.1).abs() < 1e-10 * a.1);
}

#[test]
fn teos10_buoyancy_matches_the_thermo_crate() {
    // The fluid-side model is −g(ρ − ρ_ref)/ρ_ref with ρ from TEOS-10 at
    // the hydrostatic reference pressure.
    let rho_ref = MassDensity::new::<kilogram_per_cubic_meter>(1025.0);
    let eos = Teos10Seawater::new(g(), rho_ref, m(4000.0), None);
    for (z, sa, ct) in [
        (4000.0, 35e-3, 293.15),
        (2000.0, 34.7e-3, 276.15),
        (0.0, 34.9e-3, 274.15),
    ] {
        let p = eos.pressure_si(z);
        let expected = worldsim_thermo::seawater::buoyancy(
            frac(sa),
            kelvin_(ct),
            Pressure::new::<pascal>(p),
            rho_ref,
            g(),
        )
        .unwrap()
        .value;
        let b = eos.buoyancy_si(ct, sa, z);
        assert!((b - expected).abs() < 1e-15, "{b} vs {expected}");
    }
    assert_eq!(eos.pressure_si(4000.0), 101_325.0);
}
