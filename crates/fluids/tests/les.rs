//! Verification of the Smagorinsky–Lilly large-eddy-simulation model in
//! the Boussinesq solver.

use std::f64::consts::PI;
use worldsim_fluids::boussinesq::{Boussinesq, BoussinesqFluid, Side, Smagorinsky, Thermal};
use worldsim_units::prelude::*;
use worldsim_units::si::{
    acceleration::meter_per_second_squared,
    diffusion_coefficient::square_meter_per_second as d_m2s,
    kinematic_viscosity::square_meter_per_second as k_m2s, length::meter,
    temperature_coefficient::per_kelvin, thermodynamic_temperature::kelvin, time::second,
    velocity::meter_per_second,
};
use worldsim_verify::observed_orders;

const T0: f64 = 300.0;

/// Three-dimensional Kolmogorov constant C = (55/18) C₁ with the
/// one-dimensional (longitudinal) constant C₁ = 0.53 ± 0.055, the mean of
/// all experimental data compiled by Sreenivasan, Phys. Fluids 7,
/// 2778–2784 (1995), doi:10.1063/1.868656; isotropy relation and value
/// C ≈ 1.62: Yeung & Zhou, Phys. Rev. E 56, 1746–1752 (1997) (NASA CR-97-206251).
const C_K: f64 = 55.0 / 18.0 * 0.53;

fn inviscid() -> BoussinesqFluid {
    BoussinesqFluid::new(
        KinematicViscosity::new::<k_m2s>(0.0),
        DiffusionCoefficient::new::<d_m2s>(0.0),
        TemperatureCoefficient::new::<per_kelvin>(0.0),
        Acceleration::new::<meter_per_second_squared>(0.0),
        ThermodynamicTemperature::new::<kelvin>(T0),
    )
}

fn m(v: f64) -> Length {
    Length::new::<meter>(v)
}

fn secs(v: f64) -> Time {
    Time::new::<second>(v)
}

/// Turbulent Prandtl number used where heat transport matters; any
/// positive value exercises the code (none of these tests depends on it
/// physically).
const PR_T: f64 = 0.85;

#[test]
fn lilly_coefficient_from_the_kolmogorov_constant() {
    // C_s = (1/π)(3 C_K/2)^{−3/4}: with C_K = 1.62, C_s ≈ 0.164, the value
    // usually quoted as "about 0.17" (Lilly 1967; Pope 2000 §13.4.3).
    let cs = Smagorinsky::lilly(C_K, PR_T).cs;
    let expected = (1.5 * C_K).powf(-0.75) / PI;
    assert_eq!(cs, expected);
    assert!((0.160..0.168).contains(&cs), "{cs}");
    // Inverting the relation gives back C_K.
    let ck = (PI * cs).powf(-4.0 / 3.0) / 1.5;
    assert!((ck - C_K).abs() < 1e-14);
}

/// Relative rate of change of kinetic energy at t = 0 for the 2-D
/// Taylor–Green field u = sin a cos b, v = −cos a sin b in the plane of
/// directions (da, db), inviscid, Smagorinsky with fixed filter width.
fn tg_initial_rate(n: usize, plane: (usize, usize), cs_delta: f64) -> f64 {
    let (da, db) = plane;
    let mut cells = [1; 3];
    cells[da] = n;
    cells[db] = n;
    let size = [0, 1, 2].map(|d| m(if cells[d] > 1 { 2.0 * PI } else { 1.0 }));
    let cs = 0.164;
    let mut s = Boussinesq::new(cells, size, [[Side::Periodic; 2]; 3], inviscid())
        .with_smagorinsky(Smagorinsky::new(cs, PR_T), Some(m(cs_delta / cs)));
    s.initialize(
        |x| {
            let mut u = [0.0; 3];
            u[da] = x[da].sin() * x[db].cos();
            u[db] = -x[da].cos() * x[db].sin();
            u
        },
        |_| T0,
    );
    // The advection scheme conserves energy exactly in space and the
    // Taylor–Green field is steady under the Euler equations, so the
    // energy change over a tiny step is the sub-grid dissipation alone
    // (plus O(Δt) from the time derivative).
    let e0 = s.kinetic_energy();
    let dt = 1e-7;
    s.step(secs(dt));
    (s.kinetic_energy() - e0) / dt / e0
}

#[test]
fn smagorinsky_dissipation_matches_the_continuous_model_at_second_order() {
    // Continuous model: dE/dt = −∫ ν_t |S|² dV = −(C_s Δ)² ∫ |S|³ dV. For
    // the 2-D Taylor–Green field S₁₁ = −S₂₂ = cos a cos b, S₁₂ = 0, so
    // |S| = 2|cos a cos b|, ∫|S|³ = 8 (∫₀^{2π}|cos x|³ dx)² L = 8 (8/3)² L,
    // and E = π² L: dE/dt / E = −(C_s Δ)² 512 / (9π²). The filter width is
    // held fixed while the grid is refined, so the discrete operator must
    // converge to this value at second order.
    let cs_delta = 0.05;
    let exact = -cs_delta * cs_delta * 512.0 / (9.0 * PI * PI);
    let ns = [16, 32, 64];
    for plane in [(0, 1), (2, 0), (1, 2)] {
        let errs: Vec<f64> = ns
            .iter()
            .map(|&n| (tg_initial_rate(n, plane, cs_delta) - exact).abs() / exact.abs())
            .collect();
        let hs: Vec<f64> = ns.iter().map(|&n| 1.0 / n as f64).collect();
        let orders = observed_orders(&hs, &errs);
        eprintln!("SGS dissipation {plane:?}: rel. errors {errs:?}, orders {orders:?}");
        assert!(errs[2] < 5e-3, "{errs:?}");
        assert!(orders.iter().all(|p| (1.8..2.4).contains(p)), "{orders:?}");
    }
}

fn wavy3(x: [f64; 3]) -> [f64; 3] {
    let [a, b, c] = x;
    [
        (a + 0.3).sin() * (2.0 * c).cos() + 0.4 * (b - 0.1).cos(),
        0.6 * (c + 0.2).sin() * (a - 0.4).cos() + 0.1,
        0.7 * (a - 0.2).cos() * (b + 0.5).sin() - 0.2,
    ]
}

#[test]
fn les_conserves_momentum_and_heat_and_only_dissipates_energy() {
    // The sub-grid stress and heat flux are in flux form, so momentum and
    // heat are conserved to rounding in a periodic box; the energy
    // production −Σ 2ν_t S:S is non-positive, so with ν = κ = 0 the kinetic
    // energy and temperature variance can only fall.
    let mut s = Boussinesq::new(
        [16; 3],
        [m(2.0 * PI); 3],
        [[Side::Periodic; 2]; 3],
        inviscid(),
    )
    .with_smagorinsky(Smagorinsky::lilly(C_K, PR_T), None);
    s.initialize(wavy3, |x| T0 + (x[0] + x[2]).sin() + 0.5 * x[1].cos());
    let (p0, h0) = (s.momentum(), s.heat_content());
    let var = |s: &Boussinesq| {
        let n = s.cells();
        let mut v = 0.0;
        for k in 1..=n[2] {
            for j in 1..=n[1] {
                for i in 1..=n[0] {
                    v += (s.temperature([i, j, k]) - T0).powi(2);
                }
            }
        }
        v
    };
    let (mut e, mut tv) = (s.kinetic_energy(), var(&s));
    let e0 = e;
    for _ in 0..200 {
        let dt = s.stable_time_step();
        s.step(dt);
        let (e1, tv1) = (s.kinetic_energy(), var(&s));
        assert!(e1 < e, "energy rose: {e} -> {e1}");
        assert!(tv1 < tv, "temperature variance rose: {tv} -> {tv1}");
        (e, tv) = (e1, tv1);
    }
    let p = s.momentum();
    for d in 0..3 {
        assert!(
            (p[d] - p0[d]).abs() < 1e-12 * e0.sqrt() * 2.0 * PI,
            "{p0:?} {p:?}"
        );
    }
    assert!((s.heat_content() - h0).abs() < 1e-13 * h0);
    eprintln!("LES energy after 200 steps: {:.4} of initial", e / e0);
    assert!(e / e0 < 0.99, "the model should dissipate: {}", e / e0);
}

#[test]
fn plane_couette_flow_is_an_exact_steady_state_with_walls() {
    // Between a wall at rest and one moving at U, u = U z/H has uniform
    // strain, hence uniform ν_t, so the stress is uniform and the linear
    // profile stays exactly steady. Checks the eddy viscosity next to
    // no-slip walls (ghost cells), where a wrong boundary closure would
    // create a spurious stress divergence.
    let u_wall = 2.0;
    let top = Side::NoSlip {
        velocity: [
            Velocity::new::<meter_per_second>(u_wall),
            Velocity::new::<meter_per_second>(0.0),
            Velocity::new::<meter_per_second>(0.0),
        ],
        thermal: Thermal::Adiabatic,
    };
    let bottom = Side::wall(Thermal::Adiabatic);
    let mut s = Boussinesq::new(
        [4, 1, 16],
        [m(1.0), m(1.0), m(1.0)],
        [[Side::Periodic; 2], [Side::Periodic; 2], [bottom, top]],
        inviscid(),
    )
    .with_smagorinsky(Smagorinsky::lilly(C_K, PR_T), Some(m(0.5)));
    s.initialize(|x| [u_wall * x[2], 0.0, 0.0], |_| T0);
    for _ in 0..200 {
        let dt = s.stable_time_step();
        s.step(dt);
    }
    for k in 1..=16 {
        let z = (k as f64 - 0.5) / 16.0;
        let u = s.velocity(0, [2, 1, k]);
        assert!((u - u_wall * z).abs() < 1e-12, "z = {z}: {u}");
    }
}
