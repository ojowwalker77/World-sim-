//! Verification of the incompressible Boussinesq solver.

use std::f64::consts::PI;
use worldsim_fluids::boussinesq::{Boussinesq2d, BoussinesqFluid, Side, Thermal};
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

fn fluid(nu: f64, kappa: f64, beta: f64, g: f64) -> BoussinesqFluid {
    BoussinesqFluid::new(
        KinematicViscosity::new::<k_m2s>(nu),
        DiffusionCoefficient::new::<d_m2s>(kappa),
        TemperatureCoefficient::new::<per_kelvin>(beta),
        Acceleration::new::<meter_per_second_squared>(g),
        ThermodynamicTemperature::new::<kelvin>(T0),
    )
}

fn m(v: f64) -> Length {
    Length::new::<meter>(v)
}

fn secs(v: f64) -> Time {
    Time::new::<second>(v)
}

fn periodic() -> [[Side; 2]; 2] {
    [[Side::Periodic; 2]; 2]
}

fn kelvin_(v: f64) -> ThermodynamicTemperature {
    ThermodynamicTemperature::new::<kelvin>(v)
}

// ---------------------------------------------------------------- kinematics

/// A smooth, non-symmetric periodic test field.
fn wavy(x: f64, z: f64) -> [f64; 3] {
    [
        (x + 0.3).sin() * (2.0 * z).cos() + 0.4 * (z - 0.1).cos(),
        0.7 * (x - 0.2).cos() * (z + 0.5).sin() - 0.2,
        T0 + (x + z).sin() + 0.5 * (2.0 * x).cos(),
    ]
}

#[test]
fn projection_makes_velocity_discretely_divergence_free() {
    for sides in [
        periodic(),
        [[Side::Periodic; 2], [Side::wall(Thermal::Adiabatic); 2]],
        [[Side::wall(Thermal::Adiabatic); 2]; 2],
    ] {
        let mut s = Boussinesq2d::new(
            [24, 18],
            [m(2.0 * PI), m(2.0 * PI)],
            sides,
            fluid(0.0, 0.0, 0.0, 0.0),
        );
        s.initialize(
            |x, z| wavy(x, z)[0],
            |x, z| wavy(x, z)[1],
            |x, z| wavy(x, z)[2],
        );
        // Velocities are O(1) and Δx = O(0.3): rounding-level divergence.
        let d = s.max_divergence();
        assert!(d < 1e-12, "{sides:?}: {d}");
    }
}

#[test]
fn inviscid_periodic_flow_conserves_momentum_heat_and_energy() {
    // With ν = κ = 0 the divergence-form MAC scheme conserves momentum
    // and heat exactly and kinetic energy up to the time-integration error
    // (Morinishi et al. 1998). SSP-RK3 damps an oscillation of frequency ω
    // by (ωΔt)⁴/24 per step, so the energy error over a fixed time falls
    // like Δt³.
    let run = |cfl: f64| {
        let mut s = Boussinesq2d::new(
            [32, 32],
            [m(2.0 * PI), m(2.0 * PI)],
            periodic(),
            fluid(0.0, 0.0, 0.0, 0.0),
        )
        .with_cfl(cfl);
        s.initialize(
            |x, z| wavy(x, z)[0],
            |x, z| wavy(x, z)[1],
            |x, z| wavy(x, z)[2],
        );
        let (e0, p0, h0) = (s.kinetic_energy(), s.momentum(), s.heat_content());
        s.advance_to(secs(2.0));
        let p = s.momentum();
        let scale = e0.sqrt() * 2.0 * PI;
        for d in 0..2 {
            assert!(
                (p[d] - p0[d]).abs() < 1e-12 * scale,
                "momentum {d}: {p0:?} -> {p:?}"
            );
        }
        assert!((s.heat_content() - h0).abs() < 1e-13 * h0);
        assert!(s.max_divergence() < 1e-11);
        (e0 - s.kinetic_energy()) / e0
    };
    let (a, b) = (run(0.4), run(0.2));
    eprintln!("inviscid KE loss: {a:.3e} (CFL 0.4), {b:.3e} (CFL 0.2)");
    assert!((0.0..1e-4).contains(&a), "{a}");
    assert!(a / b > 6.0, "{a} {b}");
}

// ---------------------------------------------------------------- Taylor–Green

fn tg_error(n: usize) -> f64 {
    // Taylor & Green (1937): u = sin x cos z e^{−2νt}, w = −cos x sin z e^{−2νt}
    // solves the incompressible Navier–Stokes equations exactly.
    let nu = 0.05;
    let mut s = Boussinesq2d::new(
        [n, n],
        [m(2.0 * PI), m(2.0 * PI)],
        periodic(),
        fluid(nu, nu, 0.0, 0.0),
    )
    .with_cfl(0.25);
    s.initialize(
        |x, z| x.sin() * z.cos(),
        |x, z| -x.cos() * z.sin(),
        |_, _| T0,
    );
    let t = 2.0;
    s.advance_to(secs(t));
    let decay = (-2.0 * nu * t).exp();
    let h = 2.0 * PI / n as f64;
    let mut err: f64 = 0.0;
    for j in 1..=n {
        for i in 1..=n {
            let (xf, zc) = (i as f64 * h, (j as f64 - 0.5) * h);
            err = err.max((s.u_face(i, j) - xf.sin() * zc.cos() * decay).abs());
            let (xc, zf) = ((i as f64 - 0.5) * h, j as f64 * h);
            err = err.max((s.w_face(i, j) + xc.cos() * zf.sin() * decay).abs());
        }
    }
    err
}

#[test]
fn taylor_green_vortex_converges_at_second_order() {
    let ns = [16, 32, 64];
    let e: Vec<f64> = ns.iter().map(|&n| tg_error(n)).collect();
    let hs: Vec<f64> = ns.iter().map(|&n| 1.0 / n as f64).collect();
    let orders = observed_orders(&hs, &e);
    eprintln!("Taylor–Green (incompressible): max error {e:?}, orders {orders:?}");
    assert!(orders.iter().all(|p| (1.9..2.2).contains(p)), "{orders:?}");
}

// ---------------------------------------------------------------- cavity

/// Ghia, Ghia & Shin (1982), Table I, Re = 100 (see navier_stokes.rs).
const GHIA_RE100_U: [(f64, f64); 17] = [
    (1.0000, 1.00000),
    (0.9766, 0.84123),
    (0.9688, 0.78871),
    (0.9609, 0.73722),
    (0.9531, 0.68717),
    (0.8516, 0.23151),
    (0.7344, 0.00332),
    (0.6172, -0.13641),
    (0.5000, -0.20581),
    (0.4531, -0.21090),
    (0.2813, -0.15662),
    (0.1719, -0.10150),
    (0.1016, -0.06434),
    (0.0703, -0.04775),
    (0.0625, -0.04192),
    (0.0547, -0.03717),
    (0.0000, 0.00000),
];

#[test]
fn lid_driven_cavity_matches_ghia_at_re_100() {
    let n = 64;
    let wall = Side::wall(Thermal::Adiabatic);
    let lid = Side::Wall {
        velocity: Velocity::new::<meter_per_second>(1.0),
        thermal: Thermal::Adiabatic,
    };
    let mut s = Boussinesq2d::new(
        [n, n],
        [m(1.0), m(1.0)],
        [[wall, wall], [wall, lid]],
        fluid(0.01, 0.01, 0.0, 0.0),
    )
    .with_cfl(0.5);
    s.initialize(|_, _| 0.0, |_, _| 0.0, |_, _| T0);
    let profile = |s: &Boussinesq2d| -> Vec<f64> { (1..=n).map(|j| s.u_face(n / 2, j)).collect() };
    let mut last = profile(&s);
    let mut t = 0.0;
    loop {
        t += 1.0;
        s.advance_to(secs(t));
        let now = profile(&s);
        let change = now
            .iter()
            .zip(&last)
            .map(|(a, b)| (a - b).abs())
            .fold(0.0, f64::max);
        last = now;
        if change < 1e-5 || t >= 100.0 {
            eprintln!("cavity: steady to {change:.1e} per unit time at t = {t}");
            break;
        }
    }
    // x = 0.5 is exactly the u face n/2.
    let h = 1.0 / n as f64;
    let mut ys = vec![0.0];
    let mut us = vec![0.0];
    for (j, u) in last.iter().enumerate() {
        ys.push((j as f64 + 0.5) * h);
        us.push(*u);
    }
    ys.push(1.0);
    us.push(1.0);
    let mut worst: f64 = 0.0;
    for (y, u_ref) in GHIA_RE100_U {
        let k = ys.iter().position(|&v| v >= y).unwrap().max(1);
        let a = (y - ys[k - 1]) / (ys[k] - ys[k - 1]);
        let u = us[k - 1] + a * (us[k] - us[k - 1]);
        worst = worst.max((u - u_ref).abs());
    }
    eprintln!("cavity (incompressible): max |u − u_Ghia| = {worst:.4}");
    assert!(worst < 0.005, "{worst}");
}

// ---------------------------------------------------------------- convection

/// Rayleigh–Bénard growth rate of the kinetic energy for a layer of depth 1
/// (κ = 1, ν = Pr) heated from below, one critical wavelength wide.
fn rb_growth(ra: f64, nz: usize) -> f64 {
    let pr = 1.0;
    let a_c = 3.117; // critical wavenumber, rigid–rigid (Chandrasekhar 1961, Table III)
    let lx = 2.0 * PI / a_c;
    let nx = (nz as f64 * lx).round() as usize;
    let dt_wall = 1.0; // temperature difference, K
                       // Ra = gβΔT d³/(νκ) with g = 1 m s⁻², d = 1 m, κ = 1 m² s⁻¹.
    let beta = ra * pr / dt_wall;
    let hot = Side::wall(Thermal::Fixed(kelvin_(T0 + 0.5)));
    let cold = Side::wall(Thermal::Fixed(kelvin_(T0 - 0.5)));
    let mut s = Boussinesq2d::new(
        [nx, nz],
        [m(lx), m(1.0)],
        [[Side::Periodic; 2], [hot, cold]],
        fluid(pr, 1.0, beta, 1.0),
    )
    .with_cfl(0.5);
    s.initialize(
        |_, _| 0.0,
        |_, _| 0.0,
        |x, z| T0 + 0.5 - z + 1e-3 * (PI * z).sin() * (a_c * x).cos(),
    );
    // Let the perturbation settle onto the most unstable mode, then fit
    // the exponential rate over a further interval.
    s.advance_to(secs(3.0));
    let e1 = s.kinetic_energy();
    s.advance_to(secs(5.0));
    let e2 = s.kinetic_energy();
    0.5 * (e2 / e1).ln() / 2.0
}

/// Runs independent cases on separate threads (each case is serial and
/// deterministic; only wall time changes).
fn parallel<T: Send, R: Send>(cases: Vec<T>, f: impl Fn(T) -> R + Sync) -> Vec<R> {
    std::thread::scope(|sc| {
        let handles: Vec<_> = cases.into_iter().map(|c| sc.spawn(|| f(c))).collect();
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    })
}

/// Richardson extrapolation of a quantity computed on grids of spacing h
/// and h/2 with a method of order p (Richardson, Phil. Trans. R. Soc. A
/// 210, 307–357 (1911); Roache, *Verification and Validation in
/// Computational Science and Engineering*, Hermosa (1998), ch. 5).
fn richardson(coarse: f64, fine: f64, ratio: f64, p: f64) -> f64 {
    fine + (fine - coarse) / (ratio.powf(p) - 1.0)
}

#[test]
fn rayleigh_benard_onset_at_the_critical_rayleigh_number() {
    // Linear stability of a fluid layer between rigid, isothermal plates:
    // Ra_c = 1707.762 at wavenumber a_c = 3.117 (Reid & Harris, Phys. Fluids
    // 1, 102–110 (1958), doi:10.1063/1.1705871; Chandrasekhar, *Hydrodynamic
    // and Hydromagnetic Stability*, OUP (1961), §15). Below Ra_c the
    // perturbation decays, above it grows; interpolating the growth rate
    // gives the discrete critical Rayleigh number on each grid, and
    // Richardson extrapolation of two grids removes the O(h²) error.
    let (ra1, ra2) = (1650.0, 1770.0);
    let runs = parallel(
        vec![(ra1, 24), (ra2, 24), (ra1, 32), (ra2, 32)],
        |(ra, nz)| rb_growth(ra, nz),
    );
    let crit = |s1: f64, s2: f64| ra1 - s1 * (ra2 - ra1) / (s2 - s1);
    for (s1, s2) in [(runs[0], runs[1]), (runs[2], runs[3])] {
        assert!(s1 < 0.0 && s2 > 0.0, "{runs:?}");
    }
    let (c24, c32) = (crit(runs[0], runs[1]), crit(runs[2], runs[3]));
    let extrapolated = richardson(c24, c32, 32.0 / 24.0, 2.0);
    eprintln!("Rayleigh–Bénard: Ra_c ≈ {c24:.1} (nz 24), {c32:.1} (nz 32), extrapolated {extrapolated:.1}");
    for c in [c24, c32] {
        assert!((c - 1707.762).abs() / 1707.762 < 0.01, "{c}");
    }
    assert!((c32 - 1707.762).abs() < (c24 - 1707.762).abs());
    assert!(
        (extrapolated - 1707.762).abs() / 1707.762 < 3e-3,
        "{extrapolated}"
    );
}

/// Mean Nusselt number of de Vahl Davis's differentially heated cavity.
fn heated_cavity_nusselt(ra: f64, n: usize) -> f64 {
    let pr = 0.71;
    let hot = Side::wall(Thermal::Fixed(kelvin_(T0 + 0.5)));
    let cold = Side::wall(Thermal::Fixed(kelvin_(T0 - 0.5)));
    let ins = Side::wall(Thermal::Adiabatic);
    // L = 1 m, κ = 1 m² s⁻¹, ν = Pr κ, g = 1 m s⁻², ΔT = 1 K: Ra = β.
    let mut s = Boussinesq2d::new(
        [n, n],
        [m(1.0), m(1.0)],
        [[hot, cold], [ins, ins]],
        fluid(pr, 1.0, ra * pr, 1.0),
    )
    .with_cfl(0.5);
    s.initialize(|_, _| 0.0, |_, _| 0.0, |x, _| T0 + 0.5 - x);
    let h = 1.0 / n as f64;
    let nusselt = |s: &Boussinesq2d| -> f64 {
        // −∂T/∂x at the hot wall by the second-order one-sided formula on
        // the points 0, h/2, 3h/2: f'(0) = (−8f₀ + 9f₁ − f₂)/(3h).
        (1..=n)
            .map(|j| {
                -(-8.0 * (T0 + 0.5) + 9.0 * s.temperature(1, j) - s.temperature(2, j)) / (3.0 * h)
                    * h
            })
            .sum()
    };
    let mut last = nusselt(&s);
    let mut t = 0.0;
    loop {
        t += 0.02;
        s.advance_to(secs(t));
        let nu = nusselt(&s);
        if (nu - last).abs() < 1e-6 * nu || t > 3.0 {
            eprintln!("cavity Ra {ra:e}: steady at t = {t:.2}, Nu = {nu:.4}");
            return nu;
        }
        last = nu;
    }
}

#[test]
fn heated_cavity_matches_de_vahl_davis() {
    // de Vahl Davis, "Natural convection of air in a square cavity: a bench
    // mark numerical solution", Int. J. Numer. Methods Fluids 3, 249–264
    // (1983), doi:10.1002/fld.1650030305: mean Nusselt numbers 1.118
    // (Ra = 10³), 2.243 (10⁴), 4.519 (10⁵) for Pr = 0.71. The quoted
    // values are Richardson-extrapolated to zero mesh size, so this test
    // compares the extrapolation of two of our grids with them.
    let cases = [(1e3, 1.118, 16), (1e4, 2.243, 16), (1e5, 4.519, 32)];
    let jobs: Vec<(f64, usize)> = cases
        .iter()
        .flat_map(|&(ra, _, n)| [(ra, n), (ra, 2 * n)])
        .collect();
    let nus = parallel(jobs, |(ra, n)| heated_cavity_nusselt(ra, n));
    for (k, &(ra, nu_ref, n)) in cases.iter().enumerate() {
        let (coarse, fine) = (nus[2 * k], nus[2 * k + 1]);
        let ext = richardson(coarse, fine, 2.0, 2.0);
        eprintln!("heated cavity Ra {ra:e}: Nu {coarse:.4} ({n}²), {fine:.4} ({}²), extrapolated {ext:.4}, benchmark {nu_ref}", 2 * n);
        assert!((fine - nu_ref).abs() < (coarse - nu_ref).abs());
        assert!((fine - nu_ref).abs() / nu_ref < 0.03, "Ra {ra}: {fine}");
        assert!((ext - nu_ref).abs() / nu_ref < 5e-3, "Ra {ra}: {ext}");
    }
}
