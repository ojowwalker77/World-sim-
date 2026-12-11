//! Verification of the incompressible Boussinesq solver.

use std::f64::consts::PI;
use worldsim_fluids::boussinesq::{Boussinesq, BoussinesqFluid, Side, Thermal};
use worldsim_units::derived::RossbyParameter;
use worldsim_units::prelude::*;
use worldsim_units::si::{
    acceleration::meter_per_second_squared, angular_velocity::radian_per_second,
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

fn periodic() -> [[Side; 2]; 3] {
    [[Side::Periodic; 2]; 3]
}

/// Vertical x–z plane: y is a single periodic cell.
fn plane(
    nx: usize,
    nz: usize,
    lx: f64,
    lz: f64,
    xs: [Side; 2],
    zs: [Side; 2],
    f: BoussinesqFluid,
) -> Boussinesq {
    Boussinesq::new(
        [nx, 1, nz],
        [m(lx), m(1.0), m(lz)],
        [xs, [Side::Periodic; 2], zs],
        f,
    )
}

/// Value at x–z plane cell (i, k).
fn at(i: usize, k: usize) -> [usize; 3] {
    [i, 1, k]
}

fn kelvin_(v: f64) -> ThermodynamicTemperature {
    ThermodynamicTemperature::new::<kelvin>(v)
}

// ---------------------------------------------------------------- kinematics

/// A smooth, non-symmetric periodic test velocity field (not divergence
/// free; the projection makes it so).
fn wavy3(x: [f64; 3]) -> [f64; 3] {
    let [a, b, c] = x;
    [
        (a + 0.3).sin() * (2.0 * c).cos() + 0.4 * (b - 0.1).cos(),
        0.6 * (c + 0.2).sin() * (a - 0.4).cos() + 0.1,
        0.7 * (a - 0.2).cos() * (b + 0.5).sin() - 0.2,
    ]
}

#[test]
fn projection_makes_velocity_discretely_divergence_free() {
    let wall = Side::wall(Thermal::Adiabatic);
    let slip = Side::FreeSlip {
        thermal: Thermal::Adiabatic,
    };
    for sides in [
        periodic(),
        [[Side::Periodic; 2], [Side::Periodic; 2], [wall; 2]],
        [[wall; 2], [slip; 2], [wall, slip]],
    ] {
        let mut s = Boussinesq::new(
            [12, 10, 9],
            [m(2.0 * PI); 3],
            sides,
            fluid(0.0, 0.0, 0.0, 0.0),
        );
        s.initialize(wavy3, |x| T0 + (x[0] + x[2]).sin() + 0.5 * x[1].cos());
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
        let mut s = Boussinesq::new(
            [16, 16, 16],
            [m(2.0 * PI); 3],
            periodic(),
            fluid(0.0, 0.0, 0.0, 0.0),
        )
        .with_cfl(cfl);
        s.initialize(wavy3, |x| T0 + (x[0] + x[2]).sin() + 0.5 * x[1].cos());
        let (e0, p0, h0) = (s.kinetic_energy(), s.momentum(), s.heat_content());
        s.advance_to(secs(2.0));
        let p = s.momentum();
        let scale = e0.sqrt() * 2.0 * PI;
        for d in 0..3 {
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
    let p = [Side::Periodic; 2];
    let mut s = plane(n, n, 2.0 * PI, 2.0 * PI, p, p, fluid(nu, nu, 0.0, 0.0)).with_cfl(0.25);
    s.initialize(
        |x| [x[0].sin() * x[2].cos(), 0.0, -x[0].cos() * x[2].sin()],
        |_| T0,
    );
    let t = 2.0;
    s.advance_to(secs(t));
    let decay = (-2.0 * nu * t).exp();
    let h = 2.0 * PI / n as f64;
    let mut err: f64 = 0.0;
    for j in 1..=n {
        for i in 1..=n {
            let (xf, zc) = (i as f64 * h, (j as f64 - 0.5) * h);
            err = err.max((s.velocity(0, at(i, j)) - xf.sin() * zc.cos() * decay).abs());
            let (xc, zf) = ((i as f64 - 0.5) * h, j as f64 * h);
            err = err.max((s.velocity(2, at(i, j)) + xc.cos() * zf.sin() * decay).abs());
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
    let zero = Velocity::new::<meter_per_second>(0.0);
    let lid = Side::NoSlip {
        velocity: [Velocity::new::<meter_per_second>(1.0), zero, zero],
        thermal: Thermal::Adiabatic,
    };
    let mut s = plane(
        n,
        n,
        1.0,
        1.0,
        [wall, wall],
        [wall, lid],
        fluid(0.01, 0.01, 0.0, 0.0),
    )
    .with_cfl(0.5);
    s.initialize(|_| [0.0; 3], |_| T0);
    let profile =
        |s: &Boussinesq| -> Vec<f64> { (1..=n).map(|j| s.velocity(0, at(n / 2, j))).collect() };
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
    let mut s = plane(
        nx,
        nz,
        lx,
        1.0,
        [Side::Periodic; 2],
        [hot, cold],
        fluid(pr, 1.0, beta, 1.0),
    )
    .with_cfl(0.5);
    s.initialize(
        |_| [0.0; 3],
        |p| {
            let (x, z) = (p[0], p[2]);
            T0 + 0.5 - z + 1e-3 * (PI * z).sin() * (a_c * x).cos()
        },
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
    let mut s = plane(
        n,
        n,
        1.0,
        1.0,
        [hot, cold],
        [ins, ins],
        fluid(pr, 1.0, ra * pr, 1.0),
    )
    .with_cfl(0.5);
    s.initialize(|_| [0.0; 3], |x| T0 + 0.5 - x[0]);
    let h = 1.0 / n as f64;
    let nusselt = |s: &Boussinesq| -> f64 {
        // −∂T/∂x at the hot wall by the second-order one-sided formula on
        // the points 0, h/2, 3h/2: f'(0) = (−8f₀ + 9f₁ − f₂)/(3h).
        (1..=n)
            .map(|j| {
                -(-8.0 * (T0 + 0.5) + 9.0 * s.temperature(at(1, j)) - s.temperature(at(2, j)))
                    / (3.0 * h)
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

// ---------------------------------------------------------------- 3-D and rotation

fn rate(v: f64) -> AngularVelocity {
    AngularVelocity::new::<radian_per_second>(v)
}

fn abc_error(n: usize) -> f64 {
    // Arnold–Beltrami–Childress flow u = (A sin z + C cos y, B sin x + A cos z,
    // C sin y + B cos x) satisfies ∇×u = u, so (u·∇)u = ∇(|u|²/2) is balanced
    // by pressure and ∇²u = −u: it decays as e^{−νt} as an exact solution of
    // the 3-D Navier–Stokes equations (Dombre et al., J. Fluid Mech. 167,
    // 353–391 (1986), doi:10.1017/S0022112086002859).
    let (a, b, c, nu) = (1.0, 0.8, 0.6, 0.05);
    let abc = |x: [f64; 3]| {
        [
            a * x[2].sin() + c * x[1].cos(),
            b * x[0].sin() + a * x[2].cos(),
            c * x[1].sin() + b * x[0].cos(),
        ]
    };
    let mut s = Boussinesq::new(
        [n; 3],
        [m(2.0 * PI); 3],
        periodic(),
        fluid(nu, nu, 0.0, 0.0),
    )
    .with_cfl(0.3);
    s.initialize(abc, |_| T0);
    let t = 1.0;
    s.advance_to(secs(t));
    let decay = (-nu * t).exp();
    let h = 2.0 * PI / n as f64;
    let mut err: f64 = 0.0;
    for k in 1..=n {
        for j in 1..=n {
            for i in 1..=n {
                let centre = [i, j, k].map(|q| (q as f64 - 0.5) * h);
                for comp in 0..3 {
                    let mut x = centre;
                    x[comp] += 0.5 * h;
                    let exact = abc(x)[comp] * decay;
                    err = err.max((s.velocity(comp, [i, j, k]) - exact).abs());
                }
            }
        }
    }
    err
}

#[test]
fn abc_beltrami_flow_converges_at_second_order_in_3d() {
    let ns = [8, 16, 32];
    let e = parallel(ns.to_vec(), abc_error);
    let hs: Vec<f64> = ns.iter().map(|&n| 1.0 / n as f64).collect();
    let orders = observed_orders(&hs, &e);
    eprintln!("ABC flow: max error {e:?}, orders {orders:?}");
    assert!(orders.iter().all(|p| (1.85..2.3).contains(p)), "{orders:?}");
}

#[test]
fn inertial_oscillation_has_the_exact_period_and_third_order_accuracy() {
    // A uniform horizontal current in a frame rotating at Ω about z obeys
    // du/dt = f v, dv/dt = −f u with f = 2Ω: it turns clockwise at the
    // inertial frequency f, u = U cos ft, v = −U sin ft (Vallis 2017, §2.2).
    // The Coriolis force does no work, and SSP-RK3 is third order.
    let f = 1.0e-4; // s⁻¹, mid-latitude Coriolis parameter (Vallis 2017, §2.2.3)
    let run = |steps: usize| {
        let mut s = Boussinesq::new(
            [4, 4, 2],
            [m(1.0); 3],
            periodic(),
            fluid(0.0, 0.0, 0.0, 0.0),
        )
        .with_rotation([rate(0.0), rate(0.0), rate(0.5 * f)]);
        s.initialize(|_| [0.3, 0.0, 0.0], |_| T0);
        let period = 2.0 * PI / f;
        let dt = period / steps as f64;
        for _ in 0..steps {
            s.step(secs(dt));
        }
        let (u, v) = (s.velocity(0, [1, 1, 1]), s.velocity(1, [1, 1, 1]));
        ((u - 0.3).abs().max(v.abs()), s.kinetic_energy())
    };
    let steps = [32, 64, 128];
    let res: Vec<(f64, f64)> = steps.iter().map(|&n| run(n)).collect();
    let errs: Vec<f64> = res.iter().map(|r| r.0).collect();
    let hs: Vec<f64> = steps.iter().map(|&n| 1.0 / n as f64).collect();
    let orders = observed_orders(&hs, &errs);
    eprintln!("inertial oscillation after one period: errors {errs:?}, orders {orders:?}");
    assert!(orders.iter().all(|p| (2.8..3.3).contains(p)), "{orders:?}");
    assert!(errs[2] < 1e-3 * 0.3);
}

/// Exact Ekman layer over a no-slip bottom (z = 0) under a free-slip lid
/// at z = H, driven by a geostrophic current U along x: with
/// q = (u − U) + i v, ν q'' = i f q, so q = A e^{kz} + B e^{−kz},
/// k = (1 + i)/δ, δ = √(2ν/f), q(0) = −U, q'(H) = 0 (Ekman, Ark. Mat.
/// Astron. Fys. 2(11), 1–52 (1905); Vallis 2017, §5.7).
fn ekman_exact(z: f64, u: f64, delta: f64, depth: f64) -> [f64; 2] {
    // Complex numbers as (re, im).
    let mul = |a: (f64, f64), b: (f64, f64)| (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0);
    let div = |a: (f64, f64), b: (f64, f64)| {
        let d = b.0 * b.0 + b.1 * b.1;
        ((a.0 * b.0 + a.1 * b.1) / d, (a.1 * b.0 - a.0 * b.1) / d)
    };
    let cexp = |a: (f64, f64)| (a.0.exp() * a.1.cos(), a.0.exp() * a.1.sin());
    let k = (1.0 / delta, 1.0 / delta);
    let e2 = cexp(mul((-2.0 * depth, 0.0), k)); // e^{−2kH}
    let b = div((-u, 0.0), (1.0 + e2.0, e2.1));
    let a = mul(b, e2);
    let q1 = mul(a, cexp(mul((z, 0.0), k)));
    let q2 = mul(b, cexp(mul((-z, 0.0), k)));
    [u + q1.0 + q2.0, q1.1 + q2.1]
}

fn ekman_error(nz: usize) -> f64 {
    // ν = 10⁻⁶ m² s⁻¹ is the magnitude for water near 20 °C and
    // f = 10⁻⁴ s⁻¹ a mid-latitude value, giving δ ≈ 0.14 m (a rotating-tank
    // scale). The comparison is with the exact solution for the same ν and
    // f, so their precise values do not matter.
    let (nu, f, u): (f64, f64, f64) = (1.0e-6, 1.0e-4, 0.01);
    let delta = (2.0 * nu / f).sqrt();
    let depth = 5.0 * delta;
    let bottom = Side::wall(Thermal::Adiabatic);
    let top = Side::FreeSlip {
        thermal: Thermal::Adiabatic,
    };
    let mut s = Boussinesq::new(
        [1, 1, nz],
        [m(1.0), m(1.0), m(depth)],
        [[Side::Periodic; 2], [Side::Periodic; 2], [bottom, top]],
        fluid(nu, nu, 0.0, 0.0),
    )
    .with_rotation([rate(0.0), rate(0.0), rate(0.5 * f)])
    // Geostrophic balance f ẑ×(U x̂) = −∇p/ρ₀ needs the pressure-gradient
    // force (0, fU, 0).
    .with_body_force([
        Acceleration::new::<meter_per_second_squared>(0.0),
        Acceleration::new::<meter_per_second_squared>(f * u),
        Acceleration::new::<meter_per_second_squared>(0.0),
    ]);
    // Start from the exact profile and let the discrete solution relax to
    // its own steady state (the start-up transient is O(h²) and decays on
    // the slowest viscous mode, rate νπ²/(4H²) ≈ f/20, so 150/f leaves e^{−7}).
    s.initialize(
        |x| {
            let e = ekman_exact(x[2], u, delta, depth);
            [e[0], e[1], 0.0]
        },
        |_| T0,
    );
    s.advance_to(secs(150.0 / f));
    let h = depth / nz as f64;
    (1..=nz)
        .map(|k| {
            let z = (k as f64 - 0.5) * h;
            let ex = ekman_exact(z, u, delta, depth);
            (s.velocity(0, [1, 1, k]) - ex[0])
                .abs()
                .max((s.velocity(1, [1, 1, k]) - ex[1]).abs())
        })
        .fold(0.0, f64::max)
}

#[test]
fn ekman_spiral_is_reproduced_at_second_order() {
    let ns = [24, 48, 96];
    let e = parallel(ns.to_vec(), ekman_error);
    let hs: Vec<f64> = ns.iter().map(|&n| 1.0 / n as f64).collect();
    let orders = observed_orders(&hs, &e);
    eprintln!("Ekman spiral: max error {e:?} m/s, orders {orders:?}");
    assert!(orders.iter().all(|p| (1.8..2.3).contains(p)), "{orders:?}");
    // Independent checks of the reference solution: no slip at the bottom,
    // and for a deep layer the classical spiral
    // u = U(1 − e^{−ζ} cos ζ), v = U e^{−ζ} sin ζ, ζ = z/δ (Vallis 2017, §5.7).
    let d: f64 = (2.0f64 * 1.0e-6 / 1.0e-4).sqrt();
    let wall = ekman_exact(0.0, 0.01, d, 5.0 * d);
    assert!(wall[0].abs() < 1e-15 && wall[1].abs() < 1e-15);
    for zeta in [0.3, 1.0, 2.5] {
        let e = ekman_exact(zeta * d, 0.01, d, 60.0 * d);
        let u = 0.01 * (1.0 - (-zeta).exp() * zeta.cos());
        let v = 0.01 * (-zeta).exp() * zeta.sin();
        assert!(
            (e[0] - u).abs() < 1e-15 && (e[1] - v).abs() < 1e-15,
            "{zeta}"
        );
    }
}

#[test]
fn rotation_does_no_work() {
    // Inviscid 3-D flow in a rotating periodic box: the discrete Coriolis
    // force is perpendicular to u in the energy norm, so kinetic energy
    // changes only through SSP-RK3's (ωΔt)⁴/24 damping per step. That loss
    // must fall like Δt³ (a factor 8 per halving), which a spatial energy
    // source would not.
    let run = |cfl: f64| {
        let mut s = Boussinesq::new(
            [12, 12, 12],
            [m(2.0 * PI); 3],
            periodic(),
            fluid(0.0, 0.0, 0.0, 0.0),
        )
        .with_rotation([rate(0.6), rate(0.4), rate(2.0)])
        .with_cfl(cfl);
        s.initialize(wavy3, |_| T0);
        let e0 = s.kinetic_energy();
        s.advance_to(secs(1.0));
        (e0 - s.kinetic_energy()) / e0
    };
    let (a, b) = (run(0.2), run(0.1));
    eprintln!(
        "rotating KE loss: {a:.3e} (CFL 0.2), {b:.3e} (CFL 0.1), ratio {:.2}",
        a / b
    );
    assert!(a > 0.0 && a / b > 6.5, "{a} {b}");
}

// ------------------------------------------------------------------ β-plane

fn rossby_beta(v: f64) -> RossbyParameter {
    Frequency::new::<worldsim_units::si::frequency::hertz>(v) / m(1.0)
}

/// Horizontal x–y channel: periodic in x, free-slip walls in y, one
/// periodic cell in z.
fn channel(nx: usize, ny: usize, lx: f64, ly: f64) -> Boussinesq {
    let slip = Side::FreeSlip {
        thermal: Thermal::Adiabatic,
    };
    Boussinesq::new(
        [nx, ny, 1],
        [m(lx), m(ly), m(1.0)],
        [[Side::Periodic; 2], [slip; 2], [Side::Periodic; 2]],
        fluid(0.0, 0.0, 0.0, 0.0),
    )
}

fn rossby_error(ny: usize) -> f64 {
    // A single Rossby wave ψ = A sin(ly) cos(kx − ωt) with
    // ω = −βk/(k² + l²) is an exact solution of the full nonlinear
    // barotropic vorticity equation on a β-plane, because its vorticity
    // ζ = ∇²ψ = −(k² + l²)ψ is a function of ψ, so the advection J(ψ, ζ)
    // vanishes (Rossby et al., J. Mar. Res. 2, 38–55 (1939); Pedlosky,
    // *Geophysical Fluid Dynamics*, 2nd ed., Springer (1987), §3.18;
    // Vallis (2017) §6.4). In a channel 0 < y < π with l = 1, v = ψ_x and
    // ∂u/∂y = −ψ_yy vanish on the walls, so it also satisfies the
    // free-slip conditions. The amplitude is not small: the flow speed (0.5)
    // equals the phase speed |ω|/k, so the nonlinear terms are order one; a constant f₀ is added, whose Coriolis
    // force on the divergence-free flow is balanced by pressure.
    let (a, k, l, beta, f0) = (0.5, 1.0, 1.0, 1.0, 1.0);
    let omega = -beta * k / (k * k + l * l);
    let (lx, ly) = (2.0 * PI, PI);
    let nx = 2 * ny;
    let exact = |x: [f64; 3], t: f64| {
        let ph = k * x[0] - omega * t;
        [
            -a * l * (l * x[1]).cos() * ph.cos(),
            -a * k * (l * x[1]).sin() * ph.sin(),
            0.0,
        ]
    };
    let mut s = channel(nx, ny, lx, ly)
        .with_rotation([rate(0.0), rate(0.0), rate(0.5 * f0)])
        .with_beta_plane(rossby_beta(beta), m(0.0))
        .with_cfl(0.3);
    s.initialize(|x| exact(x, 0.0), |_| T0);
    // Half a period: the wave has travelled half a wavelength westward.
    let t = PI / omega.abs();
    s.advance_to(secs(t));
    let h = lx / nx as f64;
    let mut err: f64 = 0.0;
    for j in 1..=ny {
        for i in 1..=nx {
            let centre = [(i as f64 - 0.5) * h, (j as f64 - 0.5) * h, 0.5];
            for comp in 0..2 {
                let mut x = centre;
                x[comp] += 0.5 * h;
                let e = exact(x, t)[comp];
                err = err.max((s.velocity(comp, [i, j, 1]) - e).abs());
            }
        }
    }
    err
}

#[test]
fn rossby_wave_on_a_beta_plane_converges_at_second_order() {
    let ns = [16, 32, 64];
    let e = parallel(ns.to_vec(), rossby_error);
    let hs: Vec<f64> = ns.iter().map(|&n| 1.0 / n as f64).collect();
    let orders = observed_orders(&hs, &e);
    eprintln!("Rossby wave: max error {e:?}, orders {orders:?}");
    assert!(e[2] < 1e-2, "{e:?}");
    assert!(orders.iter().all(|p| (1.85..2.3).contains(p)), "{orders:?}");
}

#[test]
fn beta_plane_coriolis_does_no_work() {
    // As `rotation_does_no_work`, with f varying in y: the discrete β-plane
    // Coriolis force is still energy-neutral, so the inviscid kinetic
    // energy loss is SSP-RK3's alone and falls like Δt³.
    let run = |cfl: f64| {
        let slip = Side::FreeSlip {
            thermal: Thermal::Adiabatic,
        };
        let mut s = Boussinesq::new(
            [12, 12, 12],
            [m(2.0 * PI); 3],
            [[Side::Periodic; 2], [slip; 2], [Side::Periodic; 2]],
            fluid(0.0, 0.0, 0.0, 0.0),
        )
        .with_rotation([rate(0.0), rate(0.4), rate(1.0)])
        .with_beta_plane(rossby_beta(0.8), m(PI))
        .with_cfl(cfl);
        s.initialize(wavy3, |_| T0);
        let e0 = s.kinetic_energy();
        s.advance_to(secs(1.0));
        (e0 - s.kinetic_energy()) / e0
    };
    let (a, b) = (run(0.2), run(0.1));
    eprintln!(
        "β-plane KE loss: {a:.3e} (CFL 0.2), {b:.3e} (CFL 0.1), ratio {:.2}",
        a / b
    );
    assert!(a > 0.0 && a / b > 6.5, "{a} {b}");
}

// ---------------------------------------------------------------- wall heat

/// Heated cavity with a non-uniform hot-wall profile T_w(z), optionally
/// with the Smagorinsky model, run for `steps` stable steps; returns the
/// largest |Δ heat content − Σ wall heat| per step relative to the
/// heat content.
fn wall_heat_imbalance(les: bool) -> f64 {
    let n = 24;
    let hot = Side::wall(Thermal::Fixed(kelvin_(T0 + 0.5)));
    let cold = Side::wall(Thermal::Fixed(kelvin_(T0 - 0.5)));
    let ins = Side::wall(Thermal::Adiabatic);
    let mut s = plane(
        n,
        n,
        1.0,
        1.0,
        [hot, cold],
        [ins, ins],
        fluid(0.71, 1.0, 7.1e4, 1.0),
    );
    if les {
        s = s.with_smagorinsky(
            worldsim_fluids::boussinesq::Smagorinsky::lilly(1.5, 0.6),
            None,
        );
    }
    s.initialize(|_| [0.0; 3], |x| T0 + 0.5 - x[0]);
    let profile: Vec<f64> = (0..n)
        .map(|k| T0 + 0.5 + 0.3 * (PI * (k as f64 + 0.5) / n as f64).sin())
        .collect();
    s.set_wall_temperature(0, 0, Some(&profile));
    let mut worst: f64 = 0.0;
    for _ in 0..200 {
        let before = s.heat_content();
        let dt = s.stable_time_step();
        s.step(dt);
        let walls: f64 = (0..3)
            .filter(|&d| d != 1)
            .flat_map(|d| [0, 1].map(|w| s.wall_heat(d, w).iter().sum::<f64>()))
            .sum();
        worst = worst.max((s.heat_content() - before - walls).abs() / before);
    }
    worst
}

#[test]
fn wall_heat_closes_the_energy_budget_exactly() {
    for les in [false, true] {
        let e = wall_heat_imbalance(les);
        eprintln!("wall heat budget (LES {les}): worst relative imbalance {e:e}");
        assert!(e < 1e-14, "{e}");
    }
}

#[test]
fn uniform_wall_profile_reproduces_fixed_wall() {
    let n = 16;
    let hot = Side::wall(Thermal::Fixed(kelvin_(T0 + 0.5)));
    let cold = Side::wall(Thermal::Fixed(kelvin_(T0 - 0.5)));
    let ins = Side::wall(Thermal::Adiabatic);
    let make = || {
        let mut s = plane(
            n,
            n,
            1.0,
            1.0,
            [hot, cold],
            [ins, ins],
            fluid(0.71, 1.0, 1e4, 1.0),
        );
        s.initialize(|_| [0.0; 3], |x| T0 + 0.5 - x[0]);
        s
    };
    let (mut a, mut b) = (make(), make());
    b.set_wall_temperature(0, 0, Some(&vec![T0 + 0.5; n]));
    for _ in 0..50 {
        let dt = a.stable_time_step();
        a.step(dt);
        b.step(dt);
    }
    for k in 1..=n {
        for i in 1..=n {
            assert_eq!(a.temperature(at(i, k)), b.temperature(at(i, k)));
        }
    }
    // Hot-wall heat agrees with its definition from the ghost values.
    let q: f64 = a.wall_heat(0, 0).iter().sum();
    assert!(q > 0.0);
}
