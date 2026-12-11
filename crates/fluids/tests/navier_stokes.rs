//! Verification of the viscous (Navier–Stokes) terms.

mod common;
use common::*;
use std::f64::consts::PI;
use worldsim_fluids::*;
use worldsim_units::prelude::*;
use worldsim_units::si::{
    dynamic_viscosity::pascal_second, time::second, velocity::meter_per_second,
};
use worldsim_verify::observed_orders;

fn visc(mu: f64, pr: f64) -> ConstantTransport {
    ConstantTransport::new(DynamicViscosity::new::<pascal_second>(mu), pr)
}

// ------------------------------------------------------------ Becker shock

/// Becker's exact viscous shock profile.
///
/// For a calorically perfect gas with constant μ and Pr = 3/4 the steady
/// 1-D Navier–Stokes equations reduce to a scalar ODE (Becker, "Stosswelle
/// und Detonation", Z. Phys. 8, 321–362 (1922), doi:10.1007/BF01329605;
/// derivation in Thompson, *Compressible-Fluid Dynamics*, McGraw-Hill
/// (1972), §8.4, and Johnson, J. Fluid Mech. 745, R1 (2014),
/// doi:10.1017/jfm.2014.107). With mass flux m = ρu, total enthalpy
/// H = h + u²/2 (constant exactly when Pr = 3/4) and momentum flux
/// P = mu + p − (4/3)μu':
///   (4/3) μ u u' = m (γ+1)/(2γ) (u − u₁)(u − u₂),
/// whose implicit solution, with K = 3m(γ+1)/(8μγ), is
///   K x = [u₁ ln(u₁ − u) − u₂ ln(u − u₂)]/(u₁ − u₂) + C.
struct Becker {
    g: f64,
    m: f64,
    h_tot: f64,
    u1: f64,
    u2: f64,
    k: f64,
    c: f64,
}

impl Becker {
    fn new(g: f64, rho1: f64, u1: f64, p1: f64, mu: f64) -> Self {
        let m = rho1 * u1;
        let h_tot = g / (g - 1.0) * p1 / rho1 + 0.5 * u1 * u1;
        // Product of the roots of the quadratic is 2(γ−1)H/(γ+1).
        let u2 = 2.0 * (g - 1.0) * h_tot / ((g + 1.0) * u1);
        let k = 3.0 * m * (g + 1.0) / (8.0 * mu * g);
        let mut b = Self {
            g,
            m,
            h_tot,
            u1,
            u2,
            k,
            c: 0.0,
        };
        // Centre the profile: u = (u₁ + u₂)/2 at x = 0.
        b.c = -b.raw_x(0.5 * (u1 + u2));
        b
    }
    fn raw_x(&self, u: f64) -> f64 {
        ((self.u1 * (self.u1 - u).ln() - self.u2 * (u - self.u2).ln()) / (self.u1 - self.u2))
            / self.k
    }
    /// (ρ, u, p) at x, by bisection of the monotone x(u).
    fn at(&self, x: f64) -> [f64; 3] {
        let (mut lo, mut hi) = (self.u2, self.u1);
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if mid == lo || mid == hi {
                break;
            }
            // x(u) decreases with u.
            if self.raw_x(mid) + self.c > x {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let u = 0.5 * (lo + hi);
        let rho = self.m / u;
        let p = (self.g - 1.0) / self.g * rho * (self.h_tot - 0.5 * u * u);
        [rho, u, p]
    }
}

fn becker_error(n: usize) -> f64 {
    let g = 1.4;
    let mu = 0.025;
    // Upstream Mach 2: ρ₁ = 1, c₁ = 1, u₁ = 2.
    let b = Becker::new(g, 1.0, 2.0, 1.0 / g, mu);
    let (a, z) = (-1.0, 1.0);
    let far = |x: f64| {
        let s = b.at(x);
        Primitive::from_si(s[0], [s[1], 0.0, 0.0], s[2])
    };
    let bc = [
        [Boundary::Fixed(far(-1e3)), Boundary::Fixed(far(1e3))],
        [Boundary::Outflow; 2],
        [Boundary::Outflow; 2],
    ];
    let mut solver = FlowSolver::new(line(n, a, z), gas(g), bc).with_transport(visc(mu, 0.75));
    solver.initialize(|x| far(x[0].value));
    // Several residence times of the shock layer (thickness ≈ 0.03).
    solver.advance_to(Time::new::<second>(0.2)).unwrap();
    let h = (z - a) / n as f64;
    (0..n)
        .map(|i| {
            let x = solver.cell_center_si([i, 0, 0])[0];
            (solver.primitive_si([i, 0, 0])[1] - b.at(x)[1]).abs() * h
        })
        .sum()
}

#[test]
fn becker_shock_profile_is_reproduced_at_second_order() {
    // Becker's solution checks viscous stress, heat conduction and their
    // balance with the inviscid flux at once.
    let b = Becker::new(1.4, 1.0, 2.0, 1.0 / 1.4, 0.025);
    // Rankine–Hugoniot velocity ratio for M = 2: ((γ−1)M² + 2)/((γ+1)M²).
    assert!((b.u2 / b.u1 - 3.6 / 9.6).abs() < 1e-14);
    let ns = [128, 256, 512];
    let e: Vec<f64> = ns.iter().map(|&n| becker_error(n)).collect();
    let hs: Vec<f64> = ns.iter().map(|&n| 2.0 / n as f64).collect();
    let orders = observed_orders(&hs, &e);
    eprintln!("Becker shock: L1(u) {e:?}, orders {orders:?}");
    assert!(
        orders.iter().all(|p| (1.8..2.4).contains(p)),
        "{orders:?}, {e:?}"
    );
}

// ------------------------------------------------------------ Taylor–Green

#[test]
fn taylor_green_vortex_decays_at_the_viscous_rate() {
    // Ma = 0.3 keeps the explicit acoustic time step affordable; the
    // compressibility effect on the energy decay is far below the
    // tolerance (measured 0.4 % total error at 64², Ma = 0.3).
    // At lower Mach number the error at fixed resolution grows like 1/Ma
    // (measured at 64²: 0.38 % at Ma 0.3, 5.3 % at 0.1, 16 % at 0.03): the
    // upwind dissipation of HLLC scales with the sound speed (Guillard &
    // Viozat 1999). It still converges with refinement (at Ma 0.1: 38 %,
    // 5.3 %, 0.46 % on 32², 64², 128²). See the model card.
    let e32 = tgv_error(32, 0.3);
    let e64 = tgv_error(64, 0.3);
    eprintln!("Taylor–Green, Ma 0.3: worst relative KE error {e32:.3e} (32²), {e64:.3e} (64²)");
    assert!(e64 < 1e-2, "{e64}");
    assert!(e32 / e64 > 4.0, "{e32} -> {e64}");
}

fn tgv_error(n: usize, ma: f64) -> f64 {
    // Taylor & Green, Proc. R. Soc. Lond. A 158, 499–521 (1937),
    // doi:10.1098/rspa.1937.0036. In 2-D the field
    // u = U sin x cos y e^{−2νt}, v = −U cos x sin y e^{−2νt} is an exact
    // incompressible Navier–Stokes solution, so the kinetic energy decays as
    // e^{−4νt}. The compressible equations approach it as the Mach number
    // goes to zero, with O(Ma²) differences.
    let g = 1.4;
    let (rho0, u0) = (1.0, 1.0);
    let p0 = rho0 * u0 * u0 / (g * ma * ma);
    let re = 100.0;
    let mu = rho0 * u0 * 1.0 / re;
    let nu = mu / rho0;
    let len = 2.0 * PI;
    let mut solver = FlowSolver::new(
        square([n, n], [0.0, 0.0], [len, len]),
        gas(g),
        all(Boundary::Periodic),
    )
    .with_transport(visc(mu, 0.71));
    solver.initialize(|x| {
        let (x, y) = (x[0].value, x[1].value);
        let p = p0 + rho0 * u0 * u0 / 4.0 * ((2.0 * x).cos() + (2.0 * y).cos());
        // Isothermal start, ρ = p/(R T₀).
        Primitive::from_si(
            rho0 * p / p0,
            [u0 * x.sin() * y.cos(), -u0 * x.cos() * y.sin(), 0.0],
            p,
        )
    });
    let ke = |s: &FlowSolver<IdealGas>| {
        let mut k = 0.0;
        for j in 0..n {
            for i in 0..n {
                let w = s.primitive_si([i, j, 0]);
                k += 0.5 * w[0] * (w[1] * w[1] + w[2] * w[2]);
            }
        }
        k
    };
    let k0 = ke(&solver);
    let t_end = 0.2 / nu; // kinetic energy falls to e^{−0.8}
    let mut worst: f64 = 0.0;
    for step in 1..=8 {
        let t = t_end * step as f64 / 8.0;
        solver.advance_to(Time::new::<second>(t)).unwrap();
        let ratio = ke(&solver) / k0;
        let exact = (-4.0 * nu * t).exp();
        worst = worst.max((ratio - exact).abs() / exact);
    }
    worst
}

// ------------------------------------------------------------ cavity

/// Ghia, Ghia & Shin, "High-Re solutions for incompressible flow using the
/// Navier–Stokes equations and a multigrid method", J. Comput. Phys. 48,
/// 387–411 (1982), doi:10.1016/0021-9991(82)90058-4, Table I, Re = 100:
/// u/U along the vertical line through the cavity centre.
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
    let g = 1.4;
    let n = 48;
    let (rho0, lid, ma) = (1.0, 1.0, 0.1);
    let p0 = rho0 * lid * lid / (g * ma * ma);
    let mu = rho0 * lid * 1.0 / 100.0;
    let wall = Boundary::NoSlipWall {
        velocity: [Velocity::new::<meter_per_second>(0.0); 3],
    };
    let top = Boundary::NoSlipWall {
        velocity: [
            Velocity::new::<meter_per_second>(lid),
            Velocity::new::<meter_per_second>(0.0),
            Velocity::new::<meter_per_second>(0.0),
        ],
    };
    let bc = [[wall, wall], [wall, top], [Boundary::Outflow; 2]];
    let mut solver = FlowSolver::new(square([n, n], [0.0, 0.0], [1.0, 1.0]), gas(g), bc)
        .with_transport(visc(mu, 0.71));
    solver.initialize(|_| Primitive::from_si(rho0, [0.0; 3], p0));
    let profile = |s: &FlowSolver<IdealGas>| -> Vec<f64> {
        // Centre line x = 0.5 lies on a face for even n: average the two
        // adjacent columns.
        (0..n)
            .map(|j| {
                0.5 * (s.primitive_si([n / 2 - 1, j, 0])[1] + s.primitive_si([n / 2, j, 0])[1])
            })
            .collect()
    };
    let mut last = profile(&solver);
    let mut t = 0.0;
    loop {
        t += 1.0;
        solver.advance_to(Time::new::<second>(t)).unwrap();
        let now = profile(&solver);
        let change = now
            .iter()
            .zip(&last)
            .map(|(a, b)| (a - b).abs())
            .fold(0.0, f64::max);
        last = now;
        if change < 1e-4 || t >= 60.0 {
            eprintln!("cavity: steady to {change:.1e} per unit time at t = {t}");
            break;
        }
    }
    let h = 1.0 / n as f64;
    let mut worst: f64 = 0.0;
    for (y, u_ref) in GHIA_RE100_U {
        // Linear interpolation of the cell-centre profile, with the wall
        // values at y = 0 and y = 1.
        let mut ys = vec![0.0];
        let mut us = vec![0.0];
        for j in 0..n {
            ys.push((j as f64 + 0.5) * h);
            us.push(last[j]);
        }
        ys.push(1.0);
        us.push(lid);
        let k = ys.iter().position(|&v| v >= y).unwrap().max(1);
        let w = (y - ys[k - 1]) / (ys[k] - ys[k - 1]);
        let u = us[k - 1] + w * (us[k] - us[k - 1]);
        worst = worst.max((u - u_ref).abs());
    }
    eprintln!("cavity: max |u − u_Ghia| = {worst:.4}");
    // Ghia et al. used a 129² grid; at 48² second-order discretisation
    // error and the O(Ma²) compressibility effect remain (measured 0.0146
    // at 32², 0.0037 at 48²).
    assert!(worst < 0.01, "{worst}");
}
