//! Verification of the inviscid solver and of the exact Riemann solver.
//! Each test states its reference.

mod common;
use common::*;
use worldsim_fluids::*;
use worldsim_units::prelude::*;
use worldsim_units::si::{acceleration::meter_per_second_squared, time::second};
use worldsim_verify::observed_orders;

fn s(rho: f64, u: f64, p: f64) -> Side {
    Side { rho, u, p }
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

// ---------------------------------------------------------------- exact solver

#[test]
fn exact_riemann_matches_published_star_states() {
    // Sod (1978) problem: Toro (2009), Table 4.3, test 1 (γ = 1.4).
    let r = ExactRiemann::solve(1.4, s(1.0, 0.0, 1.0), s(0.125, 0.0, 0.1)).unwrap();
    assert!(rel(r.p_star, 0.30313) < 2e-5, "{}", r.p_star);
    assert!(rel(r.u_star, 0.92745) < 2e-5, "{}", r.u_star);
    // Toro's strong left blast wave (1, 0, 1000 | 1, 0, 0.01): its star state
    // is the left initial state of Toro's shock-collision test,
    // (ρ, u, p) = (5.99924, 19.5975, 460.894), as quoted by Klingenberg,
    // Schmidt & Waagan, arXiv:0711.4141, eq. 2.4.
    let r = ExactRiemann::solve(1.4, s(1.0, 0.0, 1000.0), s(1.0, 0.0, 0.01)).unwrap();
    assert!(rel(r.p_star, 460.894) < 2e-6, "{}", r.p_star);
    assert!(rel(r.u_star, 19.5975) < 3e-6, "{}", r.u_star);
    assert!(
        rel(r.rho_star_right, 5.99924) < 2e-6,
        "{}",
        r.rho_star_right
    );
    // Mirror problem (1, 0, 0.01 | 1, 0, 100): right state of the same test,
    // (5.99242, −6.19633, 46.0950).
    let r = ExactRiemann::solve(1.4, s(1.0, 0.0, 0.01), s(1.0, 0.0, 100.0)).unwrap();
    assert!(rel(r.p_star, 46.0950) < 2e-6, "{}", r.p_star);
    assert!(rel(r.u_star, -6.19633) < 2e-6, "{}", r.u_star);
    assert!(rel(r.rho_star_left, 5.99242) < 2e-6, "{}", r.rho_star_left);
}

#[test]
fn exact_riemann_satisfies_jump_conditions() {
    // Across a shock of speed S the Rankine–Hugoniot conditions
    // [ρ(u − S)] = 0, [ρu(u − S) + p] = 0, [(E + p)u − SE] = 0 must hold
    // (Toro 2009, §3.1.3); across a rarefaction the entropy p/ρ^γ and the
    // Riemann invariant u ± 2c/(γ−1) are constant (Toro §4.4).
    let g = 1.4;
    let r = ExactRiemann::solve(g, s(1.0, 0.0, 1.0), s(0.125, 0.0, 0.1)).unwrap();
    let sh = r.right_shock_speed().unwrap();
    let (a, b) = (s(0.125, 0.0, 0.1), s(r.rho_star_right, r.u_star, r.p_star));
    let energy = |x: &Side| x.p / (g - 1.0) + 0.5 * x.rho * x.u * x.u;
    let mass = |x: &Side| x.rho * (x.u - sh);
    let mom = |x: &Side| x.rho * x.u * (x.u - sh) + x.p;
    let en = |x: &Side| (energy(x) + x.p) * x.u - sh * energy(x);
    assert!((mass(&a) - mass(&b)).abs() < 1e-12);
    assert!((mom(&a) - mom(&b)).abs() < 1e-12);
    assert!((en(&a) - en(&b)).abs() < 1e-12);
    // Left rarefaction: isentropic and J⁺ = u + 2c/(γ−1) constant.
    let c = |x: &Side| (g * x.p / x.rho).sqrt();
    let starl = s(r.rho_star_left, r.u_star, r.p_star);
    let left = s(1.0, 0.0, 1.0);
    assert!(rel(starl.p / starl.rho.powf(g), left.p / left.rho.powf(g)) < 1e-12);
    let jp = |x: &Side| x.u + 2.0 * c(x) / (g - 1.0);
    assert!((jp(&starl) - jp(&left)).abs() < 1e-12);
    // Inside the fan the same invariants hold point by point.
    for xi in [-1.1, -0.8, -0.5, -0.2] {
        let w = r.sample(xi);
        assert!(rel(w.p / w.rho.powf(g), 1.0) < 1e-12);
        assert!((jp(&w) - jp(&left)).abs() < 1e-12);
    }
    // Symmetric double rarefaction (Einfeldt et al. 1991 "123" problem):
    // u* = 0 by symmetry and p* equals the two-rarefaction formula exactly.
    let r = ExactRiemann::solve(g, s(1.0, -2.0, 0.4), s(1.0, 2.0, 0.4)).unwrap();
    assert!(r.u_star.abs() < 1e-14);
    let c0 = (g * 0.4f64).sqrt();
    let p_tr = 0.4 * ((c0 - 0.5 * (g - 1.0) * 2.0) / c0).powf(2.0 * g / (g - 1.0));
    assert!(rel(r.p_star, p_tr) < 1e-12);
    // Vacuum is reported, not silently mis-solved.
    assert!(ExactRiemann::solve(g, s(1.0, -10.0, 0.4), s(1.0, 10.0, 0.4)).is_err());
}

// ---------------------------------------------------------------- shock tubes

/// Runs a 1-D Riemann problem on [0, 1] and returns the L1 errors of
/// (ρ, u, p) against the exact solution at time `t`.
fn shock_tube(n: usize, left: Side, right: Side, x0: f64, t: f64, lim: Limiter) -> [f64; 3] {
    let g = 1.4;
    let mut solver = FlowSolver::new(line(n, 0.0, 1.0), gas(g), all(Boundary::Outflow))
        .with_limiter(lim)
        .with_cfl(0.5);
    solver.initialize(|x| {
        let w = if x[0].value < x0 { left } else { right };
        Primitive::from_si(w.rho, [w.u, 0.0, 0.0], w.p)
    });
    solver
        .advance_to(Time::new::<second>(t))
        .expect("solver left the physical state space");
    let exact = ExactRiemann::solve(g, left, right).unwrap();
    let h = 1.0 / n as f64;
    let mut err = [0.0; 3];
    for i in 0..n {
        let x = solver.cell_center_si([i, 0, 0])[0];
        let w = solver.primitive_si([i, 0, 0]);
        // Cell average of the exact solution by 16-point midpoint quadrature,
        // so that the comparison is between like quantities.
        let mut avg = [0.0; 3];
        for q in 0..16 {
            let xq = x - 0.5 * h + (q as f64 + 0.5) * h / 16.0;
            let e = exact.sample((xq - x0) / t);
            avg[0] += e.rho / 16.0;
            avg[1] += e.u / 16.0;
            avg[2] += e.p / 16.0;
        }
        err[0] += (w[0] - avg[0]).abs() * h;
        err[1] += (w[1] - avg[1]).abs() * h;
        err[2] += (w[4] - avg[2]).abs() * h;
    }
    err
}

#[test]
fn sod_shock_tube_converges_to_exact_solution() {
    // Sod, J. Comput. Phys. 27, 1–31 (1978), doi:10.1016/0021-9991(78)90023-2.
    // With discontinuities a consistent conservative scheme converges in L1
    // at order ≤ 1; for second-order TVD schemes the contact limits the
    // density rate to about 2/3 to 1 (LeVeque, *Finite Volume Methods for
    // Hyperbolic Problems*, CUP 2002, §8.7).
    let ns = [100, 200, 400, 800];
    let errs: Vec<[f64; 3]> = ns
        .iter()
        .map(|&n| {
            shock_tube(
                n,
                s(1.0, 0.0, 1.0),
                s(0.125, 0.0, 0.1),
                0.5,
                0.2,
                Limiter::MonotonizedCentral,
            )
        })
        .collect();
    let hs: Vec<f64> = ns.iter().map(|&n| 1.0 / n as f64).collect();
    for q in 0..3 {
        let e: Vec<f64> = errs.iter().map(|e| e[q]).collect();
        let orders = observed_orders(&hs, &e);
        eprintln!("Sod variable {q}: L1 {e:?}, orders {orders:?}");
        for p in &orders {
            assert!(
                *p > 0.6 && *p < 1.3,
                "variable {q}: orders {orders:?}, errors {e:?}"
            );
        }
    }
    // Absolute accuracy at 400 cells.
    assert!(errs[2][0] < 3e-3, "density L1 {:?}", errs[2]);
    // First order Godunov must be clearly worse than MUSCL at equal cost.
    let first = shock_tube(
        400,
        s(1.0, 0.0, 1.0),
        s(0.125, 0.0, 0.1),
        0.5,
        0.2,
        Limiter::FirstOrder,
    );
    assert!(first[0] > 1.5 * errs[2][0], "{first:?} vs {:?}", errs[2]);
}

#[test]
fn toro_riemann_problems_are_robust_and_accurate() {
    // Toro (2009) §6.4 tests 2–5, initial data as in Klingenberg, Schmidt &
    // Waagan, arXiv:0711.4141, eqs. 2.2–2.5. These include near-vacuum and
    // 10⁵ pressure ratios. Each must run without leaving the physical state
    // space and converge in L1 under refinement.
    let cases = [
        (s(1.0, -2.0, 0.4), s(1.0, 2.0, 0.4), 0.5, 0.15),
        (s(1.0, 0.0, 1000.0), s(1.0, 0.0, 0.01), 0.5, 0.012),
        (
            s(5.99924, 19.5975, 460.894),
            s(5.99242, -6.19633, 46.0950),
            0.4,
            0.035,
        ),
        (
            s(1.0, -19.59745, 1000.0),
            s(1.0, -19.59745, 0.01),
            0.8,
            0.012,
        ),
    ];
    for (i, (l, r, x0, t)) in cases.into_iter().enumerate() {
        let coarse = shock_tube(200, l, r, x0, t, Limiter::MonotonizedCentral);
        let fine = shock_tube(800, l, r, x0, t, Limiter::MonotonizedCentral);
        for q in 0..3 {
            let order = (coarse[q] / fine[q]).log2() / 2.0;
            // In the "123" problem (test 2) the velocity error concentrates
            // in the near-vacuum region around the trivial contact, where
            // Godunov-type schemes are known to produce a spurious
            // internal-energy and velocity spike that shrinks only slowly
            // with refinement (Toro 2009, §6.4, discussion of Fig. 6.10;
            // Einfeldt, Munz, Roe & Sjögreen, J. Comput. Phys. 92, 273–295
            // (1991)). There the L1 rate of u is only required to be positive.
            let min = if i == 0 && q == 1 { 0.2 } else { 0.45 };
            assert!(
                order > min,
                "test {}: variable {q}, {coarse:?} -> {fine:?}",
                i + 2
            );
        }
    }
}

#[test]
fn shock_tube_is_independent_of_direction() {
    // The same 1-D problem posed along x, y or z gives identical results.
    let run = |d: usize| {
        let mut n = [1; 3];
        n[d] = 128;
        let mut upper = [m(0.01); 3];
        upper[d] = m(1.0);
        let grid = Grid::new(n, [m(0.0); 3], upper);
        let mut solver = FlowSolver::new(grid, gas(1.4), all(Boundary::Outflow));
        solver.initialize(|x| {
            let mut u = [0.0; 3];
            u[d] = 0.3;
            if x[d].value < 0.5 {
                Primitive::from_si(1.0, u, 1.0)
            } else {
                Primitive::from_si(0.125, u, 0.1)
            }
        });
        solver.advance_to(Time::new::<second>(0.15)).unwrap();
        (0..128)
            .map(|i| {
                let mut ijk = [0; 3];
                ijk[d] = i;
                let w = solver.primitive_si(ijk);
                [w[0], w[1 + d], w[4]]
            })
            .collect::<Vec<_>>()
    };
    let (x, y, z) = (run(0), run(1), run(2));
    assert_eq!(x, y);
    assert_eq!(x, z);
}

// ---------------------------------------------------------------- smooth flow

/// Isentropic vortex advected by a uniform stream (Shu, "Essentially
/// non-oscillatory and weighted essentially non-oscillatory schemes", in
/// LNM 1697, Springer 1998, §5.3; Yee, Sandham & Djomehri, J. Comput. Phys.
/// 150, 199–238 (1999)). It is an exact steady solution of the Euler
/// equations in the frame of the stream, so after time t it is the initial
/// field translated by t·(u∞, v∞).
fn vortex(x: f64, y: f64, g: f64) -> [f64; 4] {
    let beta = 5.0;
    let (xc, yc) = (5.0, 5.0);
    let (dx, dy) = (x - xc, y - yc);
    let r2 = dx * dx + dy * dy;
    let f = (0.5 * (1.0 - r2)).exp();
    let du = -beta / (2.0 * std::f64::consts::PI) * f * dy;
    let dv = beta / (2.0 * std::f64::consts::PI) * f * dx;
    let temp = 1.0 - (g - 1.0) * beta * beta / (8.0 * g * std::f64::consts::PI.powi(2)) * f * f;
    let rho = temp.powf(1.0 / (g - 1.0));
    [rho, 1.0 + du, 1.0 + dv, rho * temp]
}

fn vortex_error(n: usize, t: f64, lim: Limiter) -> f64 {
    let g = 1.4;
    let len = 10.0;
    let mut solver = FlowSolver::new(
        square([n, n], [0.0, 0.0], [len, len]),
        gas(g),
        all(Boundary::Periodic),
    )
    .with_limiter(lim)
    .with_cfl(0.4);
    // Exact cell averages by 4×4 Gauss–Legendre quadrature (4th order),
    // so the initial-data error is below the scheme's.
    let h = len / n as f64;
    let gl = [
        (-0.861_136_311_594_052_6, 0.347_854_845_137_453_9),
        (-0.339_981_043_584_856_3, 0.652_145_154_862_546_1),
        (0.339_981_043_584_856_3, 0.652_145_154_862_546_1),
        (0.861_136_311_594_052_6, 0.347_854_845_137_453_9),
    ];
    let avg = |i: usize, j: usize, shift: f64| -> [f64; 5] {
        let mut u = [0.0; 5];
        for (a, wa) in gl {
            for (b, wb) in gl {
                let x = (i as f64 + 0.5 + 0.5 * a) * h - shift;
                let y = (j as f64 + 0.5 + 0.5 * b) * h - shift;
                let x = x.rem_euclid(len);
                let y = y.rem_euclid(len);
                let [rho, uu, vv, p] = vortex(x, y, g);
                let e = p / (g - 1.0) + 0.5 * rho * (uu * uu + vv * vv);
                let wq = 0.25 * wa * wb;
                for (q, v) in [rho, rho * uu, rho * vv, 0.0, e].into_iter().enumerate() {
                    u[q] += wq * v;
                }
            }
        }
        u
    };
    solver.initialize_conserved(|ijk| avg(ijk[0], ijk[1], 0.0));
    solver.advance_to(Time::new::<second>(t)).unwrap();
    let mut err = 0.0;
    for j in 0..n {
        for i in 0..n {
            let exact = avg(i, j, t);
            err += (solver.conserved_si([i, j, 0])[0] - exact[0]).abs() * h * h;
        }
    }
    err / (len * len)
}

#[test]
fn isentropic_vortex_converges_at_second_order() {
    // Smooth solution: the MUSCL–HLLC–SSP-RK3 scheme is formally second
    // order. Limiters clip the vortex's density minimum, which costs a
    // little at coarse resolution (Sweby 1984), so the observed L1 order
    // must be close to 2. (Values slightly above 2 are pre-asymptotic.)
    let ns = [32, 64, 128];
    let hs: Vec<f64> = ns.iter().map(|&n| 10.0 / n as f64).collect();
    for lim in [Limiter::MonotonizedCentral, Limiter::VanLeer] {
        let e: Vec<f64> = ns.iter().map(|&n| vortex_error(n, 2.0, lim)).collect();
        let orders = observed_orders(&hs, &e);
        eprintln!("vortex {lim:?}: L1 {e:?}, orders {orders:?}");
        assert!(
            orders.iter().all(|p| (1.8..2.5).contains(p)),
            "{lim:?}: orders {orders:?}, errors {e:?}"
        );
    }
    // First-order Godunov is first order.
    let e: Vec<f64> = [128, 256]
        .iter()
        .map(|&n| vortex_error(n, 1.0, Limiter::FirstOrder))
        .collect();
    let p = observed_orders(&[10.0 / 128.0, 10.0 / 256.0], &e)[0];
    eprintln!("vortex first order: L1 {e:?}, order {p}");
    assert!((p - 1.0).abs() < 0.25, "first order: {p}, {e:?}");
}

// ---------------------------------------------------------------- conservation

fn noisy_box(bc: Boundary) -> FlowSolver<IdealGas> {
    let mut solver = FlowSolver::new(square([48, 40], [0.0, 0.0], [1.2, 1.0]), gas(1.4), all(bc));
    // Discontinuous, non-symmetric data (a 2-D Riemann problem with shear)
    // to stress every wave family.
    solver.initialize(|x| {
        let (x, y) = (x[0].value, x[1].value);
        if x < 0.5 && y < 0.6 {
            Primitive::from_si(1.0, [0.3, -0.2, 0.0], 1.0)
        } else if x < 0.5 {
            Primitive::from_si(0.5, [-0.4, 0.1, 0.0], 0.4)
        } else if y < 0.3 {
            Primitive::from_si(0.2, [0.0, 0.7, 0.0], 0.1)
        } else {
            Primitive::from_si(2.0, [0.1, 0.0, 0.0], 2.5)
        }
    });
    solver
}

fn totals_vec(t: &Totals) -> [f64; 5] {
    [
        t.mass.value,
        t.momentum[0].value,
        t.momentum[1].value,
        t.momentum[2].value,
        t.energy.value,
    ]
}

#[test]
fn periodic_box_conserves_mass_momentum_and_energy() {
    // A conservative scheme on a periodic domain changes the totals only by
    // rounding: every face flux is added to one cell and subtracted from
    // its neighbour.
    let mut solver = noisy_box(Boundary::Periodic);
    let t0 = totals_vec(&solver.totals());
    let scale = [t0[0], t0[4], t0[4], t0[4], t0[4]].map(f64::abs);
    let mut worst = [0.0f64; 5];
    for _ in 0..400 {
        let dt = solver.stable_time_step();
        solver.step(dt).unwrap();
        let t = totals_vec(&solver.totals());
        for q in 0..5 {
            worst[q] = worst[q].max((t[q] - t0[q]).abs() / scale[q]);
        }
    }
    for q in 0..5 {
        assert!(worst[q] < 1e-13, "component {q}: {worst:?}");
    }
}

#[test]
fn closed_box_with_walls_conserves_mass_and_energy() {
    // Slip walls are impermeable and adiabatic, so mass and energy are
    // conserved; momentum is not (walls exert pressure forces).
    let mut solver = noisy_box(Boundary::SlipWall);
    let t0 = totals_vec(&solver.totals());
    let mut worst = [0.0f64; 2];
    for _ in 0..400 {
        let dt = solver.stable_time_step();
        solver.step(dt).unwrap();
        let t = totals_vec(&solver.totals());
        worst[0] = worst[0].max((t[0] - t0[0]).abs() / t0[0]);
        worst[1] = worst[1].max((t[4] - t0[4]).abs() / t0[4]);
    }
    assert!(worst[0] < 1e-13 && worst[1] < 1e-13, "{worst:?}");
}

#[test]
fn uniform_gravity_source_accelerates_the_fluid() {
    // A uniform fluid in a periodic box in uniform gravity falls freely:
    // P(t) = P₀ + M g t and E(t) = E₀ + ½ M g² t² (all energy gained is
    // kinetic, the internal energy is unchanged). Exact for SSP-RK3, which
    // integrates polynomials of degree ≤ 3 in t exactly.
    let mut solver = FlowSolver::new(
        square([8, 8], [0.0, 0.0], [1.0, 1.0]),
        gas(1.4),
        all(Boundary::Periodic),
    );
    let g0 = worldsim_constants::typed::standard_gravity();
    let gy = -g0.value;
    let zero = Acceleration::new::<meter_per_second_squared>(0.0);
    solver.add_source(UniformGravity::new([zero, -g0, zero]));
    solver.initialize(|_| Primitive::from_si(1.2, [0.0; 3], 1.0e5));
    let t0 = solver.totals();
    solver.advance_to(Time::new::<second>(0.01)).unwrap();
    let t = solver.time().value;
    let tt = solver.totals();
    let mass = t0.mass.value;
    assert!(rel(tt.momentum[1].value, mass * gy * t) < 1e-12);
    // The energy gain is 10⁻⁸ of the total, so compare it with a tolerance
    // that allows for the cancellation in E(t) − E₀.
    let gain = tt.energy.value - t0.energy.value;
    let tol = 1e-14 * t0.energy.value;
    assert!((gain - 0.5 * mass * gy * gy * t * t).abs() < tol, "{gain}");
}
