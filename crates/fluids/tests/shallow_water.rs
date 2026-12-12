//! Verification of the planar shallow-water solver against the analytic
//! benchmarks of SWASHES (Delestre et al. 2013, arXiv:1110.0288v5). The
//! tolerances are those pre-registered in
//! `docs/models/shallow-water-planar.md`.

use std::f64::consts::PI;
use worldsim_fluids::shallow_water::exact::{self, ThackerPlanar, ThackerRadial};
use worldsim_fluids::shallow_water::{Boundary, ShallowWater, Side, WaterField};
use worldsim_fluids::Limiter;
use worldsim_units::prelude::*;
use worldsim_units::si::{
    acceleration::meter_per_second_squared, length::meter, time::second, volume::cubic_meter,
    volume_rate::cubic_meter_per_second,
};
use worldsim_verify::observed_orders;

/// SWASHES uses g = 9.81 m s⁻² (§2).
const G: f64 = 9.81;

fn m(v: f64) -> Length {
    Length::new::<meter>(v)
}

fn s(v: f64) -> Time {
    Time::new::<second>(v)
}

fn gravity() -> Acceleration {
    Acceleration::new::<meter_per_second_squared>(G)
}

/// A 1-D flume of `n` cells over [0, L] × [0, 1 m] (walls on the long sides).
fn flume(n: usize, l: f64) -> ShallowWater {
    ShallowWater::new([n, 1], [m(0.0), m(0.0)], [m(l), m(1.0)], gravity())
}

/// Same flume laid along y.
fn flume_y(n: usize, l: f64) -> ShallowWater {
    ShallowWater::new([1, n], [m(0.0), m(0.0)], [m(1.0), m(l)], gravity())
}

fn centres(f: &WaterField) -> Vec<(usize, f64, f64)> {
    let mut out = Vec::new();
    for j in 0..f.ny {
        for i in 0..f.nx {
            out.push((
                f.index(i, j),
                f.x0 + i as f64 * f.dx,
                f.y0 + j as f64 * f.dy,
            ));
        }
    }
    out
}

/// Relative L1 error Σ|h − h_ex| / Σ h_ex.
fn rel_l1(f: &WaterField, exact: impl Fn(f64, f64) -> f64) -> f64 {
    let (mut num, mut den) = (0.0, 0.0);
    for (k, x, y) in centres(f) {
        let e = exact(x, y);
        num += (f.depth[k] - e).abs();
        den += e;
    }
    num / den
}

fn min_depth(f: &WaterField) -> f64 {
    f.depth.iter().cloned().fold(f64::INFINITY, f64::min)
}

// --------------------------------------------------------------------------
// Lake at rest (well-balanced property)
// --------------------------------------------------------------------------

fn assert_at_rest(f: &WaterField, level: impl Fn(f64, f64) -> f64, tol: f64) {
    let mut worst_eta: f64 = 0.0;
    let mut worst_u: f64 = 0.0;
    for (k, x, y) in centres(f) {
        if f.is_wet(k) {
            worst_eta = worst_eta.max((f.surface(k) - level(x, y)).abs());
        } else {
            assert!(f.depth[k] <= f.dry_depth);
        }
        worst_u = worst_u.max(f.u[k].abs()).max(f.v[k].abs());
    }
    println!("lake at rest: max |Δη| = {worst_eta:.2e} m, max |u| = {worst_u:.2e} m/s");
    assert!(worst_eta <= tol && worst_u <= tol);
}

#[test]
fn lake_at_rest_over_immersed_and_emerged_bump() {
    for limiter in [
        Limiter::Minmod,
        Limiter::FirstOrder,
        Limiter::MonotonizedCentral,
    ] {
        // SWASHES 3.1.1: h + z = 0.5 m. 3.1.2: h + z = max(0.1, z).
        for level in [0.5, 0.1] {
            let mut sw = flume(200, 25.0)
                .with_limiter(limiter)
                .with_boundary(Side::West, Boundary::Stage(m(level)))
                .with_boundary(Side::East, Boundary::Stage(m(level)));
            sw.set_bed(|x, _| exact::bump_bed(x));
            sw.set_water_level(m(level));
            for _ in 0..2000 {
                sw.step(s(0.01)).unwrap();
            }
            assert_at_rest(&sw.snapshot(), |_, _| level, 1e-12);
        }
    }
}

/// Deterministic pseudo-random numbers in [−1, 1) (64-bit LCG, Knuth).
fn lcg(state: &mut u64) -> f64 {
    *state = state
        .wrapping_mul(6_364_136_223_846_793_005)
        .wrapping_add(1_442_695_040_888_963_407);
    (*state >> 11) as f64 / (1u64 << 52) as f64 - 1.0
}

#[test]
fn lake_at_rest_over_random_bed_with_islands() {
    let n = 64;
    let mut sw = ShallowWater::new([n, n], [m(0.0), m(0.0)], [m(100.0), m(100.0)], gravity());
    let mut seed = 7_u64;
    // A rough bed: random Fourier modes plus cell noise, with islands
    // rising above the water.
    let modes: Vec<[f64; 4]> = (0..12)
        .map(|_| {
            [
                lcg(&mut seed),
                lcg(&mut seed),
                lcg(&mut seed),
                lcg(&mut seed),
            ]
        })
        .collect();
    let mut noise: Vec<f64> = (0..n * n).map(|_| 0.2 * lcg(&mut seed)).collect();
    noise.reverse();
    let bed = move |x: f64, y: f64| {
        let mut z = -2.0;
        for (k, md) in modes.iter().enumerate() {
            let kk = (k + 1) as f64 * 2.0 * PI / 100.0;
            z += 0.6 * md[0] * (kk * (md[1] * x + md[2] * y) + 3.0 * md[3]).cos();
        }
        z
    };
    let mut cells = noise.into_iter();
    let mut zs = vec![0.0; n * n];
    for j in 0..n {
        for i in 0..n {
            let (x, y) = (
                (i as f64 + 0.5) * 100.0 / n as f64,
                (j as f64 + 0.5) * 100.0 / n as f64,
            );
            zs[j * n + i] = bed(x, y) + cells.next().unwrap();
        }
    }
    sw.set_bed(|x, y| {
        let i = (x / (100.0 / n as f64)) as usize;
        let j = (y / (100.0 / n as f64)) as usize;
        zs[j * n + i]
    });
    sw.set_water_level(m(-1.5));
    let f0 = sw.snapshot();
    let dry = (0..n * n).filter(|&k| !f0.is_wet(k)).count();
    println!("random bed: {dry} of {} cells dry (islands)", n * n);
    assert!(dry > 100 && dry < n * n - 100);
    for _ in 0..2000 {
        sw.step(s(0.05)).unwrap();
    }
    assert_at_rest(&sw.snapshot(), |_, _| -1.5, 1e-12);
}

// --------------------------------------------------------------------------
// Exact solutions satisfy the PDE (guards against transcription errors)
// --------------------------------------------------------------------------

fn pde_residual(
    state: impl Fn(f64, f64, f64) -> (f64, f64, f64),
    bed: impl Fn(f64, f64) -> f64,
    x: f64,
    y: f64,
    t: f64,
) -> [f64; 2] {
    let d = 1e-5;
    let q = |x: f64, y: f64, t: f64| {
        let (h, u, v) = state(x, y, t);
        [
            h,
            h * u,
            h * v,
            h * u * u + 0.5 * G * h * h,
            h * u * v,
            h * v * v + 0.5 * G * h * h,
        ]
    };
    let ddt = |k: usize| (q(x, y, t + d)[k] - q(x, y, t - d)[k]) / (2.0 * d);
    let ddx = |k: usize| (q(x + d, y, t)[k] - q(x - d, y, t)[k]) / (2.0 * d);
    let ddy = |k: usize| (q(x, y + d, t)[k] - q(x, y - d, t)[k]) / (2.0 * d);
    let (h, _, _) = state(x, y, t);
    let zx = (bed(x + d, y) - bed(x - d, y)) / (2.0 * d);
    let mass = ddt(0) + ddx(1) + ddy(2);
    let momx = ddt(1) + ddx(3) + ddy(4) + G * h * zx;
    let scale = ddx(3).abs() + (G * h * zx).abs() + ddt(1).abs() + 1e-3;
    [
        mass.abs() / (ddt(0).abs() + ddx(1).abs() + 1e-3),
        momx.abs() / scale,
    ]
}

#[test]
fn thacker_exact_solutions_satisfy_the_equations() {
    let planar = ThackerPlanar {
        g: G,
        a: 1.0,
        h0: 0.1,
        eta: 0.5,
        l: 4.0,
    };
    let radial = ThackerRadial {
        g: G,
        a: 1.0,
        r0: 0.8,
        h0: 0.1,
        l: 4.0,
    };
    let mut worst: f64 = 0.0;
    for &(x, y) in &[(2.1, 1.9), (1.7, 2.2), (2.3, 2.4), (1.9, 1.6)] {
        for &t in &[0.3, 1.1, 2.0] {
            for r in [
                pde_residual(
                    |x, y, t| planar.state(x, y, t),
                    |x, y| planar.bed(x, y),
                    x,
                    y,
                    t,
                ),
                pde_residual(
                    |x, y, t| radial.state(x, y, t),
                    |x, y| radial.bed(x, y),
                    x,
                    y,
                    t,
                ),
            ] {
                worst = worst.max(r[0]).max(r[1]);
            }
        }
    }
    println!("Thacker PDE residual (relative): {worst:.1e}");
    assert!(worst < 1e-6);
}

// --------------------------------------------------------------------------
// Dam breaks
// --------------------------------------------------------------------------

fn dam_break(n: usize, h_r: f64) -> WaterField {
    let mut sw = flume(n, 10.0);
    sw.set_state(|x, _, _| (if x <= 5.0 { 0.005 } else { h_r }, 0.0, 0.0));
    let mut lowest = f64::INFINITY;
    while sw.time().value < 6.0 {
        sw.advance_to(s((sw.time().value + 0.5).min(6.0))).unwrap();
        lowest = lowest.min(min_depth(&sw.snapshot()));
    }
    assert!(lowest >= 0.0);
    sw.snapshot()
}

#[test]
fn ritter_dry_dam_break() {
    let ns = [200, 400, 800];
    let errs: Vec<f64> = ns
        .iter()
        .map(|&n| {
            rel_l1(&dam_break(n, 0.0), |x, _| {
                exact::ritter(G, 0.005, 5.0, x, 6.0).0
            })
        })
        .collect();
    let orders = observed_orders(&[1.0, 0.5, 0.25], &errs);
    println!("Ritter L1 = {errs:?}, orders {orders:.2?}");
    assert!(errs[2] <= 0.02);
    let overall = (errs[0] / errs[2]).log2() / 2.0;
    assert!(overall >= 0.6, "order {overall}");
}

#[test]
fn stoker_wet_dam_break() {
    let ns = [200, 400, 800];
    let fields: Vec<WaterField> = ns.iter().map(|&n| dam_break(n, 0.001)).collect();
    let errs: Vec<f64> = fields
        .iter()
        .map(|f| rel_l1(f, |x, _| exact::stoker(G, 0.005, 0.001, 5.0, x, 6.0).0))
        .collect();
    let overall = (errs[0] / errs[2]).log2() / 2.0;
    println!("Stoker L1 = {errs:?}, order {overall:.2}");
    assert!(errs[2] <= 0.01);
    assert!(overall >= 0.7);
    // Bore position: where h crosses the mean of h_m and h_r.
    let f = &fields[2];
    let hm = exact::stoker_middle_celerity(G, 0.005, 0.001).powi(2) / G;
    let mid = 0.5 * (hm + 0.001);
    let k = (0..f.nx - 1)
        .rev()
        .find(|&i| f.depth[i] > mid && f.depth[i + 1] <= mid)
        .unwrap();
    let xs = f.x0 + (k as f64 + 0.5) * f.dx;
    let xe = exact::stoker_shock_position(G, 0.005, 0.001, 5.0, 6.0);
    println!(
        "bore at {xs:.4} m, exact {xe:.4} m ({:.2} cells)",
        (xs - xe).abs() / f.dx
    );
    assert!((xs - xe).abs() <= 2.0 * f.dx);
}

// --------------------------------------------------------------------------
// Steady flows over a bump (Goutal & Maurel 1997; SWASHES 3.1.3–3.1.5)
// --------------------------------------------------------------------------

/// Steady flow over the bump after 1500 s. `max_drift` bounds the L1
/// change of h over the last 100 s: a hydraulic jump keeps flickering by a
/// fraction of a cell, so it gets a looser bound than smooth flows.
fn bump(n: usize, q: f64, h_out: f64, along_y: bool, max_drift: f64) -> ShallowWater {
    let inflow = Boundary::Discharge(VolumeRate::new::<cubic_meter_per_second>(q * 1.0));
    let mut sw = if along_y {
        flume_y(n, 25.0)
            .with_boundary(Side::South, inflow)
            .with_boundary(Side::North, Boundary::Stage(m(h_out)))
    } else {
        flume(n, 25.0)
            .with_boundary(Side::West, inflow)
            .with_boundary(Side::East, Boundary::Stage(m(h_out)))
    };
    if along_y {
        sw.set_bed(|_, y| exact::bump_bed(y));
    } else {
        sw.set_bed(|x, _| exact::bump_bed(x));
    }
    sw.set_water_level(m(h_out));
    // TVD limiters switch at extrema and shocks, so the residual stalls at a
    // small limit cycle instead of reaching machine zero (Venkatakrishnan,
    // AIAA J. 33, 2333, 1995). Run well past the transient (the slowest case
    // settles by ~600 s) and check that the state no longer drifts.
    sw.advance_to(s(1400.0)).unwrap();
    let a = sw.snapshot();
    sw.advance_to(s(1500.0)).unwrap();
    let b = sw.snapshot();
    let drift: f64 =
        (0..n).map(|k| (a.depth[k] - b.depth[k]).abs()).sum::<f64>() / b.depth.iter().sum::<f64>();
    println!(
        "bump q = {q}, n = {n}: residual {:.1e}, drift over 100 s {drift:.1e}",
        sw.steady_residual()
    );
    assert!(drift <= max_drift);
    sw
}

/// Relative L1 error of the cell discharge h u against q.
fn discharge_error(f: &WaterField, q: f64) -> f64 {
    (0..f.nx * f.ny)
        .map(|k| (f.depth[k] * f.u[k] - q).abs())
        .sum::<f64>()
        / (q * (f.nx * f.ny) as f64)
}

#[test]
fn subcritical_flow_over_a_bump() {
    let (q, h_out) = (4.42, 2.0);
    let ns = [100, 200, 400];
    let mut errs = Vec::new();
    let mut qerrs = Vec::new();
    for &n in &ns {
        let f = bump(n, q, h_out, false, 1e-5).snapshot();
        errs.push(rel_l1(&f, |x, _| {
            exact::subcritical_depth(G, q, h_out, 0.0, exact::bump_bed(x))
        }));
        qerrs.push(discharge_error(&f, q));
    }
    println!("cell discharge L1 = {qerrs:?}");
    assert!(qerrs[2] <= 1e-3 && qerrs[2] < qerrs[1] && qerrs[1] < qerrs[0]);
    let orders = observed_orders(&[4.0, 2.0, 1.0], &errs);
    println!("subcritical bump L1 = {errs:?}, orders {orders:.2?}");
    assert!(errs[2] <= 1e-3);
    let overall = (errs[0] / errs[2]).log2() / 2.0;
    assert!(overall >= 1.5, "order {overall}");
}

#[test]
fn transcritical_flow_over_a_bump_without_shock() {
    let q = 1.53;
    let ns = [100, 200, 400];
    let mut errs = Vec::new();
    for &n in &ns {
        let f = bump(n, q, 0.66, false, 1e-5).snapshot();
        errs.push(rel_l1(&f, |x, _| {
            exact::transcritical_depth(G, q, 0.2, exact::bump_bed(x), x > 10.0)
        }));
    }
    let overall = (errs[0] / errs[2]).log2() / 2.0;
    println!("transcritical bump L1 = {errs:?}, order {overall:.2}");
    assert!(errs[2] <= 0.01);
    assert!(overall >= 0.9);
}

#[test]
fn transcritical_flow_over_a_bump_with_hydraulic_jump() {
    let (q, h_out) = (0.18, 0.33);
    let n = 400;
    let f = bump(n, q, h_out, false, 5e-3).snapshot();
    let xj = exact::hydraulic_jump_position(G, q, h_out, 0.0, 0.2, 10.0, 12.0, exact::bump_bed);
    let exact_h = |x: f64| {
        let z = exact::bump_bed(x);
        if x < 10.0 {
            exact::transcritical_depth(G, q, 0.2, z, false)
        } else if x < xj {
            exact::transcritical_depth(G, q, 0.2, z, true)
        } else {
            exact::subcritical_depth(G, q, h_out, 0.0, z)
        }
    };
    let err = rel_l1(&f, |x, _| exact_h(x));
    // Jump: steepest rise of the surface downstream of the crest.
    let k = (0..n - 1)
        .filter(|&i| f.x0 + i as f64 * f.dx > 10.0)
        .max_by(|&a, &b| {
            let da = f.surface(a + 1) - f.surface(a);
            let db = f.surface(b + 1) - f.surface(b);
            da.partial_cmp(&db).unwrap()
        })
        .unwrap();
    let xs = f.x0 + (k as f64 + 0.5) * f.dx;
    println!(
        "jump at {xs:.4} m, exact {xj:.4} m ({:.2} cells); L1 = {err:.3e}",
        (xs - xj).abs() / f.dx
    );
    assert!((xs - xj).abs() <= 3.0 * f.dx);
    assert!(err <= 0.02);
}

#[test]
fn flow_along_y_is_bit_identical_to_flow_along_x() {
    let a = bump(100, 4.42, 2.0, false, 1e-5).snapshot();
    let b = bump(100, 4.42, 2.0, true, 1e-5).snapshot();
    assert_eq!(a.depth, b.depth);
    assert_eq!(a.u, b.v);
    assert_eq!(a.v, b.u);
}

// --------------------------------------------------------------------------
// Manning friction: normal depth on a uniform slope
// --------------------------------------------------------------------------

#[test]
fn manning_uniform_flow_reaches_normal_depth() {
    let (n_man, q, slope, l) = (0.03, 1.0, 1e-3, 2000.0);
    let hn = exact::normal_depth(n_man, q, slope);
    let cells = 200;
    let mut sw = flume(cells, l)
        .with_boundary(
            Side::West,
            Boundary::Discharge(VolumeRate::new::<cubic_meter_per_second>(q)),
        )
        .with_boundary(Side::East, Boundary::NormalDepth(slope));
    sw.set_bed(|x, _| -slope * x);
    sw.set_manning(|_, _| n_man);
    // Start from still water at half the normal depth, so the normal depth
    // is reached by the physics, not imposed.
    sw.set_state(|_, _, _| (0.5 * hn, 0.0, 0.0));
    let steady = sw.run_to_steady(1e-11, s(50_000.0)).unwrap();
    let f = sw.snapshot();
    let mut worst: f64 = 0.0;
    for i in cells / 10..cells - cells / 10 {
        worst = worst.max((f.depth[i] - hn).abs() / hn);
    }
    println!(
        "normal depth {hn:.6} m: steady = {steady} at t = {:.0} s, worst interior error {worst:.2e}",
        sw.time().value
    );
    assert!(steady);
    assert!(worst <= 1e-4);
}

// --------------------------------------------------------------------------
// Thacker's oscillations in a paraboloid (moving shorelines)
// --------------------------------------------------------------------------

fn bowl(
    n: usize,
    bed: impl Fn(f64, f64) -> f64,
    init: impl Fn(f64, f64) -> (f64, f64, f64),
) -> ShallowWater {
    let mut sw = ShallowWater::new([n, n], [m(0.0), m(0.0)], [m(4.0), m(4.0)], gravity());
    sw.set_bed(bed);
    sw.set_state(|x, y, _| init(x, y));
    sw
}

#[test]
fn thacker_planar_surface_in_a_paraboloid() {
    let th = ThackerPlanar {
        g: G,
        a: 1.0,
        h0: 0.1,
        eta: 0.5,
        l: 4.0,
    };
    let period = 2.0 * PI / th.omega();
    let mut errs = Vec::new();
    for n in [50, 100, 200] {
        let mut sw = bowl(n, |x, y| th.bed(x, y), |x, y| th.state(x, y, 0.0));
        sw.advance_to(s(period)).unwrap();
        let f = sw.snapshot();
        assert!(min_depth(&f) >= 0.0);
        errs.push(rel_l1(&f, |x, y| th.state(x, y, period).0));
    }
    let overall = (errs[0] / errs[2]).log2() / 2.0;
    println!("Thacker planar L1 = {errs:?}, order {overall:.2}");
    assert!(errs[2] <= 0.05);
    assert!(overall >= 0.7);
}

#[test]
fn thacker_radially_symmetric_paraboloid() {
    let th = ThackerRadial {
        g: G,
        a: 1.0,
        r0: 0.8,
        h0: 0.1,
        l: 4.0,
    };
    let period = 2.0 * PI / th.omega();
    let mut errs = Vec::new();
    for n in [50, 100, 200] {
        let mut sw = bowl(n, |x, y| th.bed(x, y), |x, y| th.state(x, y, 0.0));
        sw.advance_to(s(period)).unwrap();
        let f = sw.snapshot();
        assert!(min_depth(&f) >= 0.0);
        errs.push(rel_l1(&f, |x, y| th.state(x, y, period).0));
    }
    let overall = (errs[0] / errs[2]).log2() / 2.0;
    println!("Thacker radial L1 = {errs:?}, order {overall:.2}");
    assert!(errs[2] <= 0.05);
    assert!(overall >= 0.7);
}

#[test]
fn closed_basin_conserves_volume_over_three_periods() {
    let th = ThackerPlanar {
        g: G,
        a: 1.0,
        h0: 0.1,
        eta: 0.5,
        l: 4.0,
    };
    let period = 2.0 * PI / th.omega();
    let mut sw = bowl(100, |x, y| th.bed(x, y), |x, y| th.state(x, y, 0.0));
    let v0 = sw.volume().get::<cubic_meter>();
    let mut worst: f64 = 0.0;
    for k in 1..=30 {
        sw.advance_to(s(0.1 * k as f64 * period)).unwrap();
        worst = worst.max((sw.volume().get::<cubic_meter>() - v0).abs() / v0);
        assert!(min_depth(&sw.snapshot()) >= 0.0);
    }
    println!("closed basin volume drift {worst:.1e}");
    assert!(worst <= 1e-12);
}

#[test]
fn open_boundary_volume_ledger_balances() {
    // Transient filling of the bump flume: inflow, outflow and storage.
    let mut sw = flume(200, 25.0)
        .with_boundary(
            Side::West,
            Boundary::Discharge(VolumeRate::new::<cubic_meter_per_second>(1.53)),
        )
        .with_boundary(Side::East, Boundary::Open);
    sw.set_bed(|x, _| exact::bump_bed(x));
    sw.set_water_level(m(0.3));
    let v0 = sw.volume().get::<cubic_meter>();
    sw.advance_to(s(20.0)).unwrap();
    let dv = sw.volume().get::<cubic_meter>() - v0;
    let ledger = sw.boundary_inflow().get::<cubic_meter>();
    println!("ΔV = {dv:.6} m³, ledger {ledger:.6} m³");
    assert!((dv - ledger).abs() <= 1e-12 * v0.max(dv.abs()));
}

// --------------------------------------------------------------------------
// Symmetry and determinism
// --------------------------------------------------------------------------

fn circular_dam_break(n: usize) -> ShallowWater {
    let mut sw = ShallowWater::new([n, n], [m(-20.0), m(-20.0)], [m(20.0), m(20.0)], gravity());
    sw.set_bed(|x, y| 0.01 * (x * x + y * y).sqrt());
    sw.set_state(|x, y, _| {
        if x * x + y * y < 64.0 {
            (2.0, 0.0, 0.0)
        } else {
            (0.0, 0.0, 0.0)
        }
    });
    sw
}

#[test]
fn circular_dam_break_is_mirror_symmetric() {
    let n = 64;
    let mut sw = circular_dam_break(n);
    sw.advance_to(s(3.0)).unwrap();
    let f = sw.snapshot();
    let mut worst: f64 = 0.0;
    for j in 0..n {
        for i in 0..n {
            let k = f.index(i, j);
            let t = f.index(j, i);
            assert_eq!(f.depth[k], f.depth[t], "transpose");
            assert_eq!(f.u[k], f.v[t]);
            let mi = f.index(n - 1 - i, j);
            worst = worst.max((f.depth[k] - f.depth[mi]).abs());
        }
    }
    println!("x-mirror asymmetry {worst:.1e} m");
    assert!(worst < 1e-12);
}

#[test]
fn runs_are_bit_identical_for_any_thread_count() {
    let run = |threads: usize| {
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap()
            .install(|| {
                let mut sw = circular_dam_break(48);
                sw.advance_to(s(2.0)).unwrap();
                sw.snapshot()
            })
    };
    assert_eq!(run(1), run(4));
}

#[test]
fn sampling_reports_wet_dry_and_outside() {
    let mut sw = flume(10, 10.0);
    sw.set_bed(|x, _| if x > 6.0 { 1.0 } else { 0.0 });
    sw.set_water_level(m(0.5));
    let f = sw.snapshot();
    assert!(f.sample(-0.1, 0.5).is_none());
    assert!(f.sample(10.1, 0.5).is_none());
    let w = f.sample(3.0, 0.5).unwrap();
    assert!(w.wet && (w.surface - 0.5).abs() < 1e-15 && w.depth == 0.5);
    let d = f.sample(8.0, 0.5).unwrap();
    assert!(!d.wet && d.surface == 1.0);
    // At the bank the surface stays level (dry cells do not tilt it).
    let b = f.sample(6.0, 0.5).unwrap();
    assert!(b.wet && (b.surface - 0.5).abs() < 1e-15 && b.surface_gradient == [0.0, 0.0]);
}

#[test]
fn discharge_boundary_delivers_exactly_the_prescribed_inflow() {
    // A closed flume filled from the west: volume rises at exactly Q.
    let q = 0.37;
    let mut sw = flume(50, 10.0).with_boundary(
        Side::West,
        Boundary::Discharge(VolumeRate::new::<cubic_meter_per_second>(q)),
    );
    sw.set_bed(|x, _| 0.02 * x);
    sw.set_water_level(m(0.1));
    let v0 = sw.volume().get::<cubic_meter>();
    sw.advance_to(s(30.0)).unwrap();
    let dv = sw.volume().get::<cubic_meter>() - v0;
    println!("filled {dv:.12} m³, expected {:.12} m³", q * 30.0);
    assert!((dv - q * 30.0).abs() <= 1e-12 * q * 30.0);
}

#[test]
fn river_past_bridge_piers_carries_the_discharge_at_steady_state() {
    // A 60 m channel between quay walls (bed 6 m above the channel bed),
    // three 4 m piers across the flow, Q = 300 m³/s, Manning n = 0.03.
    let (q, width) = (300.0, 60.0);
    let mut sw = ShallowWater::new(
        [100, 40],
        [m(0.0), m(-40.0)],
        [m(200.0), m(40.0)],
        gravity(),
    )
    .with_boundary(
        Side::West,
        Boundary::Discharge(VolumeRate::new::<cubic_meter_per_second>(q)),
    )
    .with_boundary(Side::East, Boundary::Stage(m(-2.5)));
    let pier = |x: f64, y: f64| {
        (x - 100.0).abs() < 6.0 && [-20.0, 0.0, 20.0].iter().any(|c| (y - c).abs() < 2.0)
    };
    sw.set_bed(|x, y| {
        if y.abs() > 0.5 * width || pier(x, y) {
            0.0
        } else {
            -6.0
        }
    });
    sw.set_manning(|_, _| 0.03);
    sw.set_water_level(m(-2.5));
    sw.advance_to(s(1500.0)).unwrap();
    let f = sw.snapshot();
    assert!(min_depth(&f) >= 0.0);
    // Discharge through sections upstream and downstream of the piers.
    for i in [25, 75] {
        let flow: f64 = (0..f.ny)
            .map(|j| f.depth[f.index(i, j)] * f.u[f.index(i, j)] * f.dy)
            .sum();
        println!(
            "section x = {:.0} m: {flow:.4} m³/s",
            f.x0 + i as f64 * f.dx
        );
        assert!((flow - q).abs() <= 1e-3 * q);
    }
    // The piers stay dry and the quays are not flooded.
    for (k, x, y) in centres(&f) {
        if pier(x, y) || y.abs() > 0.5 * width {
            assert!(!f.is_wet(k));
        }
    }
}

#[test]
fn periodic_domain_conserves_volume_and_keeps_uniform_flow() {
    // Uniform flow on a flat periodic bed is an exact steady state, and a
    // travelling hump keeps the volume; nothing crosses the ledger.
    let mut sw = ShallowWater::new([40, 30], [m(0.0), m(0.0)], [m(40.0), m(30.0)], gravity())
        .with_boundary(Side::West, Boundary::Periodic)
        .with_boundary(Side::East, Boundary::Periodic)
        .with_boundary(Side::South, Boundary::Periodic)
        .with_boundary(Side::North, Boundary::Periodic);
    sw.set_state(|_, _, _| (1.5, 0.7, -0.4));
    sw.advance_to(s(20.0)).unwrap();
    let f = sw.snapshot();
    for k in 0..f.nx * f.ny {
        assert!((f.depth[k] - 1.5).abs() < 1e-14 && (f.u[k] - 0.7).abs() < 1e-14);
        assert!((f.v[k] + 0.4).abs() < 1e-14);
    }
    sw.set_state(|x, y, _| {
        let r2 = (x - 20.0).powi(2) + (y - 15.0).powi(2);
        (1.0 + 0.3 * (-r2 / 20.0).exp(), 0.5, 0.2)
    });
    let v0 = sw.volume().get::<cubic_meter>();
    sw.advance_to(s(20.0)).unwrap();
    let dv = (sw.volume().get::<cubic_meter>() - v0) / v0;
    println!(
        "periodic volume drift {dv:.1e}, ledger {:.1e} m³",
        sw.boundary_inflow().get::<cubic_meter>()
    );
    assert!(dv.abs() <= 1e-13);
    assert_eq!(sw.boundary_inflow().get::<cubic_meter>(), 0.0);
}
