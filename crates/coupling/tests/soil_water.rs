//! Soil water (Richards equation). Model card: `docs/models/soil-water.md`
//! (tolerances registered there).

use worldsim_coupling::soil::SoilTexture;
use worldsim_coupling::soil_water::{
    BottomBoundary, FaceMean, Retention, SoilWaterColumn, SurfaceMean, TopBoundary, WaterStep,
};
use worldsim_verify::observed_orders;

const GARDNER: Retention = Retention::Gardner {
    theta_r: 0.05,
    theta_s: 0.40,
    alpha: 2.0,
    k_sat: 1e-6,
};

/// Haverkamp sand of Celia et al. (1990), SI with the fit's centimetres.
const CELIA: Retention = Retention::Haverkamp {
    theta_r: 0.075,
    theta_s: 0.287,
    alpha: 1.611e6,
    beta: 3.96,
    k_sat: 9.44e-5,
    a: 1.175e6,
    gamma: 4.74,
    unit: 0.01,
};

/// Head (cm) at depths 0.5..39.5 cm after 360 s, SciPy BDF method of lines
/// on 1600 cells (`python3 tools/oracles/richards_celia.py 1600`).
const CELIA_REFERENCE: [f64; 40] = [
    -20.783808, -20.972842, -21.194940, -21.456722, -21.766637, -22.135659, -22.578335, -23.114393,
    -23.771305, -24.588500, -25.624538, -26.969678, -28.768126, -31.255287, -34.802170, -39.867011,
    -46.487576, -53.257081, -57.988483, -60.260830, -61.108465, -61.384357, -61.467543, -61.491302,
    -61.497772, -61.499455, -61.499873, -61.499972, -61.499994, -61.499999, -61.500000, -61.500000,
    -61.500000, -61.500000, -61.500000, -61.500000, -61.500000, -61.500000, -61.500000, -61.500000,
];

fn add(a: WaterStep, b: WaterStep) -> WaterStep {
    WaterStep {
        infiltration: a.infiltration + b.infiltration,
        runoff: a.runoff + b.runoff,
        unmet_demand: a.unmet_demand + b.unmet_demand,
        drainage: a.drainage + b.drainage,
        extracted: a.extracted + b.extracted,
    }
}

const ZERO: WaterStep = WaterStep {
    infiltration: 0.0,
    runoff: 0.0,
    unmet_demand: 0.0,
    drainage: 0.0,
    extracted: 0.0,
};

/// Steps to steady state with growing steps; returns the column and the
/// total exchanged, asserting the water balance.
fn to_steady(
    col: &mut SoilWaterColumn,
    top: TopBoundary,
    bottom: BottomBoundary,
) -> (WaterStep, WaterStep) {
    let s0 = col.storage();
    let mut total = ZERO;
    let mut dt = 100.0;
    let mut last = ZERO;
    for _ in 0..80 {
        last = col.step(dt, top, bottom, &[]).unwrap();
        total = add(total, last);
        dt = (dt * 1.5).min(1e9);
    }
    let imbalance = col.storage() - s0 - (total.infiltration - total.drainage);
    // These runs pass ~10⁴ m of water through in 10⁹ s steps, so the
    // floor is the round-off of that throughput.
    let throughput = total.infiltration.abs() + total.drainage.abs();
    eprintln!("imbalance {imbalance:.2e} m of {throughput:.2e} m passed through");
    assert!(
        imbalance.abs() < 1e-12_f64.max(1e-14 * throughput),
        "water imbalance {imbalance:e} m"
    );
    // `last` is per final step of 1e9 s.
    (total, last)
}

/// Gardner steady profile: ψ at height z above the water table.
fn gardner_steady(q: f64, z: f64) -> f64 {
    let (alpha, ks) = (2.0, 1e-6);
    ((q - (q - ks) * (-alpha * z).exp()) / ks).ln() / alpha
}

#[test]
fn steady_infiltration_matches_closed_form() {
    steady_infiltration(FaceMean::Arithmetic);
}

#[test]
fn steady_infiltration_with_harmonic_faces() {
    steady_infiltration(FaceMean::Harmonic);
}

fn steady_infiltration(mean: FaceMean) {
    let (len, q) = (2.0, 0.5e-6);
    let mut errors = Vec::new();
    let mut hs = Vec::new();
    for n in [20usize, 40, 80, 160] {
        let mut col = SoilWaterColumn::uniform(GARDNER, len, n, -0.5).unwrap();
        col.face_mean = mean;
        let top = TopBoundary::Supply {
            rate: q,
            dry_head: -100.0,
        };
        let (_, last) = to_steady(&mut col, top, BottomBoundary::Head(0.0));
        assert!((last.infiltration / 1e9 - q).abs() < 1e-15);
        assert!((last.drainage / 1e9 - q).abs() < 1e-12 * q / 1e-6);
        let err = col
            .depths()
            .iter()
            .zip(col.heads())
            .map(|(&d, &p)| (p - gardner_steady(q, len - d)).abs())
            .fold(0.0, f64::max);
        eprintln!("n = {n}: max |ψ − exact| = {err:.3e} m");
        errors.push(err);
        hs.push(len / n as f64);
    }
    let orders = observed_orders(&hs, &errors);
    eprintln!("orders {orders:?}");
    for p in orders {
        assert!((p - 2.0).abs() < 0.15, "order {p}");
    }
    assert!(errors[2] < 1e-3);
}

#[test]
fn evaporation_is_limited_by_soil_delivery() {
    let (len, dry) = (1.0, -3.0);
    let (alpha, ks) = (2.0f64, 1e-6);
    let capacity = ks * ((alpha * dry).exp() - (-alpha * len).exp()) / (1.0 - (-alpha * len).exp());
    let demand = -1e-6;
    let mut col = SoilWaterColumn::uniform(GARDNER, len, 80, -0.5).unwrap();
    let top = TopBoundary::Supply {
        rate: demand,
        dry_head: dry,
    };
    let (_, last) = to_steady(&mut col, top, BottomBoundary::Head(0.0));
    let q = last.infiltration / 1e9;
    eprintln!("evaporation {:.6e} vs closed form {:.6e} m/s", q, capacity);
    assert!(((q - capacity) / capacity).abs() < 5e-3);
    assert!(((last.unmet_demand / 1e9) - (q - demand)).abs() < 1e-18);
    // A demand the soil can meet is met in full.
    let mut wet = SoilWaterColumn::uniform(GARDNER, len, 80, -0.5).unwrap();
    let small = 0.5 * capacity;
    let (_, last) = to_steady(
        &mut wet,
        TopBoundary::Supply {
            rate: small,
            dry_head: dry,
        },
        BottomBoundary::Head(0.0),
    );
    assert_eq!(last.unmet_demand, 0.0);
    assert!((last.infiltration / 1e9 - small).abs() < 1e-20);
}

/// Evaporation capacity (m/s, negative) with the surface at `dry` m.
fn evaporation_capacity(face: FaceMean, surface: SurfaceMean, dry: f64, cells: usize) -> f64 {
    let mut col = SoilWaterColumn::uniform(GARDNER, 1.0, cells, -0.5).unwrap();
    col.face_mean = face;
    col.surface_mean = surface;
    let top = TopBoundary::Supply {
        rate: -1e-6,
        dry_head: dry,
    };
    if surface == SurfaceMean::Integral {
        let (_, last) = to_steady(&mut col, top, BottomBoundary::Head(0.0));
        return last.infiltration / 1e9;
    }
    // The two-point face is only shown to fail: its rate after a day.
    let mut q = 0.0;
    for _ in 0..24 {
        q = col
            .step(3600.0, top, BottomBoundary::Head(0.0), &[])
            .unwrap()
            .infiltration
            / 3600.0;
    }
    q
}

/// With harmonic faces a two-point surface mean of K(dry) ≈ 0 shuts
/// evaporation off; the integral mean recovers the closed form (at a very
/// dry surface to first order in the grid: gravity across the steep top
/// half cell is neglected).
#[test]
fn integral_surface_mean_delivers_evaporation() {
    let (alpha, ks, len) = (2.0f64, 1e-6, 1.0);
    let capacity =
        |dry: f64| ks * ((alpha * dry).exp() - (-alpha * len).exp()) / (1.0 - (-alpha * len).exp());
    let moist = evaporation_capacity(FaceMean::Harmonic, SurfaceMean::Integral, -3.0, 80);
    eprintln!(
        "dry -3 m: {moist:.6e} vs closed form {:.6e} m/s",
        capacity(-3.0)
    );
    assert!(((moist - capacity(-3.0)) / capacity(-3.0)).abs() < 5e-3);
    let exact = capacity(-1000.0);
    let mut errors = Vec::new();
    for n in [20usize, 40, 80] {
        let q = evaporation_capacity(FaceMean::Harmonic, SurfaceMean::Integral, -1000.0, n);
        errors.push(((q - exact) / exact).abs());
    }
    let orders = observed_orders(&[0.05, 0.025, 0.0125], &errors);
    let two_point = evaporation_capacity(FaceMean::Harmonic, SurfaceMean::Face, -1000.0, 80);
    eprintln!(
        "dry -1000 m: relative errors {errors:?}, orders {orders:?}; two-point face {two_point:.3e} vs {exact:.6e} m/s"
    );
    assert!(errors[2] < 0.015);
    assert!(orders.iter().all(|&p| p > 0.8));
    assert!((two_point / exact).abs() < 0.01);
}

#[test]
fn ponded_infiltration_tends_to_saturated_conductivity() {
    let ks = 1e-6;
    let mut col = SoilWaterColumn::uniform(GARDNER, 0.5, 50, -1.0).unwrap();
    let supply = 2.0 * ks;
    let s0 = col.storage();
    let mut total = ZERO;
    let mut first = None;
    let dt = 600.0;
    let mut last = ZERO;
    for _ in 0..2000 {
        last = col
            .step(
                dt,
                TopBoundary::Supply {
                    rate: supply,
                    dry_head: -100.0,
                },
                BottomBoundary::FreeDrainage,
                &[],
            )
            .unwrap();
        first.get_or_insert(last);
        total = add(total, last);
        assert!((last.infiltration + last.runoff - supply * dt).abs() < 1e-18);
    }
    let first = first.unwrap();
    eprintln!(
        "first step: infiltration {:.3e}, runoff {:.3e}; last: {:.6e} m/s",
        first.infiltration / dt,
        first.runoff / dt,
        last.infiltration / dt
    );
    // Dry soil first takes all the supply (sorption), then ponds.
    assert_eq!(first.runoff, 0.0);
    assert!(((last.infiltration / dt - ks) / ks).abs() < 1e-6);
    assert!(((last.runoff / dt - ks) / ks).abs() < 1e-6);
    let imbalance = col.storage() - s0 - (total.infiltration - total.drainage);
    assert!(imbalance.abs() < 1e-12, "{imbalance:e}");
}

fn celia(n: usize, dt: f64) -> (SoilWaterColumn, f64) {
    celia_with(n, dt, FaceMean::Arithmetic)
}

fn celia_with(n: usize, dt: f64, mean: FaceMean) -> (SoilWaterColumn, f64) {
    let mut col = SoilWaterColumn::uniform(CELIA, 0.40, n, -0.615).unwrap();
    col.face_mean = mean;
    let s0 = col.storage();
    let mut total = ZERO;
    let steps = (360.0 / dt).round() as usize;
    for _ in 0..steps {
        let s = col
            .step(
                dt,
                TopBoundary::Head(-0.207),
                BottomBoundary::Head(-0.615),
                &[],
            )
            .unwrap();
        total = add(total, s);
    }
    let imbalance = col.storage() - s0 - (total.infiltration - total.drainage);
    assert!(imbalance.abs() < 1e-12, "water imbalance {imbalance:e} m");
    (col, total.infiltration)
}

/// Heads (cm) at 0.5..39.5 cm by linear interpolation.
fn at_centimetres(col: &SoilWaterColumn) -> Vec<f64> {
    let d = col.depths();
    let h = col.heads();
    (0..40)
        .map(|j| {
            let x = (j as f64 + 0.5) * 0.01;
            let i = d.partition_point(|&v| v < x).clamp(1, d.len() - 1);
            let w = (x - d[i - 1]) / (d[i] - d[i - 1]);
            100.0 * ((1.0 - w) * h[i - 1] + w * h[i])
        })
        .collect()
}

#[test]
fn celia_problem_matches_independent_solution() {
    let max_diff = |col: &SoilWaterColumn| {
        at_centimetres(col)
            .iter()
            .zip(CELIA_REFERENCE)
            .map(|(a, b)| (a - b).abs())
            .fold(0.0, f64::max)
    };
    let (fine, infil) = celia(400, 1.0);
    let (coarse, _) = celia(40, 10.0);
    let (df, dc) = (max_diff(&fine), max_diff(&coarse));
    eprintln!(
        "0.1 cm / 1 s: max |Δψ| {df:.3} cm; 1 cm / 10 s: {dc:.3} cm; infiltrated {:.4} cm",
        infil * 100.0
    );
    assert!(df <= 0.3);
    assert!(dc <= 3.0);
    let (fine, _) = celia_with(400, 1.0, FaceMean::Harmonic);
    let (coarse, _) = celia_with(40, 10.0, FaceMean::Harmonic);
    let (df, dc) = (max_diff(&fine), max_diff(&coarse));
    eprintln!("harmonic faces: 0.1 cm / 1 s: {df:.3} cm; 1 cm / 10 s: {dc:.3} cm");
    assert!(df <= 0.3);
    assert!(dc <= 5.0);
}

#[test]
fn celia_problem_converges_first_order_in_time() {
    let dts = [20.0, 10.0, 5.0, 2.5, 1.25];
    let runs: Vec<Vec<f64>> = dts
        .iter()
        .map(|&dt| celia(40, dt).0.heads().to_vec())
        .collect();
    let diffs: Vec<f64> = runs
        .windows(2)
        .map(|w| {
            w[0].iter()
                .zip(&w[1])
                .map(|(a, b)| (a - b).abs())
                .fold(0.0, f64::max)
        })
        .collect();
    let orders = observed_orders(&dts[..4], &diffs);
    eprintln!("successive differences {diffs:?} m, orders {orders:?}");
    for p in &orders[1..] {
        assert!((p - 1.0).abs() < 0.2, "order {p}");
    }
}

#[test]
fn loam_drains_and_takes_rain_conservatively() {
    let soil: Retention = SoilTexture::new(40.0, 20.0, 0.0).hydraulics(0.0).into();
    let mut col = SoilWaterColumn::uniform(soil, 2.0, 40, -0.3).unwrap();
    let s0 = col.storage();
    let mut total = ZERO;
    // A day of rain at 10 mm/h, then nine days of drying with evaporation
    // demand 3 mm/day and root uptake from the top 0.5 m.
    let sink: Vec<f64> = col
        .depths()
        .iter()
        .map(|&d| if d < 0.5 { 2e-3 / 86400.0 / 0.5 } else { 0.0 })
        .collect();
    for hour in 0..240 {
        let (rate, s) = if hour < 24 {
            (10e-3 / 3600.0, &[][..])
        } else {
            (-3e-3 / 86400.0, &sink[..])
        };
        let out = col
            .step(
                3600.0,
                TopBoundary::Supply {
                    rate,
                    dry_head: -1000.0,
                },
                BottomBoundary::FreeDrainage,
                s,
            )
            .unwrap();
        total = add(total, out);
    }
    let theta = col.water_contents();
    eprintln!(
        "infiltrated {:.2} mm, runoff {:.2} mm, drained {:.2} mm, uptake {:.2} mm, unmet {:.3} mm; θ top {:.3}, bottom {:.3}",
        total.infiltration * 1e3,
        total.runoff * 1e3,
        total.drainage * 1e3,
        total.extracted * 1e3,
        total.unmet_demand * 1e3,
        theta[0],
        theta[theta.len() - 1]
    );
    let imbalance = col.storage() - s0 - (total.infiltration - total.drainage - total.extracted);
    assert!(imbalance.abs() < 1e-12, "{imbalance:e}");
    assert!(total.drainage > 0.0);
    assert!(theta.iter().all(|&t| t > 0.0 && t <= 0.4386 + 1e-12));
}

#[test]
fn hydraulic_function_derivatives_match_differences() {
    let ch: Retention = SoilTexture::new(40.0, 20.0, 0.0).hydraulics(0.0).into();
    for soil in [GARDNER, CELIA, ch] {
        for psi in [-0.3f64, -0.6, -1.5, -5.0] {
            let h = 1e-6 * psi.abs();
            let (_, c) = soil.theta(psi);
            let fd = (soil.theta(psi + h).0 - soil.theta(psi - h).0) / (2.0 * h);
            assert!(
                ((c - fd) / fd).abs() < 1e-6,
                "{soil:?} ψ {psi}: {c} vs {fd}"
            );
            let (_, dk) = soil.conductivity(psi);
            let fd = (soil.conductivity(psi + h).0 - soil.conductivity(psi - h).0) / (2.0 * h);
            assert!(
                ((dk - fd) / fd).abs() < 1e-6,
                "{soil:?} ψ {psi}: {dk} vs {fd}"
            );
        }
    }
}

#[test]
fn ponded_flow_through_saturated_column_follows_darcy() {
    let (ks, len, h) = (1e-6, 1.0, 0.05);
    let mut col = SoilWaterColumn::uniform(GARDNER, len, 40, 0.0).unwrap();
    let dt = 3600.0;
    let mut last = ZERO;
    for _ in 0..200 {
        last = col
            .step(
                dt,
                TopBoundary::Pond {
                    depth: h,
                    rate: 0.0,
                    dry_head: -100.0,
                },
                BottomBoundary::Head(0.0),
                &[],
            )
            .unwrap();
        assert!((last.infiltration + last.runoff - h).abs() < 1e-15);
    }
    let q = last.infiltration / dt;
    let exact = ks * (1.0 + h / len);
    eprintln!("ponded flux {q:.12e} vs Darcy {exact:.12e}");
    assert!(((q - exact) / exact).abs() < 1e-10);
}

#[test]
fn pond_balance_holds_through_step_halving() {
    let loam: Retention = SoilTexture::new(40.0, 20.0, 0.0).hydraulics(0.0).into();
    let mut col = SoilWaterColumn::uniform(loam, 1.0, 20, -3.0).unwrap();
    // Long steps on dry loam (the solver may halve them); a shallow and a
    // deep pond.
    for (depth, rate) in [(0.002, 0.0), (0.2, 5e-6)] {
        let s0 = col.storage();
        let dt = 6.0 * 3600.0;
        let out = col
            .step(
                dt,
                TopBoundary::Pond {
                    depth,
                    rate,
                    dry_head: -1000.0,
                },
                BottomBoundary::FreeDrainage,
                &[],
            )
            .unwrap();
        eprintln!(
            "pond {depth} m + {rate} m/s: infiltrated {:.5} m, left {:.5} m",
            out.infiltration, out.runoff
        );
        assert!((out.infiltration + out.runoff - depth - rate * dt).abs() < 1e-15);
        assert!(out.runoff >= 0.0);
        let imbalance = col.storage() - s0 - (out.infiltration - out.drainage);
        assert!(imbalance.abs() < 1e-12);
    }
}
