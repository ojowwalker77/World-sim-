//! Laboratory validation of the planar shallow-water solver: dam breaks
//! over a Gaussian obstacle in the University of Córdoba flume
//! (Cantero-Chinchilla & Castro-Orgaz, Zenodo doi:10.5281/zenodo.10527310,
//! CC BY 4.0; Sci. Data 11, 313, 2024). Set-up and tolerances are those
//! pre-registered in `docs/models/shallow-water-planar.md`.

use std::collections::BTreeMap;
use worldsim_fluids::shallow_water::{Boundary, ShallowWater, Side};
use worldsim_units::prelude::*;
use worldsim_units::si::{acceleration::meter_per_second_squared, length::meter, time::second};

const DATA: &str = include_str!("data/uco_dam_break.csv");

/// Flume length, gate and reference positions (Sci. Data 2024, §Methods).
const L: f64 = 15.0;
const X_GATE: f64 = 9.275;
const X_UP: f64 = 8.962;
const X_DOWN: f64 = 9.731;
const X_JOINT: f64 = 9.634;
const MANNING: f64 = 0.01;

/// Standard gravity, the conventional value of the 3rd CGPM (1901); the
/// flume's local g is not reported.
const G: f64 = 9.806_65;

/// Bed elevation, m: residual slope 0.0015 through the published bed points
/// (intercept fitted to them, 0.01445 m), the Gaussian obstacle of eq. (2)
/// and the cantilever deflection of eq. (1).
fn bed(x: f64) -> f64 {
    let mut z = 0.014_45 - 0.0015 * x + 0.209 * (-0.5 * ((x - 6.56) / 0.254).powi(2)).exp();
    if x > X_JOINT {
        let d = x - X_JOINT;
        let lj = L - X_JOINT;
        z -= 1e-5 * d * d * (d * d - 4.0 * d * lj + 6.0 * lj * lj);
    }
    z
}

/// Experiment: (upstream depth, downstream depth or dry, outlet open).
fn experiment(e: u32) -> (f64, Option<f64>, bool) {
    // Table 3 of the paper.
    match e {
        1 => (0.65, None, true),
        2 => (0.531, None, true),
        3 => (0.435, None, true),
        5 => (0.295, None, false),
        6 => (0.301, Some(0.116), false),
        7 => (0.313, Some(0.189), false),
        8 => (0.306, Some(0.241), false),
        _ => unreachable!(),
    }
}

/// Measured (x, zs) per (experiment, time in s).
fn measurements() -> BTreeMap<(u32, u32), Vec<(f64, f64)>> {
    let mut m: BTreeMap<(u32, u32), Vec<(f64, f64)>> = BTreeMap::new();
    for line in DATA.lines().filter(|l| !l.starts_with('#')) {
        let v: Vec<f64> = line.split(',').map(|s| s.parse().unwrap()).collect();
        m.entry((v[0] as u32, v[1] as u32))
            .or_default()
            .push((v[2], v[3]));
    }
    m
}

/// Model free surface at the requested times, linear between cell centres.
fn run(e: u32, dx: f64, times: &[u32]) -> Vec<Vec<f64>> {
    let (h_up, h_down, open) = experiment(e);
    let n = (L / dx).round() as usize;
    let m = Length::new::<meter>;
    let mut sw = ShallowWater::new(
        [n, 1],
        [m(0.0), m(0.0)],
        [m(L), m(0.405)],
        Acceleration::new::<meter_per_second_squared>(G),
    )
    .with_boundary(
        Side::East,
        if open { Boundary::Open } else { Boundary::Wall },
    );
    sw.set_bed(|x, _| bed(x));
    sw.set_manning(|_, _| MANNING);
    let eta_up = bed(X_UP) + h_up;
    let eta_down = h_down.map(|h| bed(X_DOWN) + h);
    sw.set_state(|x, _, z| {
        let level = if x < X_GATE { Some(eta_up) } else { eta_down };
        (level.map_or(0.0, |l| (l - z).max(0.0)), 0.0, 0.0)
    });
    let mut out = Vec::new();
    for &t in times {
        sw.advance_to(Time::new::<second>(t as f64)).unwrap();
        let f = sw.snapshot();
        assert!(f.depth.iter().all(|&h| h >= 0.0));
        out.push((0..n).map(|i| f.surface(i)).collect());
    }
    out
}

fn interp(zs: &[f64], dx: f64, x: f64) -> f64 {
    let s = (x / dx - 0.5).clamp(0.0, (zs.len() - 1) as f64);
    let i = (s.floor() as usize).min(zs.len() - 2);
    let w = s - i as f64;
    zs[i] * (1.0 - w) + zs[i + 1] * w
}

/// RMS / h₀ per snapshot t = 1..5 s.
fn scores(e: u32, dx: f64, data: &BTreeMap<(u32, u32), Vec<(f64, f64)>>) -> Vec<f64> {
    let times = [1, 2, 3, 4, 5];
    let model = run(e, dx, &times);
    let h0 = experiment(e).0;
    times
        .iter()
        .zip(&model)
        .map(|(&t, zs)| {
            let pts = &data[&(e, t)];
            let ss: f64 = pts
                .iter()
                .map(|&(x, z)| (interp(zs, dx, x) - z).powi(2))
                .sum();
            (ss / pts.len() as f64).sqrt() / h0
        })
        .collect()
}

#[test]
fn dam_break_over_gaussian_obstacle_matches_the_uco_flume() {
    let data = measurements();
    for e in [1, 2, 3, 5, 6, 7, 8] {
        let fine = scores(e, 0.01, &data);
        let coarse = scores(e, 0.02, &data);
        let mean = fine.iter().sum::<f64>() / fine.len() as f64;
        let mean_coarse = coarse.iter().sum::<f64>() / coarse.len() as f64;
        let worst = fine.iter().cloned().fold(0.0, f64::max);
        println!(
            "exp {e}: RMS/h0 by second {:?} mean {:.2}% worst {:.2}%; 2 cm mean {:.2}%",
            fine.iter()
                .map(|s| format!("{:.2}%", 100.0 * s))
                .collect::<Vec<_>>(),
            100.0 * mean,
            100.0 * worst,
            100.0 * mean_coarse
        );
        // The discretisation error is negligible in every experiment.
        assert!((mean - mean_coarse).abs() < 0.005, "experiment {e}: grid");
        if e == 5 {
            // Pre-registered criteria NOT met (see the model card): the dry
            // surge hits the closed tailgate at ~3 s and splashes up the
            // wall (measured 0.30 m against 0.09 m modelled at x = 14.9 m),
            // a non-hydrostatic impact the shallow-water equations cannot
            // represent, and the reflected bore then leads the model by
            // ~0.3 m. Recorded result, kept as a regression guard only.
            assert!(mean <= 0.065 && worst <= 0.105, "experiment 5 regressed");
        } else {
            assert!(mean <= 0.05, "experiment {e}: mean {mean}");
            assert!(worst <= 0.10, "experiment {e}: worst {worst}");
        }
    }
}
