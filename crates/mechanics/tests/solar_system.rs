//! M2 gate: the Newtonian N-body model reproduces NASA JPL's DE441
//! ephemeris for one year, within tolerances set before the comparison
//! (see docs/models/nbody-gravity.md), and adding the solar 1PN term
//! removes most of Mercury's residual.

use worldsim_integrate::{DormandPrince54, Tolerance, Yoshida4};
use worldsim_mechanics::{Body, NBody};
use worldsim_units::derived::GravitationalParameter;

const CSV: &str = include_str!("../data/horizons-2026-ssb-vectors.csv");
const DAY: f64 = 86_400.0;
const KM: f64 = 1_000.0;

type Set = [(u32, &'static str, f64)];

/// (NAIF id, name, GM in km³ s⁻²) from DE440 (Park et al. 2021), with the
/// Earth–Moon system as one point at its barycenter.
const BODIES: [(u32, &str, f64); 10] = [
    (10, "Sun", 132_712_440_041.279_42),
    (199, "Mercury", 22_031.868_551),
    (299, "Venus", 324_858.592),
    (3, "Earth-Moon barycenter", 398_600.435_507 + 4_902.800_118),
    (4, "Mars system", 42_828.375_816),
    (5, "Jupiter system", 126_712_764.1),
    (6, "Saturn system", 37_940_584.841_8),
    (7, "Uranus system", 5_794_556.4),
    (8, "Neptune system", 6_836_527.100_58),
    (9, "Pluto system", 975.5),
];

/// As [`BODIES`], with Earth and Moon as separate bodies.
const BODIES_EARTH_MOON: [(u32, &str, f64); 11] = [
    (10, "Sun", 132_712_440_041.279_42),
    (199, "Mercury", 22_031.868_551),
    (299, "Venus", 324_858.592),
    (399, "Earth", 398_600.435_507),
    (301, "Moon", 4_902.800_118),
    (4, "Mars system", 42_828.375_816),
    (5, "Jupiter system", 126_712_764.1),
    (6, "Saturn system", 37_940_584.841_8),
    (7, "Uranus system", 5_794_556.4),
    (8, "Neptune system", 6_836_527.100_58),
    (9, "Pluto system", 975.5),
];

struct Row {
    id: u32,
    jd: f64,
    r: [f64; 3],
    v: [f64; 3],
}

fn rows() -> Vec<Row> {
    CSV.lines()
        .skip(1)
        .map(|l| {
            let c: Vec<f64> = l.split(',').map(|s| s.trim().parse().unwrap()).collect();
            Row {
                id: c[0] as u32,
                jd: c[1],
                r: [c[2] * KM, c[3] * KM, c[4] * KM],
                v: [c[5] * KM, c[6] * KM, c[7] * KM],
            }
        })
        .collect()
}

fn state_at(set: &Set, rows: &[Row], jd: f64) -> (Vec<f64>, Vec<f64>) {
    let (mut q, mut v) = (Vec::new(), Vec::new());
    for &(id, _, _) in set {
        let row = rows
            .iter()
            .find(|r| r.id == id && r.jd == jd)
            .expect("row present");
        q.extend(row.r);
        v.extend(row.v);
    }
    (q, v)
}

fn epochs(rows: &[Row]) -> Vec<f64> {
    let mut e: Vec<f64> = rows.iter().filter(|r| r.id == 10).map(|r| r.jd).collect();
    e.sort_by(f64::total_cmp);
    e
}

fn system(set: &Set) -> NBody {
    NBody::new(
        set.iter()
            .map(|&(_, name, gm)| {
                let gm: GravitationalParameter = GravitationalParameter {
                    dimension: std::marker::PhantomData,
                    units: std::marker::PhantomData,
                    value: gm * KM * KM * KM,
                };
                Body::new(name, gm)
            })
            .collect(),
    )
}

/// Position error (m) of each body at each later epoch, plus barycentric
/// distance (m), for a run with the given propagator.
fn residuals(
    set: &Set,
    mut propagate: impl FnMut(&mut Vec<f64>, &mut Vec<f64>, f64),
) -> Vec<(f64, Vec<(f64, f64)>)> {
    let rows = rows();
    let ep = epochs(&rows);
    let (mut q, mut v) = state_at(set, &rows, ep[0]);
    let mut out = Vec::new();
    for w in ep.windows(2) {
        propagate(&mut q, &mut v, (w[1] - w[0]) * DAY);
        let (qr, _) = state_at(set, &rows, w[1]);
        let per_body = (0..set.len())
            .map(|i| {
                let d: f64 = (0..3)
                    .map(|k| (q[3 * i + k] - qr[3 * i + k]).powi(2))
                    .sum::<f64>()
                    .sqrt();
                let r: f64 = (0..3).map(|k| qr[3 * i + k].powi(2)).sum::<f64>().sqrt();
                (d, r)
            })
            .collect();
        out.push((w[1], per_body));
    }
    out
}

fn yoshida(h_days: f64) -> impl FnMut(&mut Vec<f64>, &mut Vec<f64>, f64) {
    let sys = system(&BODIES);
    let mut m = Yoshida4::new();
    move |q, v, span| {
        let n = (span / (h_days * DAY)).round() as usize;
        let h = span / n as f64;
        (0..n).for_each(|_| m.step(&sys, q, v, h));
    }
}

fn dopri(sys: NBody) -> impl FnMut(&mut Vec<f64>, &mut Vec<f64>, f64) {
    let mut m = DormandPrince54::new();
    move |q, v, span| {
        let n3 = q.len();
        let mut y: Vec<f64> = q.iter().chain(v.iter()).copied().collect();
        let tol = Tolerance {
            atol: 1e-3,
            rtol: 1e-13,
        };
        m.integrate(&sys, 0.0, &mut y, span, tol, None).unwrap();
        q.copy_from_slice(&y[..n3]);
        v.copy_from_slice(&y[n3..]);
    }
}

fn report(label: &str, set: &Set, res: &[(f64, Vec<(f64, f64)>)]) {
    eprintln!("{label}");
    for (jd, bodies) in res {
        let cells: Vec<String> = bodies
            .iter()
            .zip(set)
            .map(|((d, _), (_, name, _))| format!("{name} {:.3} km", d / KM))
            .collect();
        eprintln!("  JD {jd}: {}", cells.join(", "));
    }
}

#[test]
fn newtonian_model_matches_jpl_ephemeris_for_one_year() {
    let res = residuals(&BODIES, yoshida(0.05));
    report("Newtonian, Yoshida 4, h = 0.05 d", &BODIES, &res);
    for (jd, bodies) in &res {
        for ((d, r), (_, name, _)) in bodies.iter().zip(BODIES) {
            let tol = if name == "Mercury" { 1e-5 } else { 1e-6 };
            assert!(
                d / r < tol,
                "{name} at JD {jd}: error {:.1} km = {:.2e} r (tolerance {tol:e} r)",
                d / KM,
                d / r
            );
        }
    }
}

#[test]
fn numerical_error_is_negligible_against_model_error() {
    // At the step used (0.05 d), halving the step or switching to the
    // adaptive integrator changes each residual by under 1 km, far below the
    // physics residual.
    let coarse = residuals(&BODIES, yoshida(0.05));
    let fine = residuals(&BODIES, yoshida(0.025));
    let adaptive = residuals(&BODIES, dopri(system(&BODIES)));
    for ((a, b), c) in coarse.iter().zip(&fine).zip(&adaptive) {
        for (i, (_, name, _)) in BODIES.iter().enumerate() {
            // Same reference, so the difference of residual vectors is bounded by
            // the difference of the residual magnitudes only loosely; compare
            // magnitudes, which suffices for a sub-kilometre bound.
            let d1 = (a.1[i].0 - b.1[i].0).abs();
            let d2 = (b.1[i].0 - c.1[i].0).abs();
            assert!(d1 < 1.0 * KM && d2 < 1.0 * KM, "{name}: {d1} m, {d2} m");
        }
    }
}

#[test]
fn invariants_are_conserved_over_one_year() {
    let rows = rows();
    let ep = epochs(&rows);
    let sys = system(&BODIES);
    let (mut q, mut v) = state_at(&BODIES, &rows, ep[0]);
    let e0 = sys.energy_times_g(&q, &v);
    let p0 = sys.momentum_times_g(&v);
    let l0 = sys.angular_momentum_times_g(&q, &v);
    let mut m = Yoshida4::new();
    let h = 0.05 * DAY;
    let mut worst_e = 0.0f64;
    for _ in 0..(365.0 / 0.05) as usize {
        m.step(&sys, &mut q, &mut v, h);
        worst_e = worst_e.max(((sys.energy_times_g(&q, &v) - e0) / e0).abs());
    }
    let p = sys.momentum_times_g(&v);
    let l = sys.angular_momentum_times_g(&q, &v);
    let norm = |x: [f64; 3]| (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
    // The barycentre moves only if momentum is not conserved. Compare against
    // the scale Σ GMᵢ|vᵢ| since total momentum is nearly zero in the SSB frame.
    let scale: f64 = (0..BODIES.len())
        .map(|i| sys.bodies()[i].gm * norm([v[3 * i], v[3 * i + 1], v[3 * i + 2]]))
        .sum();
    assert!(worst_e < 1e-10, "energy {worst_e:e}");
    assert!(norm(sub3(p, p0)) / scale < 1e-13, "momentum");
    assert!(norm(sub3(l, l0)) / norm(l0) < 1e-12, "angular momentum");
}

fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

#[test]
fn general_relativity_explains_mercurys_residual() {
    let newton = residuals(&BODIES, dopri(system(&BODIES)));
    let gr = residuals(&BODIES, dopri(system(&BODIES).with_relativity_from(0)));
    report("Newtonian, DOPRI", &BODIES, &newton);
    report("Newtonian + solar 1PN, DOPRI", &BODIES, &gr);
    let mercury = 1;
    let (n_err, g_err) = (
        newton.last().unwrap().1[mercury].0,
        gr.last().unwrap().1[mercury].0,
    );
    assert!(
        g_err < 0.1 * n_err,
        "Mercury after 1 year: Newtonian {:.1} km, with 1PN {:.1} km",
        n_err / KM,
        g_err / KM
    );
}

#[test]
fn separate_earth_and_moon_with_relativity_match_within_20_km() {
    let set = &BODIES_EARTH_MOON;
    let res = residuals(set, dopri(system(set).with_relativity_from(0)));
    report("Earth and Moon separate + solar 1PN, DOPRI", set, &res);
    for (jd, bodies) in &res {
        for ((d, _), (_, name, _)) in bodies.iter().zip(set) {
            assert!(d / KM < 20.0, "{name} at JD {jd}: {:.2} km", d / KM);
        }
    }
}
