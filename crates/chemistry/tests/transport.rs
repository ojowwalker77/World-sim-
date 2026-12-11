//! Mixture-averaged transport properties against Cantera 3.2 (same
//! GRI-Mech 3.0 data, independent implementation: Cantera evaluates
//! polynomial fits of the kinetic theory, the engine evaluates it
//! directly). Tolerances from `docs/models/gas-transport.md`.

use worldsim_chemistry::transport::{parse_transport, MixtureAveraged, GRI30_TRANSPORT};
use worldsim_chemistry::Mechanism;

const P: f64 = 101_325.0;
const FIXTURE: &str = include_str!("data/transport_cantera.txt");

fn rel(a: f64, b: f64) -> f64 {
    (a / b - 1.0).abs()
}

fn setup() -> (Mechanism, MixtureAveraged) {
    let gri = Mechanism::gri30();
    let tr = MixtureAveraged::gri30(&gri).unwrap();
    (gri, tr)
}

#[test]
fn transport_file_parses_and_covers_gri30() {
    let data = parse_transport(GRI30_TRANSPORT).unwrap();
    assert_eq!(data.len(), 110);
    let h2o = &data.iter().find(|(n, _)| n == "H2O").unwrap().1;
    assert!((h2o.well_depth / 1.380_649e-23 - 572.4).abs() < 1e-9);
    assert!((h2o.diameter - 2.605e-10).abs() < 1e-22);
    // 1.844 D in C m.
    assert!((h2o.dipole - 1.844 * 3.335_640_951_981_52e-30).abs() < 1e-40);
    let (gri, _) = setup();
    assert!(MixtureAveraged::gri30(&gri).is_ok());
}

#[test]
fn pure_species_match_cantera() {
    let (gri, tr) = setup();
    let (mut worst_v, mut worst_c): (f64, f64) = (0.0, 0.0);
    for line in FIXTURE.lines().filter(|l| l.starts_with("pure ")) {
        let f: Vec<&str> = line.split_whitespace().collect();
        let k = gri.species_index(f[1]).unwrap();
        let t: f64 = f[2].parse().unwrap();
        let (v, c): (f64, f64) = (f[3].parse().unwrap(), f[4].parse().unwrap());
        let ev = rel(tr.species_viscosities(t)[k], v);
        // Cantera's "pure" gas carries the other species at 1e-20.
        let mut x = vec![0.0; gri.n_species()];
        x[k] = 1.0;
        let ec = rel(tr.conductivity(t, &x), c);
        assert!(ev < 5e-3, "{} {t} K viscosity {ev}", f[1]);
        assert!(ec < 1e-2, "{} {t} K conductivity {ec}", f[1]);
        worst_v = worst_v.max(ev);
        worst_c = worst_c.max(ec);
    }
    eprintln!("pure species: worst viscosity {worst_v:.2e}, conductivity {worst_c:.2e}");
}

#[test]
fn binary_diffusion_matches_cantera() {
    let (gri, tr) = setup();
    let n = gri.n_species();
    let mut worst: f64 = 0.0;
    for line in FIXTURE.lines().filter(|l| l.starts_with("binary ")) {
        let f: Vec<&str> = line.split_whitespace().collect();
        let (a, b) = (
            gri.species_index(f[1]).unwrap(),
            gri.species_index(f[2]).unwrap(),
        );
        let t: f64 = f[3].parse().unwrap();
        let d: f64 = f[4].parse().unwrap();
        let e = rel(tr.binary_diffusion(t, P)[a * n + b], d);
        assert!(e < 5e-3, "{}-{} {t} K: {e}", f[1], f[2]);
        worst = worst.max(e);
    }
    eprintln!("binary diffusion: worst {worst:.2e}");
}

#[test]
fn mixtures_match_cantera() {
    let (_, tr) = setup();
    let lines: Vec<&str> = FIXTURE.lines().collect();
    let nums = |l: &str| -> Vec<f64> {
        l.split_whitespace()
            .skip(1)
            .map(|v| v.parse().unwrap())
            .collect()
    };
    let mut i = 0;
    let mut cases = 0;
    while i < lines.len() {
        if !lines[i].starts_with("mix ") {
            i += 1;
            continue;
        }
        let h: Vec<&str> = lines[i].split_whitespace().collect();
        let t: f64 = h[2].parse().unwrap();
        let x = nums(lines[i + 1]);
        let props = nums(lines[i + 2]);
        let dmix = nums(lines[i + 3]);
        let ev = rel(tr.viscosity(t, &x), props[0]);
        let ec = rel(tr.conductivity(t, &x), props[1]);
        let d = tr.mixture_diffusion(t, P, &x);
        // Diffusion of every species present above 1e-6, and of trace
        // species too (their D_km is still defined).
        let ed = d
            .iter()
            .zip(&dmix)
            .map(|(a, b)| rel(*a, *b))
            .fold(0.0, f64::max);
        eprintln!(
            "{} {t:.1} K: viscosity {ev:.2e}, conductivity {ec:.2e}, worst D_km {ed:.2e}",
            h[1]
        );
        assert!(ev < 5e-3 && ec < 1e-2 && ed < 5e-3, "{}", h[1]);
        cases += 1;
        i += 4;
    }
    assert_eq!(cases, 5);
}

/// Against reference correlations of measured data (via CoolProp 8.1):
/// how good the kinetic theory with the GRI-Mech 3.0 parameters is for real
/// gases at 1 atm. Steam is reported, not asserted: its thermal
/// conductivity comes out 20–37 % high (known limitation, model card).
#[test]
fn dilute_gases_match_measured_reference_correlations() {
    let (gri, tr) = setup();
    for line in include_str!("data/transport_coolprop.txt")
        .lines()
        .filter(|l| !l.starts_with('#'))
    {
        let f: Vec<&str> = line.split_whitespace().collect();
        let k = gri.species_index(f[0]).unwrap();
        let t: f64 = f[1].parse().unwrap();
        let (v, c): (f64, f64) = (f[2].parse().unwrap(), f[3].parse().unwrap());
        let mut x = vec![0.0; gri.n_species()];
        x[k] = 1.0;
        let ev = tr.species_viscosities(t)[k] / v - 1.0;
        let ec = tr.conductivity(t, &x) / c - 1.0;
        eprintln!("{} {t} K: viscosity {ev:+.3}, conductivity {ec:+.3}", f[0]);
        if f[0] != "H2O" {
            assert!(ev.abs() < 0.06, "{} {t}: viscosity {ev}", f[0]);
            assert!(ec.abs() < 0.08, "{} {t}: conductivity {ec}", f[0]);
        }
    }
}
