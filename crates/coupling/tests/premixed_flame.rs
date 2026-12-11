//! Freely propagating laminar premixed hydrogen–air flame, against
//! Cantera's FreeFlame on the same mechanism, thermo and transport data.
//! Model card: `docs/models/premixed-flame.md` (tolerances pre-registered
//! there).

use std::collections::HashMap;

use worldsim_chemistry::equilibrium::{equilibrate_hp, EquilibriumOptions};
use worldsim_chemistry::transport::MixtureAveraged;
use worldsim_chemistry::Mechanism;
use worldsim_coupling::flame::{FreeFlame, Refinement};

const P: f64 = 101_325.0;
const T_IN: f64 = 300.0;
const WIDTH: f64 = 0.03;

/// The Cantera fixture: `t_ad_hp`, the mechanism size, and one row
/// (ratio, slope, curve, S_L, points, T_end) per refinement level.
struct Reference {
    species: usize,
    reactions: usize,
    t_ad: f64,
    levels: Vec<[f64; 6]>,
}

fn reference() -> Reference {
    let text = include_str!("data/flame_cantera.txt");
    let mut kv: HashMap<&str, Vec<f64>> = HashMap::new();
    let mut levels = Vec::new();
    for line in text.lines().filter(|l| !l.starts_with('#')) {
        let w: Vec<&str> = line.split_whitespace().collect();
        match w[0] {
            "species" => {
                kv.insert("species", vec![w[1].parse().unwrap()]);
                kv.insert("reactions", vec![w[3].parse().unwrap()]);
            }
            "t_ad_hp" => {
                kv.insert("t_ad", vec![w[1].parse().unwrap()]);
            }
            "level" => {
                let v: Vec<f64> = w[1..].iter().map(|s| s.parse().unwrap()).collect();
                levels.push([v[0], v[1], v[2], v[3], v[4], v[5]]);
            }
            other => panic!("unknown fixture line {other}"),
        }
    }
    Reference {
        species: kv["species"][0] as usize,
        reactions: kv["reactions"][0] as usize,
        t_ad: kv["t_ad"][0],
        levels,
    }
}

fn hydrogen() -> Mechanism {
    Mechanism::gri30().restrict_to_elements(&["H", "O", "N", "AR"])
}

fn criteria(level: &[f64; 6]) -> Refinement {
    Refinement {
        ratio: level[0],
        slope: level[1],
        curve: level[2],
        max_points: 4000,
    }
}

fn stoichiometric(mech: &Mechanism) -> Vec<f64> {
    mech.mole_fractions(&[("H2", 2.0), ("O2", 1.0), ("N2", 3.76)])
}

/// Checks that hold on any converged solution: element fluxes constant
/// to round-off, enthalpy flux constant to the truncation error of the
/// non-conservative energy equation, outlet below and close to the
/// adiabatic equilibrium temperature.
fn check_conservation(mech: &Mechanism, f: &FreeFlame, t_ad: f64, slope: f64) -> f64 {
    let n = f.grid().len();
    let (e0, h0) = f.conserved_fluxes(0);
    let mut worst_e = 0.0f64;
    let mut worst_h = 0.0f64;
    let t = f.temperature();
    // Sensible enthalpy of the fresh mixture heated to T_ad, carried by
    // ṁ: the scale of the energy equation's terms.
    let (t_in, y_in) = f.inlet();
    let scale = f.mass_flux() * (mech.enthalpy_mass(t_ad, y_in) - mech.enthalpy_mass(t_in, y_in));
    for j in 0..n - 1 {
        let (e, h) = f.conserved_fluxes(j);
        for (a, b) in e.iter().zip(&e0) {
            if b.abs() > 0.0 {
                worst_e = worst_e.max(((a - b) / b).abs());
            }
        }
        worst_h = worst_h.max((h - h0).abs() / scale);
    }
    eprintln!("element flux drift {worst_e:.2e}, enthalpy flux drift {worst_h:.2e} of ṁ c_p ΔT");
    assert!(worst_e < 1e-10, "element fluxes drift {worst_e:e}");
    // First-order upwind convection: the truncation error is bounded by the
    // largest fractional change across one interval, which the refinement
    // criterion caps at `slope`.
    assert!(worst_h < slope, "enthalpy flux drifts {worst_h:e}");
    let t_end = t[n - 1];
    assert!(
        t_end < t_ad && t_end > 0.99 * t_ad,
        "T_end {t_end} vs T_ad {t_ad}"
    );
    worst_h
}

#[test]
fn adiabatic_temperature_matches_cantera() {
    let r = reference();
    let mech = hydrogen();
    assert_eq!(
        (mech.n_species(), mech.reactions.len()),
        (r.species, r.reactions)
    );
    let eq = equilibrate_hp(
        &mech,
        T_IN,
        P,
        &stoichiometric(&mech),
        &EquilibriumOptions::default(),
    )
    .unwrap();
    let rel = (eq.temperature - r.t_ad).abs() / r.t_ad;
    eprintln!(
        "T_ad engine {} Cantera {} rel {rel:.1e}",
        eq.temperature, r.t_ad
    );
    assert!(rel < 1e-4);
}

#[test]
fn hydrogen_air_burning_velocity_matches_cantera() {
    let r = reference();
    let mech = hydrogen();
    let x = stoichiometric(&mech);
    let tr = MixtureAveraged::gri30(&mech).unwrap();
    let mut f = FreeFlame::new(&mech, tr, P, T_IN, &x, WIDTH, 20).unwrap();
    // Pre-registered: 2% on the coarse grid, 1% on the standard grid.
    for (level, tol) in r.levels.iter().take(2).zip([0.02, 0.01]) {
        f.solve(&criteria(level)).unwrap();
        let s = f.burning_velocity();
        let rel = (s - level[3]) / level[3];
        eprintln!(
            "slope {} curve {}: S_L {s:.5} m/s on {} points, Cantera {:.5} on {} ({:+.2}%)",
            level[1],
            level[2],
            f.grid().len(),
            level[3],
            level[4],
            100.0 * rel
        );
        assert!(rel.abs() < tol, "S_L {s} vs {}", level[3]);
    }
    check_conservation(&mech, &f, r.t_ad, r.levels[1][1]);
}

/// The finest level (about 600 points, a minute in release mode):
/// pre-registered 0.5%, and the gap to Cantera must shrink with the grid,
/// since both discretisations converge to the same continuum flame.
#[test]
#[ignore]
fn burning_velocity_gap_shrinks_with_refinement() {
    let r = reference();
    let mech = hydrogen();
    let x = stoichiometric(&mech);
    let tr = MixtureAveraged::gri30(&mech).unwrap();
    let mut f = FreeFlame::new(&mech, tr, P, T_IN, &x, WIDTH, 20).unwrap();
    let mut gaps = Vec::new();
    let mut drifts = Vec::new();
    for level in &r.levels {
        f.solve(&criteria(level)).unwrap();
        drifts.push(check_conservation(&mech, &f, r.t_ad, level[1]));
        let gap = (f.burning_velocity() - level[3]) / level[3];
        eprintln!(
            "{} points: S_L {:.5}, gap {:+.3}%",
            f.grid().len(),
            f.burning_velocity(),
            100.0 * gap
        );
        gaps.push(gap.abs());
    }
    assert!(gaps.windows(2).all(|w| w[1] < w[0]), "gaps {gaps:?}");
    assert!(*gaps.last().unwrap() < 0.005);
    assert!(drifts.windows(2).all(|w| w[1] < w[0]), "drifts {drifts:?}");
}
