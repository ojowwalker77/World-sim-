//! Equilibrium verification: against Cantera's Gibbs minimiser on the same
//! data, and against the defining properties of the equilibrium state
//! (element conservation, μⱼ = Σᵢ aᵢⱼ λᵢ, a true minimum of G, and detailed
//! balance of every reversible reaction).

mod common;
use worldsim_chemistry::equilibrium::{equilibrate_hp, equilibrate_tp, EquilibriumOptions};
use worldsim_chemistry::thermo::gas_constant;
use worldsim_chemistry::Mechanism;

fn check_against(mech: &Mechanism, fixture: &str) {
    let opts = EquilibriumOptions::default();
    for rec in common::records(fixture, "case") {
        let mode = rec.header[0].as_str();
        let t0 = rec.header_f64(1);
        let p = rec.header_f64(2);
        let x0 = rec.row("X0");
        let eq = match mode {
            "TP" => equilibrate_tp(mech, t0, p, x0, &opts).unwrap(),
            "HP" => equilibrate_hp(mech, t0, p, x0, &opts).unwrap(),
            _ => unreachable!(),
        };
        let t_ref = rec.row("T")[0];
        // Cantera's own solvers agree with each other to ~10⁻¹⁰ in T.
        assert!(
            (eq.temperature - t_ref).abs() < 1e-8 * t_ref,
            "{mode} {t0} K: T {} vs Cantera {t_ref}",
            eq.temperature
        );
        let x_ref = rec.row("X");
        for (k, s) in mech.species.iter().enumerate() {
            let (a, b) = (eq.mole_fractions[k], x_ref[k]);
            // Relative agreement for every species above 10⁻¹⁵; below that,
            // Cantera's convergence criteria no longer resolve the value.
            let ok = if b > 1e-15 {
                (a - b).abs() <= 1e-7 * b
            } else {
                (a - b).abs() <= 1e-15
            };
            assert!(
                ok,
                "{mode} {t0} K {p} Pa: x[{}] = {a:e}, Cantera {b:e}",
                s.name
            );
        }
    }
}

#[test]
fn hydrogen_oxygen_nitrogen_matches_cantera() {
    let m = Mechanism::gri30().restrict_to_elements(&["H", "O", "N", "Ar"]);
    check_against(&m, include_str!("data/equilibrium_hon_cantera.txt"));
}

#[test]
fn methane_air_full_gri30_matches_cantera() {
    let m = Mechanism::gri30();
    check_against(&m, include_str!("data/equilibrium_gri30_cantera.txt"));
}

#[test]
fn equilibrium_state_satisfies_its_defining_conditions() {
    let m = Mechanism::gri30();
    let x0 = m.mole_fractions(&[("CH4", 1.0), ("O2", 2.0), ("N2", 7.52)]);
    let p = 101_325.0;
    let eq = equilibrate_tp(&m, 2200.0, p, &x0, &EquilibriumOptions::default()).unwrap();
    let t = eq.temperature;
    let rt = gas_constant() * t;
    let a = m.element_matrix();

    // 1. Element conservation: b = Σ aᵢⱼ nⱼ equals b° of the initial mixture.
    for row in &a {
        let b0: f64 = row.iter().zip(&x0).map(|(a, x)| a * x).sum();
        let b: f64 = row
            .iter()
            .zip(&eq.mole_fractions)
            .map(|(a, x)| a * x * eq.moles_per_initial_mole)
            .sum();
        assert!((b - b0).abs() <= 1e-13 * b0.max(1.0), "{b} vs {b0}");
    }

    // 2. μⱼ = Σᵢ aᵢⱼ λᵢ for every species present.
    let p0 = m.reference_pressure;
    let mu =
        |x: &[f64], j: usize| -> f64 { rt * (m.species[j].thermo.g_rt(t) + (x[j] * p / p0).ln()) };
    for j in 0..m.n_species() {
        if eq.mole_fractions[j] == 0.0 {
            continue;
        }
        let lam: f64 = (0..m.elements.len())
            .filter(|&i| a[i][j] != 0.0)
            .map(|i| a[i][j] * eq.element_potentials[i])
            .sum();
        let mu_j = mu(&eq.mole_fractions, j);
        assert!(
            (mu_j - lam).abs() < 1e-8 * rt,
            "{}: μ {mu_j} vs Σaλ {lam}",
            m.species[j].name
        );
    }

    // 3. A minimum: moving along any reaction direction (which conserves
    // elements) by ±ε increases G = Σ nⱼ μⱼ.
    let gibbs = |n: &[f64]| -> f64 {
        let tot: f64 = n.iter().sum();
        n.iter()
            .enumerate()
            .filter(|(_, v)| **v > 0.0)
            .map(|(j, v)| v * mu(&n.iter().map(|x| x / tot).collect::<Vec<_>>(), j))
            .sum()
    };
    let n_eq: Vec<f64> = eq
        .mole_fractions
        .iter()
        .map(|x| x * eq.moles_per_initial_mole)
        .collect();
    let g_eq = gibbs(&n_eq);
    let mut tested = 0;
    for r in m.reactions.iter() {
        let mut dir = vec![0.0; m.n_species()];
        for &(k, nu) in &r.reactants {
            dir[k] -= nu;
        }
        for &(k, nu) in &r.products {
            dir[k] += nu;
        }
        // Step small relative to the scarcest participant.
        let scale = dir
            .iter()
            .zip(&n_eq)
            .filter(|(d, _)| **d != 0.0)
            .fold(f64::INFINITY, |s, (_, n)| s.min(*n));
        if scale < 1e-6 {
            continue;
        }
        for sign in [1.0, -1.0] {
            let eps = 1e-3 * scale * sign;
            let n: Vec<f64> = n_eq.iter().zip(&dir).map(|(n, d)| n + eps * d).collect();
            assert!(gibbs(&n) > g_eq, "G decreased along {}", r.equation);
        }
        tested += 1;
    }
    assert!(tested >= 10, "only {tested} directions tested");
}

#[test]
fn kinetics_is_in_detailed_balance_at_equilibrium() {
    // Kinetics and equilibrium share the thermochemistry, so at the Gibbs
    // minimum every reversible reaction has zero net rate: q = q_f − q_r ≈ 0.
    let m = Mechanism::gri30();
    let x0 = m.mole_fractions(&[("CH4", 1.0), ("O2", 2.0), ("N2", 7.52)]);
    let p = 101_325.0;
    let eq = equilibrate_hp(&m, 300.0, p, &x0, &EquilibriumOptions::default()).unwrap();
    let c = m.concentrations_x(eq.temperature, p, &eq.mole_fractions);
    let (qf, qr, _) = m.rates_of_progress(eq.temperature, &c);
    for (i, r) in m.reactions.iter().enumerate() {
        if !r.reversible || qf[i] < 1e-200 {
            continue;
        }
        let rel = (qf[i] - qr[i]).abs() / qf[i];
        assert!(
            rel < 1e-8,
            "{}: q_f {} q_r {} (rel {rel:e})",
            r.equation,
            qf[i],
            qr[i]
        );
    }
}

#[test]
fn tp_outside_data_range_is_an_error() {
    let m = Mechanism::gri30().restrict_to_elements(&["H", "O"]);
    let x0 = m.mole_fractions(&[("H2", 2.0), ("O2", 1.0)]);
    assert!(equilibrate_tp(&m, 5000.0, 1e5, &x0, &EquilibriumOptions::default()).is_err());
}

/// Published NASA CEA results: O. A. Marzouk, "Adiabatic Flame
/// Temperatures for Oxy-Methane, Oxy-Hydrogen, Air-Methane, and
/// Air-Hydrogen Stoichiometric Combustion using the NASA CEARUN Tool,
/// GRI-Mech 3.0 Reaction Mechanism, and Cantera Python Package", Eng.
/// Technol. Appl. Sci. Res. 13 (2023), doi:10.48084/etasr.6132, Tables VII
/// and VIII: stoichiometric fuel–air at 298.15 K and 1 atm, CEARUN air
/// (mole %: N₂ 78.0840, O₂ 20.9476, Ar 0.9365, CO₂ 0.0319), equilibrium
/// adiabatic flame temperature 2378.62 K (H₂) and 2224.25 K (CH₄).
///
/// CEA uses the NASA Glenn thermodynamic database (McBride, Zehe & Gordon,
/// NASA/TP-2002-211556), not the GRI-Mech 3.0 fits, so the two agree only
/// to the accuracy of the data: the GRI water fit lies up to 1 % above
/// JANAF in c_p at flame temperatures (see tests/thermo.rs). Measured
/// differences are +1.9 K (H₂) and +1.0 K (CH₄); the bound is 3 K.
#[test]
fn adiabatic_flame_temperatures_match_nasa_cea() {
    let m = Mechanism::gri30();
    let o2 = 20.9476;
    let air = [("N2", 78.084), ("O2", o2), ("AR", 0.9365), ("CO2", 0.0319)];
    for (fuel, per_o2, t_cea) in [("H2", 2.0, 2378.62), ("CH4", 0.5, 2224.25)] {
        let mut amounts = air.to_vec();
        amounts.push((fuel, per_o2 * o2));
        let x0 = m.mole_fractions(&amounts);
        let eq =
            equilibrate_hp(&m, 298.15, 101_325.0, &x0, &EquilibriumOptions::default()).unwrap();
        assert!(
            (eq.temperature - t_cea).abs() < 3.0,
            "{fuel}-air: {} K vs NASA CEA {t_cea} K",
            eq.temperature
        );
    }
}
