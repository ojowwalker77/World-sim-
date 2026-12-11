//! Ignition verification: adiabatic ignition delays at constant pressure
//! and constant volume against Cantera (CVODES, same data), and the
//! conservation laws, end state and convergence order of the reactor.

mod common;
use worldsim_chemistry::equilibrium::{equilibrate_hp, EquilibriumOptions};
use worldsim_chemistry::reactor::{ignition_delay, Reactor};
use worldsim_chemistry::{GasState, Mechanism};
use worldsim_integrate::Tolerance;
use worldsim_units::prelude::*;
use worldsim_units::si::{pressure::pascal, thermodynamic_temperature::kelvin};

fn mechanism(name: &str) -> Mechanism {
    let gri = Mechanism::gri30();
    match name {
        "HOAr" => gri.restrict_to_elements(&["H", "O", "Ar"]),
        "HON" => gri.restrict_to_elements(&["H", "O", "N", "Ar"]),
        "GRI30" => gri,
        _ => unreachable!(),
    }
}

fn gas(t: f64, p: f64, x: &[f64]) -> GasState {
    GasState {
        temperature: ThermodynamicTemperature::new::<kelvin>(t),
        pressure: Pressure::new::<pascal>(p),
        mole_fractions: x.to_vec(),
    }
}

const TOL: Tolerance = Tolerance {
    atol: 1e-15,
    rtol: 1e-8,
};

#[test]
fn ignition_delays_match_cantera() {
    for rec in common::records(include_str!("data/ignition_cantera.txt"), "case") {
        let m = mechanism(&rec.header[0]);
        let kind = rec.header[1].as_str();
        let (t0, p) = (rec.header_f64(2), rec.header_f64(3));
        let g = gas(t0, p, rec.row("X0"));
        let reactor = match kind {
            "CP" => Reactor::constant_pressure(&m, &g),
            "CV" => Reactor::constant_volume(&m, &g),
            _ => unreachable!(),
        };
        let tau_ref = rec.row("tau")[0];
        let run = ignition_delay(&reactor, &g, 400.0, 2.0 * tau_ref, TOL).unwrap();
        let tau = run.delay.expect("ignites");
        let rel = (tau - tau_ref).abs() / tau_ref;
        eprintln!(
            "{} {kind} T0={t0} p={p}: tau {tau:e} s vs Cantera {tau_ref:e} s (rel {rel:.1e}), {:?}",
            rec.header[0], run.stats.steps
        );
        assert!(rel < 1e-5, "{}: tau {tau} vs {tau_ref}", rec.header[0]);
    }
}

#[test]
fn reactor_conserves_elements_and_enthalpy_and_reaches_equilibrium() {
    let m = mechanism("HOAr");
    let x0 = m.mole_fractions(&[("H2", 2.0), ("O2", 1.0), ("AR", 7.0)]);
    let (t0, p) = (1200.0, 101_325.0);
    let g = gas(t0, p, &x0);
    let reactor = Reactor::constant_pressure(&m, &g);
    let y0 = reactor.state(&g);
    // Run to 1 s, thousands of ignition delays: the end state is the
    // adiabatic, isobaric equilibrium.
    let run = ignition_delay(&reactor, &g, 400.0, 1.0, TOL).unwrap();
    let y1 = &run.final_state;

    // Elements: Σₖ aᵢₖ Yₖ/Wₖ per unit mass is constant.
    let a = m.element_matrix();
    for row in &a {
        let e = |y: &[f64]| -> f64 {
            row.iter()
                .zip(&y[1..])
                .zip(&m.species)
                .map(|((a, y), s)| a * y / s.molar_mass)
                .sum()
        };
        let (e0, e1) = (e(&y0), e(y1));
        assert!((e1 - e0).abs() < 1e-12 * e0, "element drift {e0} -> {e1}");
    }
    // Mass: Σ Y = 1.
    assert!((y1[1..].iter().sum::<f64>() - 1.0).abs() < 1e-12);
    // Enthalpy (constant p, adiabatic) is conserved to the integration
    // tolerance.
    let h0 = m.enthalpy_mass(y0[0], &y0[1..]);
    let h1 = m.enthalpy_mass(y1[0], &y1[1..]);
    let cp = m.cp_mass(y1[0], &y1[1..]);
    assert!(
        ((h1 - h0) / cp).abs() < 1e-4,
        "enthalpy drift {} K",
        (h1 - h0) / cp
    );

    // The kinetic end state is the Gibbs-minimum HP equilibrium.
    let eq = equilibrate_hp(&m, t0, p, &x0, &EquilibriumOptions::default()).unwrap();
    assert!(
        (y1[0] - eq.temperature).abs() < 1e-4,
        "T {} vs equilibrium {}",
        y1[0],
        eq.temperature
    );
    let x1 = m.y_to_x(&y1[1..]);
    for (k, s) in m.species.iter().enumerate() {
        let (a, b) = (x1[k], eq.mole_fractions[k]);
        if b > 1e-10 {
            assert!(
                (a - b).abs() < 1e-6 * b,
                "{}: kinetics {a:e} vs equilibrium {b:e}",
                s.name
            );
        }
    }
}

#[test]
fn reactor_integration_converges_at_fourth_order() {
    // Fixed-step RODAS on the H₂/O₂/Ar reactor through the induction
    // period, against a tightly toleranced adaptive solution.
    use worldsim_integrate::Rodas4;
    let m = mechanism("HOAr");
    let x0 = m.mole_fractions(&[("H2", 2.0), ("O2", 1.0), ("AR", 7.0)]);
    let g = gas(1200.0, 101_325.0, &x0);
    let reactor = Reactor::constant_pressure(&m, &g);
    let t_end = 6e-5; // ignition at 7.0e-5 s: radicals grow by ~10⁶ here.
    let mut reference = reactor.state(&g);
    Rodas4::new()
        .integrate(
            &reactor,
            0.0,
            &mut reference,
            t_end,
            Tolerance {
                atol: 1e-20,
                rtol: 1e-12,
            },
            None,
        )
        .unwrap();
    let oh = 1 + m.species_index("OH").unwrap();
    let mut steps = Vec::new();
    let mut errors = Vec::new();
    for n in [200, 400, 800, 1600] {
        let h = t_end / n as f64;
        let mut y = reactor.state(&g);
        let mut rodas = Rodas4::new();
        for i in 0..n {
            rodas.step_fixed(&reactor, i as f64 * h, &mut y, h);
        }
        steps.push(h);
        errors.push((y[oh] - reference[oh]).abs() / reference[oh]);
    }
    eprintln!("steps {steps:?} errors {errors:?}");
    worldsim_verify::assert_order("RODAS on H2/O2 reactor", &steps, &errors, 4.0, 0.5);
}

#[test]
fn constant_volume_reactor_conserves_internal_energy_and_density() {
    let m = mechanism("HOAr");
    let x0 = m.mole_fractions(&[("H2", 2.0), ("O2", 1.0), ("AR", 7.0)]);
    let g = gas(1200.0, 101_325.0, &x0);
    let reactor = Reactor::constant_volume(&m, &g);
    let y0 = reactor.state(&g);
    let run = ignition_delay(&reactor, &g, 400.0, 1e-3, TOL).unwrap();
    let y1 = &run.final_state;
    let r = worldsim_chemistry::thermo::gas_constant();
    // u = h − RT/W̄ per unit mass.
    let u = |y: &[f64]| m.enthalpy_mass(y[0], &y[1..]) - r * y[0] / m.mean_molar_mass_y(&y[1..]);
    let cv = m.cp_mass(y1[0], &y1[1..]) - r / m.mean_molar_mass_y(&y1[1..]);
    assert!(
        ((u(y1) - u(&y0)) / cv).abs() < 1e-4,
        "u drift {} K",
        (u(y1) - u(&y0)) / cv
    );
    // It burnt, and in a rigid closed vessel the pressure rises with T.
    let (_, p1) = reactor.density_pressure(y1);
    assert!(y1[0] > 2500.0 && p1 > 2.0 * 101_325.0, "T {} p {p1}", y1[0]);
}
