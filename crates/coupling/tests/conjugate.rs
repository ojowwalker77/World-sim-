//! Conjugate heat transfer between a glacier's base and its bedrock: ice
//! Ih (IAPWS-06 density and heat capacity, Carnahan et al. conductivity)
//! resting on α-quartz (Ogi et al. density, Birch & Clark conductivity ∥c,
//! NIST-JANAF heat capacity), brought into contact at different
//! temperatures. Reference: the exact solution for two semi-infinite
//! bodies in contact (Carslaw & Jaeger 1959). Model card:
//! docs/models/conjugate-heat-transfer.md.

use worldsim_coupling::analytic::ContactingBodies;
use worldsim_coupling::conduction::{ConductionMaterial, Slab};
use worldsim_coupling::interface::{Body, ConjugatePair, Coupling, OuterBoundary};
use worldsim_coupling::phase_change::ICE_CONDUCTIVITY_COEFFICIENT;
use worldsim_solids::materials::alpha_quartz;
use worldsim_thermo::ice::ice_ih;
use worldsim_units::prelude::*;
use worldsim_units::si::{
    mass_density::kilogram_per_cubic_meter, molar_mass::kilogram_per_mole, pressure::pascal,
    specific_heat_capacity::joule_per_kilogram_kelvin, thermal_conductivity::watt_per_meter_kelvin,
    thermodynamic_temperature::kelvin,
};
use worldsim_verify::assert_order;

/// NIST-JANAF table O-037, "Silicon Oxide, Quartz (SiO2)", O2Si1(cr),
/// revision June 1967: C°p = 44.589 J K⁻¹ mol⁻¹ at 298.15 K.
/// <https://janaf.nist.gov/tables/O-037.txt>
const QUARTZ_CP_MOLAR_298: f64 = 44.589;

fn quartz() -> ConductionMaterial {
    let q = alpha_quartz();
    let molar = q
        .molar_mass
        .expect("tabulated")
        .value
        .get::<kilogram_per_mole>();
    let (k_parallel, _) = q.conductivity.expect("tabulated");
    ConductionMaterial {
        conductivity: k_parallel.value.get::<watt_per_meter_kelvin>(),
        density: q.density.value.get::<kilogram_per_cubic_meter>(),
        specific_heat: QUARTZ_CP_MOLAR_298 / molar,
    }
}

/// Ice Ih at 101 325 Pa, properties at `t` (K).
fn ice(t: f64) -> ConductionMaterial {
    let s = ice_ih(
        ThermodynamicTemperature::new::<kelvin>(t),
        Pressure::new::<pascal>(101_325.0),
    )
    .unwrap();
    ConductionMaterial {
        conductivity: ICE_CONDUCTIVITY_COEFFICIENT / t,
        density: s.density().get::<kilogram_per_cubic_meter>(),
        specific_heat: s
            .isobaric_heat_capacity()
            .get::<joule_per_kilogram_kelvin>(),
    }
}

/// Bedrock at −5 °C below, ice at −20 °C above.
const T_ROCK: f64 = 268.15;
const T_ICE: f64 = 253.15;
/// Each body is 6 m thick: after one day the disturbance has reached
/// ~0.7 m in quartz; erfc(6/1.4) ≈ 1e-9, so both are semi-infinite.
const DEPTH: f64 = 6.0;
const T0: f64 = 3600.0;
const T1: f64 = 86_400.0;

fn exact() -> ContactingBodies {
    let (r, i) = (quartz(), ice(260.0));
    ContactingBodies {
        t_left: T_ROCK,
        t_right: T_ICE,
        kappa_left: r.diffusivity(),
        kappa_right: i.diffusivity(),
        e_left: r.effusivity(),
        e_right: i.effusivity(),
    }
}

/// The pair initialised from the exact solution at T0 (smooth data, so
/// the θ-method's design order shows), x = 0 at the contact.
fn pair(cells: usize, coupling: Coupling, theta: f64) -> ConjugatePair {
    let ex = exact();
    let rock = Slab::new(quartz(), DEPTH, cells, |x| ex.temperature(x - DEPTH, T0));
    let ice = Slab::new(ice(260.0), DEPTH, cells, |x| ex.temperature(x, T0));
    ConjugatePair::new(
        rock,
        ice,
        OuterBoundary::Insulated,
        OuterBoundary::Insulated,
        coupling,
        theta,
    )
}

fn run(p: &mut ConjugatePair, steps: usize) -> (f64, f64) {
    let dt = (T1 - T0) / steps as f64;
    let e0 = p.heat_content();
    let mut crossed = 0.0;
    let mut max_imbalance: f64 = 0.0;
    for _ in 0..steps {
        let r = p.step(dt);
        crossed += r.interface_heat;
        max_imbalance = max_imbalance.max((p.heat_content() - e0 - r.outer_heat).abs());
    }
    (crossed, max_imbalance / e0)
}

/// Max error against the exact solution over cells within 2 m of Γ.
fn max_error(p: &ConjugatePair) -> f64 {
    let ex = exact();
    let mut e: f64 = 0.0;
    for (x, t) in p.left().centres().iter().zip(p.left().temperatures()) {
        if DEPTH - x < 2.0 {
            e = e.max((t - ex.temperature(x - DEPTH, T1)).abs());
        }
    }
    for (x, t) in p.right().centres().iter().zip(p.right().temperatures()) {
        if *x < 2.0 {
            e = e.max((t - ex.temperature(*x, T1)).abs());
        }
    }
    e
}

#[test]
fn materials_are_physical() {
    let (r, i) = (quartz(), ice(260.0));
    assert!((r.specific_heat - 742.1).abs() < 0.5, "{}", r.specific_heat);
    assert!((r.conductivity - 10.19).abs() < 0.01, "{}", r.conductivity);
    assert!((i.density - 918.0).abs() < 2.0, "{}", i.density);
    let tc = exact().contact_temperature();
    // The contact stays frozen: no melting at the bed.
    assert!(tc < 273.15 && tc > T_ICE, "{tc}");
}

#[test]
fn monolithic_matches_exact_with_second_order() {
    let ns = [60, 120, 240, 480];
    let mut errors = Vec::new();
    for &n in &ns {
        let mut p = pair(n, Coupling::Monolithic, 0.5);
        run(&mut p, n);
        errors.push(max_error(&p));
    }
    let h: Vec<f64> = ns.iter().map(|&n| DEPTH / n as f64).collect();
    assert_order("monolithic CHT, CN", &h, &errors, 2.0, 0.15);
    assert!(errors[3] < 2e-3, "{errors:?}");
}

#[test]
fn iterated_coupling_reproduces_monolithic() {
    for dirichlet in [Body::Left, Body::Right] {
        let mut m = pair(240, Coupling::Monolithic, 0.5);
        let mut it = pair(
            240,
            Coupling::Iterated {
                dirichlet,
                tolerance: 1e-10,
                max_iterations: 10,
            },
            0.5,
        );
        let dt = (T1 - T0) / 240.0;
        let mut max_iters = 0;
        for _ in 0..240 {
            m.step(dt);
            let r = it.step(dt);
            max_iters = max_iters.max(r.iterations);
            assert!(r.interface_residual.abs() <= 1e-10);
        }
        // A scalar affine interface map: the secant update is exact after
        // two passes, so three passes confirm convergence.
        assert!(max_iters <= 3, "{dirichlet:?}: {max_iters} passes");
        let diff = m
            .left()
            .temperatures()
            .iter()
            .chain(m.right().temperatures())
            .zip(
                it.left()
                    .temperatures()
                    .iter()
                    .chain(it.right().temperatures()),
            )
            .map(|(a, b)| (a - b).abs())
            .fold(0.0, f64::max);
        assert!(diff < 1e-8, "{dirichlet:?}: {diff} K");
    }
}

#[test]
fn every_scheme_conserves_energy_exactly() {
    let schemes = [
        Coupling::Monolithic,
        Coupling::Staggered {
            dirichlet: Body::Right,
        },
        Coupling::Iterated {
            dirichlet: Body::Left,
            tolerance: 1e-6,
            max_iterations: 10,
        },
    ];
    for c in schemes {
        let mut p = pair(120, c, 0.5);
        let (_, imbalance) = run(&mut p, 500);
        assert!(imbalance < 1e-14, "{c:?}: relative imbalance {imbalance}");
    }
}

#[test]
fn heat_through_interface_matches_exact() {
    let mut p = pair(480, Coupling::Monolithic, 0.5);
    let (crossed, _) = run(&mut p, 480);
    let ex = exact();
    let want = ex.heat_transferred(T1) - ex.heat_transferred(T0);
    assert!(
        ((crossed - want) / want).abs() < 1e-3,
        "{crossed} vs {want}"
    );
    assert!((p.interface_temperature() - ex.contact_temperature()).abs() < 1e-3);
}

#[test]
fn staggered_coupling_error_is_first_order_in_time() {
    // Fixed fine grid; refine only the time step. The staggered scheme
    // lags the interface temperature by one step: O(Δt).
    let cells = 240;
    let steps = [40, 80, 160, 320];
    let mut errors = Vec::new();
    for &n in &steps {
        let mut m = pair(cells, Coupling::Monolithic, 1.0);
        let mut s = pair(
            cells,
            Coupling::Staggered {
                dirichlet: Body::Right,
            },
            1.0,
        );
        run(&mut m, n);
        run(&mut s, n);
        let d = m
            .left()
            .temperatures()
            .iter()
            .chain(m.right().temperatures())
            .zip(
                s.left()
                    .temperatures()
                    .iter()
                    .chain(s.right().temperatures()),
            )
            .map(|(a, b)| (a - b).abs())
            .fold(0.0, f64::max);
        errors.push(d);
    }
    let h: Vec<f64> = steps.iter().map(|&n| (T1 - T0) / n as f64).collect();
    assert_order("staggered coupling lag", &h, &errors, 1.0, 0.15);
}

/// Giles (NA report 95/12, §4.3): with implicit solvers on both sides and
/// large d = κΔt/Δx², the staggered Dirichlet–Neumann scheme is stable
/// when r = C_D Δx_D / (C_N Δx_N) < √(d_N / d_D) (D the body given the
/// temperature, N the body given the flux, C = ρc_p). Here d ≈ 18 (ice) and 72 (quartz).
/// Ice on quartz: giving the temperature to the ice satisfies it, giving
/// it to the quartz violates it, and the run shows exactly that.
#[test]
fn staggered_stability_follows_giles() {
    let (q, i) = (quartz(), ice(260.0));
    let cells = 600;
    let steps = 60;
    let dx = DEPTH / cells as f64;
    let dt = (T1 - T0) / steps as f64;
    let d = |m: ConductionMaterial| m.diffusivity() * dt / (dx * dx);
    assert!(d(i) > 10.0 && d(q) > 10.0);
    let r = |dm: ConductionMaterial, nm: ConductionMaterial| {
        dm.volumetric_heat_capacity() / nm.volumetric_heat_capacity()
    };
    let stable = |dm, nm| r(dm, nm) < (d(nm) / d(dm)).sqrt();
    assert!(stable(i, q), "criterion: ice as Dirichlet body is stable");
    assert!(
        !stable(q, i),
        "criterion: quartz as Dirichlet body is unstable"
    );

    let mut good = pair(
        cells,
        Coupling::Staggered {
            dirichlet: Body::Right,
        },
        1.0,
    );
    let mut bad = pair(
        cells,
        Coupling::Staggered {
            dirichlet: Body::Left,
        },
        1.0,
    );
    let (mut r_good, mut r_bad) = (0.0f64, Vec::new());
    for _ in 0..steps {
        r_good = r_good.max(good.step(dt).interface_residual.abs());
        r_bad.push(bad.step(dt).interface_residual.abs());
    }
    assert!(r_good < 0.5, "stable assignment: residual {r_good} K");
    assert!(max_error(&good) < 0.1, "{}", max_error(&good));
    // Unstable: the interface mismatch grows geometrically.
    // Unstable: the interface mismatch grows geometrically, by a factor
    // per step close to r √(d_D/d_N), the large-d amplification whose
    // crossing of 1 is Giles's bound.
    let growth = (r_bad[steps - 1] / r_bad[steps - 11]).powf(0.1);
    let predicted = r(q, i) * (d(q) / d(i)).sqrt();
    assert!(predicted > 2.0, "{predicted}");
    assert!(
        (growth / predicted - 1.0).abs() < 0.03,
        "growth {growth} per step vs predicted {predicted}"
    );
}
