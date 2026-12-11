//! Melting ice from below: a sheet of ice Ih at −10 °C on a plate held at
//! +4 °C, at 101 325 Pa. Heat conduction coupled to the ice–water phase
//! equilibrium of IAPWS-06 and IAPWS-95 through the enthalpy.
//!
//! The wall temperature is chosen so the 1-D conduction model is the real
//! physics: between 0 °C and the density maximum near 4 °C, warmer water
//! is denser (checked below with IAPWS-95), so the melt layer heated from
//! below is stably stratified and does not convect.
//!
//! Reference: the two-phase Neumann solution, written in the mass
//! coordinate where it is exact despite the 9 % density change on melting.
//! Model card: docs/models/stefan-melting.md.

use worldsim_coupling::analytic::{NeumannMelting, NeumannPhase};
use worldsim_coupling::budget::Budget;
use worldsim_coupling::phase_change::{
    ConstantProperties, EnthalpyColumn, IceWater, PhaseChangeMaterial,
};
use worldsim_units::prelude::*;
use worldsim_units::si::pressure::pascal;
use worldsim_verify::assert_order;

const T_WALL: f64 = 277.15;
const T_ICE: f64 = 263.15;
const T0: f64 = 3600.0;
const T1: f64 = 6.0 * 3600.0;

fn water() -> IceWater {
    IceWater::new(Pressure::new::<pascal>(101_325.0)).unwrap()
}

fn neumann(p: &ConstantProperties) -> NeumannMelting {
    NeumannMelting::new(
        NeumannPhase {
            k: p.rho_liquid * p.k_liquid,
            c: p.c_liquid,
        },
        NeumannPhase {
            k: p.rho_solid * p.k_solid,
            c: p.c_solid,
        },
        p.latent,
        T_WALL,
        p.t_melt,
        T_ICE,
    )
}

/// Cell masses (kg m⁻²) of the base grid: uniform 2 kg m⁻² up to
/// 60 kg m⁻² (the melt front reaches ~15 kg m⁻² by T1), then growing by
/// 5 % per cell to 2000 kg m⁻² (≈ 2.2 m of ice; the thermal disturbance
/// reaches ~150 kg m⁻²). Refinement level k splits every cell into 2ᵏ.
fn masses(level: u32) -> Vec<f64> {
    let mut base = Vec::new();
    let mut m = 0.0;
    while m < 60.0 - 1e-9 {
        base.push(2.0);
        m += 2.0;
    }
    let mut w = 2.0;
    while m < 2000.0 {
        w *= 1.05;
        base.push(w);
        m += w;
    }
    let parts = 2usize.pow(level);
    base.iter()
        .flat_map(|&b| std::iter::repeat(b / parts as f64).take(parts))
        .collect()
}

/// A column initialised from the exact solution at T0.
fn column<M: PhaseChangeMaterial>(
    material: M,
    exact: &NeumannMelting,
    level: u32,
) -> EnthalpyColumn<M> {
    let mass = masses(level);
    let tm = material.melting_temperature();
    let front = exact.front(T0);
    let mut h = Vec::with_capacity(mass.len());
    let mut left = 0.0;
    for &mi in &mass {
        let right = left + mi;
        let centre = left + 0.5 * mi;
        let hi = if right <= front {
            material.liquid_enthalpy(exact.temperature(centre, T0))
        } else if left >= front {
            material.solid_enthalpy(exact.temperature(centre, T0))
        } else {
            let phi = (front - left) / mi;
            phi * material.liquid_enthalpy(tm) + (1.0 - phi) * material.solid_enthalpy(tm)
        };
        h.push(hi);
        left = right;
    }
    EnthalpyColumn::new(material, mass, h)
}

/// Runs to T1 with the wall at T_WALL; returns the largest energy
/// imbalance seen, relative to the column's enthalpy inventory (whose
/// zero is the IAPWS reference state, the liquid triple point).
fn run<M: PhaseChangeMaterial>(c: &mut EnthalpyColumn<M>) -> f64 {
    let dt_max = 0.9 * c.stable_time_step(T_WALL);
    let n = ((T1 - T0) / dt_max).ceil() as usize;
    let dt = (T1 - T0) / n as f64;
    let mut budget = Budget::new("enthalpy", c.enthalpy());
    let mut worst: f64 = 0.0;
    for k in 0..n {
        budget.add_external(c.step(dt, T_WALL));
        if k % 64 == 0 || k == n - 1 {
            worst = worst.max(budget.relative_imbalance(c.enthalpy()).abs());
        }
    }
    worst
}

#[test]
fn melt_layer_is_stably_stratified() {
    let w = water();
    let tm = w.melting_temperature();
    let mut last = w.liquid_density(tm);
    for k in 1..=40 {
        let t = tm + (T_WALL - tm) * k as f64 / 40.0;
        let rho = w.liquid_density(t);
        assert!(rho > last, "density must rise with T up to the wall: {t} K");
        last = rho;
    }
}

#[test]
fn linearised_ice_matches_neumann_and_converges() {
    let props = ConstantProperties::linearised(&water());
    let exact = neumann(&props);
    let levels = [0u32, 1, 2, 3];
    let mut front_err = Vec::new();
    let mut temp_err = Vec::new();
    for &level in &levels {
        let mut c = column(props, &exact, level);
        let imbalance = run(&mut c);
        assert!(
            imbalance < 1e-12,
            "level {level}: energy imbalance {imbalance}"
        );
        front_err.push((c.melted_mass() - exact.front(T1)).abs());
        let e = c
            .centres()
            .iter()
            .enumerate()
            .map(|(i, &m)| (c.state(i).temperature - exact.temperature(m, T1)).abs())
            .fold(0.0, f64::max);
        temp_err.push(e);
    }
    let h: Vec<f64> = levels.iter().map(|&l| 2.0 / 2f64.powi(l as i32)).collect();
    assert_order("enthalpy method melt front", &h, &front_err, 1.0, 0.3);
    // Pre-registered in the model card: finest grid (0.25 kg m⁻², about
    // 0.27 mm of ice) within 0.5 % of the exact melt and 0.01 K.
    assert!(front_err[3] / exact.front(T1) < 5e-3, "{front_err:?}");
    assert!(temp_err[3] < 1e-2, "{temp_err:?}");
}

/// The same problem with the full equations of state: c_p, ρ and k of ice
/// varying with temperature (IAPWS-06, 612/T) and liquid c_p and ρ from
/// IAPWS-95. The pre-registered expectation (model card): melt within 2 %
/// of the same grid's linearised-material result (the grid's own error,
/// 2.2 % at this coarse grid, is measured by the test above), because the properties that set the
/// melt rate (liquid c_p, ρ, k between 0 and 4 °C) vary by < 0.2 %, and
/// the ice properties (which vary by ~5 % over −10 to 0 °C) enter only
/// through the small heat flow into the ice.
#[test]
fn full_iapws_ice_melts_like_neumann() {
    let w = water();
    let exact = neumann(&ConstantProperties::linearised(&w));
    let mut c = column(w, &exact, 0);
    let imbalance = run(&mut c);
    assert!(imbalance < 1e-12, "energy imbalance {imbalance}");
    let mut lin = column(ConstantProperties::linearised(&w), &exact, 0);
    run(&mut lin);
    let rel = (c.melted_mass() - lin.melted_mass()) / lin.melted_mass();
    eprintln!(
        "full IAPWS melt {} vs linearised {} ({rel}); exact {}",
        c.melted_mass(),
        lin.melted_mass(),
        exact.front(T1)
    );
    assert!(rel.abs() < 0.02, "{rel}");
    // The column shrinks: 1 kg of ice (1.0909 L) becomes 1.0002 L of water.
    let ice_volume = c.masses().iter().sum::<f64>() / w.solid_density(T_ICE);
    assert!(c.thickness() < ice_volume);
}
