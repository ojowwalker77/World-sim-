//! Conjugate natural convection in a square cavity with one thick
//! conducting vertical wall (Kaminski & Prakash 1986), and the exact energy
//! budget of the fluid–solid coupling. Model card:
//! `docs/models/conjugate-convection.md`.

use worldsim_coupling::budget::Budget;
use worldsim_coupling::conduction::ConductionMaterial;
use worldsim_coupling::conduction2d::ConductionBlock;
use worldsim_coupling::fluid_solid::{FluidSolidWall, SolidSide};
use worldsim_fluids::boussinesq::{Boussinesq, BoussinesqFluid, Side, Thermal};
use worldsim_units::prelude::*;
use worldsim_units::si::{
    acceleration::meter_per_second_squared,
    diffusion_coefficient::square_meter_per_second as d_m2s,
    kinematic_viscosity::square_meter_per_second as k_m2s, length::meter,
    temperature_coefficient::per_kelvin, thermodynamic_temperature::kelvin,
};

/// Mean temperature, K; the hot and cold faces are T0 ± ΔT/2 with ΔT = 1 K.
const T0: f64 = 300.0;
/// Prandtl number of the benchmark (Ra = 7.1 × 10ⁿ = Gr Pr with Gr = 10ⁿ⁺¹).
const PR: f64 = 0.71;
/// Wall thickness over cavity side (Kaminski & Prakash; Belazizia et al.
/// 2015, Table 1 "D = 0.2").
const WALL: f64 = 0.2;

/// Cavity of side L = 1 m filled with a fluid of κ = 1 m² s⁻¹, ρ c_p =
/// 1 J m⁻³ K⁻¹ (k_f = 1 W m⁻¹ K⁻¹), ν = Pr κ, g = 1 m s⁻², β = Ra Pr K⁻¹, so
/// Ra = g β ΔT L³/(ν κ) and Pr = ν/κ hold exactly; the wall has k_s = Kr k_f
/// and the same ρ c_p (heat capacity does not enter the steady state).
fn cavity(ra: f64, kr: f64, n: usize) -> FluidSolidWall {
    let fluid = BoussinesqFluid::new(
        KinematicViscosity::new::<k_m2s>(PR),
        DiffusionCoefficient::new::<d_m2s>(1.0),
        TemperatureCoefficient::new::<per_kelvin>(ra * PR),
        Acceleration::new::<meter_per_second_squared>(1.0),
        ThermodynamicTemperature::new::<kelvin>(T0),
    );
    let interface = Side::wall(Thermal::Fixed(ThermodynamicTemperature::new::<kelvin>(T0)));
    let cold = Side::wall(Thermal::Fixed(ThermodynamicTemperature::new::<kelvin>(
        T0 - 0.5,
    )));
    let ins = Side::wall(Thermal::Adiabatic);
    let mut f = Boussinesq::new(
        [n, 1, n],
        [Length::new::<meter>(1.0); 3],
        [[interface, cold], [Side::Periodic; 2], [ins, ins]],
        fluid,
    )
    .with_cfl(0.5);
    // Start from pure conduction through the two layers in series.
    let r = WALL / kr + 1.0;
    let t_int = T0 + 0.5 - WALL / kr / r;
    f.initialize(|_| [0.0; 3], |x| t_int - x[0] / r);
    let wall = ConductionMaterial {
        conductivity: kr,
        density: 1.0,
        specific_heat: 1.0,
    };
    let nw = (WALL * n as f64).round() as usize;
    assert!((nw as f64 - WALL * n as f64).abs() < 1e-9);
    let s = ConductionBlock::new(wall, [WALL, 1.0], [nw, n], |x, _| T0 + 0.5 - x / kr / r);
    FluidSolidWall::new(
        f,
        s,
        1.0,
        (0, 0),
        (0, 1),
        [
            [SolidSide::Temperature(T0 + 0.5), SolidSide::Insulated],
            [SolidSide::Insulated, SolidSide::Insulated],
        ],
    )
}

/// Runs to steady state; returns the mean Nusselt number Nu = Q/(k_f ΔT)
/// through the interface (equal, at steady state, to the heat through the
/// cold wall, which is also returned).
fn steady_nusselt(ra: f64, kr: f64, n: usize) -> (f64, f64) {
    let mut c = cavity(ra, kr, n);
    let mut last = f64::NAN;
    let mut t = 0.0;
    loop {
        // Average over a window of 0.02 s.
        let (mut q_int, mut q_cold, mut span) = (0.0, 0.0, 0.0);
        while span < 0.02 {
            let s = c.step();
            q_int += s.interface.iter().sum::<f64>();
            q_cold -= s.fluid_walls[0][1];
            span += s.dt;
        }
        t += span;
        let nu = q_int / span / c.fluid_conductivity();
        let nu_cold = q_cold / span / c.fluid_conductivity();
        if (nu - last).abs() < 1e-7 * nu && (nu - nu_cold).abs() < 1e-5 * nu {
            eprintln!("Ra {ra:e} Kr {kr} n {n}: steady at t = {t:.2} s, Nu {nu:.5} (cold wall {nu_cold:.5})");
            return (nu, nu_cold);
        }
        assert!(t < 10.0, "no steady state: Nu {nu}, cold {nu_cold}");
        last = nu;
    }
}

fn parallel<T: Send, R: Send>(cases: Vec<T>, f: impl Fn(T) -> R + Sync) -> Vec<R> {
    std::thread::scope(|s| {
        let f = &f;
        let handles: Vec<_> = cases.into_iter().map(|c| s.spawn(move || f(c))).collect();
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    })
}

/// Mean Nu from Saleh & Hashim (2014), Table 1: (Ra, [Kr 1, 5, 10], source).
/// Ra 7.1×10² and 7.1×10⁴ are Kaminski & Prakash's values (row [7]); for
/// 7.1×10³ K&P give none and Hriberšek & Kuhn's (row [18]) are used.
const REFERENCE: [(f64, [f64; 3], &str); 3] = [
    (7.1e2, [0.870, 1.020, 1.040], "Kaminski & Prakash"),
    (7.1e3, [1.350, 1.830, 1.920], "Hribersek & Kuhn"),
    (7.1e4, [2.080, 3.420, 3.720], "Kaminski & Prakash"),
];
const KR: [f64; 3] = [1.0, 5.0, 10.0];

#[test]
fn matches_kaminski_prakash_conducting_wall_cavity() {
    let jobs: Vec<(f64, f64, usize)> = REFERENCE
        .iter()
        .flat_map(|&(ra, _, _)| KR.iter().flat_map(move |&kr| [(ra, kr, 20), (ra, kr, 40)]))
        .collect();
    let nus = parallel(jobs, |(ra, kr, n)| steady_nusselt(ra, kr, n).0);
    let mut k = 0;
    for &(ra, reference, source) in &REFERENCE {
        for (m, &kr) in KR.iter().enumerate() {
            let (coarse, fine) = (nus[k], nus[k + 1]);
            k += 2;
            // Second-order Richardson extrapolation, grid ratio 2.
            let ext = fine + (fine - coarse) / 3.0;
            let r = reference[m];
            eprintln!(
                "Ra {ra:e} Kr {kr}: Nu {coarse:.4} (20²), {fine:.4} (40²), extrapolated {ext:.4}; {source} {r}"
            );
            assert!((fine - r).abs() / r < 0.02, "Ra {ra} Kr {kr}: {fine}");
            assert!((ext - r).abs() / r < 0.01, "Ra {ra} Kr {kr}: {ext}");
        }
    }
}

/// 20², 40², 80² at Ra 7.1×10⁴ (about 15 CPU-minutes): observed order and
/// the fine-grid values. Run with `--ignored`.
#[test]
#[ignore]
fn conducting_wall_cavity_converges_at_second_order() {
    let jobs: Vec<(f64, usize)> = KR
        .iter()
        .flat_map(|&kr| [(kr, 20), (kr, 40), (kr, 80)])
        .collect();
    let nus = parallel(jobs, |(kr, n)| steady_nusselt(7.1e4, kr, n).0);
    for (m, &kr) in KR.iter().enumerate() {
        let [a, b, c] = [nus[3 * m], nus[3 * m + 1], nus[3 * m + 2]];
        let order = ((a - b) / (b - c)).log2();
        let r = REFERENCE[2].1[m];
        eprintln!("Ra 7.1e4 Kr {kr}: Nu {a:.4} {b:.4} {c:.4}, order {order:.2}, reference {r}");
        assert!((1.8..2.2).contains(&order), "{order}");
        assert!((c - r).abs() / r < 0.01, "{c}");
    }
}

#[test]
fn coupled_energy_budget_closes() {
    let mut c = cavity(7.1e4, 5.0, 20);
    let mut budget = Budget::new("cavity heat", c.heat_content());
    for _ in 0..300 {
        let s = c.step();
        // Outer boundaries only: the hot face of the wall, the fluid's cold
        // wall and its adiabatic top and bottom. The interface is internal.
        budget.add_external(s.solid_sides[0][0] + s.solid_sides[1][0] + s.solid_sides[1][1]);
        budget.add_external(s.fluid_walls[0][1] + s.fluid_walls[2][0] + s.fluid_walls[2][1]);
        // The interface heat leaves the solid exactly as it enters the fluid.
        let into_fluid: f64 = s.interface.iter().sum();
        assert!((into_fluid + s.solid_sides[0][1]).abs() <= 1e-15 * c.heat_content());
    }
    let rel = budget.relative_imbalance(c.heat_content());
    eprintln!("coupled cavity: relative energy imbalance {rel:e}");
    assert!(rel.abs() < 1e-13, "{rel}");
}
