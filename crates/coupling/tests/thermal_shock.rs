//! Thermal shock: a long fused-silica rod at 200 °C plunged into iced
//! water (surface held at 0 °C). Transient conduction (worldsim-solids
//! axisymmetric FEM) feeds quasi-static thermal stress (same mesh, no
//! axial strain). Reference: the Bessel-series temperature (Carslaw &
//! Jaeger 1959) and the Timoshenko–Goodier solid-cylinder stresses.
//! Model card: docs/models/thermal-shock.md.

use worldsim_coupling::analytic::QuenchedCylinder;
use worldsim_coupling::thermoelastic::{coupling_parameter, inertia_ratio, ThermalStress};
use worldsim_solids::elastic::Isotropic;
use worldsim_solids::fem::{
    Analysis, ElasticProblem, HeatProblem, Mesh, Side, ThermalMaterial, ThermoelasticMaterial,
};
use worldsim_verify::assert_order;

// Corning HPFS 7979/7980/8655 fused silica, Product Information Sheet,
// November 2025 (values at 25 °C unless stated):
// <https://www.corning.com/media/worldwide/csm/documents/HPFS_Product_Brochure_All_Grades_2025_11.pdf>
const DENSITY: f64 = 2200.0; // 2.20 g cm⁻³
const YOUNG: f64 = 73e9; // 73 GPa
const POISSON: f64 = 0.16;
const SPECIFIC_HEAT: f64 = 770.0; // 0.770 J g⁻¹ K⁻¹
const CONDUCTIVITY: f64 = 1.38; // W m⁻¹ K⁻¹
/// Mean expansion 0–200 °C, ASTM E-228: 0.57 ppm/°C.
const EXPANSION: f64 = 0.57e-6;
/// Tensile strength, 54 MPa.
const TENSILE_STRENGTH: f64 = 54e6;

const RADIUS: f64 = 0.01;
const T_HOT: f64 = 473.15;
const T_BATH: f64 = 273.15;
const T0: f64 = 1.0;
const T1: f64 = 20.0;

fn kappa() -> f64 {
    CONDUCTIVITY / (DENSITY * SPECIFIC_HEAT)
}

fn exact() -> QuenchedCylinder {
    QuenchedCylinder::new(
        RADIUS,
        kappa(),
        T_HOT - T_BATH,
        YOUNG,
        POISSON,
        EXPANSION,
        300,
    )
}

fn materials() -> (ThermalMaterial, ThermoelasticMaterial) {
    let k = YOUNG / (3.0 * (1.0 - 2.0 * POISSON));
    let g = YOUNG / (2.0 * (1.0 + POISSON));
    (
        ThermalMaterial {
            conductivity: CONDUCTIVITY,
            density: DENSITY,
            specific_heat: SPECIFIC_HEAT,
        },
        ThermoelasticMaterial {
            elastic: Isotropic::from_kg(k, g).unwrap(),
            alpha: EXPANSION,
            density: DENSITY,
        },
    )
}

/// Radial element edges: `n` elements graded geometrically towards the
/// surface (ratio 0.9 per element inward), where the gradients are.
fn radial_edges(n: usize) -> Vec<f64> {
    let q: f64 = 0.9f64.powf(16.0 / n as f64);
    let widths: Vec<f64> = (0..n).map(|i| q.powi((n - 1 - i) as i32)).collect();
    let total: f64 = widths.iter().sum();
    let mut e = vec![0.0];
    let mut s = 0.0;
    for w in widths {
        s += w / total;
        e.push(s);
    }
    *e.last_mut().unwrap() = 1.0;
    e
}

/// Max hoop- and radial-stress errors (Pa) along the radius at T1, the
/// surface hoop stress (Pa), and the max temperature error (K).
fn run(n: usize, steps: usize) -> (f64, f64, f64) {
    let ex = exact();
    let h = 0.1 * RADIUS;
    let mesh = Mesh::graded(2, &radial_edges(n), &[0.0, 1.0], |s, t| [RADIUS * s, h * t]);
    let (thermal, elastic) = materials();
    let mut heat = HeatProblem::new(&mesh, Analysis::Axisymmetric, thermal);
    heat.fix_side(Side::Right, |_| T_BATH);
    let t_init: Vec<f64> = mesh
        .nodes()
        .iter()
        .map(|x| T_HOT + ex.temperature_change(x[0], T0))
        .collect();
    let transient = heat
        .transient(t_init, (T1 - T0) / steps as f64, 0.5)
        .unwrap();
    let mut prob = ElasticProblem::new(&mesh, Analysis::Axisymmetric, elastic);
    prob.fix_side(Side::Left, 0, |_| 0.0);
    prob.fix_side(Side::Bottom, 1, |_| 0.0);
    prob.fix_side(Side::Top, 1, |_| 0.0);
    let mut ts = ThermalStress::new(transient, prob, vec![T_HOT; mesh.n_nodes()]);
    ts.advance(steps);
    assert!((ts.time() - (T1 - T0)).abs() < 1e-9);
    let temp_err = mesh
        .nodes()
        .iter()
        .zip(ts.temperature())
        .map(|(x, t)| (t - T_HOT - ex.temperature_change(x[0], T1)).abs())
        .fold(0.0, f64::max);
    let sol = ts.stress().unwrap();
    let mut err: f64 = 0.0;
    let mut surface = 0.0;
    for e in 0..mesh.elements().len() {
        for xi in [-0.5, 0.0, 0.5] {
            let (_, s, x) = sol.strain_stress_at(&mesh, e, xi, 0.0);
            let (sr, st, sz) = ex.stress(x[0], T1);
            err = err
                .max((s[0] - sr).abs())
                .max((s[2] - st).abs())
                .max((s[1] - sz).abs());
        }
        if e == n - 1 {
            surface = sol.strain_stress_at(&mesh, e, 1.0, 0.0).1[2];
        }
    }
    (err, surface, temp_err)
}

#[test]
fn uncoupled_quasi_static_theory_applies() {
    let delta = coupling_parameter(YOUNG, POISSON, EXPANSION, T_HOT, DENSITY, SPECIFIC_HEAT);
    let inertia = inertia_ratio(RADIUS, kappa(), YOUNG, POISSON, DENSITY);
    assert!(delta < 1e-4, "{delta}");
    assert!(inertia < 1e-6, "{inertia}");
}

#[test]
fn quench_stress_converges_to_timoshenko_goodier() {
    let scale = EXPANSION * YOUNG * (T_HOT - T_BATH) / (1.0 - POISSON);
    let ns = [16, 32, 64, 128];
    let mut errs = Vec::new();
    let mut last = (0.0, 0.0);
    for &n in &ns {
        let (e, surface, terr) = run(n, 4 * n);
        errs.push(e);
        last = (surface, terr);
    }
    let h: Vec<f64> = ns.iter().map(|&n| 1.0 / n as f64).collect();
    // Pre-registered (model card): O(h²) with Δt ∝ h (Q9 stresses and
    // Crank–Nicolson); finest grid within 2e-5 of αEΔT/(1−ν) everywhere,
    // surface hoop stress within 1e-4, temperature within 1e-4 K.
    assert_order("thermal shock stress", &h, &errs, 2.0, 0.3);
    assert!(errs[3] < 2e-5 * scale, "{errs:?}");
    let exact_surface = exact().stress(RADIUS, T1).1;
    assert!(((last.0 - exact_surface) / exact_surface).abs() < 1e-4);
    assert!(last.1 < 1e-4, "{}", last.1);
}

/// The peak surface tension of a quench is reached at t → 0⁺, where the
/// surface hoop stress tends to αEΔT/(1−ν) (the surface is held at its
/// initial length by the still-hot interior). For fused silica quenched
/// by 200 K that is 9.9 MPa, below its 54 MPa tensile strength: it
/// survives, as glassworkers rely on. The critical quench would be
/// σ_t(1−ν)/(αE) ≈ 1090 K (an upper bound for crack initiation).
#[test]
fn fused_silica_survives_an_ice_water_quench() {
    let ex = exact();
    let limit = EXPANSION * YOUNG * (T_HOT - T_BATH) / (1.0 - POISSON);
    let early = ex.stress(RADIUS, 1e-3).1;
    assert!((early - limit).abs() < 0.02 * limit, "{early} vs {limit}");
    let mut peak: f64 = 0.0;
    for k in 0..=200 {
        let t = 1e-3 * (2e4f64).powf(k as f64 / 200.0);
        peak = peak.max(ex.stress(RADIUS, t).1);
    }
    assert!(peak <= limit * (1.0 + 1e-9));
    assert!(peak < TENSILE_STRENGTH);
    let critical = TENSILE_STRENGTH * (1.0 - POISSON) / (EXPANSION * YOUNG);
    assert!((critical - 1090.0).abs() < 5.0, "{critical}");
}
