//! Verification of heat conduction, elastic waves and Hertz contact.
//! Tolerances are those pre-registered in `docs/models/linear-elasticity.md`.

use std::f64::consts::{FRAC_PI_2, PI};
use worldsim_solids::analytic::{Hertz, ThermalCylinder};
use worldsim_solids::elastic::Isotropic;
use worldsim_solids::fem::{
    solve_contact, Analysis, ElasticProblem, ExplicitDynamics, HeatProblem, Mesh, Side,
    ThermalMaterial, ThermoelasticMaterial,
};
use worldsim_verify::{drift, observed_orders};

fn assert_min_order(name: &str, h: &[f64], e: &[f64], expected: f64, slack: f64) {
    for p in observed_orders(h, e) {
        assert!(
            p >= expected - slack,
            "{name}: order {p:.3} < {expected} − {slack}; errors {e:?}"
        );
    }
}

/// Granite-like test material (values of Lac du Bonnet granite, Eberhardt
/// et al. 1999, 130 m level: E = 66.5 GPa, ν = 0.31, ρ = 2620 kg m⁻³).
fn granite() -> ThermoelasticMaterial {
    let (e, nu) = (66.5e9, 0.31);
    ThermoelasticMaterial {
        elastic: Isotropic::from_kg(e / (3.0 * (1.0 - 2.0 * nu)), e / (2.0 * (1.0 + nu))).unwrap(),
        alpha: 0.0,
        density: 2620.0,
    }
}

const THERMAL: ThermalMaterial = ThermalMaterial {
    conductivity: 3.0,
    density: 2650.0,
    specific_heat: 800.0,
};

/// Slab 0 < x < L with T = 0 at both faces and T(x, 0) = sin(πx/L):
/// T = exp(−κπ²t/L²) sin(πx/L) (Carslaw & Jaeger 1959, §3.3).
fn slab_error(order: usize, nx: usize, steps: usize, theta: f64) -> f64 {
    let l = 0.1;
    let mesh = Mesh::structured(order, nx, 1, |s, t| [l * s, 0.02 * t]);
    let mut hp = HeatProblem::new(&mesh, Analysis::PlaneStrain, THERMAL);
    hp.fix_side(Side::Left, |_| 0.0);
    hp.fix_side(Side::Right, |_| 0.0);
    let kappa = THERMAL.diffusivity();
    let t_end = 0.25 * l * l / (kappa * PI * PI); // decay by e^{-1/4}
    let t0: Vec<f64> = mesh.nodes().iter().map(|x| (PI * x[0] / l).sin()).collect();
    let mut tr = hp.transient(t0, t_end / steps as f64, theta).unwrap();
    for _ in 0..steps {
        tr.step();
    }
    let decay = (-kappa * PI * PI * t_end / (l * l)).exp();
    mesh.nodes()
        .iter()
        .zip(tr.temperature())
        .map(|(x, t)| (t - decay * (PI * x[0] / l).sin()).abs())
        .fold(0.0, f64::max)
}

#[test]
fn transient_conduction_converges_in_time_and_space() {
    // Time: fine Q9 mesh so the spatial error is far below the time error.
    let steps = [5usize, 10, 20, 40];
    let h: Vec<f64> = steps.iter().map(|&n| 1.0 / n as f64).collect();
    let cn: Vec<f64> = steps.iter().map(|&n| slab_error(2, 64, n, 0.5)).collect();
    let be: Vec<f64> = steps.iter().map(|&n| slab_error(2, 64, n, 1.0)).collect();
    assert_min_order("Crank–Nicolson", &h, &cn, 2.0, 0.1);
    assert_min_order("backward Euler", &h, &be, 1.0, 0.1);
    assert!(
        observed_orders(&h, &be).iter().all(|p| *p < 1.3),
        "BE is first order: {be:?}"
    );
    // Space: many CN steps so the time error is negligible.
    let ns = [2usize, 4, 8];
    let hs: Vec<f64> = ns.iter().map(|&n| 1.0 / n as f64).collect();
    let q4: Vec<f64> = ns
        .iter()
        .map(|&n| slab_error(1, 2 * n, 2000, 0.5))
        .collect();
    let q9: Vec<f64> = ns.iter().map(|&n| slab_error(2, n, 2000, 0.5)).collect();
    assert_min_order("Q4 space", &hs, &q4, 2.0, 0.15);
    assert_min_order("Q9 space", &hs, &q9, 3.0, 0.2);
}

/// An insulated body conserves its heat content exactly (row sums of the
/// conduction matrix vanish) while the temperature relaxes to the mean.
#[test]
fn insulated_body_conserves_heat_content() {
    let mesh = Mesh::structured(2, 6, 4, |s, t| {
        let bump = 0.05 * (PI * s).sin() * (PI * t).sin();
        [0.3 * s + bump, 0.2 * t]
    });
    let hp = HeatProblem::new(&mesh, Analysis::PlaneStrain, THERMAL);
    let t0: Vec<f64> = mesh
        .nodes()
        .iter()
        .map(|x| 300.0 + 50.0 * (20.0 * x[0]).sin() * (13.0 * x[1]).cos())
        .collect();
    let q0 = hp.heat_content(&t0);
    let mut tr = hp.transient(t0, 200.0, 0.5).unwrap();
    let mut samples = Vec::new();
    for _ in 0..2000 {
        tr.step();
        samples.push(hp.heat_content(tr.temperature()));
    }
    let rep = drift(q0, &samples);
    assert!(rep.max_rel_error < 1e-13, "{rep:?}");
    // Relaxed to a uniform field.
    let t = tr.temperature();
    let (lo, hi) = t
        .iter()
        .fold((f64::MAX, f64::MIN), |(a, b), &v| (a.min(v), b.max(v)));
    assert!(hi - lo < 1e-6, "not relaxed: spread {}", hi - lo);
}

/// Steady conduction with a Newton-cooling face: the exact solution is
/// linear, T = T₀ − (T₀ − T∞) h x/(k + hL), so every element reproduces it.
#[test]
fn steady_conduction_with_convection_is_exact() {
    let (l, h, t0, tinf) = (0.5, 25.0, 400.0, 290.0);
    let mesh = Mesh::structured(2, 7, 2, |s, t| [l * s, 0.1 * t]);
    let mut hp = HeatProblem::new(&mesh, Analysis::PlaneStrain, THERMAL);
    hp.fix_side(Side::Left, |_| t0);
    hp.convection(Side::Right, h, tinf);
    let t = hp.steady().unwrap();
    let k = THERMAL.conductivity;
    for (x, tv) in mesh.nodes().iter().zip(&t) {
        let exact = t0 - (t0 - tinf) * h * x[0] / (k + h * l);
        assert!((tv - exact).abs() < 1e-9, "x = {}: {tv} vs {exact}", x[0]);
    }
}

/// Steady conduction in a hollow cylinder (log profile) computed by the
/// heat solver, then used as the thermal load of the elastic solver: the
/// coupled chain reproduces the Timoshenko–Goodier thermal stresses.
#[test]
fn conduction_then_thermal_stress_chain() {
    let tc = ThermalCylinder {
        a: 0.1,
        b: 0.25,
        dt_a: 100.0,
    };
    let mesh = Mesh::structured(2, 16, 8, |s, t| {
        let r = tc.a + (tc.b - tc.a) * s;
        [r * (FRAC_PI_2 * t).cos(), r * (FRAC_PI_2 * t).sin()]
    });
    let mut hp = HeatProblem::new(&mesh, Analysis::PlaneStrain, THERMAL);
    hp.fix_side(Side::Left, |_| tc.dt_a);
    hp.fix_side(Side::Right, |_| 0.0);
    let dt = hp.steady().unwrap();
    for (x, t) in mesh.nodes().iter().zip(&dt) {
        let exact = tc.delta_t(x[0].hypot(x[1]));
        assert!((t - exact).abs() < 2e-4 * tc.dt_a, "T error at {x:?}");
    }
    let (e, nu, alpha) = (66.5e9, 0.31, 7e-6);
    let mut mat = granite();
    mat.alpha = alpha;
    let mut prob = ElasticProblem::new(&mesh, Analysis::PlaneStrain, mat);
    prob.fix_side(Side::Bottom, 1, |_| 0.0);
    prob.fix_side(Side::Top, 0, |_| 0.0);
    prob.set_temperature_change(dt);
    let sol = prob.solve().unwrap();
    let scale = alpha * e * tc.dt_a;
    for ex in 0..16 {
        let (_, s, x) = sol.strain_stress_at(&mesh, ex, 0.0, -1.0);
        let (sr, st) = tc.stress(x[0], e, nu, alpha);
        assert!((s[0] - sr).abs() < 5e-3 * scale && (s[1] - st).abs() < 5e-3 * scale);
    }
}

/// Measures the angular frequency of a standing wave from the zero
/// crossings of a nodal displacement.
fn standing_wave_frequency(nx: usize, shear: bool, periods: f64) -> (f64, f64) {
    let l = 1.0;
    let mat = granite();
    let mesh = Mesh::structured(1, nx, 1, |s, t| [l * s, 0.05 * t]);
    let mut prob = ElasticProblem::new(&mesh, Analysis::PlaneStrain, mat);
    // One-dimensional motion: constrain the other component everywhere.
    let (moving, held) = if shear { (1, 0) } else { (0, 1) };
    for n in 0..mesh.n_nodes() {
        prob.fix(n, held, 0.0);
    }
    prob.fix_side(Side::Left, moving, |_| 0.0);
    prob.fix_side(Side::Right, moving, |_| 0.0);
    let amp = 1e-6;
    let u0: Vec<[f64; 2]> = mesh
        .nodes()
        .iter()
        .map(|x| {
            let v = amp * (PI * x[0] / l).sin();
            if shear {
                [0.0, v]
            } else {
                [v, 0.0]
            }
        })
        .collect();
    let v0 = vec![[0.0; 2]; mesh.n_nodes()];
    let mut dynm = ExplicitDynamics::new(&prob, &u0, &v0);
    let c = if shear {
        (mat.elastic.g() / mat.density).sqrt()
    } else {
        ((mat.elastic.k() + 4.0 / 3.0 * mat.elastic.g()) / mat.density).sqrt()
    };
    let omega = PI * c / l;
    let dt = 0.1 * 2.0 / dynm.max_frequency();
    let probe = mesh.node_at(nx / 2, 0);
    let t_end = periods * 2.0 * PI / omega;
    let mut crossings = Vec::new();
    let mut prev = dynm.node_displacement(probe)[moving];
    while dynm.time() < t_end {
        let t_prev = dynm.time();
        dynm.step(dt);
        let cur = dynm.node_displacement(probe)[moving];
        if prev * cur < 0.0 {
            crossings.push(t_prev + dt * prev / (prev - cur));
        }
        prev = cur;
    }
    // Successive zero crossings are half a period apart.
    let n = crossings.len();
    let half = (crossings[n - 1] - crossings[0]) / (n - 1) as f64;
    (PI / half, omega)
}

/// Standing P and S waves: numerical frequencies converge at O(h²) to
/// ω = π c/L with c = √(M/ρ) (P) and √(G/ρ) (S).
#[test]
fn standing_waves_have_the_right_speed() {
    for shear in [false, true] {
        let ns = [8usize, 16, 32, 64];
        let mut errs = Vec::new();
        for &n in &ns {
            let (w, w0) = standing_wave_frequency(n, shear, 6.0);
            errs.push((w / w0 - 1.0).abs());
        }
        let h: Vec<f64> = ns.iter().map(|&n| 1.0 / n as f64).collect();
        assert_min_order("standing wave", &h, &errs, 2.0, 0.15);
        assert!(errs[3] < 2e-4, "shear={shear}: {errs:?}");
    }
}

/// Over 20 000 steps the central-difference scheme keeps the energy
/// bounded (no secular drift), as a symplectic integrator must.
#[test]
fn elastodynamics_energy_has_no_secular_drift() {
    let mat = granite();
    let mesh = Mesh::structured(2, 6, 3, |s, t| [0.4 * s, 0.2 * t]);
    let mut prob = ElasticProblem::new(&mesh, Analysis::PlaneStrain, mat);
    prob.fix_side(Side::Left, 0, |_| 0.0);
    prob.fix_side(Side::Left, 1, |_| 0.0);
    let u0: Vec<[f64; 2]> = mesh
        .nodes()
        .iter()
        .map(|x| [1e-6 * x[0] * x[1], -2e-6 * x[0] * x[0]])
        .collect();
    let v0 = vec![[0.0; 2]; mesh.n_nodes()];
    let mut d = ExplicitDynamics::new(&prob, &u0, &v0);
    let dt = 0.5 * 2.0 / d.max_frequency();
    let e0 = d.total_energy();
    let mut samples = Vec::new();
    for i in 0..20_000 {
        d.step(dt);
        if i % 20 == 0 {
            samples.push(d.total_energy());
        }
    }
    let rep = drift(e0, &samples);
    assert!(rep.max_rel_error < 0.02, "{rep:?}");
    assert!(rep.secular_change.abs() < 1e-3, "{rep:?}");
}

/// Geometric element edges: `m` uniform elements on [0, x1] followed by
/// geometrically growing elements up to 1, all in parameter space.
fn graded_edges(m: usize, x1: f64, ratio: f64) -> Vec<f64> {
    let h = x1 / m as f64;
    let mut v: Vec<f64> = (0..=m).map(|i| i as f64 * h).collect();
    let mut step = h;
    while *v.last().unwrap() < 1.0 {
        step *= ratio;
        let next = v.last().unwrap() + step;
        if next > 1.0 - 0.5 * step {
            v.push(1.0);
        } else {
            v.push(next);
        }
    }
    *v.last_mut().unwrap() = 1.0;
    v
}

/// Rigid sphere (parabolic profile, as in Hertz theory) pressed into an
/// elastic half-space modelled as a large axisymmetric cylinder: contact
/// force and radius match Hertz (Johnson 1985, §4.2).
#[test]
fn hertz_indentation_of_granite() {
    let mat = granite();
    let radius = 0.01; // indenter radius R, m
    let delta = 1e-6; // approach, m (δ/R = 1e-4: small strain)
    let hz = Hertz {
        r: radius,
        e_star: Hertz::contact_modulus(mat.elastic.e(), mat.elastic.nu(), f64::INFINITY, 0.0),
    };
    let a = hz.radius(delta);
    let size = 400.0 * a; // domain radius and depth
                          // 20 uniform elements across 2a, then geometric growth.
    let m = 20;
    let edges = graded_edges(m, 2.0 * a / size, 1.25);
    // Fine near the surface z = 0 (t = 1): mirror the grading in t.
    let t_edges: Vec<f64> = edges.iter().rev().map(|e| 1.0 - e).collect();
    let mesh = Mesh::graded(2, &edges, &t_edges, |s, t| [size * s, -size * (1.0 - t)]);
    let mut prob = ElasticProblem::new(&mesh, Analysis::Axisymmetric, mat);
    prob.fix_side(Side::Left, 0, |_| 0.0); // axis
    prob.fix_side(Side::Bottom, 1, |_| 0.0); // far base
    let top = mesh.side_nodes(Side::Top);
    let res = solve_contact(&mut prob, &top, |x| -delta + x[0] * x[0] / (2.0 * radius)).unwrap();
    let f_exact = hz.force(delta);
    assert!(
        (res.force / f_exact - 1.0).abs() < 0.02,
        "F = {} vs Hertz {f_exact}",
        res.force
    );
    // Contact edge lies within one element of the Hertz radius.
    let r_last = res
        .active
        .iter()
        .map(|&n| mesh.nodes()[n][0])
        .fold(0.0, f64::max);
    let h_elem = 2.0 * a / m as f64;
    assert!((r_last - a).abs() <= h_elem, "edge {r_last} vs a {a}");
}
