//! Verification of the linear thermoelastic finite-element solver against
//! exact solutions: patch tests, Lamé cylinder, Kirsch plate, Timoshenko
//! cantilever and the thermally loaded hollow cylinder. Tolerances are the
//! ones pre-registered in `docs/models/linear-elasticity.md`.

use std::f64::consts::{FRAC_PI_2, PI};
use worldsim_solids::analytic::{Cantilever, Kirsch, LameCylinder, ThermalCylinder};
use worldsim_solids::elastic::Isotropic;
use worldsim_solids::fem::{Analysis, ElasticProblem, Mesh, Side, ThermoelasticMaterial};
use worldsim_verify::{assert_order, observed_orders};

/// Asserts every observed order is at least `expected − slack`. Used where
/// the exact solution is a low-degree polynomial that the elements nearly
/// represent, so convergence can be faster than the generic rate.
fn assert_min_order(name: &str, h: &[f64], e: &[f64], expected: f64, slack: f64) {
    for p in observed_orders(h, e) {
        assert!(
            p >= expected - slack,
            "{name}: order {p:.3} < {expected} − {slack}; errors {e:?}"
        );
    }
}

fn material(e: f64, nu: f64, alpha: f64) -> ThermoelasticMaterial {
    ThermoelasticMaterial {
        elastic: Isotropic::from_kg(e / (3.0 * (1.0 - 2.0 * nu)), e / (2.0 * (1.0 + nu))).unwrap(),
        alpha,
        density: 2650.0,
    }
}

/// Patch test (Irons & Razzaque 1972; Zienkiewicz, Taylor & Zhu 2013, §9.3):
/// a linear displacement field imposed on the boundary of a distorted mesh
/// must be reproduced exactly inside, with exact constant stress.
#[test]
fn patch_test_reproduces_linear_fields_on_distorted_meshes() {
    let mat = material(70e9, 0.3, 0.0);
    for order in [1, 2] {
        for analysis in [
            Analysis::PlaneStrain,
            Analysis::PlaneStress,
            Analysis::Axisymmetric,
        ] {
            let mesh = Mesh::structured(order, 4, 3, |s, t| {
                // Smooth interior distortion; boundary stays straight.
                let bump = 0.12 * (PI * s).sin() * (PI * t).sin();
                [0.5 + 2.0 * s + bump, 1.0 * t + 0.7 * bump]
            });
            let field = |x: [f64; 2]| -> [f64; 2] {
                match analysis {
                    // u_r must vanish on the axis for axisymmetry; a constant
                    // strain field is u_r = c r, u_z = d z + e.
                    Analysis::Axisymmetric => [1e-4 * x[0], -3e-4 * x[1] + 2e-5],
                    _ => [
                        1e-4 + 2e-4 * x[0] - 1e-4 * x[1],
                        -2e-5 + 3e-4 * x[0] + 5e-5 * x[1],
                    ],
                }
            };
            let mut prob = ElasticProblem::new(&mesh, analysis, mat);
            for side in [Side::Bottom, Side::Right, Side::Top, Side::Left] {
                prob.fix_side_field(side, field);
            }
            let sol = prob.solve().unwrap();
            for (n, x) in mesh.nodes().iter().enumerate() {
                let u = field(*x);
                for c in 0..2 {
                    assert!(
                        (sol.u[n][c] - u[c]).abs() < 1e-14,
                        "order {order} {analysis:?} node {n}: {:?} vs {u:?}",
                        sol.u[n]
                    );
                }
            }
            // Constant stress at an interior point of every element.
            let (_, s0, _) = sol.strain_stress_at(&mesh, 0, 0.0, 0.0);
            for e in 0..mesh.elements().len() {
                let (_, s, _) = sol.strain_stress_at(&mesh, e, 0.31, -0.57);
                for k in 0..4 {
                    assert!((s[k] - s0[k]).abs() < 1e-6 * 1e7, "{s:?} vs {s0:?}");
                }
            }
        }
    }
}

fn quarter_annulus(order: usize, n: usize, a: f64, b: f64) -> Mesh {
    Mesh::structured(order, n, n, |s, t| {
        let r = a + (b - a) * s;
        let th = FRAC_PI_2 * t;
        [r * th.cos(), r * th.sin()]
    })
}

fn lame_errors(order: usize, n: usize, analysis: Analysis) -> (f64, f64) {
    let (e, nu) = (200e9, 0.3);
    let mat = material(e, nu, 0.0);
    let c = LameCylinder {
        a: 0.1,
        b: 0.2,
        pa: 100e6,
        pb: 20e6,
    };
    let mesh = quarter_annulus(order, n, c.a, c.b);
    let mut prob = ElasticProblem::new(&mesh, analysis, mat);
    prob.fix_side(Side::Bottom, 1, |_| 0.0);
    prob.fix_side(Side::Top, 0, |_| 0.0);
    prob.pressure(Side::Left, c.pa);
    prob.pressure(Side::Right, c.pb);
    let sol = prob.solve().unwrap();
    let ur = |r: f64| match analysis {
        Analysis::PlaneStress => c.u_plane_stress(r, e, nu),
        _ => c.u_plane_strain(r, e, nu),
    };
    let sz = match analysis {
        Analysis::PlaneStress => 0.0,
        _ => c.sigma_z_plane_strain(nu),
    };
    let err = sol.error_norms(
        &mesh,
        |x| {
            let r = x[0].hypot(x[1]);
            let u = ur(r);
            [u * x[0] / r, u * x[1] / r]
        },
        |x| {
            let r = x[0].hypot(x[1]);
            let th = x[1].atan2(x[0]);
            let p = worldsim_solids::analytic::polar_to_cartesian(
                c.sigma_r(r),
                c.sigma_theta(r),
                0.0,
                th,
            );
            [p[0], p[1], sz, p[2]]
        },
    );
    (
        err.l2_displacement / err.l2_exact,
        err.energy / err.energy_exact,
    )
}

/// Lamé thick cylinder: optimal convergence orders O(h^{p+1}) in L2 and
/// O(h^p) in energy (Strang & Fix, *An Analysis of the Finite Element
/// Method*, 1973, §3.4), plane strain and plane stress.
#[test]
fn lame_cylinder_converges_at_optimal_rates() {
    for analysis in [Analysis::PlaneStrain, Analysis::PlaneStress] {
        for (order, ns) in [(1usize, vec![4usize, 8, 16, 32]), (2, vec![2, 4, 8, 16])] {
            let (mut l2, mut en, mut h) = (vec![], vec![], vec![]);
            for &n in &ns {
                let (a, b) = lame_errors(order, n, analysis);
                l2.push(a);
                en.push(b);
                h.push(1.0 / n as f64);
            }
            let p = order as f64;
            assert_order("Lamé L2", &h, &l2, p + 1.0, 0.2);
            assert_order("Lamé energy", &h, &en, p, 0.15);
            assert!(l2.last().unwrap() < &1e-3, "{analysis:?} p={order}: {l2:?}");
        }
    }
}

/// The same cylinder modelled as a body of revolution with ε_z = 0 (axial
/// displacement fixed on both ends) must reproduce the plane-strain
/// solution.
#[test]
fn axisymmetric_cylinder_matches_lame() {
    let (e, nu) = (200e9, 0.3);
    let c = LameCylinder {
        a: 0.1,
        b: 0.2,
        pa: 100e6,
        pb: 0.0,
    };
    let mesh = Mesh::structured(2, 16, 2, |s, t| [c.a + (c.b - c.a) * s, 0.05 * t]);
    let mut prob = ElasticProblem::new(&mesh, Analysis::Axisymmetric, material(e, nu, 0.0));
    prob.fix_side(Side::Bottom, 1, |_| 0.0);
    prob.fix_side(Side::Top, 1, |_| 0.0);
    prob.pressure(Side::Left, c.pa);
    let sol = prob.solve().unwrap();
    for (n, x) in mesh.nodes().iter().enumerate() {
        let exact = c.u_plane_strain(x[0], e, nu);
        assert!((sol.u[n][0] / exact - 1.0).abs() < 2e-6, "r = {}", x[0]);
    }
    // Hoop, radial and axial stress at element centres (point stresses of
    // Q9 converge at O(h²); 16 radial elements give ≈ 0.25 % of p_a at the
    // bore, where the stress gradient is steepest).
    for e in 0..mesh.elements().len() {
        let (_, s, x) = sol.strain_stress_at(&mesh, e, 0.0, 0.0);
        let r = x[0];
        assert!((s[0] - c.sigma_r(r)).abs() < 5e-3 * c.pa, "σ_r {s:?}");
        assert!((s[2] - c.sigma_theta(r)).abs() < 5e-3 * c.pa, "σ_θ {s:?}");
        assert!(
            (s[1] - c.sigma_z_plane_strain(nu)).abs() < 5e-3 * c.pa,
            "σ_z {s:?}"
        );
    }
}

fn kirsch_run(order: usize, n: usize) -> (f64, f64, f64) {
    let (e, nu) = (70e9, 0.25);
    let mat = material(e, nu, 0.0);
    let k = Kirsch { a: 0.01, s: 10e6 };
    let b = 0.05;
    // Logarithmic radial spacing, r = a (b/a)^s: uniform resolution of the
    // a²/r² and a⁴/r⁴ decay of the perturbation.
    let mesh = Mesh::structured(order, n, n, |s, t| {
        let r = k.a * (b / k.a).powf(s);
        let th = FRAC_PI_2 * t;
        [r * th.cos(), r * th.sin()]
    });
    let mut prob = ElasticProblem::new(&mesh, Analysis::PlaneStress, mat);
    prob.fix_side(Side::Bottom, 1, |_| 0.0);
    prob.fix_side(Side::Top, 0, |_| 0.0);
    // Exact Kirsch traction on the truncated outer boundary.
    prob.traction(Side::Right, move |x, nrm| {
        let s = k.cartesian_stress(x);
        [s[0] * nrm[0] + s[2] * nrm[1], s[2] * nrm[0] + s[1] * nrm[1]]
    });
    let sol = prob.solve().unwrap();
    let g = mat.elastic.g();
    let kappa = (3.0 - nu) / (1.0 + nu);
    let err = sol.error_norms(
        &mesh,
        |x| k.displacement(x, g, kappa),
        |x| {
            let s = k.cartesian_stress(x);
            [s[0], s[1], 0.0, s[2]]
        },
    );
    // σ_xx at the top of the hole (r = a, θ = π/2): last element in the
    // first column, local (ξ, η) = (−1, +1).
    let (nex, ney) = mesh.shape();
    let e_top = (ney - 1) * nex;
    let (_, s, _) = sol.strain_stress_at(&mesh, e_top, -1.0, 1.0);
    (
        err.l2_displacement / err.l2_exact,
        err.energy / err.energy_exact,
        s[0] / k.s,
    )
}

/// Kirsch plate with a hole: optimal convergence and the stress
/// concentration factor σ_xx/S = 3 at the hole edge.
#[test]
fn kirsch_plate_converges_and_recovers_concentration_factor() {
    for (order, ns) in [(1usize, vec![8usize, 16, 32, 64]), (2, vec![8, 16, 32, 64])] {
        let (mut l2, mut en, mut h, mut scf) = (vec![], vec![], vec![], 0.0);
        for &n in &ns {
            let (a, b, c) = kirsch_run(order, n);
            l2.push(a);
            en.push(b);
            h.push(1.0 / n as f64);
            scf = c;
        }
        let p = order as f64;
        assert_order("Kirsch L2", &h, &l2, p + 1.0, 0.25);
        assert_order("Kirsch energy", &h, &en, p, 0.15);
        let tol = if order == 1 { 0.03 } else { 0.005 };
        assert!((scf - 3.0).abs() < 3.0 * tol, "p={order}: SCF {scf}");
    }
}

fn cantilever_run(order: usize, nx: usize) -> (f64, f64, f64) {
    let c = Cantilever {
        l: 1.0,
        d: 0.1,
        p: -1e5,
        e: 70e9,
        nu: 0.3,
    };
    let mat = material(c.e, c.nu, 0.0);
    let ny = (nx / 4).max(1);
    let mesh = Mesh::structured(order, nx, ny, |s, t| [c.l * s, c.d * (t - 0.5)]);
    let mut prob = ElasticProblem::new(&mesh, Analysis::PlaneStress, mat);
    prob.fix_side_field(Side::Left, move |x| c.displacement(x));
    prob.traction(Side::Right, move |x, _| [0.0, c.stress(x)[2]]);
    let sol = prob.solve().unwrap();
    let err = sol.error_norms(
        &mesh,
        |x| c.displacement(x),
        |x| {
            let s = c.stress(x);
            [s[0], s[1], 0.0, s[2]]
        },
    );
    let tip = mesh.node_at(
        mesh.order() * nx,
        mesh.order() * ny / 2 * if ny % 2 == 0 { 1 } else { 0 },
    );
    let exact_tip = c.displacement(mesh.nodes()[tip])[1];
    (
        err.l2_displacement / err.l2_exact,
        err.energy / err.energy_exact,
        sol.u[tip][1] / exact_tip,
    )
}

/// Timoshenko cantilever (exact plane-stress solution): Q9 converges at
/// optimal rates and gets the tip deflection to 0.1 %; Q4 shows the known
/// shear locking of fully integrated bilinear elements in bending
/// (Hughes 2000, §4.7) but still converges.
#[test]
fn cantilever_tip_deflection_and_convergence() {
    let ns = [8usize, 16, 32, 64];
    let (mut l2, mut en, mut h, mut tip) = (vec![], vec![], vec![], 0.0);
    for &n in &ns {
        let (a, b, t) = cantilever_run(2, n);
        l2.push(a);
        en.push(b);
        h.push(1.0 / n as f64);
        tip = t;
    }
    assert_min_order("cantilever Q9 L2", &h, &l2, 3.0, 0.2);
    assert_min_order("cantilever Q9 energy", &h, &en, 2.0, 0.15);
    assert!((tip - 1.0).abs() < 1e-3, "Q9 tip ratio {tip}");
    // Q4 locks: coarse meshes are too stiff, but refinement converges.
    let (_, _, t8) = cantilever_run(1, 8);
    let (_, _, t64) = cantilever_run(1, 64);
    assert!(
        t8 < t64 && t64 <= 1.0 + 1e-3 && t64 > 0.9,
        "Q4 tips {t8} {t64}"
    );
}

/// Hollow cylinder with the steady logarithmic temperature profile (plane
/// strain): thermal stresses converge to the Timoshenko–Goodier solution.
#[test]
fn thermal_stress_in_hollow_cylinder() {
    let (e, nu, alpha) = (70e9, 0.25, 8e-6);
    let tc = ThermalCylinder {
        a: 0.1,
        b: 0.25,
        dt_a: 100.0,
    };
    let mut errs = vec![];
    let ns = [8usize, 16, 32];
    for &n in &ns {
        let mesh = quarter_annulus(2, n, tc.a, tc.b);
        let mut prob = ElasticProblem::new(&mesh, Analysis::PlaneStrain, material(e, nu, alpha));
        prob.fix_side(Side::Bottom, 1, |_| 0.0);
        prob.fix_side(Side::Top, 0, |_| 0.0);
        prob.set_temperature_change(
            mesh.nodes()
                .iter()
                .map(|x| tc.delta_t(x[0].hypot(x[1])))
                .collect(),
        );
        let sol = prob.solve().unwrap();
        // Max hoop-stress error over Gauss-ish sample points along θ = 0.
        let mut worst: f64 = 0.0;
        let scale = alpha * e * tc.dt_a;
        for ex in 0..n {
            for xi in [-0.5, 0.0, 0.5] {
                let (_, s, x) = sol.strain_stress_at(&mesh, ex, xi, -1.0);
                let (sr, st) = tc.stress(x[0], e, nu, alpha);
                worst = worst
                    .max((s[0] - sr).abs() / scale)
                    .max((s[1] - st).abs() / scale);
            }
        }
        errs.push(worst);
    }
    // Point stresses of Q9 converge at O(h²); the steep gradient at the bore
    // keeps these meshes slightly pre-asymptotic (orders 1.8–1.9).
    let h = [1.0 / 8.0, 1.0 / 16.0, 1.0 / 32.0];
    assert_min_order("thermal stress", &h, &errs, 2.0, 0.3);
    assert!(errs[2] < 2e-3, "{errs:?}");
}
