//! Verification of the compressible neo-Hookean model and the total
//! Lagrangian finite-element solver: derivative consistency, frame
//! indifference, the small-strain limit, exact homogeneous finite
//! deformations, quadratic Newton convergence, and convergence orders by
//! the method of manufactured solutions.

use std::f64::consts::PI;
use worldsim_solids::elastic::Isotropic;
use worldsim_solids::fem::{
    Analysis, ElasticProblem, HyperelasticProblem, Mesh, NeoHookean, Side, ThermoelasticMaterial,
};
use worldsim_units::prelude::Pressure;
use worldsim_units::si::pressure::pascal;
use worldsim_verify::observed_orders;

const MU: f64 = 1.0e6;
const LAMBDA: f64 = 4.0e6;

fn mat() -> NeoHookean {
    NeoHookean {
        mu: MU,
        lambda: LAMBDA,
    }
}

fn rel(a: f64, b: f64, scale: f64) -> f64 {
    (a - b).abs() / scale
}

/// Interior distortion that keeps the unit square's edges straight.
fn distorted(p: f64, q: f64) -> [f64; 2] {
    let d = 0.08 * (PI * p).sin() * (PI * q).sin();
    [p + d, q - 0.6 * d]
}

#[test]
fn piola_and_tangent_are_derivatives_of_the_energy() {
    let m = mat();
    let f = [[1.3, 0.4], [-0.2, 0.8]];
    let (p, _) = m.piola(&f);
    let a = m.tangent(&f);
    let h = 1e-6;
    for k in 0..2 {
        for l in 0..2 {
            let mut fp = f;
            let mut fm = f;
            fp[k][l] += h;
            fm[k][l] -= h;
            let dw = (m.energy(&fp) - m.energy(&fm)) / (2.0 * h);
            assert!(
                rel(dw, p[k][l], MU) < 1e-7,
                "P[{k}][{l}]: {dw} vs {}",
                p[k][l]
            );
            let (pp, _) = m.piola(&fp);
            let (pm, _) = m.piola(&fm);
            for i in 0..2 {
                for j in 0..2 {
                    let d = (pp[i][j] - pm[i][j]) / (2.0 * h);
                    assert!(rel(d, a[i][j][k][l], MU) < 1e-7, "A[{i}][{j}][{k}][{l}]");
                }
            }
        }
    }
    // Symmetry of the tangent (hyperelastic): A_iJkL = A_kLiJ.
    for i in 0..2 {
        for j in 0..2 {
            for k in 0..2 {
                for l in 0..2 {
                    assert!(rel(a[i][j][k][l], a[k][l][i][j], MU) < 1e-12);
                }
            }
        }
    }
}

#[test]
fn rigid_rotation_is_stress_free_and_cauchy_stress_is_objective() {
    let m = mat();
    let th = 1.1f64;
    let r = [[th.cos(), -th.sin()], [th.sin(), th.cos()]];
    let mul = |a: [[f64; 2]; 2], b: [[f64; 2]; 2]| {
        let mut c = [[0.0; 2]; 2];
        for i in 0..2 {
            for j in 0..2 {
                c[i][j] = a[i][0] * b[0][j] + a[i][1] * b[1][j];
            }
        }
        c
    };
    assert!(m.energy(&r).abs() < 1e-9 * MU);
    let (p, p33) = m.piola(&r);
    assert!(p.iter().flatten().all(|v| v.abs() < 1e-9 * MU) && p33.abs() < 1e-9 * MU);
    let f = [[1.4, 0.3], [0.1, 0.7]];
    let s = m.cauchy(&f);
    let s2 = m.cauchy(&mul(r, f));
    let sm = [[s[0], s[3]], [s[3], s[1]]];
    let rt = [[r[0][0], r[1][0]], [r[0][1], r[1][1]]];
    let rot = mul(mul(r, sm), rt);
    assert!(rel(m.energy(&mul(r, f)), m.energy(&f), MU) < 1e-12);
    assert!(rel(s2[0], rot[0][0], MU) < 1e-10);
    assert!(rel(s2[1], rot[1][1], MU) < 1e-10);
    assert!(rel(s2[3], rot[0][1], MU) < 1e-10);
    assert!(rel(s2[2], s[2], MU) < 1e-10);
}

#[test]
fn tangent_at_identity_is_linear_isotropic_elasticity() {
    let a = mat().tangent(&[[1.0, 0.0], [0.0, 1.0]]);
    let d = |i: usize, j: usize| if i == j { 1.0 } else { 0.0 };
    for i in 0..2 {
        for j in 0..2 {
            for k in 0..2 {
                for l in 0..2 {
                    let c =
                        LAMBDA * d(i, j) * d(k, l) + MU * (d(i, k) * d(j, l) + d(i, l) * d(j, k));
                    assert!(rel(a[i][j][k][l], c, MU) < 1e-14);
                }
            }
        }
    }
}

/// Plane-strain uniaxial stretch to λ₁ = 1.5 with free lateral surface:
/// the homogeneous solution F = diag(λ₁, λ₂), with λ₂ the root of
/// μ(λ₂² − 1) + λ ln(λ₁λ₂) = 0, is reproduced to round-off on a distorted
/// mesh, the end reaction equals P₁₁, and Newton converges quadratically.
#[test]
fn uniaxial_stretch_is_exact_and_newton_is_quadratic() {
    let l1 = 1.5;
    let g = |l2: f64| MU * (l2 * l2 - 1.0) + LAMBDA * (l1 * l2).ln();
    let (mut lo, mut hi) = (0.1, 1.0);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if g(mid) > 0.0 {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    let l2 = 0.5 * (lo + hi);
    let p11 = MU * (l1 - 1.0 / l1) + LAMBDA * (l1 * l2).ln() / l1;
    for order in [1usize, 2] {
        let mesh = Mesh::structured(order, 4, 4, distorted);
        let mut prob = HyperelasticProblem::new(&mesh, mat());
        prob.fix_side(Side::Left, 0, |_| 0.0);
        prob.fix_side(Side::Bottom, 1, |_| 0.0);
        prob.fix_side(Side::Right, 0, |_| l1 - 1.0);
        let mut steps = Vec::new();
        for s in 1..=5 {
            steps.push(prob.step_to(s as f64 / 5.0).unwrap());
        }
        let u = prob.displacements();
        for (n, x) in mesh.nodes().iter().enumerate() {
            assert!(
                (u[2 * n] - (l1 - 1.0) * x[0]).abs() < 1e-10,
                "p={order} node {n}"
            );
            assert!(
                (u[2 * n + 1] - (l2 - 1.0) * x[1]).abs() < 1e-10,
                "p={order} node {n}"
            );
        }
        let r = prob.reaction(&mesh.side_nodes(Side::Right));
        assert!(rel(r[0], p11, MU) < 1e-9, "reaction {} vs {p11}", r[0]);
        assert!(r[1].abs() < 1e-9 * MU);
        // Quadratic convergence: once in the asymptotic range, the
        // exponent log r_{k+1} / log r_k is close to 2.
        for st in &steps {
            let rs = &st.residuals;
            assert!(rs.len() <= 8, "too many iterations: {rs:?}");
            for w in rs.windows(2) {
                if w[0] < 1e-3 && w[1] > 1e-14 {
                    let q = w[1].ln() / w[0].ln();
                    assert!(q > 1.7, "p={order}: residuals {rs:?}");
                }
            }
        }
    }
}

/// A large rotation (60°) combined with stretch and shear, prescribed on
/// the boundary of a distorted Q9 mesh with free interior nodes: the
/// interior follows the homogeneous map exactly.
#[test]
fn homogeneous_rotation_and_shear_patch_test() {
    let th = PI / 3.0;
    let (c, s) = (th.cos(), th.sin());
    let u_mat = [[1.2, 0.35], [0.0, 0.9]];
    let f = [
        [
            c * u_mat[0][0] - s * u_mat[1][0],
            c * u_mat[0][1] - s * u_mat[1][1],
        ],
        [
            s * u_mat[0][0] + c * u_mat[1][0],
            s * u_mat[0][1] + c * u_mat[1][1],
        ],
    ];
    let exact = move |x: [f64; 2]| {
        [
            (f[0][0] - 1.0) * x[0] + f[0][1] * x[1],
            f[1][0] * x[0] + (f[1][1] - 1.0) * x[1],
        ]
    };
    for order in [1usize, 2] {
        let mesh = Mesh::structured(order, 3, 3, distorted);
        let mut prob = HyperelasticProblem::new(&mesh, mat());
        for side in [Side::Bottom, Side::Right, Side::Top, Side::Left] {
            prob.fix_side(side, 0, move |x| exact(x)[0]);
            prob.fix_side(side, 1, move |x| exact(x)[1]);
        }
        for s in 1..=10 {
            prob.step_to(s as f64 / 10.0).unwrap();
        }
        let u = prob.displacements();
        for (n, x) in mesh.nodes().iter().enumerate() {
            let e = exact(*x);
            assert!((u[2 * n] - e[0]).abs() < 1e-10 && (u[2 * n + 1] - e[1]).abs() < 1e-10);
        }
        let fh = prob.deformation_gradient(0, 0.3, -0.2);
        for i in 0..2 {
            for j in 0..2 {
                assert!((fh[i][j] - f[i][j]).abs() < 1e-10);
            }
        }
    }
}

/// Under a load 10⁻⁶ μ the finite-strain solution agrees with linear
/// elasticity to the order of the load (differences are second order in
/// the displacement gradient).
#[test]
fn small_load_limit_matches_linear_elasticity() {
    let mesh = Mesh::structured(2, 8, 2, |p, q| [4.0 * p, q]);
    let t = 1e-6 * MU;
    let mut nl = HyperelasticProblem::new(&mesh, mat());
    // P = μF + (λ ln J − μ)F⁻ᵀ cancels terms of size μ, so the residual
    // floor relative to a 10⁻⁶ μ load is ≈ 10⁻¹⁰, above the default 10⁻¹¹.
    nl.tolerance = 1e-8;
    nl.fix_side(Side::Left, 0, |_| 0.0);
    nl.fix_side(Side::Left, 1, |_| 0.0);
    nl.traction(Side::Right, move |_, _| [0.0, t]);
    nl.step_to(1.0).unwrap();
    let el =
        Isotropic::from_lame(Pressure::new::<pascal>(LAMBDA), Pressure::new::<pascal>(MU)).unwrap();
    let mut lin = ElasticProblem::new(
        &mesh,
        Analysis::PlaneStrain,
        ThermoelasticMaterial {
            elastic: el,
            alpha: 0.0,
            density: 1000.0,
        },
    );
    lin.fix_side(Side::Left, 0, |_| 0.0);
    lin.fix_side(Side::Left, 1, |_| 0.0);
    lin.traction(Side::Right, move |_, _| [0.0, t]);
    let sol = lin.solve().unwrap();
    let lin_u: Vec<f64> = sol.u.iter().flat_map(|v| [v[0], v[1]]).collect();
    let umax = lin_u.iter().fold(0.0f64, |m, v| m.max(v.abs()));
    let diff = nl
        .displacements()
        .iter()
        .zip(&lin_u)
        .fold(0.0f64, |m, (a, b)| m.max((a - b).abs()));
    println!("relative difference {}", diff / umax);
    assert!(diff / umax < 1e-4, "relative difference {}", diff / umax);
}

/// Manufactured solution with finite strains (|∇u| up to ≈ 0.3): the body
/// force b₀ = −Div P(F(X)) is formed from the exact gradient (divergence by
/// fourth-order central differences), u is prescribed on the boundary. L²
/// displacement errors converge at O(h²) for Q4 and O(h³) for Q9.
#[test]
fn manufactured_solution_converges_at_optimal_order() {
    let amp = 0.1;
    let exact = move |x: [f64; 2]| {
        [
            amp * (PI * x[0]).sin() * (1.0 + x[1] * x[1]),
            amp * (0.5 * PI * x[1]).sin() * (1.0 + x[0]),
        ]
    };
    let grad_f = move |x: [f64; 2]| {
        [
            [
                1.0 + amp * PI * (PI * x[0]).cos() * (1.0 + x[1] * x[1]),
                amp * (PI * x[0]).sin() * 2.0 * x[1],
            ],
            [
                amp * (0.5 * PI * x[1]).sin(),
                1.0 + amp * 0.5 * PI * (0.5 * PI * x[1]).cos() * (1.0 + x[0]),
            ],
        ]
    };
    let body = move |x: [f64; 2]| {
        let m = mat();
        let h = 1e-3;
        let mut b = [0.0; 2];
        for jj in 0..2 {
            let at = |d: f64| {
                let mut y = x;
                y[jj] += d;
                m.piola(&grad_f(y)).0
            };
            let (p2, p1, m1, m2) = (at(2.0 * h), at(h), at(-h), at(-2.0 * h));
            for i in 0..2 {
                let d = (-p2[i][jj] + 8.0 * p1[i][jj] - 8.0 * m1[i][jj] + m2[i][jj]) / (12.0 * h);
                b[i] -= d;
            }
        }
        b
    };
    for (order, sizes, expected) in [(1usize, [4usize, 8, 16, 32], 2.0), (2, [4, 8, 16, 32], 3.0)] {
        let mut hs = Vec::new();
        let mut errs = Vec::new();
        for n in sizes {
            let mesh = Mesh::structured(order, n, n, distorted);
            let mut prob = HyperelasticProblem::new(&mesh, mat());
            for side in [Side::Bottom, Side::Right, Side::Top, Side::Left] {
                prob.fix_side(side, 0, move |x| exact(x)[0]);
                prob.fix_side(side, 1, move |x| exact(x)[1]);
            }
            prob.body_force(body);
            for s in 1..=4 {
                prob.step_to(s as f64 / 4.0).unwrap();
            }
            hs.push(1.0 / n as f64);
            errs.push(prob.l2_error(exact));
        }
        let orders = observed_orders(&hs, &errs);
        println!("p={order}: errors {errs:?}, orders {orders:?}");
        for p in &orders {
            assert!(
                (p - expected).abs() < 0.25,
                "p={order}: orders {orders:?}, errors {errs:?}"
            );
        }
    }
}
