//! Verification of the J-integral and stress intensity factors against the
//! handbook solution for a centre-cracked strip, path independence, and an
//! independent energy-release-rate check by virtual crack extension.

use worldsim_solids::analytic::k_center_crack_strip;
use worldsim_solids::elastic::Isotropic;
use worldsim_solids::fem::fracture::{effective_modulus, j_integral, k_from_g};
use worldsim_solids::fem::{
    Analysis, ElasticProblem, ElasticSolution, Mesh, Side, ThermoelasticMaterial,
};

const E: f64 = 66.5e9;
const NU: f64 = 0.31;

fn material() -> ThermoelasticMaterial {
    ThermoelasticMaterial {
        elastic: Isotropic::from_young_poisson(
            worldsim_units::prelude::Pressure::new::<worldsim_units::si::pressure::pascal>(E),
            NU,
        )
        .unwrap(),
        alpha: 0.0,
        density: 2620.0,
    }
}

/// Element edges in [0, 1] graded geometrically away from `x0` on both
/// sides, smallest size `h0`, growth `ratio`; `x0` is an edge.
fn graded_about(x0: f64, h0: f64, ratio: f64) -> Vec<f64> {
    let mut left = vec![x0];
    let mut h = h0;
    while *left.last().unwrap() > 1e-12 {
        let next = left.last().unwrap() - h;
        left.push(if next < 0.4 * h { 0.0 } else { next });
        h *= ratio;
    }
    left.reverse();
    let mut v = left;
    let mut h = h0;
    while *v.last().unwrap() < 1.0 - 1e-12 {
        let next = v.last().unwrap() + h;
        v.push(if 1.0 - next < 0.4 * h { 1.0 } else { next });
        h *= ratio;
    }
    v
}

/// Quarter model of a centre-cracked plate: half-width w, half-height hgt,
/// half crack length a on y = 0, remote tension s on the top edge.
fn cct(order: usize, a: f64, w: f64, hgt: f64, s: f64, h0: f64) -> (Mesh, ElasticSolution) {
    let sx = graded_about(a / w, h0 / w, 1.25);
    let mut ty = vec![0.0];
    let mut h = h0 / hgt;
    while *ty.last().unwrap() < 1.0 - 1e-12 {
        let next = ty.last().unwrap() + h;
        ty.push(if 1.0 - next < 0.4 * h { 1.0 } else { next });
        h *= 1.25;
    }
    let mesh = Mesh::graded(order, &sx, &ty, |p, q| [w * p, hgt * q]);
    let mut prob = ElasticProblem::new(&mesh, Analysis::PlaneStrain, material());
    prob.fix_side(Side::Left, 0, |_| 0.0);
    // Symmetry on the ligament only; the crack face x < a is free.
    for n in mesh.side_nodes(Side::Bottom) {
        if mesh.nodes()[n][0] >= a - 1e-12 * w {
            prob.fix(n, 1, 0.0);
        }
    }
    prob.traction(Side::Top, move |_, _| [0.0, s]);
    let sol = prob.solve().unwrap();
    (mesh, sol)
}

/// K_I of a centre crack (a/b = 0.2) from the domain J-integral matches the
/// handbook value (Tada, quoted accurate to 0.1 %) to 0.2 % with Q9
/// elements on three domains (path independence to 0.2 %).
#[test]
fn center_crack_k_matches_handbook_and_j_is_path_independent() {
    let (a, w, hgt, s) = (0.02, 0.1, 0.4, 10e6);
    let ep = effective_modulus(Analysis::PlaneStrain, E, NU);
    let k_ref = k_center_crack_strip(s, a, w);
    let (mesh, sol) = cct(2, a, w, hgt, s, a / 64.0);
    let mut ks = Vec::new();
    for (r_in, r_out) in [(0.0, 0.2 * a), (0.1 * a, 0.5 * a), (0.3 * a, 0.9 * a)] {
        let j = 2.0 * j_integral(&mesh, &sol, Analysis::PlaneStrain, [a, 0.0], r_in, r_out);
        ks.push(k_from_g(j, ep));
    }
    for k in &ks {
        assert!(
            (k / k_ref - 1.0).abs() < 2e-3,
            "K {k} vs {k_ref}, all {ks:?}"
        );
    }
    let spread = ks
        .iter()
        .fold(0.0f64, |m, k| m.max((k / ks[0] - 1.0).abs()));
    assert!(spread < 2e-3, "path dependence {spread}: {ks:?}");
}

/// Mesh refinement about the tip: the K error decreases monotonically for
/// both Q4 and Q9 and roughly halves per halving of the tip element with
/// Q9; Q4 converges more slowly (no singular elements) and is held to 1 %.
#[test]
fn center_crack_k_converges_under_tip_refinement() {
    let (a, w, hgt, s) = (0.02, 0.1, 0.4, 10e6);
    let ep = effective_modulus(Analysis::PlaneStrain, E, NU);
    let k_ref = k_center_crack_strip(s, a, w);
    for order in [1usize, 2] {
        let errs: Vec<f64> = [16.0, 32.0, 64.0]
            .iter()
            .map(|div| {
                let (mesh, sol) = cct(order, a, w, hgt, s, a / div);
                let j = 2.0
                    * j_integral(
                        &mesh,
                        &sol,
                        Analysis::PlaneStrain,
                        [a, 0.0],
                        0.1 * a,
                        0.5 * a,
                    );
                (k_from_g(j, ep) / k_ref - 1.0).abs()
            })
            .collect();
        assert!(
            errs[1] < errs[0] && errs[2] < errs[1],
            "p={order}: {errs:?}"
        );
        assert!(errs[2] < 1e-2, "p={order}: {errs:?}");
        if order == 2 {
            assert!(errs[1] / errs[2] > 1.6, "Q9 rate: {errs:?}");
        }
    }
}

/// Independent check: the energy release rate from the change of strain
/// energy with crack length under fixed load, G = (1/B) dU/d(2a) per tip …
/// for the quarter model G = 2 dU_q/da, equals J.
#[test]
fn energy_release_rate_by_virtual_crack_extension_equals_j() {
    let (a, w, hgt, s) = (0.02, 0.1, 0.4, 10e6);
    let h0 = a / 64.0;
    let (mesh, sol) = cct(2, a, w, hgt, s, h0);
    let j = 2.0
        * j_integral(
            &mesh,
            &sol,
            Analysis::PlaneStrain,
            [a, 0.0],
            0.1 * a,
            0.5 * a,
        );
    let da = 4.0 * h0;
    let u = |aa: f64| {
        let (m, so) = cct(2, aa, w, hgt, s, h0);
        so.strain_energy(&m)
    };
    let g = 2.0 * (u(a + da) - u(a - da)) / (2.0 * da);
    assert!((g / j - 1.0).abs() < 5e-3, "G {g} vs J {j}");
}
