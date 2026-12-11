//! Boundary-value verification of the elastoplastic finite-element solver
//! against exact limit loads of perfect plasticity. Tolerances are those
//! pre-registered in `docs/models/plasticity.md`.

use std::f64::consts::{FRAC_PI_2, PI};
use worldsim_solids::analytic::LameCylinder;
use worldsim_solids::elastic::Isotropic;
use worldsim_solids::fem::{Analysis, Mesh, PlasticProblem, Side};
use worldsim_solids::plasticity::{
    ConeFit, Constitutive, DruckerPrager, LinearElastic, MohrCoulomb, VonMises,
};

fn iso(e: f64, nu: f64) -> Isotropic {
    Isotropic::from_kg(e / (3.0 * (1.0 - 2.0 * nu)), e / (2.0 * (1.0 + nu))).unwrap()
}

/// Thick cylinder (plane strain) loaded by an imposed bore displacement.
/// Returns (bore pressure, bore displacement) pairs.
fn cylinder<M: Constitutive>(mat: M, n: usize, ua: f64, steps: usize) -> Vec<(f64, f64)> {
    let (a, b) = (0.1, 0.2);
    let mesh = Mesh::structured(1, n, n, |s, t| {
        let r = a + (b - a) * s;
        [r * (FRAC_PI_2 * t).cos(), r * (FRAC_PI_2 * t).sin()]
    });
    let mut prob = PlasticProblem::new(&mesh, Analysis::PlaneStrain, mat);
    prob.fix_side(Side::Bottom, 1, |_| 0.0);
    prob.fix_side(Side::Top, 0, |_| 0.0);
    for node in mesh.side_nodes(Side::Left) {
        let x = mesh.nodes()[node];
        let r = x[0].hypot(x[1]);
        prob.fix(node, 0, ua * x[0] / r);
        prob.fix(node, 1, ua * x[1] / r);
    }
    let bore = mesh.side_nodes(Side::Left);
    let mut out = Vec::new();
    for i in 1..=steps {
        let lam = i as f64 / steps as f64;
        prob.step_to(lam).expect("step converges");
        // Radial reaction on the bore = pressure × bore arc length a π/2.
        let mut fr = 0.0;
        for &node in &bore {
            let x = mesh.nodes()[node];
            let r = x[0].hypot(x[1]);
            let rf = prob.reaction(&[node]);
            fr += (rf[0] * x[0] + rf[1] * x[1]) / r;
        }
        out.push((fr / (a * FRAC_PI_2), lam * ua));
    }
    out
}

/// Elastic check of the B̄ solver: the bore pressure for an imposed bore
/// displacement matches Lamé within the Q4 discretisation error.
#[test]
fn bbar_elastic_cylinder_matches_lame() {
    let (e, nu) = (200e9, 0.3);
    let ua = 1e-5;
    let p = cylinder(LinearElastic(iso(e, nu)), 16, ua, 1)[0].0;
    let unit = LameCylinder {
        a: 0.1,
        b: 0.2,
        pa: 1.0,
        pb: 0.0,
    };
    let exact = ua / unit.u_plane_strain(0.1, e, nu);
    assert!((p / exact - 1.0).abs() < 2e-3, "p {p} vs Lamé {exact}");
}

/// Perfectly plastic von Mises cylinder: as the bore is expanded the
/// pressure rises to the exact collapse pressure
/// p_lim = (2/√3) σ_y ln(b/a) (Hill, *The Mathematical Theory of
/// Plasticity*, OUP 1950, ch. V §2), monotonically and without exceeding it
/// by more than the discretisation error. Newton converges in few
/// iterations thanks to the consistent tangent.
#[test]
fn thick_cylinder_reaches_hill_collapse_pressure() {
    let (e, nu, sy) = (200e9, 0.3, 240e6);
    let mat = VonMises {
        elastic: iso(e, nu),
        yield_stress: sy,
        isotropic_hardening: 0.0,
        kinematic_hardening: 0.0,
    };
    let p_lim = 2.0 / 3f64.sqrt() * sy * 2f64.ln();
    let curve = cylinder(mat, 16, 1.5e-3, 30);
    let (p_end, _) = *curve.last().unwrap();
    assert!(
        (p_end / p_lim - 1.0).abs() < 0.01,
        "p_end {p_end} vs p_lim {p_lim}"
    );
    for w in curve.windows(2) {
        assert!(
            w[1].0 >= w[0].0 * (1.0 - 1e-9),
            "pressure must not drop: {w:?}"
        );
    }
    assert!(curve.iter().all(|(p, _)| *p < p_lim * 1.01));
}

/// Smooth rigid strip footing on a weightless perfectly plastic half-space
/// (plane strain): bearing pressure versus settlement approaches Prandtl's
/// limit q = c N_c, with N_c = 2 + π for von Mises/Tresca (c = σ_y/√3) and
/// N_c = (N_q − 1) cot φ, N_q = e^{π tan φ} tan²(π/4 + φ/2) for associated
/// Mohr–Coulomb and the plane-strain-matched Drucker–Prager cone (Prandtl,
/// *Z. Angew. Math. Mech.* 1, 15 (1921); Chen, *Limit Analysis and Soil
/// Plasticity*, Elsevier 1975, §§3.7, 6.3; de Souza Neto et al. 2008,
/// §§7.5.4, 8.4.2).
fn footing<M: Constitutive>(mat: M, settle: f64, steps: usize, nu: usize, w: f64) -> f64 {
    let b = 1.0; // footing half-width
                 // x: `nu` uniform elements under the footing, then geometric growth.
    let nf = nu as f64;
    let mut sx: Vec<f64> = (0..=nu).map(|i| i as f64 / nf * b / w).collect();
    let mut h = b / w / nf;
    while *sx.last().unwrap() < 1.0 - 1e-12 {
        h *= 1.2;
        let next = (sx.last().unwrap() + h).min(1.0);
        sx.push(if 1.0 - next < 0.4 * h { 1.0 } else { next });
    }
    // Depth: fine near the surface (t = 1).
    let mut dt: Vec<f64> = vec![0.0];
    let mut h = b / w / nf;
    while *dt.last().unwrap() < 1.0 - 1e-12 {
        let next = (dt.last().unwrap() + h).min(1.0);
        dt.push(if 1.0 - next < 0.4 * h { 1.0 } else { next });
        h *= 1.2;
    }
    let ty: Vec<f64> = dt.iter().rev().map(|v| 1.0 - v).collect();
    let mesh = Mesh::graded(1, &sx, &ty, |s, t| [w * s, -w * (1.0 - t)]);
    let mut prob = PlasticProblem::new(&mesh, Analysis::PlaneStrain, mat);
    prob.fix_side(Side::Left, 0, |_| 0.0);
    prob.fix_side(Side::Right, 0, |_| 0.0);
    prob.fix_side(Side::Bottom, 0, |_| 0.0);
    prob.fix_side(Side::Bottom, 1, |_| 0.0);
    let under: Vec<usize> = mesh
        .side_nodes(Side::Top)
        .into_iter()
        .filter(|&n| mesh.nodes()[n][0] <= b + 1e-12)
        .collect();
    for &n in &under {
        prob.fix(n, 1, -settle);
    }
    let mut q = 0.0;
    for i in 1..=steps {
        let lam = i as f64 / steps as f64;
        let rep = prob.step_to(lam).expect("footing step converges");
        q = -prob.reaction(&under)[1] / b;
        let _ = rep;
    }
    q
}

/// Collapse loads of displacement-based elements converge to the exact
/// limit load from above as the mesh is refined, slowly for frictional
/// materials (Sloan & Randolph, *Int. J. Numer. Anal. Methods Geomech.* 6,
/// 47 (1982)). The tests therefore refine the mesh under the footing
/// (12, 24, 48 elements across the half-width) and require monotone
/// convergence towards Prandtl's value; see the model card for the
/// tolerances and their history.
fn footing_study<M: Constitutive + Copy>(mat: M, settle: f64, exact: f64) -> Vec<f64> {
    [12usize, 24, 48]
        .iter()
        .map(|&n| footing(mat, settle, 60, n, 10.0) / exact - 1.0)
        .collect()
}

#[test]
fn prandtl_footing_von_mises() {
    let c = 100e3;
    let mat = VonMises {
        elastic: iso(1e7, 0.3),
        yield_stress: 3f64.sqrt() * c,
        isotropic_hardening: 0.0,
        kinematic_hardening: 0.0,
    };
    let e = footing_study(mat, 0.6, (2.0 + PI) * c);
    assert!(e[0] > e[1] && e[1] > e[2] && e[2] > 0.0, "{e:?}");
    assert!(e[2] < 0.015, "{e:?}");
    // Richardson extrapolation from the three meshes.
    let p = ((e[0] - e[1]) / (e[1] - e[2])).ln() / 2f64.ln();
    let e_inf = e[2] - (e[1] - e[2]) / (2f64.powf(p) - 1.0);
    assert!(
        e_inf.abs() < 0.005,
        "extrapolated error {e_inf}, errors {e:?}"
    );
}

#[test]
fn prandtl_footing_mohr_coulomb_and_matched_drucker_prager() {
    let (c, phi) = (100e3, 20f64.to_radians());
    let nq = (PI * phi.tan()).exp() * (PI / 4.0 + phi / 2.0).tan().powi(2);
    let exact = (nq - 1.0) / phi.tan() * c;
    let el = iso(1e7, 0.3);
    let mc = MohrCoulomb {
        elastic: el,
        cohesion: c,
        hardening: 0.0,
        phi,
        psi: phi,
    };
    let dp = DruckerPrager::from_mohr_coulomb(el, c, 0.0, phi, phi, ConeFit::PlaneStrain);
    let emc = footing_study(mc, 1.2, exact);
    let edp = footing_study(dp, 1.2, exact);
    for e in [&emc, &edp] {
        assert!(e[0] > e[1] && e[1] > e[2] && e[2] > 0.0, "{e:?}");
        assert!(e[2] < 0.06, "{e:?}");
    }
    eprintln!("MC errors {emc:?}, DP errors {edp:?}");
}
