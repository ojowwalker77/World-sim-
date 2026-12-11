//! Material-point verification of the return-mapping algorithms: exact
//! solutions along simple paths, consistency (f ≤ 0 after every update),
//! consistent tangents against finite differences, and triaxial strengths
//! against the closed-form Mohr–Coulomb envelope.

use worldsim_solids::elastic::Isotropic;
use worldsim_solids::plasticity::{
    ConeFit, Constitutive, DruckerPrager, MohrCoulomb, PlasticState, VonMises,
};
use worldsim_solids::tensor::Sym3;

fn rock() -> Isotropic {
    // Lac du Bonnet granite static moduli (Eberhardt et al. 1999).
    Isotropic::from_kg(66.5e9 / (3.0 * (1.0 - 0.62)), 66.5e9 / 2.62).unwrap()
}

/// Simple shear of a J2 solid with linear hardening: after yield,
/// γ_p = (Gγ − σ_y/√3)/(G + H/3) and τ = G(γ − γ_p), with H = H_iso + H_kin
/// for a monotonic path. Radial return is exact on this radial path, so one
/// large step and many small steps agree to round-off.
#[test]
fn von_mises_simple_shear_is_exact() {
    for (hi, hk) in [(0.0, 0.0), (5e9, 0.0), (2e9, 3e9)] {
        let m = VonMises {
            elastic: rock(),
            yield_stress: 200e6,
            isotropic_hardening: hi,
            kinematic_hardening: hk,
        };
        let g = m.elastic.g();
        let gamma_end = 0.02;
        let mut st = PlasticState::default();
        let mut tau = 0.0;
        for i in 1..=200 {
            let e = Sym3([0.0, 0.0, 0.0, 0.0, 0.0, gamma_end * i as f64 / 200.0]);
            let u = m.update(&e, &st);
            st = u.state;
            tau = u.stress.0[5];
            assert!(m.yield_function(&u.stress, &st) < 1e-6);
        }
        let gp = (g * gamma_end - m.yield_stress / 3f64.sqrt()) / (g + (hi + hk) / 3.0);
        let exact = g * (gamma_end - gp);
        assert!((tau / exact - 1.0).abs() < 1e-12, "τ {tau} vs {exact}");
        let one = m.update(
            &Sym3([0.0, 0.0, 0.0, 0.0, 0.0, gamma_end]),
            &PlasticState::default(),
        );
        assert!((one.stress.0[5] / exact - 1.0).abs() < 1e-12);
    }
}

fn fd_tangent(m: &dyn Constitutive, e: &Sym3, st: &PlasticState) -> [[f64; 6]; 6] {
    let h = 1e-8;
    let mut c = [[0.0; 6]; 6];
    for j in 0..6 {
        let mut ep = *e;
        ep.0[j] += h;
        let mut em = *e;
        em.0[j] -= h;
        let sp = m.update(&ep, st).stress;
        let sm = m.update(&em, st).stress;
        for i in 0..6 {
            c[i][j] = (sp.0[i] - sm.0[i]) / (2.0 * h);
        }
    }
    c
}

fn tangent_error(m: &dyn Constitutive, e: &Sym3, st: &PlasticState) -> f64 {
    let u = m.update(e, st);
    assert!(u.plastic, "test point must be plastic: {:?}", u.stress);
    let fd = fd_tangent(m, e, st);
    let scale = u.tangent.max_abs();
    let mut err: f64 = 0.0;
    for i in 0..6 {
        for j in 0..6 {
            err = err.max((u.tangent.0[i][j] - fd[i][j]).abs());
        }
    }
    err / scale
}

/// The analytic consistent tangents equal the derivative of the return map.
#[test]
fn consistent_tangents_match_finite_differences() {
    let pre = PlasticState {
        plastic_strain: Sym3([1e-4, -5e-5, -5e-5, 2e-5, 0.0, 1e-5]),
        eq_plastic_strain: 1e-4,
        back_stress: Sym3([1e6, -5e5, -5e5, 0.0, 2e5, 0.0]),
    };
    let e = Sym3([3e-3, -1e-3, 5e-4, 2e-3, -1e-3, 4e-3]);
    let j2 = VonMises {
        elastic: rock(),
        yield_stress: 150e6,
        isotropic_hardening: 4e9,
        kinematic_hardening: 2e9,
    };
    assert!(tangent_error(&j2, &e, &pre) < 1e-6);
    let dp = DruckerPrager::from_mohr_coulomb(
        rock(),
        30e6,
        1e9,
        40f64.to_radians(),
        15f64.to_radians(),
        ConeFit::OuterEdges,
    );
    let pre_dp = PlasticState {
        back_stress: Sym3::ZERO,
        ..pre
    };
    // Smooth cone (compressive state).
    let ec = Sym3([-4e-3, 1e-3, 1e-3, 2e-3, 0.0, 1e-3]);
    assert!(tangent_error(&dp, &ec, &pre_dp) < 1e-6);
    // Apex (hydrostatic tension beyond the cone tip).
    let ea = Sym3([2e-3, 2e-3, 2e-3, 1e-6, 0.0, 0.0]);
    assert!(tangent_error(&dp, &ea, &pre_dp) < 1e-6);
}

/// After any plastic update the stress lies on the yield surface (f = 0 to
/// round-off) and never outside it.
#[test]
fn returns_are_consistent_for_random_strains() {
    let mut seed: u64 = 0x9E3779B97F4A7C15;
    let mut rnd = || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed >> 11) as f64 / (1u64 << 53) as f64 * 2.0 - 1.0
    };
    let models: Vec<Box<dyn Constitutive>> = vec![
        Box::new(VonMises {
            elastic: rock(),
            yield_stress: 150e6,
            isotropic_hardening: 2e9,
            kinematic_hardening: 1e9,
        }),
        Box::new(DruckerPrager::from_mohr_coulomb(
            rock(),
            25e6,
            5e8,
            35f64.to_radians(),
            10f64.to_radians(),
            ConeFit::PlaneStrain,
        )),
        Box::new(MohrCoulomb {
            elastic: rock(),
            cohesion: 25e6,
            hardening: 5e8,
            phi: 35f64.to_radians(),
            psi: 35f64.to_radians(),
        }),
        Box::new(MohrCoulomb {
            elastic: rock(),
            cohesion: 25e6,
            hardening: 0.0,
            phi: 30f64.to_radians(),
            psi: 5f64.to_radians(),
        }),
    ];
    for m in &models {
        let mut plastic = 0;
        for _ in 0..2000 {
            let e = Sym3([0.0; 6].map(|_| 4e-3 * rnd()));
            let u = m.update(&e, &PlasticState::default());
            let f = m.yield_function(&u.stress, &u.state);
            let scale = 1e-8 * (25e6 + u.stress.0.iter().map(|v| v.abs()).sum::<f64>());
            assert!(f <= scale, "f = {f} after update");
            if u.plastic {
                plastic += 1;
                assert!(f.abs() <= scale, "plastic step not on surface: f = {f}");
            }
        }
        assert!(plastic > 500, "too few plastic samples: {plastic}");
    }
}

/// Triaxial test driver: axial strain εa prescribed, lateral stresses held
/// at −p_c by Newton iteration on the lateral strain using the consistent
/// tangent. Returns the final axial stress.
fn triaxial(m: &dyn Constitutive, pc: f64, ea_end: f64, steps: usize) -> f64 {
    let mut st = PlasticState::default();
    let mut el = 0.0; // lateral strain (both directions, by symmetry)
    let mut sa = 0.0;
    for i in 1..=steps {
        let ea = ea_end * i as f64 / steps as f64;
        for _ in 0..50 {
            let e = Sym3([el, el, ea, 0.0, 0.0, 0.0]);
            let u = m.update(&e, &st);
            let r = u.stress.0[0] + pc;
            let d = u.tangent.0[0][0] + u.tangent.0[0][1];
            if r.abs() < 1e-6 * pc.max(1e6) {
                break;
            }
            el -= r / d;
        }
        let u = m.update(&Sym3([el, el, ea, 0.0, 0.0, 0.0]), &st);
        st = u.state;
        sa = u.stress.0[2];
    }
    sa
}

/// Perfectly plastic triaxial compression strength equals the Mohr–Coulomb
/// envelope σ_a = −(p_c N + 2c√N), N = (1 + sin φ)/(1 − sin φ), for
/// Mohr–Coulomb and for the Drucker–Prager cone through the outer edges
/// (Jaeger, Cook & Zimmerman, *Fundamentals of Rock Mechanics*, 4th ed.,
/// Blackwell 2007, §4.5).
#[test]
fn triaxial_compression_strength_matches_mohr_coulomb() {
    let (c, phi) = (30e6, 45f64.to_radians());
    let n = (1.0 + phi.sin()) / (1.0 - phi.sin());
    for pc in [0.0, 20e6, 100e6] {
        let exact = -(pc * n + 2.0 * c * n.sqrt());
        let mc = MohrCoulomb {
            elastic: rock(),
            cohesion: c,
            hardening: 0.0,
            phi,
            psi: 10f64.to_radians(),
        };
        let dp = DruckerPrager::from_mohr_coulomb(
            rock(),
            c,
            0.0,
            phi,
            10f64.to_radians(),
            ConeFit::OuterEdges,
        );
        for (name, m) in [
            ("MC", &mc as &dyn Constitutive),
            ("DP", &dp as &dyn Constitutive),
        ] {
            let sa = triaxial(m, pc, -0.02, 400);
            assert!(
                (sa / exact - 1.0).abs() < 1e-8,
                "{name} p_c {pc}: {sa} vs {exact}"
            );
        }
    }
}

/// With φ = 0 Mohr–Coulomb is Tresca: in pure shear the strength is c.
#[test]
fn mohr_coulomb_reduces_to_tresca() {
    let mc = MohrCoulomb {
        elastic: rock(),
        cohesion: 50e6,
        hardening: 0.0,
        phi: 0.0,
        psi: 0.0,
    };
    let u = mc.update(
        &Sym3([0.0, 0.0, 0.0, 0.0, 0.0, 0.01]),
        &PlasticState::default(),
    );
    assert!((u.stress.0[5] / 50e6 - 1.0).abs() < 1e-10, "{:?}", u.stress);
}
