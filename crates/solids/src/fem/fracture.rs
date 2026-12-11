//! Linear elastic fracture mechanics: the J-integral by the equivalent
//! domain integral, and stress intensity factors from it.
//!
//! Rice's path-independent integral J = ∫_Γ (W n₁ − σ_ij n_j ∂u_i/∂x₁) ds
//! (Rice, *J. Appl. Mech.* 35, 379 (1968)) equals the energy release rate
//! G of a crack in a linear elastic body, and in mode I
//! G = K_I² / E′ with E′ = E (plane stress) or E/(1 − ν²) (plane strain)
//! (Irwin, *J. Appl. Mech.* 24, 361 (1957)). For finite elements it is
//! evaluated as the equivalent domain integral
//!
//! ```text
//! J = ∫_A (σ_ij ∂u_i/∂x₁ − W δ_1j) ∂q/∂x_j dA
//! ```
//!
//! with q = 1 at the tip and 0 on the outer edge of the domain (Li, Shih &
//! Needleman, *Eng. Fract. Mech.* 21, 405 (1985); Shih, Moran & Nakamura,
//! *Int. J. Fract.* 30, 79 (1986)). x₁ is the crack-propagation direction.
//! No body force, thermal strain or crack-face traction is included.
//!
//! Kernel units: J in J m⁻² (N m⁻¹), K in Pa m^½.

use super::elasticity::{Analysis, ElasticSolution};
use super::mesh::Mesh;
use super::shape::{gauss_square, map_point};

/// Evaluates J for a crack whose tip is at `tip` and which runs in the +x
/// direction, using the plateau weight q(r) = 1 for r ≤ r_in, linear to 0 at
/// r_out, interpolated from nodal values (r is the distance to the tip).
/// Plane problems only. Returns J for the modelled region; for a model
/// that uses the symmetry plane of a mode I crack, the full-body value is
/// twice this.
pub fn j_integral(
    mesh: &Mesh,
    sol: &ElasticSolution,
    analysis: Analysis,
    tip: [f64; 2],
    r_in: f64,
    r_out: f64,
) -> f64 {
    assert!(
        analysis != Analysis::Axisymmetric,
        "the domain J-integral here is for plane problems"
    );
    assert!(r_out > r_in && r_in >= 0.0);
    let qn: Vec<f64> = mesh
        .nodes()
        .iter()
        .map(|x| {
            let r = (x[0] - tip[0]).hypot(x[1] - tip[1]);
            ((r_out - r) / (r_out - r_in)).clamp(0.0, 1.0)
        })
        .collect();
    let p = mesh.order();
    let mut j = 0.0;
    for (e, conn) in mesh.elements().iter().enumerate() {
        let qe: Vec<f64> = conn.iter().map(|&n| qn[n]).collect();
        if qe.iter().all(|&v| v == qe[0]) {
            continue; // ∇q = 0 in this element
        }
        let coords = mesh.element_coords(e);
        for (pt, w) in gauss_square(p + 1) {
            let mp = map_point(p, &coords, pt[0], pt[1]);
            let da = w * mp.det_j;
            let mut gq = [0.0; 2];
            let mut gu = [[0.0; 2]; 2]; // gu[i][k] = ∂u_i/∂x_k
            for (a, &node) in conn.iter().enumerate() {
                for k in 0..2 {
                    gq[k] += mp.grad[a][k] * qe[a];
                    for i in 0..2 {
                        gu[i][k] += mp.grad[a][k] * sol.u[node][i];
                    }
                }
            }
            let (eps, sig, _) = sol.strain_stress_at(mesh, e, pt[0], pt[1]);
            let w_density = 0.5 * (0..4).map(|k| sig[k] * eps[k]).sum::<f64>();
            let s = [[sig[0], sig[3]], [sig[3], sig[1]]];
            for jj in 0..2 {
                let mut t = 0.0;
                for i in 0..2 {
                    t += s[i][jj] * gu[i][0];
                }
                if jj == 0 {
                    t -= w_density;
                }
                j += t * gq[jj] * da;
            }
        }
    }
    j
}

/// Effective modulus E′ for converting between G and K_I.
pub fn effective_modulus(analysis: Analysis, e: f64, nu: f64) -> f64 {
    match analysis {
        Analysis::PlaneStress => e,
        _ => e / (1.0 - nu * nu),
    }
}

/// Mode I stress intensity factor from the energy release rate,
/// K_I = √(E′ G).
pub fn k_from_g(g: f64, e_prime: f64) -> f64 {
    (e_prime * g).sqrt()
}
