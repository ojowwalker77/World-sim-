//! Frictionless contact of an elastic body with a rigid obstacle by an
//! active-set method on the finite-element model.
//!
//! Signorini conditions on the candidate surface (Kikuchi & Oden, *Contact
//! Problems in Elasticity*, SIAM 1988, ch. 2; Wriggers, *Computational
//! Contact Mechanics*, 2nd ed., Springer 2006, §5.2): with gap
//! g = z_obstacle(x) − (z + u_z) ≥ 0 measured along the surface normal
//! (here the +z direction of the body's top surface), contact pressure
//! p ≥ 0 and p g = 0. Active nodes have u_z = z_obstacle − z prescribed;
//! a node leaves the active set when its reaction becomes tensile and
//! joins when it penetrates. For linear elasticity the iteration
//! terminates in a finite number of steps; tangential motion is free
//! (frictionless).

use super::elasticity::{ElasticProblem, ElasticSolution};
use super::skyline::NotPositiveDefinite;

/// Result of a contact solve.
#[derive(Debug, Clone)]
pub struct ContactSolution {
    /// The elastic solution with the final active set.
    pub solution: ElasticSolution,
    /// Nodes in contact.
    pub active: Vec<usize>,
    /// Total contact force on the body, N (positive pushing in −z).
    pub force: f64,
    /// Active-set iterations used.
    pub iterations: usize,
}

/// Contact failure modes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ContactError {
    /// The linear system was singular.
    Singular(NotPositiveDefinite),
    /// The active set did not settle within the iteration limit.
    NoConvergence,
}

/// Solves frictionless contact between the candidate surface nodes
/// `candidates` (whose vertical direction is component 1) and a rigid
/// obstacle whose lower surface is z = `obstacle(x)` in the undeformed
/// frame (the body lies below it). The problem must otherwise be fully
/// supported.
pub fn solve_contact(
    problem: &mut ElasticProblem<'_>,
    candidates: &[usize],
    obstacle: impl Fn([f64; 2]) -> f64,
) -> Result<ContactSolution, ContactError> {
    let nodes = problem.mesh().nodes().to_vec();
    let gap0 = |n: usize| obstacle(nodes[n]) - nodes[n][1];
    // Start with the node of smallest initial gap.
    let mut active: Vec<bool> = vec![false; candidates.len()];
    let start = (0..candidates.len())
        .min_by(|&a, &b| gap0(candidates[a]).total_cmp(&gap0(candidates[b])))
        .expect("at least one candidate node");
    active[start] = true;
    for iter in 1..=200 {
        for (k, &n) in candidates.iter().enumerate() {
            if active[k] {
                problem.fix(n, 1, gap0(n));
            } else {
                problem.release(n, 1);
            }
        }
        let sol = problem.solve().map_err(ContactError::Singular)?;
        let mut changed = false;
        for (k, &n) in candidates.iter().enumerate() {
            if active[k] {
                // Reaction > 0 would mean the obstacle pulls the body.
                if sol.reactions[n][1] > 0.0 {
                    active[k] = false;
                    changed = true;
                }
            } else if sol.u[n][1] > gap0(n) {
                active[k] = true;
                changed = true;
            }
        }
        if !changed {
            let act: Vec<usize> = candidates
                .iter()
                .zip(&active)
                .filter(|(_, &a)| a)
                .map(|(&n, _)| n)
                .collect();
            let force = -act.iter().map(|&n| sol.reactions[n][1]).sum::<f64>();
            return Ok(ContactSolution {
                solution: sol,
                active: act,
                force,
                iterations: iter,
            });
        }
    }
    Err(ContactError::NoConvergence)
}
