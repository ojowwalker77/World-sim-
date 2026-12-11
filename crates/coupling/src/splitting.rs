//! Operator splitting.
//!
//! A coupled evolution dy/dt = A₁(y) + A₂(y) + … + Aₙ(y), where each Aᵢ is
//! one physics (transport, reaction, phase change, …) with its own solver,
//! is advanced over a step h by composing the sub-flows φᵢ(h) of the
//! separate problems dy/dt = Aᵢ(y):
//!
//! - **Lie–Trotter** (Trotter 1959): φₙ(h) ∘ … ∘ φ₁(h). Global error O(h)
//!   unless the operators commute.
//! - **Strang** (Strang 1968), symmetric: φ₁(h/2) ∘ … ∘ φₙ₋₁(h/2) ∘ φₙ(h)
//!   ∘ φₙ₋₁(h/2) ∘ … ∘ φ₁(h/2). Global error O(h²).
//! - **Triple jump** (Yoshida 1990; Suzuki 1990): S(w₁h) ∘ S(w₀h) ∘ S(w₁h)
//!   with S the Strang step, w₁ = 1/(2 − 2^{1/3}), w₀ = 1 − 2w₁. Global
//!   error O(h⁴). w₀ < 0, so it runs every sub-flow *backwards in time*
//!   for part of the step. Sheng (1989) and Goldman & Kaper (1996) proved
//!   that every splitting of order > 2 with real coefficients needs a
//!   negative step in each operator, so the triple jump is only valid for
//!   reversible sub-flows (Hamiltonian, advection, linear oscillation);
//!   a diffusive or reactive sub-flow integrated backwards is ill-posed.
//!   [`SplittingInfo::backward_substeps`] flags this.
//!
//! Sources: H. F. Trotter, Proc. AMS 10 (1959) 545–551; G. Strang, SIAM J.
//! Numer. Anal. 5 (1968) 506–517; H. Yoshida, Phys. Lett. A 150 (1990)
//! 262–268; M. Suzuki, Phys. Lett. A 146 (1990) 319–323; Q. Sheng, IMA J.
//! Numer. Anal. 9 (1989) 199–212; D. Goldman, T. J. Kaper, SIAM J. Numer.
//! Anal. 33 (1996) 349–367; R. I. McLachlan, G. R. W. Quispel, Acta Numerica
//! 11 (2002) 341–434; W. Hundsdorfer, J. G. Verwer, *Numerical Solution of
//! Time-Dependent Advection–Diffusion–Reaction Equations*, Springer (2003),
//! ch. IV.
//!
//! The splitting error adds to the sub-solvers' own errors: the composite
//! order is min(splitting order, sub-solver orders), which the tests check
//! with exact sub-flows.

/// One physics' solver, advancing a shared state by `dt` from time `t`.
///
/// `dt` may be negative only for schemes with
/// [`SplittingInfo::backward_substeps`]; a sub-flow that cannot run
/// backwards should panic rather than return a wrong state.
pub trait SubFlow<S: ?Sized> {
    /// Advances `state` from `t` to `t + dt` under this physics alone.
    fn advance(&mut self, state: &mut S, t: f64, dt: f64);
}

impl<S: ?Sized, F: FnMut(&mut S, f64, f64)> SubFlow<S> for F {
    fn advance(&mut self, state: &mut S, t: f64, dt: f64) {
        self(state, t, dt)
    }
}

/// Declared properties of a splitting scheme.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SplittingInfo {
    /// Short name.
    pub name: &'static str,
    /// Order p of the global splitting error, O(hᵖ), for general
    /// non-commuting operators.
    pub order: u32,
    /// Runs some sub-flows with negative time steps.
    pub backward_substeps: bool,
    /// Where the scheme comes from.
    pub reference: &'static str,
}

/// A splitting scheme.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Splitting {
    /// Lie–Trotter, first order.
    Lie,
    /// Strang, symmetric, second order.
    Strang,
    /// Yoshida/Suzuki triple jump of Strang steps, fourth order, needs
    /// reversible sub-flows.
    TripleJump,
}

impl Splitting {
    /// Declared properties, checked by the test suite.
    pub fn info(self) -> SplittingInfo {
        match self {
            Splitting::Lie => SplittingInfo {
                name: "Lie–Trotter",
                order: 1,
                backward_substeps: false,
                reference: "Trotter, Proc. AMS 10 (1959) 545",
            },
            Splitting::Strang => SplittingInfo {
                name: "Strang",
                order: 2,
                backward_substeps: false,
                reference: "Strang, SIAM J. Numer. Anal. 5 (1968) 506",
            },
            Splitting::TripleJump => SplittingInfo {
                name: "Yoshida–Suzuki triple jump",
                order: 4,
                backward_substeps: true,
                reference:
                    "Yoshida, Phys. Lett. A 150 (1990) 262; Suzuki, Phys. Lett. A 146 (1990) 319",
            },
        }
    }

    /// Advances `state` from `t` to `t + dt` by composing the sub-flows in
    /// the order given.
    pub fn step<S: ?Sized>(
        self,
        flows: &mut [&mut dyn SubFlow<S>],
        state: &mut S,
        t: f64,
        dt: f64,
    ) {
        assert!(!flows.is_empty(), "nothing to split");
        match self {
            Splitting::Lie => {
                for f in flows.iter_mut() {
                    f.advance(state, t, dt);
                }
            }
            Splitting::Strang => strang(flows, state, t, dt),
            Splitting::TripleJump => {
                let w1 = 1.0 / (2.0 - 2f64.cbrt());
                let w0 = 1.0 - 2.0 * w1;
                strang(flows, state, t, w1 * dt);
                strang(flows, state, t + w1 * dt, w0 * dt);
                strang(flows, state, t + (w1 + w0) * dt, w1 * dt);
            }
        }
    }
}

/// Symmetric Strang composition of n sub-flows.
fn strang<S: ?Sized>(flows: &mut [&mut dyn SubFlow<S>], state: &mut S, t: f64, dt: f64) {
    let n = flows.len();
    let half = 0.5 * dt;
    for f in flows[..n - 1].iter_mut() {
        f.advance(state, t, half);
    }
    flows[n - 1].advance(state, t, dt);
    for f in flows[..n - 1].iter_mut().rev() {
        f.advance(state, t + half, half);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn strang_order_of_calls() {
        let mut log: Vec<(char, f64, f64)> = Vec::new();
        let mut a = |s: &mut Vec<(char, f64, f64)>, t: f64, h: f64| s.push(('a', t, h));
        let mut b = |s: &mut Vec<(char, f64, f64)>, t: f64, h: f64| s.push(('b', t, h));
        let mut c = |s: &mut Vec<(char, f64, f64)>, t: f64, h: f64| s.push(('c', t, h));
        Splitting::Strang.step(&mut [&mut a, &mut b, &mut c], &mut log, 1.0, 0.5);
        assert_eq!(
            log,
            vec![
                ('a', 1.0, 0.25),
                ('b', 1.0, 0.25),
                ('c', 1.0, 0.5),
                ('b', 1.25, 0.25),
                ('a', 1.25, 0.25)
            ]
        );
    }

    #[test]
    fn triple_jump_weights_sum_to_one() {
        let mut total = 0.0;
        let mut a = |s: &mut f64, _t: f64, h: f64| *s += h;
        Splitting::TripleJump.step(&mut [&mut a], &mut total, 0.0, 1.0);
        assert!((total - 1.0).abs() < 1e-15);
    }
}
