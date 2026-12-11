//! Conjugate heat transfer: two bodies exchanging heat through a shared
//! interface, each advanced by its own solver.
//!
//! At a perfect-contact interface Γ both temperature and normal heat flux
//! are continuous (Carslaw & Jaeger 1959, §1.9):
//!
//! ```text
//! T_a = T_b,     k_a ∂T_a/∂n = k_b ∂T_b/∂n     on Γ.
//! ```
//!
//! Partitioned solvers enforce one condition on each side
//! (Dirichlet–Neumann): the *Dirichlet* body is given the interface
//! temperature and returns the heat flux it conducts; the *Neumann* body
//! is given that flux and returns the interface temperature it implies.
//!
//! - [`Coupling::Monolithic`] solves both bodies as one system: the
//!   reference.
//! - [`Coupling::Staggered`] does one Dirichlet–Neumann pass per step
//!   ("loosely coupled"), using the interface temperature from the previous
//!   step. Giles (1997) showed that its stability depends on the ratio r of
//!   the interface cells' heat capacities, r = C_Dirichlet / C_Neumann:
//!   stable for small r, unstable for large r. The rule that follows: give
//!   the temperature to the body with the *smaller* interface heat capacity
//!   (the fluid, for a gas against a solid) and the flux to the larger.
//! - [`Coupling::Iterated`] repeats the Dirichlet–Neumann pass within the
//!   step until the interface temperature changes by less than a
//!   tolerance ("strongly coupled"), accelerated by the secant (Aitken Δ²)
//!   update, which for this scalar interface is the Irons–Tuck/Aitken
//!   relaxation of Küttler & Wall (2008). Converged, it reproduces the
//!   monolithic solution and is stable for either assignment.
//!
//! In every partitioned variant the energy that leaves the Dirichlet body
//! is handed to the Neumann body as the same number, so the pair conserves
//! energy exactly in every step; the coupling error shows up only as a
//! temperature jump across Γ ([`StepReport::interface_residual`]).
//!
//! Sources: M. B. Giles, "Stability analysis of numerical interface
//! boundary conditions for parabolic equations", Oxford University
//! Computing Laboratory NA report 95/12 (1997),
//! <https://people.maths.ox.ac.uk/~gilesm/files/NA-95-12.pdf>, §4;
//! B. M. Irons, R. C. Tuck, Int. J. Numer. Meth. Eng. 1 (1969) 275–277;
//! U. Küttler, W. A. Wall, "Fixed-point fluid–structure interaction solvers
//! with dynamic relaxation", Comput. Mech. 43 (2008) 61–72,
//! doi:10.1007/s00466-008-0255-5.

use crate::conduction::{BoundaryExchange, Slab, StepBoundary};

/// Which body.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Body {
    /// The body on the left of the interface.
    Left,
    /// The body on the right of the interface.
    Right,
}

/// How the two bodies are advanced together.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Coupling {
    /// One linear system for both bodies.
    Monolithic,
    /// One Dirichlet–Neumann pass per step.
    Staggered {
        /// The body that receives the interface temperature.
        dirichlet: Body,
    },
    /// Dirichlet–Neumann passes until the interface temperature converges.
    Iterated {
        /// The body that receives the interface temperature.
        dirichlet: Body,
        /// Convergence tolerance on the interface temperature, K.
        tolerance: f64,
        /// Iteration limit; the step panics if it is reached.
        max_iterations: usize,
    },
}

/// Condition at a body's outer face (away from the interface).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum OuterBoundary {
    /// No heat crosses.
    Insulated,
    /// Fixed temperature, K.
    Temperature(f64),
}

impl OuterBoundary {
    fn step(self) -> StepBoundary {
        match self {
            OuterBoundary::Insulated => StepBoundary::Insulated,
            OuterBoundary::Temperature(t) => StepBoundary::Temperature { start: t, end: t },
        }
    }
}

/// What happened in one coupled step.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StepReport {
    /// Dirichlet–Neumann passes made (1 for staggered, 0 for monolithic).
    pub iterations: usize,
    /// Interface temperature mismatch at the end of the step, K: the
    /// temperature implied by the Neumann body minus the one given to the
    /// Dirichlet body. Zero for monolithic.
    pub interface_residual: f64,
    /// Heat that crossed the interface from left to right, J m⁻².
    pub interface_heat: f64,
    /// Heat that entered through the two outer faces, J m⁻².
    pub outer_heat: f64,
}

/// Two slabs in perfect thermal contact: `left`'s right face touches
/// `right`'s left face.
#[derive(Debug, Clone)]
pub struct ConjugatePair {
    left: Slab,
    right: Slab,
    outer_left: OuterBoundary,
    outer_right: OuterBoundary,
    coupling: Coupling,
    theta: f64,
    /// Temperature the Dirichlet body had on Γ at the current time, K.
    dirichlet_wall: f64,
    /// Temperature implied on Γ by the Neumann body at the current time, K.
    neumann_wall: f64,
    time: f64,
}

impl ConjugatePair {
    /// Couples two slabs. `theta` is the θ-method parameter both bodies
    /// use (½ Crank–Nicolson, 1 backward Euler).
    pub fn new(
        left: Slab,
        right: Slab,
        outer_left: OuterBoundary,
        outer_right: OuterBoundary,
        coupling: Coupling,
        theta: f64,
    ) -> Self {
        // The interface temperature consistent with the initial cells:
        // flux continuity across the two half cells.
        let ga = left.line().right_conductance();
        let gb = right.line().left_conductance();
        let ta = *left.temperatures().last().expect("non-empty");
        let tb = right.temperatures()[0];
        let tw = (ga * ta + gb * tb) / (ga + gb);
        Self {
            left,
            right,
            outer_left,
            outer_right,
            coupling,
            theta,
            dirichlet_wall: tw,
            neumann_wall: tw,
            time: 0.0,
        }
    }

    /// The left body.
    pub fn left(&self) -> &Slab {
        &self.left
    }

    /// The right body.
    pub fn right(&self) -> &Slab {
        &self.right
    }

    /// Elapsed time, s.
    pub fn time(&self) -> f64 {
        self.time
    }

    /// Total heat content of both bodies, J m⁻².
    pub fn heat_content(&self) -> f64 {
        self.left.heat_content() + self.right.heat_content()
    }

    /// Current interface temperature, K (as implied by the Neumann body
    /// for partitioned coupling).
    pub fn interface_temperature(&self) -> f64 {
        self.neumann_wall
    }

    /// Advances both bodies by `dt` (s).
    pub fn step(&mut self, dt: f64) -> StepReport {
        let report = match self.coupling {
            Coupling::Monolithic => self.step_monolithic(dt),
            Coupling::Staggered { dirichlet } => {
                let guess = self.neumann_wall;
                let pass = self.pass(dirichlet, dt, guess);
                self.accept(dirichlet, pass, 1)
            }
            Coupling::Iterated {
                dirichlet,
                tolerance,
                max_iterations,
            } => {
                let mut x0 = self.neumann_wall;
                let mut p0 = self.pass(dirichlet, dt, x0);
                let mut r0 = p0.implied_wall - x0;
                let mut it = 1;
                if r0.abs() > tolerance {
                    // First update without relaxation, then secant steps.
                    let mut x1 = x0 + r0;
                    loop {
                        let p1 = self.pass(dirichlet, dt, x1);
                        it += 1;
                        let r1 = p1.implied_wall - x1;
                        if r1.abs() <= tolerance {
                            p0 = p1;
                            break;
                        }
                        assert!(
                            it < max_iterations,
                            "interface iteration did not converge: residual {r1} K"
                        );
                        let x2 = x1 - r1 * (x1 - x0) / (r1 - r0);
                        x0 = x1;
                        r0 = r1;
                        x1 = x2;
                    }
                }
                self.accept(dirichlet, p0, it)
            }
        };
        self.time += dt;
        report
    }

    fn step_monolithic(&mut self, dt: f64) -> StepReport {
        let line = self.left.line().join(self.right.line());
        let na = self.left.temperatures().len();
        let mut t = self.left.temperatures().to_vec();
        t.extend_from_slice(self.right.temperatures());
        let e_right = self.right.heat_content();
        let (new, l, r) = line.step(
            &t,
            dt,
            self.theta,
            self.outer_left.step(),
            self.outer_right.step(),
        );
        self.left.set_temperatures(new[..na].to_vec());
        self.right.set_temperatures(new[na..].to_vec());
        let ga = self.left.line().right_conductance();
        let gb = self.right.line().left_conductance();
        let tw = (ga * new[na - 1] + gb * new[na]) / (ga + gb);
        self.dirichlet_wall = tw;
        self.neumann_wall = tw;
        StepReport {
            iterations: 0,
            interface_residual: 0.0,
            interface_heat: self.right.heat_content() - e_right - r.heat,
            outer_heat: l.heat + r.heat,
        }
    }

    /// One Dirichlet–Neumann pass with interface temperature `wall` at the
    /// end of the step.
    fn pass(&self, dirichlet: Body, dt: f64, wall: f64) -> Pass {
        let (d, n, d_outer, n_outer) = match dirichlet {
            Body::Left => (&self.left, &self.right, self.outer_left, self.outer_right),
            Body::Right => (&self.right, &self.left, self.outer_right, self.outer_left),
        };
        let at_wall = StepBoundary::Temperature {
            start: self.dirichlet_wall,
            end: wall,
        };
        // Dirichlet body: interface boundary is its right face if it is the
        // left body, and vice versa.
        let (d_t, d_wall, d_outer_x) = match dirichlet {
            Body::Left => {
                let (t, l, r) = d.trial(dt, self.theta, d_outer.step(), at_wall);
                (t, r, l)
            }
            Body::Right => {
                let (t, l, r) = d.trial(dt, self.theta, at_wall, d_outer.step());
                (t, l, r)
            }
        };
        // The heat the Dirichlet body lost through Γ enters the Neumann
        // body: the same number on both sides.
        let mean_flux = -d_wall.heat / dt;
        let end_flux = -d_wall.end_flux;
        let to_n = StepBoundary::Flux(mean_flux);
        let (n_t, n_outer_x, implied_wall) = match dirichlet {
            Body::Left => {
                let (t, _, r) = n.trial(dt, self.theta, to_n, n_outer.step());
                let w = t[0] + end_flux / n.line().left_conductance();
                (t, r, w)
            }
            Body::Right => {
                let (t, l, _) = n.trial(dt, self.theta, n_outer.step(), to_n);
                let w = t[t.len() - 1] + end_flux / n.line().right_conductance();
                (t, l, w)
            }
        };
        Pass {
            d_t,
            n_t,
            wall,
            implied_wall,
            d_wall,
            outer: d_outer_x.heat + n_outer_x.heat,
        }
    }

    fn accept(&mut self, dirichlet: Body, pass: Pass, iterations: usize) -> StepReport {
        // Heat from left to right: what left the left body through Γ.
        let interface_heat = match dirichlet {
            Body::Left => -pass.d_wall.heat,
            Body::Right => pass.d_wall.heat,
        };
        match dirichlet {
            Body::Left => {
                self.left.set_temperatures(pass.d_t);
                self.right.set_temperatures(pass.n_t);
            }
            Body::Right => {
                self.right.set_temperatures(pass.d_t);
                self.left.set_temperatures(pass.n_t);
            }
        }
        self.dirichlet_wall = pass.wall;
        self.neumann_wall = pass.implied_wall;
        StepReport {
            iterations,
            interface_residual: pass.implied_wall - pass.wall,
            interface_heat,
            outer_heat: pass.outer,
        }
    }
}

struct Pass {
    d_t: Vec<f64>,
    n_t: Vec<f64>,
    wall: f64,
    implied_wall: f64,
    d_wall: BoundaryExchange,
    outer: f64,
}
