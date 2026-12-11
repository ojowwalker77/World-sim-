//! Newtonian N-body gravity between point masses, with an optional
//! first post-Newtonian correction from the dominant central mass.
//!
//! Equations of motion (Newton's law of universal gravitation):
//!
//! ```text
//! r̈ᵢ = − Σ_{j≠i} GMⱼ (rᵢ − rⱼ) / |rᵢ − rⱼ|³
//! ```
//!
//! Bodies are specified by their gravitational parameter GM (m³ s⁻²),
//! because for Solar System bodies GM is measured several orders of
//! magnitude more precisely than G or M separately (DE440: Park et al.,
//! Astron. J. 161:105, 2021).
//!
//! The optional relativistic term is the Schwarzschild (single central mass)
//! 1PN acceleration in harmonic coordinates, applied to each body relative
//! to the central body:
//!
//! ```text
//! a_GR = GM / (c² r³) · [ (4GM/r − v²) r + 4 (r·v) v ]
//! ```
//!
//! (Benítez & Gallardo, Celest. Mech. Dyn. Astron. 101 (2008) 289,
//! arXiv:0709.1160; C. M. Will, *Theory and Experiment in Gravitational
//! Physics*, 2nd ed., 2018.) It produces Mercury's ≈ 43″/century perihelion
//! advance. Model card: `docs/models/nbody-gravity.md`.

use crate::vec3::{dot, sub};
use worldsim_constants::si::C;
use worldsim_integrate::{OdeSystem, SeparableHamiltonian};
use worldsim_units::derived::GravitationalParameter;

/// A gravitating point mass.
#[derive(Debug, Clone, PartialEq)]
pub struct Body {
    /// Human-readable name.
    pub name: String,
    /// Gravitational parameter GM, m³ s⁻².
    pub gm: f64,
}

impl Body {
    /// Creates a body from its gravitational parameter.
    pub fn new(name: impl Into<String>, gm: GravitationalParameter) -> Self {
        assert!(
            gm.value > 0.0 && gm.value.is_finite(),
            "GM must be positive"
        );
        Self {
            name: name.into(),
            gm: gm.value,
        }
    }
}

/// N point masses under mutual Newtonian gravity.
///
/// State layout: positions q = (x₀, y₀, z₀, x₁, …) in m, and p = velocities
/// in m s⁻¹ (per-unit-mass momenta, so the symplectic integrators apply
/// directly to q̈ = a(q)).
#[derive(Debug, Clone, PartialEq)]
pub struct NBody {
    bodies: Vec<Body>,
    /// Index of the body whose 1PN field is applied, if enabled.
    gr_center: Option<usize>,
}

impl NBody {
    /// Newtonian system of the given bodies.
    pub fn new(bodies: Vec<Body>) -> Self {
        assert!(bodies.len() >= 2, "need at least two bodies");
        Self {
            bodies,
            gr_center: None,
        }
    }

    /// Adds the 1PN Schwarzschild correction of body `center` (usually the
    /// Sun). The system is then no longer separable: integrate it through
    /// [`OdeSystem`].
    pub fn with_relativity_from(mut self, center: usize) -> Self {
        assert!(center < self.bodies.len());
        self.gr_center = Some(center);
        self
    }

    /// The bodies, in state order.
    pub fn bodies(&self) -> &[Body] {
        &self.bodies
    }

    /// Number of bodies.
    pub fn len(&self) -> usize {
        self.bodies.len()
    }

    /// Always false: a system has at least two bodies.
    pub fn is_empty(&self) -> bool {
        false
    }

    /// Newtonian accelerations a(q), summed in a fixed order (deterministic).
    pub fn newtonian_accelerations(&self, q: &[f64], a: &mut [f64]) {
        let n = self.bodies.len();
        a.iter_mut().for_each(|x| *x = 0.0);
        for i in 0..n {
            for j in (i + 1)..n {
                let d = [
                    q[3 * i] - q[3 * j],
                    q[3 * i + 1] - q[3 * j + 1],
                    q[3 * i + 2] - q[3 * j + 2],
                ];
                let r2 = dot(d, d);
                let inv_r3 = 1.0 / (r2 * r2.sqrt());
                let (gi, gj) = (self.bodies[i].gm, self.bodies[j].gm);
                for k in 0..3 {
                    a[3 * i + k] -= gj * d[k] * inv_r3;
                    a[3 * j + k] += gi * d[k] * inv_r3;
                }
            }
        }
    }

    fn add_relativity(&self, q: &[f64], v: &[f64], a: &mut [f64]) {
        let Some(c0) = self.gr_center else { return };
        let gm = self.bodies[c0].gm;
        let c2 = C * C;
        let pos = |i: usize, s: &[f64]| [s[3 * i], s[3 * i + 1], s[3 * i + 2]];
        for i in (0..self.bodies.len()).filter(|&i| i != c0) {
            let r = sub(pos(i, q), pos(c0, q));
            let w = sub(pos(i, v), pos(c0, v));
            let rn = dot(r, r).sqrt();
            let f = gm / (c2 * rn * rn * rn);
            let radial = 4.0 * gm / rn - dot(w, w);
            let along = 4.0 * dot(r, w);
            for k in 0..3 {
                a[3 * i + k] += f * (radial * r[k] + along * w[k]);
            }
        }
    }

    /// Newtonian total energy multiplied by G: Σ GMᵢ vᵢ²/2 − Σ GMᵢGMⱼ/rᵢⱼ
    /// (m⁵ s⁻⁴). Divide by G for joules; relative conservation checks do
    /// not need G.
    pub fn energy_times_g(&self, q: &[f64], v: &[f64]) -> f64 {
        let n = self.bodies.len();
        let mut e = 0.0;
        for i in 0..n {
            let vi = [v[3 * i], v[3 * i + 1], v[3 * i + 2]];
            e += 0.5 * self.bodies[i].gm * dot(vi, vi);
            for j in (i + 1)..n {
                let d = [
                    q[3 * i] - q[3 * j],
                    q[3 * i + 1] - q[3 * j + 1],
                    q[3 * i + 2] - q[3 * j + 2],
                ];
                e -= self.bodies[i].gm * self.bodies[j].gm / dot(d, d).sqrt();
            }
        }
        e
    }

    /// Total linear momentum multiplied by G: Σ GMᵢ vᵢ (m⁴ s⁻³).
    pub fn momentum_times_g(&self, v: &[f64]) -> [f64; 3] {
        let mut p = [0.0; 3];
        for (i, b) in self.bodies.iter().enumerate() {
            for k in 0..3 {
                p[k] += b.gm * v[3 * i + k];
            }
        }
        p
    }

    /// Total angular momentum about the origin multiplied by G:
    /// Σ GMᵢ rᵢ × vᵢ (m⁵ s⁻³).
    pub fn angular_momentum_times_g(&self, q: &[f64], v: &[f64]) -> [f64; 3] {
        let mut l = [0.0; 3];
        for (i, b) in self.bodies.iter().enumerate() {
            let r = [q[3 * i], q[3 * i + 1], q[3 * i + 2]];
            let w = [v[3 * i], v[3 * i + 1], v[3 * i + 2]];
            let c = crate::vec3::cross(r, w);
            for k in 0..3 {
                l[k] += b.gm * c[k];
            }
        }
        l
    }
}

impl SeparableHamiltonian for NBody {
    fn dof(&self) -> usize {
        3 * self.bodies.len()
    }
    fn dt_dp(&self, p: &[f64], out: &mut [f64]) {
        out.copy_from_slice(p);
    }
    fn force(&self, q: &[f64], out: &mut [f64]) {
        assert!(
            self.gr_center.is_none(),
            "the relativistic system is not separable; integrate it as an OdeSystem"
        );
        self.newtonian_accelerations(q, out);
    }
}

impl OdeSystem for NBody {
    fn dim(&self) -> usize {
        6 * self.bodies.len()
    }
    fn rhs(&self, _t: f64, y: &[f64], dydt: &mut [f64]) {
        let n3 = 3 * self.bodies.len();
        let (q, v) = y.split_at(n3);
        let (dq, dv) = dydt.split_at_mut(n3);
        dq.copy_from_slice(v);
        self.newtonian_accelerations(q, dv);
        self.add_relativity(q, v, dv);
    }
}
