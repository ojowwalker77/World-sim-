//! Newtonian gravitational two-body problem in relative coordinates.
//!
//! With masses m₁, m₂, reduced mass μ_r = m₁m₂/(m₁+m₂) and k = G m₁ m₂,
//! the relative position r and its conjugate momentum p = μ_r ṙ obey
//!
//! ```text
//! H(r, p) = |p|² / (2 μ_r) − k / |r|
//! ```
//!
//! Invariants: energy H, angular momentum L = r × p, and the
//! Laplace–Runge–Lenz vector A = p × L − μ_r k r̂.
//! Bound orbits (H < 0) are ellipses; the exact solution follows from
//! Kepler's equation M = E − e sin E.
//!
//! References: Goldstein, Poole & Safko, *Classical Mechanics*, 3rd ed.
//! (2002), §§3.7–3.9; Murray & Dermott, *Solar System Dynamics* (1999), ch. 2.
//! G is the CODATA 2022 value. Model card: `docs/models/kepler-two-body.md`.

use crate::vec3::{add, cross, dot, norm, scale, sub};
use worldsim_constants::typed::gravitation;
use worldsim_integrate::SeparableHamiltonian;
use worldsim_units::prelude::*;

/// Two point masses interacting only through Newtonian gravity.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct KeplerTwoBody {
    /// Reduced mass, kg.
    mu_r: f64,
    /// k = G m₁ m₂, J m.
    k: f64,
    /// Gravitational parameter G (m₁ + m₂), m³ s⁻².
    gm: f64,
}

/// Osculating orbital elements of a bound relative orbit.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Ellipse {
    /// Semi-major axis, m.
    pub a: f64,
    /// Eccentricity (0 ≤ e < 1).
    pub e: f64,
    /// Mean motion n = √(GM / a³), rad s⁻¹.
    pub n: f64,
    /// Mean anomaly at t = 0, rad.
    pub m0: f64,
    /// Unit vector towards periapsis.
    pub p_hat: [f64; 3],
    /// Unit vector 90° ahead of periapsis in the orbital plane.
    pub q_hat: [f64; 3],
}

impl KeplerTwoBody {
    /// Creates the model for two bodies of the given masses.
    pub fn new(m1: Mass, m2: Mass) -> Self {
        let (m1, m2) = (m1.value, m2.value);
        assert!(m1 > 0.0 && m2 > 0.0, "masses must be positive");
        let g = gravitation().value;
        Self {
            mu_r: m1 * m2 / (m1 + m2),
            k: g * m1 * m2,
            gm: g * (m1 + m2),
        }
    }

    /// Reduced mass, kg.
    pub fn reduced_mass_si(&self) -> f64 {
        self.mu_r
    }

    /// Gravitational parameter G(m₁ + m₂), m³ s⁻².
    pub fn gm_si(&self) -> f64 {
        self.gm
    }

    /// Momentum p = μ_r v for a relative velocity `v` (m s⁻¹).
    pub fn momentum_from_velocity(&self, v: [f64; 3]) -> [f64; 3] {
        scale(v, self.mu_r)
    }

    /// Energy H, J.
    pub fn energy_si(&self, r: [f64; 3], p: [f64; 3]) -> f64 {
        dot(p, p) / (2.0 * self.mu_r) - self.k / norm(r)
    }

    /// Angular momentum L = r × p, kg m² s⁻¹.
    pub fn angular_momentum_si(&self, r: [f64; 3], p: [f64; 3]) -> [f64; 3] {
        cross(r, p)
    }

    /// Laplace–Runge–Lenz vector A = p × L − μ_r k r̂, kg² m³ s⁻².
    pub fn lrl_si(&self, r: [f64; 3], p: [f64; 3]) -> [f64; 3] {
        let l = cross(r, p);
        sub(cross(p, l), scale(r, self.mu_r * self.k / norm(r)))
    }

    /// Orbital elements of the bound orbit through (r, p). Panics if unbound.
    pub fn ellipse(&self, r: [f64; 3], p: [f64; 3]) -> Ellipse {
        let energy = self.energy_si(r, p);
        assert!(energy < 0.0, "orbit is not bound (E ≥ 0)");
        let a = -self.k / (2.0 * energy);
        let a_vec = self.lrl_si(r, p);
        let e = norm(a_vec) / (self.mu_r * self.k);
        let l_hat = scale(cross(r, p), 1.0 / norm(cross(r, p)));
        let p_hat = if e > 1e-12 {
            scale(a_vec, 1.0 / norm(a_vec))
        } else {
            scale(r, 1.0 / norm(r))
        };
        let q_hat = cross(l_hat, p_hat);
        // Eccentric anomaly from the position in the perifocal frame.
        let x = dot(r, p_hat);
        let y = dot(r, q_hat);
        let b = a * (1.0 - e * e).sqrt();
        let ecc_anom = (y / b).atan2(x / a + e);
        let m0 = ecc_anom - e * ecc_anom.sin();
        Ellipse {
            a,
            e,
            n: (self.gm / (a * a * a)).sqrt(),
            m0,
            p_hat,
            q_hat,
        }
    }

    /// Exact relative position and momentum at time `t` (s) on orbit `el`.
    pub fn exact_si(&self, el: &Ellipse, t: f64) -> ([f64; 3], [f64; 3]) {
        let m = el.m0 + el.n * t;
        let ecc = solve_kepler(m, el.e);
        let (s, c) = ecc.sin_cos();
        let b = el.a * (1.0 - el.e * el.e).sqrt();
        let x = el.a * (c - el.e);
        let y = b * s;
        let denom = 1.0 - el.e * c;
        let vx = -el.a * el.n * s / denom;
        let vy = b * el.n * c / denom;
        let r = add(scale(el.p_hat, x), scale(el.q_hat, y));
        let v = add(scale(el.p_hat, vx), scale(el.q_hat, vy));
        (r, scale(v, self.mu_r))
    }
}

/// Solves Kepler's equation M = E − e sin E for E by Newton's method,
/// to full double precision.
pub fn solve_kepler(mean_anomaly: f64, e: f64) -> f64 {
    assert!((0.0..1.0).contains(&e), "elliptic orbits only");
    let m = mean_anomaly.rem_euclid(std::f64::consts::TAU);
    let mut ecc = if e < 0.8 { m } else { std::f64::consts::PI };
    for _ in 0..50 {
        let f = ecc - e * ecc.sin() - m;
        let d = f / (1.0 - e * ecc.cos());
        ecc -= d;
        if d.abs() <= 4.0 * f64::EPSILON * ecc.abs().max(1.0) {
            break;
        }
    }
    // Restore the whole revolutions removed above so E is continuous in time.
    ecc + (mean_anomaly - m)
}

impl SeparableHamiltonian for KeplerTwoBody {
    fn dof(&self) -> usize {
        3
    }
    fn dt_dp(&self, p: &[f64], out: &mut [f64]) {
        for i in 0..3 {
            out[i] = p[i] / self.mu_r;
        }
    }
    fn force(&self, q: &[f64], out: &mut [f64]) {
        let r2 = q[0] * q[0] + q[1] * q[1] + q[2] * q[2];
        let inv_r3 = 1.0 / (r2 * r2.sqrt());
        for i in 0..3 {
            out[i] = -self.k * q[i] * inv_r3;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn kepler_equation_is_solved_to_rounding() {
        for &e in &[0.0, 0.1, 0.5, 0.9, 0.99] {
            for i in 0..100 {
                let m = -10.0 + 0.2 * i as f64;
                let ecc = solve_kepler(m, e);
                assert!((ecc - e * ecc.sin() - m).abs() < 1e-13, "e={e} M={m}");
            }
        }
    }
}
