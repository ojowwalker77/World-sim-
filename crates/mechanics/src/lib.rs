//! Classical mechanics models with exact reference solutions.
//!
//! These are the first models of the engine and also its verification
//! benchmarks: each has a closed-form solution, so every integrator can be
//! checked against the exact answer. Model cards: `docs/models/`.

pub mod kepler;
pub mod nbody;
pub mod oscillator;
pub mod rigid;

pub use kepler::KeplerTwoBody;
pub use nbody::{Body, NBody};
pub use oscillator::HarmonicOscillator;
pub use rigid::{RigidBody, RigidState};

/// 3-vector helpers on `[f64; 3]` (SI components).
pub(crate) mod vec3 {
    pub fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
        a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
    }
    pub fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    }
    pub fn norm(a: [f64; 3]) -> f64 {
        dot(a, a).sqrt()
    }
    pub fn scale(a: [f64; 3], s: f64) -> [f64; 3] {
        [a[0] * s, a[1] * s, a[2] * s]
    }
    pub fn add(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
        [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
    }
    pub fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
        [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
    }
}
