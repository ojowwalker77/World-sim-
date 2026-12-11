//! Torque-free rigid body (Euler's equations) and its exact solutions.
//!
//! In the principal-axis body frame, with angular momentum L (body
//! components) and principal moments I₁, I₂, I₃:
//!
//! ```text
//! dL/dt = L × ω,   ω = (L₁/I₁, L₂/I₂, L₃/I₃)          (Euler's equations)
//! H = L₁²/(2I₁) + L₂²/(2I₂) + L₃²/(2I₃)                (kinetic energy)
//! ```
//!
//! The orientation R (body → space) obeys dR/dt = R ω̂, so the space-frame
//! angular momentum R L is constant.
//!
//! Integrator: the symplectic splitting of Dullweber, Leimkuhler &
//! McLachlan, J. Chem. Phys. 107 (1997) 5840: H = H₁ + H₂ + H₃ with
//! Hᵢ = Lᵢ²/(2Iᵢ); each sub-flow is an exact rotation about one principal
//! axis, composed symmetrically (Strang). It is second order, symplectic,
//! time-reversible, and preserves |L| and the orthogonality of R exactly
//! (to rounding).
//!
//! Exact solutions: the symmetric top (I₁ = I₂) and the general case in
//! Jacobi elliptic functions (Landau & Lifshitz, *Mechanics*, 3rd ed.,
//! §37). Model card: `docs/models/rigid-body.md`.

use worldsim_units::prelude::*;

/// 3×3 rotation matrix, row-major, mapping body to space coordinates.
pub type Mat3 = [[f64; 3]; 3];

/// Identity rotation.
pub const IDENTITY: Mat3 = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

/// A rigid body described by its principal moments of inertia.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RigidBody {
    /// Principal moments (I₁, I₂, I₃), kg m².
    pub inertia: [f64; 3],
}

/// State of a free rigid body.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RigidState {
    /// Body → space rotation.
    pub orientation: Mat3,
    /// Angular momentum in body principal axes, kg m² s⁻¹.
    pub l_body: [f64; 3],
}

impl RigidBody {
    /// Creates a body from its principal moments. They must satisfy the
    /// triangle inequalities Iᵢ ≤ Iⱼ + Iₖ that every real mass distribution obeys.
    pub fn new(i1: MomentOfInertia, i2: MomentOfInertia, i3: MomentOfInertia) -> Self {
        let i = [i1.value, i2.value, i3.value];
        assert!(i.iter().all(|x| *x > 0.0), "moments must be positive");
        for k in 0..3 {
            assert!(
                i[k] <= i[(k + 1) % 3] + i[(k + 2) % 3] + 1e-12 * i[k],
                "moments violate the triangle inequality: not a physical body"
            );
        }
        Self { inertia: i }
    }

    /// Angular velocity ω = I⁻¹ L in body axes, rad s⁻¹.
    pub fn omega(&self, l: [f64; 3]) -> [f64; 3] {
        [
            l[0] / self.inertia[0],
            l[1] / self.inertia[1],
            l[2] / self.inertia[2],
        ]
    }

    /// Rotational kinetic energy, J.
    pub fn energy(&self, l: [f64; 3]) -> f64 {
        (0..3).map(|k| l[k] * l[k] / (2.0 * self.inertia[k])).sum()
    }

    /// Angular momentum in the space frame, R L.
    pub fn l_space(&self, s: &RigidState) -> [f64; 3] {
        mat_vec(&s.orientation, s.l_body)
    }

    /// Euler's equations, dL/dt = L × ω (for use with general ODE solvers).
    pub fn euler_rhs(&self, l: [f64; 3]) -> [f64; 3] {
        let w = self.omega(l);
        cross(l, w)
    }

    /// Exact flow of Hₖ = Lₖ²/(2Iₖ) for time h: rotation by
    /// θ = Lₖ h / Iₖ about principal axis k.
    fn sub_flow(&self, s: &mut RigidState, k: usize, h: f64) {
        let theta = s.l_body[k] * h / self.inertia[k];
        let (sn, cs) = theta.sin_cos();
        let (a, b) = ((k + 1) % 3, (k + 2) % 3);
        // Body-frame L rotates by −θ about axis k (dL/dt = L × ω).
        let (la, lb) = (s.l_body[a], s.l_body[b]);
        s.l_body[a] = cs * la + sn * lb;
        s.l_body[b] = -sn * la + cs * lb;
        // Orientation: R ← R · Rot_k(θ).
        for row in s.orientation.iter_mut() {
            let (ra, rb) = (row[a], row[b]);
            row[a] = cs * ra + sn * rb;
            row[b] = -sn * ra + cs * rb;
        }
    }

    /// One step of the symmetric splitting H₁(h/2) H₂(h/2) H₃(h) H₂(h/2) H₁(h/2).
    pub fn step(&self, s: &mut RigidState, h: f64) {
        self.sub_flow(s, 0, 0.5 * h);
        self.sub_flow(s, 1, 0.5 * h);
        self.sub_flow(s, 2, h);
        self.sub_flow(s, 1, 0.5 * h);
        self.sub_flow(s, 0, 0.5 * h);
    }

    /// Exact body-frame L(t) for a symmetric top (I₁ = I₂): L₃ is constant and
    /// (L₁, L₂) rotates at Ω = (I₁ − I₃) L₃ / (I₁ I₃), from dL₁/dt = Ω L₂,
    /// dL₂/dt = −Ω L₁.
    pub fn symmetric_top_exact(&self, l0: [f64; 3], t: f64) -> [f64; 3] {
        let [i1, i2, i3] = self.inertia;
        assert!((i1 - i2).abs() <= 1e-12 * i1, "needs I₁ = I₂");
        let big_omega = (i1 - i3) * l0[2] / (i1 * i3);
        let (s, c) = (big_omega * t).sin_cos();
        [c * l0[0] + s * l0[1], -s * l0[0] + c * l0[1], l0[2]]
    }

    /// Exact body-frame angular velocity ω(t) for I₁ < I₂ < I₃ and
    /// L² > 2 E I₂, with t measured from the instant when ω₂ = 0 and ω₁ > 0,
    /// ω₃ > 0 (Landau & Lifshitz, *Mechanics*, §37, eq. 37.10):
    ///
    /// ```text
    /// ω₁ = √((2EI₃ − L²) / (I₁(I₃ − I₁))) cn τ
    /// ω₂ = √((2EI₃ − L²) / (I₂(I₃ − I₂))) sn τ
    /// ω₃ = √((L² − 2EI₁) / (I₃(I₃ − I₁))) dn τ
    /// τ  = t √((I₃ − I₂)(L² − 2EI₁) / (I₁I₂I₃)),
    /// k² = (I₂ − I₁)(2EI₃ − L²) / ((I₃ − I₂)(L² − 2EI₁))
    /// ```
    pub fn asymmetric_exact_omega(&self, energy: f64, l2: f64, t: f64) -> [f64; 3] {
        let [i1, i2, i3] = self.inertia;
        assert!(i1 < i2 && i2 < i3, "needs I₁ < I₂ < I₃");
        assert!(l2 > 2.0 * energy * i2, "needs L² > 2 E I₂");
        let a = 2.0 * energy * i3 - l2;
        let b = l2 - 2.0 * energy * i1;
        let tau = t * ((i3 - i2) * b / (i1 * i2 * i3)).sqrt();
        let m = (i2 - i1) * a / ((i3 - i2) * b);
        let (sn, cn, dn) = jacobi_sn_cn_dn(tau, m);
        [
            (a / (i1 * (i3 - i1))).sqrt() * cn,
            (a / (i2 * (i3 - i2))).sqrt() * sn,
            (b / (i3 * (i3 - i1))).sqrt() * dn,
        ]
    }
}

/// Jacobi elliptic functions sn, cn, dn of argument u and parameter m = k²
/// (0 ≤ m < 1), by the arithmetic–geometric mean (descending Landen)
/// method of Abramowitz & Stegun, *Handbook of Mathematical Functions*
/// (1964), §16.4.
pub fn jacobi_sn_cn_dn(u: f64, m: f64) -> (f64, f64, f64) {
    assert!((0.0..1.0).contains(&m), "parameter m must be in [0, 1)");
    if m == 0.0 {
        return (u.sin(), u.cos(), 1.0);
    }
    let mut a = [0.0f64; 32];
    let mut c = [0.0f64; 32];
    a[0] = 1.0;
    let mut b = (1.0 - m).sqrt();
    c[0] = m.sqrt();
    let mut n = 0;
    while c[n].abs() > f64::EPSILON && n < 31 {
        let an = a[n];
        a[n + 1] = 0.5 * (an + b);
        c[n + 1] = 0.5 * (an - b);
        b = (an * b).sqrt();
        n += 1;
    }
    let mut phi = (1u64 << n) as f64 * a[n] * u;
    for j in (1..=n).rev() {
        phi = 0.5 * (phi + (c[j] / a[j] * phi.sin()).asin());
    }
    let (sn, cn) = phi.sin_cos();
    (sn, cn, (1.0 - m * sn * sn).sqrt())
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    crate::vec3::cross(a, b)
}

/// Matrix–vector product.
pub fn mat_vec(m: &Mat3, v: [f64; 3]) -> [f64; 3] {
    [
        m[0][0] * v[0] + m[0][1] * v[1] + m[0][2] * v[2],
        m[1][0] * v[0] + m[1][1] * v[1] + m[1][2] * v[2],
        m[2][0] * v[0] + m[2][1] * v[1] + m[2][2] * v[2],
    ]
}

/// Largest |RᵀR − I| entry: zero for an exact rotation.
pub fn orthogonality_error(m: &Mat3) -> f64 {
    let mut worst = 0.0f64;
    for i in 0..3 {
        for j in 0..3 {
            let d: f64 = (0..3).map(|k| m[k][i] * m[k][j]).sum();
            let target = if i == j { 1.0 } else { 0.0 };
            worst = worst.max((d - target).abs());
        }
    }
    worst
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn jacobi_functions_match_identities_and_special_values() {
        for &m in &[0.0, 0.1, 0.5, 0.9, 0.99] {
            for i in 0..50 {
                let u = -5.0 + 0.2 * i as f64;
                let (sn, cn, dn) = jacobi_sn_cn_dn(u, m);
                assert!((sn * sn + cn * cn - 1.0).abs() < 1e-14);
                assert!((dn * dn + m * sn * sn - 1.0).abs() < 1e-14);
                // d sn/du = cn dn (central difference).
                let e = 1e-5;
                let d = (jacobi_sn_cn_dn(u + e, m).0 - jacobi_sn_cn_dn(u - e, m).0) / (2.0 * e);
                assert!((d - cn * dn).abs() < 1e-8, "m={m} u={u}");
            }
        }
        // sn(K(m), m) = 1 at the quarter period; K(0.5) = 1.854_074_677_301_372
        // (Abramowitz & Stegun Table 17.1).
        let (sn, cn, _) = jacobi_sn_cn_dn(1.854_074_677_301_372, 0.5);
        assert!((sn - 1.0).abs() < 1e-14 && cn.abs() < 1e-7);
    }
}
