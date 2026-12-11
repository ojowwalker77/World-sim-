//! Closed-form solutions of linear elasticity used as verification
//! references. Each was re-derived symbolically (equilibrium, compatibility
//! and Hooke's law checked) before use; the derivation script is
//! `tools/oracles/solids_analytic_check.py`.
//!
//! Kernel units: lengths m, stresses and moduli Pa, forces N, ΔT K.

/// Lamé's thick-walled cylinder under internal pressure `pa` and external
/// pressure `pb` (Pa, compressive positive), radii a < b (Timoshenko &
/// Goodier, *Theory of Elasticity*, 3rd ed., McGraw-Hill 1970, §28;
/// Lamé, *Leçons sur la théorie mathématique de l'élasticité*, 1852).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LameCylinder {
    /// Inner radius a, m.
    pub a: f64,
    /// Outer radius b, m.
    pub b: f64,
    /// Internal pressure, Pa.
    pub pa: f64,
    /// External pressure, Pa.
    pub pb: f64,
}

impl LameCylinder {
    fn ab(&self) -> (f64, f64) {
        let (a2, b2) = (self.a * self.a, self.b * self.b);
        (
            (self.pa * a2 - self.pb * b2) / (b2 - a2),
            (self.pa - self.pb) * a2 * b2 / (b2 - a2),
        )
    }
    /// Radial stress σ_r(r) = A − B/r².
    pub fn sigma_r(&self, r: f64) -> f64 {
        let (a, b) = self.ab();
        a - b / (r * r)
    }
    /// Hoop stress σ_θ(r) = A + B/r².
    pub fn sigma_theta(&self, r: f64) -> f64 {
        let (a, b) = self.ab();
        a + b / (r * r)
    }
    /// Axial stress in plane strain (ε_z = 0): σ_z = ν(σ_r + σ_θ) = 2νA.
    pub fn sigma_z_plane_strain(&self, nu: f64) -> f64 {
        2.0 * nu * self.ab().0
    }
    /// Radial displacement in plane strain:
    /// u = (1+ν)/E [(1−2ν) A r + B/r].
    pub fn u_plane_strain(&self, r: f64, e: f64, nu: f64) -> f64 {
        let (a, b) = self.ab();
        (1.0 + nu) / e * ((1.0 - 2.0 * nu) * a * r + b / r)
    }
    /// Radial displacement in plane stress: u = [(1−ν) A r + (1+ν) B/r]/E.
    pub fn u_plane_stress(&self, r: f64, e: f64, nu: f64) -> f64 {
        let (a, b) = self.ab();
        ((1.0 - nu) * a * r + (1.0 + nu) * b / r) / e
    }
}

/// Kirsch's solution: infinite plate with a circular hole of radius `a`
/// under remote uniaxial tension `s` along x (Kirsch, *Z. Ver. Dtsch. Ing.*
/// 42, 797 (1898); Timoshenko & Goodier 1970, §35; Barber, *Elasticity*,
/// 3rd ed., Springer 2010, §8.4.1). θ is measured from the load axis.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Kirsch {
    /// Hole radius, m.
    pub a: f64,
    /// Remote tension, Pa.
    pub s: f64,
}

impl Kirsch {
    /// Polar stresses (σ_rr, σ_θθ, σ_rθ) at (r, θ).
    pub fn polar_stress(&self, r: f64, th: f64) -> (f64, f64, f64) {
        let (s, q2, q4) = (self.s, (self.a / r).powi(2), (self.a / r).powi(4));
        let (c2, s2) = ((2.0 * th).cos(), (2.0 * th).sin());
        (
            0.5 * s * (1.0 - q2) + 0.5 * s * (1.0 - 4.0 * q2 + 3.0 * q4) * c2,
            0.5 * s * (1.0 + q2) - 0.5 * s * (1.0 + 3.0 * q4) * c2,
            -0.5 * s * (1.0 + 2.0 * q2 - 3.0 * q4) * s2,
        )
    }

    /// Cartesian stresses [σxx, σyy, σxy] at (x, y).
    pub fn cartesian_stress(&self, x: [f64; 2]) -> [f64; 3] {
        let r = x[0].hypot(x[1]);
        let th = x[1].atan2(x[0]);
        let (srr, stt, srt) = self.polar_stress(r, th);
        polar_to_cartesian(srr, stt, srt, th)
    }

    /// Displacement (u_x, u_y) with shear modulus `g` and Kolosov constant
    /// κ (3 − 4ν in plane strain, (3 − ν)/(1 + ν) in plane stress):
    /// u_r = s/(8Gr)[(κ−1)r² + 2a² + (2r² + 2(κ+1)a² − 2a⁴/r²) cos 2θ],
    /// u_θ = −s/(8Gr)[2r² + 2(κ−1)a² + 2a⁴/r²] sin 2θ.
    pub fn displacement(&self, x: [f64; 2], g: f64, kappa: f64) -> [f64; 2] {
        let r = x[0].hypot(x[1]);
        let th = x[1].atan2(x[0]);
        let (a2, r2) = (self.a * self.a, r * r);
        let k = self.s / (8.0 * g * r);
        let ur = k
            * ((kappa - 1.0) * r2
                + 2.0 * a2
                + (2.0 * r2 + 2.0 * (kappa + 1.0) * a2 - 2.0 * a2 * a2 / r2) * (2.0 * th).cos());
        let ut = -k * (2.0 * r2 + 2.0 * (kappa - 1.0) * a2 + 2.0 * a2 * a2 / r2) * (2.0 * th).sin();
        [ur * th.cos() - ut * th.sin(), ur * th.sin() + ut * th.cos()]
    }
}

/// Rotates polar stress components to Cartesian [σxx, σyy, σxy].
pub fn polar_to_cartesian(srr: f64, stt: f64, srt: f64, th: f64) -> [f64; 3] {
    let (c, s) = (th.cos(), th.sin());
    [
        srr * c * c + stt * s * s - 2.0 * srt * s * c,
        srr * s * s + stt * c * c + 2.0 * srt * s * c,
        (srr - stt) * s * c + srt * (c * c - s * s),
    ]
}

/// Plane-stress cantilever of depth `d` and length `l`, unit thickness,
/// clamped at x = 0 in the sense of Timoshenko & Goodier (1970, §21) and
/// loaded at x = l by a parabolic shear traction of resultant `p` (N m⁻¹),
/// y ∈ [−d/2, d/2]. This is the exact plane-stress solution used by Augarde
/// & Deeks, *Finite Elem. Anal. Des.* 44, 595 (2008).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Cantilever {
    /// Length, m.
    pub l: f64,
    /// Depth, m.
    pub d: f64,
    /// End shear resultant per unit thickness, N m⁻¹.
    pub p: f64,
    /// Young's modulus, Pa.
    pub e: f64,
    /// Poisson's ratio.
    pub nu: f64,
}

impl Cantilever {
    fn i(&self) -> f64 {
        self.d.powi(3) / 12.0
    }
    /// Displacement (u_x, u_y).
    pub fn displacement(&self, x: [f64; 2]) -> [f64; 2] {
        let (px, y) = (x[0], x[1]);
        let (l, d, p, e, nu, i) = (self.l, self.d, self.p, self.e, self.nu, self.i());
        [
            -p * y / (6.0 * e * i)
                * ((6.0 * l - 3.0 * px) * px + (2.0 + nu) * (y * y - d * d / 4.0)),
            p / (6.0 * e * i)
                * (3.0 * nu * y * y * (l - px)
                    + (4.0 + 5.0 * nu) * d * d * px / 4.0
                    + (3.0 * l - px) * px * px),
        ]
    }
    /// Stress [σxx, σyy, σxy].
    pub fn stress(&self, x: [f64; 2]) -> [f64; 3] {
        let i = self.i();
        [
            -self.p * (self.l - x[0]) * x[1] / i,
            0.0,
            self.p / (2.0 * i) * (self.d * self.d / 4.0 - x[1] * x[1]),
        ]
    }
}

/// Long hollow cylinder (plane strain, ε_z = 0), inner radius a, outer b,
/// traction-free surfaces, with the steady conduction temperature
/// ΔT(r) = ΔT_a ln(b/r)/ln(b/a) (Timoshenko & Goodier 1970, §150; Boley &
/// Weiner 1960, §9.10).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ThermalCylinder {
    /// Inner radius, m.
    pub a: f64,
    /// Outer radius, m.
    pub b: f64,
    /// Inner-surface temperature rise above the outer surface, K.
    pub dt_a: f64,
}

impl ThermalCylinder {
    /// Steady temperature rise ΔT(r).
    pub fn delta_t(&self, r: f64) -> f64 {
        self.dt_a * (self.b / r).ln() / (self.b / self.a).ln()
    }
    /// (σ_r, σ_θ) at radius r for Young's modulus e, Poisson ν, expansion α.
    pub fn stress(&self, r: f64, e: f64, nu: f64, alpha: f64) -> (f64, f64) {
        let (a, b) = (self.a, self.b);
        let lba = (b / a).ln();
        let pre = alpha * e * self.dt_a / (2.0 * (1.0 - nu) * lba);
        let lbr = (b / r).ln();
        let q = a * a / (b * b - a * a);
        let b2r2 = b * b / (r * r);
        (
            pre * (-lbr - q * (1.0 - b2r2) * lba),
            pre * (1.0 - lbr - q * (1.0 + b2r2) * lba),
        )
    }
}

/// Hertz contact of two elastic spheres (or a sphere on a flat, R₂ → ∞),
/// frictionless, small strain (Hertz, *J. reine angew. Math.* 92, 156
/// (1882); Johnson, *Contact Mechanics*, CUP 1985, §4.2).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Hertz {
    /// Effective radius R, 1/R = 1/R₁ + 1/R₂, m.
    pub r: f64,
    /// Contact modulus E*, 1/E* = (1−ν₁²)/E₁ + (1−ν₂²)/E₂, Pa.
    pub e_star: f64,
}

impl Hertz {
    /// Contact modulus of two isotropic bodies; pass E = ∞ for a rigid one.
    pub fn contact_modulus(e1: f64, nu1: f64, e2: f64, nu2: f64) -> f64 {
        let c = |e: f64, nu: f64| {
            if e.is_infinite() {
                0.0
            } else {
                (1.0 - nu * nu) / e
            }
        };
        1.0 / (c(e1, nu1) + c(e2, nu2))
    }
    /// Contact radius a = √(R δ) for approach δ.
    pub fn radius(&self, delta: f64) -> f64 {
        (self.r * delta).sqrt()
    }
    /// Load F = (4/3) E* R^½ δ^{3/2}.
    pub fn force(&self, delta: f64) -> f64 {
        4.0 / 3.0 * self.e_star * self.r.sqrt() * delta.powf(1.5)
    }
    /// Peak pressure p₀ = 2E* a/(πR) = 3F/(2πa²).
    pub fn peak_pressure(&self, delta: f64) -> f64 {
        2.0 * self.e_star * self.radius(delta) / (std::f64::consts::PI * self.r)
    }
    /// Contact pressure p(ρ) = p₀ √(1 − ρ²/a²) inside the contact.
    pub fn pressure(&self, delta: f64, rho: f64) -> f64 {
        let a = self.radius(delta);
        if rho >= a {
            0.0
        } else {
            self.peak_pressure(delta) * (1.0 - (rho / a).powi(2)).sqrt()
        }
    }
}

/// Mode I stress intensity factor of a centre crack of length 2a in a strip
/// of width 2b under remote tension σ (infinite length):
/// K_I = σ √(πa) F(a/b), F = [1 − 0.025 (a/b)² + 0.06 (a/b)⁴] √sec(πa/2b),
/// accurate to 0.1 % for any a/b (Tada, Paris & Irwin, *The Stress
/// Analysis of Cracks Handbook*, 3rd ed., ASME 2000, Part II, centre crack
/// in a strip; after Feddersen 1966 and Isida 1965).
pub fn k_center_crack_strip(sigma: f64, a: f64, b: f64) -> f64 {
    let x = a / b;
    let f = (1.0 - 0.025 * x * x + 0.06 * x.powi(4))
        * (1.0 / (std::f64::consts::PI * x / 2.0).cos()).sqrt();
    sigma * (std::f64::consts::PI * a).sqrt() * f
}

/// Griffith–Irwin fracture stress of a centre crack 2a in an infinite plate:
/// σ_f = K_Ic / √(πa) (Griffith, *Phil. Trans. R. Soc. A* 221, 163 (1921);
/// Irwin 1957).
pub fn griffith_stress(k_ic: f64, a: f64) -> f64 {
    k_ic / (std::f64::consts::PI * a).sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lame_boundary_conditions_hold() {
        let c = LameCylinder {
            a: 0.1,
            b: 0.3,
            pa: 5e6,
            pb: 1e6,
        };
        assert!((c.sigma_r(0.1) + 5e6).abs() < 1e-6);
        assert!((c.sigma_r(0.3) + 1e6).abs() < 1e-6);
    }

    #[test]
    fn kirsch_concentration_factor_is_three() {
        let k = Kirsch { a: 1.0, s: 1.0 };
        let (_, stt, _) = k.polar_stress(1.0, std::f64::consts::FRAC_PI_2);
        assert!((stt - 3.0).abs() < 1e-14);
        let (_, stt0, _) = k.polar_stress(1.0, 0.0);
        assert!((stt0 + 1.0).abs() < 1e-14);
        // Far field returns to uniaxial tension.
        let s = k.cartesian_stress([1e4, 3e3]);
        assert!((s[0] - 1.0).abs() < 1e-7 && s[1].abs() < 1e-7 && s[2].abs() < 1e-7);
    }

    #[test]
    fn hertz_relations_are_consistent() {
        let h = Hertz {
            r: 0.01,
            e_star: Hertz::contact_modulus(70e9, 0.25, f64::INFINITY, 0.0),
        };
        let d = 1e-6;
        let a = h.radius(d);
        let f = h.force(d);
        assert!((h.peak_pressure(d) - 1.5 * f / (std::f64::consts::PI * a * a)).abs() < 1e-6 * f);
    }

    #[test]
    fn thermal_cylinder_surfaces_are_free() {
        let c = ThermalCylinder {
            a: 1.0,
            b: 2.0,
            dt_a: 100.0,
        };
        for r in [1.0, 2.0] {
            assert!(c.stress(r, 70e9, 0.3, 1e-5).0.abs() < 1e-6);
        }
    }
}
