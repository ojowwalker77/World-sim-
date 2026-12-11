//! Exact solutions used as references for coupled problems, and the error
//! function they need.

use std::f64::consts::PI;

/// The error function erf x = (2/√π) ∫₀ˣ e^{−t²} dt.
///
/// For |x| < 1.5 the everywhere-positive series of Abramowitz & Stegun
/// (1964) eq. 7.1.6, erf x = (2/√π) e^{−x²} Σₙ 2ⁿ x^{2n+1} / (1·3·…·(2n+1)),
/// which has no cancellation; for |x| ≥ 1.5, 1 − erfc x with the continued
/// fraction of eq. 7.1.14 (120 terms). Absolute error below 5e-16; erfc has
/// relative error below 2e-15 (tested against reference values).
pub fn erf(x: f64) -> f64 {
    if x < 0.0 {
        return -erf(-x);
    }
    if x < 1.5 {
        series(x)
    } else {
        1.0 - erfc_cf(x)
    }
}

/// The complementary error function erfc x = 1 − erf x, accurate in
/// relative terms for large x (continued fraction, A&S eq. 7.1.14).
pub fn erfc(x: f64) -> f64 {
    if x < 0.0 {
        return 2.0 - erfc(-x);
    }
    if x < 1.5 {
        1.0 - series(x)
    } else {
        erfc_cf(x)
    }
}

fn series(x: f64) -> f64 {
    if x == 0.0 {
        return 0.0;
    }
    let x2 = x * x;
    let mut term = x;
    let mut sum = x;
    let mut n = 0.0;
    loop {
        n += 1.0;
        term *= 2.0 * x2 / (2.0 * n + 1.0);
        sum += term;
        if term <= 1e-17 * sum {
            break;
        }
    }
    2.0 / PI.sqrt() * (-x2).exp() * sum
}

/// erfc x = e^{−x²}/√π · 1/(x + ½/(x + 1/(x + 3⁄2/(x + 2/(x + …))))).
fn erfc_cf(x: f64) -> f64 {
    let mut f = x;
    for k in (1..=120).rev() {
        f = x + 0.5 * k as f64 / f;
    }
    (-x * x).exp() / PI.sqrt() / f
}

/// Two semi-infinite bodies at uniform temperatures brought into perfect
/// contact at t = 0 at x = 0 (left body x < 0, right body x > 0).
///
/// The interface jumps at once to the effusivity-weighted mean
/// T_c = (e_L T_L + e_R T_R)/(e_L + e_R), e = √(kρc_p), and stays there;
/// T(x, t) = T_c + (T_L − T_c) erf(−x / 2√(κ_L t)) for x < 0 and
/// T_c + (T_R − T_c) erf(x / 2√(κ_R t)) for x > 0 (Carslaw & Jaeger,
/// *Conduction of Heat in Solids*, 2nd ed. 1959, ch. II, composite
/// infinite solid).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ContactingBodies {
    /// Initial temperature of the left body, K.
    pub t_left: f64,
    /// Initial temperature of the right body, K.
    pub t_right: f64,
    /// Thermal diffusivity of the left body, m² s⁻¹.
    pub kappa_left: f64,
    /// Thermal diffusivity of the right body, m² s⁻¹.
    pub kappa_right: f64,
    /// Thermal effusivity √(kρc_p) of the left body.
    pub e_left: f64,
    /// Thermal effusivity of the right body.
    pub e_right: f64,
}

impl ContactingBodies {
    /// The contact temperature T_c, K.
    pub fn contact_temperature(&self) -> f64 {
        (self.e_left * self.t_left + self.e_right * self.t_right) / (self.e_left + self.e_right)
    }

    /// T(x, t), K, with x in m from the interface and t > 0 in s.
    pub fn temperature(&self, x: f64, t: f64) -> f64 {
        let tc = self.contact_temperature();
        if x < 0.0 {
            tc + (self.t_left - tc) * erf(-x / (2.0 * (self.kappa_left * t).sqrt()))
        } else {
            tc + (self.t_right - tc) * erf(x / (2.0 * (self.kappa_right * t).sqrt()))
        }
    }

    /// Heat that has crossed the interface from left to right by time t,
    /// J m⁻²: (T_L − T_c) · 2 e_L √(t/π).
    pub fn heat_transferred(&self, t: f64) -> f64 {
        (self.t_left - self.contact_temperature()) * 2.0 * self.e_left * (t / PI).sqrt()
    }
}

/// Properties of one phase in a Neumann problem written in a coordinate z
/// where C ∂T/∂t = ∂/∂z (K ∂T/∂z).
///
/// In ordinary coordinates z = x, K = k and C = ρc_p. In the mass
/// coordinate z = m = ∫ρ dx used by [`crate::phase_change`], K = ρk and
/// C = c_p (see `docs/models/stefan-melting.md`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NeumannPhase {
    /// "Conductivity" K: heat flux = −K ∂T/∂z.
    pub k: f64,
    /// "Capacity" C per unit z.
    pub c: f64,
}

impl NeumannPhase {
    fn d(&self) -> f64 {
        self.k / self.c
    }
}

/// The two-phase Neumann solution for melting a semi-infinite solid.
///
/// Solid initially at T_i < T_m fills z > 0; from t = 0 the face z = 0 is
/// held at T_w > T_m. Liquid fills 0 < z < Z(t), solid z > Z(t), and
///
/// ```text
/// Z(t)   = 2λ √(D_l t),       D = K/C
/// T_l    = T_w − (T_w − T_m) erf(z/2√(D_l t)) / erf λ
/// T_s    = T_i + (T_m − T_i) erfc(z/2√(D_s t)) / erfc(λν),   ν = √(D_l/D_s)
/// ```
///
/// where λ solves the Stefan condition Λ dZ/dt = −K_l ∂T_l/∂z + K_s ∂T_s/∂z
/// at z = Z:
///
/// ```text
/// Λ λ √D_l = K_l (T_w − T_m) e^{−λ²} / (√(πD_l) erf λ)
///          − K_s (T_m − T_i) e^{−λ²ν²} / (√(πD_s) erfc λν)
/// ```
///
/// with Λ the latent heat per unit z (Carslaw & Jaeger 1959, ch. XI,
/// Neumann's solution; Alexiades & Solomon, *Mathematical Modeling of
/// Melting and Freezing Processes*, Hemisphere 1993, §2.2).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NeumannMelting {
    /// Liquid phase.
    pub liquid: NeumannPhase,
    /// Solid phase.
    pub solid: NeumannPhase,
    /// Latent heat per unit z, Λ.
    pub latent: f64,
    /// Wall temperature T_w, K.
    pub t_wall: f64,
    /// Melting temperature T_m, K.
    pub t_melt: f64,
    /// Initial solid temperature T_i, K.
    pub t_initial: f64,
    /// The root λ.
    pub lambda: f64,
}

impl NeumannMelting {
    /// Solves the transcendental equation for λ by bisection (the
    /// residual is strictly increasing in λ).
    pub fn new(
        liquid: NeumannPhase,
        solid: NeumannPhase,
        latent: f64,
        t_wall: f64,
        t_melt: f64,
        t_initial: f64,
    ) -> Self {
        assert!(t_wall > t_melt && t_melt >= t_initial && latent > 0.0);
        let (dl, ds) = (liquid.d(), solid.d());
        let nu = (dl / ds).sqrt();
        let f = |l: f64| {
            latent * l * dl.sqrt()
                - liquid.k * (t_wall - t_melt) * (-l * l).exp() / ((PI * dl).sqrt() * erf(l))
                + solid.k * (t_melt - t_initial) * (-l * l * nu * nu).exp()
                    / ((PI * ds).sqrt() * erfc(l * nu))
        };
        let (mut lo, mut hi) = (1e-12, 1.0);
        while f(hi) < 0.0 {
            hi *= 2.0;
        }
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if f(mid) < 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
            if hi - lo <= 1e-16 * hi {
                break;
            }
        }
        Self {
            liquid,
            solid,
            latent,
            t_wall,
            t_melt,
            t_initial,
            lambda: 0.5 * (lo + hi),
        }
    }

    /// Melt front position Z(t).
    pub fn front(&self, t: f64) -> f64 {
        2.0 * self.lambda * (self.liquid.d() * t).sqrt()
    }

    /// Temperature at z and t > 0, K.
    pub fn temperature(&self, z: f64, t: f64) -> f64 {
        if z < self.front(t) {
            self.t_wall
                - (self.t_wall - self.t_melt) * erf(z / (2.0 * (self.liquid.d() * t).sqrt()))
                    / erf(self.lambda)
        } else {
            let nu = (self.liquid.d() / self.solid.d()).sqrt();
            self.t_initial
                + (self.t_melt - self.t_initial) * erfc(z / (2.0 * (self.solid.d() * t).sqrt()))
                    / erfc(self.lambda * nu)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn erf_reference_values() {
        // Reference values: correctly rounded erf/erfc (glibc libm, as
        // printed by Python's math.erf / math.erfc).
        let cases = [
            (0.1, 0.1124629160182849),
            (0.5, 0.5204998778130465),
            (1.0, 0.8427007929497149),
            (2.0, 0.9953222650189527),
            (2.9, 0.9999589021219005),
        ];
        for (x, e) in cases {
            assert!((erf(x) - e).abs() <= 5e-16, "erf({x}) = {} vs {e}", erf(x));
            assert!((erf(-x) + e).abs() <= 5e-16);
        }
        let tails = [
            (3.0, 2.2090496998585438e-05),
            (4.0, 1.541725790028002e-08),
            (6.0, 2.1519736712498916e-17),
            (1.5, 0.033894853524689274),
        ];
        for (x, e) in tails {
            assert!(
                ((erfc(x) - e) / e).abs() < 2e-15,
                "erfc({x}) = {} vs {e}",
                erfc(x)
            );
        }
    }

    #[test]
    fn neumann_satisfies_its_conditions() {
        let n = NeumannMelting::new(
            NeumannPhase { k: 0.6, c: 4.2e6 },
            NeumannPhase { k: 2.2, c: 1.9e6 },
            3.0e8,
            280.0,
            273.0,
            260.0,
        );
        let t = 3600.0;
        let z = n.front(t);
        assert!((n.temperature(0.0, t) - 280.0).abs() < 1e-12);
        assert!((n.temperature(z * (1.0 - 1e-12), t) - 273.0).abs() < 1e-8);
        assert!((n.temperature(z * (1.0 + 1e-12), t) - 273.0).abs() < 1e-8);
        assert!((n.temperature(1e3, t) - 260.0).abs() < 1e-12);
        // Stefan condition by finite differences of the profile.
        let h = 1e-7 * z;
        let gl = (n.temperature(z - h, t) - n.temperature(z - 2.0 * h, t)) / h;
        let gs = (n.temperature(z + 2.0 * h, t) - n.temperature(z + h, t)) / h;
        let dzdt = n.front(t) / (2.0 * t);
        let lhs = n.latent * dzdt;
        let rhs = -n.liquid.k * gl + n.solid.k * gs;
        assert!(((lhs - rhs) / lhs).abs() < 1e-5, "{lhs} {rhs}");
    }
}
