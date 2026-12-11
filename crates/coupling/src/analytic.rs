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

/// Bessel functions of the first kind (J₀(x), J₁(x)) for x ≥ 0.
///
/// Miller's backward recurrence J_{n−1} = (2n/x) J_n − J_{n+1} from an order
/// N ≈ x + 10 x^{1/3} + 40 with arbitrary start values, normalised by
/// J₀ + 2 Σ_{k≥1} J_{2k} = 1 (Abramowitz & Stegun 1964, eqs. 9.1.27 and
/// 9.1.46; J. C. P. Miller, *Bessel Functions*, Part II, BAAS Mathematical
/// Tables X, 1952). Absolute error below 1e-15 for 0 ≤ x ≤ 300 (tested
/// against reference values).
pub fn bessel_j0_j1(x: f64) -> (f64, f64) {
    assert!(x >= 0.0, "J₀, J₁ implemented for x ≥ 0");
    if x == 0.0 {
        return (1.0, 0.0);
    }
    let start = (x + 10.0 * x.cbrt() + 40.0) as usize;
    let start = start + start % 2;
    let (mut j_next, mut j) = (0.0f64, 1e-300f64);
    let mut norm = 0.0;
    for n in (1..=start).rev() {
        let j_prev = 2.0 * n as f64 / x * j - j_next;
        j_next = j;
        j = j_prev;
        // j is now J_{n−1} (unnormalised), j_next is J_n.
        if j.abs() > 1e250 {
            j *= 1e-250;
            j_next *= 1e-250;
            norm *= 1e-250;
        }
        if (n - 1) % 2 == 0 && n > 1 {
            norm += 2.0 * j;
        }
    }
    norm += j;
    (j / norm, j_next / norm)
}

/// The n-th positive zero j₀,ₙ of J₀ (n ≥ 1), by Newton's method
/// (J₀' = −J₁) from McMahon's asymptotic estimate (n − ¼)π + 1/(8(n − ¼)π)
/// (Abramowitz & Stegun 1964, eq. 9.5.12).
pub fn bessel_j0_zero(n: usize) -> f64 {
    assert!(n >= 1);
    let beta = (n as f64 - 0.25) * PI;
    let mut x = beta + 1.0 / (8.0 * beta);
    for _ in 0..50 {
        let (j0, j1) = bessel_j0_j1(x);
        let dx = j0 / j1;
        x += dx;
        if dx.abs() <= 1e-15 * x {
            break;
        }
    }
    x
}

/// A long solid cylinder of radius b, at uniform temperature, whose surface
/// is suddenly changed by −ΔT₀ at t = 0 (quench, or heating for ΔT₀ < 0).
///
/// Temperature excess over the new surface temperature (Carslaw & Jaeger
/// 1959, ch. VII, solid cylinder with constant surface temperature):
///
/// ```text
/// θ(r, t) = ΔT₀ (2/b) Σₙ exp(−κ αₙ² t) J₀(r αₙ) / (αₙ J₁(b αₙ)),   J₀(b αₙ) = 0
/// ```
///
/// Quasi-static thermal stresses with no axial strain (plane strain), for
/// a temperature change ΔT(r, t) = θ − ΔT₀ from the stress-free initial
/// state (Timoshenko & Goodier, *Theory of Elasticity*, 3rd ed. 1970,
/// §150; as given by A. Bertarelli, arXiv:1608.03056, eqs. 8a, 8b, 9,
/// with ζ = 1 − ν):
///
/// ```text
/// σ_r = αE/(1−ν) [ (1/b²)∫₀ᵇ ΔT r dr − (1/r²)∫₀ʳ ΔT r dr ]
/// σ_θ = αE/(1−ν) [ (1/b²)∫₀ᵇ ΔT r dr + (1/r²)∫₀ʳ ΔT r dr − ΔT ]
/// σ_z = ν(σ_r + σ_θ) − αE ΔT
/// ```
///
/// The integrals of the series are exact: ∫₀ʳ J₀(αs) s ds = r J₁(αr)/α.
#[derive(Debug, Clone, PartialEq)]
pub struct QuenchedCylinder {
    /// Radius b, m.
    pub radius: f64,
    /// Thermal diffusivity κ, m² s⁻¹.
    pub diffusivity: f64,
    /// Initial temperature minus new surface temperature, ΔT₀, K.
    pub delta_t0: f64,
    /// Young's modulus E, Pa.
    pub young: f64,
    /// Poisson's ratio ν.
    pub poisson: f64,
    /// Linear thermal expansion coefficient α, K⁻¹.
    pub expansion: f64,
    /// Eigenvalues αₙ = j₀,ₙ / b, m⁻¹.
    alphas: Vec<f64>,
    /// J₁(b αₙ).
    j1_at_b: Vec<f64>,
}

impl QuenchedCylinder {
    /// Sets up the series with `terms` eigenvalues (truncation error
    /// ≲ exp(−κ αₙ² t); 200 terms are ample for κt/b² ≥ 1e-4).
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        radius: f64,
        diffusivity: f64,
        delta_t0: f64,
        young: f64,
        poisson: f64,
        expansion: f64,
        terms: usize,
    ) -> Self {
        let zeros: Vec<f64> = (1..=terms).map(bessel_j0_zero).collect();
        Self {
            radius,
            diffusivity,
            delta_t0,
            young,
            poisson,
            expansion,
            alphas: zeros.iter().map(|z| z / radius).collect(),
            j1_at_b: zeros.iter().map(|&z| bessel_j0_j1(z).1).collect(),
        }
    }

    fn decay(&self, k: usize, t: f64) -> f64 {
        (-self.diffusivity * self.alphas[k] * self.alphas[k] * t).exp()
    }

    /// Temperature change from the initial state, ΔT(r, t) = θ − ΔT₀, K.
    pub fn temperature_change(&self, r: f64, t: f64) -> f64 {
        let b = self.radius;
        let mut sum = 0.0;
        for k in 0..self.alphas.len() {
            let a = self.alphas[k];
            sum += self.decay(k, t) * bessel_j0_j1(r * a).0 / (a * self.j1_at_b[k]);
        }
        self.delta_t0 * (2.0 / b * sum - 1.0)
    }

    /// (1/r²) ∫₀ʳ ΔT s ds; at r = 0 its limit ΔT(0, t)/2.
    fn mean_integral(&self, r: f64, t: f64) -> f64 {
        if r == 0.0 {
            return 0.5 * self.temperature_change(0.0, t);
        }
        let b = self.radius;
        let mut sum = 0.0;
        for k in 0..self.alphas.len() {
            let a = self.alphas[k];
            sum += self.decay(k, t) * r * bessel_j0_j1(r * a).1 / (a * a * self.j1_at_b[k]);
        }
        self.delta_t0 * (2.0 / b * sum / (r * r) - 0.5)
    }

    /// (σ_r, σ_θ, σ_z), Pa, at radius r and time t > 0 (plane strain).
    pub fn stress(&self, r: f64, t: f64) -> (f64, f64, f64) {
        let c = self.expansion * self.young / (1.0 - self.poisson);
        let mean_b = self.mean_integral(self.radius, t);
        let mean_r = self.mean_integral(r, t);
        let dt = self.temperature_change(r, t);
        let sr = c * (mean_b - mean_r);
        let st = c * (mean_b + mean_r - dt);
        let sz = self.poisson * (sr + st) - self.expansion * self.young * dt;
        (sr, st, sz)
    }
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

    #[test]
    fn bessel_reference_values() {
        // SciPy 1.18.1 (Cephes j0/j1, jn_zeros).
        let cases = [
            (1.0, 0.7651976865579665, 0.44005058574493355),
            (5.0, -0.1775967713143383, -0.3275791375914653),
            (10.0, -0.2459357644513483, 0.043472746168861445),
            (60.0, -0.09147180408906189, 0.046598383758166315),
            (150.0, -0.0007740903753942899, -0.06514516365772736),
        ];
        for (x, j0, j1) in cases {
            let (a, b) = bessel_j0_j1(x);
            assert!(
                (a - j0).abs() < 1e-15 && (b - j1).abs() < 1e-15,
                "{x}: {a} {b}"
            );
        }
        let zeros = [
            2.4048255576957724,
            5.520078110286311,
            8.653727912911013,
            11.791534439014281,
            14.930917708487787,
        ];
        for (n, z) in zeros.iter().enumerate() {
            assert!((bessel_j0_zero(n + 1) - z).abs() < 1e-14 * z);
        }
        assert!((bessel_j0_zero(40) - 124.87930891323295).abs() < 1e-12);
    }

    #[test]
    fn quenched_cylinder_limits() {
        let c = QuenchedCylinder::new(0.05, 1e-6, 100.0, 50e9, 0.25, 8e-6, 400);
        // Interior still at the initial temperature early on, surface at
        // the new temperature.
        assert!(c.temperature_change(0.0, 1.0).abs() < 1e-9);
        assert!((c.temperature_change(0.05, 100.0) + 100.0).abs() < 1e-9);
        // Long times: uniform at the new temperature, stress-free in the
        // section; the axial constraint holds the contraction.
        assert!((c.temperature_change(0.02, 1e6) + 100.0).abs() < 1e-9);
        let (sr, st, sz) = c.stress(0.02, 1e6);
        assert!(sr.abs() < 1e-3 && st.abs() < 1e-3);
        assert!((sz - 8e-6 * 50e9 * 100.0).abs() < 1.0);
        // σ_r = 0 at the free surface; σ_r = σ_θ on the axis.
        let t = 200.0;
        assert!(c.stress(0.05, t).0.abs() < 1e-6 * 8e-6 * 50e9 * 100.0);
        let (a, b, _) = c.stress(0.0, t);
        assert!((a - b).abs() < 1e-6 * a.abs());
        // A quench puts the surface in hoop tension, the core in compression.
        assert!(c.stress(0.05, t).1 > 0.0 && b < 0.0);
    }
}
