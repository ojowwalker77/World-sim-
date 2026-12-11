//! Inviscid numerical flux: MUSCL reconstruction and the HLLC approximate
//! Riemann solver.
//!
//! Variables: primitive W = (ρ, u, v, w, p) and conserved
//! U = (ρ, ρu, ρv, ρw, E) with E = ρe + ½ρ|u|², all SI (kg m⁻³, m s⁻¹, Pa,
//! J m⁻³). Fluxes are per unit area per unit time.

use crate::eos::EquationOfState;

/// Primitive state (ρ, u, v, w, p).
pub type Prim = [f64; 5];
/// Conserved state (ρ, ρu, ρv, ρw, E).
pub type Cons = [f64; 5];

/// Slope limiter of the MUSCL reconstruction (van Leer 1979).
///
/// All three are total-variation diminishing for the scalar advection
/// equation (Sweby 1984) and reduce to first order at extrema.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Limiter {
    /// No reconstruction: first-order Godunov scheme (Godunov 1959).
    FirstOrder,
    /// minmod(a, b): the most dissipative TVD limiter (Roe 1986).
    Minmod,
    /// van Leer's harmonic limiter, 2ab/(a + b) for ab > 0 (van Leer 1974).
    VanLeer,
    /// Monotonised central, minmod(2a, (a + b)/2, 2b) (van Leer 1977).
    MonotonizedCentral,
}

impl Limiter {
    /// Limited slope from backward difference `a` and forward difference `b`.
    #[inline]
    pub fn slope(self, a: f64, b: f64) -> f64 {
        match self {
            Limiter::FirstOrder => 0.0,
            Limiter::Minmod => {
                if a * b <= 0.0 {
                    0.0
                } else if a.abs() < b.abs() {
                    a
                } else {
                    b
                }
            }
            Limiter::VanLeer => {
                if a * b <= 0.0 {
                    0.0
                } else {
                    2.0 * a * b / (a + b)
                }
            }
            Limiter::MonotonizedCentral => {
                if a * b <= 0.0 {
                    0.0
                } else {
                    let m = (2.0 * a.abs()).min(2.0 * b.abs()).min(0.5 * (a + b).abs());
                    m.copysign(a)
                }
            }
        }
    }
}

/// Converts primitive to conserved variables.
#[inline]
pub fn to_conserved<E: EquationOfState + ?Sized>(eos: &E, w: &Prim) -> Cons {
    let rho = w[0];
    let ke = 0.5 * rho * (w[1] * w[1] + w[2] * w[2] + w[3] * w[3]);
    [
        rho,
        rho * w[1],
        rho * w[2],
        rho * w[3],
        rho * eos.specific_internal_energy(rho, w[4]) + ke,
    ]
}

/// Converts conserved to primitive variables.
#[inline]
pub fn to_primitive<E: EquationOfState + ?Sized>(eos: &E, u: &Cons) -> Prim {
    let rho = u[0];
    let (vx, vy, vz) = (u[1] / rho, u[2] / rho, u[3] / rho);
    let e = (u[4] - 0.5 * rho * (vx * vx + vy * vy + vz * vz)) / rho;
    [rho, vx, vy, vz, eos.pressure(rho, e)]
}

/// Reconstructs the left and right states at the face between cells
/// `w[1]` and `w[2]` from the four-cell stencil `w[0..4]`.
///
/// Primitive variables are reconstructed (Toro 2009, §13.4; van Leer 1979).
/// If a reconstructed density or pressure is not positive, the face falls
/// back to the first-order (cell-average) states, which are physical; this
/// keeps the scheme well defined near vacuum and strong rarefactions.
#[inline]
pub fn reconstruct(limiter: Limiter, w: [&Prim; 4]) -> (Prim, Prim) {
    let mut l = *w[1];
    let mut r = *w[2];
    if limiter == Limiter::FirstOrder {
        return (l, r);
    }
    for q in 0..5 {
        let sl = limiter.slope(w[1][q] - w[0][q], w[2][q] - w[1][q]);
        let sr = limiter.slope(w[2][q] - w[1][q], w[3][q] - w[2][q]);
        l[q] += 0.5 * sl;
        r[q] -= 0.5 * sr;
    }
    if l[0] > 0.0 && l[4] > 0.0 && r[0] > 0.0 && r[4] > 0.0 {
        (l, r)
    } else {
        (*w[1], *w[2])
    }
}

/// Physical Euler flux along direction `d` (0 = x, 1 = y, 2 = z).
#[inline]
pub fn physical_flux(w: &Prim, u: &Cons, d: usize) -> Cons {
    let un = w[1 + d];
    let mut f = [
        u[0] * un,
        u[1] * un,
        u[2] * un,
        u[3] * un,
        (u[4] + w[4]) * un,
    ];
    f[1 + d] += w[4];
    f
}

/// HLLC flux along direction `d` between left state `wl` and right state `wr`.
///
/// Toro, Spruce & Speares, "Restoration of the contact surface in the
/// HLL-Riemann solver", *Shock Waves* 4, 25–34 (1994),
/// doi:10.1007/BF01414629; formulas as in Toro (2009), §10.4, eqs. 10.37–10.39.
///
/// Wave-speed bounds are Einfeldt's (1988) estimates, which need only the
/// sound speed and so work with any [`EquationOfState`]:
/// S_L = min(u_L − c_L, ū − d̄), S_R = max(u_R + c_R, ū + d̄), with ū the
/// √ρ-weighted (Roe) average velocity and
/// d̄² = (√ρ_L c_L² + √ρ_R c_R²)/(√ρ_L + √ρ_R) + ½ √ρ_L √ρ_R /(√ρ_L + √ρ_R)² (u_R − u_L)².
/// Einfeldt, "On Godunov-type methods for gas dynamics", *SIAM J. Numer.
/// Anal.* 25, 294–318 (1988), doi:10.1137/0725021, eqs. 5.4–5.6.
/// Combined with HLLC these are the choice analysed by Batten, Clarke,
/// Lambert & Causon, *SIAM J. Sci. Comput.* 18, 1553–1570 (1997),
/// doi:10.1137/S1064827593260140.
///
/// Returns the flux and the largest signal speed |S|.
pub fn hllc<E: EquationOfState + ?Sized>(eos: &E, wl: &Prim, wr: &Prim, d: usize) -> (Cons, f64) {
    let n = 1 + d;
    let (rl, ul, pl) = (wl[0], wl[n], wl[4]);
    let (rr, ur, pr) = (wr[0], wr[n], wr[4]);
    let cl = eos.sound_speed(rl, pl);
    let cr = eos.sound_speed(rr, pr);
    let (sql, sqr) = (rl.sqrt(), rr.sqrt());
    let inv = 1.0 / (sql + sqr);
    let ubar = (sql * ul + sqr * ur) * inv;
    let eta2 = 0.5 * sql * sqr * inv * inv;
    let d2 = (sql * cl * cl + sqr * cr * cr) * inv + eta2 * (ur - ul) * (ur - ul);
    let dbar = d2.sqrt();
    let sl = (ul - cl).min(ubar - dbar);
    let sr = (ur + cr).max(ubar + dbar);
    let smax = sl.abs().max(sr.abs());

    let ucl = to_conserved(eos, wl);
    let ucr = to_conserved(eos, wr);
    if sl >= 0.0 {
        return (physical_flux(wl, &ucl, d), smax);
    }
    if sr <= 0.0 {
        return (physical_flux(wr, &ucr, d), smax);
    }
    let ml = rl * (sl - ul);
    let mr = rr * (sr - ur);
    let s_star = (pr - pl + ul * ml - ur * mr) / (ml - mr);

    // Star state of side K (Toro 2009, eq. 10.39).
    let star = |w: &Prim, u: &Cons, s: f64, m: f64| -> Cons {
        let fac = m / (s - s_star);
        let mut us = [fac, fac * w[1], fac * w[2], fac * w[3], 0.0];
        us[n] = fac * s_star;
        us[4] = fac * (u[4] / w[0] + (s_star - w[n]) * (s_star + w[4] / m));
        us
    };
    let (w, u, s, m) = if s_star >= 0.0 {
        (wl, &ucl, sl, ml)
    } else {
        (wr, &ucr, sr, mr)
    };
    let f = physical_flux(w, u, d);
    let us = star(w, u, s, m);
    let mut out = [0.0; 5];
    for q in 0..5 {
        out[q] = f[q] + s * (us[q] - u[q]);
    }
    (out, smax)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::eos::IdealGas;
    use worldsim_units::prelude::*;
    use worldsim_units::si::specific_heat_capacity::joule_per_kilogram_kelvin;

    fn gas() -> IdealGas {
        IdealGas::with_specific_gas_constant(
            1.4,
            SpecificHeatCapacity::new::<joule_per_kilogram_kelvin>(287.0),
        )
    }

    #[test]
    fn hllc_is_consistent() {
        // F(W, W) = F(W): a requirement for any conservative numerical flux
        // (Lax & Wendroff 1960).
        let g = gas();
        let w = [1.3, 120.0, -40.0, 7.0, 9.0e4];
        let u = to_conserved(&g, &w);
        for d in 0..3 {
            let (f, _) = hllc(&g, &w, &w, d);
            let exact = physical_flux(&w, &u, d);
            for q in 0..5 {
                assert!(
                    (f[q] - exact[q]).abs() <= 1e-12 * exact[q].abs().max(1.0),
                    "{d} {q}"
                );
            }
        }
    }

    #[test]
    fn hllc_resolves_stationary_contact_exactly() {
        // A stationary contact (pressure and velocity continuous, density
        // jump) is an exact steady solution; HLLC keeps it (Toro 2009 §10.4).
        let g = gas();
        let wl = [1.0, 0.0, 3.0, 0.0, 1.0e5];
        let wr = [0.125, 0.0, -2.0, 0.0, 1.0e5];
        let (f, _) = hllc(&g, &wl, &wr, 0);
        assert!(f[0].abs() < 1e-12);
        assert!((f[1] - 1.0e5).abs() < 1e-9);
        assert!(f[2].abs() < 1e-9 && f[3].abs() < 1e-12 && f[4].abs() < 1e-6);
    }

    #[test]
    fn primitive_conserved_round_trip() {
        let g = gas();
        let w = [0.7, -3.0, 2.0, 11.0, 5.5e4];
        let back = to_primitive(&g, &to_conserved(&g, &w));
        for q in 0..5 {
            assert!((back[q] - w[q]).abs() <= 1e-12 * w[q].abs());
        }
    }

    #[test]
    fn limiters_are_tvd_bounded() {
        // Sweby's TVD region: 0 ≤ φ(r) ≤ min(2r, 2) with φ(r) = slope(a,b)/a.
        for lim in [
            Limiter::Minmod,
            Limiter::VanLeer,
            Limiter::MonotonizedCentral,
        ] {
            for &(a, b) in &[
                (1.0, 2.0),
                (1.0, 0.5),
                (1.0, -1.0),
                (-2.0, -0.1),
                (1.0, 100.0),
            ] {
                let s: f64 = lim.slope(a, b);
                let phi = s / a;
                let r = b / a;
                assert!(
                    phi >= 0.0 && phi <= (2.0 * r).clamp(0.0, 2.0) + 1e-15,
                    "{lim:?} {a} {b}"
                );
            }
        }
    }
}
