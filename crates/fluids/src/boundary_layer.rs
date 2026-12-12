//! Turbulent mixing in the atmospheric boundary layer and the free
//! atmosphere: the nonlocal K-profile scheme of Holtslag & Boville (1993,
//! J. Climate 6, 1825–1842; "HB93"), with the surface fluxes of
//! [`crate::surface_layer`] as its lower boundary condition.
//!
//! ```text
//! w'C' = −K_c (∂C/∂z − γ_c)                                  (HB93 3.8)
//! K_c = κ w_t z (1 − z/h)²,  K_m = κ w_m z (1 − z/h)²   for z < h   (3.9)
//! h:  Ri_cr = (g/θ_s)(θ_v(h) − θ_s) h / |V(h)|²,  Ri_cr = 0.5         (3.11)
//! θ_s = θ_v(z₁) + b (w'θ_v')₀/w_m  (unstable),  b = 8.5               (3.12, A)
//! stable/neutral: w_t = w_m = u*/φ_h,  φ_h = 1 + 5z/L (z/L ≤ 1), 5 + z/L (> 1)
//! unstable, z < 0.1h: w_m = u*/φ_m, w_t = u*/φ_h,
//!                    φ_m = (1 − 15z/L)^{−1/3}, φ_h = (1 − 15z/L)^{−1/2}, γ = 0
//! unstable, z ≥ 0.1h: w_m = (u*³ + c₁w*³)^{1/3}, c₁ = 0.6,  w_t = w_m/Pr,
//!                    Pr = φ_h/φ_m + aκ(0.1)(w*/w_m) at z = 0.1h,  a = 7.2,
//!                    γ_c = a w* (w'C')₀/(w_m² h)    (heat and moisture)
//! w* = ((g/θ_v)(w'θ_v')₀ h)^{1/3}
//! free atmosphere: K = l² |∂V/∂z| F(Ri),  1/l = 1/(κz) + 1/λ,
//!   λ = 300 m (z ≤ 1 km), 30 + 270 exp(1 − z/1000) above        (3.2–3.6)
//!   F = (1 − 18Ri)^{1/2} (Ri < 0),  1/(1 + 10Ri(1 + 8Ri)) (Ri ≥ 0) (3.7, 2.11)
//! ```
//!
//! Inside the boundary layer the larger of the K-profile and the local K is
//! used. Heat is mixed as dry static energy s = c_p,m T + g z, so the
//! column gains exactly the surface sensible heat; momentum and humidity
//! are mixed as u, v and q. The kinetic energy that mixing and surface drag
//! remove is returned as heat. Diffusion is implicit (backward Euler over
//! the step), the countergradient and surface fluxes explicit, as in HB93
//! appendix B; the scheme returns (X(t + Δt) − X(t))/Δt as its tendency.
//!
//! Model card: `docs/models/boundary-layer.md`.

use crate::primitive::{ColumnForcing, ColumnState, ColumnTendency};
use crate::surface_layer::{SurfaceFluxes, SurfaceLayer, VON_KARMAN};

/// HB93 constants.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HoltslagBoville {
    /// Critical bulk Richardson number (0.5).
    pub ri_critical: f64,
    /// Thermal-excess constant b (8.5).
    pub b: f64,
    /// Countergradient constant a (7.2).
    pub a: f64,
    /// Outer-layer velocity-scale constant c₁ (0.6).
    pub c1: f64,
}

impl Default for HoltslagBoville {
    fn default() -> Self {
        Self {
            ri_critical: 0.5,
            b: 8.5,
            a: 7.2,
            c1: 0.6,
        }
    }
}

/// Boundary-layer mixing with surface fluxes, as column physics. Use it
/// instead of (not together with) a bare [`SurfaceLayer`].
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct BoundaryLayer {
    /// Surface fluxes (its z_i is replaced by the diagnosed h).
    pub surface: SurfaceLayer,
    /// Mixing constants.
    pub constants: HoltslagBoville,
}

/// Diagnostics of one column.
#[derive(Debug, Clone, PartialEq)]
pub struct BoundaryLayerProfile {
    /// Boundary-layer height h, m.
    pub height: f64,
    /// Convective velocity scale w*, m s⁻¹ (0 unless unstable).
    pub wstar: f64,
    /// Obukhov length L, m (∞ for neutral).
    pub obukhov_length: f64,
    /// Heights of the interior half levels, m (index j between layers j−1
    /// and j; entry 0 unused).
    pub half_height: Vec<f64>,
    /// K for heat and moisture at the half levels, m² s⁻¹.
    pub k_heat: Vec<f64>,
    /// K for momentum at the half levels, m² s⁻¹.
    pub k_momentum: Vec<f64>,
    /// Countergradient terms γ for θ (K m⁻¹) and q (m⁻¹) at half levels.
    pub gamma: Vec<[f64; 2]>,
}

fn phi_h_stable(zeta: f64) -> f64 {
    if zeta <= 1.0 {
        1.0 + 5.0 * zeta
    } else {
        5.0 + zeta
    }
}

/// Solves a tridiagonal system a_i x_{i−1} + b_i x_i + c_i x_{i+1} = d_i
/// (Thomas algorithm; the matrices here are diagonally dominant).
pub fn solve_tridiagonal(a: &[f64], b: &[f64], c: &[f64], d: &[f64]) -> Vec<f64> {
    let n = b.len();
    let mut cp = vec![0.0; n];
    let mut dp = vec![0.0; n];
    cp[0] = c[0] / b[0];
    dp[0] = d[0] / b[0];
    for i in 1..n {
        let m = b[i] - a[i] * cp[i - 1];
        cp[i] = c[i] / m;
        dp[i] = (d[i] - a[i] * dp[i - 1]) / m;
    }
    let mut x = vec![0.0; n];
    x[n - 1] = dp[n - 1];
    for i in (0..n - 1).rev() {
        x[i] = dp[i] - cp[i] * x[i + 1];
    }
    x
}

impl BoundaryLayer {
    /// HB93 constants with the default surface layer.
    pub fn new() -> Self {
        Self::default()
    }

    /// Mixing profile of a column given its surface fluxes (None: no
    /// surface, i.e. zero surface fluxes).
    pub fn profile(&self, col: &ColumnState, f: Option<&SurfaceFluxes>) -> BoundaryLayerProfile {
        let c = &self.constants;
        let nk = col.sigma.len();
        let g = col.gravity;
        let k = VON_KARMAN;
        let virt = col.virtual_factor;
        // Half-level heights from the hydrostatic relation with T_v.
        let mut zh = vec![0.0; nk + 1];
        for j in (1..nk).rev() {
            let tv = col.t[j] * (1.0 + virt * col.q[j]);
            zh[j] =
                zh[j + 1] + col.r_dry * tv * (col.sigma_half[j + 1] / col.sigma_half[j]).ln() / g;
        }
        let z = col.height;
        let thv: Vec<f64> = (0..nk)
            .map(|j| (col.t[j] + g * z[j] / col.cp[j]) * (1.0 + virt * col.q[j]))
            .collect();
        let speed2 = |j: usize| col.u[j] * col.u[j] + col.v[j] * col.v[j];
        // Surface kinematic fluxes.
        let low = nk - 1;
        let (ustar, wth, wq) = match f {
            Some(f) => (
                f.bulk.ustar,
                f.sensible_heat / (f.density * col.cp[low]),
                f.evaporation / f.density,
            ),
            None => (0.0, 0.0, 0.0),
        };
        let th_low = col.t[low] + g * z[low] / col.cp[low];
        let wthv = wth * (1.0 + virt * col.q[low]) + virt * th_low * wq;
        let l_ob = if wthv == 0.0 || ustar == 0.0 {
            f64::INFINITY
        } else {
            -ustar.powi(3) * thv[low] / (k * g * wthv)
        };
        // Boundary-layer height from the bulk Richardson number.
        let height_for = |theta_s: f64| -> f64 {
            let ri = |j: usize| g / theta_s * (thv[j] - theta_s) * z[j] / speed2(j).max(1e-12);
            let mut prev = (z[low], ri(low).min(c.ri_critical));
            if prev.1 >= c.ri_critical {
                return z[low];
            }
            for j in (0..low).rev() {
                let r = ri(j);
                if r >= c.ri_critical {
                    let w = (c.ri_critical - prev.1) / (r - prev.1);
                    return prev.0 + w * (z[j] - prev.0);
                }
                prev = (z[j], r);
            }
            z[0]
        };
        // θ_v at z_s = 10 m (HB93 3.12), or at the lowest level if that is
        // higher, by linear interpolation in z.
        let zs = 10.0_f64.max(z[low]);
        let thv_s = {
            let mut v = thv[low];
            for j in (0..low).rev() {
                if z[j] >= zs {
                    let w = (zs - z[j + 1]) / (z[j] - z[j + 1]);
                    v = thv[j + 1] + w * (thv[j] - thv[j + 1]);
                    break;
                }
            }
            v
        };
        let mut h = height_for(thv_s);
        let mut wstar = 0.0;
        if wthv > 0.0 {
            wstar = (g / thv[low] * wthv * h).cbrt();
            let wm = (ustar.powi(3) + c.c1 * wstar.powi(3)).cbrt();
            h = height_for(thv_s + c.b * wthv / wm);
            wstar = (g / thv[low] * wthv * h).cbrt();
        }
        let mut k_heat = vec![0.0; nk];
        let mut k_mom = vec![0.0; nk];
        let mut gamma = vec![[0.0; 2]; nk];
        for j in 1..nk {
            let zj = zh[j];
            // Local (free-atmosphere) K from the gradients across the half level.
            let dz = z[j - 1] - z[j];
            let du = col.u[j - 1] - col.u[j];
            let dv = col.v[j - 1] - col.v[j];
            let s2 = (du * du + dv * dv) / (dz * dz);
            let n2 = g / (0.5 * (thv[j - 1] + thv[j])) * (thv[j - 1] - thv[j]) / dz;
            let lambda = if zj <= 1000.0 {
                300.0
            } else {
                30.0 + 270.0 * (1.0 - zj / 1000.0).exp()
            };
            let l = 1.0 / (1.0 / (k * zj) + 1.0 / lambda);
            let k_loc = if n2 <= 0.0 {
                // l² S (1 − 18 Ri)^{1/2} = l² (S² − 18 N²)^{1/2}
                l * l * (s2 - 18.0 * n2).sqrt()
            } else if s2 == 0.0 {
                0.0
            } else {
                let ri = n2 / s2;
                l * l * s2.sqrt() / (1.0 + 10.0 * ri * (1.0 + 8.0 * ri))
            };
            let (mut kh, mut km) = (k_loc, k_loc);
            if zj < h && ustar > 0.0 {
                let shape = k * zj * (1.0 - zj / h).powi(2);
                let (wm, wt, gm) = if wthv <= 0.0 {
                    let phi = if l_ob.is_finite() {
                        phi_h_stable(zj / l_ob)
                    } else {
                        1.0
                    };
                    let w = ustar / phi;
                    (w, w, false)
                } else if zj < 0.1 * h {
                    let zeta = zj / l_ob;
                    let pm = (1.0 - 15.0 * zeta).powf(-1.0 / 3.0);
                    let ph = (1.0 - 15.0 * zeta).powf(-0.5);
                    (ustar / pm, ustar / ph, false)
                } else {
                    let zeta = 0.1 * h / l_ob;
                    let pm = (1.0 - 15.0 * zeta).powf(-1.0 / 3.0);
                    let ph = (1.0 - 15.0 * zeta).powf(-0.5);
                    let wm = (ustar.powi(3) + c.c1 * wstar.powi(3)).cbrt();
                    let pr = ph / pm + c.a * k * 0.1 * wstar / wm;
                    (wm, wm / pr, true)
                };
                kh = kh.max(shape * wt);
                km = km.max(shape * wm);
                if gm {
                    let wm = (ustar.powi(3) + c.c1 * wstar.powi(3)).cbrt();
                    let fac = c.a * wstar / (wm * wm * h);
                    gamma[j] = [fac * wth, fac * wq];
                }
            }
            k_heat[j] = kh;
            k_mom[j] = km;
        }
        BoundaryLayerProfile {
            height: h,
            wstar,
            obukhov_length: l_ob,
            half_height: zh,
            k_heat,
            k_momentum: k_mom,
            gamma,
        }
    }
}

impl ColumnForcing for BoundaryLayer {
    fn tendencies(&self, col: &ColumnState, out: &mut ColumnTendency) {
        let nk = col.sigma.len();
        let g = col.gravity;
        let f = self.surface.fluxes(col);
        let p = self.profile(col, f.as_ref());
        let dt = col.dt;
        if nk < 2 || dt <= 0.0 {
            // Without a step length only the surface fluxes act (lowest layer).
            if let Some(f) = &f {
                let low = nk - 1;
                let dp = (col.sigma_half[nk] - col.sigma_half[low]) * col.ps;
                let du = -g * f.stress[0] / dp;
                let dv = -g * f.stress[1] / dp;
                out.du[low] += du;
                out.dv[low] += dv;
                out.dt[low] += g * f.sensible_heat / (col.cp[low] * dp)
                    - (col.u[low] * du + col.v[low] * dv) / col.cp[low];
                out.dq[low] += g * f.evaporation / dp;
                f.record(
                    out.surface,
                    col.cp_vapour_excess * col.t[low] * f.evaporation,
                );
            }
            return;
        }
        let z = col.height;
        // Layer masses and half-level densities.
        let m: Vec<f64> = (0..nk)
            .map(|j| (col.sigma_half[j + 1] - col.sigma_half[j]) * col.ps / g)
            .collect();
        let rho_half = |j: usize| {
            let pj = col.sigma_half[j] * col.ps;
            let tv = 0.5
                * (col.t[j - 1] * (1.0 + col.virtual_factor * col.q[j - 1])
                    + col.t[j] * (1.0 + col.virtual_factor * col.q[j]));
            pj / (col.r_dry * tv)
        };
        let coef: Vec<[f64; 2]> = (0..nk)
            .map(|j| {
                if j == 0 {
                    [0.0, 0.0]
                } else {
                    let r = rho_half(j) / (z[j - 1] - z[j]);
                    [r * p.k_heat[j], r * p.k_momentum[j]]
                }
            })
            .collect();
        // Implicit solve for X with half-level conductances A_j, explicit
        // countergradient G_j = ρ_j K_j γ_j and explicit surface flux.
        let solve = |x: &[f64], a: &dyn Fn(usize) -> f64, gfl: &dyn Fn(usize) -> f64, fs: f64| {
            let (mut lo, mut di, mut up, mut rhs) =
                (vec![0.0; nk], vec![0.0; nk], vec![0.0; nk], vec![0.0; nk]);
            for kk in 0..nk {
                let above = if kk > 0 { a(kk) } else { 0.0 };
                let below = if kk + 1 < nk { a(kk + 1) } else { 0.0 };
                lo[kk] = -above;
                up[kk] = -below;
                di[kk] = m[kk] / dt + above + below;
                let g_above = if kk > 0 { gfl(kk) } else { 0.0 };
                let g_below = if kk + 1 < nk { gfl(kk + 1) } else { fs };
                rhs[kk] = m[kk] * x[kk] / dt + g_below - g_above;
            }
            solve_tridiagonal(&lo, &di, &up, &rhs)
        };
        let (fs_h, fs_e, fs_u, fs_v) = match &f {
            Some(f) => (f.sensible_heat, f.evaporation, -f.stress[0], -f.stress[1]),
            None => (0.0, 0.0, 0.0, 0.0),
        };
        let s: Vec<f64> = (0..nk).map(|j| col.cp[j] * col.t[j] + g * z[j]).collect();
        let ah = |j: usize| coef[j][0];
        let am = |j: usize| coef[j][1];
        let gs = |j: usize| coef[j][0] * (z[j - 1] - z[j]) * col.cp[j] * p.gamma[j][0];
        let gq = |j: usize| coef[j][0] * (z[j - 1] - z[j]) * p.gamma[j][1];
        let none = |_: usize| 0.0;
        let s1 = solve(&s, &ah, &gs, fs_h);
        let u1 = solve(col.u, &am, &none, fs_u);
        let v1 = solve(col.v, &am, &none, fs_v);
        let moist = col.virtual_factor != 0.0;
        let q1 = if moist {
            solve(col.q, &ah, &gq, fs_e)
        } else {
            col.q.to_vec()
        };
        let mut vapour_energy = 0.0;
        for j in 0..nk {
            let du = (u1[j] - col.u[j]) / dt;
            let dv = (v1[j] - col.v[j]) / dt;
            let dq = (q1[j] - col.q[j]) / dt;
            out.du[j] += du;
            out.dv[j] += dv;
            out.dq[j] += dq;
            out.dt[j] +=
                (s1[j] - s[j]) / (col.cp[j] * dt) - (col.u[j] * du + col.v[j] * dv) / col.cp[j];
            vapour_energy += m[j] * col.cp_vapour_excess * col.t[j] * dq;
        }
        if let Some(f) = &f {
            f.record(out.surface, vapour_energy);
        }
    }
}
