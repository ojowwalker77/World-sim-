//! Moist convection for the atmosphere core: the simplified Betts–Miller
//! scheme of Frierson (J. Atmos. Sci. 64, 1959–1976 (2007), §2; F07),
//! after Betts (Q. J. R. Meteorol. Soc. 112, 677–691 (1986)) and Betts &
//! Miller (1986).
//!
//! Where a surface parcel lifted along its dry adiabat and then a virtual
//! pseudo-adiabat has CAPE, temperature and humidity between the surface
//! and the parcel's level of zero buoyancy relax towards the parcel
//! profile T_ref and a fixed relative humidity of it, q_ref = RH q_s(T_ref):
//!
//! ```text
//! ∂T/∂t = −(T − T_ref)/τ,   ∂q/∂t = −(q − q_ref)/τ           (F07 eqs. 1–2)
//! P_q = −∫ ∂q/∂t dp/g,      P_T = ∫ (c_p,m/L) ∂T/∂t dp/g       (eqs. 3–4)
//! ```
//!
//! - Deep convection (P_q > 0, P_T > 0): T_ref is shifted by one constant
//!   over the layer so that moist enthalpy is conserved,
//!   ∫ (c_p,m ∂T/∂t + L ∂q/∂t) dp = 0 (eqs. 5–6); precipitation P_q.
//! - Shallow convection (P_T > 0, P_q ≤ 0): the "shallower" scheme
//!   (eqs. 7–9): the layer is reduced from the top until P_q = 0, then
//!   enthalpy is conserved by the same shift; no precipitation.
//! - Otherwise no convection.
//!
//! The parcel starts at the lowest model level, follows its dry adiabat to
//! the lifting condensation level (solved exactly, not tabulated), then the
//! pseudo-adiabat dT/d ln p = (κT + L r_s/c_p)/(1 + L² r_s/(c_p R_v T²))
//! (condensate removed, vapour heat capacity neglected), integrated by RK4
//! with the saturation of [`humid_air`] (liquid, supercooled below
//! 273.16 K) and L_v(T) from IAPWS. Buoyancy uses virtual temperature.
//!
//! Model card: `docs/models/convection.md`.

use crate::primitive::{ColumnForcing, ColumnState, ColumnTendency};
use worldsim_thermo::humid_air;
use worldsim_thermo::ice::TRIPLE_POINT_TEMPERATURE;

/// Simplified Betts–Miller convection (F07). Parameters: relaxation time τ
/// and reference relative humidity RH.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BettsMiller {
    /// Relaxation time τ_SBM, s.
    pub relaxation_time: f64,
    /// Reference relative humidity RH_SBM (of the parcel's saturation).
    pub relative_humidity: f64,
}

impl Default for BettsMiller {
    /// F07 control: τ = 2 h, RH = 0.7.
    fn default() -> Self {
        Self {
            relaxation_time: 7200.0,
            relative_humidity: 0.7,
        }
    }
}

fn qs(t: f64, p: f64) -> f64 {
    humid_air::saturation_specific_humidity_si(t, p, false)
}

/// Slope dT/d ln p of the pseudo-adiabat at (T, p).
fn moist_slope(t: f64, p: f64, r_dry: f64, cp_dry: f64, r_vap: f64) -> f64 {
    let q = qs(t, p);
    let r = q / (1.0 - q);
    let l = humid_air::latent_heat_vaporization_si(t);
    (r_dry / cp_dry * t + l * r / cp_dry) / (1.0 + l * l * r / (cp_dry * r_vap * t * t))
}

/// Temperature at `p1` of the saturated pseudo-adiabat through (`t0`,
/// `p0`), by RK4 in ln p with steps of at most 0.0025 in ln p. The step
/// that crosses 273.16 K, where the saturation formula changes (IAPWS
/// above, Murphy–Koop supercooled below) and the slope has a kink, is
/// redone in 20 sub-steps.
pub fn pseudo_adiabat(t0: f64, p0: f64, p1: f64, r_dry: f64, cp_dry: f64, r_vap: f64) -> f64 {
    let f = |t: f64, x: f64| moist_slope(t, x.exp(), r_dry, cp_dry, r_vap);
    let rk4 = |t: f64, x: f64, h: f64| {
        let k1 = f(t, x);
        let k2 = f(t + 0.5 * h * k1, x + 0.5 * h);
        let k3 = f(t + 0.5 * h * k2, x + 0.5 * h);
        let k4 = f(t + h * k3, x + h);
        t + h / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
    };
    let span = (p1 / p0).ln();
    let n = ((span.abs() / 0.0025).ceil() as usize).max(1);
    let h = span / n as f64;
    let mut x = p0.ln();
    let mut t = t0;
    for _ in 0..n {
        let mut next = rk4(t, x, h);
        if (t - TRIPLE_POINT_TEMPERATURE) * (next - TRIPLE_POINT_TEMPERATURE) < 0.0 {
            next = t;
            for j in 0..20 {
                next = rk4(next, x + j as f64 * h / 20.0, h / 20.0);
            }
        }
        t = next;
        x += h;
    }
    t
}

/// Lifting condensation level of air (T, p, q) lifted dry-adiabatically:
/// (p_LCL, T_LCL) with q_s(T_LCL, p_LCL) = q and T_LCL = T (p_LCL/p)^κ, or
/// `None` above `p_min`.
pub fn lifting_condensation_level(
    t: f64,
    p: f64,
    q: f64,
    kappa: f64,
    p_min: f64,
) -> Option<(f64, f64)> {
    let temp = |x: f64| t * (x / p).powf(kappa);
    let f = |x: f64| qs(temp(x), x) - q;
    if f(p) <= 0.0 {
        return Some((p, t));
    }
    if f(p_min) > 0.0 {
        return None;
    }
    let (mut lo, mut hi) = (p_min, p); // f(lo) ≤ 0 < f(hi)
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if f(mid) > 0.0 {
            hi = mid;
        } else {
            lo = mid;
        }
        if hi - lo < 1e-12 * p {
            break;
        }
    }
    let x = 0.5 * (lo + hi);
    Some((x, temp(x)))
}

/// A lifted surface parcel.
#[derive(Debug, Clone, PartialEq)]
pub struct Parcel {
    /// Parcel temperature at each full level, K (environment above the
    /// level of zero buoyancy or where the parcel is undefined).
    pub t: Vec<f64>,
    /// Parcel specific humidity (q of the surface air below the LCL,
    /// saturation above).
    pub q: Vec<f64>,
    /// Pressure of the lifting condensation level, Pa.
    pub lcl: f64,
    /// Convective available potential energy, J kg⁻¹ (with T_v).
    pub cape: f64,
    /// Convective inhibition below the level of free convection, J kg⁻¹.
    pub cin: f64,
    /// Index of the highest buoyant level (the level of zero buoyancy is
    /// just above it); `None` without CAPE.
    pub top: Option<usize>,
}

impl BettsMiller {
    /// Lifts the lowest-level air of the column.
    pub fn parcel(&self, col: &ColumnState) -> Option<Parcel> {
        let nk = col.t.len();
        let s = nk - 1;
        let p: Vec<f64> = col.sigma.iter().map(|x| x * col.ps).collect();
        let kappa = col.r_dry / col.cp_dry;
        let eps = 1.0 / (1.0 + col.virtual_factor);
        let r_vap = col.r_dry / eps;
        let (q0, t0) = (col.q[s].max(0.0), col.t[s]);
        let (lcl, tlcl) = lifting_condensation_level(t0, p[s], q0, kappa, p[0])?;
        // ln p thickness of each layer (the top layer from its full level
        // to σ_{3/2}, doubled).
        let dlnp = |k: usize| {
            if k == 0 {
                2.0 * (col.sigma_half[1] / col.sigma[0]).ln()
            } else {
                (col.sigma_half[k + 1] / col.sigma_half[k]).ln()
            }
        };
        let mut tp = col.t.to_vec();
        let mut qp = col.q.to_vec();
        let (mut cape, mut cin) = (0.0, 0.0);
        let mut free = false;
        let mut top = None;
        let mut last = (lcl, tlcl);
        for k in (0..nk).rev() {
            if p[k] >= lcl {
                tp[k] = t0 * (p[k] / p[s]).powf(kappa);
                qp[k] = q0;
            } else {
                tp[k] = pseudo_adiabat(last.1, last.0, p[k], col.r_dry, col.cp_dry, r_vap);
                qp[k] = qs(tp[k], p[k]);
                last = (p[k], tp[k]);
            }
            let tvp = tp[k] * (1.0 + col.virtual_factor * qp[k]);
            let tve = col.t[k] * (1.0 + col.virtual_factor * col.q[k]);
            let b = col.r_dry * (tvp - tve) * dlnp(k);
            if tvp > tve {
                cape += b;
                free = true;
                top = Some(k);
            } else if free {
                break;
            } else {
                cin -= b;
            }
        }
        let top = top?;
        // Above the zero-buoyancy level the reference is the environment.
        tp[..top].copy_from_slice(&col.t[..top]);
        qp[..top].copy_from_slice(&col.q[..top]);
        Some(Parcel {
            t: tp,
            q: qp,
            lcl,
            cape,
            cin,
            top: Some(top),
        })
    }

    /// Convective tendencies of one column: (dT/dt, dq/dt, precipitation
    /// kg m⁻² s⁻¹), all zero without convection. Moist enthalpy
    /// Σ (c_p,m dT + L_v dq) Δp is zero exactly, and the precipitation is
    /// −Σ dq Δp/g.
    pub fn column(&self, col: &ColumnState) -> (Vec<f64>, Vec<f64>, f64) {
        let nk = col.t.len();
        let mut dt = vec![0.0; nk];
        let mut dq = vec![0.0; nk];
        let Some(parcel) = self.parcel(col) else {
            return (dt, dq, 0.0);
        };
        let top = parcel.top.expect("parcel with CAPE has a top");
        let tau = self.relaxation_time;
        let g = col.gravity;
        let dp: Vec<f64> = (0..nk)
            .map(|k| (col.sigma_half[k + 1] - col.sigma_half[k]) * col.ps)
            .collect();
        let lat: Vec<f64> = col
            .t
            .iter()
            .map(|&t| humid_air::latent_heat_vaporization_si(t))
            .collect();
        let (mut pq, mut pt) = (0.0, 0.0);
        for k in top..nk {
            let p = col.sigma[k] * col.ps;
            let qref = self.relative_humidity * qs(parcel.t[k], p);
            dt[k] = -(col.t[k] - parcel.t[k]) / tau;
            dq[k] = -(col.q[k] - qref) / tau;
            pq -= dq[k] * dp[k] / g;
            pt += col.cp[k] / lat[k] * dt[k] * dp[k] / g;
        }
        // Uniform T_ref shift over [from, nk) conserving moist enthalpy.
        let conserve = |from: usize, dt: &mut [f64], dq: &[f64]| {
            let (mut num, mut den) = (0.0, 0.0);
            for k in from..nk {
                num += (col.cp[k] * dt[k] + lat[k] * dq[k]) * dp[k];
                den += col.cp[k] * dp[k];
            }
            let c = -num / den;
            for x in dt[from..nk].iter_mut() {
                *x += c;
            }
        };
        if pq > 0.0 && pt > 0.0 {
            conserve(top, &mut dt, &dq);
        } else if pt > 0.0 {
            // Shallower: drop levels from the top until P_q ≥ 0, then
            // scale the last dropped level back in so that P_q = 0.
            let mut k = top;
            while pq < 0.0 && k < nk {
                pq += dq[k] * dp[k] / g;
                k += 1;
            }
            if pq < 0.0 || k == top {
                return (vec![0.0; nk], vec![0.0; nk], 0.0);
            }
            let ktop = k - 1;
            for j in top..ktop {
                dt[j] = 0.0;
                dq[j] = 0.0;
            }
            // Levels below ktop precipitate P_q ≥ 0; level ktop keeps the
            // fraction f of its (moistening) tendencies that brings the
            // total to zero: P_q − f dq Δp/g = 0.
            let f = if dq[ktop] != 0.0 {
                (pq * g / (dq[ktop] * dp[ktop])).clamp(0.0, 1.0)
            } else {
                0.0
            };
            dq[ktop] *= f;
            dt[ktop] *= f;
            // Exact water conservation: remove the rounding residue.
            let rest: f64 = (ktop + 1..nk).map(|j| dq[j] * dp[j]).sum();
            dq[ktop] = -rest / dp[ktop];
            conserve(ktop, &mut dt, &dq);
        } else {
            return (vec![0.0; nk], vec![0.0; nk], 0.0);
        }
        let rain = -(0..nk).map(|k| dq[k] * dp[k]).sum::<f64>() / g;
        (dt, dq, rain)
    }
}

impl ColumnForcing for BettsMiller {
    fn tendencies(&self, col: &ColumnState, out: &mut ColumnTendency) {
        let (dt, dq, rain) = self.column(col);
        let mut heating = 0.0;
        for k in 0..dt.len() {
            out.dt[k] += dt[k];
            out.dq[k] += dq[k];
            let dp = (col.sigma_half[k + 1] - col.sigma_half[k]) * col.ps;
            heating +=
                (col.cp[k] * dt[k] + col.cp_vapour_excess * col.t[k] * dq[k]) * dp / col.gravity;
        }
        out.surface.latent_heating += heating;
        if col.t[col.t.len() - 1] < TRIPLE_POINT_TEMPERATURE {
            out.surface.snow += rain;
        } else {
            out.surface.rain += rain;
        }
    }
}
