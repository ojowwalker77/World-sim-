//! Implicit heat conduction through a column of pure-water cells (ice,
//! snow) in mass coordinates under a massless surface skin: the solver
//! shared by sea ice and snow.
//!
//! Each cell holds mass μᵢ (kg m⁻²) and specific enthalpy hᵢ; its
//! temperature and liquid fraction follow from the water–ice equilibrium
//! (`worldsim_thermo::sea_ice` at zero salinity: IAPWS-06 ice and IAPWS-09
//! water). Backward Euler for
//!
//! ```text
//! μᵢ (hᵢ − hᵢ⁰)/Δt = G_{i−½} (T_{i−1} − Tᵢ) − G_{i+½} (Tᵢ − T_{i+1}) + Sᵢ
//! ```
//!
//! with the conductances G frozen at the start of the step, sources Sᵢ
//! (absorbed short-wave), the skin balance F(T_s) = G_top (T_s − T₁) on
//! top, and a bottom flux affine in the bottom cell's temperature. Newton
//! on (T_s, h₁ … h_N) with a tridiagonal Jacobian. When the skin would be
//! warmer than the melting point it is clamped there and the whole net
//! surface flux enters the top cell.

use worldsim_thermo::sea_ice::{sea_ice_equilibrium_si, SeaIceRegime};
use worldsim_thermo::seawater::STANDARD_PRESSURE;

use crate::surface::SurfaceError;

/// Equilibrium state of a pure-water cell.
#[derive(Debug, Clone, Copy)]
pub(crate) struct CellState {
    pub t: f64,
    pub dt_dh: f64,
    /// Liquid mass fraction.
    pub liquid: f64,
}

/// Temperature and liquid fraction of pure water substance of specific
/// enthalpy `h` (J/kg) at the sea-surface pressure.
pub(crate) fn cell_state(h: f64) -> Result<CellState, SurfaceError> {
    let e = sea_ice_equilibrium_si(0.0, h, STANDARD_PRESSURE)?;
    Ok(CellState {
        t: e.temperature,
        dt_dh: e.dt_dh,
        liquid: if e.regime == SeaIceRegime::Ice {
            0.0
        } else {
            e.brine_fraction
        },
    })
}

/// Heat leaving the bottom cell downward, affine in its temperature:
/// F = g T_N + c, W m⁻².
#[derive(Debug, Clone, Copy)]
pub(crate) struct BottomFlux {
    pub g: f64,
    pub c: f64,
}

/// Result of a column solve.
#[derive(Debug, Clone)]
pub(crate) struct ColumnSolution {
    pub t_skin: f64,
    /// New specific enthalpies, J/kg.
    pub h: Vec<f64>,
    /// Heat that left through the bottom, W m⁻² (downward positive).
    pub bottom_flux: f64,
}

/// Solves one backward-Euler step. `mass`, `old` (specific enthalpy),
/// `half` (half-cell resistance ½Δx/k, m² K W⁻¹) and `source` (W m⁻²) per
/// cell, top first; `skin(T_s)` returns the net surface flux into the skin
/// and its derivative.
#[allow(clippy::too_many_arguments)]
pub(crate) fn solve(
    mass: &[f64],
    old: &[f64],
    half: &[f64],
    source: &[f64],
    dt: f64,
    skin: &dyn Fn(f64) -> (f64, f64),
    ts_start: f64,
    t_melt: f64,
    bottom: BottomFlux,
) -> Result<ColumnSolution, SurfaceError> {
    let n = mass.len();
    assert!(n >= 1 && old.len() == n && half.len() == n && source.len() == n);
    let g_top = 1.0 / half[0];
    let faces: Vec<f64> = (0..n - 1).map(|i| 1.0 / (half[i] + half[i + 1])).collect();
    let scale = mass.iter().fold(0.0f64, |m, &v| m.max(v)) / dt;

    let attempt = |clamped: bool, ts_start: f64| -> Result<(f64, Vec<f64>), SurfaceError> {
        let mut hs = old.to_vec();
        let mut ts = if clamped { t_melt } else { ts_start };
        for _ in 0..100 {
            let st: Vec<CellState> = hs
                .iter()
                .map(|&h| cell_state(h))
                .collect::<Result<_, _>>()?;
            let m = n + 1;
            let (mut a, mut b, mut c, mut r) =
                (vec![0.0; m], vec![0.0; m], vec![0.0; m], vec![0.0; m]);
            if clamped {
                b[0] = 1.0;
                r[0] = -(ts - t_melt);
            } else {
                let (fr, dfr) = skin(ts);
                r[0] = -(fr - g_top * (ts - st[0].t));
                b[0] = dfr - g_top;
                c[0] = g_top * st[0].dt_dh;
            }
            for i in 0..n {
                let row = i + 1;
                let mu = mass[i];
                let (down, d_down) = if i + 1 < n {
                    (faces[i] * (st[i].t - st[i + 1].t), faces[i])
                } else {
                    (bottom.g * st[i].t + bottom.c, bottom.g)
                };
                if i == 0 && clamped {
                    let res = mu * (hs[i] - old[i]) / dt - skin(t_melt).0 + down - source[i];
                    r[row] = -res;
                    b[row] = mu / dt + d_down * st[i].dt_dh;
                } else {
                    let t_up = if i == 0 { ts } else { st[i - 1].t };
                    let g_up = if i == 0 { g_top } else { faces[i - 1] };
                    let res =
                        mu * (hs[i] - old[i]) / dt - g_up * (t_up - st[i].t) + down - source[i];
                    r[row] = -res;
                    b[row] = mu / dt + (g_up + d_down) * st[i].dt_dh;
                    a[row] = if i == 0 {
                        -g_up
                    } else {
                        -g_up * st[i - 1].dt_dh
                    };
                }
                if i + 1 < n {
                    c[row] = -faces[i] * st[i + 1].dt_dh;
                }
            }
            let r_skin = if clamped { 0.0 } else { r[0] };
            let d = thomas(&a, &b, &c, r.clone());
            // Limit the Newton step (the enthalpy–temperature relation has
            // a corner at the melting point): at most 10 K in T_s and
            // 20 kJ/kg in any h, scaled together.
            let mut lim = 1.0f64;
            lim = lim.min(10.0 / d[0].abs().max(1e-300));
            for v in &d[1..] {
                lim = lim.min(2.0e4 / v.abs().max(1e-300));
            }
            let d: Vec<f64> = d.iter().map(|v| v * lim.min(1.0)).collect();
            ts += d[0];
            let mut biggest = d[0].abs() * scale;
            for i in 0..n {
                hs[i] += d[i + 1];
                biggest = biggest.max((d[i + 1] * mass[i] / dt).abs());
            }
            // Converged when the residual heat rates or the update's
            // change to them fall below 1e-9 W m⁻².
            let worst = r.iter().skip(1).fold(r_skin.abs(), |m, v| m.max(v.abs()));
            if biggest < 1e-9 || worst < 1e-9 {
                return Ok((ts, hs));
            }
        }
        Err(SurfaceError::NoConvergence)
    };

    let (mut ts, mut hs) = attempt(false, ts_start.min(t_melt))?;
    if ts > t_melt {
        (ts, hs) = attempt(true, t_melt)?;
    }
    let t_n = cell_state(hs[n - 1])?.t;
    Ok(ColumnSolution {
        t_skin: ts,
        h: hs,
        bottom_flux: bottom.g * t_n + bottom.c,
    })
}

/// Thomas algorithm for a tridiagonal system.
pub(crate) fn thomas(a: &[f64], b: &[f64], c: &[f64], mut d: Vec<f64>) -> Vec<f64> {
    let n = d.len();
    let mut cp = vec![0.0; n];
    let mut beta = b[0];
    cp[0] = c[0] / beta;
    d[0] /= beta;
    for i in 1..n {
        beta = b[i] - a[i] * cp[i - 1];
        cp[i] = c[i] / beta;
        d[i] = (d[i] - a[i] * d[i - 1]) / beta;
    }
    for i in (0..n - 1).rev() {
        d[i] -= cp[i] * d[i + 1];
    }
    d
}
