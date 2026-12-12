//! Turbulent exchange between the surface and the lowest model level:
//! bulk formulas from Monin–Obukhov similarity theory.
//!
//! ```text
//! u*  = κ S / [ln(z/z₀ₘ) − Ψ_M(z/L) + Ψ_M(z₀ₘ/L)]
//! θ*  = κ (θ_a − θ_s) / [ln(z/z₀ₕ) − Ψ_H(z/L) + Ψ_H(z₀ₕ/L)]     (q* with z₀q)
//! L   = θ_v u*² / (κ g θ_v*),   θ_v* = θ*(1 + c q_a) + c θ_a q*,   c = 1/ε − 1
//! τ = ρ C_M S v_a,   H = ρ c_p,m C_H S (θ_s − θ_a),   E = ρ C_Q S (q_s − q_a)
//! C_M = (u*/S)²,   C_H = u* θ*/(S (θ_a − θ_s)),   C_Q likewise
//! S² = |v_a|² + (β w*)²,   w* = (g/θ_v · (−u* θ_v*) · z_i)^{1/3} when unstable
//! ```
//!
//! θ_a = T_a + g z/c_p,m is the dry static energy of the lowest level over
//! c_p,m, θ_s = T_s. Stability functions: Businger–Dyer in the integrated
//! form of Paulson (1970) for ζ < 0 (x = (1 − 16ζ)^{1/4}),
//!
//! ```text
//! Ψ_M = 2 ln((1+x)/2) + ln((1+x²)/2) − 2 atan x + π/2,   Ψ_H = 2 ln((1+x²)/2)
//! ```
//!
//! and Beljaars & Holtslag (1991) for ζ ≥ 0 (a = 1, b = 2/3, c = 5,
//! d = 0.35), which keep turbulence going in very stable air:
//!
//! ```text
//! Ψ_M = −aζ − b(ζ − c/d) e^{−dζ} − bc/d
//! Ψ_H = −(1 + 2aζ/3)^{3/2} − b(ζ − c/d) e^{−dζ} − bc/d + 1
//! ```
//!
//! Open-water roughness (COARE 3.0, Fairall et al. 2003):
//! z₀ₘ = α u*²/g + 0.11 ν/u* with Charnock α = 0.011 up to U₁₀ₙ = 10 m s⁻¹,
//! rising linearly to 0.018 at 18 m s⁻¹ and constant above, and
//! z₀ₕ = z₀q = min(1.15 × 10⁻⁴, 5.5 × 10⁻⁵ R_r^{−0.6}), R_r = u* z₀ₘ/ν.
//! The gustiness factor β = 1.2 is Beljaars' (1995) value quoted by
//! Fairall et al.; the convective boundary-layer depth z_i is a parameter
//! until the boundary-layer scheme supplies it.
//!
//! Model card: `docs/models/surface-layer.md`.

use crate::primitive::{ColumnForcing, ColumnState, ColumnTendency, Roughness};

/// von Kármán constant, 0.40 for velocity and scalars (Fairall et al.
/// 2003, §2b).
pub const VON_KARMAN: f64 = 0.40;

/// Ψ_M(ζ): Paulson (1970) for ζ < 0, Beljaars & Holtslag (1991) for ζ ≥ 0.
pub fn psi_m(zeta: f64) -> f64 {
    if zeta < 0.0 {
        let x = (1.0 - 16.0 * zeta).powf(0.25);
        2.0 * ((1.0 + x) / 2.0).ln() + ((1.0 + x * x) / 2.0).ln() - 2.0 * x.atan()
            + std::f64::consts::FRAC_PI_2
    } else {
        let (a, b, c, d) = (1.0, 2.0 / 3.0, 5.0, 0.35);
        -a * zeta - b * (zeta - c / d) * (-d * zeta).exp() - b * c / d
    }
}

/// Ψ_H(ζ) (also used for moisture).
pub fn psi_h(zeta: f64) -> f64 {
    if zeta < 0.0 {
        let x = (1.0 - 16.0 * zeta).powf(0.25);
        2.0 * ((1.0 + x * x) / 2.0).ln()
    } else {
        let (a, b, c, d) = (1.0, 2.0 / 3.0, 5.0, 0.35);
        -(1.0 + 2.0 * a * zeta / 3.0).powf(1.5) - b * (zeta - c / d) * (-d * zeta).exp() - b * c / d
            + 1.0
    }
}

/// Inputs of the bulk solver for one column (SI units).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BulkInput {
    /// Height of the lowest model level above the surface, m.
    pub z: f64,
    /// Resolved wind speed at z, m s⁻¹.
    pub wind: f64,
    /// θ_a = T_a + g z/c_p,m, K.
    pub theta_air: f64,
    /// Specific humidity at z, kg kg⁻¹.
    pub q_air: f64,
    /// Surface skin temperature, K.
    pub t_skin: f64,
    /// Surface specific humidity, kg kg⁻¹.
    pub q_surface: f64,
    /// Roughness.
    pub roughness: Roughness,
    /// 1/ε − 1.
    pub virtual_factor: f64,
    /// Gravity, m s⁻².
    pub gravity: f64,
    /// Gustiness factor β.
    pub gust_beta: f64,
    /// Convective boundary-layer depth z_i, m.
    pub boundary_layer_depth: f64,
}

/// Result of the bulk solver.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BulkTransfer {
    /// Friction velocity u*, m s⁻¹.
    pub ustar: f64,
    /// Temperature scale θ*, K.
    pub theta_star: f64,
    /// Humidity scale q*, kg kg⁻¹.
    pub q_star: f64,
    /// Stability parameter ζ = z/L.
    pub zeta: f64,
    /// Wind speed with gustiness S, m s⁻¹.
    pub speed: f64,
    /// Transfer coefficients C_M, C_H, C_Q.
    pub cm: f64,
    /// Heat transfer coefficient C_H.
    pub ch: f64,
    /// Moisture transfer coefficient C_Q.
    pub cq: f64,
    /// Roughness lengths z₀ₘ, z₀ₕ, z₀q used, m.
    pub z0: [f64; 3],
    /// Iterations used.
    pub iterations: usize,
}

fn ocean_roughness(ustar: f64, nu: f64, g: f64) -> [f64; 3] {
    // Charnock α from the 10-m neutral wind of the current u* (fixed point
    // inside the outer iteration).
    let mut z0 = 0.011 * ustar * ustar / g + 0.11 * nu / ustar;
    for _ in 0..100 {
        let u10n = ustar / VON_KARMAN * (10.0 / z0).ln();
        let alpha = 0.011 + 0.007 * ((u10n - 10.0) / 8.0).clamp(0.0, 1.0);
        let next = alpha * ustar * ustar / g + 0.11 * nu / ustar;
        let done = (next - z0).abs() <= 1e-14 * z0;
        z0 = next;
        if done {
            break;
        }
    }
    let rr = ustar * z0 / nu;
    let zs = (5.5e-5 * rr.powf(-0.6)).min(1.15e-4);
    [z0, zs, zs]
}

/// Solves the Monin–Obukhov bulk relations by fixed-point iteration on
/// ζ = z/L (with under-relaxation), to relative change 10⁻¹².
pub fn bulk_transfer(inp: &BulkInput) -> BulkTransfer {
    let k = VON_KARMAN;
    let c = inp.virtual_factor;
    let dtheta = inp.theta_air - inp.t_skin;
    let dq = inp.q_air - inp.q_surface;
    let theta_v = inp.theta_air * (1.0 + c * inp.q_air);
    let mut zeta: f64 = 0.0;
    let mut speed = inp.wind.max(0.1);
    let mut ustar = k * speed / 10.0;
    let mut out = None;
    for it in 0..500 {
        let z0 = match inp.roughness {
            Roughness::Fixed { z0m, z0h, z0q } => [z0m, z0h, z0q],
            Roughness::Ocean {
                air_kinematic_viscosity,
            } => ocean_roughness(ustar.max(1e-6), air_kinematic_viscosity, inp.gravity),
        };
        let l = if zeta == 0.0 {
            f64::INFINITY
        } else {
            inp.z / zeta
        };
        let fm = (inp.z / z0[0]).ln() - psi_m(zeta) + psi_m(z0[0] / l);
        let fh = (inp.z / z0[1]).ln() - psi_h(zeta) + psi_h(z0[1] / l);
        let fq = (inp.z / z0[2]).ln() - psi_h(zeta) + psi_h(z0[2] / l);
        let ustar_old = ustar;
        ustar = k * speed / fm;
        let ts = k * dtheta / fh;
        let qs = k * dq / fq;
        let tvs = ts * (1.0 + c * inp.q_air) + c * inp.theta_air * qs;
        let zeta_new = (k * inp.gravity * inp.z * tvs / (theta_v * ustar * ustar)).clamp(-1e3, 1e3);
        // Gustiness from the buoyancy flux −u* θ_v* (unstable only).
        let buoy = -ustar * tvs * inp.gravity / theta_v;
        let wstar = if buoy > 0.0 {
            (buoy * inp.boundary_layer_depth).cbrt()
        } else {
            0.0
        };
        let speed_new = (inp.wind * inp.wind + (inp.gust_beta * wstar).powi(2)).sqrt();
        let done = (zeta_new - zeta).abs() <= 1e-12 * (1.0 + zeta.abs())
            && (speed_new - speed).abs() <= 1e-12 * speed
            && (ustar - ustar_old).abs() <= 1e-12 * ustar;
        let cm = (ustar / speed).powi(2);
        let ch = k * k / (fm * fh);
        let cq = k * k / (fm * fq);
        out = Some(BulkTransfer {
            ustar,
            theta_star: ts,
            q_star: qs,
            zeta,
            speed,
            cm,
            ch,
            cq,
            z0,
            iterations: it + 1,
        });
        if done {
            break;
        }
        zeta = 0.5 * (zeta + zeta_new);
        speed = 0.5 * (speed + speed_new.max(1e-3));
    }
    out.expect("at least one iteration")
}

/// Surface turbulent fluxes as column physics: stress, sensible heat and
/// evaporation enter the lowest model layer, and the kinetic energy the
/// stress removes is returned to the layer as heat (frictional
/// dissipation), so total energy changes only by the surface fluxes.
/// Acts only on columns with a coupled surface.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SurfaceLayer {
    /// Gustiness factor β (1.2).
    pub gust_beta: f64,
    /// Convective boundary-layer depth z_i, m.
    pub boundary_layer_depth: f64,
}

impl SurfaceLayer {
    /// β = 1.2 (Beljaars 1995) and z_i = 600 m (Fairall et al. 1996).
    pub fn new() -> Self {
        Self {
            gust_beta: 1.2,
            boundary_layer_depth: 600.0,
        }
    }

    /// The bulk solution for the lowest level of a column with a surface.
    pub fn transfer(&self, col: &ColumnState) -> Option<BulkTransfer> {
        let s = col.surface?;
        let k = col.sigma.len() - 1;
        let z = col.height[k];
        Some(bulk_transfer(&BulkInput {
            z,
            wind: col.u[k].hypot(col.v[k]),
            theta_air: col.t[k] + col.gravity * z / col.cp[k],
            q_air: col.q[k],
            t_skin: s.t_skin,
            q_surface: s.q_surface,
            roughness: s.roughness,
            virtual_factor: col.virtual_factor,
            gravity: col.gravity,
            gust_beta: self.gust_beta,
            boundary_layer_depth: self.boundary_layer_depth,
        }))
    }
}

impl Default for SurfaceLayer {
    fn default() -> Self {
        Self::new()
    }
}

/// Surface fluxes of one column (upward positive; SI units).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SurfaceFluxes {
    /// Stress on the atmosphere τ_x, τ_y, N m⁻².
    pub stress: [f64; 2],
    /// Sensible heat flux H, W m⁻².
    pub sensible_heat: f64,
    /// Evaporation E, kg m⁻² s⁻¹ (zero for dry air).
    pub evaporation: f64,
    /// ∂H/∂T_s, W m⁻² K⁻¹.
    pub dsensible_dtskin: f64,
    /// ∂E/∂q_s, kg m⁻² s⁻¹.
    pub devaporation_dqsurface: f64,
    /// Air density at the lowest level, kg m⁻³.
    pub density: f64,
    /// The bulk solution.
    pub bulk: BulkTransfer,
}

impl SurfaceLayer {
    /// Bulk surface fluxes of a column with a coupled surface.
    pub fn fluxes(&self, col: &ColumnState) -> Option<SurfaceFluxes> {
        let b = self.transfer(col)?;
        let s = col.surface?;
        let k = col.sigma.len() - 1;
        let (t, q, cp) = (col.t[k], col.q[k], col.cp[k]);
        let p = col.sigma[k] * col.ps;
        let rho = p / (col.r_dry * t * (1.0 + col.virtual_factor * q));
        let theta_a = t + col.gravity * col.height[k] / cp;
        let moist = col.virtual_factor != 0.0;
        let dhdt = rho * cp * b.ch * b.speed;
        let dedq = if moist { rho * b.cq * b.speed } else { 0.0 };
        Some(SurfaceFluxes {
            stress: [
                rho * b.cm * b.speed * col.u[k],
                rho * b.cm * b.speed * col.v[k],
            ],
            sensible_heat: dhdt * (s.t_skin - theta_a),
            evaporation: dedq * (s.q_surface - q),
            dsensible_dtskin: dhdt,
            devaporation_dqsurface: dedq,
            density: rho,
            bulk: b,
        })
    }
}

impl SurfaceFluxes {
    /// Adds these fluxes to a surface exchange record; `vapour_energy` is
    /// the energy the evaporated vapour adds to the atmosphere, W m⁻².
    pub fn record(&self, ex: &mut crate::primitive::SurfaceExchange, vapour_energy: f64) {
        ex.sensible_heat += self.sensible_heat;
        ex.evaporation += self.evaporation;
        ex.stress_x += self.stress[0];
        ex.stress_y += self.stress[1];
        ex.dsensible_dtskin += self.dsensible_dtskin;
        ex.devaporation_dqsurface += self.devaporation_dqsurface;
        ex.energy_into_atmosphere += self.sensible_heat + vapour_energy;
    }
}

impl ColumnForcing for SurfaceLayer {
    fn tendencies(&self, col: &ColumnState, out: &mut ColumnTendency) {
        let Some(f) = self.fluxes(col) else {
            return;
        };
        let k = col.sigma.len() - 1;
        let (t, cp) = (col.t[k], col.cp[k]);
        let dp = (col.sigma_half[k + 1] - col.sigma_half[k]) * col.ps;
        let g = col.gravity;
        let du = -g * f.stress[0] / dp;
        let dv = -g * f.stress[1] / dp;
        out.du[k] += du;
        out.dv[k] += dv;
        out.dt[k] += g * f.sensible_heat / (cp * dp) - (col.u[k] * du + col.v[k] * dv) / cp;
        out.dq[k] += g * f.evaporation / dp;
        f.record(out.surface, col.cp_vapour_excess * t * f.evaporation);
    }
}
