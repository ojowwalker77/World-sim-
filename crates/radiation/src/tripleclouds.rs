//! The "Tripleclouds" solver for partially cloudy columns (Shonk & Hogan,
//! J. Climate 21, 2352 (2008); Hogan & Bozzo, J. Adv. Model. Earth Syst.
//! 10, 1990 (2018)), a port of ecRad's `radiation_tripleclouds_lw/sw`,
//! `radiation_regions`, `radiation_overlap` and `radiation_two_stream`.
//!
//! Each layer is split into three regions: clear sky and two cloudy
//! regions of different optical depth that represent the horizontal
//! variability of the cloud water (a gamma distribution with the given
//! fractional standard deviation). Fluxes are computed in each region with
//! two-stream equations and passed between layers by overlap matrices from
//! the exponential–random overlap parameter α between adjacent layers
//! (Hogan & Illingworth, Q. J. R. Meteorol. Soc. 126, 2903 (2000)); the
//! inhomogeneities overlap with α^(1/0.5) (`cloud_inhom_decorr_scaling`).
//!
//! Two-stream coefficients: shortwave, Zdunkowski et al. (1980) "PIFM";
//! longwave with scattering, γ₁ = D − Dω(1 + g)/2, γ₂ = Dω(1 − g)/2 with
//! D = 1.66 (Fu et al., J. Atmos. Sci. 54, 2799 (1997)); layer solutions of
//! Meador & Weaver (J. Atmos. Sci. 37, 630 (1980)); Planck source linear in
//! optical depth between half levels. Clear-sky layers without scattering
//! use exact transmittance exp(−Dτ).
//!
//! Model card: `docs/models/cloud-optics.md`.

/// Number of regions.
const NREG: usize = 3;

/// The two-stream diffusivity of the longwave, D = 1.66.
pub const LW_DIFFUSIVITY: f64 = 1.66;

/// Settings, with ecRad's defaults.
#[derive(Debug, Clone, Copy)]
pub struct Settings {
    /// Cloud fractions below this are treated as clear.
    pub cloud_fraction_threshold: f64,
    /// Ratio of the overlap decorrelation length of the inhomogeneities to
    /// that of the cloud boundaries.
    pub inhom_decorr_scaling: f64,
}

impl Default for Settings {
    fn default() -> Self {
        Self {
            cloud_fraction_threshold: 1e-6,
            inhom_decorr_scaling: 0.5,
        }
    }
}

/// Cloud geometry of a column, top down.
#[derive(Debug, Clone, Copy)]
pub struct CloudGeometry<'a> {
    /// Cloud fraction per layer (K).
    pub fraction: &'a [f64],
    /// Fractional standard deviation of the in-cloud water content (K).
    pub fractional_std: &'a [f64],
    /// Overlap parameter α between layers k and k+1 (K − 1).
    pub overlap_param: &'a [f64],
}

/// Fractions of the three regions and the optical-depth scaling of the two
/// cloudy ones, per layer: ecRad's `calc_region_properties` for a gamma
/// distribution of in-cloud optical depth.
pub fn region_properties(
    geometry: &CloudGeometry,
    threshold: f64,
) -> (Vec<[f64; NREG]>, Vec<[f64; NREG]>) {
    const MIN_GAMMA_OD_SCALING: f64 = 0.025;
    const MIN_LOWER_FRAC: f64 = 0.5;
    const MAX_LOWER_FRAC: f64 = 0.9;
    const FSD_AT_MIN: f64 = 1.5;
    const FSD_AT_MAX: f64 = 3.725;
    let gradient = (MAX_LOWER_FRAC - MIN_LOWER_FRAC) / (FSD_AT_MAX - FSD_AT_MIN);
    let intercept = MIN_LOWER_FRAC - FSD_AT_MIN * gradient;
    let mut fracs = Vec::with_capacity(geometry.fraction.len());
    let mut scaling = Vec::with_capacity(geometry.fraction.len());
    for (&cf, &fsd) in geometry.fraction.iter().zip(geometry.fractional_std) {
        if cf < threshold {
            fracs.push([1.0, 0.0, 0.0]);
            scaling.push([1.0, 1.0, 1.0]);
        } else {
            let f2 = cf * (intercept + fsd * gradient).clamp(MIN_LOWER_FRAC, MAX_LOWER_FRAC);
            let s2 = MIN_GAMMA_OD_SCALING
                + (1.0 - MIN_GAMMA_OD_SCALING)
                    * (-fsd * (1.0 + 0.5 * fsd * (1.0 + 0.5 * fsd))).exp();
            let f1 = 1.0 - cf;
            let f3 = 1.0 - f1 - f2;
            fracs.push([f1, f2, f3]);
            scaling.push([1.0, s2, (cf - f2 * s2) / f3]);
        }
    }
    (fracs, scaling)
}

type Mat = [[f64; NREG]; NREG];

fn alpha_overlap_matrix(op: f64, op_inhom: f64, upper: &[f64; NREG], lower: &[f64; NREG]) -> Mat {
    let mut m = [[0.0; NREG]; NREG];
    let cf_u = upper[1] + upper[2];
    let cf_l = lower[1] + lower[2];
    let pair = op * cf_u.max(cf_l) + (1.0 - op) * (cf_u + cf_l - cf_u * cf_l);
    m[0][0] = 1.0 - pair;
    let inv = 1.0 / cf_l.max(1e-6);
    m[0][1] = (pair - cf_u) * lower[1] * inv;
    m[0][2] = (pair - cf_u) * lower[2] * inv;
    let inv = 1.0 / cf_u.max(1e-6);
    m[1][0] = (pair - cf_l) * upper[1] * inv;
    m[2][0] = (pair - cf_l) * upper[2] * inv;
    let both = cf_u + cf_l - pair;
    let u = upper[2] / cf_u.max(1e-6);
    let l = lower[2] / cf_l.max(1e-6);
    let pair = op_inhom * u.max(l) + (1.0 - op_inhom) * (u + l - u * l);
    m[1][1] = both * (1.0 - pair);
    m[1][2] = both * (pair - u);
    m[2][1] = both * (pair - l);
    m[2][2] = both * (u + l - pair);
    m
}

/// Overlap matrices at each half level (K+1): `u[k][i][j]` maps quantities
/// in region j of layer k to region i of layer k−1 (upward), `v[k][i][j]`
/// region j of layer k−1 to region i of layer k (downward); and the total
/// cloud cover. ecRad's `calc_overlap_matrices` (α overlap).
#[allow(clippy::type_complexity)]
pub fn overlap_matrices(
    fracs: &[[f64; NREG]],
    overlap_param: &[f64],
    settings: &Settings,
) -> (Vec<Mat>, Vec<Mat>, f64) {
    let nlev = fracs.len();
    let thr = settings.cloud_fraction_threshold;
    let mut u = vec![[[0.0; NREG]; NREG]; nlev + 1];
    let mut v = vec![[[0.0; NREG]; NREG]; nlev + 1];
    let mut upper = [1.0, 0.0, 0.0];
    for k in 0..=nlev {
        let lower = if k == nlev { [1.0, 0.0, 0.0] } else { fracs[k] };
        let (op, op_inhom) = if k == 0 || k == nlev {
            (1.0, 1.0)
        } else {
            let a = overlap_param[k - 1];
            (
                a,
                if a >= 0.0 {
                    a.powf(1.0 / settings.inhom_decorr_scaling)
                } else {
                    a
                },
            )
        };
        let m = alpha_overlap_matrix(op, op_inhom, &upper, &lower);
        for iu in 0..NREG {
            for il in 0..NREG {
                u[k][iu][il] = if lower[il] >= thr {
                    m[iu][il] / lower[il]
                } else {
                    0.0
                };
                v[k][il][iu] = if upper[iu] >= thr {
                    m[iu][il] / upper[iu]
                } else {
                    0.0
                };
            }
        }
        upper = lower;
    }
    let cover = 1.0 - v.iter().map(|m| m[0][0]).product::<f64>();
    (u, v, cover)
}

fn mat_vec(m: &Mat, x: &[f64; NREG]) -> [f64; NREG] {
    let mut y = [0.0; NREG];
    for i in 0..NREG {
        for j in 0..NREG {
            y[i] += m[i][j] * x[j];
        }
    }
    y
}

/// Shortwave layer response (ecRad `calc_ref_trans_sw`): diffuse
/// reflectance and transmittance; direct-beam reflectance and
/// transmittance into diffuse per unit flux normal to the beam (so they
/// include μ₀); direct transmittance.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct SwLayer {
    /// Diffuse reflectance.
    pub ref_diff: f64,
    /// Diffuse transmittance.
    pub trans_diff: f64,
    /// Direct → diffuse up.
    pub ref_dir: f64,
    /// Direct → diffuse down.
    pub trans_dir_diff: f64,
    /// Direct transmittance exp(−τ/μ₀).
    pub trans_dir_dir: f64,
}

/// PIFM two-stream response of a layer (Meador & Weaver 1980 eqs. 14–18).
pub fn ref_trans_sw(mu0: f64, od: f64, ssa: f64, asym: f64) -> SwLayer {
    let trans_dir_dir = (-(od / mu0).max(0.0)).max(-1000.0).exp();
    let factor = 0.75 * asym;
    let gamma1 = 2.0 - ssa * (1.25 + factor);
    let gamma2 = ssa * (0.75 - factor);
    let gamma3 = 0.5 - mu0 * factor;
    let gamma4 = 1.0 - gamma3;
    let alpha1 = gamma1 * gamma4 + gamma2 * gamma3;
    let alpha2 = gamma1 * gamma3 + gamma2 * gamma4;
    let k = ((gamma1 - gamma2) * (gamma1 + gamma2)).max(1e-12).sqrt();
    let e = (-k * od).exp();
    let k_mu0 = k * mu0;
    let one_minus = 1.0 - k_mu0 * k_mu0;
    let (kg3, kg4) = (k * gamma3, k * gamma4);
    let e2 = e * e;
    let k2e = 2.0 * k * e;
    let f = 1.0 / (k + gamma1 + (k - gamma1) * e2);
    let ref_diff = gamma2 * (1.0 - e2) * f;
    let trans_diff = (k2e * f).min(1.0 - ref_diff).max(0.0);
    let denom = if one_minus.abs() > f64::EPSILON {
        one_minus
    } else {
        f64::EPSILON
    };
    let f = mu0 * ssa * f / denom;
    let ref_dir = f
        * ((1.0 - k_mu0) * (alpha2 + kg3)
            - (1.0 + k_mu0) * (alpha2 - kg3) * e2
            - k2e * (gamma3 - alpha2 * mu0) * trans_dir_dir);
    let trans_dir_diff = f
        * (k2e * (gamma4 + alpha1 * mu0)
            - trans_dir_dir
                * ((1.0 + k_mu0) * (alpha1 + kg4) - (1.0 - k_mu0) * (alpha1 - kg4) * e2));
    let ref_dir = ref_dir.min(mu0 * (1.0 - trans_dir_dir)).max(0.0);
    let trans_dir_diff = trans_dir_diff
        .min(mu0 * (1.0 - trans_dir_dir) - ref_dir)
        .max(0.0);
    SwLayer {
        ref_diff,
        trans_diff,
        ref_dir,
        trans_dir_diff,
        trans_dir_dir,
    }
}

/// Longwave layer response: reflectance, transmittance and the upward and
/// downward emission from the layer top and bottom.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct LwLayer {
    /// Diffuse reflectance.
    pub reflectance: f64,
    /// Diffuse transmittance.
    pub transmittance: f64,
    /// Upward emission at the top, W m⁻².
    pub source_up: f64,
    /// Downward emission at the bottom, W m⁻².
    pub source_dn: f64,
}

/// Two-stream longwave response with scattering (ecRad
/// `calc_ref_trans_lw`); `b_top`, `b_bot` are Planck fluxes (W m⁻²) at the
/// half levels, the source linear in optical depth.
pub fn ref_trans_lw(od: f64, ssa: f64, asym: f64, b_top: f64, b_bot: f64) -> LwLayer {
    let factor = 0.5 * LW_DIFFUSIVITY * ssa;
    let gamma1 = LW_DIFFUSIVITY - factor * (1.0 + asym);
    let gamma2 = factor * (1.0 - asym);
    let k = ((gamma1 - gamma2) * (gamma1 + gamma2)).max(1e-12).sqrt();
    if od > 1e-3 {
        let e = (-k * od).exp();
        let e2 = e * e;
        let f = 1.0 / (k + gamma1 + (k - gamma1) * e2);
        let r = gamma2 * (1.0 - e2) * f;
        let t = 2.0 * k * e * f;
        let coeff = (b_bot - b_top) / (od * (gamma1 + gamma2));
        let (up_top, up_bot) = (coeff + b_top, coeff + b_bot);
        let (dn_top, dn_bot) = (-coeff + b_top, -coeff + b_bot);
        LwLayer {
            reflectance: r,
            transmittance: t,
            source_up: up_top - r * dn_top - t * up_bot,
            source_dn: dn_bot - r * up_bot - t * dn_top,
        }
    } else {
        let r = gamma2 * od;
        let t = (1.0 - k * od) / (1.0 + od * (gamma1 - k));
        let s = (1.0 - r - t) * 0.5 * (b_top + b_bot);
        LwLayer {
            reflectance: r,
            transmittance: t,
            source_up: s,
            source_dn: s,
        }
    }
}

/// Non-scattering longwave layer (ecRad
/// `calc_no_scattering_transmittance_lw`): transmittance exp(−Dτ).
pub fn no_scattering_lw(od: f64, b_top: f64, b_bot: f64) -> LwLayer {
    let t = (-LW_DIFFUSIVITY * od).exp();
    let c = LW_DIFFUSIVITY * od;
    let (su, sd) = if od > 1e-3 {
        let coeff = (b_bot - b_top) / c;
        (
            coeff + b_top - t * (coeff + b_bot),
            -coeff + b_bot - t * (-coeff + b_top),
        )
    } else {
        let s = c * 0.5 * (b_top + b_bot);
        (s, s)
    };
    LwLayer {
        reflectance: 0.0,
        transmittance: t,
        source_up: su,
        source_dn: sd,
    }
}

/// Optical properties of one g point in one layer.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Optics {
    /// Optical depth.
    pub od: f64,
    /// Single-scattering albedo.
    pub ssa: f64,
    /// Asymmetry factor.
    pub asym: f64,
}

/// Fluxes of one column, half levels top down, W m⁻².
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Fluxes {
    /// All-sky upward.
    pub up: Vec<f64>,
    /// All-sky downward (shortwave: total).
    pub dn: Vec<f64>,
    /// All-sky direct downward (shortwave).
    pub dn_direct: Vec<f64>,
    /// Clear-sky upward.
    pub up_clear: Vec<f64>,
    /// Clear-sky downward.
    pub dn_clear: Vec<f64>,
    /// Clear-sky direct downward (shortwave).
    pub dn_direct_clear: Vec<f64>,
    /// Total cloud cover.
    pub cloud_cover: f64,
}

impl Fluxes {
    fn new(nlev: usize) -> Self {
        let z = vec![0.0; nlev + 1];
        Self {
            up: z.clone(),
            dn: z.clone(),
            dn_direct: z.clone(),
            up_clear: z.clone(),
            dn_clear: z.clone(),
            dn_direct_clear: z,
            cloud_cover: 0.0,
        }
    }
}

/// Combines gas (absorption only in the longwave, or absorption and
/// Rayleigh scattering) and in-cloud properties scaled by `scaling`.
fn combine(gas: Optics, cloud: Optics, scaling: f64) -> Optics {
    let od_c = cloud.od * scaling;
    let od = gas.od + od_c;
    let scat_gas = gas.od * gas.ssa;
    let scat_c = od_c * cloud.ssa;
    let ssa = if od > 0.0 {
        (scat_gas + scat_c) / od
    } else {
        0.0
    };
    let asym = if scat_gas + scat_c > 0.0 && od > 0.0 {
        (scat_gas * gas.asym + scat_c * cloud.asym) / (scat_gas + scat_c)
    } else {
        0.0
    };
    Optics { od, ssa, asym }
}

/// Longwave Tripleclouds fluxes. `gas[g][k]` are clear-sky optical depths
/// (no scattering), `cloud[g][k]` in-cloud properties (delta-scaled, as
/// ecRad), `planck_hl[g][k]` Planck fluxes at the K+1 half levels,
/// `emission[g]` the surface emission and `albedo[g]` its reflectance.
pub fn longwave(
    gas: &[Vec<f64>],
    cloud: &[Vec<Optics>],
    planck_hl: &[Vec<f64>],
    emission: &[f64],
    albedo: &[f64],
    geometry: &CloudGeometry,
    settings: &Settings,
) -> Fluxes {
    let nlev = geometry.fraction.len();
    let ng = gas.len();
    let (fracs, scaling) = region_properties(geometry, settings.cloud_fraction_threshold);
    let (u, v, cover) = overlap_matrices(&fracs, geometry.overlap_param, settings);
    let mut out = Fluxes::new(nlev);
    out.cloud_cover = cover;
    // ecRad: a layer is clear when its cloud fraction is exactly zero.
    let clear = |k: isize| k < 0 || k >= nlev as isize || geometry.fraction[k as usize] <= 0.0;
    let top = (0..nlev).find(|&k| !clear(k as isize)).unwrap_or(nlev);
    let mut layer = vec![[LwLayer::default(); NREG]; nlev];
    let mut total_albedo = vec![[0.0; NREG]; nlev + 1];
    let mut total_source = vec![[0.0; NREG]; nlev + 1];
    for g in 0..ng {
        // Clear sky.
        let clear_layers: Vec<LwLayer> = (0..nlev)
            .map(|k| no_scattering_lw(gas[g][k], planck_hl[g][k], planck_hl[g][k + 1]))
            .collect();
        let mut dn_c = vec![0.0; nlev + 1];
        for k in 0..nlev {
            dn_c[k + 1] = clear_layers[k].transmittance * dn_c[k] + clear_layers[k].source_dn;
        }
        let mut up_c = vec![0.0; nlev + 1];
        up_c[nlev] = emission[g] + albedo[g] * dn_c[nlev];
        for k in (0..nlev).rev() {
            up_c[k] = clear_layers[k].transmittance * up_c[k + 1] + clear_layers[k].source_up;
        }
        for k in 0..=nlev {
            out.up_clear[k] += up_c[k];
            out.dn_clear[k] += dn_c[k];
        }
        // Region properties from cloud top down.
        for k in top..nlev {
            layer[k][0] = clear_layers[k];
            if clear(k as isize) {
                for r in 1..NREG {
                    layer[k][r] = LwLayer {
                        reflectance: 0.0,
                        transmittance: 1.0,
                        source_up: 0.0,
                        source_dn: 0.0,
                    };
                }
            } else {
                for r in 1..NREG {
                    let o = combine(
                        Optics {
                            od: gas[g][k],
                            ssa: 0.0,
                            asym: 0.0,
                        },
                        cloud[g][k],
                        scaling[k][r],
                    );
                    layer[k][r] =
                        ref_trans_lw(o.od, o.ssa, o.asym, planck_hl[g][k], planck_hl[g][k + 1]);
                }
                for r in 0..NREG {
                    layer[k][r].source_up *= fracs[k][r];
                    layer[k][r].source_dn *= fracs[k][r];
                }
            }
        }
        // Upward pass: albedo and source of everything below each half
        // level, per region.
        for r in 0..NREG {
            total_source[nlev][r] = fracs[nlev - 1][r] * emission[g];
            total_albedo[nlev][r] = albedo[g];
        }
        for k in (top..nlev).rev() {
            let mut a_below = [0.0; NREG];
            let mut s_below = [0.0; NREG];
            let nr = if clear(k as isize) { 1 } else { NREG };
            for r in 0..nr {
                let l = &layer[k][r];
                let inv = 1.0 / (1.0 - total_albedo[k + 1][r] * l.reflectance);
                a_below[r] = l.reflectance
                    + l.transmittance * l.transmittance * total_albedo[k + 1][r] * inv;
                s_below[r] = l.source_up
                    + l.transmittance
                        * (total_source[k + 1][r] + total_albedo[k + 1][r] * l.source_dn)
                        * inv;
            }
            if clear(k as isize) && clear(k as isize - 1) {
                total_albedo[k] = a_below;
                total_source[k] = s_below;
            } else {
                total_source[k] = mat_vec(&u[k], &s_below);
                let mut a = [0.0; NREG];
                for (r, ar) in a.iter_mut().enumerate() {
                    for (r2, ab) in a_below.iter().enumerate() {
                        *ar += ab * v[k][r2][r];
                    }
                }
                total_albedo[k] = a;
            }
        }
        // Above the highest cloud: clear-sky fluxes.
        for k in 0..=top.min(nlev) {
            out.dn[k] += dn_c[k];
        }
        if top == nlev {
            for k in 0..=nlev {
                out.up[k] += up_c[k];
            }
            continue;
        }
        let mut up1 = total_source[top][0] + total_albedo[top][0] * dn_c[top];
        out.up[top] += up1;
        for k in (0..top).rev() {
            up1 = clear_layers[k].transmittance * up1 + clear_layers[k].source_up;
            out.up[k] += up1;
        }
        // Downward pass.
        let mut fdn = [0.0; NREG];
        for (r, f) in fdn.iter_mut().enumerate() {
            *f = v[top][r][0] * dn_c[top];
        }
        let mut fup;
        for k in top..nlev {
            fup = [0.0; NREG];
            let nr = if clear(k as isize) { 1 } else { NREG };
            for r in 0..nr {
                let l = &layer[k][r];
                fdn[r] = (l.transmittance * fdn[r]
                    + l.reflectance * total_source[k + 1][r]
                    + l.source_dn)
                    / (1.0 - l.reflectance * total_albedo[k + 1][r]);
                fup[r] = total_source[k + 1][r] + fdn[r] * total_albedo[k + 1][r];
            }
            for r in nr..NREG {
                fdn[r] = 0.0;
            }
            if !(clear(k as isize) && clear(k as isize + 1)) {
                fdn = mat_vec(&v[k + 1], &fdn);
            }
            out.up[k + 1] += fup.iter().sum::<f64>();
            out.dn[k + 1] += fdn.iter().sum::<f64>();
        }
    }
    out
}

/// Shortwave Tripleclouds fluxes. `gas[g][k]` are clear-sky properties
/// (absorption + Rayleigh), `cloud[g][k]` in-cloud properties
/// (delta-scaled), `incoming[g]` the top-of-atmosphere flux normal to the
/// beam, `mu0` the cosine of the solar zenith angle.
#[allow(clippy::too_many_arguments)]
pub fn shortwave(
    gas: &[Vec<Optics>],
    cloud: &[Vec<Optics>],
    incoming: &[f64],
    mu0: f64,
    albedo_direct: &[f64],
    albedo_diffuse: &[f64],
    geometry: &CloudGeometry,
    settings: &Settings,
) -> Fluxes {
    let nlev = geometry.fraction.len();
    let ng = gas.len();
    let (fracs, scaling) = region_properties(geometry, settings.cloud_fraction_threshold);
    let (_, v, cover) = overlap_matrices(&fracs, geometry.overlap_param, settings);
    let mut out = Fluxes::new(nlev);
    out.cloud_cover = cover;
    if mu0 < 1e-10 {
        return out;
    }
    let clear = |k: isize| k < 0 || k >= nlev as isize || geometry.fraction[k as usize] <= 0.0;
    let mut layer = vec![[SwLayer::default(); NREG]; nlev];
    let mut ta = vec![[0.0; NREG]; nlev + 1];
    let mut tad = vec![[0.0; NREG]; nlev + 1];
    let mut ta_c = vec![0.0; nlev + 1];
    let mut tad_c = vec![0.0; nlev + 1];
    for g in 0..ng {
        for k in 0..nlev {
            let o = gas[g][k];
            layer[k][0] = ref_trans_sw(mu0, o.od, o.ssa, o.asym);
            if !clear(k as isize) {
                for r in 1..NREG {
                    let o = combine(gas[g][k], cloud[g][k], scaling[k][r]);
                    layer[k][r] = ref_trans_sw(mu0, o.od, o.ssa, o.asym);
                }
            }
        }
        ta[nlev] = [0.0; NREG];
        tad[nlev] = [0.0; NREG];
        ta[nlev][0] = albedo_diffuse[g];
        tad[nlev][0] = mu0 * albedo_direct[g];
        if !clear(nlev as isize - 1) {
            for r in 1..NREG {
                ta[nlev][r] = ta[nlev][0];
                tad[nlev][r] = tad[nlev][0];
            }
        }
        ta_c[nlev] = ta[nlev][0];
        tad_c[nlev] = tad[nlev][0];
        for k in (0..nlev).rev() {
            let l = &layer[k][0];
            let inv = 1.0 / (1.0 - ta_c[k + 1] * l.ref_diff);
            ta_c[k] = l.ref_diff + l.trans_diff * l.trans_diff * ta_c[k + 1] * inv;
            tad_c[k] = l.ref_dir
                + (l.trans_dir_dir * tad_c[k + 1] + l.trans_dir_diff * ta_c[k + 1])
                    * l.trans_diff
                    * inv;
            let mut a_below = [0.0; NREG];
            let mut ad_below = [0.0; NREG];
            let nr = if clear(k as isize) { 1 } else { NREG };
            for r in 0..nr {
                let l = &layer[k][r];
                let inv = 1.0 / (1.0 - ta[k + 1][r] * l.ref_diff);
                a_below[r] = l.ref_diff + l.trans_diff * l.trans_diff * ta[k + 1][r] * inv;
                ad_below[r] = l.ref_dir
                    + (l.trans_dir_dir * tad[k + 1][r] + l.trans_dir_diff * ta[k + 1][r])
                        * l.trans_diff
                        * inv;
            }
            if clear(k as isize) && clear(k as isize - 1) {
                ta[k] = a_below;
                tad[k] = ad_below;
            } else {
                let (mut a, mut ad) = ([0.0; NREG], [0.0; NREG]);
                for r in 0..NREG {
                    for r2 in 0..NREG {
                        a[r] += a_below[r2] * v[k][r2][r];
                        ad[r] += ad_below[r2] * v[k][r2][r];
                    }
                }
                ta[k] = a;
                tad[k] = ad;
            }
        }
        // Downward pass.
        let mut fdn = [0.0; NREG];
        let mut dir = [0.0; NREG];
        for r in 0..NREG {
            dir[r] = incoming[g] * fracs[0][r];
        }
        let mut fup = [0.0; NREG];
        for r in 0..NREG {
            fup[r] = dir[r] * tad[0][r];
        }
        let (mut fdn_c, mut dir_c) = (0.0, incoming[g]);
        let mut fup_c = dir_c * tad_c[0];
        out.up[0] += fup.iter().sum::<f64>();
        out.dn[0] += mu0 * dir.iter().sum::<f64>();
        out.dn_direct[0] += mu0 * dir.iter().sum::<f64>();
        out.up_clear[0] += fup_c;
        out.dn_clear[0] += mu0 * dir_c;
        out.dn_direct_clear[0] += mu0 * dir_c;
        for k in 0..nlev {
            let l = &layer[k][0];
            fdn_c = (l.trans_diff * fdn_c
                + dir_c * (l.trans_dir_dir * tad_c[k + 1] * l.ref_diff + l.trans_dir_diff))
                / (1.0 - l.ref_diff * ta_c[k + 1]);
            dir_c *= l.trans_dir_dir;
            fup_c = dir_c * tad_c[k + 1] + fdn_c * ta_c[k + 1];
            out.up_clear[k + 1] += fup_c;
            out.dn_clear[k + 1] += mu0 * dir_c + fdn_c;
            out.dn_direct_clear[k + 1] += mu0 * dir_c;
            let nr = if clear(k as isize) { 1 } else { NREG };
            for r in 0..nr {
                let l = &layer[k][r];
                fdn[r] = (l.trans_diff * fdn[r]
                    + dir[r] * (l.trans_dir_dir * tad[k + 1][r] * l.ref_diff + l.trans_dir_diff))
                    / (1.0 - l.ref_diff * ta[k + 1][r]);
                dir[r] *= l.trans_dir_dir;
                fup[r] = dir[r] * tad[k + 1][r] + fdn[r] * ta[k + 1][r];
            }
            for r in nr..NREG {
                fdn[r] = 0.0;
                fup[r] = 0.0;
                dir[r] = 0.0;
            }
            if !(clear(k as isize) && clear(k as isize + 1)) {
                fdn = mat_vec(&v[k + 1], &fdn);
                dir = mat_vec(&v[k + 1], &dir);
            }
            out.up[k + 1] += fup.iter().sum::<f64>();
            let d = dir.iter().sum::<f64>();
            out.dn[k + 1] += mu0 * d + fdn.iter().sum::<f64>();
            out.dn_direct[k + 1] += mu0 * d;
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    const NLEV: usize = 8;
    const NG: usize = 3;

    fn gas_lw() -> Vec<Vec<f64>> {
        (0..NG)
            .map(|g| {
                (0..NLEV)
                    .map(|k| 0.05 * (g + 1) as f64 * (1.0 + k as f64 * 0.3))
                    .collect()
            })
            .collect()
    }

    fn planck() -> Vec<Vec<f64>> {
        (0..NG)
            .map(|g| {
                (0..=NLEV)
                    .map(|k| (40.0 + 10.0 * k as f64) * (1.0 + 0.2 * g as f64))
                    .collect()
            })
            .collect()
    }

    fn cloud(ssa: f64) -> Vec<Vec<Optics>> {
        (0..NG)
            .map(|g| {
                (0..NLEV)
                    .map(|k| Optics {
                        od: if (3..6).contains(&k) {
                            2.0 + g as f64 + k as f64
                        } else {
                            0.0
                        },
                        ssa,
                        asym: 0.8,
                    })
                    .collect()
            })
            .collect()
    }

    fn gas_sw() -> Vec<Vec<Optics>> {
        gas_sw_with(true)
    }

    fn gas_sw_with(scattering: bool) -> Vec<Vec<Optics>> {
        (0..NG)
            .map(|g| {
                (0..NLEV)
                    .map(|k| Optics {
                        od: 0.02 * (g + 1) as f64 * (1.0 + 0.2 * k as f64),
                        ssa: if scattering {
                            0.3 + 0.2 * g as f64
                        } else {
                            0.0
                        },
                        asym: 0.0,
                    })
                    .collect()
            })
            .collect()
    }

    fn run_lw(cf: &[f64], fsd: f64, alpha: f64, cl: &[Vec<Optics>]) -> Fluxes {
        let fsd = vec![fsd; NLEV];
        let op = vec![alpha; NLEV - 1];
        let geometry = CloudGeometry {
            fraction: cf,
            fractional_std: &fsd,
            overlap_param: &op,
        };
        longwave(
            &gas_lw(),
            cl,
            &planck(),
            &[100.0, 120.0, 140.0],
            &[0.05, 0.0, 0.1],
            &geometry,
            &Settings::default(),
        )
    }

    fn run_sw(cf: &[f64], fsd: f64, alpha: f64, cl: &[Vec<Optics>], mu0: f64) -> Fluxes {
        run_sw_gas(&gas_sw(), cf, fsd, alpha, cl, mu0)
    }

    fn run_sw_gas(
        gas: &[Vec<Optics>],
        cf: &[f64],
        fsd: f64,
        alpha: f64,
        cl: &[Vec<Optics>],
        mu0: f64,
    ) -> Fluxes {
        let fsd = vec![fsd; NLEV];
        let op = vec![alpha; NLEV - 1];
        let geometry = CloudGeometry {
            fraction: cf,
            fractional_std: &fsd,
            overlap_param: &op,
        };
        shortwave(
            gas,
            cl,
            &[400.0, 300.0, 200.0],
            mu0,
            &[0.1, 0.2, 0.3],
            &[0.15, 0.25, 0.35],
            &geometry,
            &Settings::default(),
        )
    }

    /// Fluxes of a homogeneous column with cloud optics `cl` scaled by `s`
    /// in the layers where `overcast[k]` (single region, adding method).
    fn homogeneous_lw(cl: &[Vec<Optics>], overcast: &[bool]) -> (Vec<f64>, Vec<f64>) {
        let cf: Vec<f64> = overcast
            .iter()
            .map(|&o| if o { 1.0 } else { 0.0 })
            .collect();
        let f = run_lw(&cf, 0.0, 1.0, cl);
        (f.up, f.dn)
    }

    fn close(a: &[f64], b: &[f64], tol: f64) {
        for (k, (x, y)) in a.iter().zip(b).enumerate() {
            assert!((x - y).abs() <= tol * (1.0 + y.abs()), "{k}: {x} vs {y}");
        }
    }

    #[test]
    fn regions_partition_the_layer_and_conserve_the_mean_optical_depth() {
        let cf = [0.0, 1e-7, 0.3, 1.0, 0.7];
        let fsd = [0.5, 0.5, 0.2, 1.0, 3.0];
        let op = [0.5; 4];
        let g = CloudGeometry {
            fraction: &cf,
            fractional_std: &fsd,
            overlap_param: &op,
        };
        let (f, s) = region_properties(&g, 1e-6);
        for k in 0..5 {
            assert!((f[k].iter().sum::<f64>() - 1.0).abs() < 1e-15);
            if cf[k] >= 1e-6 {
                // Σ f_r s_r over the cloudy regions = cloud fraction (mean
                // in-cloud optical depth preserved).
                assert!((f[k][1] * s[k][1] + f[k][2] * s[k][2] - cf[k]).abs() < 1e-14);
                assert!(s[k][1] < 1.0 && s[k][2] > 1.0);
            } else {
                assert_eq!(f[k], [1.0, 0.0, 0.0]);
            }
        }
    }

    #[test]
    fn overlap_matrices_conserve_area_and_give_the_classic_cloud_covers() {
        // Two cloudy layers, 0.3 and 0.5.
        for (alpha, cover) in [
            (1.0, 0.5),
            (0.0, 1.0 - 0.7 * 0.5),
            (0.4, 0.4 * 0.5 + 0.6 * 0.65),
        ] {
            let cf = [0.3, 0.5];
            let g = CloudGeometry {
                fraction: &cf,
                fractional_std: &[0.7, 0.7],
                overlap_param: &[alpha],
            };
            let (f, _) = region_properties(&g, 1e-6);
            let (u, v, c) = overlap_matrices(&f, &[alpha], &Settings::default());
            assert!((c - cover).abs() < 1e-14, "{alpha}: {c}");
            // Columns of v sum to 1 (all of an upper region goes somewhere);
            // likewise u.
            for k in 0..=2 {
                for j in 0..NREG {
                    let upper = if k == 0 { [1.0, 0.0, 0.0] } else { f[k - 1] };
                    let lower = if k == 2 { [1.0, 0.0, 0.0] } else { f[k] };
                    if upper[j] > 0.0 {
                        let s: f64 = (0..NREG).map(|i| v[k][i][j]).sum();
                        assert!((s - 1.0).abs() < 1e-12, "v {k} {j}");
                    }
                    if lower[j] > 0.0 {
                        let s: f64 = (0..NREG).map(|i| u[k][i][j]).sum();
                        assert!((s - 1.0).abs() < 1e-12, "u {k} {j}");
                    }
                }
            }
        }
    }

    #[test]
    fn cloudless_columns_give_the_clear_sky_fluxes() {
        let cf = [0.0; NLEV];
        let f = run_lw(&cf, 1.0, 0.5, &cloud(0.5));
        assert_eq!(f.up, f.up_clear);
        assert_eq!(f.dn, f.dn_clear);
        let s = run_sw(&cf, 1.0, 0.5, &cloud(0.9), 0.6);
        close(&s.up, &s.up_clear, 1e-14);
        close(&s.dn, &s.dn_clear, 1e-14);
        close(&s.dn_direct, &s.dn_direct_clear, 1e-14);
        assert_eq!(f.cloud_cover, 0.0);
    }

    /// Maximum overlap of equal cloud fractions without inhomogeneity
    /// reduces exactly to two independent columns (clear and overcast),
    /// provided the clear layers do not scatter: Tripleclouds merges the
    /// regions in clear layers, so multiple reflection between a scattering
    /// clear layer and a partly cloudy one uses the area-mean albedo (its
    /// documented approximation; the clear and cloudy totals still agree
    /// to 0.1 % here).
    #[test]
    fn maximum_overlap_is_the_two_column_average() {
        let c = 0.37;
        let mut cf = [0.0; NLEV];
        let mut overcast = [false; NLEV];
        for k in 3..6 {
            cf[k] = c;
            overcast[k] = true;
        }
        for ssa in [0.0, 0.6] {
            let cl = cloud(ssa);
            let f = run_lw(&cf, 0.0, 1.0, &cl);
            let (up1, dn1) = homogeneous_lw(&cl, &overcast);
            let up: Vec<f64> = (0..=NLEV)
                .map(|k| c * up1[k] + (1.0 - c) * f.up_clear[k])
                .collect();
            let dn: Vec<f64> = (0..=NLEV)
                .map(|k| c * dn1[k] + (1.0 - c) * f.dn_clear[k])
                .collect();
            close(&f.dn, &dn, 1e-12);
            close(&f.up, &up, 1e-12);
            assert!((f.cloud_cover - c).abs() < 1e-14);
        }
        let cl = cloud(0.95);
        let all: Vec<f64> = overcast
            .iter()
            .map(|&o| if o { 1.0 } else { 0.0 })
            .collect();
        let gas = gas_sw_with(false);
        for mu0 in [0.2, 0.9] {
            let f = run_sw_gas(&gas, &cf, 0.0, 1.0, &cl, mu0);
            let o = run_sw_gas(&gas, &all, 0.0, 1.0, &cl, mu0);
            for (a, b, cl) in [
                (&f.up, &o.up, &f.up_clear),
                (&f.dn, &o.dn, &f.dn_clear),
                (&f.dn_direct, &o.dn_direct, &f.dn_direct_clear),
            ] {
                let mix: Vec<f64> = (0..=NLEV).map(|k| c * b[k] + (1.0 - c) * cl[k]).collect();
                close(a, &mix, 1e-12);
            }
        }
    }

    /// The overcast homogeneous Tripleclouds column equals a direct adding
    /// calculation with the combined optics.
    #[test]
    fn overcast_shortwave_equals_the_adding_method() {
        let cl = cloud(0.99);
        let gs = gas_sw();
        let mut cf = [0.0; NLEV];
        for k in 3..6 {
            cf[k] = 1.0;
        }
        let mu0 = 0.5;
        let f = run_sw(&cf, 0.0, 0.3, &cl, mu0);
        let incoming = [400.0, 300.0, 200.0];
        let (ad, af) = ([0.1, 0.2, 0.3], [0.15, 0.25, 0.35]);
        let mut up = vec![0.0; NLEV + 1];
        let mut dn = vec![0.0; NLEV + 1];
        for g in 0..NG {
            let l: Vec<SwLayer> = (0..NLEV)
                .map(|k| {
                    let o = if cf[k] > 0.0 {
                        combine(gs[g][k], cl[g][k], 1.0)
                    } else {
                        gs[g][k]
                    };
                    ref_trans_sw(mu0, o.od, o.ssa, o.asym)
                })
                .collect();
            // Adding: albedos from the surface up.
            let (mut a, mut ad_) = (vec![0.0; NLEV + 1], vec![0.0; NLEV + 1]);
            a[NLEV] = af[g];
            ad_[NLEV] = mu0 * ad[g];
            for k in (0..NLEV).rev() {
                let inv = 1.0 / (1.0 - a[k + 1] * l[k].ref_diff);
                a[k] = l[k].ref_diff + l[k].trans_diff.powi(2) * a[k + 1] * inv;
                ad_[k] = l[k].ref_dir
                    + (l[k].trans_dir_dir * ad_[k + 1] + l[k].trans_dir_diff * a[k + 1])
                        * l[k].trans_diff
                        * inv;
            }
            let (mut d, mut s) = (0.0, incoming[g]);
            up[0] += s * ad_[0];
            dn[0] += mu0 * s;
            for k in 0..NLEV {
                d = (l[k].trans_diff * d
                    + s * (l[k].trans_dir_dir * ad_[k + 1] * l[k].ref_diff + l[k].trans_dir_diff))
                    / (1.0 - l[k].ref_diff * a[k + 1]);
                s *= l[k].trans_dir_dir;
                up[k + 1] += s * ad_[k + 1] + d * a[k + 1];
                dn[k + 1] += mu0 * s + d;
            }
        }
        close(&f.up, &up, 1e-12);
        close(&f.dn, &dn, 1e-12);
    }

    /// Without scattering, random overlap of two adjacent cloud layers
    /// equals the average over the four independent columns.
    #[test]
    fn random_overlap_without_scattering_is_the_four_column_average() {
        let cl = cloud(0.0);
        let (c1, c2) = (0.3, 0.6);
        let mut cf = [0.0; NLEV];
        cf[3] = c1;
        cf[4] = c2;
        let f = run_lw(&cf, 0.0, 0.0, &cl);
        let mut up = vec![0.0; NLEV + 1];
        let mut dn = vec![0.0; NLEV + 1];
        for (a, b, w) in [
            (true, true, c1 * c2),
            (true, false, c1 * (1.0 - c2)),
            (false, true, (1.0 - c1) * c2),
            (false, false, (1.0 - c1) * (1.0 - c2)),
        ] {
            let mut ov = [false; NLEV];
            ov[3] = a;
            ov[4] = b;
            let (u, d) = homogeneous_lw(&cl, &ov);
            for k in 0..=NLEV {
                up[k] += w * u[k];
                dn[k] += w * d[k];
            }
        }
        close(&f.up, &up, 1e-12);
        close(&f.dn, &dn, 1e-12);
    }

    #[test]
    fn longwave_isothermal_black_body_column_is_in_equilibrium() {
        // Isothermal atmosphere over a black surface at the same
        // temperature: up = B everywhere, dn = B(1 − exp(−D τ_above)) for
        // any cloud field (Kirchhoff).
        let b = 200.0;
        let pl = vec![vec![b; NLEV + 1]; NG];
        // No scattering (with scattering the reflected downwelling from the
        // non-opaque atmosphere above is below B).
        let cl = cloud(0.0);
        let cf = [0.0, 0.0, 0.0, 0.4, 0.9, 0.2, 0.0, 0.0];
        let fsd = [1.0; NLEV];
        let op = [0.6; NLEV - 1];
        let geometry = CloudGeometry {
            fraction: &cf,
            fractional_std: &fsd,
            overlap_param: &op,
        };
        let f = longwave(
            &gas_lw(),
            &cl,
            &pl,
            &[b; NG],
            &[0.0; NG],
            &geometry,
            &Settings::default(),
        );
        for k in 0..=NLEV {
            assert!((f.up[k] - NG as f64 * b).abs() < 1e-10, "{k} {}", f.up[k]);
        }
    }
}
