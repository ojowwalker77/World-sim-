//! Correlated k-distribution gas optics in the ecCKD format (Hogan &
//! Matricardi, J. Adv. Model. Earth Syst. 14, e2022MS003033 (2022)).
//!
//! A model has `G` g points (k terms). For each gas and g point the molar
//! absorption coefficient k (m² mol⁻¹) is tabulated against ln p (uniform
//! steps), temperature (a uniform grid offset per pressure) and, for water
//! vapour, ln of the mole fraction. The layer optical depth of g point i is
//!
//! ```text
//! τ_i = Δp/(g M) Σ_gas f_gas(x) k_gas,i(p, T[, x]),
//! ```
//!
//! with Δp/(g M) the moles of air per unit area (M = 28.970 g mol⁻¹, the
//! convention of the CKDMIP spectra the model was fitted to) and f the
//! concentration dependence: 1 for the composite background gases (O₂, N₂
//! and the minor parts of CH₄ and N₂O folded in), x for linear gases,
//! x − x_ref for "relative linear" gases (CH₄, N₂O: the composite already
//! holds their reference amount) and x with k interpolated in ln x for
//! look-up-table gases (H₂O). Interpolation is trilinear (bi- or quadri-)
//! with indices clamped to the table, exactly as ecRad's
//! `radiation_ecckd::calc_optical_depth_ckd_model`. The Planck flux per g
//! point is tabulated against temperature (linear interpolation, linear to
//! zero below the table).
//!
//! A shortwave model has, instead of the Planck table, the solar flux at
//! the top of the atmosphere in each g point (summing to 1361 W m⁻²) and a
//! Rayleigh molar scattering coefficient per g point, so that the
//! Rayleigh optical depth is Δp/(g M) k_R,i, as in ecRad
//! (`calc_optical_depth_ckd_model`), scattering with phase-function
//! asymmetry zero.
//!
//! Model card: `docs/models/ckd-gas-optics.md`.

use std::sync::OnceLock;

use crate::column::{Column, LongwaveOptics, ShortwaveOptics};
use crate::hitran::{isotopologues, molecule};

/// Gases with their own concentration in [`MoleFractions`], in this order.
pub const GASES: [&str; 7] = ["h2o", "o3", "co2", "ch4", "n2o", "cfc11", "cfc12"];

/// Air molar mass of the CKDMIP/ecCKD layer amounts, kg mol⁻¹.
pub use crate::ckdmip::MOLAR_MASS_AIR;

/// How a gas's absorption depends on its mole fraction x.
#[derive(Debug, Clone, PartialEq)]
pub enum ConcDependence {
    /// Background (composite) gases: τ ∝ air amount.
    None,
    /// τ ∝ x.
    Linear,
    /// τ ∝ x, with k tabulated against ln x on a uniform grid.
    Lut {
        /// ln x of the first table entry.
        log_x1: f64,
        /// Step in ln x.
        d_log_x: f64,
        /// Number of entries.
        n: usize,
    },
    /// τ ∝ x − `reference`.
    RelativeLinear {
        /// Reference mole fraction.
        reference: f64,
    },
}

/// One gas of a model.
#[derive(Debug, Clone)]
pub struct CkdGas {
    /// Name (`composite`, `h2o`, ...).
    pub name: String,
    /// Concentration dependence.
    pub dependence: ConcDependence,
    /// Index into [`GASES`] (`None` for the composite).
    pub index: Option<usize>,
    /// k, m² mol⁻¹, layout [x][T][p][g] (x only for `Lut`).
    k: Vec<f64>,
}

/// A k-distribution model.
#[derive(Debug, Clone)]
pub struct CkdModel {
    log_p1: f64,
    d_log_p: f64,
    np: usize,
    /// First table temperature at each table pressure, K.
    t1: Vec<f64>,
    d_t: f64,
    nt: usize,
    ng: usize,
    planck_t1: f64,
    planck_dt: f64,
    /// Planck flux, W m⁻², [T][g] (longwave).
    planck: Vec<f64>,
    /// Top-of-atmosphere solar flux per g point, W m⁻² (shortwave).
    pub solar_irradiance: Vec<f64>,
    /// Rayleigh molar scattering coefficient per g point, m² mol⁻¹
    /// (shortwave).
    pub rayleigh: Vec<f64>,
    /// Band of each g point.
    pub band_number: Vec<usize>,
    /// Band edges, m⁻¹ (lower, upper).
    pub band_edges: Vec<(f64, f64)>,
    /// Gases.
    pub gases: Vec<CkdGas>,
}

/// Mole fractions per layer of the gases of [`GASES`] (mol mol⁻¹).
pub type MoleFractions = [f64; 7];

/// Interpolation weights of one layer.
#[derive(Debug, Clone, Copy, Default)]
struct Weights {
    ip: usize,
    pw: [f64; 2],
    it: usize,
    tw: [f64; 2],
}

fn clamp_index(x: f64, n: usize) -> (usize, [f64; 2]) {
    // As ecRad: 1-based index clamped to [1, n − 1.0001].
    let i = 1.0 + x.max(0.0).min(n as f64 - 1.0001);
    let i0 = i.floor();
    let w2 = i - i0;
    (i0 as usize - 1, [1.0 - w2, w2])
}

impl CkdModel {
    /// Parses the text written by `tools/radiation/gen_ecckd.py`.
    pub fn parse(text: &str) -> Result<Self, String> {
        let mut m = CkdModel {
            log_p1: 0.0,
            d_log_p: 0.0,
            np: 0,
            t1: vec![],
            d_t: 0.0,
            nt: 0,
            ng: 0,
            planck_t1: 0.0,
            planck_dt: 0.0,
            planck: vec![],
            solar_irradiance: vec![],
            rayleigh: vec![],
            band_number: vec![],
            band_edges: vec![],
            gases: vec![],
        };
        let mut pending: Option<(String, i64)> = None;
        let mut reference = 0.0;
        let mut x_lut: Vec<f64> = vec![];
        for (n, line) in text.lines().enumerate() {
            let line = line.trim();
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let err = |e: &str| format!("line {}: {e}", n + 1);
            let mut it = line.split_whitespace();
            let tag = it.next().unwrap();
            if tag == "gas" {
                let name = it.next().ok_or_else(|| err("gas name"))?.to_string();
                let code: i64 = it
                    .next()
                    .and_then(|s| s.parse().ok())
                    .ok_or_else(|| err("gas code"))?;
                pending = Some((name, code));
                continue;
            }
            let v: Vec<f64> = it
                .map(|s| s.parse::<f64>().map_err(|e| err(&format!("{s:?}: {e}"))))
                .collect::<Result<_, _>>()?;
            let dims = |nd: usize| -> Result<(Vec<usize>, &[f64]), String> {
                if v.len() < nd {
                    return Err(err("missing dimensions"));
                }
                let d: Vec<usize> = v[..nd].iter().map(|&x| x as usize).collect();
                let data = &v[nd..];
                if data.len() != d.iter().product::<usize>() {
                    return Err(err("size does not match the dimensions"));
                }
                Ok((d, data))
            };
            match tag {
                "pressure" => {
                    let (d, p) = dims(1)?;
                    m.np = d[0];
                    m.log_p1 = p[0].ln();
                    m.d_log_p = p[1].ln() - p[0].ln();
                }
                "temperature" => {
                    let (d, t) = dims(2)?;
                    m.nt = d[0];
                    if d[1] != m.np {
                        return Err(err("temperature table does not match the pressures"));
                    }
                    m.t1 = t[..m.np].to_vec();
                    m.d_t = t[m.np] - t[0];
                }
                "temperature_planck" => {
                    let (_, t) = dims(1)?;
                    m.planck_t1 = t[0];
                    m.planck_dt = t[1] - t[0];
                }
                "planck" => {
                    let (d, p) = dims(2)?;
                    m.ng = d[1];
                    m.planck = p.to_vec();
                }
                "solar_irradiance" => {
                    let (d, f) = dims(1)?;
                    m.ng = d[0];
                    m.solar_irradiance = f.to_vec();
                }
                "rayleigh" => m.rayleigh = dims(1)?.1.to_vec(),
                "band_number" => {
                    let (_, b) = dims(1)?;
                    m.band_number = b.iter().map(|&x| x as usize).collect();
                }
                "band_edges" => {
                    let nb = v[0] as usize;
                    m.band_edges = (0..nb)
                        .map(|i| (v[1 + i] * 100.0, v[1 + nb + i] * 100.0))
                        .collect();
                }
                "reference_mole_fraction" => reference = v[0],
                "mole_fraction" => x_lut = dims(1)?.1.to_vec(),
                "molar_absorption_coeff" => {
                    let (name, code) = pending.take().ok_or_else(|| err("k without a gas"))?;
                    let nd = if code == 2 { 4 } else { 3 };
                    let (d, k) = dims(nd)?;
                    let shape = &d[d.len() - 3..];
                    if shape != [m.nt, m.np, m.ng] {
                        return Err(err("k table does not match the grid"));
                    }
                    let dependence = match code {
                        0 => ConcDependence::None,
                        1 => ConcDependence::Linear,
                        2 => {
                            let n = x_lut.len();
                            if n != d[0] || n < 2 {
                                return Err(err("mole-fraction table does not match"));
                            }
                            ConcDependence::Lut {
                                log_x1: x_lut[0].ln(),
                                d_log_x: (x_lut[n - 1].ln() - x_lut[0].ln()) / (n - 1) as f64,
                                n,
                            }
                        }
                        3 => ConcDependence::RelativeLinear { reference },
                        _ => return Err(err("unknown concentration dependence")),
                    };
                    let index = GASES.iter().position(|&g| g == name);
                    if index.is_none() && dependence != ConcDependence::None {
                        return Err(err(&format!("unknown gas {name}")));
                    }
                    m.gases.push(CkdGas {
                        name,
                        dependence,
                        index,
                        k: k.to_vec(),
                    });
                }
                _ => return Err(err(&format!("unknown record {tag:?}"))),
            }
        }
        if m.ng == 0 || m.np < 2 || m.nt < 2 || m.gases.is_empty() {
            return Err("incomplete model".into());
        }
        if !m.solar_irradiance.is_empty() && m.rayleigh.len() != m.ng {
            return Err("shortwave model without Rayleigh coefficients".into());
        }
        Ok(m)
    }

    /// ecCKD 1.0 longwave climate model, 32 g points ("fsck-32b", the ecRad
    /// default longwave model), 0–3260 cm⁻¹.
    pub fn lw_climate() -> &'static CkdModel {
        static M: OnceLock<CkdModel> = OnceLock::new();
        M.get_or_init(|| {
            CkdModel::parse(include_str!(
                "../data/ecckd/ecckd-1.0_lw_climate_fsck-32b.txt"
            ))
            .expect("vendored ecCKD model")
        })
    }

    /// ecCKD 1.4 shortwave climate model, 32 g points ("rgb-32b", the ecRad
    /// default shortwave model), 250–50 000 cm⁻¹ in five bands.
    pub fn sw_climate() -> &'static CkdModel {
        static M: OnceLock<CkdModel> = OnceLock::new();
        M.get_or_init(|| {
            CkdModel::parse(include_str!(
                "../data/ecckd/ecckd-1.4_sw_climate_rgb-32b.txt"
            ))
            .expect("vendored ecCKD model")
        })
    }

    /// Whether this is a shortwave model.
    pub fn is_shortwave(&self) -> bool {
        !self.solar_irradiance.is_empty()
    }

    /// Rayleigh scattering optical depths of g point `g` (shortwave models):
    /// `tau[k]` = Δp_k/(g M) k_R.
    pub fn rayleigh_optical_depths_at(
        &self,
        g: usize,
        p_half: &[f64],
        gravity: f64,
        tau: &mut [f64],
    ) {
        assert!(self.is_shortwave(), "not a shortwave model");
        assert_eq!(p_half.len(), tau.len() + 1);
        for (k, t) in tau.iter_mut().enumerate() {
            *t = (p_half[k + 1] - p_half[k]) / (gravity * MOLAR_MASS_AIR) * self.rayleigh[g];
        }
    }

    /// Number of g points.
    pub fn n_g(&self) -> usize {
        self.ng
    }

    fn weights(&self, p: f64, t: f64) -> Weights {
        let (ip, pw) = clamp_index((p.ln() - self.log_p1) / self.d_log_p, self.np);
        let t1 = pw[0] * self.t1[ip] + pw[1] * self.t1[ip + 1];
        let (it, tw) = clamp_index((t - t1) / self.d_t, self.nt);
        Weights { ip, pw, it, tw }
    }

    /// k of gas `gas` at g point `g`, with table slab offset `base`.
    fn k_pt(&self, gas: &CkdGas, base: usize, w: &Weights, g: usize) -> f64 {
        let (np, ng) = (self.np, self.ng);
        let at = |it: usize, ip: usize| gas.k[base + (it * np + ip) * ng + g];
        w.tw[0] * (w.pw[0] * at(w.it, w.ip) + w.pw[1] * at(w.it, w.ip + 1))
            + w.tw[1] * (w.pw[0] * at(w.it + 1, w.ip) + w.pw[1] * at(w.it + 1, w.ip + 1))
    }

    /// Layer optical depths `tau[k * G + g]` of a column: `p_half` (K+1,
    /// Pa, top down), layer temperatures (K), mole fractions per layer and
    /// gravity (m s⁻²). The layer pressure is the mean of its half levels,
    /// as in ecRad. Negative sums are set to zero.
    pub fn optical_depths(
        &self,
        p_half: &[f64],
        t_layer: &[f64],
        x: &[MoleFractions],
        gravity: f64,
        tau: &mut [f64],
    ) {
        let nk = t_layer.len();
        let ng = self.ng;
        assert_eq!(p_half.len(), nk + 1);
        assert_eq!(x.len(), nk);
        assert_eq!(tau.len(), nk * ng);
        for k in 0..nk {
            let w = self.weights(0.5 * (p_half[k] + p_half[k + 1]), t_layer[k]);
            let air = (p_half[k + 1] - p_half[k]) / (gravity * MOLAR_MASS_AIR);
            for g in 0..ng {
                tau[k * ng + g] = self.layer_tau(&w, air, &x[k], g);
            }
        }
    }

    /// Like [`optical_depths`](Self::optical_depths) for one g point:
    /// `tau[k]`.
    pub fn optical_depths_at(
        &self,
        g: usize,
        p_half: &[f64],
        t_layer: &[f64],
        x: &[MoleFractions],
        gravity: f64,
        tau: &mut [f64],
    ) {
        let nk = t_layer.len();
        assert_eq!(p_half.len(), nk + 1);
        assert_eq!(x.len(), nk);
        assert_eq!(tau.len(), nk);
        for k in 0..nk {
            let w = self.weights(0.5 * (p_half[k] + p_half[k + 1]), t_layer[k]);
            let air = (p_half[k + 1] - p_half[k]) / (gravity * MOLAR_MASS_AIR);
            tau[k] = self.layer_tau(&w, air, &x[k], g);
        }
    }

    fn layer_tau(&self, w: &Weights, air: f64, x: &MoleFractions, g: usize) -> f64 {
        let mut tau = 0.0;
        for gas in &self.gases {
            let xg = gas.index.map_or(0.0, |i| x[i]);
            tau += air
                * match gas.dependence {
                    ConcDependence::None => self.k_pt(gas, 0, w, g),
                    ConcDependence::Linear => xg * self.k_pt(gas, 0, w, g),
                    ConcDependence::RelativeLinear { reference } => {
                        (xg - reference) * self.k_pt(gas, 0, w, g)
                    }
                    ConcDependence::Lut { log_x1, d_log_x, n } => {
                        let lx = xg.max(log_x1.exp()).ln();
                        let (ic, cw) = clamp_index((lx - log_x1) / d_log_x, n);
                        let slab = self.nt * self.np * self.ng;
                        xg * (cw[0] * self.k_pt(gas, ic * slab, w, g)
                            + cw[1] * self.k_pt(gas, (ic + 1) * slab, w, g))
                    }
                };
        }
        tau.max(0.0)
    }

    /// Black-body flux (W m⁻², into a hemisphere) in each g point at
    /// temperature `t`.
    pub fn planck_flux(&self, t: f64, out: &mut [f64]) {
        let ng = self.ng;
        let nt = self.planck.len() / ng;
        let x = (t - self.planck_t1) / self.planck_dt;
        if x >= 0.0 {
            // Linear interpolation, and extrapolation above the table.
            let i = ((1.0 + x).floor() as usize).min(nt - 1);
            let w2 = 1.0 + x - i as f64;
            let (a, b) = (
                &self.planck[(i - 1) * ng..i * ng],
                &self.planck[i * ng..(i + 1) * ng],
            );
            for g in 0..ng {
                out[g] = (1.0 - w2) * a[g] + w2 * b[g];
            }
        } else {
            for g in 0..ng {
                out[g] = self.planck[g] * t / self.planck_t1;
            }
        }
    }
}

/// Molar mass of water vapour with HITRAN's natural isotopic abundances,
/// kg mol⁻¹ (Σ aᵢMᵢ / Σ aᵢ over the vendored isotopologues; 18.0153 g mol⁻¹).
pub fn molar_mass_h2o() -> f64 {
    static M: OnceLock<f64> = OnceLock::new();
    *M.get_or_init(|| {
        let (mut am, mut a) = (0.0, 0.0);
        for i in isotopologues()
            .iter()
            .filter(|i| i.molecule == molecule::H2O)
        {
            am += i.abundance * i.molar_mass;
            a += i.abundance;
        }
        am / a
    })
}

/// [`CkdModel`] as the longwave optics of [`crate::column`]: water vapour
/// from the specific humidity as x = q M_air/M_H₂O (ecRad's conversion of a
/// mass to a volume mixing ratio), the well-mixed gases and O₃ as given, no
/// CFCs. Layer and half-level Planck radiances are the model's Planck flux
/// per g point over π.
#[derive(Debug, Clone, Copy)]
pub struct CkdLongwave {
    /// The model.
    pub model: &'static CkdModel,
}

impl Default for CkdLongwave {
    fn default() -> Self {
        Self {
            model: CkdModel::lw_climate(),
        }
    }
}

impl LongwaveOptics for CkdLongwave {
    fn n_points(&self) -> usize {
        self.model.n_g()
    }

    fn point(
        &self,
        col: &Column,
        t_half: &[f64],
        i: usize,
        tau: &mut [f64],
        b_layer: &mut [f64],
        b_half: &mut [f64],
    ) -> f64 {
        let m = self.model;
        let x = column_mole_fractions(col);
        m.optical_depths_at(i, col.p_half, col.t_layer, &x, col.gravity, tau);
        let mut f = vec![0.0; m.n_g()];
        let pi = std::f64::consts::PI;
        for (b, &t) in b_layer.iter_mut().zip(col.t_layer) {
            m.planck_flux(t, &mut f);
            *b = f[i] / pi;
        }
        for (b, &t) in b_half.iter_mut().zip(t_half) {
            m.planck_flux(t, &mut f);
            *b = f[i] / pi;
        }
        m.planck_flux(col.t_surface, &mut f);
        f[i] / pi
    }
}

/// [`CkdModel`] (shortwave) as the shortwave optics of [`crate::column`]:
/// gas absorption as for [`CkdLongwave`], plus Rayleigh scattering
/// (asymmetry 0); each g point receives its share of the model's
/// top-of-atmosphere solar flux.
#[derive(Debug, Clone, Copy)]
pub struct CkdShortwave {
    /// The model.
    pub model: &'static CkdModel,
}

impl Default for CkdShortwave {
    fn default() -> Self {
        Self {
            model: CkdModel::sw_climate(),
        }
    }
}

/// Mole fractions of a column in [`GASES`] order (no CFCs).
fn column_mole_fractions(col: &Column) -> Vec<MoleFractions> {
    let r = MOLAR_MASS_AIR / molar_mass_h2o();
    (0..col.t_layer.len())
        .map(|k| {
            let o3 = col.gases.o3.get(k).copied().unwrap_or(0.0);
            [
                col.q_vapour[k] * r,
                o3,
                col.gases.co2,
                col.gases.ch4,
                col.gases.n2o,
                0.0,
                0.0,
            ]
        })
        .collect()
}

impl ShortwaveOptics for CkdShortwave {
    fn n_points(&self) -> usize {
        self.model.n_g()
    }

    fn point(
        &self,
        col: &Column,
        i: usize,
        tau: &mut [f64],
        ssa: &mut [f64],
        asym: &mut [f64],
    ) -> f64 {
        let m = self.model;
        let x = column_mole_fractions(col);
        m.optical_depths_at(i, col.p_half, col.t_layer, &x, col.gravity, tau);
        m.rayleigh_optical_depths_at(i, col.p_half, col.gravity, ssa);
        for k in 0..tau.len() {
            let total = tau[k] + ssa[k];
            ssa[k] = if total > 0.0 { ssa[k] / total } else { 0.0 };
            tau[k] = total;
            asym[k] = 0.0;
        }
        m.solar_irradiance[i] / m.solar_irradiance.iter().sum::<f64>()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::planck::band_radiance;

    fn model() -> &'static CkdModel {
        CkdModel::lw_climate()
    }

    #[test]
    fn vendored_model_has_the_documented_shape() {
        let m = model();
        assert_eq!(m.n_g(), 32);
        assert_eq!((m.np, m.nt), (53, 6));
        let names: Vec<&str> = m.gases.iter().map(|g| g.name.as_str()).collect();
        assert_eq!(
            names,
            [
                "composite",
                "h2o",
                "o3",
                "co2",
                "ch4",
                "n2o",
                "cfc11",
                "cfc12"
            ]
        );
        // One band, 0–3260 cm⁻¹ (stored as the first and last CKDMIP grid
        // points, single precision).
        assert_eq!(m.band_edges.len(), 1);
        assert!(m.band_edges[0].0 < 0.1 && (m.band_edges[0].1 - 326_000.0).abs() < 1.0);
        assert!(matches!(
            m.gases[1].dependence,
            ConcDependence::Lut { n: 12, .. }
        ));
        // CH4 relative to its CKDMIP present-day 1921 ppb (single precision).
        match m.gases[4].dependence {
            ConcDependence::RelativeLinear { reference } => {
                assert!((reference / 1.921e-6 - 1.0).abs() < 1e-7)
            }
            ref d => panic!("{d:?}"),
        }
    }

    /// One layer whose mean pressure is `p` and amount 1 mol m⁻².
    fn layer(p: f64, g: f64) -> [f64; 2] {
        let half = 0.5 * g * MOLAR_MASS_AIR;
        [p - half, p + half]
    }

    #[test]
    fn table_nodes_are_reproduced_exactly_and_midpoints_linearly() {
        let m = model();
        let gas = &m.gases[3]; // CO2, linear
        let x = [0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0];
        let only = CkdModel {
            gases: vec![gas.clone()],
            ..m.clone()
        };
        let mut tau = vec![0.0; m.ng];
        for (ip, it) in [(10, 2), (30, 0), (45, 4)] {
            let p = (m.log_p1 + ip as f64 * m.d_log_p).exp();
            let t = m.t1[ip] + it as f64 * m.d_t;
            only.optical_depths(&layer(p, 1e5), &[t], &[x], 1e5, &mut tau);
            for g in 0..m.ng {
                let k = gas.k[(it * m.np + ip) * m.ng + g];
                assert!(
                    (tau[g] - k.max(0.0)).abs() <= 1e-12 * k.abs(),
                    "{ip} {it} {g}"
                );
            }
            // Halfway in temperature: the mean of the two nodes.
            only.optical_depths(&layer(p, 1e5), &[t + 0.5 * m.d_t], &[x], 1e5, &mut tau);
            for g in 0..m.ng {
                let a = gas.k[(it * m.np + ip) * m.ng + g];
                let b = gas.k[((it + 1) * m.np + ip) * m.ng + g];
                let want = (0.5 * (a + b)).max(0.0);
                assert!((tau[g] - want).abs() <= 1e-12 * want.abs().max(1e-30));
            }
        }
    }

    #[test]
    fn optical_depth_is_linear_in_amount_and_matches_the_per_point_call() {
        let m = model();
        let x = [0.01, 5e-8, 415e-6, 1.921e-6, 3.32e-7, 0.0, 0.0];
        let p_half = [50_000.0, 52_000.0, 55_000.0];
        let t = [255.0, 262.0];
        let mut a = vec![0.0; 2 * m.ng];
        let mut b = vec![0.0; 2 * m.ng];
        m.optical_depths(&p_half, &t, &[x, x], 9.80665, &mut a);
        m.optical_depths(&p_half, &t, &[x, x], 2.0 * 9.80665, &mut b);
        for (u, v) in a.iter().zip(&b) {
            assert!((u - 2.0 * v).abs() <= 1e-14 * u);
        }
        let mut one = vec![0.0; 2];
        for g in 0..m.ng {
            m.optical_depths_at(g, &p_half, &t, &[x, x], 9.80665, &mut one);
            assert_eq!(one, [a[g], a[m.ng + g]]);
        }
    }

    /// The tabulated Planck flux per g point sums to the black-body flux
    /// in 0–3260 cm⁻¹, computed here from the CODATA constants.
    #[test]
    fn planck_table_sums_to_the_band_flux() {
        let m = model();
        let mut f = vec![0.0; m.ng];
        let mut worst = 0.0f64;
        for t in [150.0, 200.5, 250.0, 288.15, 310.25] {
            m.planck_flux(t, &mut f);
            let sum: f64 = f.iter().sum();
            let exact = std::f64::consts::PI * band_radiance(0.0, 326_000.0, t);
            worst = worst.max((sum / exact - 1.0).abs());
        }
        assert!(worst < 1e-3, "{worst:e}");
    }

    #[test]
    fn water_vapour_molar_mass() {
        assert!(
            (molar_mass_h2o() - 0.0180153).abs() < 2e-7,
            "{}",
            molar_mass_h2o()
        );
    }
}
