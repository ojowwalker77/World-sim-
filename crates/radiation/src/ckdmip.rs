//! The CKDMIP benchmark (Hogan & Matricardi, "Evaluating and improving the
//! treatment of gases in radiation schemes: the Correlated K-Distribution
//! Model Intercomparison Project (CKDMIP)", GMD 13, 6501 (2020)): profiles
//! and LBLRTM reference fluxes, vendored as text by
//! `tools/radiation/gen_ckdmip.py` in `data/ckdmip/`.
//!
//! Evaluation-1 has 50 profiles of 54 layers from 0.01 Pa to the surface.
//! Layer amounts follow the CKDMIP/ecCKD convention (ecCKD
//! `src/ecckd/ckd_model.h`): moles of air per m² = Δp / (g₀ M), with
//! g₀ = 9.80665 m s⁻² and M = 28.970 g mol⁻¹, times the mole fraction of
//! each gas. The longwave protocol: surface emissivity 1, skin temperature
//! equal to the lowest half-level temperature.

use crate::lbl_longwave::{Column, Layer};
use worldsim_constants::{si, typed};

/// Molar mass of dry air used by CKDMIP to convert pressure thickness to
/// moles, kg mol⁻¹ (ecCKD `constants.h`: a protocol value, not a property
/// we derive).
pub const MOLAR_MASS_AIR: f64 = 0.028_970;

/// Gases in the order of [`Profile::mole_fraction`] (CKDMIP names).
pub const GASES: [&str; 9] = [
    "h2o", "o3", "co2", "ch4", "n2o", "o2", "n2", "cfc11", "cfc12",
];

/// One CKDMIP profile.
#[derive(Debug, Clone, PartialEq)]
pub struct Profile {
    /// Column index in the CKDMIP file.
    pub index: usize,
    /// Half-level pressures, Pa, top down.
    pub p_half: Vec<f64>,
    /// Half-level temperatures, K.
    pub t_half: Vec<f64>,
    /// Layer pressures, Pa.
    pub p_layer: Vec<f64>,
    /// Layer temperatures, K.
    pub t_layer: Vec<f64>,
    /// Layer mole fractions of [`GASES`].
    pub mole_fraction: Vec<[f64; 9]>,
}

impl Profile {
    /// Number of layers.
    pub fn layers(&self) -> usize {
        self.p_layer.len()
    }

    /// The column for [`crate::lbl_longwave`]: amounts by the CKDMIP
    /// convention, emissivity 1, skin temperature = lowest half level.
    pub fn longwave_column(&self) -> Column {
        let g0 = typed::standard_gravity().value;
        let layers = (0..self.layers())
            .map(|k| {
                let dp = self.p_half[k + 1] - self.p_half[k];
                let total = dp / (g0 * MOLAR_MASS_AIR) * si::N_A;
                let x = &self.mole_fraction[k];
                // lbl_longwave::GASES order: H2O, CO2, O3, N2O, CH4, O2, N2.
                let amounts = [x[0], x[2], x[1], x[4], x[3], x[5], x[6]].map(|v| v * total);
                Layer {
                    pressure: self.p_layer[k],
                    temperature: self.t_layer[k],
                    amounts,
                    total,
                }
            })
            .collect();
        Column {
            layers,
            t_half: self.t_half.clone(),
            t_surface: self.t_half[self.t_half.len() - 1],
            emissivity: 1.0,
        }
    }
}

fn numbers(it: &mut std::str::SplitWhitespace) -> Result<Vec<f64>, String> {
    it.map(|s| s.parse::<f64>().map_err(|e| format!("{s:?}: {e}")))
        .collect()
}

/// Parses `evaluation1_profiles.txt`.
pub fn parse_profiles(text: &str) -> Result<Vec<Profile>, String> {
    let mut out: Vec<Profile> = Vec::new();
    for (n, line) in text.lines().enumerate() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let mut it = line.split_whitespace();
        let tag = it.next().unwrap_or_default();
        let err = |e: String| format!("line {}: {e}", n + 1);
        if tag == "column" {
            let v = numbers(&mut it).map_err(err)?;
            out.push(Profile {
                index: v[0] as usize,
                p_half: vec![],
                t_half: vec![],
                p_layer: vec![],
                t_layer: vec![],
                mole_fraction: vec![],
            });
            continue;
        }
        let p = out
            .last_mut()
            .ok_or_else(|| err("data before the first column".into()))?;
        let v = numbers(&mut it).map_err(err)?;
        match (tag, v.len()) {
            ("half", 2) => {
                p.p_half.push(v[0]);
                p.t_half.push(v[1]);
            }
            ("layer", 11) => {
                p.p_layer.push(v[0]);
                p.t_layer.push(v[1]);
                let mut x = [0.0; 9];
                x.copy_from_slice(&v[2..]);
                p.mole_fraction.push(x);
            }
            _ => return Err(err(format!("unexpected {tag:?} with {} numbers", v.len()))),
        }
    }
    for p in &out {
        if p.p_half.len() != p.p_layer.len() + 1 {
            return Err(format!(
                "column {}: half levels do not bracket layers",
                p.index
            ));
        }
    }
    Ok(out)
}

/// Reference fluxes of one scenario.
#[derive(Debug, Clone, PartialEq)]
pub struct Scenario {
    /// CKDMIP scenario name.
    pub name: String,
    /// Mole fractions of CO₂, CH₄, N₂O, CFC-11, CFC-12 relative to present.
    pub scale: [f64; 5],
    /// Upward flux per column and half level, W m⁻².
    pub up: Vec<Vec<f64>>,
    /// Downward flux per column and half level, W m⁻².
    pub dn: Vec<Vec<f64>>,
    /// Upward flux at the top per column and band, W m⁻².
    pub band_toa_up: Vec<Vec<f64>>,
    /// Downward flux at the surface per column and band, W m⁻².
    pub band_surface_dn: Vec<Vec<f64>>,
}

/// Parses `evaluation1_lw_fluxes.txt`.
pub fn parse_fluxes(text: &str) -> Result<Vec<Scenario>, String> {
    let mut out: Vec<Scenario> = Vec::new();
    for (n, line) in text.lines().enumerate() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let err = |e: String| format!("line {}: {e}", n + 1);
        let mut it = line.split_whitespace();
        let tag = it.next().unwrap_or_default();
        if tag == "scenario" {
            out.push(Scenario {
                name: it.next().unwrap_or_default().to_string(),
                scale: [1.0; 5],
                up: vec![],
                dn: vec![],
                band_toa_up: vec![],
                band_surface_dn: vec![],
            });
            continue;
        }
        let s = out
            .last_mut()
            .ok_or_else(|| err("data before the first scenario".into()))?;
        let v = numbers(&mut it).map_err(err)?;
        let target = match tag {
            "scale" => {
                if v.len() != 5 {
                    return Err(err("scale needs 5 numbers".into()));
                }
                s.scale.copy_from_slice(&v);
                continue;
            }
            "up" => &mut s.up,
            "dn" => &mut s.dn,
            "band_toa_up" => &mut s.band_toa_up,
            "band_surface_dn" => &mut s.band_surface_dn,
            _ => return Err(err(format!("unknown tag {tag:?}"))),
        };
        if v.first().copied() != Some(target.len() as f64) {
            return Err(err("columns out of order".into()));
        }
        target.push(v[1..].to_vec());
    }
    Ok(out)
}
