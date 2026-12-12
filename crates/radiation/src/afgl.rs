//! The six AFGL reference atmospheres (G. P. Anderson, S. A. Clough,
//! F. X. Kneizys, J. H. Chetwynd and E. P. Shettle, "AFGL atmospheric
//! constituent profiles (0–120 km)", AFGL-TR-86-0110, 1986): tropical,
//! midlatitude summer and winter, subarctic summer and winter, and the U.S.
//! Standard Atmosphere 1976 with its constituents. Pressure, temperature
//! and the mole fractions of H₂O, CO₂, O₃, N₂O, CO, CH₄ and O₂ at 50 levels
//! from 0 to 120 km, vendored from LBLRTM's built-in tables
//! (`tools/radiation/gen_afgl.py`).

use std::sync::OnceLock;

use crate::ckdmip::Profile;

/// Gases of [`Atmosphere::mole_fraction`], in this order.
pub const GASES: [&str; 7] = ["h2o", "co2", "o3", "n2o", "co", "ch4", "o2"];

/// N₂ mole fraction of dry air at sea level, U.S. Standard Atmosphere 1976,
/// Table 3 (the AFGL tables do not list N₂).
pub const N2_FRACTION: f64 = 0.780_84;

/// One reference atmosphere, levels from the ground up.
#[derive(Debug, Clone, PartialEq)]
pub struct Atmosphere {
    /// Name (`tropical`, `midlatitude_summer`, `midlatitude_winter`,
    /// `subarctic_summer`, `subarctic_winter`, `us_standard_1976`).
    pub name: String,
    /// Altitude, m.
    pub altitude: Vec<f64>,
    /// Pressure, Pa.
    pub pressure: Vec<f64>,
    /// Temperature, K.
    pub temperature: Vec<f64>,
    /// Mole fractions of [`GASES`], mol mol⁻¹.
    pub mole_fraction: Vec<[f64; 7]>,
}

/// Parses `data/afgl/afgl_atmospheres.txt`.
pub fn parse(text: &str) -> Result<Vec<Atmosphere>, String> {
    let mut out: Vec<Atmosphere> = Vec::new();
    for (n, line) in text.lines().enumerate() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        if let Some(name) = line.strip_prefix("atmosphere ") {
            out.push(Atmosphere {
                name: name.trim().to_string(),
                altitude: vec![],
                pressure: vec![],
                temperature: vec![],
                mole_fraction: vec![],
            });
            continue;
        }
        let a = out
            .last_mut()
            .ok_or_else(|| format!("line {}: data before an atmosphere", n + 1))?;
        let v: Vec<f64> = line
            .split_whitespace()
            .map(|s| s.parse::<f64>().map_err(|e| format!("line {}: {e}", n + 1)))
            .collect::<Result<_, _>>()?;
        if v.len() != 10 {
            return Err(format!("line {}: expected 10 numbers", n + 1));
        }
        a.altitude.push(v[0] * 1e3);
        a.pressure.push(v[1] * 100.0);
        a.temperature.push(v[2]);
        let mut x = [0.0; 7];
        for (xi, ppmv) in x.iter_mut().zip(&v[3..]) {
            *xi = ppmv * 1e-6;
        }
        a.mole_fraction.push(x);
    }
    Ok(out)
}

/// The vendored atmospheres.
pub fn atmospheres() -> &'static [Atmosphere] {
    static A: OnceLock<Vec<Atmosphere>> = OnceLock::new();
    A.get_or_init(|| {
        parse(include_str!("../data/afgl/afgl_atmospheres.txt")).expect("vendored AFGL tables")
    })
}

/// The atmosphere called `name`.
pub fn atmosphere(name: &str) -> Option<&'static Atmosphere> {
    atmospheres().iter().find(|a| a.name == name)
}

impl Atmosphere {
    /// A column in the CKDMIP layout: the AFGL levels as half levels (top
    /// down), one layer between each pair with the arithmetic means of the
    /// two levels' pressure, temperature and mole fractions; N₂ at
    /// [`N2_FRACTION`], no CFCs.
    pub fn profile(&self) -> Profile {
        let n = self.pressure.len();
        let idx: Vec<usize> = (0..n).rev().collect();
        let mean = |f: &dyn Fn(usize) -> f64, k: usize| 0.5 * (f(idx[k]) + f(idx[k + 1]));
        let mut p = Profile {
            index: 0,
            p_half: idx.iter().map(|&i| self.pressure[i]).collect(),
            t_half: idx.iter().map(|&i| self.temperature[i]).collect(),
            p_layer: vec![],
            t_layer: vec![],
            mole_fraction: vec![],
        };
        for k in 0..n - 1 {
            p.p_layer.push(mean(&|i| self.pressure[i], k));
            p.t_layer.push(mean(&|i| self.temperature[i], k));
            let x = |g: usize| mean(&|i| self.mole_fraction[i][g], k);
            // CKDMIP order: h2o o3 co2 ch4 n2o o2 n2 cfc11 cfc12.
            p.mole_fraction
                .push([x(0), x(2), x(1), x(5), x(3), x(6), N2_FRACTION, 0.0, 0.0]);
        }
        p
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn us_standard_matches_the_1976_standard() {
        let a = atmosphere("us_standard_1976").unwrap();
        assert_eq!(atmospheres().len(), 6);
        assert_eq!(a.pressure.len(), 50);
        // Sea level 1013 hPa and 288.2 K as tabulated (the 1976 standard:
        // 1013.25 hPa, 288.15 K); 11 km tropopause 216.8 K (216.65).
        assert_eq!(a.pressure[0], 101_300.0);
        assert!((a.temperature[0] - 288.15).abs() < 0.1);
        let i11 = a.altitude.iter().position(|&z| z == 11_000.0).unwrap();
        assert!((a.temperature[i11] - 216.65).abs() < 0.2);
        // Pressure falls monotonically; CO2 330 ppmv at the ground.
        assert!(a.pressure.windows(2).all(|w| w[1] < w[0]));
        assert!((a.mole_fraction[0][1] - 330e-6).abs() < 1e-12);
        let p = a.profile();
        assert_eq!(p.layers(), 49);
        assert!(p.p_half.windows(2).all(|w| w[1] > w[0]));
    }
}
