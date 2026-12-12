//! Cloud optical properties per g point of a k-distribution, from spectral
//! single-scattering tables (ecRad's "general cloud optics", Hogan &
//! Matricardi 2022 §5; the default cloud types of ecRad with ecCKD).
//!
//! A table gives, against wavenumber ν and effective radius r_e, the mass
//! extinction coefficient k_e (m² kg⁻¹), single-scattering albedo ω and
//! asymmetry factor g of a particle size distribution:
//!
//! - liquid droplets: Mie theory for a gamma size distribution with shape
//!   parameter 2 (ecRad `mie_droplet_scattering.nc`);
//! - ice: the severely roughened general habit mixture of Baum et al.,
//!   J. Quant. Spectrosc. Radiat. Transfer 146, 123 (2014)
//!   (`baum-general-habit-mixture_ice_scattering.nc`).
//!
//! The properties are averaged onto the g points with the weights of
//! [`CkdModel::spectral_mapping`], after delta-Eddington scaling (f = g²,
//! Joseph et al. 1976): extinction and the scattering and asymmetry moments
//! are averaged linearly ("thin" averaging); ω is then replaced by the
//! "thick" average of Edwards & Slingo (Q. J. R. Meteorol. Soc. 122, 689
//! (1996), eqs. 17–19): the reflectance of an infinitely thick layer,
//! R∞ = (1 − s)/(1 + s), s = √((1 − ω)/(1 − ωg)), is averaged and ω
//! recovered from it, ω = 4R∞/((1 + R∞)² − g(1 − R∞)²). The scaling is
//! then reverted. ecRad uses thick averaging by default for both types
//! (`use_thick_cloud_spectral_averaging`). A layer's optical depth is
//! τ = W k_e(r_e) with W the water path (kg m⁻²) and properties linear in
//! r_e, clamped to the table, as ecRad's `add_optical_properties`.
//!
//! Model card: `docs/models/cloud-optics.md`.

use std::sync::OnceLock;

use crate::ckd_model::CkdModel;

/// Spectral single-scattering properties of a particle population.
#[derive(Debug, Clone)]
pub struct ScatteringTable {
    /// Wavenumbers, cm⁻¹ (increasing).
    pub wavenumber: Vec<f64>,
    /// Effective radii, m (evenly spaced).
    pub effective_radius: Vec<f64>,
    /// Mass extinction coefficient, m² kg⁻¹, [r][ν].
    pub mass_extinction: Vec<f64>,
    /// Single-scattering albedo, [r][ν].
    pub ssa: Vec<f64>,
    /// Asymmetry factor, [r][ν].
    pub asymmetry: Vec<f64>,
}

impl ScatteringTable {
    /// Parses the text written by `tools/radiation/gen_cloud_scattering.py`.
    pub fn parse(text: &str) -> Result<Self, String> {
        let mut t = ScatteringTable {
            wavenumber: vec![],
            effective_radius: vec![],
            mass_extinction: vec![],
            ssa: vec![],
            asymmetry: vec![],
        };
        for (n, line) in text.lines().enumerate() {
            if line.starts_with('#') || line.trim().is_empty() {
                continue;
            }
            let err = |e: &str| format!("line {}: {e}", n + 1);
            let mut it = line.split_whitespace();
            let tag = it.next().unwrap();
            let v: Vec<f64> = it
                .map(|s| s.parse::<f64>().map_err(|e| err(&format!("{s:?}: {e}"))))
                .collect::<Result<_, _>>()?;
            let vector = |v: &[f64]| -> Result<Vec<f64>, String> {
                if v.len() != 1 + v[0] as usize {
                    return Err(err("size does not match"));
                }
                Ok(v[1..].to_vec())
            };
            let matrix = |v: &[f64]| -> Result<Vec<f64>, String> {
                if v.len() != 2 + (v[0] * v[1]) as usize {
                    return Err(err("size does not match"));
                }
                Ok(v[2..].to_vec())
            };
            match tag {
                "wavenumber" => t.wavenumber = vector(&v)?,
                "effective_radius" => t.effective_radius = vector(&v)?,
                "mass_extinction_coefficient" => t.mass_extinction = matrix(&v)?,
                "single_scattering_albedo" => t.ssa = matrix(&v)?,
                "asymmetry_factor" => t.asymmetry = matrix(&v)?,
                _ => return Err(err(&format!("unknown record {tag:?}"))),
            }
        }
        let n = t.wavenumber.len() * t.effective_radius.len();
        if n == 0
            || [&t.mass_extinction, &t.ssa, &t.asymmetry]
                .iter()
                .any(|a| a.len() != n)
        {
            return Err("incomplete table".into());
        }
        let r = &t.effective_radius;
        let d: Vec<f64> = r.windows(2).map(|w| w[1] - w[0]).collect();
        let (lo, hi) = d
            .iter()
            .fold((f64::MAX, f64::MIN), |(a, b), &x| (a.min(x), b.max(x)));
        // ecRad requires even spacing to 1 %.
        if (hi - lo) / lo > 0.01 {
            return Err("effective radius not evenly spaced".into());
        }
        Ok(t)
    }

    /// Liquid droplets (Mie, gamma distribution with shape parameter 2),
    /// r_e 1–50 µm, 5–50 000 cm⁻¹.
    pub fn mie_droplet() -> &'static ScatteringTable {
        static T: OnceLock<ScatteringTable> = OnceLock::new();
        T.get_or_init(|| {
            ScatteringTable::parse(include_str!("../data/clouds/mie_droplet_scattering.txt"))
                .expect("vendored droplet table")
        })
    }

    /// Ice, general habit mixture (Baum et al. 2014), r_e 5–60 µm,
    /// 101–50 251 cm⁻¹.
    pub fn baum_ice() -> &'static ScatteringTable {
        static T: OnceLock<ScatteringTable> = OnceLock::new();
        T.get_or_init(|| {
            ScatteringTable::parse(include_str!(
                "../data/clouds/baum_general_habit_mixture_ice_scattering.txt"
            ))
            .expect("vendored ice table")
        })
    }
}

/// Delta-Eddington scaling (f = g²) of extinction, ω and g, in place.
pub fn delta_eddington(od: &mut f64, ssa: &mut f64, g: &mut f64) {
    let f = *g * *g;
    *od *= 1.0 - *ssa * f;
    *ssa = *ssa * (1.0 - f) / (1.0 - *ssa * f);
    *g /= 1.0 + *g;
}

/// Inverse of [`delta_eddington`].
pub fn revert_delta_eddington(od: &mut f64, ssa: &mut f64, g: &mut f64) {
    *g /= 1.0 - *g;
    let f = *g * *g;
    *ssa /= 1.0 - f + f * *ssa;
    *od /= 1.0 - *ssa * f;
}

/// One cloud type's properties per g point of a k-distribution.
#[derive(Debug, Clone)]
pub struct CloudOptics {
    r0: f64,
    dr: f64,
    nr: usize,
    ng: usize,
    /// Mass extinction coefficient, m² kg⁻¹, [g][r].
    pub mass_extinction: Vec<f64>,
    /// Single-scattering albedo, [g][r].
    pub ssa: Vec<f64>,
    /// Asymmetry factor, [g][r].
    pub asymmetry: Vec<f64>,
}

impl CloudOptics {
    /// Averages `table` onto the g points of `model`; `thick` selects the
    /// Edwards–Slingo thick averaging of ω.
    pub fn new(table: &ScatteringTable, model: &CkdModel, thick: bool) -> Self {
        let mapping = model.spectral_mapping(&table.wavenumber);
        let (nw, nr, ng) = (
            table.wavenumber.len(),
            table.effective_radius.len(),
            model.n_g(),
        );
        // Delta-Eddington scaled spectral properties.
        let (mut ke, mut w, mut g) = (
            table.mass_extinction.clone(),
            table.ssa.clone(),
            table.asymmetry.clone(),
        );
        for i in 0..nr * nw {
            delta_eddington(&mut ke[i], &mut w[i], &mut g[i]);
        }
        let mut out = CloudOptics {
            r0: table.effective_radius[0],
            dr: table.effective_radius[1] - table.effective_radius[0],
            nr,
            ng,
            mass_extinction: vec![0.0; ng * nr],
            ssa: vec![0.0; ng * nr],
            asymmetry: vec![0.0; ng * nr],
        };
        for (ig, m) in mapping.iter().enumerate() {
            for r in 0..nr {
                let row = r * nw..(r + 1) * nw;
                let (ke, w, g) = (&ke[row.clone()], &w[row.clone()], &g[row]);
                let ext: f64 = (0..nw).map(|j| m[j] * ke[j]).sum();
                let scat: f64 = (0..nw).map(|j| m[j] * ke[j] * w[j]).sum();
                let scat_g: f64 = (0..nw).map(|j| m[j] * ke[j] * w[j] * g[j]).sum();
                let mut ssa = scat / ext;
                let asym = scat_g / scat;
                if thick {
                    let r_inf: f64 = (0..nw)
                        .map(|j| {
                            let s = ((1.0 - w[j]) / (1.0 - w[j] * g[j])).sqrt();
                            m[j] * (1.0 - s) / (1.0 + s)
                        })
                        .sum();
                    ssa = 4.0 * r_inf / ((1.0 + r_inf).powi(2) - asym * (1.0 - r_inf).powi(2));
                }
                let (mut e, mut s, mut a) = (ext, ssa, asym);
                revert_delta_eddington(&mut e, &mut s, &mut a);
                let i = ig * nr + r;
                out.mass_extinction[i] = e;
                out.ssa[i] = s;
                out.asymmetry[i] = a;
            }
        }
        out
    }

    /// Number of g points.
    pub fn n_g(&self) -> usize {
        self.ng
    }

    /// Optical depth τ, single-scattering albedo ω and asymmetry g at g
    /// point `ig` of a layer with water path `water_path` (kg m⁻²) and
    /// effective radius `re` (m), interpolated linearly in r_e and clamped
    /// to the table as ecRad.
    pub fn properties(&self, ig: usize, water_path: f64, re: f64) -> (f64, f64, f64) {
        let x = 1.0 + (re - self.r0) / self.dr;
        let x = x.clamp(1.0, self.nr as f64 - 0.0001);
        let i = x.floor() as usize - 1;
        let w2 = x - x.floor();
        let w1 = 1.0 - w2;
        let at = |a: &[f64], i: usize| a[ig * self.nr + i];
        let lin = |a: &[f64]| w1 * at(a, i) + w2 * at(a, i + 1);
        (
            water_path * lin(&self.mass_extinction),
            lin(&self.ssa),
            lin(&self.asymmetry),
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn vendored_tables_have_the_documented_grids() {
        let l = ScatteringTable::mie_droplet();
        assert_eq!((l.effective_radius.len(), l.wavenumber.len()), (50, 396));
        assert!((l.effective_radius[0] - 1e-6).abs() < 1e-12);
        let i = ScatteringTable::baum_ice();
        assert_eq!((i.effective_radius.len(), i.wavenumber.len()), (23, 445));
        for t in [l, i] {
            assert!(t.wavenumber.windows(2).all(|w| w[1] > w[0]));
            assert!(t.ssa.iter().all(|&w| (0.0..=1.0).contains(&w)));
            assert!(t.asymmetry.iter().all(|&g| (0.0..1.0).contains(&g)));
            assert!(t.mass_extinction.iter().all(|&k| k > 0.0));
        }
    }

    /// Geometric-optics limit: for particles much larger than the
    /// wavelength the extinction efficiency tends to 2, so k_e = 3/(2ρ r_e)
    /// with r_e = 3V/(4A) (spheres: the radius; Baum et al. 2014 define
    /// D_e = 3V/(2A) = 2 r_e). Checked at 0.55 µm for r_e ≥ 10 µm.
    #[test]
    fn visible_extinction_tends_to_the_geometric_optics_limit() {
        for (t, rho) in [
            (ScatteringTable::mie_droplet(), 1000.0),
            (ScatteringTable::baum_ice(), 917.0),
        ] {
            let nw = t.wavenumber.len();
            let j = (0..nw)
                .min_by(|&a, &b| {
                    (t.wavenumber[a] - 18_182.0)
                        .abs()
                        .total_cmp(&(t.wavenumber[b] - 18_182.0).abs())
                })
                .unwrap();
            for (r, &re) in t.effective_radius.iter().enumerate() {
                if re < 10e-6 {
                    continue;
                }
                let k = t.mass_extinction[r * nw + j];
                let geo = 3.0 / (2.0 * rho * re);
                assert!((k / geo - 1.0).abs() < 0.1, "{re} {k} {geo}");
            }
        }
    }

    #[test]
    fn delta_eddington_scaling_reverts_exactly() {
        for (od, w, g) in [(1.0, 0.99, 0.85), (0.3, 0.5, 0.2), (7.0, 1.0, 0.0)] {
            let (mut a, mut b, mut c) = (od, w, g);
            delta_eddington(&mut a, &mut b, &mut c);
            assert!((c - g / (1.0 + g)).abs() < 1e-15);
            revert_delta_eddington(&mut a, &mut b, &mut c);
            assert!((a - od).abs() < 1e-13 && (b - w).abs() < 1e-14 && (c - g).abs() < 1e-14);
        }
    }

    #[test]
    fn mapping_weights_are_normalised_and_inside_each_band() {
        for m in [CkdModel::lw_climate(), CkdModel::sw_climate()] {
            for t in [ScatteringTable::mie_droplet(), ScatteringTable::baum_ice()] {
                let map = m.spectral_mapping(&t.wavenumber);
                for (g, row) in map.iter().enumerate() {
                    assert!(row.iter().all(|&x| x >= 0.0));
                    assert!((row.iter().sum::<f64>() - 1.0).abs() < 1e-12);
                    // Mean wavenumber of the weights lies in the g point's
                    // band (to one table step).
                    let mean: f64 = row.iter().zip(&t.wavenumber).map(|(a, b)| a * b).sum();
                    let (lo, hi) = m.band_edges[m.band_number[g]];
                    let step = 0.1 * mean; // tables are ~4–10 % steps
                    assert!(
                        mean >= lo / 100.0 - step && mean <= hi / 100.0 + step,
                        "g {g}: {mean} not in {lo}–{hi} m⁻¹"
                    );
                }
            }
        }
    }

    /// Spectrally constant properties are reproduced exactly by both thin
    /// and thick averaging (the Edwards–Slingo inversion is exact).
    #[test]
    fn spectrally_constant_properties_are_preserved() {
        let t0 = ScatteringTable::mie_droplet();
        let n = t0.mass_extinction.len();
        let t = ScatteringTable {
            wavenumber: t0.wavenumber.clone(),
            effective_radius: t0.effective_radius.clone(),
            mass_extinction: vec![120.0; n],
            ssa: vec![0.97; n],
            asymmetry: vec![0.86; n],
        };
        for m in [CkdModel::lw_climate(), CkdModel::sw_climate()] {
            for thick in [false, true] {
                let c = CloudOptics::new(&t, m, thick);
                for g in 0..c.n_g() {
                    let (tau, w, a) = c.properties(g, 0.1, 12.3e-6);
                    assert!((tau - 12.0).abs() < 1e-11, "{tau}");
                    assert!((w - 0.97).abs() < 1e-13, "{w}");
                    assert!((a - 0.86).abs() < 1e-13, "{a}");
                }
            }
        }
    }

    #[test]
    fn properties_interpolate_linearly_in_radius_and_clamp() {
        let c = CloudOptics::new(ScatteringTable::mie_droplet(), CkdModel::sw_climate(), true);
        let (a, _, _) = c.properties(3, 1.0, 10e-6);
        let (b, _, _) = c.properties(3, 1.0, 11e-6);
        let (m, _, _) = c.properties(3, 1.0, 10.5e-6);
        assert!((m - 0.5 * (a + b)).abs() < 1e-9 * m);
        assert_eq!(c.properties(3, 1.0, 0.1e-6), c.properties(3, 1.0, 0.5e-6));
        let top = c.properties(3, 1.0, 1e-3);
        let edge = c.properties(3, 1.0, 50e-6);
        assert!((top.0 / edge.0 - 1.0).abs() < 1e-4);
    }
}
