//! Water-vapour continuum absorption: MT_CKD 4.3.
//!
//! The continuum is the smooth absorption by water vapour that the
//! line-by-line sum leaves out: the far wings beyond 25 cm⁻¹ of every line,
//! the "pedestal" removed inside the cut-off ([`crate::lbl::Wings`]), and
//! collision-induced absorption. MT_CKD (Mlawer et al., Phil. Trans. R. Soc.
//! A 370, 2520 (2012), doi:10.1098/rsta.2011.0295) is the standard
//! semi-empirical model of it, constrained by laboratory and field
//! measurements. Version 4.3 (AER, 2024) is vendored from
//! github.com/AER-RC/MT_CKD by `tools/radiation/gen_mt_ckd.py`.
//!
//! For a gas mixture at pressure p, temperature T and water-vapour mole
//! fraction x = p_w/p, the continuum cross section per water molecule is
//!
//! ```text
//! σ_self(ν)    = C_s(ν) (T_ref/T)^{n(ν)} · x       · ρ/ρ_ref · R(ν, T)
//! σ_foreign(ν) = C_f(ν)                · (1 − x) · ρ/ρ_ref · R(ν, T)
//! ρ/ρ_ref = (p/p_ref)(T_ref/T),   R(ν, T) = ν tanh(c₂ν / 2T)
//! ```
//!
//! with the reference coefficients C_s, C_f and exponent n tabulated every
//! 10 cm⁻¹ from −20 to 20 000 cm⁻¹, p_ref = 1013 hPa and T_ref = 296 K (the
//! values in the MT_CKD file). R is the "radiation term" that turns a
//! symmetrised line shape into absorption including stimulated emission.
//! As in MT_CKD's own code (`mt_ckd_h2o_absco`), σ is formed on the
//! 10 cm⁻¹ nodes and interpolated with the four-point formula of LBLRTM's
//! `XINT`. The radiation term here uses tanh exactly with the CODATA c₂;
//! MT_CKD's Fortran uses series/limit branches for c₂ν/T ≤ 0.01 and > 10
//! and the 1998 value of c₂, which differ from it by < 10⁻⁴.
//!
//! The continuum must be paired with line-by-line water lines cut at
//! 25 cm⁻¹ with the pedestal removed ([`crate::lbl::Wings::cut_with_pedestal`]).
//!
//! Model card: `docs/models/gas-absorption.md`.

use std::sync::OnceLock;

use crate::lbl::Conditions;
use worldsim_constants::exact;

/// The MT_CKD water-vapour continuum coefficients.
#[derive(Debug, Clone)]
pub struct MtCkdH2o {
    /// First node, m⁻¹.
    nu0: f64,
    /// Node spacing, m⁻¹.
    dnu: f64,
    /// Self reference coefficient C_s, m² per molecule per m⁻¹ of R.
    self_ref: Vec<f64>,
    /// Foreign reference coefficient C_f, same units.
    foreign_ref: Vec<f64>,
    /// Self temperature exponent n.
    self_texp: Vec<f64>,
    /// Reference pressure, Pa.
    p_ref: f64,
    /// Reference temperature, K.
    t_ref: f64,
    /// Version string from the data file.
    version: String,
}

const DATA: &str = include_str!("../data/mt_ckd_h2o_4.3.txt");

/// The vendored MT_CKD 4.3 water-vapour continuum.
pub fn mt_ckd_h2o() -> &'static MtCkdH2o {
    static TABLE: OnceLock<MtCkdH2o> = OnceLock::new();
    TABLE.get_or_init(|| MtCkdH2o::parse(DATA).expect("vendored MT_CKD table is valid"))
}

impl MtCkdH2o {
    /// Parses the vendored text format (see `tools/radiation/gen_mt_ckd.py`).
    pub fn parse(text: &str) -> Result<Self, String> {
        let mut nu = Vec::new();
        let mut self_ref = Vec::new();
        let mut foreign_ref = Vec::new();
        let mut self_texp = Vec::new();
        let mut p_ref = None;
        let mut t_ref = None;
        let mut version = String::new();
        for (i, line) in text.lines().enumerate() {
            let line = line.trim();
            if line.is_empty() {
                continue;
            }
            if let Some(rest) = line.strip_prefix("# MT_CKD water vapour continuum, ") {
                version = rest.trim().to_string();
                continue;
            }
            if line.starts_with('#') {
                continue;
            }
            let f: Vec<&str> = line.split_whitespace().collect();
            let num = |s: &str| {
                s.parse::<f64>()
                    .map_err(|_| format!("line {}: bad number {s:?}", i + 1))
            };
            match f.as_slice() {
                ["ref_press_mbar", v] => p_ref = Some(num(v)? * 100.0),
                ["ref_temp_K", v] => t_ref = Some(num(v)?),
                [a, b, c, d] => {
                    // cm⁻¹ → m⁻¹; cm² molecule⁻¹ (cm⁻¹)⁻¹ → m² molecule⁻¹ (m⁻¹)⁻¹.
                    nu.push(num(a)? * 100.0);
                    self_ref.push(num(b)? * 1e-6);
                    foreign_ref.push(num(c)? * 1e-6);
                    self_texp.push(num(d)?);
                }
                _ => return Err(format!("line {}: unexpected {line:?}", i + 1)),
            }
        }
        if nu.len() < 4 {
            return Err("too few nodes".into());
        }
        let dnu = nu[1] - nu[0];
        if nu
            .windows(2)
            .any(|w| ((w[1] - w[0]) - dnu).abs() > 1e-9 * dnu)
        {
            return Err("nodes are not evenly spaced".into());
        }
        Ok(Self {
            nu0: nu[0],
            dnu,
            self_ref,
            foreign_ref,
            self_texp,
            p_ref: p_ref.ok_or("missing ref_press_mbar")?,
            t_ref: t_ref.ok_or("missing ref_temp_K")?,
            version,
        })
    }

    /// Version of the vendored continuum ("4.3").
    pub fn version(&self) -> &str {
        &self.version
    }

    /// Reference pressure (Pa) and temperature (K) of the coefficients.
    pub fn reference_state(&self) -> (f64, f64) {
        (self.p_ref, self.t_ref)
    }

    /// Wavenumber range (m⁻¹) where the interpolated continuum is defined;
    /// it is zero outside.
    pub fn range(&self) -> (f64, f64) {
        let n = self.self_ref.len();
        (self.nu0 + self.dnu, self.nu0 + (n - 3) as f64 * self.dnu)
    }

    /// Reference self and foreign coefficients and the self exponent at
    /// node `j` (m² per molecule per m⁻¹, m² per molecule per m⁻¹, 1).
    pub fn node(&self, j: usize) -> (f64, f64, f64, f64) {
        (
            self.nu0 + j as f64 * self.dnu,
            self.self_ref[j],
            self.foreign_ref[j],
            self.self_texp[j],
        )
    }

    /// Adds the self and foreign continuum cross sections per water
    /// molecule (m²) at the wavenumbers `grid` (m⁻¹, any order) to
    /// `self_out` and `foreign_out`. `cond.partial_pressure` is the water
    /// vapour partial pressure.
    pub fn add_cross_sections(
        &self,
        cond: Conditions,
        grid: &[f64],
        self_out: &mut [f64],
        foreign_out: &mut [f64],
    ) {
        assert_eq!(grid.len(), self_out.len());
        assert_eq!(grid.len(), foreign_out.len());
        let n = self.self_ref.len();
        let (lo, hi) = self.range();
        // Node values including the density scaling and radiation term,
        // formed lazily over the span the grid needs.
        let (gmin, gmax) = grid
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &x| {
                (a.min(x), b.max(x))
            });
        if grid.is_empty() || gmax < lo || gmin > hi {
            return;
        }
        let j0 = (((gmin.max(lo) - self.nu0) / self.dnu).floor() as usize).saturating_sub(1);
        let j1 = ((((gmax.min(hi) - self.nu0) / self.dnu).floor() as usize) + 2).min(n - 1);
        let t = cond.temperature;
        let x = cond.partial_pressure / cond.pressure;
        let rho = (cond.pressure / self.p_ref) * (self.t_ref / t);
        let mut a_self = vec![0.0; j1 - j0 + 1];
        let mut a_for = vec![0.0; j1 - j0 + 1];
        for j in j0..=j1 {
            let nu = self.nu0 + j as f64 * self.dnu;
            let r = radiation_term(nu, t);
            a_self[j - j0] =
                self.self_ref[j] * (self.t_ref / t).powf(self.self_texp[j]) * x * rho * r;
            a_for[j - j0] = self.foreign_ref[j] * (1.0 - x) * rho * r;
        }
        for (k, &nu) in grid.iter().enumerate() {
            if !(lo..=hi).contains(&nu) {
                continue;
            }
            let s = (nu - self.nu0) / self.dnu;
            let mut j = s.floor() as usize;
            // Keep the four-point stencil inside the table at the top end.
            if j + 2 > n - 1 {
                j = n - 3;
            }
            let p = s - j as f64;
            let w = xint_weights(p);
            let i = j - j0;
            self_out[k] += w[0] * a_self[i - 1]
                + w[1] * a_self[i]
                + w[2] * a_self[i + 1]
                + w[3] * a_self[i + 2];
            foreign_out[k] +=
                w[0] * a_for[i - 1] + w[1] * a_for[i] + w[2] * a_for[i + 1] + w[3] * a_for[i + 2];
        }
    }

    /// Self and foreign continuum cross sections per water molecule (m²) at
    /// one wavenumber `nu` (m⁻¹).
    pub fn cross_sections(&self, nu: f64, cond: Conditions) -> (f64, f64) {
        let mut s = [0.0];
        let mut f = [0.0];
        self.add_cross_sections(cond, &[nu], &mut s, &mut f);
        (s[0], f[0])
    }
}

/// Radiation term R(ν, T) = ν tanh(c₂ν / 2T), m⁻¹ (ν in m⁻¹).
pub fn radiation_term(nu: f64, t: f64) -> f64 {
    let c2 = exact::second_radiation_constant();
    nu * (0.5 * c2 * nu / t).tanh()
}

/// Weights of LBLRTM's four-point interpolation `XINT` for the nodes
/// j−1, j, j+1, j+2 at fractional position p ∈ [0, 1) past node j. This is
/// cubic Hermite interpolation with central-difference slopes
/// (Catmull–Rom): it passes through the nodes, is exact for quadratics and
/// has a continuous first derivative.
pub fn xint_weights(p: f64) -> [f64; 4] {
    let c = (3.0 - 2.0 * p) * p * p;
    let b = 0.5 * p * (1.0 - p);
    let b1 = b * (1.0 - p);
    let b2 = b * p;
    [-b1, 1.0 - c + b2, c + b1, -b2]
}
