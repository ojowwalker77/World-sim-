//! Line-by-line absorption cross sections: the reference calculation that
//! fast gas optics are built from and verified against.
//!
//! The absorption cross section of a gas at wavenumber ν (m² per molecule
//! of the gas) is the sum over its lines
//!
//! ```text
//! σ(ν) = Σ_lines S_i(T) g_V(ν − ν*_i; α_D,i(T), γ_L,i(p, p_self, T))
//! ```
//!
//! with S, ν*, γ_L from [`crate::hitran`] and the Voigt profile g_V from
//! [`crate::lineshape`]. Each line is evaluated out to a fixed distance (the
//! "wing cut-off") from its centre. Water vapour follows the convention
//! that defines the MT_CKD continuum (Clough, Kneizys & Davies, Atmos. Res.
//! 23, 229 (1989); Mlawer et al., Phil. Trans. R. Soc. A 370, 2520 (2012)):
//! lines are cut at 25 cm⁻¹ and the profile's value at 25 cm⁻¹ (the
//! "pedestal") is subtracted inside the cut, because the continuum already
//! contains everything else; [`Wings::cut_with_pedestal`] does this.
//!
//! Model card: `docs/models/gas-absorption.md`.

use crate::hitran::Line;
use crate::lineshape::{doppler_hwhm, voigt};

/// How far each line is evaluated.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Wings {
    /// Distance from the (shifted) line centre beyond which the line is
    /// dropped, m⁻¹.
    pub cutoff: f64,
    /// Subtract the profile value at the cut-off inside it (MT_CKD
    /// convention for water vapour).
    pub subtract_pedestal: bool,
}

impl Wings {
    /// Plain cut at `cutoff_per_cm` cm⁻¹.
    pub fn cut(cutoff_per_cm: f64) -> Self {
        Self {
            cutoff: cutoff_per_cm * 100.0,
            subtract_pedestal: false,
        }
    }

    /// Cut at 25 cm⁻¹ with the pedestal removed (water vapour with MT_CKD).
    pub fn cut_with_pedestal() -> Self {
        Self {
            cutoff: 2500.0,
            subtract_pedestal: true,
        }
    }
}

/// Thermodynamic conditions of an absorption calculation.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Conditions {
    /// Temperature, K.
    pub temperature: f64,
    /// Total pressure, Pa.
    pub pressure: f64,
    /// Partial pressure of the absorbing gas, Pa.
    pub partial_pressure: f64,
}

/// Adds the cross section σ(ν) (m² per molecule) of `lines` at the
/// wavenumbers `grid` (m⁻¹, ascending) to `out`.
pub fn add_cross_section(
    lines: &[Line],
    cond: Conditions,
    wings: Wings,
    grid: &[f64],
    out: &mut [f64],
) {
    assert_eq!(grid.len(), out.len());
    assert!(
        grid.windows(2).all(|w| w[1] > w[0]),
        "grid must be strictly ascending"
    );
    let t = cond.temperature;
    // Cache per-isotopologue partition-sum ratios.
    let mut cache: Vec<((u8, u8), f64)> = Vec::new();
    for line in lines {
        let key = (line.molecule, line.iso);
        let q_ratio = match cache.iter().find(|(k, _)| *k == key) {
            Some((_, q)) => *q,
            None => {
                let iso = line.isotopologue();
                let q = iso.partition_sum(crate::hitran::T_REF) / iso.partition_sum(t);
                cache.push((key, q));
                q
            }
        };
        let s = line.intensity_with_q_ratio(t, q_ratio);
        let center = line.center(cond.pressure, cond.partial_pressure);
        let alpha = doppler_hwhm(line.nu, t, line.isotopologue().molar_mass);
        let gamma = line.lorentz_hwhm(t, cond.pressure, cond.partial_pressure);
        let lo = grid.partition_point(|&x| x < center - wings.cutoff);
        let hi = grid.partition_point(|&x| x <= center + wings.cutoff);
        let pedestal = if wings.subtract_pedestal {
            voigt(wings.cutoff, alpha, gamma)
        } else {
            0.0
        };
        for k in lo..hi {
            out[k] += s * (voigt(grid[k] - center, alpha, gamma) - pedestal);
        }
    }
}
