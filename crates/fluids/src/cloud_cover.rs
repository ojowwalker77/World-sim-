//! Cloud cover: the fraction of each model layer that is cloudy, for
//! radiation (clouds block sunlight and trap heat in proportion to the area
//! they cover, not only to the water they hold).
//!
//! The semi-empirical scheme of Xu & Randall (J. Atmos. Sci. 53,
//! 3084–3102 (1996); XR96), fitted to cloud-resolving simulations of
//! tropical and mid-latitude convection, gives the cloud fraction of a
//! layer from its grid-mean relative humidity R and condensate l:
//!
//! ```text
//! C = R^p [1 − exp(−α₀ l / ((1 − R) q*)^γ)],   R < 1
//! C = 1,                                       R ≥ 1
//! p = 0.25, α₀ = 100, γ = 0.49
//! ```
//!
//! with q* the saturation humidity and l, q* in kg kg⁻¹. The constants are
//! those of XR96 as quoted by Lazarus, Krueger & Frisch (ARM Science Team
//! Meeting 1999), Chen et al. (JAMES 2023, arXiv:2304.01879, eq. 1) and the
//! NOAA UFS radiation preprocessor (`sgscloud_radpre.F90`).
//!
//! Choices made here (the paper is not available to this project; see the
//! model card):
//! - R = q/q*, l and q* in specific humidities of the model (kg per kg of
//!   moist air), so that R = 1 exactly where the model's saturation
//!   adjustment holds the air at saturation.
//! - q* over liquid and over ice weighted by the liquid and ice shares of
//!   the condensate (as Chen et al. 2023 do in mixed-phase layers); with no
//!   condensate, over liquid at and above 273.16 K and over ice below.
//!
//! Model card: `docs/models/cloud-cover.md`.

use crate::primitive::ColumnState;
use worldsim_thermo::humid_air;
use worldsim_thermo::ice::TRIPLE_POINT_TEMPERATURE;

/// The Xu & Randall (1996) cloud-fraction scheme.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct XuRandall {
    /// Exponent p of the relative humidity.
    pub humidity_exponent: f64,
    /// Coefficient α₀ of the condensate.
    pub condensate_coefficient: f64,
    /// Exponent γ of the saturation deficit (1 − R) q*.
    pub deficit_exponent: f64,
}

impl Default for XuRandall {
    /// XR96: p = 0.25, α₀ = 100, γ = 0.49.
    fn default() -> Self {
        Self {
            humidity_exponent: 0.25,
            condensate_coefficient: 100.0,
            deficit_exponent: 0.49,
        }
    }
}

/// Cloud cover and water paths of one column, top to bottom, ready for a
/// radiation scheme.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct CloudLayers {
    /// Cloud fraction of each layer, 0–1.
    pub fraction: Vec<f64>,
    /// Liquid water path of each layer, q_c Δp/g, kg m⁻² (grid mean).
    pub liquid_water_path: Vec<f64>,
    /// Ice water path of each layer, q_i Δp/g, kg m⁻² (grid mean).
    pub ice_water_path: Vec<f64>,
}

impl XuRandall {
    /// Cloud fraction from relative humidity R, condensate l and
    /// saturation humidity q* (l, q* in kg kg⁻¹). Zero without condensate
    /// below saturation; one at or above saturation.
    pub fn fraction(&self, relative_humidity: f64, condensate: f64, saturation: f64) -> f64 {
        let r = relative_humidity;
        if r >= 1.0 {
            return 1.0;
        }
        if condensate <= 0.0 || r <= 0.0 {
            return 0.0;
        }
        let deficit = ((1.0 - r) * saturation).powf(self.deficit_exponent);
        let x = self.condensate_coefficient * condensate / deficit;
        r.powf(self.humidity_exponent) * -(-x).exp_m1()
    }

    /// Cloud fraction of a layer at temperature T (K), pressure p (Pa),
    /// specific humidity q and cloud liquid and ice q_c, q_i (kg kg⁻¹).
    pub fn layer(&self, t: f64, p: f64, q: f64, liquid: f64, ice: f64) -> f64 {
        let (liquid, ice) = (liquid.max(0.0), ice.max(0.0));
        let l = liquid + ice;
        let over_liquid = humid_air::saturation_specific_humidity_si(t, p, false);
        let over_ice = || humid_air::saturation_specific_humidity_si(t, p, true);
        let qs = if l > 0.0 {
            if ice > 0.0 {
                (liquid * over_liquid + ice * over_ice()) / l
            } else {
                over_liquid
            }
        } else if t >= TRIPLE_POINT_TEMPERATURE {
            over_liquid
        } else {
            over_ice()
        };
        self.fraction(q / qs, l, qs)
    }

    /// Cloud fraction and liquid and ice water paths of every layer of a
    /// model column (zero water paths when the model carries no cloud
    /// water or ice).
    pub fn column(&self, col: &ColumnState) -> CloudLayers {
        let nk = col.t.len();
        let get = |x: &[f64], k: usize| if x.is_empty() { 0.0 } else { x[k] };
        let mut out = CloudLayers::default();
        for k in 0..nk {
            let p = col.sigma[k] * col.ps;
            let mass = (col.sigma_half[k + 1] - col.sigma_half[k]) * col.ps / col.gravity;
            let (qc, qi) = (get(col.cloud_water, k), get(col.cloud_ice, k));
            out.fraction.push(self.layer(col.t[k], p, col.q[k], qc, qi));
            out.liquid_water_path.push(qc.max(0.0) * mass);
            out.ice_water_path.push(qi.max(0.0) * mass);
        }
        out
    }
}
