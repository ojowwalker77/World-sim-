//! Soil types: thermal and hydraulic properties of a soil from its
//! texture (sand and clay percentages) and organic matter fraction.
//!
//! The relations are those of the Community Land Model 5 (Lawrence et al.,
//! CLM5.0 Technical Note, §2.6.3 "Soil and Snow Thermal Properties" and
//! §2.7.4 "Hydraulic Properties", read from the CTSM repository source
//! `doc/source/tech_note`), which combine:
//!
//! - porosity, Clapp–Hornberger exponent B, saturated matric potential
//!   ψ_sat and saturated hydraulic conductivity k_sat of the mineral soil
//!   from the regressions of Cosby et al. (1984) on sand and clay
//!   (eqs. 7.91, 7.93, 7.96, 7.99), with ψ = ψ_sat (θ/θ_sat)^(−B) and
//!   k = k_sat (θ/θ_sat)^(2B+3) (Clapp & Hornberger 1978);
//! - organic matter mixed in by mass fraction f_om (Lawrence & Slater 2008),
//!   with the organic k_sat through percolation theory (eqs. 7.97–7.100);
//! - thermal conductivity by Johansen's method as given by Farouki (1981):
//!   λ = K_e λ_sat + (1 − K_e) λ_dry, λ_sat = λ_s^(1−θ_sat) λ_w^(θ_sat f_l)
//!   λ_i^(θ_sat (1 − f_l)), λ_dry = (0.135 ρ_d + 64.7)/(2700 − 0.947 ρ_d),
//!   K_e = max(0, log₁₀ S_r + 1) unfrozen, S_r frozen (eqs. 6.78–6.86);
//! - heat capacity of the solids from de Vries (1963) (eqs. 6.90–6.92).
//!
//! Water and ice conductivities, heat capacities and densities come from
//! the engine's IAPWS formulations instead of CLM's constants.
//! Model card: `docs/models/soil-properties.md`.

use worldsim_thermo::ice::ice_ih;
use worldsim_thermo::seawater::{water_part_si, STANDARD_PRESSURE};
use worldsim_thermo::transport::{
    ice_ih_thermal_conductivity_si, seawater_thermal_conductivity_si,
};
use worldsim_units::prelude::*;
use worldsim_units::si::{
    pressure::pascal, specific_heat_capacity::joule_per_kilogram_kelvin,
    thermodynamic_temperature::kelvin,
};

use crate::conduction::ConductionMaterial;
use crate::surface::SurfaceError;

const P0: f64 = STANDARD_PRESSURE;
/// Particle density used for bulk density, kg m⁻³ (CLM eq. 6.84).
const PARTICLE_DENSITY: f64 = 2700.0;
/// Organic matter (CLM5, near the surface: z/z_sapric → 0).
const THETA_SAT_OM: f64 = 0.93;
const B_OM: f64 = 2.7;
/// |ψ_sat| of organic matter, m.
const PSI_SAT_OM: f64 = 10.3e-3;
/// k_sat of organic matter at the surface, m/s.
const K_SAT_OM: f64 = 0.28e-3;
const LAMBDA_S_OM: f64 = 0.25;
const LAMBDA_DRY_OM: f64 = 0.05;
const C_S_OM: f64 = 2.5e6;
/// Percolation theory (CLM eq. 7.97).
const F_THRESHOLD: f64 = 0.5;
const BETA_PERC: f64 = 0.139;
/// Depth at which organic matter takes on the properties of sapric peat,
/// m (CLM).
const Z_SAPRIC: f64 = 0.5;

/// Thermal conductivity of dry mineral soil of bulk density `rho_d`
/// kg m⁻³ (Johansen, as given by Farouki 1981; CLM eq. 6.84).
pub fn dry_mineral_conductivity(rho_d: f64) -> f64 {
    (0.135 * rho_d + 64.7) / (PARTICLE_DENSITY - 0.947 * rho_d)
}

/// Texture and organic content of a soil.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SoilTexture {
    /// Sand, % by mass of the mineral fraction.
    pub sand: f64,
    /// Clay, % by mass of the mineral fraction.
    pub clay: f64,
    /// Organic matter fraction f_om (0–1).
    pub organic: f64,
}

/// Hydraulic properties (Clapp–Hornberger form).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Hydraulics {
    /// Porosity θ_sat.
    pub porosity: f64,
    /// Clapp–Hornberger exponent B.
    pub b: f64,
    /// Saturated matric potential ψ_sat, m of water (negative).
    pub psi_sat: f64,
    /// Saturated hydraulic conductivity, m/s.
    pub k_sat: f64,
}

impl Hydraulics {
    /// Matric potential (m) at volumetric water content `theta`
    /// (relative saturation clamped to [0.01, 1], as in CLM).
    pub fn matric_potential(&self, theta: f64) -> f64 {
        let s = (theta / self.porosity).clamp(0.01, 1.0);
        self.psi_sat * s.powf(-self.b)
    }

    /// Hydraulic conductivity (m/s) at volumetric liquid water content
    /// `theta`.
    pub fn conductivity(&self, theta: f64) -> f64 {
        let s = (theta / self.porosity).clamp(0.0, 1.0);
        self.k_sat * s.powf(2.0 * self.b + 3.0)
    }
}

/// Thermal properties of the dry soil matrix.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SoilThermal {
    /// Porosity θ_sat.
    pub porosity: f64,
    /// Conductivity of the solids λ_s, W m⁻¹ K⁻¹.
    pub solid_conductivity: f64,
    /// Conductivity of the dry soil λ_dry, W m⁻¹ K⁻¹.
    pub dry_conductivity: f64,
    /// Volumetric heat capacity of the solids c_s, J m⁻³ K⁻¹.
    pub solid_heat_capacity: f64,
    /// Dry bulk density ρ_d, kg m⁻³.
    pub dry_density: f64,
}

impl SoilThermal {
    /// Thermal conductivity (W m⁻¹ K⁻¹) with volumetric liquid water
    /// `theta_liq` and ice `theta_ice` at `t` K: Johansen's method as given
    /// by Farouki (1981), with the frozen Kersten number when any ice is
    /// present. Water and ice conductivities from IAPWS (R15-11 at the
    /// melting point or above, 612/T for ice).
    pub fn conductivity(&self, theta_liq: f64, theta_ice: f64, t: f64) -> f64 {
        let sr = ((theta_liq + theta_ice) / self.porosity).min(1.0);
        if sr <= 1e-7 {
            return self.dry_conductivity;
        }
        let fl = theta_liq / (theta_liq + theta_ice);
        let lw = seawater_thermal_conductivity_si(0.0, t, P0);
        let li = ice_ih_thermal_conductivity_si(t.min(273.16));
        let lsat = self.solid_conductivity.powf(1.0 - self.porosity)
            * lw.powf(fl * self.porosity)
            * li.powf((1.0 - fl) * self.porosity);
        let ke = if theta_ice > 0.0 {
            sr
        } else {
            (sr.log10() + 1.0).max(0.0)
        };
        ke * lsat + (1.0 - ke) * self.dry_conductivity
    }
}

fn water_volume(t: f64) -> f64 {
    water_part_si(t, P0).g_p
}

fn water_cp(t: f64) -> f64 {
    -t * water_part_si(t, P0).g_tt
}

fn ice_props(t: f64) -> Result<(f64, f64), SurfaceError> {
    let s = ice_ih(
        ThermodynamicTemperature::new::<kelvin>(t),
        Pressure::new::<pascal>(P0),
    )?;
    Ok((
        1.0 / s
            .specific_volume()
            .get::<worldsim_units::si::specific_volume::cubic_meter_per_kilogram>(),
        s.isobaric_heat_capacity()
            .get::<joule_per_kilogram_kelvin>(),
    ))
}

impl SoilTexture {
    /// A soil of `sand` and `clay` % (of the mineral fraction) and organic
    /// fraction `organic`.
    pub fn new(sand: f64, clay: f64, organic: f64) -> Self {
        assert!(sand >= 0.0 && clay >= 0.0 && sand + clay > 0.0 && sand + clay <= 100.0);
        assert!((0.0..=1.0).contains(&organic));
        Self {
            sand,
            clay,
            organic,
        }
    }

    /// Porosity of the mineral soil (Cosby et al. 1984; CLM eq. 7.91).
    pub fn mineral_porosity(&self) -> f64 {
        0.489 - 0.00126 * self.sand
    }

    /// Hydraulic properties at depth `z` m (organic matter properties vary
    /// with depth, CLM5).
    pub fn hydraulics(&self, z: f64) -> Hydraulics {
        let f = self.organic;
        let r = z / Z_SAPRIC;
        let theta_om = (THETA_SAT_OM - 0.1 * r).max(0.83);
        let b_om = (B_OM + 9.3 * r).min(12.0);
        let psi_om = (PSI_SAT_OM - 0.2e-3 * r).min(10.1e-3);
        let porosity = (1.0 - f) * self.mineral_porosity() + f * theta_om;
        let b = (1.0 - f) * (2.91 + 0.159 * self.clay) + f * b_om;
        let psi_min = 10.0e-3 * 10f64.powf(1.88 - 0.0131 * self.sand);
        let psi_sat = -((1.0 - f) * psi_min + f * psi_om);
        let k_min = 0.0070556e-3 * 10f64.powf(-0.884 + 0.0153 * self.sand);
        let k_om = (K_SAT_OM - 0.2799e-3 * r).max(k_min);
        let f_perc = if f >= F_THRESHOLD {
            (1.0 - F_THRESHOLD).powf(-BETA_PERC) * (f - F_THRESHOLD).powf(BETA_PERC) * f
        } else {
            0.0
        };
        let f_uncon = 1.0 - f_perc;
        let k_sat = if f_uncon > 0.0 {
            let k_uncon = f_uncon / ((1.0 - f) / k_min + (f - f_perc) / k_om);
            f_uncon * k_uncon + (1.0 - f_uncon) * k_om
        } else {
            k_om
        };
        Hydraulics {
            porosity,
            b,
            psi_sat,
            k_sat,
        }
    }

    /// Thermal properties of the matrix at depth `z` m.
    pub fn thermal(&self, z: f64) -> SoilThermal {
        let f = self.organic;
        let porosity = self.hydraulics(z).porosity;
        let (s, c) = (self.sand, self.clay);
        let lambda_min = (8.80 * s + 2.92 * c) / (s + c);
        // Bulk density from the mineral porosity (as CTSM computes it).
        let rho_d = PARTICLE_DENSITY * (1.0 - self.mineral_porosity());
        let dry_min = dry_mineral_conductivity(rho_d);
        let c_min = (2.128 * s + 2.385 * c) / (s + c) * 1e6;
        SoilThermal {
            porosity,
            solid_conductivity: (1.0 - f) * lambda_min + f * LAMBDA_S_OM,
            dry_conductivity: (1.0 - f) * dry_min + f * LAMBDA_DRY_OM,
            solid_heat_capacity: (1.0 - f) * c_min + f * C_S_OM,
            dry_density: rho_d,
        }
    }

    /// Thermal conductivity (W m⁻¹ K⁻¹) at depth `z` with volumetric
    /// liquid water `theta_liq` and ice `theta_ice` at temperature `t` K
    /// (Johansen/Farouki; frozen Kersten number if any ice is present).
    pub fn thermal_conductivity(
        &self,
        z: f64,
        theta_liq: f64,
        theta_ice: f64,
        t: f64,
    ) -> Result<f64, SurfaceError> {
        Ok(self.thermal(z).conductivity(theta_liq, theta_ice, t))
    }

    /// Volumetric heat capacity (J m⁻³ K⁻¹) with liquid water and ice
    /// volume fractions at `t` K (de Vries 1963).
    pub fn heat_capacity(
        &self,
        z: f64,
        theta_liq: f64,
        theta_ice: f64,
        t: f64,
    ) -> Result<f64, SurfaceError> {
        let th = self.thermal(z);
        let mut c = th.solid_heat_capacity * (1.0 - th.porosity);
        if theta_liq > 0.0 {
            c += theta_liq * water_cp(t) / water_volume(t);
        }
        if theta_ice > 0.0 {
            let (rho_i, cp_i) = ice_props(t.min(273.16))?;
            c += theta_ice * rho_i * cp_i;
        }
        Ok(c)
    }

    /// A conduction material for this soil at depth `z`, holding liquid
    /// water at relative saturation `saturation` (unfrozen) at `t` K: the
    /// bulk density includes the water.
    pub fn material(
        &self,
        z: f64,
        saturation: f64,
        t: f64,
    ) -> Result<ConductionMaterial, SurfaceError> {
        assert!((0.0..=1.0).contains(&saturation));
        let th = self.thermal(z);
        let theta = saturation * th.porosity;
        let density = th.dry_density + theta / water_volume(t);
        let c = self.heat_capacity(z, theta, 0.0, t)?;
        Ok(ConductionMaterial {
            conductivity: self.thermal_conductivity(z, theta, 0.0, t)?,
            density,
            specific_heat: c / density,
        })
    }
}
