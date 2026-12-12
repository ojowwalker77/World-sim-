//! The lower boundary of the atmosphere: surface energy and water budgets
//! of land (a soil heat-conduction column) and ocean (a TEOS-10 slab mixed
//! layer).
//!
//! Each atmosphere step hands every surface column the downward short- and
//! long-wave radiation at the surface and the turbulent fluxes it computed
//! at the current skin temperature T_s, with their derivatives
//! ([`SurfaceForcing`]). The surface solves its energy balance implicitly
//! for the new skin temperature,
//!
//! ```text
//! (1 − α) SW↓ + ε (LW↓ − σ T_s⁴) − H(T_s) − L E(T_s) − G = 0          (land skin)
//! M c_p0 (Θⁿ⁺¹ − Θⁿ)/Δt = (1 − α) SW↓ + ε (LW↓ − σ T_s⁴) − H − L E + Q   (ocean slab)
//! ```
//!
//! with the turbulent fluxes linearised in the skin state, as the
//! atmosphere evaluated them,
//!
//! ```text
//! H(T_s) = H⁰ + ∂H/∂T_s (T_s − T_s⁰),   E(T_s) = E⁰ + ∂E/∂q_s ∂q_s/∂T_s (T_s − T_s⁰),
//! ```
//!
//! and the emitted long-wave σT_s⁴ solved exactly. The atmosphere already
//! took H⁰ and E⁰ during its step; the differences (H − H⁰, E − E⁰) are
//! returned as a correction for it to apply in its next step, so the
//! energy and water exchanged balance exactly on both sides
//! ([`SurfaceExchange::correction`]).
//!
//! Model card: `docs/models/surface-energy-balance.md`.

use std::sync::OnceLock;
use worldsim_constants::exact;
use worldsim_thermo::humid_air::{
    latent_heat_sublimation_si, latent_heat_vaporization_si, molar_mass_ratio,
    saturation_specific_humidity_si,
};

use worldsim_thermo::iapws95::{MOLAR_MASS as WATER_MOLAR_MASS, TRIPLE_POINT_TEMPERATURE, WATER};
use worldsim_thermo::ice::{ice_ih, TRIPLE_POINT_PRESSURE as ICE_TRIPLE_POINT_PRESSURE};
use worldsim_thermo::seawater::{
    freezing_temperature_si, roquet, saline_part_si, temperature_from_conservative_si, CP0,
    STANDARD_PRESSURE,
};
use worldsim_thermo::ThermoError;
use worldsim_units::prelude::*;
use worldsim_units::si::{
    available_energy::joule_per_kilogram, pressure::pascal, thermodynamic_temperature::kelvin,
};

use crate::conduction::{ConductionLine, ConductionMaterial, StepBoundary};
use crate::snow::{AirState, SnowPack, Substrate};

/// What the atmosphere gives one surface column for one step. Fluxes are
/// positive upward (from the surface into the air), radiation positive
/// downward, all as means over the step.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SurfaceForcing {
    /// Surface pressure p_s, Pa.
    pub pressure: f64,
    /// Downward broadband short-wave flux at the surface, W m⁻².
    pub shortwave_down: f64,
    /// Downward long-wave flux at the surface, W m⁻².
    pub longwave_down: f64,
    /// Sensible heat flux H⁰ the atmosphere took at the skin state it was
    /// given, W m⁻² (upward positive).
    pub sensible: f64,
    /// Water-vapour flux E⁰ the atmosphere took, kg m⁻² s⁻¹ (upward
    /// positive: evaporation).
    pub evaporation: f64,
    /// ∂H/∂T_s with the transfer coefficients frozen, W m⁻² K⁻¹.
    pub dsensible_dts: f64,
    /// ∂E/∂q_s with the transfer coefficients frozen, kg m⁻² s⁻¹.
    pub devaporation_dqs: f64,
    /// Rain reaching the surface, kg m⁻² s⁻¹.
    pub rain: f64,
    /// Snow reaching the surface, kg m⁻² s⁻¹.
    pub snow: f64,
    /// Air temperature at the lowest atmosphere level, K (sets the
    /// density of new snow).
    pub air_temperature: f64,
    /// Wind speed at the lowest atmosphere level, m/s.
    pub wind_speed: f64,
}

/// What a surface column shows the atmosphere before its step.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SurfaceView {
    /// Skin temperature T_s, K.
    pub t_skin: f64,
    /// Specific humidity of air in equilibrium with the surface, q_s, kg/kg.
    pub q_surface: f64,
    /// ∂q_s/∂T_s, K⁻¹.
    pub dqs_dts: f64,
    /// Broadband short-wave albedo α.
    pub albedo: f64,
    /// Broadband long-wave emissivity ε.
    pub emissivity: f64,
}

/// What a surface step did. Fluxes are step means, positive upward.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SurfaceExchange {
    /// New skin temperature, K.
    pub t_skin: f64,
    /// Sensible heat flux with the implicit correction, W m⁻².
    pub sensible: f64,
    /// Water-vapour flux with the implicit correction, kg m⁻² s⁻¹.
    pub evaporation: f64,
    /// Latent heat flux L E, W m⁻² (L of vaporisation above the triple
    /// point, of sublimation below it, at the old skin temperature).
    pub latent: f64,
    /// Upward long-wave flux ε σ T_s⁴ + (1 − ε) LW↓, W m⁻².
    pub longwave_up: f64,
    /// Absorbed short-wave (1 − α) SW↓, W m⁻².
    pub shortwave_absorbed: f64,
    /// Heat taken from the surface to melt snowfall, L_f × snow, W m⁻²
    /// (ocean only; land does not use precipitation yet).
    pub snowmelt: f64,
    /// Heat taken up by the body under the skin (soil or slab), W m⁻².
    pub storage: f64,
    /// (H − H⁰, E − E⁰): what the atmosphere must still take, in W m⁻² and
    /// kg m⁻² s⁻¹ over one step, so that its totals match.
    pub correction: [f64; 2],
}

/// Error of a surface step.
#[derive(Debug, Clone, PartialEq)]
pub enum SurfaceError {
    /// The skin energy balance did not converge.
    NoConvergence,
    /// The state left the range of a thermodynamic model.
    Thermo(ThermoError),
    /// The slab ocean cooled to its freezing point; sea ice is not modelled.
    Freezing {
        /// Freezing in-situ temperature, K.
        freezing: f64,
        /// Temperature the slab would have reached, K.
        temperature: f64,
    },
}

impl std::fmt::Display for SurfaceError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            SurfaceError::NoConvergence => write!(f, "surface energy balance did not converge"),
            SurfaceError::Thermo(e) => write!(f, "surface thermodynamics: {e}"),
            SurfaceError::Freezing {
                freezing,
                temperature,
            } => write!(
                f,
                "slab ocean reached {temperature} K, below freezing at {freezing} K (no sea ice yet)"
            ),
        }
    }
}

impl std::error::Error for SurfaceError {}

impl From<ThermoError> for SurfaceError {
    fn from(e: ThermoError) -> Self {
        SurfaceError::Thermo(e)
    }
}

/// Latent heat (J/kg) of the water flux at a surface at `t`: vaporisation
/// above the triple point, sublimation below.
pub fn latent_heat(t: f64) -> f64 {
    if t >= TRIPLE_POINT_TEMPERATURE {
        latent_heat_vaporization_si(t)
    } else {
        latent_heat_sublimation_si(t)
    }
}

/// Latent heat of fusion at the triple point, h_liquid − h_ice (J/kg):
/// saturated liquid from IAPWS-95 and ice Ih from IAPWS-06 at the triple
/// point (the two formulations share their reference state).
pub fn latent_heat_fusion_triple_point() -> f64 {
    static LF: OnceLock<f64> = OnceLock::new();
    *LF.get_or_init(|| {
        let t = ThermodynamicTemperature::new::<kelvin>(TRIPLE_POINT_TEMPERATURE);
        let p = Pressure::new::<pascal>(ICE_TRIPLE_POINT_PRESSURE);
        let h_ice = ice_ih(t, p)
            .expect("triple point is in IAPWS-06")
            .enthalpy();
        let h_liq = WATER
            .saturation_at_temperature(t)
            .expect("triple point is on the IAPWS-95 saturation curve")
            .liquid
            .enthalpy();
        (h_liq - h_ice).get::<joule_per_kilogram>()
    })
}

/// Saturation specific humidity over pure water (liquid above the triple
/// point, ice below) at `t` K and `p` Pa, enhancement factor included,
/// and its temperature derivative (central difference, 1 mK).
pub fn saturation_humidity(t: f64, p: f64) -> (f64, f64) {
    let q = |t: f64| saturation_specific_humidity_si(t, p, t < TRIPLE_POINT_TEMPERATURE);
    let h = 1e-3;
    (q(t), (q(t + h) - q(t - h)) / (2.0 * h))
}

/// Activity of water in seawater, a_W = exp[(μ_W(S_A) − μ_W(0))/(R_W T)]
/// with μ_W = g − S_A ∂g/∂S_A from the TEOS-10 Gibbs function and
/// R_W = R/M_W: the ratio of the vapour pressure over seawater to that over
/// pure water at the same T and p (ideal vapour). Only the saline part of
/// g contributes: μ_W(S_A) − μ_W(0) = g^S − S_A g^S_S.
pub fn seawater_water_activity(sa: f64, t: f64, p: f64) -> f64 {
    if sa == 0.0 {
        return 1.0;
    }
    let gs = saline_part_si(sa, t, p);
    let r_w = exact::molar_gas_constant() / WATER_MOLAR_MASS;
    ((gs.g - sa * gs.g_s) / (r_w * t)).exp()
}

/// Specific humidity of air in equilibrium with seawater of absolute
/// salinity `sa` at `t` K under air at `p` Pa: q = ε e/(p − (1 − ε) e) with
/// e = a_W f e_s, and its temperature derivative.
pub fn seawater_saturation_humidity(sa: f64, t: f64, p: f64) -> (f64, f64) {
    let q = |t: f64| {
        let qs = saturation_specific_humidity_si(t, p, false);
        // Invert q_s = ε e/(p − (1 − ε) e) for e = f e_s, scale by a_W.
        let eps = molar_mass_ratio();
        let e = qs * p / (eps + (1.0 - eps) * qs);
        let e = e * seawater_water_activity(sa, t, STANDARD_PRESSURE);
        eps * e / (p - (1.0 - eps) * e)
    };
    let h = 1e-3;
    (q(t), (q(t + h) - q(t - h)) / (2.0 * h))
}

/// Solves f(x) = 0 for a strictly decreasing f by Newton with bisection
/// safeguard in [x0 − 200, x0 + 200], to a step of a few ulps of `scale`
/// (or of x, whichever is larger).
fn solve_decreasing(
    f: impl Fn(f64) -> (f64, f64),
    t0: f64,
    scale: f64,
) -> Result<f64, SurfaceError> {
    let (mut lo, mut hi) = (t0 - 200.0, t0 + 200.0);
    let mut t = t0;
    for _ in 0..200 {
        let (r, dr) = f(t);
        if r == 0.0 {
            return Ok(t);
        }
        if r > 0.0 {
            lo = t;
        } else {
            hi = t;
        }
        let mut next = t - r / dr;
        if !(next > lo && next < hi) || dr >= 0.0 {
            next = 0.5 * (lo + hi);
        }
        if (next - t).abs() <= 4.0 * f64::EPSILON * t.abs().max(scale) {
            return Ok(next);
        }
        t = next;
    }
    Err(SurfaceError::NoConvergence)
}

/// One layer of soil: material, thickness (m) and number of cells.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SoilLayer {
    /// Thermal properties.
    pub material: ConductionMaterial,
    /// Thickness, m.
    pub thickness: f64,
    /// Finite-volume cells in the layer.
    pub cells: usize,
}

/// A land surface: a massless skin on a column of soil, insulated (or at
/// a fixed heat flux) at the bottom.
#[derive(Debug, Clone, PartialEq)]
pub struct LandColumn {
    line: ConductionLine,
    /// Cell-centre depths, m.
    depth: Vec<f64>,
    t: Vec<f64>,
    t_skin: f64,
    /// Broadband albedo.
    pub albedo: f64,
    /// Long-wave emissivity.
    pub emissivity: f64,
    /// Ratio of the surface humidity's departure from 0 to saturation:
    /// q_s = β q_sat(T_s); 1 for a wet surface, 0 for a dry one.
    pub wetness: f64,
    /// Heat flux into the column through its bottom, W m⁻² (geothermal).
    pub bottom_flux: f64,
    /// Snow lying on the soil.
    pub snow: SnowPack,
    /// Water handed to the ground (rain on bare soil and snowpack runoff,
    /// less evaporation from bare soil), kg m⁻²: a running total until
    /// soil water is modelled.
    ground_water: f64,
}

impl LandColumn {
    /// A column of `layers` from the surface down, every cell starting at
    /// `t0(depth)` K and the skin at `t0(0)`.
    pub fn new(
        layers: &[SoilLayer],
        t0: impl Fn(f64) -> f64,
        albedo: f64,
        emissivity: f64,
        wetness: f64,
    ) -> Self {
        assert!(!layers.is_empty());
        assert!((0.0..=1.0).contains(&albedo) && (0.0..=1.0).contains(&emissivity));
        assert!((0.0..=1.0).contains(&wetness));
        let mut line: Option<ConductionLine> = None;
        let mut depth = Vec::new();
        let mut top = 0.0;
        for l in layers {
            let piece = ConductionLine::uniform(l.material, l.thickness, l.cells);
            let dz = l.thickness / l.cells as f64;
            depth.extend((0..l.cells).map(|i| top + (i as f64 + 0.5) * dz));
            top += l.thickness;
            line = Some(match line {
                None => piece,
                Some(prev) => prev.join(&piece),
            });
        }
        let t = depth.iter().map(|&z| t0(z)).collect();
        Self {
            line: line.unwrap(),
            depth,
            t,
            t_skin: t0(0.0),
            albedo,
            emissivity,
            wetness,
            bottom_flux: 0.0,
            snow: SnowPack::new(),
            ground_water: 0.0,
        }
    }

    /// Water held by the column, snow and ground together, kg m⁻².
    pub fn water(&self) -> f64 {
        self.snow.mass() + self.ground_water
    }

    /// Water handed to the ground, kg m⁻² (see the field).
    pub fn ground_water(&self) -> f64 {
        self.ground_water
    }

    /// Cell-centre depths, m.
    pub fn depths(&self) -> &[f64] {
        &self.depth
    }

    /// Cell temperatures, K.
    pub fn temperatures(&self) -> &[f64] {
        &self.t
    }

    /// Skin temperature, K.
    pub fn t_skin(&self) -> f64 {
        self.t_skin
    }

    /// Heat content of the soil Σ Cᵢ Tᵢ, J m⁻² (the skin holds none).
    pub fn heat_content(&self) -> f64 {
        self.line.heat_content(&self.t)
    }

    /// What the atmosphere needs before its step, under air at `p` Pa.
    pub fn view(&self, p: f64) -> SurfaceView {
        if let Some(albedo) = self.snow.albedo() {
            let (q, dq) = self.snow.surface_humidity(p);
            return SurfaceView {
                t_skin: self.snow.t_skin(),
                q_surface: q,
                dqs_dts: dq,
                albedo,
                emissivity: self.snow.emissivity,
            };
        }
        let (q, dq) = saturation_humidity(self.t_skin, p);
        SurfaceView {
            t_skin: self.t_skin,
            q_surface: self.wetness * q,
            dqs_dts: self.wetness * dq,
            albedo: self.albedo,
            emissivity: self.emissivity,
        }
    }

    /// Advances skin and soil by `dt` s, backward Euler: the skin balance
    /// and the soil are solved together at the end of the step.
    pub fn step(&mut self, dt: f64, f: &SurfaceForcing) -> Result<SurfaceExchange, SurfaceError> {
        if !self.snow.is_empty() || f.snow > 0.0 {
            return self.step_snow(dt, f);
        }
        let sigma = exact::stefan_boltzmann();
        let ts0 = self.t_skin;
        let view = self.view(f.pressure);
        let lat = latent_heat(ts0);
        let de_dts = f.devaporation_dqs * view.dqs_dts;
        let bottom = StepBoundary::Flux(self.bottom_flux);
        // The heat entering the soil is affine in the skin temperature
        // (the soil step is linear): G(T) = g0 + g1 T, from two solves.
        let into_soil = |ts: f64| {
            let (_, top, _) = self.line.step(
                &self.t,
                dt,
                1.0,
                StepBoundary::Temperature { start: ts, end: ts },
                bottom,
            );
            top.heat / dt
        };
        let g1 = into_soil(ts0 + 1.0) - into_soil(ts0);
        let sw = (1.0 - self.albedo) * f.shortwave_down;
        let eps = self.emissivity;
        // Newton on the skin balance with G linearised about the current
        // iterate; re-linearising removes the round-off of the affine fit.
        let mut ts = ts0;
        for _ in 0..4 {
            let (ta, ga) = (ts, into_soil(ts));
            let balance = |ts: f64| {
                let dts = ts - ts0;
                let r = sw + eps * (f.longwave_down - sigma * ts.powi(4))
                    - (f.sensible + f.dsensible_dts * dts)
                    - lat * (f.evaporation + de_dts * dts)
                    - (ga + g1 * (ts - ta));
                let dr = -4.0 * eps * sigma * ts.powi(3) - f.dsensible_dts - lat * de_dts - g1;
                (r, dr)
            };
            ts = solve_decreasing(balance, ts, 0.0)?;
            if ts == ta {
                break;
            }
        }
        let (new, top, bot) = self.line.step(
            &self.t,
            dt,
            1.0,
            StepBoundary::Temperature { start: ts, end: ts },
            bottom,
        );
        let storage = (top.heat + bot.heat) / dt;
        self.t = new;
        self.t_skin = ts;
        let dts = ts - ts0;
        let h = f.sensible + f.dsensible_dts * dts;
        let e = f.evaporation + de_dts * dts;
        self.ground_water += dt * (f.rain - e);
        Ok(SurfaceExchange {
            t_skin: ts,
            sensible: h,
            evaporation: e,
            latent: lat * e,
            longwave_up: eps * sigma * ts.powi(4) + (1.0 - eps) * f.longwave_down,
            shortwave_absorbed: sw,
            snowmelt: 0.0,
            storage,
            correction: [h - f.sensible, e - f.evaporation],
        })
    }

    /// A step with snow on the ground (or falling): the snowpack, its skin
    /// and the soil are solved together. The soil is linear, so the heat it
    /// takes is affine in its top temperature, G(T) = g₀ + g₁T; the pack
    /// is solved with that closure, re-linearised about the interface
    /// temperature until it settles, then the soil is stepped with it.
    fn step_snow(&mut self, dt: f64, f: &SurfaceForcing) -> Result<SurfaceExchange, SurfaceError> {
        if self.snow.is_empty() {
            self.snow.set_t_skin(
                self.t_skin
                    .min(freezing_temperature_si(0.0, STANDARD_PRESSURE)?),
            );
        }
        let air = AirState {
            temperature: f.air_temperature,
            wind_speed: f.wind_speed,
        };
        let bottom = StepBoundary::Flux(self.bottom_flux);
        let into_soil = |t: f64| {
            let (_, top, _) = self.line.step(
                &self.t,
                dt,
                1.0,
                StepBoundary::Temperature { start: t, end: t },
                bottom,
            );
            top.heat / dt
        };
        let mut guess = self.t[0];
        let mut result = None;
        for _ in 0..6 {
            let ga = into_soil(guess);
            let g1 = into_soil(guess + 1.0) - ga;
            let g0 = ga - g1 * guess;
            let mut trial = self.snow.clone();
            let out = trial.step(dt, f, air, Substrate::Affine { g0, g1 })?;
            let done = (out.interface_temperature - guess).abs() < 1e-9;
            guess = out.interface_temperature;
            result = Some((trial, out));
            if done {
                break;
            }
        }
        let (pack, out) = result.expect("at least one iteration");
        let e_snow0 = self.snow.enthalpy();
        self.snow = pack;
        let t_i = out.interface_temperature;
        let (new, top, bot) = self.line.step(
            &self.t,
            dt,
            1.0,
            StepBoundary::Temperature {
                start: t_i,
                end: t_i,
            },
            bottom,
        );
        self.t = new;
        self.t_skin = out.t_skin;
        self.ground_water += out.runoff - out.unmet_evaporation;
        // Heat taken up below the skin (snow and soil), less what came or
        // went with mass.
        let storage = (self.snow.enthalpy() - e_snow0 - out.carried + top.heat + bot.heat) / dt;
        Ok(SurfaceExchange {
            t_skin: out.t_skin,
            sensible: out.sensible,
            evaporation: out.evaporation,
            latent: out.latent,
            longwave_up: out.longwave_up,
            shortwave_absorbed: out.shortwave_absorbed,
            snowmelt: 0.0,
            storage,
            correction: [out.sensible - f.sensible, out.evaporation - f.evaporation],
        })
    }
}

/// An ocean mixed layer of fixed depth, well mixed: a column of seawater
/// with Conservative Temperature Θ and Absolute Salinity S_A, whose
/// surface temperature is its in-situ temperature at the sea surface.
#[derive(Debug, Clone, PartialEq)]
pub struct SlabOcean {
    /// Mass per unit area, kg m⁻².
    mass: f64,
    /// Salt per unit area, kg m⁻².
    salt: f64,
    /// Conservative Temperature, K.
    ct: f64,
    /// Broadband albedo.
    pub albedo: f64,
    /// Long-wave emissivity.
    pub emissivity: f64,
    /// Heat flux into the slab from below or by ocean heat transport
    /// convergence (the "Q flux"), W m⁻².
    pub q_flux: f64,
}

impl SlabOcean {
    /// A mixed layer `depth` m deep of seawater with Absolute Salinity `sa`
    /// (kg/kg) and Conservative Temperature `ct` (K); its mass is fixed by
    /// the TEOS-10 density at the surface.
    pub fn new(depth: f64, sa: f64, ct: f64, albedo: f64, emissivity: f64) -> Self {
        let rho = roquet::density_si(sa, ct, STANDARD_PRESSURE);
        let mass = rho * depth;
        Self {
            mass,
            salt: sa * mass,
            ct,
            albedo,
            emissivity,
            q_flux: 0.0,
        }
    }

    /// Mass per unit area, kg m⁻².
    pub fn mass(&self) -> f64 {
        self.mass
    }

    /// Salt per unit area, kg m⁻².
    pub fn salt(&self) -> f64 {
        self.salt
    }

    /// Absolute Salinity, kg/kg.
    pub fn absolute_salinity(&self) -> f64 {
        self.salt / self.mass
    }

    /// Conservative Temperature, K.
    pub fn conservative_temperature(&self) -> f64 {
        self.ct
    }

    /// Potential enthalpy per unit area M c_p0 (Θ − 273.15 K), J m⁻²: the
    /// heat content TEOS-10 conserves.
    pub fn heat_content(&self) -> f64 {
        self.mass * CP0 * (self.ct - 273.15)
    }

    /// Sea-surface (in-situ) temperature, K.
    pub fn surface_temperature(&self) -> Result<f64, SurfaceError> {
        Ok(temperature_from_conservative_si(
            self.absolute_salinity(),
            self.ct,
            STANDARD_PRESSURE,
        )?)
    }

    /// What the atmosphere needs before its step, under air at `p` Pa.
    pub fn view(&self, p: f64) -> Result<SurfaceView, SurfaceError> {
        let t = self.surface_temperature()?;
        let (q, dq) = seawater_saturation_humidity(self.absolute_salinity(), t, p);
        Ok(SurfaceView {
            t_skin: t,
            q_surface: q,
            dqs_dts: dq,
            albedo: self.albedo,
            emissivity: self.emissivity,
        })
    }

    /// Advances the slab by `dt` s, backward Euler in Θ. Fresh water
    /// (rain + snow − E) changes the mass and dilutes the salt, and is
    /// taken to arrive or leave at the slab's own Θ, so it carries no
    /// sensible heat of its own; snow first melts, taking L_f per kg:
    /// M¹ c_p0 (Θ¹ − Θ⁰) = Δt × (net surface heat flux − L_f snow + Q).
    pub fn step(&mut self, dt: f64, f: &SurfaceForcing) -> Result<SurfaceExchange, SurfaceError> {
        let sigma = exact::stefan_boltzmann();
        let sa = self.absolute_salinity();
        let ts0 = self.surface_temperature()?;
        let view = self.view(f.pressure)?;
        let lat = latent_heat(ts0);
        let de_dts = f.devaporation_dqs * view.dqs_dts;
        let sw = (1.0 - self.albedo) * f.shortwave_down;
        let eps = self.emissivity;
        // Snow falling on open water melts (at the triple point).
        let melt = latent_heat_fusion_triple_point() * f.snow;
        // The new mass uses the corrected evaporation, which depends on the
        // new temperature: iterate the (weak) coupling to a fixed point.
        let t_of = |ct: f64| temperature_from_conservative_si(sa, ct, STANDARD_PRESSURE);
        // dT/dΘ at the surface (≈ 1), from a 1 mK difference.
        let dt_dct = (t_of(self.ct + 1e-3)? - t_of(self.ct - 1e-3)?) / 2e-3;
        // Unknown: the increment δ = Θ¹ − Θ⁰, so the stored heat
        // M¹ c_p0 δ is computed without cancellation.
        let ct0 = self.ct;
        let mut mass1 = self.mass;
        let mut d = 0.0;
        for _ in 0..50 {
            let m = mass1;
            let balance = |d: f64| {
                let ts = t_of(ct0 + d).unwrap_or(ts0 + dt_dct * d);
                let dts = ts - ts0;
                let r = sw + eps * (f.longwave_down - sigma * ts.powi(4))
                    - (f.sensible + f.dsensible_dts * dts)
                    - lat * (f.evaporation + de_dts * dts)
                    + self.q_flux
                    - melt
                    - m * CP0 * d / dt;
                let dr = (-4.0 * eps * sigma * ts.powi(3) - f.dsensible_dts - lat * de_dts)
                    * dt_dct
                    - m * CP0 / dt;
                (r, dr)
            };
            let next = solve_decreasing(balance, d, 1e-300)?;
            let ts = t_of(ct0 + next)?;
            let e = f.evaporation + de_dts * (ts - ts0);
            let m_next = self.mass + dt * (f.rain + f.snow - e);
            let done = (m_next - mass1).abs() <= 4.0 * f64::EPSILON * mass1
                && (next - d).abs() <= 4.0 * f64::EPSILON * next.abs();
            d = next;
            mass1 = m_next;
            if done {
                break;
            }
        }
        let ct1 = ct0 + d;
        let ts = t_of(ct1)?;
        let sa1 = self.salt / mass1;
        let t_freeze = freezing_temperature_si(sa1, STANDARD_PRESSURE)?;
        if ts < t_freeze {
            return Err(SurfaceError::Freezing {
                freezing: t_freeze,
                temperature: ts,
            });
        }
        let dts = ts - ts0;
        let h = f.sensible + f.dsensible_dts * dts;
        let e = f.evaporation + de_dts * dts;
        let storage = mass1 * CP0 * d / dt;
        self.ct = ct1;
        self.mass = mass1;
        Ok(SurfaceExchange {
            t_skin: ts,
            sensible: h,
            evaporation: e,
            latent: lat * e,
            longwave_up: eps * sigma * ts.powi(4) + (1.0 - eps) * f.longwave_down,
            shortwave_absorbed: sw,
            snowmelt: melt,
            storage,
            correction: [h - f.sensible, e - f.evaporation],
        })
    }
}
