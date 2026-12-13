//! A layered snowpack: heat conduction, melt and refreezing, liquid water
//! retention and percolation, settling under its own weight, penetration
//! of sunlight, and wet-snow grain growth that darkens it.
//!
//! ## State
//!
//! Layers, top first, each with mass μ (ice + liquid, kg m⁻²), enthalpy
//! μh (J m⁻²), thickness D (m) and optical diameter d_opt (m, the diameter
//! of ice spheres with the same specific surface area). Temperature and
//! liquid fraction follow from h by the water–ice equilibrium (IAPWS-06
//! ice, IAPWS-09 water), as in sea ice, so melting and refreezing need no
//! separate bookkeeping. Bulk density ρ = μ/D.
//!
//! ## Processes (model card `docs/models/snow.md`)
//!
//! - Fresh snow density, Crocus (Vionnet et al. 2012, GMD 5, 773, eq. 1,
//!   after Pahaut 1976): ρ_new = max(50, 109 + 6 (T_a − T_fus) + 26 U^½)
//!   kg m⁻³; fresh d_opt = 10⁻⁴ m.
//! - Effective thermal conductivity, Sturm et al. (1997, J. Glaciol. 43,
//!   26, eq. 4): k = 0.138 − 1.01ρ + 3.233ρ² (0.156 ≤ ρ ≤ 0.6 g cm⁻³),
//!   k = 0.023 + 0.234ρ below.
//! - Settling, Crocus eqs. 5–8: dD/D = −σ/η dt, σ the weight of the snow
//!   above (half the layer's own), η = f₁ η₀ (ρ/c_η) exp[a_η (T_fus − T) +
//!   b_η ρ], f₁ = 1/(1 + 60 W_liq/(ρ_w D)). At fixed σ, T and f₁ this
//!   integrates in closed form, dρ/dt = K e^(−b_η ρ):
//!   ρ(t + Δt) = ln(e^(b_η ρ) + b_η K Δt)/b_η, which is what each step does.
//! - Liquid water: each layer holds at most 5 % of its pore volume,
//!   W_max = 0.05 ρ_w D (1 − ρ/ρ_i) (Crocus eq. 19); the excess drains to
//!   the layer below, where it refreezes if that layer is cold, and leaves
//!   the bottom as runoff.
//! - Short-wave: three bands (0.3–0.8, 0.8–1.5, 1.5–2.8 µm, weights 0.71,
//!   0.21, 0.08), albedo of each from the surface d_opt and exponential
//!   absorption with depth, β = 0.00192 ρ/√d_opt and 0.01098 ρ/√d_opt m⁻¹
//!   (floors 40 and 100), the third band absorbed at the surface (Crocus
//!   eq. 14 and Table 4, clean snow: no impurity term). What passes the
//!   bottom heats the ground.
//! - Wet-snow grain growth, Brun (1989): dv/dt = v₀′ + v₁′ θ³ for liquid
//!   mass content θ (%) > 0, v = π d_opt³/6, v₀′ = 1.28 × 10⁻¹⁷ m³ s⁻¹,
//!   v₁′ = 4.22 × 10⁻¹⁹ m³ s⁻¹.
//!
//! Heat conduction and the surface skin are solved implicitly together
//! with the ground underneath ([`Substrate`]), by the solver shared with
//! sea ice. Every transfer of mass carries its own specific enthalpy, so
//! the energy and water budgets close exactly.

use worldsim_constants::{exact, typed};
use worldsim_thermo::sea_ice::bulk_enthalpy_si;
use worldsim_thermo::seawater::{freezing_temperature_si, water_part_si, STANDARD_PRESSURE};
use worldsim_units::si::acceleration::meter_per_second_squared;

use crate::enthalpy_column::{self, cell_state, BottomFlux};
use crate::sea_ice::{ice_density, ice_enthalpy};
use crate::surface::{latent_heat, saturation_humidity, SurfaceError, SurfaceForcing};

const P0: f64 = STANDARD_PRESSURE;

/// T_fus of the Crocus parameterisations, K.
const T_FUS: f64 = 273.15;
/// Minimum fresh snow density, kg m⁻³ (Crocus).
pub const MIN_FRESH_DENSITY: f64 = 50.0;
/// Optical diameter of fresh snow, m (Crocus default; Carmagnola et al.
/// 2014).
pub const FRESH_OPTICAL_DIAMETER: f64 = 1e-4;
/// Crocus viscosity constants (Vionnet et al. 2012, eq. 7).
const ETA0: f64 = 7.62237e6;
const A_ETA: f64 = 0.1;
const B_ETA: f64 = 0.023;
const C_ETA: f64 = 250.0;
/// Fraction of pore volume that holds liquid water (Crocus eq. 19).
const HOLDING: f64 = 0.05;
/// Solar band weights (Crocus §3.6).
pub const BAND_WEIGHTS: [f64; 3] = [0.71, 0.21, 0.08];
/// Brun (1989) wet-snow grain growth, m³ s⁻¹ and m³ s⁻¹ %⁻³.
const V0: f64 = 1.28e-17;
const V1: f64 = 4.22e-19;
/// A pack lighter than this (kg m⁻²) is handed to the ground; a fall
/// lighter than this on bare ground or ice does not start one.
pub const MIN_PACK: f64 = 1e-3;

/// Density of fresh snow (kg m⁻³) falling through air at `t_air` K with
/// wind speed `wind` m/s (Crocus eq. 1, Pahaut 1976).
pub fn fresh_snow_density(t_air: f64, wind: f64) -> f64 {
    (109.0 + 6.0 * (t_air - T_FUS) + 26.0 * wind.max(0.0).sqrt()).max(MIN_FRESH_DENSITY)
}

/// Effective thermal conductivity of snow of density `rho` kg m⁻³,
/// W m⁻¹ K⁻¹ (Sturm et al. 1997, eq. 4; fitted for ρ ≤ 600 kg m⁻³ and
/// extrapolated above).
pub fn sturm_conductivity(rho: f64) -> f64 {
    let r = rho * 1e-3;
    if r < 0.156 {
        0.023 + 0.234 * r
    } else {
        0.138 - 1.01 * r + 3.233 * r * r
    }
}

/// Albedo of clean snow in the three Crocus bands for optical diameter
/// `d` m (Vionnet et al. 2012, Table 4, without the age term).
pub fn band_albedos(d: f64) -> [f64; 3] {
    let s = d.sqrt();
    let d0 = d.min(0.0023);
    [
        (0.96 - 1.58 * s).clamp(0.6, 0.92),
        (0.9 - 15.4 * s).max(0.3),
        346.3 * d0 - 32.31 * d0.sqrt() + 0.88,
    ]
}

/// Broadband albedo: the band albedos weighted by [`BAND_WEIGHTS`].
pub fn broadband_albedo(d: f64) -> f64 {
    let a = band_albedos(d);
    (0..3).map(|k| BAND_WEIGHTS[k] * a[k]).sum()
}

/// Absorption coefficients (m⁻¹) of the three bands in snow of density
/// `rho` kg m⁻³ and optical diameter `d` m; the third band is absorbed at
/// the surface (infinite).
pub fn extinction(rho: f64, d: f64) -> [f64; 3] {
    let s = d.sqrt();
    [
        (0.00192 * rho / s).max(40.0),
        (0.01098 * rho / s).max(100.0),
        f64::INFINITY,
    ]
}

/// Compactive viscosity η (Pa s) of snow at `t` K, bulk density `rho`
/// kg m⁻³, with liquid volume fraction `liquid` (Crocus eqs. 7–8; the
/// grain-type factor f₂ is 1: grain shape is not modelled).
pub fn viscosity(t: f64, rho: f64, liquid: f64) -> f64 {
    let f1 = 1.0 / (1.0 + 60.0 * liquid);
    f1 * ETA0 * (rho / C_ETA) * (A_ETA * (T_FUS - t) + B_ETA * rho).exp()
}

/// Bulk density after settling for `dt` s under stress `sigma` Pa at
/// fixed `t` and liquid volume fraction (exact integral of eq. 5 with
/// eq. 7).
pub fn settle(rho: f64, sigma: f64, t: f64, liquid: f64, dt: f64) -> f64 {
    let f1 = 1.0 / (1.0 + 60.0 * liquid);
    let k = sigma * C_ETA / (f1 * ETA0) * (-A_ETA * (T_FUS - t)).exp();
    // ln(e^{bρ} + b K Δt)/b, written to avoid overflow.
    rho + (1.0 + B_ETA * k * dt * (-B_ETA * rho).exp()).ln() / B_ETA
}

/// Optical diameter (m) after `dt` s of wet-snow growth from `d` at
/// liquid mass content `theta` % (Brun 1989: dv/dt = v₀′ + v₁′θ³ with
/// v = πd³/6, for θ > 0).
pub fn wet_grain_growth(d: f64, theta: f64, dt: f64) -> f64 {
    if theta <= 0.0 {
        return d;
    }
    let pi = std::f64::consts::PI;
    let v = pi / 6.0 * d.powi(3) + dt * (V0 + V1 * theta.powi(3));
    (6.0 * v / pi).cbrt()
}

/// How the snow conducts heat.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum SnowConductivity {
    /// Sturm et al. (1997) regression on density.
    Sturm1997,
    /// A constant conductivity (W m⁻¹ K⁻¹), for verification.
    Constant(f64),
}

/// The ground under the snow: the heat it takes through its top (W m⁻²,
/// downward) as a function of the temperature T_i of its top surface.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Substrate {
    /// Takes no heat (short-wave that reaches it is returned to the snow).
    Insulated,
    /// Held at a temperature, K.
    Temperature(f64),
    /// Takes g₀ + g₁ T_i (a linear conducting body, such as soil).
    Affine {
        /// W m⁻².
        g0: f64,
        /// W m⁻² K⁻¹.
        g1: f64,
    },
}

/// Air just above the snow, for the density of new snow.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AirState {
    /// Temperature, K.
    pub temperature: f64,
    /// Wind speed, m/s.
    pub wind_speed: f64,
}

/// What a snowpack step did. Fluxes are step means, upward positive for
/// turbulent fluxes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SnowStep {
    /// New skin temperature, K.
    pub t_skin: f64,
    /// Sensible heat flux, W m⁻².
    pub sensible: f64,
    /// Water-vapour flux, kg m⁻² s⁻¹.
    pub evaporation: f64,
    /// L E, W m⁻².
    pub latent: f64,
    /// Upward long-wave, W m⁻².
    pub longwave_up: f64,
    /// Short-wave absorbed by snow and ground together, W m⁻².
    pub shortwave_absorbed: f64,
    /// Heat into the ground through its top (conduction and transmitted
    /// short-wave), W m⁻².
    pub into_ground: f64,
    /// Temperature at the snow–ground interface, K.
    pub interface_temperature: f64,
    /// Water that left the bottom of the pack, kg m⁻² (over the step).
    pub runoff: f64,
    /// Enthalpy of that water, J m⁻².
    pub runoff_enthalpy: f64,
    /// Evaporation the pack could not supply (it ran out), kg m⁻².
    pub unmet_evaporation: f64,
    /// Enthalpy brought by precipitation and deposition minus that taken
    /// by sublimation and runoff, J m⁻².
    pub carried: f64,
}

/// A snow step set up for the conduction solve.
#[derive(Debug, Clone)]
pub(crate) struct SnowBegin {
    pub mass: Vec<f64>,
    pub old: Vec<f64>,
    pub half: Vec<f64>,
    pub source: Vec<f64>,
    /// Short-wave passing the bottom of the pack, W m⁻².
    pub through: f64,
    sw_absorbed: f64,
    carried: f64,
    ice_before: Vec<f64>,
    pub ts0: f64,
    lat: f64,
    de_dts: f64,
    eps: f64,
}

impl SnowBegin {
    /// Net flux into the skin at `ts` (no short-wave: it is absorbed in
    /// the layers) and its derivative.
    pub(crate) fn skin(&self, f: &SurfaceForcing, ts: f64) -> (f64, f64) {
        let sigma = exact::stefan_boltzmann();
        let dts = ts - self.ts0;
        let r = self.eps * (f.longwave_down - sigma * ts.powi(4))
            - (f.sensible + f.dsensible_dts * dts)
            - self.lat * (f.evaporation + self.de_dts * dts);
        let dr = -4.0 * self.eps * sigma * ts.powi(3) - f.dsensible_dts - self.lat * self.de_dts;
        (r, dr)
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
struct Layer {
    mass: f64,
    enthalpy: f64,
    thickness: f64,
    d_opt: f64,
}

/// A layered snowpack.
#[derive(Debug, Clone, PartialEq)]
pub struct SnowPack {
    layers: Vec<Layer>,
    t_skin: f64,
    /// Mass per layer the pack aims for, kg m⁻² (layers split above twice
    /// this and merge below a hundredth of it).
    pub layer_mass: f64,
    /// Conductivity model.
    pub conductivity: SnowConductivity,
    /// Whether the snow settles.
    pub compaction: bool,
    /// Whether grains grow (and the albedo falls) in wet snow.
    pub grain_growth: bool,
    /// Long-wave emissivity (Crocus takes 1).
    pub emissivity: f64,
}

impl Default for SnowPack {
    fn default() -> Self {
        Self::new()
    }
}

/// Liquid water and ice of a layer, its temperature and the volumes.
struct LayerState {
    t: f64,
    liquid_mass: f64,
    ice_mass: f64,
    rho_i: f64,
    rho_w: f64,
}

fn water_density(t: f64) -> f64 {
    1.0 / water_part_si(t, P0).g_p
}

fn melting_point() -> Result<f64, SurfaceError> {
    Ok(freezing_temperature_si(0.0, P0)?)
}

impl SnowPack {
    /// No snow.
    pub fn new() -> Self {
        Self {
            layers: Vec::new(),
            t_skin: T_FUS,
            layer_mass: 10.0,
            conductivity: SnowConductivity::Sturm1997,
            compaction: true,
            grain_growth: true,
            emissivity: 1.0,
        }
    }

    /// A pack of `layers` equal layers making `mass` kg m⁻² at density
    /// `rho` kg m⁻³, optical diameter `d_opt` m, the layer at mass depth m
    /// (centre, from the top) at `t(m)` K, below the melting point.
    pub fn uniform(
        mass: f64,
        layers: usize,
        rho: f64,
        d_opt: f64,
        t: impl Fn(f64) -> f64,
    ) -> Result<Self, SurfaceError> {
        assert!(mass > 0.0 && layers >= 1 && rho > 0.0);
        let mu = mass / layers as f64;
        let mut s = Self::new();
        s.layers = (0..layers)
            .map(|i| {
                let ti = t((i as f64 + 0.5) * mu);
                Ok(Layer {
                    mass: mu,
                    enthalpy: mu * ice_enthalpy(ti)?,
                    thickness: mu / rho,
                    d_opt,
                })
            })
            .collect::<Result<_, SurfaceError>>()?;
        s.layer_mass = mu;
        s.t_skin = t(0.0);
        Ok(s)
    }

    /// Removes all snow (the caller takes its mass and enthalpy).
    pub fn clear(&mut self) {
        self.layers.clear();
    }

    /// Whether there is any snow.
    pub fn is_empty(&self) -> bool {
        self.layers.is_empty()
    }

    /// Snow water equivalent, kg m⁻².
    pub fn mass(&self) -> f64 {
        self.layers.iter().map(|l| l.mass).sum()
    }

    /// Enthalpy, J m⁻².
    pub fn enthalpy(&self) -> f64 {
        self.layers.iter().map(|l| l.enthalpy).sum()
    }

    /// Depth, m.
    pub fn depth(&self) -> f64 {
        self.layers.iter().map(|l| l.thickness).sum()
    }

    /// Skin temperature, K.
    pub fn t_skin(&self) -> f64 {
        self.t_skin
    }

    /// Sets the skin temperature (for a pack that has just formed).
    pub fn set_t_skin(&mut self, t: f64) {
        self.t_skin = t;
    }

    /// Layer temperatures, K, top first.
    pub fn temperatures(&self) -> Result<Vec<f64>, SurfaceError> {
        self.layers
            .iter()
            .map(|l| Ok(cell_state(l.enthalpy / l.mass)?.t))
            .collect()
    }

    /// Layer bulk densities, kg m⁻³.
    pub fn densities(&self) -> Vec<f64> {
        self.layers.iter().map(|l| l.mass / l.thickness).collect()
    }

    /// Layer thicknesses, m.
    pub fn thicknesses(&self) -> Vec<f64> {
        self.layers.iter().map(|l| l.thickness).collect()
    }

    /// Layer masses, kg m⁻².
    pub fn masses(&self) -> Vec<f64> {
        self.layers.iter().map(|l| l.mass).collect()
    }

    /// Liquid water per layer, kg m⁻².
    pub fn liquid(&self) -> Result<Vec<f64>, SurfaceError> {
        self.layers
            .iter()
            .map(|l| Ok(l.mass * cell_state(l.enthalpy / l.mass)?.liquid))
            .collect()
    }

    /// Optical diameters, m.
    pub fn optical_diameters(&self) -> Vec<f64> {
        self.layers.iter().map(|l| l.d_opt).collect()
    }

    /// Broadband albedo of the surface (`None` without snow).
    pub fn albedo(&self) -> Option<f64> {
        self.layers.first().map(|l| broadband_albedo(l.d_opt))
    }

    /// Surface specific humidity (saturation over ice or water at the
    /// skin) and its derivative, under air at `p` Pa.
    pub fn surface_humidity(&self, p: f64) -> (f64, f64) {
        saturation_humidity(self.t_skin, p)
    }

    fn layer_state(l: &Layer) -> Result<LayerState, SurfaceError> {
        let s = cell_state(l.enthalpy / l.mass)?;
        let t_m = melting_point()?;
        Ok(LayerState {
            t: s.t,
            liquid_mass: s.liquid * l.mass,
            ice_mass: (1.0 - s.liquid) * l.mass,
            rho_i: ice_density(s.t.min(t_m))?,
            rho_w: water_density(s.t),
        })
    }

    /// Adds `mass` kg m⁻² of new snow at `t` K and density `rho`. It joins
    /// the top layer while that is lighter than the target, or when it is
    /// itself lighter than the hundredth of the target below which
    /// the pack's tidying merges layers (a layer of a few 10⁻⁴⁰ kg m⁻²
    /// would carry no meaningful temperature); otherwise it starts a new
    /// layer.
    pub fn add_snowfall(&mut self, mass: f64, t: f64, rho: f64) -> Result<f64, SurfaceError> {
        if mass <= 0.0 {
            return Ok(0.0);
        }
        let t = t.min(melting_point()?);
        let enthalpy = mass * ice_enthalpy(t)?;
        let new = Layer {
            mass,
            enthalpy,
            thickness: mass / rho,
            d_opt: FRESH_OPTICAL_DIAMETER,
        };
        match self.layers.first_mut() {
            Some(top) if top.mass < self.layer_mass || mass < 0.01 * self.layer_mass => {
                top.d_opt = (top.mass * top.d_opt + mass * new.d_opt) / (top.mass + mass);
                top.mass += mass;
                top.enthalpy += enthalpy;
                top.thickness += new.thickness;
            }
            _ => self.layers.insert(0, new),
        }
        Ok(enthalpy)
    }

    /// Adds `mass` kg m⁻² of liquid water at `t` K (not below the melting
    /// point) to the top layer; returns its enthalpy (J m⁻²).
    pub fn add_rain(&mut self, mass: f64, t: f64) -> Result<f64, SurfaceError> {
        if mass <= 0.0 || self.layers.is_empty() {
            return Ok(0.0);
        }
        let h = bulk_enthalpy_si(0.0, t.max(melting_point()?), P0)?;
        let top = &mut self.layers[0];
        top.mass += mass;
        top.enthalpy += mass * h;
        Ok(mass * h)
    }

    /// Short-wave absorbed per layer (W m⁻²) and what passes the bottom,
    /// for `sw` W m⁻² arriving at the surface.
    pub fn shortwave_profile(&self, sw: f64) -> (Vec<f64>, f64) {
        let n = self.layers.len();
        let mut absorbed = vec![0.0; n];
        if n == 0 {
            return (absorbed, sw);
        }
        let albedo = band_albedos(self.layers[0].d_opt);
        let mut through = 0.0;
        for k in 0..3 {
            let mut f = BAND_WEIGHTS[k] * (1.0 - albedo[k]) * sw;
            for (i, l) in self.layers.iter().enumerate() {
                let beta = extinction(l.mass / l.thickness, l.d_opt)[k];
                let left = if beta.is_infinite() {
                    0.0
                } else {
                    f * (-beta * l.thickness).exp()
                };
                absorbed[i] += f - left;
                f = left;
            }
            through += f;
        }
        (absorbed, through)
    }

    /// Thermal conductivity of a layer, W m⁻¹ K⁻¹.
    fn layer_conductivity(&self, l: &Layer) -> f64 {
        match self.conductivity {
            SnowConductivity::Constant(k) => k,
            SnowConductivity::Sturm1997 => sturm_conductivity(l.mass / l.thickness),
        }
    }

    /// Advances the pack by `dt` s under forcing `f` (fluxes linearised
    /// about the skin state the atmosphere was shown), with new snow from
    /// air `air`, on ground `ground`. Precipitation joins the pack first;
    /// the pack must not be empty after that.
    pub fn step(
        &mut self,
        dt: f64,
        f: &SurfaceForcing,
        air: AirState,
        ground: Substrate,
    ) -> Result<SnowStep, SurfaceError> {
        let t_m = melting_point()?;
        let b = self.begin(dt, f, air)?;
        let n = b.mass.len();
        let mut source = b.source.clone();
        let g_h = 1.0 / b.half[n - 1];
        // Bottom: heat leaving the bottom layer, affine in its temperature,
        // with the transmitted short-wave delivered at the interface.
        let bottom = match ground {
            Substrate::Insulated => {
                // Nothing goes down: the transmitted light heats the bottom
                // layer.
                source[n - 1] += b.through;
                BottomFlux { g: 0.0, c: 0.0 }
            }
            Substrate::Temperature(tg) => BottomFlux {
                g: g_h,
                c: -g_h * tg,
            },
            Substrate::Affine { g0, g1 } => BottomFlux {
                g: g_h * g1 / (g_h + g1),
                c: g_h * (g0 - b.through) / (g_h + g1),
            },
        };
        let skin = |ts: f64| b.skin(f, ts);
        let sol = enthalpy_column::solve(
            &b.mass, &b.old, &b.half, &source, dt, &skin, b.ts0, t_m, bottom,
        )?;
        let t_bottom = cell_state(sol.h[n - 1])?.t;
        let (t_i, into_ground) = match ground {
            Substrate::Insulated => (t_bottom, 0.0),
            Substrate::Temperature(tg) => (tg, sol.bottom_flux + b.through),
            Substrate::Affine { g0, g1 } => {
                let ti = (g_h * t_bottom + b.through - g0) / (g_h + g1);
                (ti, g0 + g1 * ti)
            }
        };
        self.finish(dt, f, b, &sol.h, sol.t_skin, into_ground, t_i)
    }

    /// First half of a step: precipitation joins the pack, short-wave is
    /// absorbed through it, and the conduction problem is set up (for the
    /// caller to solve, alone or stacked on another column).
    pub(crate) fn begin(
        &mut self,
        dt: f64,
        f: &SurfaceForcing,
        air: AirState,
    ) -> Result<SnowBegin, SurfaceError> {
        let mut carried = 0.0;
        carried += self.add_snowfall(
            dt * f.snow,
            air.temperature,
            fresh_snow_density(air.temperature, air.wind_speed),
        )?;
        carried += self.add_rain(dt * f.rain, air.temperature)?;
        assert!(!self.layers.is_empty(), "snow step without snow");
        // Short-wave, absorbed through the pack with the layers as they
        // stand at the start of the step.
        let (source, through) = self.shortwave_profile(f.shortwave_down);
        let sw_absorbed: f64 = source.iter().sum::<f64>() + through;
        let ts0 = self.t_skin;
        let (_, dqs) = saturation_humidity(ts0, f.pressure);
        Ok(SnowBegin {
            mass: self.layers.iter().map(|l| l.mass).collect(),
            old: self.layers.iter().map(|l| l.enthalpy / l.mass).collect(),
            half: self
                .layers
                .iter()
                .map(|l| 0.5 * l.thickness / self.layer_conductivity(l))
                .collect(),
            source,
            through,
            sw_absorbed,
            carried,
            ice_before: self
                .layers
                .iter()
                .map(|l| Ok(Self::layer_state(l)?.ice_mass))
                .collect::<Result<_, SurfaceError>>()?,
            ts0,
            lat: latent_heat(ts0),
            de_dts: f.devaporation_dqs * dqs,
            eps: self.emissivity,
        })
    }

    /// Second half of a step: the layers take their new specific
    /// enthalpies `h` and the skin `ts`; then vapour exchange, drainage,
    /// settling, grain growth and layer tidying.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn finish(
        &mut self,
        dt: f64,
        f: &SurfaceForcing,
        b: SnowBegin,
        h_new: &[f64],
        ts: f64,
        into_ground: f64,
        t_i: f64,
    ) -> Result<SnowStep, SurfaceError> {
        let t_m = melting_point()?;
        let sigma = exact::stefan_boltzmann();
        let mut carried = b.carried;
        for (l, h) in self.layers.iter_mut().zip(h_new) {
            l.enthalpy = l.mass * h;
        }
        // Melting removes the ice matrix: a layer that lost ice shrinks in
        // proportion (refreezing water fills pores: no change).
        for (l, ib) in self.layers.iter_mut().zip(&b.ice_before) {
            let s = Self::layer_state(l)?;
            if s.ice_mass < *ib && *ib > 0.0 {
                l.thickness *= s.ice_mass / ib;
            }
            // No denser than pore-free ice and water.
            l.thickness = l
                .thickness
                .max(s.ice_mass / s.rho_i + s.liquid_mass / s.rho_w);
        }
        self.t_skin = ts;
        let dts = ts - b.ts0;
        let h = f.sensible + f.dsensible_dts * dts;
        let e = f.evaporation + b.de_dts * dts;

        // Water vapour: sublimation takes mass from the top at its own
        // enthalpy; deposition adds ice at the skin temperature.
        let mut unmet = 0.0;
        if e >= 0.0 {
            let mut need = e * dt;
            while need > 0.0 && !self.layers.is_empty() {
                let top = &mut self.layers[0];
                let take = need.min(top.mass);
                let hs = top.enthalpy / top.mass;
                carried -= take * hs;
                if take >= top.mass {
                    self.layers.remove(0);
                } else {
                    top.thickness *= 1.0 - take / top.mass;
                    top.mass -= take;
                    top.enthalpy -= take * hs;
                }
                need -= take;
            }
            unmet = need.max(0.0);
        } else if let Some(top) = self.layers.first_mut() {
            let m = -e * dt;
            let hd = m * ice_enthalpy(ts.min(t_m))?;
            top.mass += m;
            top.enthalpy += hd;
            carried += hd;
        }

        let (mut runoff, mut runoff_enthalpy) = self.percolate()?;
        carried -= runoff_enthalpy;
        if self.compaction {
            self.compact(dt)?;
        }
        if self.grain_growth {
            self.grow_grains(dt)?;
        }
        self.tidy();
        if !self.layers.is_empty() && self.mass() < MIN_PACK {
            let (m, en) = (self.mass(), self.enthalpy());
            runoff += m;
            runoff_enthalpy += en;
            carried -= en;
            self.layers.clear();
        }

        Ok(SnowStep {
            t_skin: ts,
            sensible: h,
            evaporation: e,
            latent: b.lat * e,
            longwave_up: b.eps * sigma * ts.powi(4) + (1.0 - b.eps) * f.longwave_down,
            shortwave_absorbed: b.sw_absorbed,
            into_ground,
            interface_temperature: t_i,
            runoff,
            runoff_enthalpy,
            unmet_evaporation: unmet,
            carried,
        })
    }

    /// Drains liquid above each layer's holding capacity downward; returns
    /// the water (kg m⁻²) and enthalpy (J m⁻²) that left the bottom.
    fn percolate(&mut self) -> Result<(f64, f64), SurfaceError> {
        let mut moving = (0.0, 0.0);
        for l in self.layers.iter_mut() {
            l.mass += moving.0;
            l.enthalpy += moving.1;
            moving = (0.0, 0.0);
            let s = Self::layer_state(l)?;
            if s.ice_mass <= 0.0 {
                // All liquid: the whole layer drains.
                moving = (l.mass, l.enthalpy);
                l.mass = 0.0;
                l.enthalpy = 0.0;
                continue;
            }
            // Drain x so that what stays is the holding capacity of the
            // layer as it is left: L − x = c₀ (1 − (μ − x)/(D ρ_i)).
            let c0 = HOLDING * s.rho_w * l.thickness;
            let c1 = c0 / (l.thickness * s.rho_i);
            let mut excess = (s.liquid_mass - c0 + c1 * l.mass) / (1.0 + c1);
            if l.mass - excess > l.thickness * s.rho_i {
                // No pores left: all liquid drains.
                excess = s.liquid_mass;
            }
            let excess = excess.min(s.liquid_mass);
            if excess > 0.0 {
                // Liquid in a wet layer is at the melting point.
                let hw = bulk_enthalpy_si(0.0, s.t, P0)?;
                let m = excess.min(l.mass);
                l.mass -= m;
                l.enthalpy -= m * hw;
                moving = (m, m * hw);
            }
        }
        self.layers.retain(|l| l.mass > 0.0);
        Ok(moving)
    }

    /// Settles every layer under the weight above it (half its own).
    fn compact(&mut self, dt: f64) -> Result<(), SurfaceError> {
        let g = typed::standard_gravity().get::<meter_per_second_squared>();
        let mut above = 0.0;
        for l in self.layers.iter_mut() {
            let sigma = g * (above + 0.5 * l.mass);
            above += l.mass;
            let s = Self::layer_state(l)?;
            let rho = l.mass / l.thickness;
            let theta_v = s.liquid_mass / (s.rho_w * l.thickness);
            // Pore-free density: no settling beyond it.
            let rho_max = l.mass / (s.ice_mass / s.rho_i + s.liquid_mass / s.rho_w);
            let rho_new = settle(rho, sigma, s.t, theta_v, dt).min(rho_max.max(rho));
            l.thickness = l.mass / rho_new;
        }
        Ok(())
    }

    /// Wet-snow grain growth (Brun 1989).
    fn grow_grains(&mut self, dt: f64) -> Result<(), SurfaceError> {
        for l in self.layers.iter_mut() {
            let s = Self::layer_state(l)?;
            if s.liquid_mass > 0.0 {
                l.d_opt = wet_grain_growth(l.d_opt, 100.0 * s.liquid_mass / l.mass, dt);
            }
        }
        Ok(())
    }

    /// Splits layers heavier than twice the target and merges ones lighter
    /// than a hundredth of it (extensive sums: exact).
    fn tidy(&mut self) {
        let mut i = 0;
        while i < self.layers.len() {
            let l = self.layers[i];
            if l.mass > 2.0 * self.layer_mass {
                let half = Layer {
                    mass: 0.5 * l.mass,
                    enthalpy: 0.5 * l.enthalpy,
                    thickness: 0.5 * l.thickness,
                    d_opt: l.d_opt,
                };
                self.layers[i] = half;
                self.layers.insert(i + 1, half);
                continue;
            }
            if l.mass < 0.01 * self.layer_mass && self.layers.len() > 1 {
                let j = if i + 1 < self.layers.len() {
                    i + 1
                } else {
                    i - 1
                };
                let o = &mut self.layers[j];
                o.d_opt = (o.mass * o.d_opt + l.mass * l.d_opt) / (o.mass + l.mass);
                o.mass += l.mass;
                o.enthalpy += l.enthalpy;
                o.thickness += l.thickness;
                self.layers.remove(i);
                continue;
            }
            i += 1;
        }
    }
}
