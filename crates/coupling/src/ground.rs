//! Frozen and unfrozen ground: soil water and soil heat solved together,
//! with pore water freezing and thawing.
//!
//! The model is that of Dall'Amico, Endrizzi, Gruber & Rigon (2011), "A
//! robust and energy-conserving model of freezing variably-saturated
//! soil", The Cryosphere 5:469–484 (doi:10.5194/tc-5-469-2011):
//!
//! - "freezing = drying": ice at the pressure of the air, liquid water in
//!   equilibrium with it by the generalised Clapeyron equation
//!   ρ_w L_f dT/T = dp_w, linearised about the melting point (their
//!   eqs. 13, 15), so pore ice sets the liquid head
//!   ψ_T = L_f (T − T_m)/(g T_m);
//! - the total water content Θ fixes a head ψ_w0 on the soil's unfrozen
//!   retention curve; the soil holds ice once ψ_T < ψ_w0 (below the
//!   depressed melting point T* = T_m + g T_m ψ_w0/L_f, eq. 17); the
//!   liquid is then θ_w = θ(ψ_T) (eq. 23) and the rest, Θ − θ_w, is ice
//!   (eq. 24);
//! - liquid flows by the Richards equation under the gradient of its own
//!   head, with the conductivity of the liquid content (Mualem's
//!   argument, their Sect. 3), so frozen ground is nearly impermeable
//!   and liquid is drawn toward a freezing front (cryosuction);
//! - energy: solids c_s(1 − θ_s), liquid and ice with IAPWS enthalpies,
//!   conduction by Johansen/Farouki (`soil::SoilThermal`), and the
//!   enthalpy carried by moving water.
//!
//! Each step is split (Lie): water first, at the old temperatures, by
//! [`SoilWaterColumn`]; then heat, at the new water contents, solved
//! implicitly in the cell energies (Newton, tridiagonal). Both halves are
//! conservative, so water and energy balance exactly whatever the step.
//! Model card: `docs/models/frozen-ground.md`.

use std::sync::OnceLock;

use worldsim_constants::typed;
use worldsim_thermo::ice::ice_ih;
use worldsim_thermo::seawater::{freezing_temperature_si, water_part_si, STANDARD_PRESSURE};
use worldsim_units::prelude::*;
use worldsim_units::si::acceleration::meter_per_second_squared;
use worldsim_units::si::available_energy::joule_per_kilogram;
use worldsim_units::si::pressure::pascal;
use worldsim_units::si::specific_heat_capacity::joule_per_kilogram_kelvin;
use worldsim_units::si::thermodynamic_temperature::kelvin;

use crate::soil::SoilThermal;
use crate::soil_water::{
    BottomBoundary, FaceMean, Retention, SoilWaterColumn, SoilWaterError, SurfaceMean, TopBoundary,
    WaterStep,
};
use crate::surface::SurfaceError;

const P0: f64 = STANDARD_PRESSURE;

/// Constants of pure water at the sea-surface pressure, from the engine's
/// IAPWS/TEOS-10 formulations.
#[derive(Debug, Clone, Copy)]
struct WaterConstants {
    /// Melting temperature T_m, K.
    t_melt: f64,
    /// Latent heat of melting at T_m, h_w − h_i, J/kg.
    latent: f64,
    /// Liquid density at T_m, kg m⁻³.
    rho: f64,
    /// Liquid enthalpy and heat capacity at T_m.
    h_melt: f64,
    cp_melt: f64,
    /// Standard gravity, m s⁻².
    g: f64,
}

fn water_constants() -> Result<WaterConstants, SurfaceError> {
    static C: OnceLock<WaterConstants> = OnceLock::new();
    if let Some(c) = C.get() {
        return Ok(*c);
    }
    let t_melt = freezing_temperature_si(0.0, P0)?;
    let gw = water_part_si(t_melt, P0);
    let h_melt = gw.g - t_melt * gw.g_t;
    let c = WaterConstants {
        t_melt,
        latent: h_melt - ice(t_melt)?.0,
        rho: 1.0 / gw.g_p,
        h_melt,
        cp_melt: -t_melt * gw.g_tt,
        g: typed::standard_gravity().get::<meter_per_second_squared>(),
    };
    Ok(*C.get_or_init(|| c))
}

/// Specific enthalpy (J/kg) and heat capacity of liquid water at `t` K and
/// the sea-surface pressure: TEOS-10 at or above the melting point,
/// extended below it (supercooled pore water) at the melting point's heat
/// capacity.
fn liquid(t: f64, c: &WaterConstants) -> (f64, f64) {
    if t >= c.t_melt {
        let gw = water_part_si(t, P0);
        (gw.g - t * gw.g_t, -t * gw.g_tt)
    } else {
        (c.h_melt + c.cp_melt * (t - c.t_melt), c.cp_melt)
    }
}

/// Specific enthalpy (J/kg) and isobaric heat capacity (J/(kg K)) of ice
/// Ih at `t` K and the sea-surface pressure (IAPWS-06), from one
/// evaluation of the Gibbs function.
fn ice(t: f64) -> Result<(f64, f64), SurfaceError> {
    let s = ice_ih(
        ThermodynamicTemperature::new::<kelvin>(t),
        Pressure::new::<pascal>(P0),
    )?;
    Ok((
        s.enthalpy().get::<joule_per_kilogram>(),
        s.isobaric_heat_capacity()
            .get::<joule_per_kilogram_kelvin>(),
    ))
}

/// One layer of ground: thickness (m), finite-volume cells, hydraulic
/// functions and thermal properties of the matrix.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GroundLayer {
    /// Thickness, m.
    pub thickness: f64,
    /// Number of cells.
    pub cells: usize,
    /// Hydraulic functions.
    pub retention: Retention,
    /// Matrix thermal properties.
    pub thermal: SoilThermal,
}

/// Heat condition at the surface of the ground.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum HeatTop {
    /// Surface held at this temperature, K, over the step.
    Temperature(f64),
    /// Heat entering through the surface, W m⁻² (downward positive).
    Flux(f64),
}

/// What one step of the ground did.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GroundStep {
    /// Water exchanged (see [`WaterStep`]), m.
    pub water: WaterStep,
    /// Heat conducted in through the surface, J m⁻².
    pub heat_in_top: f64,
    /// Heat conducted in through the base, J m⁻².
    pub heat_in_bottom: f64,
    /// Enthalpy brought in by water (infiltration, inflow at the base),
    /// less what water took out (evaporation, drainage, uptake), J m⁻².
    pub advected: f64,
}

/// Errors of the ground.
#[derive(Debug, Clone, PartialEq)]
pub enum GroundError {
    /// From the water solver.
    Water(SoilWaterError),
    /// From the thermodynamics.
    Thermo(SurfaceError),
    /// The heat solve did not converge.
    NoConvergence,
}

impl std::fmt::Display for GroundError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            GroundError::Water(e) => write!(f, "{e}"),
            GroundError::Thermo(e) => write!(f, "{e}"),
            GroundError::NoConvergence => write!(f, "ground heat solve did not converge"),
        }
    }
}

impl std::error::Error for GroundError {}

impl From<SoilWaterError> for GroundError {
    fn from(e: SoilWaterError) -> Self {
        GroundError::Water(e)
    }
}

impl From<SurfaceError> for GroundError {
    fn from(e: SurfaceError) -> Self {
        GroundError::Thermo(e)
    }
}

/// A column of ground holding water, ice and heat.
#[derive(Debug, Clone, PartialEq)]
pub struct Ground {
    water: SoilWaterColumn,
    thermal: Vec<SoilThermal>,
    t: Vec<f64>,
    /// Cell energies, J m⁻²: the conserved heat state (temperatures are
    /// derived from them, so round-off in T never leaks energy).
    u: Vec<f64>,
}

/// State of one cell at a temperature, for a given water fraction.
#[derive(Debug, Clone, Copy)]
struct HeatState {
    /// Energy, J m⁻², and its derivative with temperature.
    u: f64,
    du_dt: f64,
    /// Liquid and ice volume fractions (ice as liquid-equivalent volume).
    liquid: f64,
    ice: f64,
}

impl Ground {
    /// A column of `layers` from the surface down, at total-water head
    /// `psi(depth)` m and temperature `t0(depth)` K.
    pub fn new(
        layers: &[GroundLayer],
        psi: impl Fn(f64) -> f64,
        t0: impl Fn(f64) -> f64,
    ) -> Result<Self, GroundError> {
        let mut cells = Vec::new();
        let mut thermal = Vec::new();
        for l in layers {
            let dz = l.thickness / l.cells as f64;
            for _ in 0..l.cells {
                cells.push((dz, l.retention));
                thermal.push(l.thermal);
            }
        }
        let mut water = SoilWaterColumn::new(&cells, 0.0)?;
        // Faces in series: a face beside an ice-filled cell passes only
        // what that cell's liquid can.
        water.face_mean = FaceMean::Harmonic;
        water.surface_mean = SurfaceMean::Integral;
        let heads: Vec<f64> = water.depths().iter().map(|&d| psi(d)).collect();
        water.set_heads(&heads);
        let t: Vec<f64> = water.depths().iter().map(|&d| t0(d)).collect();
        let c = water_constants()?;
        let mut g = Self {
            water,
            thermal,
            u: vec![0.0; t.len()],
            t,
        };
        let w = g.water.water_fractions();
        for i in 0..w.len() {
            g.u[i] = g.heat_state(i, w[i], g.t[i], &c)?.u;
        }
        Ok(g)
    }

    /// The water column (heads, contents, fluxes).
    pub fn water(&self) -> &SoilWaterColumn {
        &self.water
    }

    /// Mutable access to the water solver's settings.
    pub fn water_mut(&mut self) -> &mut SoilWaterColumn {
        &mut self.water
    }

    /// Cell temperatures, K.
    pub fn temperatures(&self) -> &[f64] {
        &self.t
    }

    /// Cell-centre depths, m.
    pub fn depths(&self) -> &[f64] {
        self.water.depths()
    }

    /// Melting temperature of pore ice with no capillary depression, K.
    pub fn melting_temperature() -> Result<f64, GroundError> {
        Ok(water_constants()?.t_melt)
    }

    /// Latent heat of melting at the melting temperature, J/kg.
    pub fn latent_heat() -> Result<f64, GroundError> {
        Ok(water_constants()?.latent)
    }

    /// Liquid density used to turn water volumes into mass, kg m⁻³.
    pub fn water_density() -> Result<f64, GroundError> {
        Ok(water_constants()?.rho)
    }

    /// Liquid head that pore ice imposes at temperature `t` K (generalised
    /// Clapeyron linearised about T_m), m.
    pub fn freezing_head(t: f64) -> Result<f64, GroundError> {
        let c = water_constants()?;
        Ok(c.latent * (t - c.t_melt) / (c.g * c.t_melt))
    }

    /// Liquid water and ice (liquid-equivalent) volume fractions per cell.
    pub fn phases(&self) -> Result<(Vec<f64>, Vec<f64>), GroundError> {
        let c = water_constants()?;
        let w = self.water.water_fractions();
        let mut liq = Vec::with_capacity(w.len());
        let mut ice = Vec::with_capacity(w.len());
        for i in 0..w.len() {
            let s = self.heat_state(i, w[i], self.t[i], &c)?;
            liq.push(s.liquid);
            ice.push(s.ice);
        }
        Ok((liq, ice))
    }

    /// Energy of the column, J m⁻² (solids relative to T_m, water and ice
    /// on the IAPWS reference).
    pub fn energy(&self) -> f64 {
        self.u.iter().sum()
    }

    /// Water held, kg m⁻².
    pub fn water_mass(&self) -> Result<f64, GroundError> {
        Ok(water_constants()?.rho * self.water.storage())
    }

    fn heat_state(
        &self,
        i: usize,
        theta: f64,
        t: f64,
        c: &WaterConstants,
    ) -> Result<HeatState, GroundError> {
        let soil = self.water.soils()[i];
        let th = &self.thermal[i];
        let dz = self.water.thicknesses()[i];
        let psi_t = c.latent * (t - c.t_melt) / (c.g * c.t_melt);
        let (cap, dcap) = soil.theta(psi_t.min(soil.air_entry()));
        // Water stored above saturation (compressed pore water) stays
        // liquid.
        let excess = (theta - soil.porosity()).max(0.0);
        let base = theta - excess;
        let (liq, dliq_dt) = if cap < base {
            (cap + excess, dcap * c.latent / (c.g * c.t_melt))
        } else {
            (theta, 0.0)
        };
        let ice_frac = theta - liq;
        let (hw, cw) = liquid(t, c);
        let mut u =
            th.solid_heat_capacity * (1.0 - th.porosity) * (t - c.t_melt) + c.rho * liq * hw;
        let mut du = th.solid_heat_capacity * (1.0 - th.porosity) + c.rho * liq * cw;
        if ice_frac > 0.0 {
            let (hi, ci) = ice(t)?;
            u += c.rho * ice_frac * hi;
            du += c.rho * ice_frac * ci + c.rho * (hw - hi) * dliq_dt;
        }
        Ok(HeatState {
            u: dz * u,
            du_dt: dz * du,
            liquid: liq,
            ice: ice_frac,
        })
    }

    /// Temperature of cell `i` holding water fraction `theta` and energy
    /// `u` J m⁻²: safeguarded Newton on the monotone U(T).
    fn temperature_of(
        &self,
        i: usize,
        theta: f64,
        u: f64,
        guess: f64,
        c: &WaterConstants,
    ) -> Result<(f64, f64), GroundError> {
        let (mut lo, mut hi) = (150.0, 400.0);
        let mut t = guess.clamp(lo, hi);
        for _ in 0..200 {
            let s = self.heat_state(i, theta, t, c)?;
            let r = s.u - u;
            if r > 0.0 {
                hi = t;
            } else {
                lo = t;
            }
            let mut next = t - r / s.du_dt;
            if !(next > lo && next < hi) {
                next = 0.5 * (lo + hi);
            }
            if (next - t).abs() <= 4.0 * f64::EPSILON * t || hi - lo <= 4.0 * f64::EPSILON * t {
                let s = self.heat_state(i, theta, next, c)?;
                return Ok((next, s.du_dt));
            }
            t = next;
        }
        Err(GroundError::NoConvergence)
    }

    /// Advances water and heat by `dt` s. Water crossing the surface (in
    /// or out) does so at `surface_temperature` K; `bottom_heat` is the
    /// heat flux into the column through its base, W m⁻² (geothermal);
    /// `sink` a volumetric uptake per cell, s⁻¹.
    #[allow(clippy::too_many_arguments)]
    pub fn step(
        &mut self,
        dt: f64,
        heat_top: HeatTop,
        bottom_heat: f64,
        water_top: TopBoundary,
        surface_temperature: f64,
        water_bottom: BottomBoundary,
        sink: &[f64],
    ) -> Result<GroundStep, GroundError> {
        let p = self.begin(dt, water_top, surface_temperature, water_bottom, sink)?;
        self.finish(p, heat_top, bottom_heat)
    }

    /// First half of a step: moves the water (at the old temperatures) and
    /// sets up the heat balance. The heat half can then be tried for
    /// several surface conditions ([`Ground::heat_into`]) before it is
    /// committed ([`Ground::finish`]).
    pub fn begin(
        &self,
        dt: f64,
        water_top: TopBoundary,
        surface_temperature: f64,
        water_bottom: BottomBoundary,
        sink: &[f64],
    ) -> Result<PendingStep, GroundError> {
        let c = water_constants()?;
        let n = self.t.len();
        let mut water = self.water.clone();
        // Ice in each cell at the old temperatures.
        let heads: Vec<f64> = self
            .t
            .iter()
            .map(|&t| c.latent * (t - c.t_melt) / (c.g * c.t_melt))
            .collect();
        water.set_freezing(&heads, &vec![1.0; n]);
        let mut target = self.u.clone();
        let ws = water.step(dt, water_top, water_bottom, sink)?;
        let faces = water.face_water().to_vec();
        let h_at = |i: usize| liquid(self.t[i], &c).0;
        let mut advected = 0.0;
        for (j, &wj) in faces.iter().enumerate() {
            if j == 0 {
                let e = c.rho * wj * liquid(surface_temperature, &c).0;
                advected += e;
                target[0] += e;
            } else if j == n {
                let e = c.rho * wj * h_at(n - 1);
                advected -= e;
                target[n - 1] -= e;
            } else {
                let up = if wj > 0.0 { j - 1 } else { j };
                let e = c.rho * wj * h_at(up);
                target[j - 1] -= e;
                target[j] += e;
            }
        }
        if !sink.is_empty() {
            for i in 0..n {
                let e = c.rho * sink[i] * water.thicknesses()[i] * dt * h_at(i);
                advected -= e;
                target[i] -= e;
            }
        }
        // Half-cell resistances from the conductivity at the start of the
        // heat half.
        let w = water.water_fractions();
        let mut half = Vec::with_capacity(n);
        for i in 0..n {
            let s = self.heat_state(i, w[i], self.t[i], &c)?;
            let ice_vol = s.ice * c.rho / crate::sea_ice::ice_density(self.t[i].min(c.t_melt))?;
            let k = self.thermal[i].conductivity(s.liquid, ice_vol, self.t[i]);
            half.push(0.5 * water.thicknesses()[i] / k);
        }
        Ok(PendingStep {
            dt,
            water,
            water_step: ws,
            target,
            half,
            advected,
        })
    }

    /// Heat conducted into the ground through the surface (W m⁻²) over a
    /// pending step with the surface condition `heat_top`.
    pub fn heat_into(
        &self,
        p: &PendingStep,
        heat_top: HeatTop,
        bottom_heat: f64,
    ) -> Result<f64, GroundError> {
        let (t, _) = self.solve_heat(p, heat_top, bottom_heat)?;
        Ok(match heat_top {
            HeatTop::Temperature(ts) => (ts - t[0]) / p.half[0],
            HeatTop::Flux(f) => f,
        })
    }

    /// Commits a pending step with the surface condition `heat_top`.
    pub fn finish(
        &mut self,
        p: PendingStep,
        heat_top: HeatTop,
        bottom_heat: f64,
    ) -> Result<GroundStep, GroundError> {
        let (t, u) = self.solve_heat(&p, heat_top, bottom_heat)?;
        let heat_in_top = match heat_top {
            HeatTop::Temperature(ts) => p.dt * (ts - t[0]) / p.half[0],
            HeatTop::Flux(f) => p.dt * f,
        };
        self.water = p.water;
        self.t = t;
        self.u = u;
        Ok(GroundStep {
            water: p.water_step,
            heat_in_top,
            heat_in_bottom: p.dt * bottom_heat,
            advected: p.advected,
        })
    }

    /// Implicit heat balance of a pending step: new temperatures and cell
    /// energies.
    fn solve_heat(
        &self,
        p: &PendingStep,
        heat_top: HeatTop,
        bottom_heat: f64,
    ) -> Result<(Vec<f64>, Vec<f64>), GroundError> {
        let c = water_constants()?;
        let n = self.t.len();
        let dt = p.dt;
        let half = &p.half;
        let w = p.water.water_fractions();
        let mut t = self.t.clone();
        let mut u: Vec<f64> = p.target.clone();
        let mut dtdu = vec![0.0; n];
        let (mut lo, mut di, mut up, mut res) =
            (vec![0.0; n], vec![0.0; n], vec![0.0; n], vec![0.0; n]);
        let mut polished = false;
        for _ in 0..60 {
            for i in 0..n {
                let (ti, du) = self.temperature_of(i, w[i], u[i], t[i], &c)?;
                t[i] = ti;
                dtdu[i] = 1.0 / du;
            }
            // Residual: U − target − dt × (heat in − heat out).
            for i in 0..n {
                res[i] = u[i] - p.target[i];
                di[i] = 1.0;
                lo[i] = 0.0;
                up[i] = 0.0;
            }
            for i in 0..n - 1 {
                let g = 1.0 / (half[i] + half[i + 1]);
                let f = g * (t[i] - t[i + 1]);
                res[i] += dt * f;
                res[i + 1] -= dt * f;
                di[i] += dt * g * dtdu[i];
                up[i] -= dt * g * dtdu[i + 1];
                di[i + 1] += dt * g * dtdu[i + 1];
                lo[i + 1] -= dt * g * dtdu[i];
            }
            match heat_top {
                HeatTop::Temperature(ts) => {
                    let g = 1.0 / half[0];
                    res[0] -= dt * g * (ts - t[0]);
                    di[0] += dt * g * dtdu[0];
                }
                HeatTop::Flux(f) => res[0] -= dt * f,
            }
            res[n - 1] -= dt * bottom_heat;
            let norm = res.iter().fold(0.0f64, |m, r| m.max(r.abs()));
            if norm <= 1e-9 * dt {
                if polished {
                    return Ok((t, u));
                }
                polished = true;
            }
            let delta = thomas(&lo, &di, &up, &res).ok_or(GroundError::NoConvergence)?;
            for i in 0..n {
                u[i] -= delta[i];
            }
        }
        Err(GroundError::NoConvergence)
    }
}

/// A ground step whose water half is done and whose heat half waits for
/// the surface condition.
#[derive(Debug, Clone)]
pub struct PendingStep {
    dt: f64,
    water: SoilWaterColumn,
    water_step: WaterStep,
    target: Vec<f64>,
    half: Vec<f64>,
    advected: f64,
}

impl PendingStep {
    /// Water exchanged by the water half.
    pub fn water_step(&self) -> &WaterStep {
        &self.water_step
    }
}

fn thomas(lo: &[f64], di: &[f64], up: &[f64], rhs: &[f64]) -> Option<Vec<f64>> {
    let n = di.len();
    let mut c = vec![0.0; n];
    let mut d = vec![0.0; n];
    let mut m = di[0];
    if m == 0.0 {
        return None;
    }
    c[0] = up[0] / m;
    d[0] = rhs[0] / m;
    for i in 1..n {
        m = di[i] - lo[i] * c[i - 1];
        if m == 0.0 || !m.is_finite() {
            return None;
        }
        c[i] = up[i] / m;
        d[i] = (rhs[i] - lo[i] * d[i - 1]) / m;
    }
    for i in (0..n - 1).rev() {
        d[i] -= c[i] * d[i + 1];
    }
    Some(d)
}
