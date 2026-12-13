//! Thermodynamic sea ice on a slab ocean: an ice column that grows at its
//! base from the mixed layer, conducts heat to its surface, and melts at
//! its surface and base, with energy, water and salt conserved exactly.
//!
//! ## State
//!
//! The slab is a well-mixed layer of seawater: mass M, salt M S_A and
//! enthalpy M h (TEOS-10 specific enthalpy at the sea surface, which is
//! c_p0 Θ). The ice is a column of cells of fixed composition in mass
//! coordinates (as in [`crate::phase_change`]), each with mass μᵢ and
//! enthalpy μᵢ hᵢ. Ice is pure H₂O: the salt stays in the slab (see the
//! model card for why: the TEOS-10 brine of saline ice leaves its range of
//! validity below about −7 °C).
//!
//! ## Equations
//!
//! Inside the ice, the isobaric enthalpy balance in mass coordinates,
//! ∂h/∂t = ∂/∂m (ρk ∂T/∂m), with T(h) and the liquid fraction from the
//! water–ice equilibrium (`worldsim_thermo::sea_ice`, IAPWS-06 ice and
//! IAPWS-09 water). Conductivity of a cell holding liquid volume fraction
//! φ: k = φ k_w + (1 − φ) k_Ih (parallel mixing; Rees Jones, arXiv
//! 2409.17696, eq. 2.2a). The surface is a massless skin,
//!
//! ```text
//! (1 − α) SW↓ + ε (LW↓ − σ T_s⁴) − H(T_s) − L_s E(T_s) = G₀ (T_s − T₁),   T_s ≤ T_m
//! ```
//!
//! (with T_s = T_m, the melting point of ice at the surface, when the
//! balance would be warmer; the surplus melts the top cell). The base is at
//! the freezing temperature of the slab, T_b = T_f(S_A, p), and moves by
//! the Stefan condition: freezing water of the slab (enthalpy h_ml) into
//! ice at T_b releases h_ml − h_Ih(T_b) per kg,
//!
//! ```text
//! ṁ_base (h_ml − h_ice) = F_up − F_o
//! ```
//!
//! with F_up = G_N (T_b − T_N) the heat conducted up from the base and F_o
//! the heat the ocean delivers to the base. The slab is assumed to mix
//! fast against the ice: under ice it gives up at once all heat above its
//! freezing enthalpy (F_o Δt = M (h − h_f)), so it stays at its freezing
//! point while ice is present. Open water that cools below its freezing
//! enthalpy forms ice (frazil) with the deficit, and the frazil
//! consolidates into the first ice cell.
//!
//! Liquid water in the ice (surface melt) drains to the slab each step (no
//! melt ponds). Snow falling on ice builds a [`SnowPack`] whose layers are
//! solved stacked on the ice cells (the light through it heats the top
//! ice cell) and whose runoff drains to the slab; rain on bare ice and
//! precipitation on open water go to the slab. Mass
//! moves between ice and slab with its own specific enthalpy, so every
//! transfer conserves energy exactly.
//!
//! ## Numerical method
//!
//! Backward Euler for the ice conduction and the skin together: Newton on
//! (T_s, h₁ … h_N) with a tridiagonal Jacobian and the conductances frozen
//! at the start of the step, so the step is unconditionally stable and the
//! heat fluxes used to update every cell are the same numbers on both
//! sides of each face. Model card: `docs/models/sea-ice.md`.

use worldsim_constants::exact;
use worldsim_thermo::ice::ice_ih;
use worldsim_thermo::sea_ice::{bulk_enthalpy_si, sea_ice_equilibrium_si};
use worldsim_thermo::seawater::{
    freezing_temperature_si, gibbs_si, water_part_si, STANDARD_PRESSURE,
};
use worldsim_thermo::transport::{
    ice_ih_thermal_conductivity_si, seawater_thermal_conductivity_si,
};
use worldsim_units::prelude::*;
use worldsim_units::si::{
    available_energy::joule_per_kilogram, pressure::pascal,
    specific_volume::cubic_meter_per_kilogram, thermodynamic_temperature::kelvin,
};

use crate::enthalpy_column::{self, cell_state, BottomFlux, CellState};
use crate::snow::{AirState, SnowBegin, SnowPack};
use crate::surface::{
    latent_heat, latent_heat_fusion_triple_point, saturation_humidity,
    seawater_saturation_humidity, SurfaceError, SurfaceExchange, SurfaceForcing, SurfaceView,
};

const P0: f64 = STANDARD_PRESSURE;

/// How the ice conducts heat.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum IceConductivity {
    /// Ice Ih k = 612 W m⁻¹/T (Carnahan et al. 2021, `worldsim_thermo::
    /// transport`), liquid water from IAPWS R15-11, mixed in parallel by
    /// liquid volume fraction.
    Physical,
    /// A constant conductivity, W m⁻¹ K⁻¹: for verification against
    /// constant-property analytic solutions only.
    Constant(f64),
}

/// One ice cell: extensive mass (kg m⁻²) and enthalpy (J m⁻²).
#[derive(Debug, Clone, Copy, PartialEq)]
struct Cell {
    mass: f64,
    enthalpy: f64,
}

fn ice_specific_volume(t: f64) -> Result<f64, SurfaceError> {
    Ok(ice_ih(
        ThermodynamicTemperature::new::<kelvin>(t),
        Pressure::new::<pascal>(P0),
    )?
    .specific_volume()
    .get::<cubic_meter_per_kilogram>())
}

/// Specific enthalpy of ice Ih at the sea surface and `t` K (IAPWS-06),
/// J/kg; defined up to and at the melting point.
pub(crate) fn ice_enthalpy(t: f64) -> Result<f64, SurfaceError> {
    Ok(ice_ih(
        ThermodynamicTemperature::new::<kelvin>(t),
        Pressure::new::<pascal>(P0),
    )?
    .enthalpy()
    .get::<joule_per_kilogram>())
}

/// Density of ice Ih at the sea surface and temperature `t` K (IAPWS-06),
/// kg m⁻³.
pub fn ice_density(t: f64) -> Result<f64, SurfaceError> {
    Ok(1.0 / ice_specific_volume(t)?)
}

/// Sea ice over a slab ocean.
#[derive(Debug, Clone, PartialEq)]
pub struct SeaIceSlab {
    slab_mass: f64,
    slab_salt: f64,
    slab_enthalpy: f64,
    /// Ice cells, top first.
    cells: Vec<Cell>,
    t_skin: f64,
    /// Heat conducted up from the base during the last conduction solve,
    /// J m⁻².
    base_heat: f64,
    /// Mass per ice cell the column aims for, kg m⁻² (cells split above
    /// twice this and merge below a hundredth of it).
    pub cell_mass: f64,
    /// Broadband albedo of open water.
    pub ocean_albedo: f64,
    /// Broadband albedo of bare ice.
    pub ice_albedo: f64,
    /// Long-wave emissivity (water and ice).
    pub emissivity: f64,
    /// Heat flux into the slab from below (ocean heat transport), W m⁻².
    pub q_flux: f64,
    /// Conductivity model.
    pub conductivity: IceConductivity,
    /// Snow lying on the ice.
    pub snow: SnowPack,
    /// Enthalpy brought in by fresh water (precipitation, less
    /// evaporation), J m⁻²: a running total.
    water_enthalpy: f64,
}

impl SeaIceSlab {
    /// Open water: a mixed layer `depth` m deep of seawater with Absolute
    /// Salinity `sa` (kg/kg) and in-situ temperature `t` (K), no ice.
    pub fn new(depth: f64, sa: f64, t: f64) -> Result<Self, SurfaceError> {
        let h = bulk_enthalpy_si(sa, t, P0)?;
        let v = gibbs_si(sa, t, P0).g_p;
        let mass = depth / v;
        Ok(Self {
            slab_mass: mass,
            slab_salt: sa * mass,
            slab_enthalpy: mass * h,
            cells: Vec::new(),
            t_skin: t,
            base_heat: 0.0,
            cell_mass: 50.0,
            ocean_albedo: 0.06,
            ice_albedo: 0.6,
            emissivity: 0.97,
            q_flux: 0.0,
            conductivity: IceConductivity::Physical,
            snow: SnowPack::new(),
            water_enthalpy: 0.0,
        })
    }

    /// Puts ice on the slab: `layers` cells of equal mass making
    /// `ice_mass` kg m⁻², the cell at mass depth m (from the top, cell
    /// centre) at temperature `t(m)` K (below the melting point). The slab
    /// is set to its freezing point; the ice's water is taken from it.
    pub fn with_ice(
        mut self,
        ice_mass: f64,
        layers: usize,
        t: impl Fn(f64) -> f64,
    ) -> Result<Self, SurfaceError> {
        assert!(ice_mass > 0.0 && layers >= 1);
        let mu = ice_mass / layers as f64;
        let sa = self.absolute_salinity();
        let t_f = freezing_temperature_si(sa, P0)?;
        self.slab_mass -= ice_mass;
        self.slab_enthalpy =
            self.slab_mass * bulk_enthalpy_si(self.slab_salt / self.slab_mass, t_f, P0)?;
        self.cells = (0..layers)
            .map(|i| {
                let ti = t((i as f64 + 0.5) * mu);
                Ok(Cell {
                    mass: mu,
                    enthalpy: mu * bulk_enthalpy_si(0.0, ti, P0)?,
                })
            })
            .collect::<Result<_, SurfaceError>>()?;
        self.cell_mass = mu;
        self.t_skin = t(0.0);
        Ok(self)
    }

    /// Mass of the slab, kg m⁻².
    pub fn slab_mass(&self) -> f64 {
        self.slab_mass
    }

    /// Salt in the slab (and so in the whole system), kg m⁻².
    pub fn salt(&self) -> f64 {
        self.slab_salt
    }

    /// Absolute Salinity of the slab, kg/kg.
    pub fn absolute_salinity(&self) -> f64 {
        self.slab_salt / self.slab_mass
    }

    /// Ice mass, kg m⁻².
    pub fn ice_mass(&self) -> f64 {
        self.cells.iter().map(|c| c.mass).sum()
    }

    /// Water mass of ice and slab together, kg m⁻² (salt included in the
    /// slab's mass).
    pub fn total_mass(&self) -> f64 {
        self.slab_mass + self.ice_mass() + self.snow.mass()
    }

    /// Enthalpy carried in by fresh water so far, J m⁻² (rain and snow
    /// joining the slab at its specific enthalpy, or the snow at theirs,
    /// less evaporation): with the heat the skin passed down
    /// ([`SurfaceExchange::storage`]) and the Q flux it closes the heat
    /// budget, ΔH = Σ (storage + Q) Δt + this.
    pub fn water_enthalpy(&self) -> f64 {
        self.water_enthalpy
    }

    /// Enthalpy of ice and slab, J m⁻² (the conserved heat content).
    pub fn enthalpy(&self) -> f64 {
        self.slab_enthalpy
            + self.cells.iter().map(|c| c.enthalpy).sum::<f64>()
            + self.snow.enthalpy()
    }

    /// Ice thickness, m.
    pub fn ice_thickness(&self) -> Result<f64, SurfaceError> {
        self.cells.iter().try_fold(0.0, |acc, c| {
            let s = cell_state(c.enthalpy / c.mass)?;
            let v = (1.0 - s.liquid) * ice_specific_volume(s.t.min(273.16))?
                + s.liquid * water_part_si(s.t, P0).g_p;
            Ok(acc + c.mass * v)
        })
    }

    /// Ice cell temperatures, K, top first.
    pub fn ice_temperatures(&self) -> Result<Vec<f64>, SurfaceError> {
        self.cells
            .iter()
            .map(|c| Ok(cell_state(c.enthalpy / c.mass)?.t))
            .collect()
    }

    /// Ice cell masses, kg m⁻², top first.
    pub fn ice_cell_masses(&self) -> Vec<f64> {
        self.cells.iter().map(|c| c.mass).collect()
    }

    /// Slab (mixed-layer) temperature, K.
    pub fn slab_temperature(&self) -> Result<f64, SurfaceError> {
        let e = sea_ice_equilibrium_si(
            self.absolute_salinity(),
            self.slab_enthalpy / self.slab_mass,
            P0,
        )?;
        Ok(e.temperature)
    }

    /// Skin temperature: the ice surface, or the slab when open.
    pub fn t_skin(&self) -> f64 {
        self.t_skin
    }

    /// Whether ice covers the slab.
    pub fn ice_covered(&self) -> bool {
        !self.cells.is_empty()
    }

    /// What the atmosphere needs before its step, under air at `p` Pa.
    pub fn view(&self, p: f64) -> Result<SurfaceView, SurfaceError> {
        if let Some(albedo) = self.snow.albedo() {
            let (q, dq) = self.snow.surface_humidity(p);
            return Ok(SurfaceView {
                t_skin: self.snow.t_skin(),
                q_surface: q,
                dqs_dts: dq,
                albedo,
                emissivity: self.snow.emissivity,
            });
        }
        if self.ice_covered() {
            let (q, dq) = saturation_humidity(self.t_skin, p);
            Ok(SurfaceView {
                t_skin: self.t_skin,
                q_surface: q,
                dqs_dts: dq,
                albedo: self.ice_albedo,
                emissivity: self.emissivity,
            })
        } else {
            let t = self.slab_temperature()?;
            let (q, dq) = seawater_saturation_humidity(self.absolute_salinity(), t, p);
            Ok(SurfaceView {
                t_skin: t,
                q_surface: q,
                dqs_dts: dq,
                albedo: self.ocean_albedo,
                emissivity: self.emissivity,
            })
        }
    }

    /// Thermal conductivity (W m⁻¹ K⁻¹) and density (kg m⁻³) of a cell.
    fn cell_transport(&self, s: &CellState) -> Result<(f64, f64), SurfaceError> {
        let v_i = ice_specific_volume(s.t.min(273.16))?;
        let v_w = water_part_si(s.t, P0).g_p;
        let v = (1.0 - s.liquid) * v_i + s.liquid * v_w;
        let k = match self.conductivity {
            IceConductivity::Constant(k) => k,
            IceConductivity::Physical => {
                let phi = s.liquid * v_w / v;
                phi * seawater_thermal_conductivity_si(0.0, s.t, P0)
                    + (1.0 - phi) * ice_ih_thermal_conductivity_si(s.t)
            }
        };
        Ok((k, 1.0 / v))
    }

    /// Advances ice and slab by `dt` s. Fluxes are evaluated as the
    /// atmosphere's linearisation about the skin state it was shown.
    pub fn step(&mut self, dt: f64, f: &SurfaceForcing) -> Result<SurfaceExchange, SurfaceError> {
        let sigma = exact::stefan_boltzmann();
        let eps = self.emissivity;
        let view = self.view(f.pressure)?;
        let ts0 = view.t_skin;
        let lat = latent_heat(ts0);
        let de_dts = f.devaporation_dqs * view.dqs_dts;
        let e0 = self.enthalpy();
        let m0 = self.total_mass();
        // A fall too light to start a pack melts on arrival (below).
        if self.ice_covered() && (!self.snow.is_empty() || dt * f.snow >= crate::snow::MIN_PACK) {
            return self.step_snow(dt, f, e0, m0);
        }
        // Fresh water: rain and snow join the slab, evaporation leaves it,
        // each at the slab's specific enthalpy; snow melts first.
        let melt = latent_heat_fusion_triple_point() * f.snow;
        let h_slab = self.slab_enthalpy / self.slab_mass;

        let (sw, ts, h, e);
        self.base_heat = 0.0;
        if self.cells.is_empty() {
            // Open water: explicit (the slab's heat capacity is large).
            sw = (1.0 - self.ocean_albedo) * f.shortwave_down;
            ts = ts0;
            h = f.sensible;
            e = f.evaporation;
            let net = sw + eps * (f.longwave_down - sigma * ts.powi(4)) - h - lat * e;
            self.slab_enthalpy += dt * net;
        } else {
            sw = (1.0 - self.ice_albedo) * f.shortwave_down;
            let skin = |ts: f64| {
                let dts = ts - ts0;
                let r = sw + eps * (f.longwave_down - sigma * ts.powi(4))
                    - (f.sensible + f.dsensible_dts * dts)
                    - lat * (f.evaporation + de_dts * dts);
                let dr = -4.0 * eps * sigma * ts.powi(3) - f.dsensible_dts - lat * de_dts;
                (r, dr)
            };
            ts = self.conduct(dt, &skin)?;
            let dts = ts - ts0;
            h = f.sensible + f.dsensible_dts * dts;
            e = f.evaporation + de_dts * dts;
        }
        self.slab_enthalpy += dt * (self.q_flux - melt);
        let fresh = dt * (f.rain + f.snow - e);
        self.slab_mass += fresh;
        self.slab_enthalpy += fresh * h_slab;
        let carried = fresh * h_slab;
        self.water_enthalpy += carried;
        self.t_skin = ts;

        self.exchange_with_slab()?;
        if self.cells.is_empty() {
            self.t_skin = self.slab_temperature()?;
        }

        // Heat taken up below the skin: everything the system gained that
        // did not come with mass or from below.
        let storage = (self.enthalpy() - e0 - carried) / dt - self.q_flux;
        debug_assert!((self.total_mass() - m0 - fresh).abs() <= 1e-9 * m0.max(1.0));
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

    /// Implicit conduction through the ice with the skin balance on top
    /// and the slab's freezing temperature at the base. Returns the skin
    /// temperature; updates cell enthalpies and moves the base heat into
    /// the base mass balance.
    fn conduct(&mut self, dt: f64, skin: &dyn Fn(f64) -> (f64, f64)) -> Result<f64, SurfaceError> {
        Ok(self.conduct_stack(dt, skin, None)?.0)
    }

    /// Implicit conduction through snow (if `snow` is given: its layers
    /// stacked on the ice, its transmitted short-wave heating the top ice
    /// cell) and ice. Returns the skin temperature and the snow layers'
    /// new specific enthalpies; updates the ice cells and the base heat.
    fn conduct_stack(
        &mut self,
        dt: f64,
        skin: &dyn Fn(f64) -> (f64, f64),
        snow: Option<&SnowBegin>,
    ) -> Result<(f64, Vec<f64>), SurfaceError> {
        let n = self.cells.len();
        let sa = self.absolute_salinity();
        let t_b = freezing_temperature_si(sa, P0)?;
        let t_melt = freezing_temperature_si(0.0, P0)?;
        let (mut mass, mut old, mut half, mut source) = match snow {
            Some(b) => (
                b.mass.clone(),
                b.old.clone(),
                b.half.clone(),
                b.source.clone(),
            ),
            None => (Vec::new(), Vec::new(), Vec::new(), Vec::new()),
        };
        let ns = mass.len();
        // Conductances frozen at the start of the step: half-cell
        // resistance ½Δx/k with the cell thickness Δx = μ/ρ.
        for c in &self.cells {
            let s = cell_state(c.enthalpy / c.mass)?;
            let (k, rho) = self.cell_transport(&s)?;
            half.push(0.5 * c.mass / (rho * k));
            mass.push(c.mass);
            old.push(c.enthalpy / c.mass);
            source.push(0.0);
        }
        if let Some(b) = snow {
            source[ns] += b.through;
        }
        let g_bot = 1.0 / half[ns + n - 1];
        let ts_start = snow.map_or(self.t_skin, |b| b.ts0);
        let sol = enthalpy_column::solve(
            &mass,
            &old,
            &half,
            &source,
            dt,
            skin,
            ts_start,
            t_melt,
            BottomFlux {
                g: g_bot,
                c: -g_bot * t_b,
            },
        )?;
        for (c, h) in self.cells.iter_mut().zip(&sol.h[ns..]) {
            c.enthalpy = c.mass * h;
        }
        // The base supplies the heat conducted up into the ice: freezing
        // slab water releases it.
        self.base_heat = -sol.bottom_flux * dt;
        Ok((sol.t_skin, sol.h[..ns].to_vec()))
    }

    /// A step of snow-covered ice: precipitation joins the snow, which is
    /// solved stacked on the ice; its runoff drains to the slab.
    fn step_snow(
        &mut self,
        dt: f64,
        f: &SurfaceForcing,
        e0: f64,
        m0: f64,
    ) -> Result<SurfaceExchange, SurfaceError> {
        if self.snow.is_empty() {
            self.snow.set_t_skin(self.t_skin);
        }
        let air = AirState {
            temperature: f.air_temperature,
            wind_speed: f.wind_speed,
        };
        let b = self.snow.begin(dt, f, air)?;
        let skin = |ts: f64| b.skin(f, ts);
        let (ts, h_snow) = self.conduct_stack(dt, &skin, Some(&b))?;
        let through = b.through;
        // Diagnostics only: the light reaching the ice and the top ice
        // cell's temperature.
        let t_top_ice = cell_state(self.cells[0].enthalpy / self.cells[0].mass)?.t;
        let out = self
            .snow
            .finish(dt, f, b, &h_snow, ts, through, t_top_ice)?;
        let h_slab = self.slab_enthalpy / self.slab_mass;
        // Runoff and any evaporation the snow could not supply go to and
        // come from the slab.
        self.slab_mass += out.runoff - out.unmet_evaporation;
        self.slab_enthalpy += out.runoff_enthalpy - out.unmet_evaporation * h_slab;
        self.slab_enthalpy += dt * self.q_flux;
        let carried = out.carried + out.runoff_enthalpy - out.unmet_evaporation * h_slab;
        self.water_enthalpy += carried;
        self.t_skin = ts;
        self.exchange_with_slab()?;
        if self.cells.is_empty() {
            self.t_skin = self.slab_temperature()?;
        }
        let storage = (self.enthalpy() - e0 - carried) / dt - self.q_flux;
        let fresh = dt * (f.rain + f.snow - out.evaporation);
        debug_assert!((self.total_mass() - m0 - fresh).abs() <= 1e-9 * m0.max(1.0));
        Ok(SurfaceExchange {
            t_skin: ts,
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

    /// Freezing enthalpy of the slab's water if it held `mass` kg m⁻² with
    /// its present salt: liquid at T_f(S_A), J/kg, and T_f.
    fn freezing_state(&self, mass: f64) -> Result<(f64, f64), SurfaceError> {
        let sa = self.slab_salt / mass;
        let t_f = freezing_temperature_si(sa, P0)?;
        Ok((bulk_enthalpy_si(sa, t_f, P0)?, t_f))
    }

    /// Mass exchange between ice and slab at the end of a step: drain
    /// liquid water from the ice, then freeze or melt at the base (or form
    /// frazil in open water) so that the slab ends at its freezing point
    /// whenever ice is present.
    fn exchange_with_slab(&mut self) -> Result<(), SurfaceError> {
        // 1. Liquid water in the ice drains to the slab, with its enthalpy.
        let t_melt = freezing_temperature_si(0.0, P0)?;
        let h_water = bulk_enthalpy_si(0.0, t_melt, P0)?;
        let mut i = 0;
        while i < self.cells.len() {
            let c = self.cells[i];
            let st = cell_state(c.enthalpy / c.mass)?;
            if st.liquid >= 1.0 {
                self.slab_mass += c.mass;
                self.slab_enthalpy += c.enthalpy;
                self.cells.remove(i);
                continue;
            }
            if st.liquid > 0.0 {
                let ml = st.liquid * c.mass;
                self.cells[i].mass -= ml;
                self.cells[i].enthalpy -= ml * h_water;
                self.slab_mass += ml;
                self.slab_enthalpy += ml * h_water;
            }
            i += 1;
        }
        // 2. The slab hands the base the heat conducted up into the ice.
        self.slab_enthalpy -= self.base_heat;
        self.base_heat = 0.0;
        // 3. Freeze (slab below its freezing enthalpy) or melt from below
        //    (slab above it while ice is present).
        let (h_f, _) = self.freezing_state(self.slab_mass)?;
        if self.slab_enthalpy < self.slab_mass * h_f {
            self.freeze_base()?;
        } else {
            while !self.cells.is_empty() {
                let (h_f, _) = self.freezing_state(self.slab_mass)?;
                if self.slab_enthalpy <= self.slab_mass * h_f {
                    break;
                }
                if !self.melt_base()? {
                    break;
                }
            }
        }
        self.tidy_cells();
        if self.cells.is_empty() && !self.snow.is_empty() {
            // The ice is gone: the snow on it falls into the slab.
            self.slab_mass += self.snow.mass();
            self.slab_enthalpy += self.snow.enthalpy();
            self.snow.clear();
        }
        Ok(())
    }

    /// Freezes slab water into ice at the slab's freezing temperature until
    /// the slab sits at its freezing enthalpy: E − m h_Ih(T_f') =
    /// (M − m) h_f(S') with S' = salt/(M − m).
    fn freeze_base(&mut self) -> Result<(), SurfaceError> {
        let (e, mass) = (self.slab_enthalpy, self.slab_mass);
        let resid = |m: f64| -> Result<(f64, f64), SurfaceError> {
            let (h_f, t_f) = self.freezing_state(mass - m)?;
            let h_i = ice_enthalpy(t_f)?;
            Ok((e - m * h_i - (mass - m) * h_f, h_i))
        };
        // Newton by secant on m (the residual is nearly linear in m).
        let (mut m0, mut r0) = (0.0, resid(0.0)?.0);
        let (h_f0, t_f0) = self.freezing_state(mass)?;
        let mut m1 = -r0 / (h_f0 - ice_enthalpy(t_f0)?);
        let mut r1 = resid(m1)?.0;
        for _ in 0..50 {
            if r1 == 0.0 || r1 == r0 || (m1 - m0).abs() <= 1e-15 * m1.abs() {
                break;
            }
            let m2 = m1 - r1 * (m1 - m0) / (r1 - r0);
            (m0, r0) = (m1, r1);
            m1 = m2;
            r1 = resid(m1)?.0;
        }
        let h_i = resid(m1)?.1;
        // Energy is assigned, not solved: exact whatever the last digits of m.
        self.slab_mass -= m1;
        self.slab_enthalpy -= m1 * h_i;
        self.add_to_base(m1, m1 * h_i);
        Ok(())
    }

    /// Melts ice from the bottom cell into the slab until the slab sits at
    /// its freezing enthalpy, or the cell is gone. Returns whether the
    /// whole cell melted.
    fn melt_base(&mut self) -> Result<bool, SurfaceError> {
        let n = self.cells.len();
        let c = self.cells[n - 1];
        let h_c = c.enthalpy / c.mass;
        let (e, mass) = (self.slab_enthalpy, self.slab_mass);
        // E + m h_c = (M + m) h_f(S'), S' = salt/(M + m).
        let resid = |m: f64| -> Result<f64, SurfaceError> {
            let (h_f, _) = self.freezing_state(mass + m)?;
            Ok(e + m * h_c - (mass + m) * h_f)
        };
        let r_all = resid(c.mass)?;
        let m = if r_all >= 0.0 {
            c.mass
        } else {
            let (h_f0, _) = self.freezing_state(mass)?;
            let (mut m0, mut r0) = (0.0, resid(0.0)?);
            let mut m1 = (r0 / (h_f0 - h_c)).clamp(0.0, c.mass);
            let mut r1 = resid(m1)?;
            for _ in 0..50 {
                if r1 == 0.0 || r1 == r0 || (m1 - m0).abs() <= 1e-15 * m1.abs() {
                    break;
                }
                let m2 = (m1 - r1 * (m1 - m0) / (r1 - r0)).clamp(0.0, c.mass);
                (m0, r0) = (m1, r1);
                m1 = m2;
                r1 = resid(m1)?;
            }
            m1
        };
        if m >= c.mass {
            self.cells.pop();
            self.slab_mass += c.mass;
            self.slab_enthalpy += c.enthalpy;
        } else {
            self.cells[n - 1].mass -= m;
            self.cells[n - 1].enthalpy -= m * h_c;
            self.slab_mass += m;
            self.slab_enthalpy += m * h_c;
        }
        Ok(m >= c.mass)
    }

    /// Adds new ice (mass, enthalpy) at the base.
    fn add_to_base(&mut self, mass: f64, enthalpy: f64) {
        match self.cells.last_mut() {
            Some(c) if c.mass < self.cell_mass => {
                c.mass += mass;
                c.enthalpy += enthalpy;
            }
            _ => self.cells.push(Cell { mass, enthalpy }),
        }
    }

    /// Splits cells heavier than twice the target mass and merges cells
    /// lighter than a hundredth of it into a neighbour (extensive sums, so
    /// exact).
    fn tidy_cells(&mut self) {
        let mut i = 0;
        while i < self.cells.len() {
            let c = self.cells[i];
            if c.mass > 2.0 * self.cell_mass {
                let half = Cell {
                    mass: 0.5 * c.mass,
                    enthalpy: 0.5 * c.enthalpy,
                };
                self.cells[i] = half;
                self.cells.insert(i + 1, half);
                continue;
            }
            if c.mass < 0.01 * self.cell_mass && self.cells.len() > 1 {
                let j = if i + 1 < self.cells.len() {
                    i + 1
                } else {
                    i - 1
                };
                self.cells[j].mass += c.mass;
                self.cells[j].enthalpy += c.enthalpy;
                self.cells.remove(i);
                continue;
            }
            i += 1;
        }
    }
}
