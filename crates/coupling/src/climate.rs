//! The coupled climate: the global atmosphere over the planet's surface,
//! stepped together, with the global water budget of the whole system.
//!
//! One step ([`Climate::step`]) is [`PlanetSurface::couple`]: the
//! atmosphere sees the skin states, takes its step (taking the surface
//! fluxes it computes from them), the surface steps against those fluxes
//! with its implicit skin balance, and the surface's corrections to the
//! fluxes are queued for the atmosphere's next step. Water then closes
//! globally as
//!
//! ```text
//! W = vapour + cloud liquid + cloud ice + surface water + queued correction
//!     − water added by spectral truncation of the microphysics
//! ```
//!
//! where precipitation is counted at the surface once it lands, and the
//! queued correction is the evaporation the surface took from itself that
//! the atmosphere has not yet received.
//!
//! Energy is booked on each side of the interface ([`Climate::energy_budget`]):
//!
//! ```text
//! atmosphere:  ΔE_a = F_top − R_s + T + ΔL + ΔC + ΔD + r_a
//! surface:     ΔH_s = S + ΔW_h + r_s
//! ```
//!
//! E_a the atmosphere's total energy (dry air c_p T, vapour c_pv T, kinetic,
//! surface geopotential), F_top the net radiation into the top, R_s the net
//! radiation into the surface as the atmosphere computed it, T the energy
//! the turbulent fluxes gave the air, L its phase-change heating, C the
//! energy of the applied flux corrections, D the spectral-truncation
//! energy; H_s the surface tiles' enthalpy, S the heat their skins passed
//! down, W_h the enthalpy fresh water carried in. r_a is the atmosphere's
//! own numerical residual (its time scheme damps gravity waves near 1/Δt
//! without returning the energy as heat), r_s the surface's (round-off). What is left of the planet's
//! budget, ΔE_a + ΔH_s − F_top − r_a − r_s, is the exchange term: the
//! energy the two sides book differently because they hold water in
//! different reference states (the air counts vapour as c_pv T and its
//! condensate and precipitation as nothing; the surface uses TEOS-10 and
//! IAPWS-06 enthalpies).
//!
//! Model card: `docs/models/climate-loop.md`.

use worldsim_fluids::primitive::PrimitiveEquations;

use crate::atmosphere_surface::PlanetSurface;
use crate::surface::SurfaceError;

/// The planet's water, kg, by where it is.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WaterBudget {
    /// Water vapour in the atmosphere.
    pub vapour: f64,
    /// Cloud liquid and cloud ice.
    pub condensate: f64,
    /// Water held by the surface (ocean, sea ice, snow, soil) and its
    /// runoff and drainage ledgers.
    pub surface: f64,
    /// Evaporation the surface has given up but the atmosphere has not
    /// yet received (the queued flux correction).
    pub pending: f64,
    /// Water the spectral truncation of the microphysics increments has
    /// added to the atmosphere (zero with grid-point water).
    pub truncation: f64,
}

impl WaterBudget {
    /// The conserved total, kg.
    pub fn total(&self) -> f64 {
        self.vapour + self.condensate + self.surface + self.pending - self.truncation
    }
}

/// Where the planet's energy went since the climate was assembled, J.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EnergyBudget {
    /// Net radiation into the top of the atmosphere, F_top.
    pub top: f64,
    /// Change of the atmosphere's total energy, ΔE_a.
    pub atmosphere: f64,
    /// Change of the surface tiles' enthalpy, ΔH_s.
    pub surface: f64,
    /// Net radiation into the surface as the atmosphere computed it, R_s.
    pub surface_radiation: f64,
    /// Energy the turbulent surface fluxes gave the air, T.
    pub turbulent: f64,
    /// Phase-change heating of the air, ΔL.
    pub latent: f64,
    /// Energy of the applied flux corrections, ΔC.
    pub correction: f64,
    /// Energy added by spectral truncation of the microphysics, ΔD.
    pub truncation: f64,
    /// Heat the surface skins passed down, S.
    pub storage: f64,
    /// Enthalpy fresh water carried into the surface, ΔW_h.
    pub water_enthalpy: f64,
    /// Change of the air's water energy relative to E, ΔW_R: E_R = E_a +
    /// ∫ `water_reference_energy` is the air's energy with liquid water at
    /// its triple point as reference, the surface's reference.
    pub water_reference: f64,
    /// Heating of the air by non-radiative, non-precipitating column
    /// physics (boundary layer, flux corrections) less E's count of the
    /// vapour it adds, Σ `sensible_heating` dt.
    pub sensible: f64,
    /// Enthalpy of the vapour those physics add, Σ `evaporation_enthalpy` dt.
    pub evaporation_enthalpy: f64,
    /// Enthalpy precipitation carries out of the air, Σ
    /// `precipitation_enthalpy` dt.
    pub precipitation_enthalpy: f64,
    /// Dry-air energy that water sources and sinks at fixed p_s create,
    /// Σ `water_mass_energy` dt.
    pub water_mass: f64,
}

impl EnergyBudget {
    /// The atmosphere's numerical residual r_a.
    pub fn atmosphere_residual(&self) -> f64 {
        self.atmosphere
            - (self.top - self.surface_radiation
                + self.turbulent
                + self.latent
                + self.correction
                + self.truncation)
    }

    /// The surface's residual r_s.
    pub fn surface_residual(&self) -> f64 {
        self.surface - (self.storage + self.water_enthalpy)
    }

    /// The planet's: ΔE_a + ΔH_s − F_top.
    pub fn planet_residual(&self) -> f64 {
        self.atmosphere + self.surface - self.top
    }

    /// What the two sides book differently at the interface: the planet's
    /// residual less the atmosphere's and the surface's.
    pub fn exchange(&self) -> f64 {
        self.planet_residual() - self.atmosphere_residual() - self.surface_residual()
    }

    /// The atmosphere's residual in the shared water reference:
    /// ΔE_R − (F_top − R_s + sensible + evaporation enthalpy −
    /// precipitation enthalpy + dry-air term + ΔD).
    pub fn atmosphere_reference_residual(&self) -> f64 {
        self.atmosphere + self.water_reference
            - (self.top - self.surface_radiation + self.sensible + self.evaporation_enthalpy
                - self.precipitation_enthalpy
                + self.water_mass
                + self.truncation)
    }

    /// The planet's residual in the shared water reference: ΔE_R + ΔH_s −
    /// F_top.
    pub fn planet_reference_residual(&self) -> f64 {
        self.planet_residual() + self.water_reference
    }

    /// The interface mismatch in the shared reference: the planet's
    /// residual less the atmosphere's and the surface's. With one water
    /// reference on both sides this is what the surface and the air book
    /// differently for the same heat and water crossing between them.
    pub fn reference_exchange(&self) -> f64 {
        self.planet_reference_residual()
            - self.atmosphere_reference_residual()
            - self.surface_residual()
    }
}

/// Global sums at assembly (or accumulated since), J.
#[derive(Debug, Clone, Copy, Default)]
struct EnergyLedger {
    atmosphere: f64,
    surface: f64,
    latent: f64,
    correction: f64,
    truncation: f64,
    water_enthalpy: f64,
    top: f64,
    surface_radiation: f64,
    turbulent: f64,
    storage: f64,
    water_reference: f64,
    sensible: f64,
    evaporation_enthalpy: f64,
    precipitation_enthalpy: f64,
    water_mass: f64,
}

/// The atmosphere and the surface under it, stepped together.
pub struct Climate {
    /// The global atmosphere.
    pub atmosphere: PrimitiveEquations,
    /// The surface, one tile per atmosphere grid column.
    pub surface: PlanetSurface,
    /// Length of the last step, s (for the queued correction).
    last_dt: f64,
    steps: usize,
    start: EnergyLedger,
    fluxes: EnergyLedger,
}

impl Climate {
    /// The coupled system; the surface needs one tile per grid column of
    /// the atmosphere, in its grid order.
    pub fn new(atmosphere: PrimitiveEquations, surface: PlanetSurface) -> Self {
        let t = atmosphere.transform();
        assert_eq!(
            surface.tiles.len(),
            t.nlon() * t.nlat(),
            "one surface tile per atmosphere grid column"
        );
        let mut c = Self {
            atmosphere,
            surface,
            last_dt: 0.0,
            steps: 0,
            start: EnergyLedger::default(),
            fluxes: EnergyLedger::default(),
        };
        c.start = c.state_energy();
        c
    }

    /// The stored parts of the energy ledger, J.
    fn state_energy(&self) -> EnergyLedger {
        let m = &self.atmosphere;
        EnergyLedger {
            atmosphere: m.mass_and_energy().1,
            surface: self.integrate(&self.surface.heat()),
            latent: self.integrate_ledger(m.latent_energy()),
            correction: self.integrate_ledger(m.correction_energy()),
            truncation: m.projection_defect().1,
            water_enthalpy: self.integrate(&self.surface.water_enthalpy()),
            water_reference: self.integrate(&m.water_reference_energy()),
            ..EnergyLedger::default()
        }
    }

    /// Where the planet's energy went since assembly, J.
    pub fn energy_budget(&self) -> EnergyBudget {
        let now = self.state_energy();
        let (s, f) = (&self.start, &self.fluxes);
        EnergyBudget {
            top: f.top,
            atmosphere: now.atmosphere - s.atmosphere,
            surface: now.surface - s.surface,
            surface_radiation: f.surface_radiation,
            turbulent: f.turbulent,
            latent: now.latent - s.latent,
            correction: now.correction - s.correction,
            truncation: now.truncation - s.truncation,
            storage: f.storage,
            water_enthalpy: now.water_enthalpy - s.water_enthalpy,
            water_reference: now.water_reference - s.water_reference,
            sensible: f.sensible,
            evaporation_enthalpy: f.evaporation_enthalpy,
            precipitation_enthalpy: f.precipitation_enthalpy,
            water_mass: f.water_mass,
        }
    }

    /// One coupled step of `dt` s.
    pub fn step(&mut self, dt: f64) -> Result<(), SurfaceError> {
        self.surface.couple(&mut self.atmosphere, dt)?;
        let x = self.atmosphere.surface_exchange();
        let field = |f: &dyn Fn(&worldsim_fluids::primitive::SurfaceExchange) -> f64| {
            dt * self.integrate(&x.iter().map(f).collect::<Vec<_>>())
        };
        let top = field(&|a| a.toa_sw_down - a.toa_sw_up + a.toa_lw_down - a.toa_lw_up);
        let radiation = field(&|a| a.sw_down - a.sw_up + a.lw_down - a.lw_up);
        let turbulent = field(&|a| a.energy_into_atmosphere);
        let sensible = field(&|a| a.sensible_heating);
        let evaporation_enthalpy = field(&|a| a.evaporation_enthalpy);
        let precipitation_enthalpy = field(&|a| a.precipitation_enthalpy);
        let water_mass = field(&|a| a.water_mass_energy);
        let storage: Vec<f64> = self
            .surface
            .last_exchange()
            .iter()
            .map(|e| e.map_or(0.0, |e| e.storage))
            .collect();
        let storage = dt * self.integrate(&storage);
        let f = &mut self.fluxes;
        f.top += top;
        f.surface_radiation += radiation;
        f.turbulent += turbulent;
        f.storage += storage;
        f.sensible += sensible;
        f.evaporation_enthalpy += evaporation_enthalpy;
        f.precipitation_enthalpy += precipitation_enthalpy;
        f.water_mass += water_mass;
        self.last_dt = dt;
        self.steps += 1;
        Ok(())
    }

    /// Advances by `duration` s in steps no longer than `dt` s, calling
    /// `each` after every step; returns the number of steps.
    pub fn advance(
        &mut self,
        duration: f64,
        dt: f64,
        mut each: impl FnMut(&Self),
    ) -> Result<usize, SurfaceError> {
        assert!(dt > 0.0 && duration >= 0.0);
        let end = self.time() + duration;
        let mut n = 0;
        while self.time() < end * (1.0 - 1e-14) {
            self.step(dt.min(end - self.time()))?;
            each(self);
            n += 1;
        }
        Ok(n)
    }

    /// Model time, s.
    pub fn time(&self) -> f64 {
        self.atmosphere.time().value
    }

    /// Steps taken.
    pub fn steps(&self) -> usize {
        self.steps
    }

    /// ∫ v dA over the planet of a grid field `v` (per m²).
    pub fn integrate(&self, v: &[f64]) -> f64 {
        let a = self.atmosphere.planet().radius;
        self.atmosphere.transform().integrate(v) * a * a
    }

    /// ∫ over the planet of a per-column ledger that stays empty until the
    /// atmosphere has stepped.
    fn integrate_ledger(&self, v: &[f64]) -> f64 {
        if v.is_empty() {
            0.0
        } else {
            self.integrate(v)
        }
    }

    /// Where the planet's water is, kg.
    pub fn water_budget(&self) -> WaterBudget {
        let m = &self.atmosphere;
        let (vapour, _, _) = m.water_budget();
        let pending: Vec<f64> = self
            .surface
            .last_exchange()
            .iter()
            .map(|x| x.map_or(0.0, |x| x.correction[1]))
            .collect();
        WaterBudget {
            vapour,
            condensate: m.cloud_water() + m.cloud_ice(),
            surface: self.integrate(&self.surface.water()),
            pending: self.last_dt * self.integrate(&pending),
            truncation: m.projection_defect().0,
        }
    }
}
