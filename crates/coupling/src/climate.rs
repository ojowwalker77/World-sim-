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

/// The atmosphere and the surface under it, stepped together.
pub struct Climate {
    /// The global atmosphere.
    pub atmosphere: PrimitiveEquations,
    /// The surface, one tile per atmosphere grid column.
    pub surface: PlanetSurface,
    /// Length of the last step, s (for the queued correction).
    last_dt: f64,
    steps: usize,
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
        Self {
            atmosphere,
            surface,
            last_dt: 0.0,
            steps: 0,
        }
    }

    /// One coupled step of `dt` s.
    pub fn step(&mut self, dt: f64) -> Result<(), SurfaceError> {
        self.surface.couple(&mut self.atmosphere, dt)?;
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
