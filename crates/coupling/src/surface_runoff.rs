//! Surface water over soil: rain, infiltration, infiltration-excess
//! (Hortonian) runoff and run-on.
//!
//! The ground surface is a planar shallow-water model
//! ([`worldsim_fluids::shallow_water::ShallowWater`]); under every pervious
//! cell sits a vertical Richards column
//! ([`crate::soil_water::SoilWaterColumn`]). Each coupling step of length
//! Δt, cell by cell:
//!
//! 1. the soil column is offered the water standing on the cell plus the
//!    rain of the step, as a supply rate P = h/Δt + R. It takes what it
//!    can: everything if P is below its infiltration capacity (surface
//!    head ψ = 0), the capacity otherwise;
//! 2. the difference e = RΔt − I between rain and infiltration I goes to
//!    the surface: if positive it falls on the surface flow as rain of rate
//!    e/Δt during the step (mass source, no momentum); if negative the
//!    soil drew on standing water, which is removed at once (taking its
//!    own momentum along);
//! 3. the surface flow advances by Δt.
//!
//! This is a Lie (first-order) split: water ponds and runs on for up to
//! one coupling step before the soil sees it. Impervious cells (no soil
//! column) pass all their rain to the surface. Water that runs from
//! impervious ground onto soil infiltrates there (run-on).
//!
//! Every volume goes through a ledger:
//! surface + soil storage − initial = rain + boundary inflow − drainage.
//! Model card: `docs/models/surface-runoff-infiltration.md`.

use crate::soil_water::{BottomBoundary, SoilWaterColumn, SoilWaterError, TopBoundary};
use worldsim_fluids::shallow_water::{NegativeDepth, ShallowWater};
use worldsim_units::si::f64::{Time, Volume};
use worldsim_units::si::length::meter;
use worldsim_units::si::time::second;
use worldsim_units::si::volume::cubic_meter;

/// Surface head that would limit evaporation. The coupler only supplies
/// water (P ≥ 0), so the soil model never uses it.
const UNUSED_DRY_HEAD: f64 = -1.0e3;

/// Failure of a coupled step.
#[derive(Debug, Clone, PartialEq)]
pub enum RunoffError {
    /// The surface flow produced a negative depth.
    Surface(NegativeDepth),
    /// A soil column did not converge.
    Soil {
        /// Cell, row-major `j * nx + i`.
        cell: usize,
        /// The soil-water error.
        error: SoilWaterError,
    },
    /// Inconsistent input.
    Invalid(&'static str),
}

impl std::fmt::Display for RunoffError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            RunoffError::Surface(e) => write!(f, "surface flow: {e}"),
            RunoffError::Soil { cell, error } => write!(f, "soil column {cell}: {error}"),
            RunoffError::Invalid(s) => write!(f, "invalid surface-runoff input: {s}"),
        }
    }
}

impl std::error::Error for RunoffError {}

/// Shallow surface flow over a field of soil-water columns.
#[derive(Debug, Clone)]
pub struct SurfaceRunoff {
    surface: ShallowWater,
    soil: Vec<Option<SoilWaterColumn>>,
    bottom: BottomBoundary,
    rain: Vec<f64>,
    area: f64,
    rain_volume: f64,
    infiltrated: f64,
    drained: f64,
    initial_soil: f64,
}

impl SurfaceRunoff {
    /// Couples `surface` to one soil column per cell (row-major
    /// `j * nx + i`; `None` is impervious ground), all draining through
    /// `bottom`. No rain until [`set_rain`](Self::set_rain). Any rain set
    /// on `surface` itself is replaced at each step.
    pub fn new(
        surface: ShallowWater,
        soil: Vec<Option<SoilWaterColumn>>,
        bottom: BottomBoundary,
    ) -> Result<Self, RunoffError> {
        let [nx, ny] = surface.cells();
        if soil.len() != nx * ny {
            return Err(RunoffError::Invalid("one soil entry per surface cell"));
        }
        let [dx, dy] = surface.spacing();
        let area = dx.get::<meter>() * dy.get::<meter>();
        let mut s = Self {
            surface,
            soil,
            bottom,
            rain: vec![0.0; nx * ny],
            area,
            rain_volume: 0.0,
            infiltrated: 0.0,
            drained: 0.0,
            initial_soil: 0.0,
        };
        s.initial_soil = s.soil_storage().get::<cubic_meter>();
        Ok(s)
    }

    /// Rain rate per cell, m s⁻¹ of water depth (≥ 0), row-major.
    pub fn set_rain(&mut self, rates: &[f64]) {
        assert_eq!(rates.len(), self.rain.len(), "one value per cell");
        assert!(
            rates.iter().all(|r| r.is_finite() && *r >= 0.0),
            "rain rate must be ≥ 0"
        );
        self.rain.copy_from_slice(rates);
    }

    /// The surface flow.
    pub fn surface(&self) -> &ShallowWater {
        &self.surface
    }

    /// Soil column under cell `k` (row-major), if pervious.
    pub fn soil(&self, k: usize) -> Option<&SoilWaterColumn> {
        self.soil[k].as_ref()
    }

    /// Water stored in all soil columns.
    pub fn soil_storage(&self) -> Volume {
        let v: f64 = self.soil.iter().flatten().map(|c| c.storage()).sum();
        Volume::new::<cubic_meter>(v * self.area)
    }

    /// Soil storage when the coupler was built.
    pub fn initial_soil_storage(&self) -> Volume {
        Volume::new::<cubic_meter>(self.initial_soil)
    }

    /// Rain that has fallen on the domain.
    pub fn rain_volume(&self) -> Volume {
        Volume::new::<cubic_meter>(self.rain_volume)
    }

    /// Water that has entered the soil through the surface.
    pub fn infiltrated_volume(&self) -> Volume {
        Volume::new::<cubic_meter>(self.infiltrated)
    }

    /// Water that has left the soil through the column bases.
    pub fn drainage_volume(&self) -> Volume {
        Volume::new::<cubic_meter>(self.drained)
    }

    /// Advances soil and surface together by `dt`.
    pub fn step(&mut self, dt: Time) -> Result<(), RunoffError> {
        let dt = dt.get::<second>();
        if !dt.is_finite() || dt <= 0.0 {
            return Err(RunoffError::Invalid("dt must be > 0"));
        }
        let depth = self.surface.depths();
        let n = depth.len();
        let mut surface_rain = vec![0.0; n];
        let mut removal = vec![0.0; n];
        let (mut infiltrated, mut drained, mut rain) = (0.0, 0.0, 0.0);
        for k in 0..n {
            let r = self.rain[k];
            rain += r;
            let Some(col) = self.soil[k].as_mut() else {
                surface_rain[k] = r;
                continue;
            };
            let supply = TopBoundary::Supply {
                rate: depth[k] / dt + r,
                dry_head: UNUSED_DRY_HEAD,
            };
            let w = col
                .step(dt, supply, self.bottom, &[])
                .map_err(|error| RunoffError::Soil { cell: k, error })?;
            infiltrated += w.infiltration;
            drained += w.drainage;
            let excess = r * dt - w.infiltration;
            if excess >= 0.0 {
                surface_rain[k] = excess / dt;
            } else {
                removal[k] = excess;
            }
        }
        self.surface.add_water(&removal);
        self.surface.set_rain_rates(&surface_rain);
        let t_end = self.surface.time() + Time::new::<second>(dt);
        self.surface
            .advance_to(t_end)
            .map_err(RunoffError::Surface)?;
        self.rain_volume += rain * dt * self.area;
        self.infiltrated += infiltrated * self.area;
        self.drained += drained * self.area;
        Ok(())
    }
}
