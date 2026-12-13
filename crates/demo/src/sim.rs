//! The flood: the engine's planar shallow-water solver
//! (`worldsim_fluids::shallow_water`) on the whole valley, from the
//! reservoir behind the dam to the town's east edge.
//!
//! - Bed: [`World::bed`], the same surface the picture draws; buildings,
//!   bridge piers and (while it stands) the dam are solid.
//! - Friction: Manning, [`World::manning`].
//! - West edge: the river's discharge enters the reservoir
//!   (`Boundary::Discharge`). East edge: the river leaves at the town's
//!   normal water level (`Boundary::Stage`). North and south: walls, far up
//!   the hillsides.
//! - Before the break the dam's outlet (turbines and bottom outlet of a
//!   run-of-river dam) passes the river's discharge from the reservoir to
//!   the channel below, so the reservoir holds its level: the water is
//!   moved as a mass source and sink beside the dam's two faces, without
//!   modelling the conduits. Breaking the dam removes it whole and at once
//!   (the idealised "instantaneous total failure" of dam-break analysis;
//!   real breaches widen over minutes, see the model card) and the outlet
//!   stops.

use worldsim_fluids::shallow_water::{Boundary, NegativeDepth, ShallowWater, Side, WaterField};
use worldsim_units::prelude::{Length, Time, VolumeRate};
use worldsim_units::si::{length::meter, time::second, volume_rate::cubic_meter_per_second};

use crate::world::{World, DAM_EAST, DAM_WEST, RESERVOIR_LEVEL, X_EAST, X_WEST, Z_NORTH, Z_SOUTH};

/// River discharge entering the reservoir, m³ s⁻¹ (that of the
/// reference renders).
pub const DISCHARGE: f64 = 170.0;

/// The valley's water.
#[derive(Debug, Clone)]
pub struct Flood {
    /// The landscape.
    pub world: World,
    /// Solver cell size, m.
    pub cell: f64,
    sw: ShallowWater,
    dam_standing: bool,
    /// Simulation time of the break, s.
    break_time: Option<f64>,
    /// Cells the outlet draws from (upstream face) and feeds (downstream).
    outlet: (Vec<usize>, Vec<usize>),
}

/// Longest step of the outlet's source/sink split, s.
const OUTLET_STEP: f64 = 0.5;

impl Flood {
    /// The valley on cells of `cell` m, starting from the reservoir at
    /// rest at its full level and the river in plug flow at its normal
    /// level (not yet settled: see [`Flood::settle`]).
    pub fn new(world: World, cell: f64) -> Self {
        let m = Length::new::<meter>;
        let nx = ((X_EAST - X_WEST) / cell).round() as usize;
        let ny = ((Z_SOUTH - Z_NORTH) / cell).round() as usize;
        let mut sw = ShallowWater::new(
            [nx, ny],
            [m(X_WEST), m(Z_NORTH)],
            [m(X_EAST), m(Z_SOUTH)],
            worldsim_constants::typed::standard_gravity(),
        )
        .with_boundary(
            Side::West,
            Boundary::Discharge(VolumeRate::new::<cubic_meter_per_second>(DISCHARGE)),
        )
        .with_boundary(Side::East, Boundary::Stage(m(world.layout.water_level)));
        sw.set_bed(|x, z| world.bed(x, z, true));
        sw.set_manning(|x, z| world.manning(x, z));
        let reservoir = RESERVOIR_LEVEL;
        let river = world.layout.water_level;
        let speed = DISCHARGE / (world.layout.river_width * (river - world.layout.bed_level));
        sw.set_state(|x, _z, bed| {
            if x < DAM_WEST {
                ((reservoir - bed).max(0.0), 0.0, 0.0)
            } else {
                let h = (river - bed).max(0.0);
                // Plug flow along the channel's centre line.
                let slope = 30.0 / 180.0 * (x / 180.0).cos();
                let norm = (1.0 + slope * slope).sqrt();
                let u = if h > 0.0 { speed } else { 0.0 };
                (h, u / norm, u * slope / norm)
            }
        });
        // Outlet: the river channel's cells within 16 m of each face.
        let mut up = Vec::new();
        let mut down = Vec::new();
        for j in 0..ny {
            for i in 0..nx {
                let x = X_WEST + (i as f64 + 0.5) * cell;
                let z = Z_NORTH + (j as f64 + 0.5) * cell;
                if world.bank_distance(x, z) >= 0.0 {
                    continue;
                }
                if (DAM_WEST - 16.0..DAM_WEST).contains(&x) {
                    up.push(j * nx + i);
                } else if x > DAM_EAST && x <= DAM_EAST + 16.0 {
                    down.push(j * nx + i);
                }
            }
        }
        assert!(!up.is_empty() && !down.is_empty());
        Self {
            world,
            cell,
            sw,
            dam_standing: true,
            break_time: None,
            outlet: (up, down),
        }
    }

    /// Advances the solver to `t` s, moving the outlet's water in steps of
    /// at most [`OUTLET_STEP`] while the dam stands (Lie splitting).
    fn run_to(&mut self, t: f64) -> Result<usize, NegativeDepth> {
        let mut steps = 0;
        while self.time() < t {
            let t1 = if self.dam_standing {
                t.min(self.time() + OUTLET_STEP)
            } else {
                t
            };
            let t0 = self.time();
            steps += self.sw.advance_to(Time::new::<second>(t1))?;
            if self.dam_standing {
                self.outlet_flow(self.time() - t0);
            }
        }
        Ok(steps)
    }

    /// Moves `DISCHARGE × dt` of water from the reservoir side of the dam
    /// to the river side.
    fn outlet_flow(&mut self, dt: f64) {
        let [nx, ny] = self.cells();
        let area = self.cell * self.cell;
        let volume = DISCHARGE * dt;
        let mut change = vec![0.0; nx * ny];
        let (up, down) = &self.outlet;
        for &k in up {
            change[k] = -volume / (up.len() as f64 * area);
        }
        let taken = -self.sw.add_water(&change).iter().sum::<f64>() * area;
        let mut change = vec![0.0; nx * ny];
        for &k in down {
            change[k] = taken / (down.len() as f64 * area);
        }
        self.sw.add_water(&change);
    }

    /// Runs the flow for `duration` s so the river and the
    /// flow round the piers settle, then restarts the clock at 0.
    pub fn settle(&mut self, duration: f64) -> Result<(), NegativeDepth> {
        let t = self.time() + duration;
        self.run_to(t)?;
        Ok(())
    }

    /// Simulation time, s.
    pub fn time(&self) -> f64 {
        self.sw.time().get::<second>()
    }

    /// Whether the dam still stands.
    pub fn dam_standing(&self) -> bool {
        self.dam_standing
    }

    /// Seconds since the dam broke.
    pub fn since_break(&self) -> Option<f64> {
        self.break_time.map(|t| self.time() - t)
    }

    /// Removes the whole dam at once.
    pub fn break_dam(&mut self) {
        if !self.dam_standing {
            return;
        }
        self.dam_standing = false;
        self.break_time = Some(self.time());
        let w = &self.world;
        self.sw.set_bed(|x, z| w.bed(x, z, false));
    }

    /// Advances the flow by `duration` s of simulated time; returns the
    /// number of solver steps.
    pub fn advance(&mut self, duration: f64) -> Result<usize, NegativeDepth> {
        let t = self.time() + duration;
        self.run_to(t)
    }

    /// Largest |change|/Δt of the last step (m s⁻¹ and m² s⁻²): how far
    /// the flow is from steady.
    pub fn residual(&self) -> f64 {
        self.sw.steady_residual()
    }

    /// Restores depth and velocity (row-major, x fastest, as in
    /// [`Flood::snapshot`]) with the dam standing and the clock at 0, e.g.
    /// a settled state saved earlier by the same build of the world.
    pub fn restore(&mut self, depth: &[f32], u: &[f32], v: &[f32]) {
        let [nx, ny] = self.cells();
        assert!(depth.len() == nx * ny && u.len() == nx * ny && v.len() == nx * ny);
        self.dam_standing = true;
        self.break_time = None;
        let w = &self.world;
        self.sw.set_bed(|x, z| w.bed(x, z, true));
        let cell = self.cell;
        self.sw.set_state(|x, z, _| {
            let i = ((x - X_WEST) / cell - 0.5).round() as usize;
            let j = ((z - Z_NORTH) / cell - 0.5).round() as usize;
            let k = j * nx + i;
            (f64::from(depth[k]), f64::from(u[k]), f64::from(v[k]))
        });
    }

    /// The fields now.
    pub fn snapshot(&self) -> WaterField {
        self.sw.snapshot()
    }

    /// Total water volume in the valley, m³ (the outlet moves water
    /// within it).
    pub fn volume(&self) -> f64 {
        self.sw
            .volume()
            .get::<worldsim_units::si::volume::cubic_meter>()
    }

    /// Net volume that came in through the edges, m³.
    pub fn inflow_volume(&self) -> f64 {
        self.sw
            .boundary_inflow()
            .get::<worldsim_units::si::volume::cubic_meter>()
    }

    /// Cells along x and z.
    pub fn cells(&self) -> [usize; 2] {
        self.sw.cells()
    }
}
