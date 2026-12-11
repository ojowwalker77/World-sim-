//! Conjugate heat transfer between a Boussinesq fluid and a conducting
//! solid wall.
//!
//! A 2-D fluid in the (x, z) plane ([`Boussinesq`] with one periodic cell
//! along y) shares one of its walls with a side of a [`ConductionBlock`].
//! The two grids match cell for cell along the interface. Continuity of
//! temperature and of normal heat flux at the interface is imposed the way a
//! single finite-volume discretisation of both media would impose it: the
//! interface temperature is the conductance-weighted mean of the two
//! adjacent cell temperatures,
//!
//! ```text
//! T_w = (G_f T_f + G_s T_s) / (G_f + G_s),   G = k / (Δ/2),
//! ```
//!
//! so the flux G_f (T_w − T_f) = G_s (T_s − T_w) is the flux through the two
//! half-cell resistances in series (Patankar, *Numerical Heat Transfer and
//! Fluid Flow*, Hemisphere 1980, §4.2-3, harmonic-mean interface
//! conductivity).
//!
//! Each coupled step (explicit, first order in time at the interface):
//! 1. T_w from the current cell temperatures of both media;
//! 2. the fluid takes one SSP-RK3 step with T_w as its wall temperature, and
//!    reports the heat that entered through every interface face, from the
//!    same fluxes its update used;
//! 3. the solid receives exactly that heat with the opposite sign, as a flux
//!    held over the step.
//!
//! The heat handed over is the same number on both sides, so energy is
//! conserved to round-off whatever the time step; a steady state of the
//! coupled scheme satisfies both flux continuity and T_w above exactly, and
//! is the steady state of the monolithic finite-volume discretisation.
//!
//! Model card: `docs/models/conjugate-convection.md`.

use crate::conduction2d::{BlockSide, ConductionBlock};
use worldsim_fluids::boussinesq::Boussinesq;
use worldsim_units::prelude::*;
use worldsim_units::si::time::second;

/// Thermal condition on a side of the solid other than the interface.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum SolidSide {
    /// No heat crosses.
    Insulated,
    /// Prescribed temperature, K.
    Temperature(f64),
}

/// Heat exchanged during one coupled step, J per metre of depth.
#[derive(Debug, Clone, PartialEq)]
pub struct ConvectionStep {
    /// Step length, s.
    pub dt: f64,
    /// Heat into the fluid through each interface face.
    pub interface: Vec<f64>,
    /// Heat into the fluid through each of its walls, `[d][side]`
    /// (interface included), summed over faces.
    pub fluid_walls: [[f64; 2]; 3],
    /// Heat into the solid through each of its sides, `[d][side]`
    /// (interface included), summed over faces.
    pub solid_sides: [[f64; 2]; 2],
}

/// A fluid and a solid wall sharing one interface.
pub struct FluidSolidWall {
    fluid: Boussinesq,
    solid: ConductionBlock,
    /// Fluid ρ c_p, J m⁻³ K⁻¹.
    rho_cp: f64,
    /// Fluid wall (direction 0 or 2, side) and solid side (axis, side).
    fluid_wall: (usize, usize),
    solid_side: (usize, usize),
    solid_sides: [[SolidSide; 2]; 2],
    wall_temp: Vec<f64>,
}

impl FluidSolidWall {
    /// Couples wall `fluid_wall = (d, side)` of `fluid` (which must be
    /// declared `Thermal::Fixed`; its value is replaced by the interface
    /// temperature) with side `solid_side = (axis, side)` of `solid`.
    /// Fluid axes x and z map to solid axes 0 and 1. `rho_cp` is the
    /// fluid's volumetric heat capacity (J m⁻³ K⁻¹), so that its thermal
    /// conductivity is ρ c_p κ. `solid_sides` holds the conditions of the
    /// solid's other sides (the interface entry is ignored).
    pub fn new(
        fluid: Boussinesq,
        solid: ConductionBlock,
        rho_cp: f64,
        fluid_wall: (usize, usize),
        solid_side: (usize, usize),
        solid_sides: [[SolidSide; 2]; 2],
    ) -> Self {
        let n = fluid.cells();
        assert!(n[1] == 1, "the fluid must be 2-D in the (x, z) plane");
        assert!(fluid_wall.0 == 0 || fluid_wall.0 == 2);
        assert_eq!(
            fluid_wall.0 / 2,
            solid_side.0,
            "interface normals must agree"
        );
        let tangential = 2 - fluid_wall.0;
        let ns = solid.cells()[1 - solid_side.0];
        assert_eq!(n[tangential], ns, "interface grids must match");
        let hf = fluid.spacing_si()[tangential];
        let hs = solid.spacing()[1 - solid_side.0];
        assert!((hf - hs).abs() <= 1e-12 * hf, "interface grids must match");
        assert!(rho_cp > 0.0);
        let mut s = Self {
            fluid,
            solid,
            rho_cp,
            fluid_wall,
            solid_side,
            solid_sides,
            wall_temp: vec![0.0; ns],
        };
        s.update_wall_temperature();
        s
    }

    /// The fluid.
    pub fn fluid(&self) -> &Boussinesq {
        &self.fluid
    }

    /// The solid.
    pub fn solid(&self) -> &ConductionBlock {
        &self.solid
    }

    /// Current interface temperature per face, K.
    pub fn interface_temperature(&self) -> &[f64] {
        &self.wall_temp
    }

    /// Fluid thermal conductivity ρ c_p κ, W m⁻¹ K⁻¹.
    pub fn fluid_conductivity(&self) -> f64 {
        self.rho_cp * self.fluid.fluid().kappa
    }

    /// Total heat of fluid and solid, J per metre of depth.
    pub fn heat_content(&self) -> f64 {
        self.rho_cp * self.fluid.heat_content() / self.depth() + self.solid.heat_content()
    }

    fn depth(&self) -> f64 {
        self.fluid.spacing_si()[1]
    }

    /// Interface temperature from the cells on both sides.
    fn update_wall_temperature(&mut self) {
        let (d, side) = self.fluid_wall;
        let n = self.fluid.cells();
        let gf = 2.0 * self.fluid_conductivity() / self.fluid.spacing_si()[d];
        let gs = self.solid.half_cell_conductance(self.solid_side.0);
        let ts = self
            .solid
            .boundary_cells(self.solid_side.0, self.solid_side.1);
        let edge = if side == 0 { 1 } else { n[d] };
        for (m, tw) in self.wall_temp.iter_mut().enumerate() {
            let mut p = [1; 3];
            p[d] = edge;
            p[2 - d] = m + 1;
            let tf = self.fluid.temperature(p);
            *tw = (gf * tf + gs * ts[m]) / (gf + gs);
        }
        self.fluid
            .set_wall_temperature(d, side, Some(&self.wall_temp));
    }

    /// One coupled step at the fluid's stable time step.
    pub fn step(&mut self) -> ConvectionStep {
        let dt = self.fluid.stable_time_step().value;
        self.step_by(dt)
    }

    /// One coupled step of length `dt` (s), which must not exceed the
    /// fluid's stable step.
    pub fn step_by(&mut self, dt: f64) -> ConvectionStep {
        self.update_wall_temperature();
        self.fluid.step(Time::new::<second>(dt));
        let scale = self.rho_cp / self.depth();
        let (d, side) = self.fluid_wall;
        let interface: Vec<f64> = self
            .fluid
            .wall_heat(d, side)
            .iter()
            .map(|q| q * scale)
            .collect();
        let mut fluid_walls = [[0.0; 2]; 3];
        for (dd, walls) in fluid_walls.iter_mut().enumerate() {
            if dd == 1 {
                continue;
            }
            for (w, total) in walls.iter_mut().enumerate() {
                *total = self.fluid.wall_heat(dd, w).iter().sum::<f64>() * scale;
            }
        }
        let face = self.solid.spacing()[1 - self.solid_side.0];
        let flux: Vec<f64> = interface.iter().map(|q| -q / (dt * face)).collect();
        let mut sides = [[BlockSide::Insulated; 2]; 2];
        for (a, pair) in sides.iter_mut().enumerate() {
            for (s, cond) in pair.iter_mut().enumerate() {
                *cond = if (a, s) == self.solid_side {
                    BlockSide::Flux(&flux)
                } else {
                    match self.solid_sides[a][s] {
                        SolidSide::Insulated => BlockSide::Insulated,
                        SolidSide::Temperature(t) => BlockSide::Temperature(t),
                    }
                };
            }
        }
        let heat = self.solid.advance(dt, sides);
        let solid_sides = [0, 1].map(|a| [0, 1].map(|s| heat[a][s].iter().sum::<f64>()));
        ConvectionStep {
            dt,
            interface,
            fluid_walls,
            solid_sides,
        }
    }
}
