//! Incompressible Navier–Stokes with the Oberbeck–Boussinesq buoyancy
//! approximation, in a vertical 2-D plane (x horizontal, z up).
//!
//! ```text
//! ∇·u = 0
//! ∂u/∂t + ∇·(u⊗u) = −∇p/ρ₀ + ν∇²u + gβ(T − T₀) ẑ
//! ∂T/∂t + ∇·(uT)  = κ∇²T
//! ```
//!
//! This is the low-Mach-number limit of the compressible equations for
//! flows with small density variations (Oberbeck 1879; Boussinesq 1903;
//! Spiegel & Veronis, Astrophys. J. 131, 442–447 (1960),
//! doi:10.1086/146849; Gray & Giorgini, Int. J. Heat Mass Transfer 19,
//! 545–551 (1976), doi:10.1016/0017-9310(76)90168-X). Sound waves are
//! filtered out, so the time step is set by the flow speed instead of the
//! sound speed: the standard dynamical core for ocean and shallow
//! atmospheric convection.
//!
//! Discretisation: staggered marker-and-cell grid (Harlow & Welch, Phys.
//! Fluids 8, 2182–2189 (1965), doi:10.1063/1.1761178) with second-order
//! central differences in divergence form, which conserves momentum and,
//! for divergence-free fields, kinetic energy in the absence of viscosity
//! (Morinishi, Lund, Vasilyev & Moin, J. Comput. Phys. 143, 90–124 (1998),
//! doi:10.1006/jcph.1998.5962). Time: SSP-RK3 (Shu & Osher 1988) with an
//! exact projection onto divergence-free fields after every stage (Chorin,
//! Math. Comp. 22, 745–762 (1968), doi:10.1090/S0025-5718-1968-0242392-2),
//! which keeps the velocity at the Runge–Kutta order for steady boundary
//! data (Sanderse & Koren, J. Comput. Phys. 231, 3041–3063 (2012),
//! doi:10.1016/j.jcp.2011.11.028).
//!
//! Model card: `docs/models/boussinesq-flow.md`.

use crate::poisson::{Poisson2d, PoissonBc};
use worldsim_units::prelude::*;
use worldsim_units::si::{time::second, velocity::meter_per_second};

/// Thermal condition of a wall.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Thermal {
    /// Fixed temperature (isothermal wall), K.
    Fixed(ThermodynamicTemperature),
    /// No heat flux.
    Adiabatic,
}

/// Condition on one side of the domain.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Side {
    /// Periodic; must be set on both sides of a direction.
    Periodic,
    /// Impermeable no-slip wall sliding tangentially at `velocity`.
    Wall {
        /// Tangential wall velocity (along the wall).
        velocity: Velocity,
        /// Thermal condition.
        thermal: Thermal,
    },
}

impl Side {
    /// A wall at rest.
    pub fn wall(thermal: Thermal) -> Self {
        Side::Wall {
            velocity: Velocity::new::<meter_per_second>(0.0),
            thermal,
        }
    }
}

/// Fluid properties of the Boussinesq model, all at the reference state.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BoussinesqFluid {
    /// Kinematic viscosity ν, m² s⁻¹.
    pub nu: f64,
    /// Thermal diffusivity κ, m² s⁻¹.
    pub kappa: f64,
    /// Thermal expansion coefficient β = −(1/ρ)(∂ρ/∂T)_p, K⁻¹.
    pub beta: f64,
    /// Magnitude of gravity, acting along −z, m s⁻².
    pub g: f64,
    /// Reference temperature T₀, K.
    pub t_ref: f64,
}

impl BoussinesqFluid {
    /// Builds the property set from SI quantities.
    pub fn new(
        nu: KinematicViscosity,
        kappa: DiffusionCoefficient,
        beta: TemperatureCoefficient,
        g: Acceleration,
        t_ref: ThermodynamicTemperature,
    ) -> Self {
        assert!(nu.value >= 0.0 && kappa.value >= 0.0 && g.value >= 0.0 && t_ref.value > 0.0);
        Self {
            nu: nu.value,
            kappa: kappa.value,
            beta: beta.value,
            g: g.value,
            t_ref: t_ref.value,
        }
    }
}

/// Boussinesq flow solver on an `nx × nz` staggered grid.
///
/// Storage: every field is padded by one ghost layer, index (i, j) with
/// cells i = 1..=nx, j = 1..=nz. `u(i, j)` lives on the right face of cell
/// (i, j), `w(i, j)` on its top face, `T(i, j)` at its centre.
pub struct Boussinesq2d {
    nx: usize,
    nz: usize,
    dx: f64,
    dz: f64,
    sides: [[Side; 2]; 2],
    fluid: BoussinesqFluid,
    cfl: f64,
    t: f64,
    u: Vec<f64>,
    w: Vec<f64>,
    temp: Vec<f64>,
    u0: Vec<f64>,
    w0: Vec<f64>,
    temp0: Vec<f64>,
    ru: Vec<f64>,
    rw: Vec<f64>,
    rt: Vec<f64>,
    div: Vec<f64>,
    phi: Vec<f64>,
    poisson: Poisson2d,
}

impl Boussinesq2d {
    /// Domain [0, lx] × [0, lz] with `n = [nx, nz]` cells and boundary
    /// conditions `sides = [[left, right], [bottom, top]]`.
    pub fn new(
        n: [usize; 2],
        size: [Length; 2],
        sides: [[Side; 2]; 2],
        fluid: BoussinesqFluid,
    ) -> Self {
        let [nx, nz] = n;
        assert!(nx >= 2 && nz >= 2);
        let bc = [0, 1].map(|d| {
            let p = sides[d].map(|s| s == Side::Periodic);
            assert!(p[0] == p[1], "direction {d}: periodic on one side only");
            if p[0] {
                PoissonBc::Periodic
            } else {
                PoissonBc::Neumann
            }
        });
        let (dx, dz) = (size[0].value / nx as f64, size[1].value / nz as f64);
        let len = (nx + 2) * (nz + 2);
        let zeros = vec![0.0; len];
        Self {
            nx,
            nz,
            dx,
            dz,
            sides,
            fluid,
            cfl: 0.5,
            t: 0.0,
            u: zeros.clone(),
            w: zeros.clone(),
            temp: vec![fluid.t_ref; len],
            u0: zeros.clone(),
            w0: zeros.clone(),
            temp0: zeros.clone(),
            ru: zeros.clone(),
            rw: zeros.clone(),
            rt: zeros,
            div: vec![0.0; nx * nz],
            phi: vec![0.0; nx * nz],
            poisson: Poisson2d::new(nx, nz, dx, dz, bc),
        }
    }

    /// Sets the Courant number of [`Self::stable_time_step`].
    pub fn with_cfl(mut self, cfl: f64) -> Self {
        assert!(cfl > 0.0 && cfl <= 1.0);
        self.cfl = cfl;
        self
    }

    #[inline]
    fn id(&self, i: usize, j: usize) -> usize {
        j * (self.nx + 2) + i
    }

    fn periodic(&self, d: usize) -> bool {
        self.sides[d][0] == Side::Periodic
    }

    /// Range of interior u faces in x.
    fn u_range(&self) -> std::ops::RangeInclusive<usize> {
        1..=if self.periodic(0) {
            self.nx
        } else {
            self.nx - 1
        }
    }

    /// Range of interior w faces in z.
    fn w_range(&self) -> std::ops::RangeInclusive<usize> {
        1..=if self.periodic(1) {
            self.nz
        } else {
            self.nz - 1
        }
    }

    /// Number of cells.
    pub fn cells(&self) -> [usize; 2] {
        [self.nx, self.nz]
    }

    /// Cell widths (Δx, Δz), m.
    pub fn spacing_si(&self) -> [f64; 2] {
        [self.dx, self.dz]
    }

    /// Current time.
    pub fn time(&self) -> Time {
        Time::new::<second>(self.t)
    }

    /// Sets velocity and temperature from functions of position (m), in
    /// m s⁻¹ and K: `u` is sampled on x-faces, `w` on z-faces, `temp` at
    /// cell centres. The velocity is then projected onto the discretely
    /// divergence-free fields.
    pub fn initialize(
        &mut self,
        u: impl Fn(f64, f64) -> f64,
        w: impl Fn(f64, f64) -> f64,
        temp: impl Fn(f64, f64) -> f64,
    ) {
        let (dx, dz) = (self.dx, self.dz);
        for j in 1..=self.nz {
            for i in 1..=self.nx {
                let (xc, zc) = ((i as f64 - 0.5) * dx, (j as f64 - 0.5) * dz);
                let k = self.id(i, j);
                self.temp[k] = temp(xc, zc);
                self.u[k] = u(i as f64 * dx, zc);
                self.w[k] = w(xc, j as f64 * dz);
            }
        }
        self.zero_boundary_faces();
        self.fill_ghosts();
        self.project();
        self.fill_ghosts();
    }

    /// Normal velocity on wall faces is zero.
    fn zero_boundary_faces(&mut self) {
        let (nx, nz) = (self.nx, self.nz);
        if !self.periodic(0) {
            for j in 0..nz + 2 {
                let (a, b) = (self.id(0, j), self.id(nx, j));
                self.u[a] = 0.0;
                self.u[b] = 0.0;
            }
        }
        if !self.periodic(1) {
            for i in 0..nx + 2 {
                let (a, b) = (self.id(i, 0), self.id(i, nz));
                self.w[a] = 0.0;
                self.w[b] = 0.0;
            }
        }
    }

    /// Fills ghost values from the boundary conditions.
    fn fill_ghosts(&mut self) {
        // x, then z, then x again so that corners are consistent.
        self.fill_x();
        self.fill_z();
        self.fill_x();
    }

    fn fill_x(&mut self) {
        let (nx, nz) = (self.nx, self.nz);
        for j in 0..nz + 2 {
            let (g0, i1, in_, g1) = (
                self.id(0, j),
                self.id(1, j),
                self.id(nx, j),
                self.id(nx + 1, j),
            );
            match (self.sides[0][0], self.sides[0][1]) {
                (Side::Periodic, _) => {
                    for f in [&mut self.u, &mut self.w, &mut self.temp] {
                        f[g0] = f[in_];
                        f[g1] = f[i1];
                    }
                }
                (l, r) => {
                    self.u[g0] = 0.0;
                    self.u[in_] = 0.0;
                    self.u[g1] = 0.0;
                    for (s, g, inner) in [(l, g0, i1), (r, g1, in_)] {
                        if let Side::Wall { velocity, thermal } = s {
                            self.w[g] = 2.0 * velocity.value - self.w[inner];
                            self.temp[g] = match thermal {
                                Thermal::Fixed(tw) => 2.0 * tw.value - self.temp[inner],
                                Thermal::Adiabatic => self.temp[inner],
                            };
                        }
                    }
                }
            }
        }
    }

    fn fill_z(&mut self) {
        let (nx, nz) = (self.nx, self.nz);
        for i in 0..nx + 2 {
            let (g0, j1, jn, g1) = (
                self.id(i, 0),
                self.id(i, 1),
                self.id(i, nz),
                self.id(i, nz + 1),
            );
            match (self.sides[1][0], self.sides[1][1]) {
                (Side::Periodic, _) => {
                    for f in [&mut self.u, &mut self.w, &mut self.temp] {
                        f[g0] = f[jn];
                        f[g1] = f[j1];
                    }
                }
                (b, t) => {
                    self.w[g0] = 0.0;
                    self.w[jn] = 0.0;
                    self.w[g1] = 0.0;
                    for (s, g, inner) in [(b, g0, j1), (t, g1, jn)] {
                        if let Side::Wall { velocity, thermal } = s {
                            self.u[g] = 2.0 * velocity.value - self.u[inner];
                            self.temp[g] = match thermal {
                                Thermal::Fixed(tw) => 2.0 * tw.value - self.temp[inner],
                                Thermal::Adiabatic => self.temp[inner],
                            };
                        }
                    }
                }
            }
        }
    }

    /// Discrete divergence of every cell, s⁻¹, stored in `self.div`.
    fn divergence(&mut self) {
        let (nx, nz) = (self.nx, self.nz);
        for j in 1..=nz {
            for i in 1..=nx {
                let k = self.id(i, j);
                self.div[(j - 1) * nx + (i - 1)] = (self.u[k] - self.u[k - 1]) / self.dx
                    + (self.w[k] - self.w[k - (nx + 2)]) / self.dz;
            }
        }
    }

    /// Largest |∇·u| over the cells, s⁻¹.
    pub fn max_divergence(&mut self) -> f64 {
        self.divergence();
        self.div.iter().fold(0.0, |m, v| m.max(v.abs()))
    }

    /// Projects (u, w) onto discretely divergence-free fields:
    /// solve L φ = D u, then u ← u − G φ (Chorin 1968).
    fn project(&mut self) {
        self.divergence();
        // Remove the rounding-level mean so that the system is solvable.
        let mean = self.div.iter().sum::<f64>() / self.div.len() as f64;
        self.div.iter_mut().for_each(|v| *v -= mean);
        self.poisson.solve(&self.div, &mut self.phi);
        let (nx, nz) = (self.nx, self.nz);
        let phi = |i: usize, j: usize| -> f64 {
            let i = if i > nx { i - nx } else { i };
            let j = if j > nz { j - nz } else { j };
            self.phi[(j - 1) * nx + (i - 1)]
        };
        for j in 1..=nz {
            for i in self.u_range() {
                let k = self.id(i, j);
                self.u[k] -= (phi(i + 1, j) - phi(i, j)) / self.dx;
            }
        }
        for j in self.w_range() {
            for i in 1..=nx {
                let k = self.id(i, j);
                self.w[k] -= (phi(i, j + 1) - phi(i, j)) / self.dz;
            }
        }
    }

    /// Right-hand sides of the momentum (without pressure) and temperature
    /// equations from the current fields (ghosts filled).
    fn evaluate_rhs(&mut self) {
        let (nx, nz, dx, dz) = (self.nx, self.nz, self.dx, self.dz);
        let s = nx + 2;
        let f = self.fluid;
        let (u, w, t) = (&self.u, &self.w, &self.temp);
        let (idx2, idz2) = (1.0 / (dx * dx), 1.0 / (dz * dz));
        for j in 1..=nz {
            for i in self.u_range() {
                let k = j * s + i;
                let ue = 0.5 * (u[k] + u[k + 1]);
                let uw = 0.5 * (u[k - 1] + u[k]);
                let un = 0.5 * (u[k] + u[k + s]);
                let wn = 0.5 * (w[k] + w[k + 1]);
                let us = 0.5 * (u[k - s] + u[k]);
                let ws = 0.5 * (w[k - s] + w[k - s + 1]);
                let adv = (ue * ue - uw * uw) / dx + (wn * un - ws * us) / dz;
                let lap = (u[k + 1] - 2.0 * u[k] + u[k - 1]) * idx2
                    + (u[k + s] - 2.0 * u[k] + u[k - s]) * idz2;
                self.ru[k] = -adv + f.nu * lap;
            }
        }
        for j in self.w_range() {
            for i in 1..=nx {
                let k = j * s + i;
                let we = 0.5 * (w[k] + w[k + 1]);
                let ue = 0.5 * (u[k] + u[k + s]);
                let ww = 0.5 * (w[k - 1] + w[k]);
                let uw = 0.5 * (u[k - 1] + u[k - 1 + s]);
                let wn = 0.5 * (w[k] + w[k + s]);
                let ws = 0.5 * (w[k - s] + w[k]);
                let adv = (ue * we - uw * ww) / dx + (wn * wn - ws * ws) / dz;
                let lap = (w[k + 1] - 2.0 * w[k] + w[k - 1]) * idx2
                    + (w[k + s] - 2.0 * w[k] + w[k - s]) * idz2;
                let buoy = f.g * f.beta * (0.5 * (t[k] + t[k + s]) - f.t_ref);
                self.rw[k] = -adv + f.nu * lap + buoy;
            }
        }
        for j in 1..=nz {
            for i in 1..=nx {
                let k = j * s + i;
                let fe = u[k] * 0.5 * (t[k] + t[k + 1]);
                let fw = u[k - 1] * 0.5 * (t[k - 1] + t[k]);
                let fnn = w[k] * 0.5 * (t[k] + t[k + s]);
                let fs = w[k - s] * 0.5 * (t[k - s] + t[k]);
                let lap = (t[k + 1] - 2.0 * t[k] + t[k - 1]) * idx2
                    + (t[k + s] - 2.0 * t[k] + t[k - s]) * idz2;
                self.rt[k] = -(fe - fw) / dx - (fnn - fs) / dz + f.kappa * lap;
            }
        }
    }

    /// Largest stable step: Δt = CFL · min(1/max(|u|/Δx + |w|/Δz),
    /// 1/(2 max(ν, κ)(1/Δx² + 1/Δz²))). SSP-RK3 is stable for central
    /// advection up to a Courant number √3 and for diffusion up to about
    /// 2.5 (Gottlieb, Shu & Tadmor 2001), so CFL ≤ 1 is safe.
    pub fn stable_time_step(&self) -> Time {
        let mut adv: f64 = 0.0;
        for j in 1..=self.nz {
            for i in 1..=self.nx {
                let k = self.id(i, j);
                adv = adv.max(self.u[k].abs() / self.dx + self.w[k].abs() / self.dz);
            }
        }
        let d = self.fluid.nu.max(self.fluid.kappa)
            * 2.0
            * (1.0 / (self.dx * self.dx) + 1.0 / (self.dz * self.dz));
        Time::new::<second>(self.cfl / adv.max(d).max(f64::MIN_POSITIVE))
    }

    /// One SSP-RK3 step with a projection after every stage.
    pub fn step(&mut self, dt: Time) {
        let dt = dt.value;
        self.u0.copy_from_slice(&self.u);
        self.w0.copy_from_slice(&self.w);
        self.temp0.copy_from_slice(&self.temp);
        for (a, b) in [(0.0, 1.0), (0.75, 0.25), (1.0 / 3.0, 2.0 / 3.0)] {
            self.evaluate_rhs();
            let s = self.nx + 2;
            for j in 1..=self.nz {
                for i in self.u_range() {
                    let k = j * s + i;
                    self.u[k] = a * self.u0[k] + b * (self.u[k] + dt * self.ru[k]);
                }
            }
            for j in self.w_range() {
                for i in 1..=self.nx {
                    let k = j * s + i;
                    self.w[k] = a * self.w0[k] + b * (self.w[k] + dt * self.rw[k]);
                }
            }
            for j in 1..=self.nz {
                for i in 1..=self.nx {
                    let k = j * s + i;
                    self.temp[k] = a * self.temp0[k] + b * (self.temp[k] + dt * self.rt[k]);
                }
            }
            self.fill_ghosts();
            self.project();
            self.fill_ghosts();
        }
        self.t += dt;
    }

    /// Advances to `t_end` with stable steps; returns the number of steps.
    pub fn advance_to(&mut self, t_end: Time) -> usize {
        let t_end = t_end.value;
        let mut n = 0;
        while self.t < t_end {
            let dt = self.stable_time_step().value.min(t_end - self.t);
            self.step(Time::new::<second>(dt));
            if t_end - self.t < 1e-14 * t_end.abs().max(1.0) {
                self.t = t_end;
            }
            n += 1;
        }
        n
    }

    /// x-velocity on the right face of cell (i, j), 1-based cell indices
    /// (i = 0 is the left boundary face), m s⁻¹.
    pub fn u_face(&self, i: usize, j: usize) -> f64 {
        self.u[self.id(i, j)]
    }

    /// z-velocity on the top face of cell (i, j), 1-based (j = 0 is the
    /// bottom boundary face), m s⁻¹.
    pub fn w_face(&self, i: usize, j: usize) -> f64 {
        self.w[self.id(i, j)]
    }

    /// Temperature of cell (i, j), 1-based; index 0 and n + 1 address the
    /// ghost cells, whose mean with the adjacent cell is the wall value, K.
    pub fn temperature(&self, i: usize, j: usize) -> f64 {
        self.temp[self.id(i, j)]
    }

    /// Kinetic energy per unit reference density and unit depth,
    /// ½ ∫ |u|² dx dz, m⁴ s⁻².
    pub fn kinetic_energy(&self) -> f64 {
        let mut e = 0.0;
        for j in 1..=self.nz {
            for i in self.u_range() {
                e += self.u_face(i, j).powi(2);
            }
        }
        for j in self.w_range() {
            for i in 1..=self.nx {
                e += self.w_face(i, j).powi(2);
            }
        }
        0.5 * e * self.dx * self.dz
    }

    /// Momentum per unit reference density and unit depth, ∫ u dx dz, m³ s⁻¹.
    pub fn momentum(&self) -> [f64; 2] {
        let mut p = [0.0; 2];
        for j in 1..=self.nz {
            for i in self.u_range() {
                p[0] += self.u_face(i, j);
            }
        }
        for j in self.w_range() {
            for i in 1..=self.nx {
                p[1] += self.w_face(i, j);
            }
        }
        [p[0] * self.dx * self.dz, p[1] * self.dx * self.dz]
    }

    /// ∫ T dx dz over the domain, K m².
    pub fn heat_content(&self) -> f64 {
        let mut s = 0.0;
        for j in 1..=self.nz {
            for i in 1..=self.nx {
                s += self.temperature(i, j);
            }
        }
        s * self.dx * self.dz
    }
}
