//! Conservative finite-volume solver for the compressible Euler and
//! Navier–Stokes equations on a uniform Cartesian grid.
//!
//! ```text
//! ∂U/∂t + ∇·(F_inv(U) − F_visc(U, ∇U)) = S(U, x, t)
//! U = (ρ, ρu, ρv, ρw, E),  E = ρe + ½ρ|u|²
//! F_inv  = (ρu, ρu⊗u + pI, (E + p)u)
//! F_visc = (0, τ, τ·u − q)
//! τ = μ(∇u + ∇uᵀ − ⅔(∇·u)I)   (Newtonian fluid, Stokes' hypothesis)
//! q = −k∇T                   (Fourier's law)
//! ```
//!
//! Space: cell averages, MUSCL reconstruction of primitive variables, HLLC
//! fluxes, second-order central viscous fluxes. Time: the three-stage,
//! third-order strong-stability-preserving Runge–Kutta method of Shu &
//! Osher (1988). Because every update is a difference of face fluxes, mass,
//! momentum and energy change only through boundary fluxes and source
//! terms (exactly, up to floating-point rounding).
//!
//! Model card: `docs/models/compressible-flow.md`.

use crate::eos::EquationOfState;
use crate::flux::{hllc, reconstruct, to_conserved, to_primitive, Cons, Limiter, Prim};
use crate::grid::{Grid, NG};
use crate::transport::Transport;
use rayon::prelude::*;
use worldsim_units::prelude::*;
use worldsim_units::si::{
    energy::joule, length::meter, mass::kilogram, mass_density::kilogram_per_cubic_meter,
    momentum::kilogram_meter_per_second, pressure::pascal, time::second,
    velocity::meter_per_second,
};

/// Flow state at a point, in SI quantities.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Primitive {
    /// Mass density.
    pub density: MassDensity,
    /// Velocity components (x, y, z).
    pub velocity: [Velocity; 3],
    /// Static pressure.
    pub pressure: Pressure,
}

impl Primitive {
    /// Builds a state from SI numbers: kg m⁻³, m s⁻¹, Pa.
    pub fn from_si(rho: f64, u: [f64; 3], p: f64) -> Self {
        Self {
            density: MassDensity::new::<kilogram_per_cubic_meter>(rho),
            velocity: u.map(Velocity::new::<meter_per_second>),
            pressure: Pressure::new::<pascal>(p),
        }
    }

    pub(crate) fn raw(&self) -> Prim {
        [
            self.density.value,
            self.velocity[0].value,
            self.velocity[1].value,
            self.velocity[2].value,
            self.pressure.value,
        ]
    }

    pub(crate) fn from_raw(w: &Prim) -> Self {
        Self::from_si(w[0], [w[1], w[2], w[3]], w[4])
    }
}

/// Condition on one face of the domain, applied through ghost cells.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Boundary {
    /// Periodic; must be set on both faces of a direction.
    Periodic,
    /// Zero-gradient extrapolation. Non-reflecting for waves leaving
    /// normally; not exact for oblique or incoming waves.
    Outflow,
    /// Impermeable inviscid wall: normal velocity mirrored, tangential
    /// velocity, density and pressure reflected. Adiabatic.
    SlipWall,
    /// Impermeable no-slip wall moving tangentially with the given velocity
    /// (its normal component must be zero). Adiabatic: zero heat flux.
    NoSlipWall {
        /// Wall velocity.
        velocity: [Velocity; 3],
    },
    /// Prescribed external state (supersonic inflow, far field, or an
    /// exact solution in verification tests).
    Fixed(Primitive),
}

/// Pointwise source term S(U, x, t), for example gravity or chemical heat
/// release. Coupled models implement this trait.
pub trait SourceTerm: Sync {
    /// Adds the source density (per unit volume per unit time) for the cell
    /// at `x` (m) with primitive `w` and conserved `u` (see [`crate::flux`])
    /// to `s`: kg m⁻³ s⁻¹, N m⁻³, W m⁻³.
    fn add(&self, t: f64, x: [f64; 3], w: &Prim, u: &Cons, s: &mut Cons);
}

/// Uniform gravitational acceleration g: S = (0, ρg, ρ u·g).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct UniformGravity {
    g: [f64; 3],
}

impl UniformGravity {
    /// Constant acceleration field.
    pub fn new(g: [Acceleration; 3]) -> Self {
        Self {
            g: g.map(|a| a.value),
        }
    }
}

impl SourceTerm for UniformGravity {
    fn add(&self, _t: f64, _x: [f64; 3], w: &Prim, _u: &Cons, s: &mut Cons) {
        let rho = w[0];
        for d in 0..3 {
            s[1 + d] += rho * self.g[d];
            s[4] += rho * w[1 + d] * self.g[d];
        }
    }
}

/// Domain integrals of the conserved variables.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Totals {
    /// Total mass.
    pub mass: Mass,
    /// Total momentum.
    pub momentum: [Momentum; 3],
    /// Total energy (internal + kinetic).
    pub energy: Energy,
}

/// A cell left the physical state space (ρ ≤ 0, p ≤ 0 or not finite).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NonPhysicalState {
    /// Interior index of the offending cell.
    pub cell: [usize; 3],
    /// Simulation time of the stage that produced it, s.
    pub time: f64,
}

/// Finite-volume flow solver. See the module documentation.
pub struct FlowSolver<E: EquationOfState> {
    grid: Grid,
    eos: E,
    bc: [[Boundary; 2]; 3],
    limiter: Limiter,
    cfl: f64,
    transport: Option<Box<dyn Transport>>,
    sources: Vec<Box<dyn SourceTerm>>,
    t: f64,
    u: Vec<Cons>,
    u0: Vec<Cons>,
    rhs: Vec<Cons>,
    prim: Vec<Prim>,
    temp: Vec<f64>,
    faces: Vec<Cons>,
}

impl<E: EquationOfState> FlowSolver<E> {
    /// Solver on `grid` with closure `eos` and boundary conditions
    /// `bc[d] = [lower, upper]` for each direction d. Inactive directions
    /// ignore their boundary conditions. Defaults: MC limiter, CFL 0.4,
    /// inviscid. The state starts as all zeros: call [`Self::initialize`].
    pub fn new(grid: Grid, eos: E, bc: [[Boundary; 2]; 3]) -> Self {
        for d in 0..3 {
            if grid.active(d) {
                let periodic = bc[d].map(|b| b == Boundary::Periodic);
                assert!(
                    periodic[0] == periodic[1],
                    "direction {d}: periodic on one side only"
                );
                for b in bc[d] {
                    if let Boundary::NoSlipWall { velocity } = b {
                        assert!(velocity[d].value == 0.0, "wall velocity must be tangential");
                    }
                }
            }
        }
        let n = grid.len_padded();
        Self {
            grid,
            eos,
            bc,
            limiter: Limiter::MonotonizedCentral,
            cfl: 0.4,
            transport: None,
            sources: Vec::new(),
            t: 0.0,
            u: vec![[0.0; 5]; n],
            u0: vec![[0.0; 5]; n],
            rhs: vec![[0.0; 5]; n],
            prim: vec![[0.0; 5]; n],
            temp: vec![0.0; n],
            faces: Vec::new(),
        }
    }

    /// Sets the reconstruction limiter.
    pub fn with_limiter(mut self, limiter: Limiter) -> Self {
        self.limiter = limiter;
        self
    }

    /// Sets the Courant number used by [`Self::stable_time_step`]. SSP-RK3
    /// with a TVD spatial operator is stable for CFL ≤ 1 in 1-D; values of
    /// 0.3–0.5 are usual in 2-D and 3-D with MUSCL (Toro 2009, §16.2).
    pub fn with_cfl(mut self, cfl: f64) -> Self {
        assert!(cfl > 0.0 && cfl <= 1.0);
        self.cfl = cfl;
        self
    }

    /// Enables viscous stresses and heat conduction (Navier–Stokes).
    pub fn with_transport(mut self, transport: impl Transport + 'static) -> Self {
        self.transport = Some(Box::new(transport));
        self
    }

    /// Adds a source term.
    pub fn add_source(&mut self, s: impl SourceTerm + 'static) {
        self.sources.push(Box::new(s));
    }

    /// The grid.
    pub fn grid(&self) -> &Grid {
        &self.grid
    }

    /// The equation of state.
    pub fn eos(&self) -> &E {
        &self.eos
    }

    /// Current simulation time.
    pub fn time(&self) -> Time {
        Time::new::<second>(self.t)
    }

    /// Sets the state of every cell from its centre position.
    pub fn initialize(&mut self, f: impl Fn([Length; 3]) -> Primitive) {
        let g = self.grid.clone();
        g.for_each_interior(|ijk| {
            let w = f(g.cell_center(ijk)).raw();
            self.u[g.idx(ijk)] = to_conserved(&self.eos, &w);
        });
    }

    /// Sets the conserved cell averages directly (kg m⁻³, kg m⁻² s⁻¹, J m⁻³),
    /// for example from exact cell averages of a reference solution.
    pub fn initialize_conserved(&mut self, f: impl Fn([usize; 3]) -> Cons) {
        let g = self.grid.clone();
        g.for_each_interior(|ijk| self.u[g.idx(ijk)] = f(ijk));
    }

    /// Primitive state of interior cell `ijk`.
    pub fn primitive(&self, ijk: [usize; 3]) -> Primitive {
        Primitive::from_raw(&self.primitive_si(ijk))
    }

    /// Primitive state (ρ, u, v, w, p) of interior cell `ijk` in SI numbers.
    pub fn primitive_si(&self, ijk: [usize; 3]) -> Prim {
        to_primitive(&self.eos, &self.u[self.grid.idx(ijk)])
    }

    /// Conserved cell average of interior cell `ijk` in SI numbers.
    pub fn conserved_si(&self, ijk: [usize; 3]) -> Cons {
        self.u[self.grid.idx(ijk)]
    }

    /// Integrals of mass, momentum and energy over the domain.
    pub fn totals(&self) -> Totals {
        let mut s = [0.0; 5];
        self.grid.for_each_interior(|ijk| {
            let u = &self.u[self.grid.idx(ijk)];
            for q in 0..5 {
                s[q] += u[q];
            }
        });
        let v = self.grid.cell_volume().value;
        Totals {
            mass: Mass::new::<kilogram>(s[0] * v),
            momentum: [1, 2, 3].map(|q| Momentum::new::<kilogram_meter_per_second>(s[q] * v)),
            energy: Energy::new::<joule>(s[4] * v),
        }
    }

    /// Largest stable time step for the current state: the convective limit
    /// Δt ≤ CFL / Σ_d (|u_d| + c)/Δx_d and, with transport, the diffusive
    /// limit Δt ≤ CFL / Σ_d 2ν/Δx_d² with ν = max(4μ/3, k/c_v)/ρ.
    pub fn stable_time_step(&self) -> Time {
        let mut worst: f64 = 0.0;
        self.grid.for_each_interior(|ijk| {
            let w = to_primitive(&self.eos, &self.u[self.grid.idx(ijk)]);
            let c = self.eos.sound_speed(w[0], w[4]);
            let mut conv = 0.0;
            let mut diff = 0.0;
            let nu = self.transport.as_ref().map(|tr| {
                let t = self.eos.temperature(w[0], w[4]);
                let mu = tr.viscosity(t);
                let k = tr.conductivity(t, self.eos.cp(w[0], w[4]));
                (4.0 / 3.0 * mu).max(k / self.eos.cv(w[0], w[4])) / w[0]
            });
            for d in 0..3 {
                if self.grid.active(d) {
                    let h = self.grid.dx[d];
                    conv += (w[1 + d].abs() + c) / h;
                    if let Some(nu) = nu {
                        diff += 2.0 * nu / (h * h);
                    }
                }
            }
            worst = worst.max(conv).max(diff);
        });
        Time::new::<second>(self.cfl / worst)
    }

    /// Advances to `t_end` with stable steps, the last one shortened to land
    /// exactly. Returns the number of steps taken.
    pub fn advance_to(&mut self, t_end: Time) -> Result<usize, NonPhysicalState> {
        let t_end = t_end.value;
        let mut steps = 0;
        while self.t < t_end {
            let dt = self.stable_time_step().value.min(t_end - self.t);
            self.step(Time::new::<second>(dt))?;
            if t_end - self.t < 1e-14 * t_end.abs().max(1.0) {
                self.t = t_end;
            }
            steps += 1;
        }
        Ok(steps)
    }

    /// One SSP-RK3 step (Shu & Osher 1988, eq. 2.18; Gottlieb, Shu & Tadmor
    /// 2001, eq. 4.2):
    /// U¹ = Uⁿ + Δt L(Uⁿ); U² = ¾Uⁿ + ¼(U¹ + Δt L(U¹));
    /// Uⁿ⁺¹ = ⅓Uⁿ + ⅔(U² + Δt L(U²)).
    pub fn step(&mut self, dt: Time) -> Result<(), NonPhysicalState> {
        let dt = dt.value;
        let t0 = self.t;
        self.u0.copy_from_slice(&self.u);
        let stages = [
            (0.0, 1.0, 0.0),
            (0.75, 0.25, 1.0),
            (1.0 / 3.0, 2.0 / 3.0, 0.5),
        ];
        for (a, b, c) in stages {
            self.evaluate_rhs(t0 + c * dt)?;
            let g = &self.grid;
            let (u, u0, rhs) = (&mut self.u, &self.u0, &self.rhs);
            g.for_each_interior(|ijk| {
                let i = g.idx(ijk);
                for q in 0..5 {
                    u[i][q] = a * u0[i][q] + b * (u[i][q] + dt * rhs[i][q]);
                }
            });
        }
        self.t = t0 + dt;
        self.check_physical(self.t)
    }

    fn check_physical(&self, t: f64) -> Result<(), NonPhysicalState> {
        let mut bad = None;
        self.grid.for_each_interior(|ijk| {
            if bad.is_none() {
                let w = to_primitive(&self.eos, &self.u[self.grid.idx(ijk)]);
                if !(w[0] > 0.0 && w[4] > 0.0 && w.iter().all(|v| v.is_finite())) {
                    bad = Some(NonPhysicalState { cell: ijk, time: t });
                }
            }
        });
        bad.map_or(Ok(()), Err)
    }

    /// Fills `self.rhs` with L(U) = −∇·F + S for the current `self.u`.
    fn evaluate_rhs(&mut self, t: f64) -> Result<(), NonPhysicalState> {
        let g = &self.grid;
        // 1. Primitives of interior cells.
        {
            let (prim, u, eos) = (&mut self.prim, &self.u, &self.eos);
            g.for_each_interior(|ijk| {
                let i = g.idx(ijk);
                prim[i] = to_primitive(eos, &u[i]);
            });
        }
        self.check_stage(t)?;
        // 2. Ghost cells.
        fill_ghosts(&self.grid, &self.bc, &mut self.prim);
        let g = &self.grid;
        // 3. Temperatures (needed only for heat conduction).
        if self.transport.is_some() {
            for (t, w) in self.temp.iter_mut().zip(&self.prim) {
                if w[0] > 0.0 {
                    *t = self.eos.temperature(w[0], w[4]);
                }
            }
        }
        for r in self.rhs.iter_mut() {
            *r = [0.0; 5];
        }
        // 4. Flux differences, direction by direction. Face fluxes of each
        //    grid line are computed in parallel into their own slots, then
        //    summed into cells serially, so the result does not depend on
        //    thread scheduling (docs/determinism.md).
        for d in 0..3 {
            if !g.active(d) {
                continue;
            }
            let s = g.stride[d];
            let inv_dx = 1.0 / g.dx[d];
            let (e1, e2) = ((d + 1) % 3, (d + 2) % 3);
            let mut bases = Vec::with_capacity(g.n[e1] * g.n[e2]);
            for b in 0..g.n[e2] {
                for a in 0..g.n[e1] {
                    let mut p = [0; 3];
                    p[e1] = a + g.ng[e1];
                    p[e2] = b + g.ng[e2];
                    bases.push(g.pidx(p));
                }
            }
            let nf = g.n[d] + 1;
            self.faces.resize(bases.len() * nf, [0.0; 5]);
            let (prim, temp, eos, limiter) = (&self.prim, &self.temp, &self.eos, self.limiter);
            let transport = self.transport.as_deref();
            self.faces
                .par_chunks_mut(nf)
                .zip(bases.par_iter())
                .for_each(|(out, &base)| {
                    for (f, flux) in out.iter_mut().enumerate() {
                        let il = base + (NG + f - 1) * s;
                        let ir = il + s;
                        let st = [&prim[il - s], &prim[il], &prim[ir], &prim[ir + s]];
                        let (wl, wr) = reconstruct(limiter, st);
                        let (mut fl, _) = hllc(eos, &wl, &wr, d);
                        if let Some(tr) = transport {
                            let fv = viscous_flux(g, eos, tr, prim, temp, il, ir, d);
                            for q in 0..5 {
                                fl[q] -= fv[q];
                            }
                        }
                        *flux = fl;
                    }
                });
            for (line, &base) in self.faces.chunks(nf).zip(&bases) {
                for (f, flux) in line.iter().enumerate() {
                    let il = base + (NG + f - 1) * s;
                    let ir = il + s;
                    if f >= 1 {
                        for q in 0..5 {
                            self.rhs[il][q] -= flux[q] * inv_dx;
                        }
                    }
                    if f < g.n[d] {
                        for q in 0..5 {
                            self.rhs[ir][q] += flux[q] * inv_dx;
                        }
                    }
                }
            }
        }
        // 5. Sources.
        if !self.sources.is_empty() {
            let (rhs, prim, u, sources) = (&mut self.rhs, &self.prim, &self.u, &self.sources);
            g.for_each_interior(|ijk| {
                let i = g.idx(ijk);
                let x = g.center_raw(ijk);
                for src in sources {
                    src.add(t, x, &prim[i], &u[i], &mut rhs[i]);
                }
            });
        }
        Ok(())
    }

    fn check_stage(&self, t: f64) -> Result<(), NonPhysicalState> {
        let mut bad = None;
        self.grid.for_each_interior(|ijk| {
            if bad.is_none() {
                let w = &self.prim[self.grid.idx(ijk)];
                if !(w[0] > 0.0 && w[4] > 0.0 && w.iter().all(|v| v.is_finite())) {
                    bad = Some(NonPhysicalState { cell: ijk, time: t });
                }
            }
        });
        bad.map_or(Ok(()), Err)
    }

    /// Cell-centre coordinates of interior cell `ijk`, m.
    pub fn cell_center_si(&self, ijk: [usize; 3]) -> [f64; 3] {
        self.grid.center_raw(ijk)
    }

    /// Cell widths, m.
    pub fn spacing_si(&self) -> [f64; 3] {
        self.grid.dx
    }

    /// Lower corner of the domain.
    pub fn lower(&self) -> [Length; 3] {
        self.grid.lower.map(Length::new::<meter>)
    }
}

/// Viscous flux (0, τ_d·, τ_d·u − q_d) through the face between padded
/// cells `il` and `ir = il + stride[d]`.
///
/// Normal derivatives are the two-point difference across the face;
/// tangential derivatives average the central differences of the two
/// adjacent cells. Both are second-order accurate at the face centre
/// (Blazek, *Computational Fluid Dynamics: Principles and Applications*,
/// 3rd ed., Elsevier (2015), §4.4.1). Face μ and k use the mean temperature.
#[allow(clippy::too_many_arguments)]
fn viscous_flux<E: EquationOfState>(
    g: &Grid,
    eos: &E,
    tr: &dyn Transport,
    prim: &[Prim],
    temp: &[f64],
    il: usize,
    ir: usize,
    d: usize,
) -> Cons {
    // grad[c][e] = ∂φ_c/∂x_e at the face, φ = (u, v, w, T).
    let val = |i: usize, c: usize| if c < 3 { prim[i][1 + c] } else { temp[i] };
    let mut grad = [[0.0; 3]; 4];
    for c in 0..4 {
        for e in 0..3 {
            if !g.active(e) {
                continue;
            }
            grad[c][e] = if e == d {
                (val(ir, c) - val(il, c)) / g.dx[d]
            } else {
                let s = g.stride[e];
                ((val(il + s, c) - val(il - s, c)) + (val(ir + s, c) - val(ir - s, c)))
                    / (4.0 * g.dx[e])
            };
        }
    }
    let wf: Prim = [0, 1, 2, 3, 4].map(|q| 0.5 * (prim[il][q] + prim[ir][q]));
    let tf = 0.5 * (temp[il] + temp[ir]);
    let mu = tr.viscosity(tf);
    let k = tr.conductivity(tf, eos.cp(wf[0], wf[4]));
    let div = grad[0][0] + grad[1][1] + grad[2][2];
    let mut f = [0.0; 5];
    let mut work = 0.0;
    for j in 0..3 {
        let mut tau = mu * (grad[d][j] + grad[j][d]);
        if j == d {
            tau -= 2.0 / 3.0 * mu * div;
        }
        f[1 + j] = tau;
        work += tau * wf[1 + j];
    }
    f[4] = work + k * grad[3][d];
    f
}

/// Fills ghost cells of `prim` from the boundary conditions. Directions are
/// processed in order x, y, z, each over the ghost range of the previous
/// ones, so edge and corner ghosts are filled too.
fn fill_ghosts(g: &Grid, bc: &[[Boundary; 2]; 3], prim: &mut [Prim]) {
    for d in 0..3 {
        if !g.active(d) {
            continue;
        }
        let (e1, e2) = ((d + 1) % 3, (d + 2) % 3);
        let range = |e: usize| {
            if e < d {
                0..g.padded[e]
            } else {
                g.ng[e]..g.ng[e] + g.n[e]
            }
        };
        let n = g.n[d];
        let s = g.stride[d];
        for b in range(e2) {
            for a in range(e1) {
                let mut p = [0; 3];
                p[e1] = a;
                p[e2] = b;
                let base = g.pidx(p);
                for (side, bnd) in bc[d].iter().enumerate() {
                    for layer in 1..=NG {
                        let (ghost, mirror, periodic, nearest) = if side == 0 {
                            (NG - layer, NG + layer - 1, NG + n - layer, NG)
                        } else {
                            (
                                NG + n - 1 + layer,
                                NG + n - layer,
                                NG + layer - 1,
                                NG + n - 1,
                            )
                        };
                        let gi = base + ghost * s;
                        prim[gi] = match bnd {
                            Boundary::Periodic => prim[base + periodic * s],
                            Boundary::Outflow => prim[base + nearest * s],
                            Boundary::SlipWall => {
                                let mut w = prim[base + mirror * s];
                                w[1 + d] = -w[1 + d];
                                w
                            }
                            Boundary::NoSlipWall { velocity } => {
                                let mut w = prim[base + mirror * s];
                                for c in 0..3 {
                                    w[1 + c] = 2.0 * velocity[c].value - w[1 + c];
                                }
                                w
                            }
                            Boundary::Fixed(state) => state.raw(),
                        };
                    }
                }
            }
        }
    }
}
