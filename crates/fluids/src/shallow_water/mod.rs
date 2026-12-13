//! Planar shallow-water (Saint-Venant) flow over real terrain: rivers,
//! floodplains, dam breaks and wetting/drying shorelines.
//!
//! Solves the depth-averaged equations with bed slope and Manning friction
//! on a uniform Cartesian grid:
//!
//! ```text
//! ∂h/∂t   + ∇·(h u)                   = 0
//! ∂(hu)/∂t + ∇·(h u⊗u) + ∇(g h²/2)    = −g h ∇z_b − g n² |u| u / h^{1/3}
//! ```
//!
//! The scheme is the second-order hydrostatic reconstruction of Audusse,
//! Bouchut, Bristeau, Klein & Perthame (SIAM J. Sci. Comput. 25, 2004): it
//! keeps a lake at rest exactly at rest over any bed, wet or partly dry, and
//! keeps h ≥ 0. Faces use the HLLC flux of Toro (2001) with Einfeldt wave
//! speeds; time stepping is SSP-RK2 with Manning friction implicit
//! (backward Euler, closed form) at the end of each stage. Model card: `docs/models/shallow-water-planar.md`.
//!
//! The renderer and other consumers read the state through
//! [`ShallowWater::snapshot`], a plain, thread-safe [`WaterField`].
//!
//! ```
//! use worldsim_fluids::shallow_water::{Boundary, ShallowWater};
//! use worldsim_units::prelude::*;
//! use worldsim_units::si::{acceleration::meter_per_second_squared, length::meter, time::second};
//!
//! let m = Length::new::<meter>;
//! // A 10 m × 1 m flume with a dam at x = 5 m, walls all round.
//! let mut sw = ShallowWater::new(
//!     [100, 1],
//!     [m(0.0), m(0.0)],
//!     [m(10.0), m(1.0)],
//!     Acceleration::new::<meter_per_second_squared>(9.81),
//! );
//! sw.set_state(|x, _y, _bed| (if x < 5.0 { 1.0 } else { 0.1 }, 0.0, 0.0));
//! let v0 = sw.volume();
//! sw.advance_to(Time::new::<second>(1.0)).unwrap();
//! assert!(((sw.volume() - v0) / v0).value.abs() < 1e-13);
//! let field = sw.snapshot();
//! assert!(field.sample(7.0, 0.5).unwrap().depth > 0.1);
//! ```

pub mod exact;

use crate::flux::Limiter;
use rayon::prelude::*;
use worldsim_units::prelude::*;
use worldsim_units::si::{
    length::meter, time::second, volume::cubic_meter, volume_rate::cubic_meter_per_second,
};

/// Ghost layers on each side, as needed by the MUSCL stencil.
const NG: usize = 2;

/// Horizontal turbulent (eddy) viscosity of the depth-averaged flow. The
/// depth-averaged momentum equations then carry the stress
/// T_ij = h ν_t (∂u_i/∂x_j + ∂u_j/∂x_i) (Boussinesq eddy viscosity; Wu,
/// Wang & Chiba, Arch. Hydro-Eng. Environ. Mech. 51(2), 2004, eqs. 2–5).
/// Eddies larger than the depth (wakes, shear layers) are resolved by the
/// grid; this closes only the bed-generated, depth-scale turbulence.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Turbulence {
    /// No turbulent stress (inviscid).
    None,
    /// A uniform kinematic eddy viscosity, m² s⁻¹ (for verification).
    Constant(f64),
    /// Parabolic (Elder 1959) model ν_t = α u* h, with the friction
    /// velocity of the Manning bed stress u* = √g n |u| / h^{1/6}. A
    /// logarithmic velocity profile gives the depth mean of the vertical
    /// eddy viscosity κ u* z (1 − z/h), i.e. α = κ/6 ([`Turbulence::elder`]).
    Parabolic {
        /// α (dimensionless).
        alpha: f64,
    },
}

impl Turbulence {
    /// Parabolic model with α = κ/6, κ the von Kármán constant.
    pub fn elder() -> Self {
        Turbulence::Parabolic {
            alpha: crate::surface_layer::VON_KARMAN / 6.0,
        }
    }
}

/// Side of the rectangular domain.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Side {
    /// x = lower x.
    West,
    /// x = upper x.
    East,
    /// y = lower y.
    South,
    /// y = upper y.
    North,
}

impl Side {
    const ALL: [Side; 4] = [Side::West, Side::East, Side::South, Side::North];

    fn index(self) -> usize {
        match self {
            Side::West => 0,
            Side::East => 1,
            Side::South => 2,
            Side::North => 3,
        }
    }
}

/// Boundary condition on one side of the domain.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Boundary {
    /// Impermeable, free-slip wall (mirror state).
    Wall,
    /// Free outflow: zero normal gradient of every variable. Lets waves and
    /// supercritical flow leave; it is not exactly non-reflecting.
    Open,
    /// Periodic; the opposite side must be periodic too.
    Periodic,
    /// Prescribed water-surface elevation η (m, same datum as the bed), with
    /// the normal velocity from the outgoing Riemann invariant u_n − 2c.
    /// Where the bed is above the level the boundary is dry.
    Stage(Length),
    /// Prescribed total inflow through the side (m³ s⁻¹, positive into the
    /// domain). It is shared among wet boundary cells in proportion to their
    /// Manning conveyance h^{5/3}/n; if the whole side is dry it enters
    /// through the lowest boundary cells. Each cell's ghost depth follows
    /// from the outgoing Riemann invariant u_n − 2c (Bristeau & Coussin
    /// 2001).
    Discharge(VolumeRate),
    /// Outflow at normal depth for the given energy (friction) slope S > 0:
    /// each boundary cell discharges q = h^{5/3} √S / n through its face,
    /// the Manning rating of uniform flow at its depth h (Chow 1959 ch. 6;
    /// the "normal depth" downstream boundary of HEC-RAS 2D). Needs n > 0
    /// on the boundary cells. Falls back to [`Boundary::Open`] where the
    /// cell is dry or the outflow is supercritical.
    NormalDepth(f64),
}

/// The state could not be advanced: a depth became negative beyond
/// round-off (time step above the stability limit) or not finite.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NegativeDepth {
    /// Interior cell (i, j).
    pub cell: [usize; 2],
    /// Offending depth, m.
    pub depth: f64,
    /// Time of the step start, s.
    pub time: f64,
}

impl std::fmt::Display for NegativeDepth {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "depth {} m in cell {:?} at t = {} s",
            self.depth, self.cell, self.time
        )
    }
}

impl std::error::Error for NegativeDepth {}

/// Conserved variables (h, hu, hv) on the padded grid.
#[derive(Debug, Clone)]
struct Fields {
    h: Vec<f64>,
    hu: Vec<f64>,
    hv: Vec<f64>,
    /// Imposed unit discharge into the domain (m² s⁻¹) per boundary cell
    /// of each side with a [`Boundary::Discharge`] or
    /// [`Boundary::NormalDepth`]; `None` (or empty) where the Riemann flux
    /// with the ghost state is used.
    qb: [Vec<Option<f64>>; 4],
}

/// Planar shallow-water solver. See the module documentation.
#[derive(Debug, Clone)]
pub struct ShallowWater {
    nx: usize,
    ny: usize,
    /// Padded width.
    px: usize,
    dx: f64,
    dy: f64,
    lower: [f64; 2],
    g: f64,
    bc: [Boundary; 4],
    limiter: Limiter,
    cfl: f64,
    dry: f64,
    /// Bed elevation, padded, m (interior as set).
    z: Vec<f64>,
    /// Bed with ghost cells filled for the current boundaries.
    zg: Vec<f64>,
    /// Manning n per padded cell, s m^{-1/3}.
    manning: Vec<f64>,
    friction: bool,
    turbulence: Turbulence,
    /// Rain rate per padded cell, m s⁻¹ of water depth (≥ 0).
    rain: Vec<f64>,
    raining: bool,
    /// Volume added by rain and [`add_water`](Self::add_water) (net), m³.
    source_volume: f64,
    u: Fields,
    t: f64,
    last_dt: f64,
    residual: f64,
    /// Net volume that entered through the boundaries, m³.
    inflow_volume: f64,
}

/// Per-line result of the flux sweep.
struct LineRhs {
    /// Tendencies (h, q_n, q_t) for interior cells.
    rhs: Vec<[f64; 3]>,
    /// Largest |wave speed| at any face.
    speed: f64,
    /// Mass flux through the first and last face, along +axis, m² s⁻¹.
    boundary_mass_flux: [f64; 2],
}

impl ShallowWater {
    /// Solver on `cells[0] × cells[1]` cells covering the rectangle from
    /// `lower` to `upper`, with gravitational acceleration `gravity`. Starts
    /// with a flat bed at 0 m, no water, walls on every side, minmod
    /// limiter, CFL 0.45, h_dry = 1 µm and no friction.
    pub fn new(
        cells: [usize; 2],
        lower: [Length; 2],
        upper: [Length; 2],
        gravity: Acceleration,
    ) -> Self {
        let [nx, ny] = cells;
        assert!(nx >= 1 && ny >= 1, "need at least one cell per direction");
        let lx = upper[0].value - lower[0].value;
        let ly = upper[1].value - lower[1].value;
        assert!(lx > 0.0 && ly > 0.0, "upper must exceed lower");
        assert!(gravity.value > 0.0, "gravity must be positive");
        let px = nx + 2 * NG;
        let len = px * (ny + 2 * NG);
        let zeros = vec![0.0; len];
        Self {
            nx,
            ny,
            px,
            dx: lx / nx as f64,
            dy: ly / ny as f64,
            lower: [lower[0].value, lower[1].value],
            g: gravity.value,
            bc: [Boundary::Wall; 4],
            limiter: Limiter::VanLeer,
            cfl: 0.45,
            dry: 1e-6,
            z: zeros.clone(),
            zg: zeros.clone(),
            manning: zeros.clone(),
            friction: false,
            turbulence: Turbulence::None,
            u: Fields {
                h: zeros.clone(),
                hu: zeros.clone(),
                hv: zeros,
                qb: Default::default(),
            },
            t: 0.0,
            last_dt: 0.0,
            residual: f64::INFINITY,
            inflow_volume: 0.0,
            rain: vec![0.0; len],
            raining: false,
            source_volume: 0.0,
        }
    }

    /// Sets the boundary condition of one side.
    pub fn with_boundary(mut self, side: Side, bc: Boundary) -> Self {
        self.set_boundary(side, bc);
        self
    }

    /// Sets the boundary condition of one side (for changing it during a
    /// run, e.g. a hydrograph).
    pub fn set_boundary(&mut self, side: Side, bc: Boundary) {
        self.bc[side.index()] = bc;
        self.zg = self.bed_with_ghosts();
    }

    /// Slope limiter of the reconstruction ([`Limiter::FirstOrder`] gives
    /// the first-order scheme of Audusse et al. 2004 §2.1).
    pub fn with_limiter(mut self, limiter: Limiter) -> Self {
        self.limiter = limiter;
        self
    }

    /// Horizontal turbulence closure (default [`Turbulence::None`]).
    pub fn with_turbulence(mut self, turbulence: Turbulence) -> Self {
        if let Turbulence::Constant(nu) = turbulence {
            assert!(nu >= 0.0 && nu.is_finite(), "eddy viscosity must be ≥ 0");
        }
        if let Turbulence::Parabolic { alpha } = turbulence {
            assert!(alpha >= 0.0 && alpha.is_finite(), "α must be ≥ 0");
        }
        self.turbulence = turbulence;
        self
    }

    /// Courant number of the adaptive time step, 0 < CFL ≤ 0.5.
    pub fn with_cfl(mut self, cfl: f64) -> Self {
        assert!(cfl > 0.0 && cfl <= 0.5, "CFL must be in (0, 0.5]");
        self.cfl = cfl;
        self
    }

    /// Depth below which the velocity is taken as zero (numerical cut-off,
    /// see the model card).
    pub fn with_dry_depth(mut self, depth: Length) -> Self {
        assert!(depth.value > 0.0);
        self.dry = depth.value;
        self
    }

    /// Bed elevation from `f(x, y)` at cell centres, x, y and result in m.
    pub fn set_bed(&mut self, f: impl Fn(f64, f64) -> f64) {
        for j in 0..self.ny {
            for i in 0..self.nx {
                let (x, y) = self.centre(i, j);
                let k = self.idx(i, j);
                self.z[k] = f(x, y);
            }
        }
        self.zg = self.bed_with_ghosts();
    }

    /// Manning roughness n (s m⁻¹ᐟ³) from `f(x, y)` at cell centres.
    pub fn set_manning(&mut self, f: impl Fn(f64, f64) -> f64) {
        let mut any = false;
        for j in 0..self.ny {
            for i in 0..self.nx {
                let (x, y) = self.centre(i, j);
                let n = f(x, y);
                assert!(n >= 0.0 && n.is_finite(), "Manning n must be ≥ 0");
                any |= n > 0.0;
                let k = self.idx(i, j);
                self.manning[k] = n;
            }
        }
        self.friction = any;
    }

    /// Water state from `f(x, y, bed) -> (h, u, v)` (m, m s⁻¹) at cell
    /// centres. Resets the clock, the residual and the boundary ledger.
    pub fn set_state(&mut self, f: impl Fn(f64, f64, f64) -> (f64, f64, f64)) {
        for j in 0..self.ny {
            for i in 0..self.nx {
                let (x, y) = self.centre(i, j);
                let k = self.idx(i, j);
                let (h, u, v) = f(x, y, self.z[k]);
                assert!(h >= 0.0 && h.is_finite(), "depth must be ≥ 0");
                self.u.h[k] = h;
                self.u.hu[k] = h * u;
                self.u.hv[k] = h * v;
            }
        }
        self.t = 0.0;
        self.last_dt = 0.0;
        self.residual = f64::INFINITY;
        self.inflow_volume = 0.0;
        self.source_volume = 0.0;
    }

    /// Still water up to the surface elevation `level` wherever the bed is
    /// below it (a lake at rest).
    pub fn set_water_level(&mut self, level: Length) {
        let l = level.value;
        self.set_state(|_, _, z| ((l - z).max(0.0), 0.0, 0.0));
    }

    /// Simulation time.
    pub fn time(&self) -> Time {
        Time::new::<second>(self.t)
    }

    /// Courant number used by the adaptive step.
    pub fn cfl(&self) -> f64 {
        self.cfl
    }

    /// Length of the last step taken.
    pub fn last_time_step(&self) -> Time {
        Time::new::<second>(self.last_dt)
    }

    /// Cell sizes (Δx, Δy).
    pub fn spacing(&self) -> [Length; 2] {
        [Length::new::<meter>(self.dx), Length::new::<meter>(self.dy)]
    }

    /// Number of cells (nx, ny).
    pub fn cells(&self) -> [usize; 2] {
        [self.nx, self.ny]
    }

    /// Water volume in the domain.
    pub fn volume(&self) -> Volume {
        let mut v = 0.0;
        for j in 0..self.ny {
            for i in 0..self.nx {
                v += self.u.h[self.idx(i, j)];
            }
        }
        Volume::new::<cubic_meter>(v * self.dx * self.dy)
    }

    /// Net volume that has entered through the boundaries since
    /// [`set_state`](Self::set_state) (negative if more left than entered).
    pub fn boundary_inflow(&self) -> Volume {
        Volume::new::<cubic_meter>(self.inflow_volume)
    }

    /// Net volume added through the bed and the sky since
    /// [`set_state`](Self::set_state): rain plus [`add_water`](Self::add_water)
    /// (negative when more was removed, e.g. by infiltration).
    pub fn source_volume(&self) -> Volume {
        Volume::new::<cubic_meter>(self.source_volume)
    }

    /// Rain rate from `f(x, y)` at cell centres, m s⁻¹ of water depth
    /// (≥ 0; 1 mm/h = 2.78 × 10⁻⁷ m s⁻¹). It enters the mass equation as a
    /// source inside each Runge–Kutta stage and brings no horizontal
    /// momentum (rain falls vertically), so it slows the water it lands on.
    pub fn set_rain(&mut self, f: impl Fn(f64, f64) -> f64) {
        let mut rates = Vec::with_capacity(self.nx * self.ny);
        for j in 0..self.ny {
            for i in 0..self.nx {
                let (x, y) = self.centre(i, j);
                rates.push(f(x, y));
            }
        }
        self.set_rain_rates(&rates);
    }

    /// Rain rate of every cell, m s⁻¹, row-major `j * nx + i` (as
    /// [`set_rain`](Self::set_rain); used by couplers that compute the
    /// water reaching the surface per cell).
    pub fn set_rain_rates(&mut self, rates: &[f64]) {
        assert_eq!(rates.len(), self.nx * self.ny, "one value per cell");
        let mut any = false;
        for j in 0..self.ny {
            for i in 0..self.nx {
                let r = rates[j * self.nx + i];
                assert!(r >= 0.0 && r.is_finite(), "rain rate must be ≥ 0");
                any |= r > 0.0;
                let k = self.idx(i, j);
                self.rain[k] = r;
            }
        }
        self.raining = any;
    }

    /// Water depth of every cell, m, row-major `j * nx + i` (what an
    /// exchange with the ground can draw on).
    pub fn depths(&self) -> Vec<f64> {
        let mut d = Vec::with_capacity(self.nx * self.ny);
        for j in 0..self.ny {
            for i in 0..self.nx {
                d.push(self.u.h[self.idx(i, j)]);
            }
        }
        d
    }

    /// Adds `change[j * nx + i]` m of water to each cell at once (negative
    /// removes it, e.g. infiltration into the ground); returns the change
    /// actually made. Removal is limited to the water present. Added water
    /// carries no horizontal momentum; removed water takes its own share of
    /// momentum with it (velocity unchanged). The volume enters
    /// [`source_volume`](Self::source_volume).
    pub fn add_water(&mut self, change: &[f64]) -> Vec<f64> {
        assert_eq!(change.len(), self.nx * self.ny, "one value per cell");
        let mut done = Vec::with_capacity(change.len());
        let mut net = 0.0;
        for j in 0..self.ny {
            for i in 0..self.nx {
                let k = self.idx(i, j);
                let c = change[j * self.nx + i];
                assert!(c.is_finite(), "water change must be finite");
                let h = self.u.h[k];
                let applied = c.max(-h);
                let hn = h + applied;
                if applied < 0.0 {
                    let f = if h > 0.0 { hn / h } else { 0.0 };
                    self.u.hu[k] *= f;
                    self.u.hv[k] *= f;
                }
                self.u.h[k] = hn;
                if hn <= self.dry {
                    self.u.hu[k] = 0.0;
                    self.u.hv[k] = 0.0;
                }
                net += applied;
                done.push(applied);
            }
        }
        self.source_volume += net * self.dx * self.dy;
        self.residual = f64::INFINITY;
        done
    }

    /// Steady-state residual of the last step: the largest of
    /// |Δh|/Δt (m s⁻¹) and |Δ(hu)|/Δt, |Δ(hv)|/Δt (m² s⁻², divided by
    /// 1 m s⁻¹ to compare), over all cells. Infinite before the first step.
    pub fn steady_residual(&self) -> f64 {
        self.residual
    }

    /// Plain copy of the current fields for readers (renderer, coupling).
    pub fn snapshot(&self) -> WaterField {
        let n = self.nx * self.ny;
        let mut f = WaterField {
            nx: self.nx,
            ny: self.ny,
            dx: self.dx,
            dy: self.dy,
            x0: self.lower[0] + 0.5 * self.dx,
            y0: self.lower[1] + 0.5 * self.dy,
            time: self.t,
            gravity: self.g,
            dry_depth: self.dry,
            bed: Vec::with_capacity(n),
            depth: Vec::with_capacity(n),
            u: Vec::with_capacity(n),
            v: Vec::with_capacity(n),
        };
        for j in 0..self.ny {
            for i in 0..self.nx {
                let k = self.idx(i, j);
                let h = self.u.h[k];
                let (u, v) = self.velocity(h, self.u.hu[k], self.u.hv[k]);
                f.bed.push(self.z[k]);
                f.depth.push(h);
                f.u.push(u);
                f.v.push(v);
            }
        }
        f
    }

    /// Largest stable time step for the current state.
    pub fn stable_time_step(&self) -> Time {
        let mut s = self.u.clone();
        self.fill_ghosts(&mut s);
        let (_, ax, ay, _) = self.rhs(&s);
        Time::new::<second>(self.dt_from_speeds(ax, ay))
    }

    /// Advances to `t_end` with adaptive steps; returns the number of steps.
    pub fn advance_to(&mut self, t_end: Time) -> Result<usize, NegativeDepth> {
        let t_end = t_end.value;
        let mut steps = 0;
        while self.t < t_end {
            self.advance(Some(t_end - self.t), None)?;
            if t_end - self.t < 1e-14 * t_end.abs().max(1.0) {
                self.t = t_end;
            }
            steps += 1;
        }
        Ok(steps)
    }

    /// Steps with adaptive Δt until the steady residual is below `tol` or
    /// the time reaches `t_max`. Returns whether steady state was reached.
    pub fn run_to_steady(&mut self, tol: f64, t_max: Time) -> Result<bool, NegativeDepth> {
        while self.t < t_max.value {
            self.advance(Some(t_max.value - self.t), None)?;
            if self.residual < tol {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// One step of length `dt` (no stability check beyond positivity).
    pub fn step(&mut self, dt: Time) -> Result<(), NegativeDepth> {
        self.advance(None, Some(dt.value)).map(|_| ())
    }

    // ----------------------------------------------------------------------
    // Internals
    // ----------------------------------------------------------------------

    #[inline]
    fn idx(&self, i: usize, j: usize) -> usize {
        (j + NG) * self.px + i + NG
    }

    fn centre(&self, i: usize, j: usize) -> (f64, f64) {
        (
            self.lower[0] + (i as f64 + 0.5) * self.dx,
            self.lower[1] + (j as f64 + 0.5) * self.dy,
        )
    }

    #[inline]
    fn velocity(&self, h: f64, hu: f64, hv: f64) -> (f64, f64) {
        if h > self.dry {
            (hu / h, hv / h)
        } else {
            (0.0, 0.0)
        }
    }

    fn dt_from_speeds(&self, ax: f64, ay: f64) -> f64 {
        let rate = ax / self.dx + ay / self.dy;
        let mut dt = if rate > 0.0 {
            self.cfl / rate
        } else {
            f64::INFINITY
        };
        if self.raining {
            // Rain can raise still or dry cells to a depth h = R Δt within
            // the step, with gravity waves at √(g R Δt) that the speeds
            // above do not yet see: also require
            // Δt √(g R_max Δt) Σ 1/Δ ≤ CFL.
            let r_max = self.rain.iter().cloned().fold(0.0, f64::max);
            let (sx, sy) = self.inert_axes();
            let inv = if sx { 0.0 } else { 1.0 / self.dx } + if sy { 0.0 } else { 1.0 / self.dy };
            if inv > 0.0 {
                dt = dt.min((self.cfl / ((self.g * r_max).sqrt() * inv)).powf(2.0 / 3.0));
            }
        }
        dt
    }

    /// Step bound from the acceleration by the surface slope: water at
    /// rest under a slope |∇η| gains g |∇η| Δt of speed in one step, which
    /// the speed-based limit cannot see (thin sheets on slopes, e.g. rain
    /// on dry ground, start from rest and are held back only by friction
    /// applied in the split half steps). Requiring that this speed moves
    /// water at most CFL cells, g |∇η| Δt² / Δ ≤ CFL, keeps such sheets
    /// positive. Only pairs of wet neighbours count; a lake at rest gives
    /// no bound.
    fn dt_from_acceleration(&self, s: &Fields) -> f64 {
        let (sx, sy) = self.inert_axes();
        let eta = |k: usize| s.h[k] + self.zg[k];
        let wet = |k: usize| s.h[k] > self.dry;
        let mut worst: f64 = 0.0;
        for j in 0..self.ny {
            for i in 0..self.nx {
                let k = self.idx(i, j);
                if !wet(k) {
                    continue;
                }
                if !sx && i + 1 < self.nx && wet(k + 1) {
                    worst = worst.max((eta(k + 1) - eta(k)).abs() / (self.dx * self.dx));
                }
                if !sy && j + 1 < self.ny && wet(k + self.px) {
                    worst = worst.max((eta(k + self.px) - eta(k)).abs() / (self.dy * self.dy));
                }
            }
        }
        if worst > 0.0 {
            (self.cfl / (self.g * worst)).sqrt()
        } else {
            f64::INFINITY
        }
    }

    /// Step bound of the explicit turbulent stress:
    /// 2 ν_max Δt (1/Δx² + 1/Δy²) ≤ CFL (over the active axes).
    fn dt_from_viscosity(&self, s: &Fields) -> f64 {
        if self.turbulence == Turbulence::None {
            return f64::INFINITY;
        }
        let nu = self.eddy_viscosity(s);
        let nu_max = nu.iter().cloned().fold(0.0, f64::max);
        let (sx, sy) = self.inert_axes();
        let inv = if sx { 0.0 } else { 1.0 / (self.dx * self.dx) }
            + if sy { 0.0 } else { 1.0 / (self.dy * self.dy) };
        if nu_max > 0.0 && inv > 0.0 {
            self.cfl / (2.0 * nu_max * inv)
        } else {
            f64::INFINITY
        }
    }

    /// Eddy viscosity per padded cell, m² s⁻¹: the closure on interior wet
    /// cells, 0 on dry ones, and ghosts copied from the interior cell they
    /// border (faces only).
    fn eddy_viscosity(&self, s: &Fields) -> Vec<f64> {
        let mut nu = vec![0.0; s.h.len()];
        for j in 0..self.ny {
            for i in 0..self.nx {
                let k = self.idx(i, j);
                let h = s.h[k];
                if h <= self.dry {
                    continue;
                }
                nu[k] = match self.turbulence {
                    Turbulence::None => 0.0,
                    Turbulence::Constant(v) => v,
                    Turbulence::Parabolic { alpha } => {
                        let speed = s.hu[k].hypot(s.hv[k]) / h;
                        let ustar = self.g.sqrt() * self.manning[k] * speed / h.powf(1.0 / 6.0);
                        alpha * ustar * h
                    }
                };
            }
        }
        for j in 0..self.ny {
            let (a, b) = (self.idx(0, j), self.idx(self.nx - 1, j));
            nu[a - 1] = nu[a];
            nu[b + 1] = nu[b];
        }
        for i in 0..self.nx {
            let (a, b) = (self.idx(i, 0), self.idx(i, self.ny - 1));
            nu[a - self.px] = nu[a];
            nu[b + self.px] = nu[b];
        }
        nu
    }

    /// Adds the divergence of the turbulent stress
    /// T_ij = h ν_t (∂u_i/∂x_j + ∂u_j/∂x_i) to the momentum tendencies, in
    /// conservative face-flux form (exact discrete momentum conservation):
    /// face-normal derivatives by two-point differences, tangential ones as
    /// the mean of the two cells' central differences, h and ν_t averaged
    /// over the face. A face with a dry side carries no stress (free slip
    /// along shorelines and dry obstacles); a dry transverse neighbour is
    /// replaced by the cell itself.
    fn add_turbulent_stress(&self, s: &Fields, out: &mut [[f64; 3]]) {
        let nu = self.eddy_viscosity(s);
        let (nx, ny, px) = (self.nx, self.ny, self.px);
        let (skip_x, skip_y) = self.inert_axes();
        let wet = |k: usize| s.h[k] > self.dry;
        let vel = |k: usize| {
            if wet(k) {
                (s.hu[k] / s.h[k], s.hv[k] / s.h[k])
            } else {
                (0.0, 0.0)
            }
        };
        // Central differences of (u, v) in x and y on interior cells.
        let mut gx = vec![(0.0, 0.0); s.h.len()];
        let mut gy = vec![(0.0, 0.0); s.h.len()];
        for j in 0..ny {
            for i in 0..nx {
                let k = self.idx(i, j);
                if !wet(k) {
                    continue;
                }
                let c = vel(k);
                let side = |n: usize| if wet(n) { vel(n) } else { c };
                if !skip_x {
                    let (e, w) = (side(k + 1), side(k - 1));
                    gx[k] = ((e.0 - w.0) / (2.0 * self.dx), (e.1 - w.1) / (2.0 * self.dx));
                }
                if !skip_y {
                    let (n, so) = (side(k + px), side(k - px));
                    gy[k] = (
                        (n.0 - so.0) / (2.0 * self.dy),
                        (n.1 - so.1) / (2.0 * self.dy),
                    );
                }
            }
        }
        // A ghost cell stands for its periodic partner, if any; otherwise
        // the boundary face takes the interior cell's derivative alone.
        let x_periodic = self.bc[0] == Boundary::Periodic;
        let y_periodic = self.bc[2] == Boundary::Periodic;
        let partner = |k: usize| -> Option<usize> {
            let (jj, ii) = (k / px, k % px);
            let ii = if (NG..NG + nx).contains(&ii) {
                ii
            } else if x_periodic {
                if ii < NG {
                    ii + nx
                } else {
                    ii - nx
                }
            } else {
                return None;
            };
            let jj = if (NG..NG + ny).contains(&jj) {
                jj
            } else if y_periodic {
                if jj < NG {
                    jj + ny
                } else {
                    jj - ny
                }
            } else {
                return None;
            };
            Some(jj * px + ii)
        };
        // Tangential derivative at a face: mean over its two cells.
        let tangential = |g: &[(f64, f64)], a: usize, b: usize| match (partner(a), partner(b)) {
            (Some(a), Some(b)) => ((g[a].0 + g[b].0) * 0.5, (g[a].1 + g[b].1) * 0.5),
            (Some(a), None) => g[a],
            (None, Some(b)) => g[b],
            (None, None) => (0.0, 0.0),
        };
        if !skip_x {
            let rows: Vec<Vec<[f64; 2]>> = (0..ny)
                .into_par_iter()
                .map(|j| {
                    let mut flux = vec![[0.0; 2]; nx + 1];
                    for (f, fl) in flux.iter_mut().enumerate() {
                        let r = (j + NG) * px + f + NG;
                        let l = r - 1;
                        if !(wet(l) && wet(r)) {
                            continue;
                        }
                        let (ul, ur) = (vel(l), vel(r));
                        let hn = 0.5 * (s.h[l] + s.h[r]) * 0.5 * (nu[l] + nu[r]);
                        let (uy, _) = tangential(&gy, l, r);
                        let ux = (ur.0 - ul.0) / self.dx;
                        let vx = (ur.1 - ul.1) / self.dx;
                        *fl = [hn * 2.0 * ux, hn * (vx + uy)];
                    }
                    flux
                })
                .collect();
            for (j, flux) in rows.iter().enumerate() {
                for i in 0..nx {
                    let o = &mut out[j * nx + i];
                    o[1] += (flux[i + 1][0] - flux[i][0]) / self.dx;
                    o[2] += (flux[i + 1][1] - flux[i][1]) / self.dx;
                }
            }
        }
        if !skip_y {
            let cols: Vec<Vec<[f64; 2]>> = (0..nx)
                .into_par_iter()
                .map(|i| {
                    let mut flux = vec![[0.0; 2]; ny + 1];
                    for (f, fl) in flux.iter_mut().enumerate() {
                        let t = (f + NG) * px + i + NG;
                        let b = t - px;
                        if !(wet(b) && wet(t)) {
                            continue;
                        }
                        let (ub, ut) = (vel(b), vel(t));
                        let hn = 0.5 * (s.h[b] + s.h[t]) * 0.5 * (nu[b] + nu[t]);
                        let (_, vx) = tangential(&gx, b, t);
                        let uy = (ut.0 - ub.0) / self.dy;
                        let vy = (ut.1 - ub.1) / self.dy;
                        *fl = [hn * (uy + vx), hn * 2.0 * vy];
                    }
                    flux
                })
                .collect();
            for (i, flux) in cols.iter().enumerate() {
                for j in 0..ny {
                    let o = &mut out[j * nx + i];
                    o[1] += (flux[j + 1][0] - flux[j][0]) / self.dy;
                    o[2] += (flux[j + 1][1] - flux[j][1]) / self.dy;
                }
            }
        }
    }

    /// Whether the x and y sweeps are skipped (one cell between walls).
    fn inert_axes(&self) -> (bool, bool) {
        let inert = |n: usize, a: Boundary, b: Boundary| {
            n == 1 && a == Boundary::Wall && b == Boundary::Wall
        };
        (
            inert(self.nx, self.bc[0], self.bc[1]),
            inert(self.ny, self.bc[2], self.bc[3]),
        )
    }

    /// One SSP-RK2 step with implicit friction in each stage. Δt is
    /// `dt` if given, else the CFL step capped at `cap`.
    fn advance(&mut self, cap: Option<f64>, dt: Option<f64>) -> Result<f64, NegativeDepth> {
        let old = self.u.clone();
        let mut s0 = self.u.clone();
        self.fill_ghosts(&mut s0);
        let (l0, ax, ay, fb0) = self.rhs(&s0);
        let dt = match dt {
            Some(dt) => dt,
            None => {
                // With no water anywhere the step is bounded only by `cap`.
                let d = self
                    .dt_from_speeds(ax, ay)
                    .min(self.dt_from_acceleration(&s0))
                    .min(self.dt_from_viscosity(&s0));
                cap.map_or(d, |c| d.min(c))
            }
        };
        // Stage 1.
        let mut s1 = s0.clone();
        self.axpy(&mut s1, &l0, dt);
        self.implicit_friction(&mut s1, dt);
        self.check_positive(&mut s1)?;
        self.fill_ghosts(&mut s1);
        let (l1, _, _, fb1) = self.rhs(&s1);
        // Stage 2: ½ s0 + ½ (s1 + Δt L(s1)).
        let mut s2 = s1;
        self.axpy(&mut s2, &l1, dt);
        self.implicit_friction(&mut s2, dt);
        for j in 0..self.ny {
            for i in 0..self.nx {
                let k = self.idx(i, j);
                s2.h[k] = 0.5 * (s0.h[k] + s2.h[k]);
                s2.hu[k] = 0.5 * (s0.hu[k] + s2.hu[k]);
                s2.hv[k] = 0.5 * (s0.hv[k] + s2.hv[k]);
            }
        }
        self.check_positive(&mut s2)?;
        self.inflow_volume += 0.5 * dt * (fb0 + fb1);
        if self.raining {
            let mut r = 0.0;
            for j in 0..self.ny {
                for i in 0..self.nx {
                    r += self.rain[self.idx(i, j)];
                }
            }
            self.source_volume += dt * r * self.dx * self.dy;
        }
        let mut res: f64 = 0.0;
        for j in 0..self.ny {
            for i in 0..self.nx {
                let k = self.idx(i, j);
                res = res
                    .max((s2.h[k] - old.h[k]).abs())
                    .max((s2.hu[k] - old.hu[k]).abs())
                    .max((s2.hv[k] - old.hv[k]).abs());
            }
        }
        self.residual = res / dt;
        self.u = s2;
        self.t += dt;
        self.last_dt = dt;
        Ok(dt)
    }

    fn axpy(&self, s: &mut Fields, l: &[[f64; 3]], dt: f64) {
        for j in 0..self.ny {
            for i in 0..self.nx {
                let k = self.idx(i, j);
                let r = l[j * self.nx + i];
                s.h[k] += dt * r[0];
                s.hu[k] += dt * r[1];
                s.hv[k] += dt * r[2];
            }
        }
    }

    /// Clears round-off negatives and momentum of films below h_dry; fails
    /// on a real loss of positivity.
    fn check_positive(&self, s: &mut Fields) -> Result<(), NegativeDepth> {
        // Round-off scale: the largest depth times a few ulps.
        let hmax = (0..self.ny)
            .flat_map(|j| (0..self.nx).map(move |i| (i, j)))
            .fold(0.0_f64, |m, (i, j)| m.max(s.h[self.idx(i, j)]));
        let tol = 64.0 * f64::EPSILON * hmax;
        for j in 0..self.ny {
            for i in 0..self.nx {
                let k = self.idx(i, j);
                let h = s.h[k];
                if !h.is_finite() || h < -tol {
                    return Err(NegativeDepth {
                        cell: [i, j],
                        depth: h,
                        time: self.t,
                    });
                }
                if h <= self.dry {
                    s.h[k] = h.max(0.0);
                    s.hu[k] = 0.0;
                    s.hv[k] = 0.0;
                }
            }
        }
        Ok(())
    }

    /// Backward-Euler Manning friction inside a Runge–Kutta stage, with the
    /// explicit flux and bed-slope update already in `s` (Xia, Liang, Ming &
    /// Hou, Water Resour. Res. 53, 2017, eqs. 35–39): the stage velocity
    /// solves U = V − Δt γ |U| U with V the explicit velocity and
    /// γ = g n² / h^{4/3} at the stage's new depth. U is parallel to V and
    /// |U| = 2|V| / (1 + √(1 + 4 Δt γ |V|)) in closed form (the paper
    /// iterates by Newton). Friction balances the driving force within the
    /// step, so thin sheets on slopes relax to their kinematic velocity
    /// even when Δt is much longer than the friction time, uniform flow on a
    /// slope is an exact discrete steady state, and the flow is never
    /// reversed.
    fn implicit_friction(&self, s: &mut Fields, dt: f64) {
        if !self.friction {
            return;
        }
        for j in 0..self.ny {
            for i in 0..self.nx {
                let k = self.idx(i, j);
                let n = self.manning[k];
                let h = s.h[k];
                if n == 0.0 || h <= self.dry {
                    continue;
                }
                let (u, v) = (s.hu[k] / h, s.hv[k] / h);
                let speed = u.hypot(v);
                if speed == 0.0 {
                    continue;
                }
                let gamma = self.g * n * n / h.powf(4.0 / 3.0);
                let a = 4.0 * dt * gamma * speed;
                let factor = 2.0 / (1.0 + (1.0 + a).sqrt());
                s.hu[k] *= factor;
                s.hv[k] *= factor;
            }
        }
    }

    /// Fills the ghost cells of the state (the bed's are filled by
    /// [`bed_with_ghosts`](Self::bed_with_ghosts)).
    fn fill_ghosts(&self, s: &mut Fields) {
        s.qb = Default::default();
        for side in Side::ALL {
            let bc = self.bc[side.index()];
            match bc {
                Boundary::Periodic => {
                    let opp = match side {
                        Side::West => Side::East,
                        Side::East => Side::West,
                        Side::South => Side::North,
                        Side::North => Side::South,
                    };
                    assert_eq!(
                        self.bc[opp.index()],
                        Boundary::Periodic,
                        "periodic boundaries must come in pairs"
                    );
                    self.for_each_ghost(side, |g, _, periodic| {
                        s.h[g] = s.h[periodic];
                        s.hu[g] = s.hu[periodic];
                        s.hv[g] = s.hv[periodic];
                    });
                }
                Boundary::Wall => {
                    let normal_x = matches!(side, Side::West | Side::East);
                    self.for_each_mirror(side, |g, src| {
                        s.h[g] = s.h[src];
                        if normal_x {
                            s.hu[g] = -s.hu[src];
                            s.hv[g] = s.hv[src];
                        } else {
                            s.hu[g] = s.hu[src];
                            s.hv[g] = -s.hv[src];
                        }
                    });
                }
                Boundary::Open => {
                    self.for_each_ghost(side, |g, src, _| {
                        s.h[g] = s.h[src];
                        s.hu[g] = s.hu[src];
                        s.hv[g] = s.hv[src];
                    });
                }
                Boundary::Stage(level) => self.stage_ghosts(s, side, level.value),
                Boundary::Discharge(q) => {
                    self.discharge_ghosts(s, side, q.get::<cubic_meter_per_second>())
                }
                Boundary::NormalDepth(slope) => self.normal_depth_ghosts(s, side, slope),
            }
        }
    }

    /// Calls `f(ghost, nearest interior cell, periodic partner)` for both
    /// ghost layers along `side`.
    fn for_each_ghost(&self, side: Side, mut f: impl FnMut(usize, usize, usize)) {
        let (nx, ny, px) = (self.nx, self.ny, self.px);
        for layer in 0..NG {
            match side {
                Side::West | Side::East => {
                    for j in NG..NG + ny {
                        let (g, src, per) = if side == Side::West {
                            (NG - 1 - layer, NG, NG + nx - 1 - layer)
                        } else {
                            (NG + nx + layer, NG + nx - 1, NG + layer)
                        };
                        f(j * px + g, j * px + src, j * px + per);
                    }
                }
                Side::South | Side::North => {
                    for i in NG..NG + nx {
                        let (g, src, per) = if side == Side::South {
                            (NG - 1 - layer, NG, NG + ny - 1 - layer)
                        } else {
                            (NG + ny + layer, NG + ny - 1, NG + layer)
                        };
                        f(g * px + i, src * px + i, per * px + i);
                    }
                }
            }
        }
    }

    /// Calls `f(ghost, mirror interior cell)` for both ghost layers.
    fn for_each_mirror(&self, side: Side, mut f: impl FnMut(usize, usize)) {
        let (nx, ny, px) = (self.nx, self.ny, self.px);
        for layer in 0..NG {
            match side {
                Side::West | Side::East => {
                    for j in NG..NG + ny {
                        let (g, src) = if side == Side::West {
                            (NG - 1 - layer, NG + layer)
                        } else {
                            (NG + nx + layer, NG + nx - 1 - layer)
                        };
                        f(j * px + g, j * px + src);
                    }
                }
                Side::South | Side::North => {
                    for i in NG..NG + nx {
                        let (g, src) = if side == Side::South {
                            (NG - 1 - layer, NG + layer)
                        } else {
                            (NG + ny + layer, NG + ny - 1 - layer)
                        };
                        f(g * px + i, src * px + i);
                    }
                }
            }
        }
    }

    /// Boundary cells of a side: (interior cell, next interior cell if the
    /// domain is wider than one cell, both ghosts), plus the into-domain
    /// normal sign and whether the normal is x.
    #[allow(clippy::type_complexity)]
    fn boundary_cells(&self, side: Side) -> (Vec<(usize, Option<usize>, [usize; 2])>, f64, bool) {
        let mut cells = Vec::new();
        let (nx, ny, px) = (self.nx, self.ny, self.px);
        match side {
            Side::West | Side::East => {
                for j in NG..NG + ny {
                    let (src, next, g0, g1) = if side == Side::West {
                        (NG, NG + 1, NG - 1, NG - 2)
                    } else {
                        (NG + nx - 1, NG + nx - 2, NG + nx, NG + nx + 1)
                    };
                    let next = (nx >= 2).then_some(j * px + next);
                    cells.push((j * px + src, next, [j * px + g0, j * px + g1]));
                }
            }
            Side::South | Side::North => {
                for i in NG..NG + nx {
                    let (src, next, g0, g1) = if side == Side::South {
                        (NG, NG + 1, NG - 1, NG - 2)
                    } else {
                        (NG + ny - 1, NG + ny - 2, NG + ny, NG + ny + 1)
                    };
                    let next = (ny >= 2).then_some(next * px + i);
                    cells.push((src * px + i, next, [g0 * px + i, g1 * px + i]));
                }
            }
        }
        let sign = if matches!(side, Side::West | Side::South) {
            1.0
        } else {
            -1.0
        };
        (cells, sign, matches!(side, Side::West | Side::East))
    }

    fn set_ghost<const N: usize>(
        s: &mut Fields,
        ghosts: [usize; N],
        h: f64,
        un: f64,
        ut: f64,
        sign: f64,
        nx: bool,
    ) {
        for g in ghosts {
            s.h[g] = h;
            if nx {
                s.hu[g] = h * un * sign;
                s.hv[g] = h * ut;
            } else {
                s.hv[g] = h * un * sign;
                s.hu[g] = h * ut;
            }
        }
    }

    /// Interior (h, into-domain normal velocity, tangential velocity).
    fn interior(&self, s: &Fields, k: usize, sign: f64, nx: bool) -> (f64, f64, f64) {
        let h = s.h[k];
        let (u, v) = self.velocity(h, s.hu[k], s.hv[k]);
        if nx {
            (h, sign * u, v)
        } else {
            (h, sign * v, u)
        }
    }

    fn stage_ghosts(&self, s: &mut Fields, side: Side, level: f64) {
        let (cells, sign, nx) = self.boundary_cells(side);
        let z = &self.zg;
        let g = self.g;
        for (k, _, ghosts) in cells {
            let (h, un, ut) = self.interior(s, k, sign, nx);
            let c = (g * h).sqrt();
            for gk in ghosts {
                // The level holds in each ghost cell over its own bed, so a
                // lake at rest at that level stays at rest.
                let hg = (level - z[gk]).max(0.0);
                let (hg, ung, utg) = if hg <= self.dry {
                    (0.0, 0.0, 0.0)
                } else if un < -c {
                    // Supercritical outflow: both characteristics leave; the
                    // level cannot be imposed.
                    (h, un, ut)
                } else if un > c {
                    // Supercritical inflow: keep the normal velocity.
                    (hg, un, ut)
                } else {
                    (hg, un - 2.0 * c + 2.0 * (g * hg).sqrt(), ut)
                };
                Self::set_ghost(s, [gk], hg, ung, utg, sign, nx);
            }
        }
    }

    fn normal_depth_ghosts(&self, s: &mut Fields, side: Side, slope: f64) {
        assert!(slope > 0.0, "normal-depth slope must be positive");
        let (cells, sign, nx) = self.boundary_cells(side);
        let g = self.g;
        let mut qb = Vec::with_capacity(cells.len());
        for (k, _, ghosts) in cells {
            let (h, un, ut) = self.interior(s, k, sign, nx);
            if h <= self.dry || -un >= (g * h).sqrt() {
                // Dry, or supercritical outflow (nothing can be imposed).
                Self::set_ghost(s, ghosts, h, un, ut, sign, nx);
                qb.push(None);
                continue;
            }
            let n = self.manning[k];
            assert!(n > 0.0, "normal-depth boundary needs Manning n > 0");
            // Manning rating: the boundary cell passes q = h^{5/3} √S / n.
            let q = h.powf(5.0 / 3.0) * slope.sqrt() / n;
            Self::set_ghost(s, ghosts, h, -q / h, ut, sign, nx);
            qb.push(Some(-q));
        }
        s.qb[side.index()] = qb;
    }

    fn discharge_ghosts(&self, s: &mut Fields, side: Side, q_total: f64) {
        assert!(q_total >= 0.0, "a discharge boundary only admits inflow");
        let (cells, sign, nx) = self.boundary_cells(side);
        let mut qb = Vec::with_capacity(cells.len());
        let width = if nx { self.dy } else { self.dx };
        let all_friction = cells.iter().all(|(k, _, _)| self.manning[*k] > 0.0);
        let mut w: Vec<f64> = cells
            .iter()
            .map(|(k, _, _)| {
                let h = s.h[*k];
                if h > self.dry {
                    let k_conv = h.powf(5.0 / 3.0);
                    if all_friction {
                        k_conv / self.manning[*k]
                    } else {
                        k_conv
                    }
                } else {
                    0.0
                }
            })
            .collect();
        let mut sum: f64 = w.iter().sum();
        if sum == 0.0 {
            // Dry section: the flow enters through the lowest bed cells.
            let zmin = cells
                .iter()
                .map(|(k, _, _)| self.z[*k])
                .fold(f64::INFINITY, f64::min);
            for (wi, (k, _, _)) in w.iter_mut().zip(&cells) {
                *wi = if self.z[*k] == zmin { 1.0 } else { 0.0 };
            }
            sum = w.iter().sum();
        }
        let g = self.g;
        for ((k, inner, ghosts), wi) in cells.into_iter().zip(w) {
            let q = q_total * wi / (sum * width);
            qb.push(Some(q));
            if q == 0.0 {
                // No inflow through this cell: it behaves as a wall.
                for (gk, src) in ghosts.into_iter().zip([k, inner.unwrap_or(k)]) {
                    let (h, un, ut) = self.interior(s, src, sign, nx);
                    Self::set_ghost(s, [gk], h, -un, ut, sign, nx);
                }
                continue;
            }
            let (h, un, _) = self.interior(s, k, sign, nx);
            let r = un - 2.0 * (g * h).sqrt();
            let cg = solve_inflow_celerity(g, q, r);
            let hg = cg * cg / g;
            Self::set_ghost(s, ghosts, hg, q / hg, 0.0, sign, nx);
        }
        s.qb[side.index()] = qb;
    }

    /// Bed with ghost cells filled consistently with the boundaries.
    fn bed_with_ghosts(&self) -> Vec<f64> {
        let mut z = self.z.clone();
        for side in Side::ALL {
            match self.bc[side.index()] {
                Boundary::Periodic => {
                    let mut pairs = Vec::new();
                    self.for_each_ghost(side, |g, _, p| pairs.push((g, p)));
                    for (g, p) in pairs {
                        z[g] = z[p];
                    }
                }
                Boundary::Wall => {
                    let mut pairs = Vec::new();
                    self.for_each_mirror(side, |g, src| pairs.push((g, src)));
                    for (g, src) in pairs {
                        z[g] = z[src];
                    }
                }
                _ => {
                    // Open, stage, discharge and normal-depth sides: the bed
                    // continues linearly (zero-gradient if the domain is one
                    // cell wide), so a uniform slope runs through the
                    // boundary unchanged.
                    let (cells, _, _) = self.boundary_cells(side);
                    for (b, inner, ghosts) in cells {
                        let step = inner.map_or(0.0, |i| z[b] - z[i]);
                        z[ghosts[0]] = z[b] + step;
                        z[ghosts[1]] = z[b] + 2.0 * step;
                    }
                }
            }
        }
        z
    }

    /// Tendencies of all interior cells, max face speeds along x and y,
    /// and the net volume inflow rate through the boundary (m³ s⁻¹).
    fn rhs(&self, s: &Fields) -> (Vec<[f64; 3]>, f64, f64, f64) {
        let (nx, ny, px) = (self.nx, self.ny, self.px);
        let z = &self.zg;
        let kernel = LineKernel {
            g: self.g,
            dry: self.dry,
            limiter: self.limiter,
        };
        // A direction one cell wide between two walls carries no flux: the
        // mirrored ghost states give exactly zero tendency there, so the
        // sweep is skipped (it would only add a spurious CFL constraint).
        let (skip_x, skip_y) = self.inert_axes();
        // x-sweeps along rows.
        let rows: Vec<LineRhs> = (0..if skip_x { 0 } else { ny })
            .into_par_iter()
            .map(|j| {
                let r = (j + NG) * px..(j + NG + 1) * px;
                let mass = [
                    s.qb[0].get(j).copied().flatten(),
                    s.qb[1].get(j).copied().flatten().map(|q| -q),
                ];
                kernel.line(
                    &s.h[r.clone()],
                    &s.hu[r.clone()],
                    &s.hv[r.clone()],
                    &z[r],
                    self.dx,
                    mass,
                )
            })
            .collect();
        // y-sweeps along columns.
        let pyy = ny + 2 * NG;
        let cols: Vec<LineRhs> = (0..if skip_y { 0 } else { nx })
            .into_par_iter()
            .map(|i| {
                let col = |a: &[f64]| (0..pyy).map(|jj| a[jj * px + i + NG]).collect::<Vec<_>>();
                let mass = [
                    s.qb[2].get(i).copied().flatten(),
                    s.qb[3].get(i).copied().flatten().map(|q| -q),
                ];
                kernel.line(&col(&s.h), &col(&s.hv), &col(&s.hu), &col(z), self.dy, mass)
            })
            .collect();
        let mut out = vec![[0.0; 3]; nx * ny];
        let mut ax: f64 = 0.0;
        let mut ay: f64 = 0.0;
        let mut inflow = 0.0;
        for (j, row) in rows.iter().enumerate() {
            ax = ax.max(row.speed);
            out[j * nx..(j + 1) * nx].copy_from_slice(&row.rhs);
            if self.bc[0] != Boundary::Periodic {
                inflow += row.boundary_mass_flux[0] * self.dy - row.boundary_mass_flux[1] * self.dy;
            }
        }
        for (i, col) in cols.iter().enumerate() {
            ay = ay.max(col.speed);
            for j in 0..ny {
                let o = &mut out[j * nx + i];
                let r = col.rhs[j];
                o[0] += r[0];
                o[1] += r[2];
                o[2] += r[1];
            }
            if self.bc[2] != Boundary::Periodic {
                inflow += col.boundary_mass_flux[0] * self.dx - col.boundary_mass_flux[1] * self.dx;
            }
        }
        if self.raining {
            for j in 0..ny {
                for i in 0..nx {
                    out[j * nx + i][0] += self.rain[self.idx(i, j)];
                }
            }
        }
        if self.turbulence != Turbulence::None {
            self.add_turbulent_stress(s, &mut out);
        }
        (out, ax, ay, inflow)
    }
}

/// Celerity c of the inflow ghost state: g q / c² − 2c = R, where q > 0 is
/// the unit discharge into the domain and R = u_n − 2c of the interior. The
/// left side decreases strictly from +∞ to −∞, so the root is unique.
fn solve_inflow_celerity(g: f64, q: f64, r: f64) -> f64 {
    let f = |c: f64| g * q / (c * c) - 2.0 * c - r;
    // Bracket.
    let mut lo = 1e-300_f64.max((g * q).cbrt() * 1e-6);
    while f(lo) < 0.0 {
        lo *= 0.5;
    }
    let mut hi = (g * q).cbrt().max(1e-12);
    while f(hi) > 0.0 {
        hi *= 2.0;
    }
    // Newton safeguarded by bisection.
    let mut c = 0.5 * (lo + hi);
    for _ in 0..200 {
        let fc = f(c);
        if fc > 0.0 {
            lo = c;
        } else {
            hi = c;
        }
        let d = -2.0 * g * q / (c * c * c) - 2.0;
        let mut next = c - fc / d;
        if !(next > lo && next < hi) {
            next = 0.5 * (lo + hi);
        }
        if (next - c).abs() <= 4.0 * f64::EPSILON * c {
            return next;
        }
        c = next;
    }
    c
}

/// The 1-D flux sweep along one grid line.
struct LineKernel {
    g: f64,
    dry: f64,
    limiter: Limiter,
}

impl LineKernel {
    /// Tendencies of the interior cells of a padded line: h, normal and
    /// tangential momentum and bed, with NG ghosts on each end. `mass`
    /// overrides the mass flux (along +axis, m² s⁻¹) through the first and
    /// last face where a discharge is prescribed, so that exactly that
    /// discharge enters; momentum fluxes still come from the Riemann
    /// solution with the ghost state.
    fn line(
        &self,
        h: &[f64],
        qn: &[f64],
        qt: &[f64],
        z: &[f64],
        dx: f64,
        mass: [Option<f64>; 2],
    ) -> LineRhs {
        let n = h.len();
        let g = self.g;
        // Only the stretch holding water (and any face with a prescribed
        // discharge) can have nonzero tendencies: a dry cell has h = 0, so
        // every TVD limiter gives it zero depth slope and zero face depths,
        // and a face between two dry cells carries no flux. Work on that
        // stretch plus the two-cell reconstruction stencil; the result is
        // identical to sweeping the whole line, with dry stretches of the
        // line (hillsides, dry floodplain) costing nothing.
        let mut wet_lo = h.iter().position(|&x| x > 0.0);
        let mut wet_hi = h.iter().rposition(|&x| x > 0.0);
        if mass[0].is_some() {
            wet_lo = Some(0);
            wet_hi = wet_hi.or(Some(0));
        }
        if mass[1].is_some() {
            wet_hi = Some(n - 1);
            wet_lo = wet_lo.or(Some(n - 1));
        }
        let (Some(wet_lo), Some(wet_hi)) = (wet_lo, wet_hi) else {
            return LineRhs {
                rhs: vec![[0.0; 3]; n - 2 * NG],
                speed: 0.0,
                boundary_mass_flux: [0.0; 2],
            };
        };
        // Cells reconstructed, and faces k+1/2 swept.
        let (c0, c1) = (wet_lo.saturating_sub(2).max(1), (wet_hi + 2).min(n - 2));
        let vel = |k: usize| {
            if h[k] > self.dry {
                (qn[k] / h[k], qt[k] / h[k])
            } else {
                (0.0, 0.0)
            }
        };
        // Scratch arrays cover cells off ..= c1 + 1 (index k − off); the
        // two end slots stay zero, as dry cells' face values are.
        let off = c0 - 1;
        let w = c1 + 2 - off;
        let un: Vec<(f64, f64)> = (off..off + w).map(vel).collect();
        // Face values [west, east] of h, η, u_n, u_t for cells c0..=c1.
        let mut fh = vec![[0.0; 2]; w];
        let mut fz = vec![[0.0; 2]; w];
        let mut fu = vec![[0.0; 2]; w];
        let mut fv = vec![[0.0; 2]; w];
        for k in c0..=c1 {
            let lim = self.limiter;
            let eta = |m: usize| h[m] + z[m];
            let i = k - off;
            let sh = lim.slope(h[k] - h[k - 1], h[k + 1] - h[k]);
            let se = lim.slope(eta(k) - eta(k - 1), eta(k + 1) - eta(k));
            let su = lim.slope(un[i].0 - un[i - 1].0, un[i + 1].0 - un[i].0);
            let sv = lim.slope(un[i].1 - un[i - 1].1, un[i + 1].1 - un[i].1);
            let hw = h[k] - 0.5 * sh;
            let he = h[k] + 0.5 * sh;
            let ew = eta(k) - 0.5 * se;
            let ee = eta(k) + 0.5 * se;
            fh[i] = [hw, he];
            fz[i] = [ew - hw, ee - he];
            fu[i] = [un[i].0 - 0.5 * su, un[i].0 + 0.5 * su];
            fv[i] = [un[i].1 - 0.5 * sv, un[i].1 + 0.5 * sv];
        }
        // Faces k+1/2 for k = NG-1 ..= n-NG-1 (between k and k+1); fluxes
        // stored at index k − off, zero outside the swept faces.
        let first = NG - 1;
        let last = n - NG - 1;
        let mut fl = vec![[0.0; 3]; w];
        let mut fr_n = vec![0.0; w];
        let mut speed: f64 = 0.0;
        let mut boundary_mass_flux = [0.0; 2];
        for k in first.max(off)..=last.min(c1) {
            let i = k - off;
            let (hl, zl, ul, vl) = (fh[i][1], fz[i][1], fu[i][1], fv[i][1]);
            let (hr, zr, ur, vr) = (fh[i + 1][0], fz[i + 1][0], fu[i + 1][0], fv[i + 1][0]);
            let zs = zl.max(zr);
            let hls = (hl + zl - zs).max(0.0);
            let hrs = (hr + zr - zs).max(0.0);
            let (mut f, s) = hllc(g, hls, ul, vl, hrs, ur, vr);
            speed = speed.max(s);
            let imposed = if k == first {
                mass[0]
            } else if k == last {
                mass[1]
            } else {
                None
            };
            if let Some(m) = imposed {
                f[0] = m;
                f[2] = m * if m >= 0.0 { vl } else { vr };
            }
            fl[i] = [f[0], f[1] + 0.5 * g * (hl * hl - hls * hls), f[2]];
            fr_n[i] = f[1] + 0.5 * g * (hr * hr - hrs * hrs);
            if k == first {
                boundary_mass_flux[0] = fl[i][0];
            }
            if k == last {
                boundary_mass_flux[1] = fl[i][0];
            }
        }
        // Tendencies: zero outside the window (no flux, no depth there).
        let mut rhs = vec![[0.0; 3]; n - 2 * NG];
        for k in NG.max(off + 1)..(n - NG).min(off + w) {
            let i = k - off;
            let src = 0.5 * g * (fh[i][0] + fh[i][1]) * (fz[i][0] - fz[i][1]);
            rhs[k - NG] = [
                -(fl[i][0] - fl[i - 1][0]) / dx,
                -(fl[i][1] - fr_n[i - 1] - src) / dx,
                -(fl[i][2] - fl[i - 1][2]) / dx,
            ];
        }
        LineRhs {
            rhs,
            speed,
            boundary_mass_flux,
        }
    }
}

/// HLLC flux (h u_n, h u_n² + g h²/2, h u_n u_t) between left and right
/// states, with Einfeldt speed bounds and Toro's dry-bed speeds; returns
/// the flux and the largest |wave speed|.
fn hllc(g: f64, hl: f64, ul: f64, vl: f64, hr: f64, ur: f64, vr: f64) -> ([f64; 3], f64) {
    if hl <= 0.0 && hr <= 0.0 {
        return ([0.0; 3], 0.0);
    }
    let cl = (g * hl).sqrt();
    let cr = (g * hr).sqrt();
    let (sl, sr) = if hl <= 0.0 {
        (ur - 2.0 * cr, ur + cr)
    } else if hr <= 0.0 {
        (ul - cl, ul + 2.0 * cl)
    } else {
        let (rl, rr) = (hl.sqrt(), hr.sqrt());
        let ut = (rl * ul + rr * ur) / (rl + rr);
        let ct = (0.5 * g * (hl + hr)).sqrt();
        ((ul - cl).min(ut - ct), (ur + cr).max(ut + ct))
    };
    let (ul, vl) = if hl > 0.0 { (ul, vl) } else { (0.0, 0.0) };
    let (ur, vr) = if hr > 0.0 { (ur, vr) } else { (0.0, 0.0) };
    let fl = [hl * ul, hl * ul * ul + 0.5 * g * hl * hl, hl * ul * vl];
    let fr = [hr * ur, hr * ur * ur + 0.5 * g * hr * hr, hr * ur * vr];
    let speed = sl.abs().max(sr.abs());
    if sl >= 0.0 {
        return (fl, speed);
    }
    if sr <= 0.0 {
        return (fr, speed);
    }
    let d = sr - sl;
    let fh = (sr * fl[0] - sl * fr[0] + sl * sr * (hr - hl)) / d;
    let fq = (sr * fl[1] - sl * fr[1] + sl * sr * (hr * ur - hl * ul)) / d;
    let den = hr * (ur - sr) - hl * (ul - sl);
    let s_star = (sl * hr * (ur - sr) - sr * hl * (ul - sl)) / den;
    let ft = fh * if s_star >= 0.0 { vl } else { vr };
    ([fh, fq, ft], speed)
}

/// Read-only copy of the fields, cell-centred, row-major: index
/// `j * nx + i`, x along i, y along j. Plain `f64` in SI units, so it is
/// `Clone + Send + Sync` and cheap to sample from many threads.
#[derive(Debug, Clone, PartialEq)]
pub struct WaterField {
    /// Cells along x.
    pub nx: usize,
    /// Cells along y.
    pub ny: usize,
    /// Cell size along x, m.
    pub dx: f64,
    /// Cell size along y, m.
    pub dy: f64,
    /// x of the centre of cell (0, 0), m.
    pub x0: f64,
    /// y of the centre of cell (0, 0), m.
    pub y0: f64,
    /// Simulation time, s.
    pub time: f64,
    /// Gravitational acceleration used, m s⁻².
    pub gravity: f64,
    /// Depth at or below which a cell counts as dry, m.
    pub dry_depth: f64,
    /// Bed elevation z_b, m.
    pub bed: Vec<f64>,
    /// Water depth h ≥ 0, m.
    pub depth: Vec<f64>,
    /// Depth-averaged velocity along x, m s⁻¹ (0 where dry).
    pub u: Vec<f64>,
    /// Depth-averaged velocity along y, m s⁻¹ (0 where dry).
    pub v: Vec<f64>,
}

/// Fields at a point, from [`WaterField::sample`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WaterSample {
    /// Bed elevation, m.
    pub bed: f64,
    /// Water depth, m.
    pub depth: f64,
    /// Whether there is water here (depth above the dry threshold).
    pub wet: bool,
    /// Water-surface elevation η, m: interpolated from wet cells only (so
    /// banks do not tilt it); equals the bed where dry.
    pub surface: f64,
    /// Surface slope (∂η/∂x, ∂η/∂y), from wet cells (dry neighbours take the
    /// wet-average surface). Zero where dry.
    pub surface_gradient: [f64; 2],
    /// Depth-averaged velocity (u, v), m s⁻¹, from wet cells; zero where
    /// dry.
    pub velocity: [f64; 2],
}

impl WaterField {
    /// Flat index of cell (i, j).
    pub fn index(&self, i: usize, j: usize) -> usize {
        j * self.nx + i
    }

    /// Water-surface elevation η = z_b + h of cell `k`, m.
    pub fn surface(&self, k: usize) -> f64 {
        self.bed[k] + self.depth[k]
    }

    /// Whether cell `k` holds water.
    pub fn is_wet(&self, k: usize) -> bool {
        self.depth[k] > self.dry_depth
    }

    /// Bilinear sample between cell centres at (x, y), m; `None` outside the
    /// grid. Within half a cell of the edge the nearest centres are used.
    pub fn sample(&self, x: f64, y: f64) -> Option<WaterSample> {
        let xl = self.x0 - 0.5 * self.dx;
        let yl = self.y0 - 0.5 * self.dy;
        let xu = xl + self.nx as f64 * self.dx;
        let yu = yl + self.ny as f64 * self.dy;
        if !(x >= xl && x <= xu && y >= yl && y <= yu) {
            return None;
        }
        let axis = |p: f64, p0: f64, d: f64, n: usize| -> (usize, usize, f64) {
            if n == 1 {
                return (0, 0, 0.0);
            }
            let s = ((p - p0) / d).clamp(0.0, (n - 1) as f64);
            let i0 = (s.floor() as usize).min(n - 2);
            (i0, i0 + 1, s - i0 as f64)
        };
        let (i0, i1, fx) = axis(x, self.x0, self.dx, self.nx);
        let (j0, j1, fy) = axis(y, self.y0, self.dy, self.ny);
        let ks = [
            self.index(i0, j0),
            self.index(i1, j0),
            self.index(i0, j1),
            self.index(i1, j1),
        ];
        let w = [
            (1.0 - fx) * (1.0 - fy),
            fx * (1.0 - fy),
            (1.0 - fx) * fy,
            fx * fy,
        ];
        let mut bed = 0.0;
        let mut depth = 0.0;
        let mut wsum = 0.0;
        let mut eta = 0.0;
        let mut vel = [0.0; 2];
        for (&k, &wk) in ks.iter().zip(&w) {
            bed += wk * self.bed[k];
            depth += wk * self.depth[k];
            if self.is_wet(k) {
                wsum += wk;
                eta += wk * self.surface(k);
                vel[0] += wk * self.u[k];
                vel[1] += wk * self.v[k];
            }
        }
        let wet = depth > self.dry_depth && wsum > 0.0;
        if !wet {
            return Some(WaterSample {
                bed,
                depth,
                wet: false,
                surface: bed,
                surface_gradient: [0.0; 2],
                velocity: [0.0; 2],
            });
        }
        let surface = eta / wsum;
        let e: Vec<f64> = ks
            .iter()
            .map(|&k| {
                if self.is_wet(k) {
                    self.surface(k)
                } else {
                    surface
                }
            })
            .collect();
        let gx = if self.nx > 1 {
            ((e[1] - e[0]) * (1.0 - fy) + (e[3] - e[2]) * fy) / self.dx
        } else {
            0.0
        };
        let gy = if self.ny > 1 {
            ((e[2] - e[0]) * (1.0 - fx) + (e[3] - e[1]) * fx) / self.dy
        } else {
            0.0
        };
        Some(WaterSample {
            bed,
            depth,
            wet: true,
            surface,
            surface_gradient: [gx, gy],
            velocity: [vel[0] / wsum, vel[1] / wsum],
        })
    }
}
