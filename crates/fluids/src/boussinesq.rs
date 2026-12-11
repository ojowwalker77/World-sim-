//! Incompressible Navier–Stokes with the Oberbeck–Boussinesq buoyancy
//! approximation and planetary rotation, in 3-D (x, y horizontal, z up).
//!
//! ```text
//! ∇·u = 0
//! ∂u/∂t + ∇·(u⊗u) + 2Ω×u = −∇p/ρ₀ + ν∇²u + gβ(T − T₀) ẑ + F
//! ∂T/∂t + ∇·(uT)          = κ∇²T
//! ```
//!
//! This is the low-Mach-number limit of the compressible equations for
//! flows with small density variations (Oberbeck 1879; Boussinesq 1903;
//! Spiegel & Veronis, Astrophys. J. 131, 442–447 (1960),
//! doi:10.1086/146849; Gray & Giorgini, Int. J. Heat Mass Transfer 19,
//! 545–551 (1976), doi:10.1016/0017-9310(76)90168-X). Sound waves are
//! filtered out, so the time step is set by the flow speed instead of the
//! sound speed: the standard dynamical core for ocean and shallow
//! atmospheric flow. 2Ω×u is the Coriolis acceleration in a frame rotating
//! with angular velocity Ω (the centrifugal term is absorbed into gravity);
//! F is a constant body force per unit mass, for example a large-scale
//! pressure gradient that drives the flow.
//!
//! Discretisation: staggered marker-and-cell grid (Harlow & Welch, Phys.
//! Fluids 8, 2182–2189 (1965), doi:10.1063/1.1761178) with second-order
//! central differences in divergence form, which conserves momentum and,
//! for divergence-free fields, kinetic energy in the absence of viscosity
//! (Morinishi, Lund, Vasilyev & Moin, J. Comput. Phys. 143, 90–124 (1998),
//! doi:10.1006/jcph.1998.5962). Coriolis terms use the four-point average
//! of the other velocity component, as on the Arakawa C grid; the averaging
//! is symmetric, so the discrete Coriolis force does no work (Arakawa &
//! Lamb, Methods Comput. Phys. 17, 173–265 (1977),
//! doi:10.1016/B978-0-12-460817-7.50009-4). Time: SSP-RK3 (Shu & Osher
//! 1988) with an exact projection onto divergence-free fields after every
//! stage (Chorin, Math. Comp. 22, 745–762 (1968),
//! doi:10.1090/S0025-5718-1968-0242392-2), which keeps the velocity at the
//! Runge–Kutta order for steady boundary data (Sanderse & Koren, J. Comput.
//! Phys. 231, 3041–3063 (2012), doi:10.1016/j.jcp.2011.11.028).
//!
//! A direction with a single, periodic cell is inactive: the flow is then
//! independent of that coordinate (2-D or 1-D), while all three velocity
//! components are kept, so rotating 2-D and single-column problems are
//! exact reductions of the 3-D equations.
//!
//! Model card: `docs/models/boussinesq-flow.md`.

use crate::poisson::{Poisson, PoissonBc};
use worldsim_units::derived::RossbyParameter;
use worldsim_units::prelude::*;
use worldsim_units::si::{time::second, velocity::meter_per_second};

/// Thermal condition of a wall.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Thermal {
    /// Fixed temperature (isothermal wall).
    Fixed(ThermodynamicTemperature),
    /// No heat flux.
    Adiabatic,
}

/// Condition on one side of the domain.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Side {
    /// Periodic; must be set on both sides of a direction.
    Periodic,
    /// Impermeable no-slip wall moving with `velocity` (the component
    /// normal to the wall is ignored).
    NoSlip {
        /// Wall velocity.
        velocity: [Velocity; 3],
        /// Thermal condition.
        thermal: Thermal,
    },
    /// Impermeable wall with zero tangential stress (free surface under
    /// the rigid-lid approximation, or symmetry plane).
    FreeSlip {
        /// Thermal condition.
        thermal: Thermal,
    },
}

impl Side {
    /// A no-slip wall at rest.
    pub fn wall(thermal: Thermal) -> Self {
        Side::NoSlip {
            velocity: [Velocity::new::<meter_per_second>(0.0); 3],
            thermal,
        }
    }

    fn thermal(&self) -> Option<Thermal> {
        match self {
            Side::Periodic => None,
            Side::NoSlip { thermal, .. } | Side::FreeSlip { thermal } => Some(*thermal),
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

/// Buoyancy b = −g (ρ − ρ_ref)/ρ_ref of a fluid parcel, the only way the
/// equation of state enters the Boussinesq equations (Vallis 2017, §2.4).
/// Called on every cell at every Runge–Kutta stage, so it takes and returns
/// plain SI values: temperature in K (Conservative Temperature for
/// seawater), salinity as a mass fraction (kg/kg; zero when no salinity is
/// carried), height z above the bottom of the domain in m; returns m s⁻².
pub trait BuoyancyModel: Send + Sync {
    /// b(T, S, z), m s⁻².
    fn buoyancy_si(&self, temperature: f64, salinity: f64, z: f64) -> f64;
}

/// Linear equation of state ρ = ρ_ref [1 − α (T − T_ref) + β_S (S − S_ref)],
/// so b = g [α (T − T_ref) − β_S (S − S_ref)] (Vallis 2017, §1.6.1;
/// Gill, *Atmosphere–Ocean Dynamics*, Academic Press (1982), §3.7). The
/// coefficients are those of the real fluid at the reference state, e.g.
/// from TEOS-10 `density_alpha_beta` for seawater.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LinearEquationOfState {
    g: f64,
    alpha: f64,
    beta_s: f64,
    t_ref: f64,
    s_ref: f64,
}

impl LinearEquationOfState {
    /// From gravity, thermal expansion α, haline contraction β_S (per unit
    /// mass fraction) and the reference temperature and salinity.
    pub fn new(
        g: Acceleration,
        alpha: TemperatureCoefficient,
        beta_s: Ratio,
        t_ref: ThermodynamicTemperature,
        s_ref: Ratio,
    ) -> Self {
        Self {
            g: g.value,
            alpha: alpha.value,
            beta_s: beta_s.value,
            t_ref: t_ref.value,
            s_ref: s_ref.value,
        }
    }
}

impl BuoyancyModel for LinearEquationOfState {
    #[inline]
    fn buoyancy_si(&self, t: f64, s: f64, _z: f64) -> f64 {
        self.g * (self.alpha * (t - self.t_ref) - self.beta_s * (s - self.s_ref))
    }
}

/// Seawater by TEOS-10: buoyancy b = −g (ρ − ρ_ref)/ρ_ref with the in-situ
/// density ρ(S_A, Θ, p) of the 75-term expression (Roquet et al., Ocean
/// Model. 90, 29–43 (2015), doi:10.1016/j.ocemod.2015.04.002; IOC, SCOR &
/// IAPSO, *TEOS-10 Manual* (2010)), from `worldsim_thermo::seawater`.
/// The solver's temperature is Conservative Temperature Θ (K) and its
/// salinity Absolute Salinity S_A (mass fraction). Pressure is the
/// Boussinesq hydrostatic reference p = p_atm + ρ_ref g (z_surface − z),
/// as in Boussinesq ocean models (Griffies, *Fundamentals of Ocean Climate
/// Models*, Princeton (2004)): the depth-only part of ρ is balanced
/// by the pressure, while the pressure dependence of α and β
/// (thermobaricity) and the nonlinearity in Θ and S_A (cabbeling) are
/// kept. The fit is valid for 0–42 g/kg, −5–40 °C, 0–100 MPa sea pressure;
/// it is evaluated without range checks on the hot path.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Teos10Seawater {
    g: f64,
    rho_ref: f64,
    p_surface: f64,
    z_surface: f64,
}

impl Teos10Seawater {
    /// Gravity, reference density, the height of the sea surface in the
    /// domain's coordinates (z up from the bottom; the top of the domain
    /// if it reaches the surface) and the surface pressure (standard
    /// atmosphere, 101 325 Pa, if `None`).
    pub fn new(
        g: Acceleration,
        rho_ref: MassDensity,
        z_surface: Length,
        p_surface: Option<Pressure>,
    ) -> Self {
        let p_surface = p_surface.unwrap_or_else(worldsim_constants::typed::standard_atmosphere);
        assert!(g.value > 0.0 && rho_ref.value > 0.0 && p_surface.value > 0.0);
        Self {
            g: g.value,
            rho_ref: rho_ref.value,
            p_surface: p_surface.value,
            z_surface: z_surface.value,
        }
    }

    /// Reference (hydrostatic) pressure at height z, Pa.
    #[inline]
    pub fn pressure_si(&self, z: f64) -> f64 {
        self.p_surface + self.rho_ref * self.g * (self.z_surface - z)
    }
}

impl BuoyancyModel for Teos10Seawater {
    #[inline]
    fn buoyancy_si(&self, ct: f64, sa: f64, z: f64) -> f64 {
        let rho = worldsim_thermo::seawater::roquet::density_si(sa, ct, self.pressure_si(z));
        -self.g * (rho - self.rho_ref) / self.rho_ref
    }
}

/// Smagorinsky–Lilly sub-grid-scale model for large-eddy simulation:
/// the stresses of the unresolved eddies are modelled as an eddy viscosity
///
/// ```text
/// τ_ij − ⅓τ_kk δ_ij = −2 ν_t S_ij,   ν_t = (C_s Δ)² |S|,   |S| = (2 S_ij S_ij)^½
/// ```
///
/// with the resolved strain rate S_ij = ½(∂u_i/∂x_j + ∂u_j/∂x_i) and filter
/// width Δ (Smagorinsky, Mon. Weather Rev. 91, 99–164 (1963),
/// doi:10.1175/1520-0493(1963)091<0099:GCEWTP>2.3.CO;2). The isotropic part
/// of τ is absorbed into the pressure. The sub-grid heat flux is
/// −κ_t ∇T with κ_t = ν_t / Pr_t.
///
/// Lilly (Proc. IBM Sci. Comput. Symp. Environ. Sci., 195–210 (1967))
/// fixed C_s from turbulence theory: if the cutoff
/// k_c = π/Δ lies in a Kolmogorov inertial range E(k) = C_K ε^{2/3} k^{−5/3},
/// requiring the model to drain energy at the rate ε gives
/// C_s = (1/π) (3 C_K / 2)^{−3/4} (Pope, *Turbulent Flows*, CUP (2000),
/// §13.4.3). No constant is tuned to a flow.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Smagorinsky {
    /// Smagorinsky coefficient C_s.
    pub cs: f64,
    /// Turbulent Prandtl number Pr_t = ν_t / κ_t.
    pub prandtl_t: f64,
}

impl Smagorinsky {
    /// Model with an explicit coefficient.
    pub fn new(cs: f64, prandtl_t: f64) -> Self {
        assert!(cs >= 0.0 && prandtl_t > 0.0);
        Self { cs, prandtl_t }
    }

    /// Lilly's coefficient C_s = (1/π)(3 C_K / 2)^{−3/4} from the
    /// three-dimensional Kolmogorov constant C_K.
    pub fn lilly(kolmogorov_constant: f64, prandtl_t: f64) -> Self {
        assert!(kolmogorov_constant > 0.0);
        Self::new(
            (1.5 * kolmogorov_constant).powf(-0.75) / std::f64::consts::PI,
            prandtl_t,
        )
    }
}

/// Boussinesq flow solver on an `nx × ny × nz` staggered grid.
///
/// Storage: every field is padded by one ghost layer, cells (i, j, k) with
/// i = 1..=nx etc. Velocity component c of cell (i, j, k) lives on the
/// cell's upper face in direction c; temperature at the centre.
pub struct Boussinesq {
    n: [usize; 3],
    h: [f64; 3],
    stride: [usize; 3],
    sides: [[Side; 2]; 3],
    fluid: BoussinesqFluid,
    /// 2Ω, s⁻¹.
    two_omega: [f64; 3],
    /// β-plane: the vertical Coriolis parameter is 2Ω_z + β (y − y_ref).
    beta: f64,
    y_ref: f64,
    /// Body force per unit mass, m s⁻².
    force: [f64; 3],
    /// Sub-grid model and (C_s Δ)², m².
    sgs: Option<Smagorinsky>,
    cs_delta_sq: f64,
    /// Eddy viscosity ν_t at cell centres (with ghosts), m² s⁻¹.
    nut: Vec<f64>,
    /// Equation of state; `None` is the linear-in-T law of `fluid`.
    eos: Option<Box<dyn BuoyancyModel>>,
    /// Buoyancy at cell centres (with ghosts), m s⁻².
    buoy: Vec<f64>,
    /// Salt diffusivity κ_S when salinity is carried, m² s⁻¹.
    kappa_s: Option<f64>,
    salt: Vec<f64>,
    salt0: Vec<f64>,
    rsalt: Vec<f64>,
    cfl: f64,
    t: f64,
    vel: [Vec<f64>; 3],
    temp: Vec<f64>,
    vel0: [Vec<f64>; 3],
    temp0: Vec<f64>,
    rvel: [Vec<f64>; 3],
    rtemp: Vec<f64>,
    div: Vec<f64>,
    phi: Vec<f64>,
    poisson: Poisson,
    /// Per-face wall temperatures overriding a `Thermal::Fixed` value,
    /// `[d][side]`, K (see [`Boussinesq::set_wall_temperature`]).
    wall_temp: [[Option<Vec<f64>>; 2]; 3],
    /// ∫ (wall heat flux) dt over the last step, per wall face, into the
    /// fluid, K m³ (`[d][side]`).
    wall_heat: [[Vec<f64>; 2]; 3],
}

impl Boussinesq {
    /// Domain [0, L_x] × [0, L_y] × [0, L_z] with `n` cells and conditions
    /// `sides[d] = [lower, upper]`. A direction with one cell must be
    /// periodic.
    pub fn new(
        n: [usize; 3],
        size: [Length; 3],
        sides: [[Side; 2]; 3],
        fluid: BoussinesqFluid,
    ) -> Self {
        let bc = [0, 1, 2].map(|d| {
            let p = sides[d].map(|s| s == Side::Periodic);
            assert!(p[0] == p[1], "direction {d}: periodic on one side only");
            assert!(
                n[d] >= 2 || p[0],
                "direction {d}: a single cell must be periodic"
            );
            if p[0] {
                PoissonBc::Periodic
            } else {
                PoissonBc::Neumann
            }
        });
        let h = [0, 1, 2].map(|d| size[d].value / n[d] as f64);
        let stride = [1, n[0] + 2, (n[0] + 2) * (n[1] + 2)];
        let len = (n[0] + 2) * (n[1] + 2) * (n[2] + 2);
        let z = || vec![0.0; len];
        let cells = n[0] * n[1] * n[2];
        Self {
            n,
            h,
            stride,
            sides,
            fluid,
            two_omega: [0.0; 3],
            beta: 0.0,
            y_ref: 0.0,
            force: [0.0; 3],
            sgs: None,
            cs_delta_sq: 0.0,
            nut: z(),
            eos: None,
            buoy: z(),
            kappa_s: None,
            salt: z(),
            salt0: z(),
            rsalt: z(),
            cfl: 0.5,
            t: 0.0,
            vel: [z(), z(), z()],
            temp: vec![fluid.t_ref; len],
            vel0: [z(), z(), z()],
            temp0: z(),
            rvel: [z(), z(), z()],
            rtemp: z(),
            div: vec![0.0; cells],
            phi: vec![0.0; cells],
            poisson: Poisson::new(n, h, bc),
            wall_temp: Default::default(),
            wall_heat: [0, 1, 2].map(|d| {
                let m = n[(d + 1) % 3] * n[(d + 2) % 3];
                [vec![0.0; m], vec![0.0; m]]
            }),
        }
    }

    /// Sets the Courant number of [`Self::stable_time_step`].
    pub fn with_cfl(mut self, cfl: f64) -> Self {
        assert!(cfl > 0.0 && cfl <= 1.0);
        self.cfl = cfl;
        self
    }

    /// Sets the angular velocity Ω of the frame. On a planet at latitude φ
    /// with x east, y north, z up: Ω = Ω_E (0, cos φ, sin φ), and the
    /// Coriolis parameter is f = 2Ω_E sin φ (Vallis, *Atmospheric and
    /// Oceanic Fluid Dynamics*, 2nd ed., CUP (2017), §2.2).
    pub fn with_rotation(mut self, omega: [AngularVelocity; 3]) -> Self {
        self.two_omega = omega.map(|o| 2.0 * o.value);
        self
    }

    /// β-plane approximation: the vertical component of the Coriolis
    /// parameter varies linearly with the northward coordinate,
    /// f(y) = 2Ω_z + β (y − y_ref), where 2Ω_z is set by
    /// [`Self::with_rotation`]. This is the first-order Taylor expansion of
    /// f = 2Ω sin φ about the reference latitude φ₀, with
    /// β = 2Ω cos φ₀ / a for a planet of radius a; it is the simplest model
    /// that carries Rossby waves and western boundary currents (Rossby et
    /// al., J. Mar. Res. 2, 38–55 (1939); Vallis (2017) §2.3.2). As usual
    /// only the vertical component varies; the horizontal component of Ω
    /// stays constant. The y direction must be bounded by walls.
    ///
    /// Discretely, the u equation uses the average of f v over the four
    /// neighbouring v faces and the v equation uses f at its own face times
    /// the averaged u, so the Coriolis force still does no work (Sadourny,
    /// J. Atmos. Sci. 32, 680–689 (1975),
    /// doi:10.1175/1520-0469(1975)032<0680:TDOFDM>2.0.CO;2).
    pub fn with_beta_plane(mut self, beta: RossbyParameter, y_ref: Length) -> Self {
        assert!(
            !self.periodic(1),
            "a β-plane needs walls in y: f(y) is not periodic"
        );
        self.beta = beta.value;
        self.y_ref = y_ref.value;
        self
    }

    /// 2Ω_z + β (y − y_ref) on the v face of row `j` (at y = j Δy).
    #[inline]
    fn f_at_v_row(&self, j: usize) -> f64 {
        self.two_omega[2] + self.beta * (j as f64 * self.h[1] - self.y_ref)
    }

    /// Large-eddy simulation with the Smagorinsky–Lilly model. The filter
    /// width is Δ = (Π_d Δx_d)^{1/m} over the m active directions
    /// (Deardorff, J. Fluid Mech. 41, 453–480 (1970),
    /// doi:10.1017/S0022112070000691) unless `filter_width` is given.
    pub fn with_smagorinsky(mut self, model: Smagorinsky, filter_width: Option<Length>) -> Self {
        let active: Vec<f64> = (0..3)
            .filter(|&d| self.n[d] > 1)
            .map(|d| self.h[d])
            .collect();
        let delta = filter_width.map(|l| l.value).unwrap_or_else(|| {
            active
                .iter()
                .product::<f64>()
                .powf(1.0 / active.len() as f64)
        });
        self.sgs = Some(model);
        self.cs_delta_sq = (model.cs * delta).powi(2);
        self
    }

    /// Replaces the linear-in-T buoyancy of [`BoussinesqFluid`] by a general
    /// equation of state.
    pub fn with_equation_of_state(mut self, eos: impl BuoyancyModel + 'static) -> Self {
        self.eos = Some(Box::new(eos));
        self
    }

    /// Carries salinity S (mass fraction) as an active tracer with
    /// molecular diffusivity κ_S, advected and diffused like temperature.
    /// Walls are impermeable to salt (zero flux). Under LES the sub-grid
    /// salt flux uses the same turbulent Prandtl (Schmidt) number as heat.
    /// Set the field with [`Self::initialize_salinity`].
    pub fn with_salinity(mut self, kappa_s: DiffusionCoefficient) -> Self {
        assert!(kappa_s.value >= 0.0);
        self.kappa_s = Some(kappa_s.value);
        self
    }

    /// Sets salinity (mass fraction) at cell centres from a function of
    /// position (m). Call after [`Self::initialize`].
    pub fn initialize_salinity(&mut self, sal: impl Fn([f64; 3]) -> Ratio) {
        assert!(self.kappa_s.is_some(), "call with_salinity first");
        for k in 1..=self.n[2] {
            for j in 1..=self.n[1] {
                for i in 1..=self.n[0] {
                    let p = [i, j, k];
                    let centre = [0, 1, 2].map(|d| (p[d] as f64 - 0.5) * self.h[d]);
                    let idx = self.id(p);
                    self.salt[idx] = sal(centre).value;
                }
            }
        }
        self.fill_ghosts();
    }

    /// Sets a constant body force per unit mass.
    pub fn with_body_force(mut self, f: [Acceleration; 3]) -> Self {
        self.force = f.map(|a| a.value);
        self
    }

    fn periodic(&self, d: usize) -> bool {
        self.sides[d][0] == Side::Periodic
    }

    /// Storage index of padded cell (i, j, k).
    #[inline]
    fn id(&self, p: [usize; 3]) -> usize {
        p[0] + self.stride[1] * p[1] + self.stride[2] * p[2]
    }

    /// Range of interior faces of velocity component `c` along direction `d`.
    fn range(&self, c: usize, d: usize) -> std::ops::RangeInclusive<usize> {
        if c == d && !self.periodic(d) {
            1..=self.n[d] - 1
        } else {
            1..=self.n[d]
        }
    }

    /// Calls `f` with the storage index of every interior face of velocity
    /// component `c` (or every cell if `c` is 3).
    fn for_each(&self, c: usize, mut f: impl FnMut(usize)) {
        let r = |d: usize| {
            if c < 3 {
                self.range(c, d)
            } else {
                1..=self.n[d]
            }
        };
        for k in r(2) {
            for j in r(1) {
                for i in r(0) {
                    f(self.id([i, j, k]));
                }
            }
        }
    }

    /// Fluid properties.
    pub fn fluid(&self) -> BoussinesqFluid {
        self.fluid
    }

    /// Number of cells.
    pub fn cells(&self) -> [usize; 3] {
        self.n
    }

    /// Cell widths, m.
    pub fn spacing_si(&self) -> [f64; 3] {
        self.h
    }

    /// Current time.
    pub fn time(&self) -> Time {
        Time::new::<second>(self.t)
    }

    /// Sets velocity (m s⁻¹) and temperature (K) from functions of position
    /// (m). Component c of `vel` is sampled at the centres of the c-faces,
    /// `temp` at cell centres. The velocity is then projected onto the
    /// discretely divergence-free fields.
    pub fn initialize(
        &mut self,
        vel: impl Fn([f64; 3]) -> [f64; 3],
        temp: impl Fn([f64; 3]) -> f64,
    ) {
        for k in 1..=self.n[2] {
            for j in 1..=self.n[1] {
                for i in 1..=self.n[0] {
                    let p = [i, j, k];
                    let centre = [0, 1, 2].map(|d| (p[d] as f64 - 0.5) * self.h[d]);
                    let idx = self.id(p);
                    self.temp[idx] = temp(centre);
                    for c in 0..3 {
                        let mut x = centre;
                        x[c] += 0.5 * self.h[c];
                        self.vel[c][idx] = vel(x)[c];
                    }
                }
            }
        }
        self.fill_ghosts();
        self.project();
        self.fill_ghosts();
    }

    /// Fills ghost values (and wall-normal boundary faces) from the
    /// boundary conditions. Directions are swept twice so that edge and
    /// corner ghosts are consistent.
    fn fill_ghosts(&mut self) {
        for _ in 0..2 {
            for d in 0..3 {
                self.fill_dir(d);
            }
        }
    }

    fn fill_dir(&mut self, d: usize) {
        let n = self.n;
        let (e1, e2) = ((d + 1) % 3, (d + 2) % 3);
        let s = self.stride[d];
        let nd = n[d];
        for b in 0..n[e2] + 2 {
            for a in 0..n[e1] + 2 {
                let mut p = [0; 3];
                p[e1] = a;
                p[e2] = b;
                let base = self.id(p);
                let (g0, i1, ind, g1) = (base, base + s, base + nd * s, base + (nd + 1) * s);
                if self.periodic(d) {
                    let [v0, v1, v2] = &mut self.vel;
                    for f in [v0, v1, v2, &mut self.temp, &mut self.salt] {
                        f[g0] = f[ind];
                        f[g1] = f[i1];
                    }
                    continue;
                }
                // Normal velocity: zero on both boundary faces and beyond.
                self.vel[d][g0] = 0.0;
                self.vel[d][ind] = 0.0;
                self.vel[d][g1] = 0.0;
                // Wall-face index of this row, clamped for edge ghosts.
                let face = a.clamp(1, n[e1]) - 1 + n[e1] * (b.clamp(1, n[e2]) - 1);
                for (w, (side, g, inner)) in
                    [(self.sides[d][0], g0, i1), (self.sides[d][1], g1, ind)]
                        .into_iter()
                        .enumerate()
                {
                    for c in (0..3).filter(|&c| c != d) {
                        self.vel[c][g] = match side {
                            Side::NoSlip { velocity, .. } => {
                                2.0 * velocity[c].value - self.vel[c][inner]
                            }
                            _ => self.vel[c][inner],
                        };
                    }
                    self.temp[g] = match side.thermal() {
                        Some(Thermal::Fixed(tw)) => {
                            let tw = self.wall_temp[d][w].as_ref().map_or(tw.value, |p| p[face]);
                            2.0 * tw - self.temp[inner]
                        }
                        _ => self.temp[inner],
                    };
                    self.salt[g] = self.salt[inner];
                }
            }
        }
    }

    /// Discrete divergence of every cell, s⁻¹, into `self.div` (x fastest).
    fn divergence(&mut self) {
        let n = self.n;
        let mut m = 0;
        for k in 1..=n[2] {
            for j in 1..=n[1] {
                for i in 1..=n[0] {
                    let idx = self.id([i, j, k]);
                    let mut dv = 0.0;
                    for c in 0..3 {
                        dv += (self.vel[c][idx] - self.vel[c][idx - self.stride[c]]) / self.h[c];
                    }
                    self.div[m] = dv;
                    m += 1;
                }
            }
        }
    }

    /// Largest |∇·u| over the cells, s⁻¹.
    pub fn max_divergence(&mut self) -> f64 {
        self.divergence();
        self.div.iter().fold(0.0, |m, v| m.max(v.abs()))
    }

    /// Projects the velocity onto discretely divergence-free fields:
    /// solve L φ = D u, then u ← u − G φ (Chorin 1968).
    fn project(&mut self) {
        self.divergence();
        // Remove the rounding-level mean so that the system is solvable.
        let mean = self.div.iter().sum::<f64>() / self.div.len() as f64;
        self.div.iter_mut().for_each(|v| *v -= mean);
        self.poisson.solve(&self.div, &mut self.phi);
        let n = self.n;
        let phi = |p: [usize; 3]| -> f64 {
            let q = [0, 1, 2].map(|d| if p[d] > n[d] { p[d] - n[d] } else { p[d] });
            self.phi[(q[0] - 1) + n[0] * ((q[1] - 1) + n[1] * (q[2] - 1))]
        };
        let mut corr = [Vec::new(), Vec::new(), Vec::new()];
        for c in 0..3 {
            for k in self.range(c, 2) {
                for j in self.range(c, 1) {
                    for i in self.range(c, 0) {
                        let p = [i, j, k];
                        let mut q = p;
                        q[c] += 1;
                        corr[c].push((self.id(p), (phi(q) - phi(p)) / self.h[c]));
                    }
                }
            }
        }
        for c in 0..3 {
            for &(idx, g) in &corr[c] {
                self.vel[c][idx] -= g;
            }
        }
    }

    /// Right-hand sides of momentum (without pressure) and temperature.
    fn evaluate_rhs(&mut self) {
        if self.sgs.is_some() {
            self.eddy_viscosity();
        }
        self.buoyancy_field();
        let f = self.fluid;
        let s = self.stride;
        let h = self.h;
        let active = [0, 1, 2].map(|d| self.n[d] > 1);
        let nut_store = std::mem::take(&mut self.nut);
        let sgs_nut = self.sgs.map(|_| nut_store.as_slice());
        for c in 0..3 {
            let mut out = std::mem::take(&mut self.rvel[c]);
            let v = &self.vel;
            let b = &self.buoy;
            self.for_each(c, |k| {
                let uc = &v[c];
                let mut adv = 0.0;
                let mut lap = 0.0;
                for d in (0..3).filter(|&d| active[d]) {
                    if d == c {
                        let hi = 0.5 * (uc[k] + uc[k + s[c]]);
                        let lo = 0.5 * (uc[k - s[c]] + uc[k]);
                        adv += (hi * hi - lo * lo) / h[c];
                    } else {
                        let ud = &v[d];
                        let hi = 0.5 * (ud[k] + ud[k + s[c]]) * 0.5 * (uc[k] + uc[k + s[d]]);
                        let lo = 0.5
                            * (ud[k - s[d]] + ud[k - s[d] + s[c]])
                            * 0.5
                            * (uc[k - s[d]] + uc[k]);
                        adv += (hi - lo) / h[d];
                    }
                    lap += (uc[k + s[d]] - 2.0 * uc[k] + uc[k - s[d]]) / (h[d] * h[d]);
                }
                // −(2Ω × u)_c with u_b averaged from its four nearest faces.
                let avg = |b: usize| {
                    0.25 * (v[b][k] + v[b][k + s[c]] + v[b][k - s[b]] + v[b][k - s[b] + s[c]])
                };
                let (a1, a2) = ((c + 1) % 3, (c + 2) % 3);
                let to = self.two_omega;
                let cor = if self.beta == 0.0 || c == 2 {
                    to[a1] * avg(a2) - to[a2] * avg(a1)
                } else {
                    let j = (k / s[1]) % (self.n[1] + 2);
                    if c == 0 {
                        // 2Ω_y w − ⟨f v⟩ over the four v faces (rows j−1, j).
                        let (fj, fm) = (self.f_at_v_row(j), self.f_at_v_row(j - 1));
                        let fv = 0.25
                            * (fj * (v[1][k] + v[1][k + s[0]])
                                + fm * (v[1][k - s[1]] + v[1][k - s[1] + s[0]]));
                        to[1] * avg(2) - fv
                    } else {
                        // f(y_j) ⟨u⟩ − 2Ω_x w.
                        self.f_at_v_row(j) * avg(0) - to[0] * avg(2)
                    }
                };
                let mut r = -adv + f.nu * lap - cor + self.force[c];
                if let Some(nut) = sgs_nut {
                    r += self.sgs_stress_divergence(c, k, nut);
                }
                if c == 2 {
                    r += 0.5 * (b[k] + b[k + s[2]]);
                }
                out[k] = r;
            });
            self.rvel[c] = out;
        }
        let inv_prt = self.sgs.map_or(0.0, |m| 1.0 / m.prandtl_t);
        let mut out = std::mem::take(&mut self.rtemp);
        self.scalar_rhs(&self.temp, f.kappa, inv_prt, sgs_nut, &mut out);
        self.rtemp = out;
        if let Some(kappa_s) = self.kappa_s {
            let mut out = std::mem::take(&mut self.rsalt);
            self.scalar_rhs(&self.salt, kappa_s, inv_prt, sgs_nut, &mut out);
            self.rsalt = out;
        }
        self.nut = nut_store;
    }

    /// Buoyancy at every cell centre, ghosts included (their T and S are
    /// already set by the boundary conditions).
    fn buoyancy_field(&mut self) {
        let f = self.fluid;
        let (hz, sz) = (self.h[2], self.stride[2]);
        let mut b = std::mem::take(&mut self.buoy);
        match &self.eos {
            None => {
                for (bk, &tk) in b.iter_mut().zip(&self.temp) {
                    *bk = f.g * f.beta * (tk - f.t_ref);
                }
            }
            Some(eos) => {
                for (k, bk) in b.iter_mut().enumerate() {
                    let z = ((k / sz) as f64 - 0.5) * hz;
                    *bk = eos.buoyancy_si(self.temp[k], self.salt[k], z);
                }
            }
        }
        self.buoy = b;
    }

    /// Advection–diffusion right-hand side of a cell-centred scalar `q`
    /// with molecular diffusivity `kappa` and, under LES, eddy diffusivity
    /// ν_t / Pr_t (averaged to faces).
    fn scalar_rhs(
        &self,
        q: &[f64],
        kappa: f64,
        inv_prt: f64,
        nut: Option<&[f64]>,
        out: &mut [f64],
    ) {
        let (v, s, h) = (&self.vel, self.stride, self.h);
        let active = [0, 1, 2].map(|d| self.n[d] > 1);
        self.for_each(3, |k| {
            let mut r = 0.0;
            for d in (0..3).filter(|&d| active[d]) {
                let hi = v[d][k] * 0.5 * (q[k] + q[k + s[d]]);
                let lo = v[d][k - s[d]] * 0.5 * (q[k - s[d]] + q[k]);
                r += -(hi - lo) / h[d]
                    + kappa * (q[k + s[d]] - 2.0 * q[k] + q[k - s[d]]) / (h[d] * h[d]);
                if let Some(nut) = nut {
                    let kh = 0.5 * (nut[k] + nut[k + s[d]]) * inv_prt;
                    let kl = 0.5 * (nut[k - s[d]] + nut[k]) * inv_prt;
                    r += (kh * (q[k + s[d]] - q[k]) - kl * (q[k] - q[k - s[d]])) / (h[d] * h[d]);
                }
            }
            out[k] = r;
        });
    }

    /// Resolved strain rate S_cd (c ≠ d) on the edge at the upper c-face
    /// and upper d-face of cell `k`, s⁻¹.
    #[inline]
    fn edge_strain(&self, c: usize, d: usize, k: usize) -> f64 {
        let (v, s, h) = (&self.vel, self.stride, self.h);
        0.5 * ((v[c][k + s[d]] - v[c][k]) / h[d] + (v[d][k + s[c]] - v[d][k]) / h[c])
    }

    /// ν_t = (C_s Δ)² |S| at the centre of interior cell `k`. Off-diagonal
    /// S_cd² is the mean over the four edges around the centre, so |S|² is
    /// a sum of non-negative terms.
    fn eddy_viscosity_at(&self, k: usize) -> f64 {
        let (s, h) = (self.stride, self.h);
        let active = [0, 1, 2].map(|d| self.n[d] > 1);
        let mut s2 = 0.0;
        for c in (0..3).filter(|&c| active[c]) {
            let scc = (self.vel[c][k] - self.vel[c][k - s[c]]) / h[c];
            s2 += scc * scc;
        }
        for c in 0..3 {
            for d in (c + 1..3).filter(|&d| active[c] || active[d]) {
                let e = |q: usize| self.edge_strain(c, d, q).powi(2);
                let m = 0.25 * (e(k) + e(k - s[c]) + e(k - s[d]) + e(k - s[c] - s[d]));
                s2 += 2.0 * m;
            }
        }
        self.cs_delta_sq * (2.0 * s2).sqrt()
    }

    /// ν_t = (C_s Δ)² |S| at every cell centre, then ghosts from the
    /// boundary conditions (periodic copy, or zero normal gradient at
    /// walls).
    fn eddy_viscosity(&mut self) {
        let s = self.stride;
        let mut nut = std::mem::take(&mut self.nut);
        self.for_each(3, |k| nut[k] = self.eddy_viscosity_at(k));
        for _ in 0..2 {
            for d in 0..3 {
                let (e1, e2) = ((d + 1) % 3, (d + 2) % 3);
                let st = s[d];
                let nd = self.n[d];
                for b in 0..self.n[e2] + 2 {
                    for a in 0..self.n[e1] + 2 {
                        let mut p = [0; 3];
                        p[e1] = a;
                        p[e2] = b;
                        let base = self.id(p);
                        if self.periodic(d) {
                            nut[base] = nut[base + nd * st];
                            nut[base + (nd + 1) * st] = nut[base + st];
                        } else {
                            nut[base] = nut[base + st];
                            nut[base + (nd + 1) * st] = nut[base + nd * st];
                        }
                    }
                }
            }
        }
        self.nut = nut;
    }

    /// Σ_d ∂_d(2 ν_t S_cd) on the c-face of cell `k`, m s⁻². In flux form,
    /// so it conserves momentum, and its energy production
    /// −Σ 2 ν_t S_cd S_cd is non-positive by summation by parts.
    #[inline]
    fn sgs_stress_divergence(&self, c: usize, k: usize, nut: &[f64]) -> f64 {
        let (v, s, h) = (&self.vel, self.stride, self.h);
        let mut r = 0.0;
        for d in (0..3).filter(|&d| self.n[d] > 1) {
            if d == c {
                let hi = k + s[c];
                let t_hi = 2.0 * nut[hi] * (v[c][hi] - v[c][k]) / h[c];
                let t_lo = 2.0 * nut[k] * (v[c][k] - v[c][k - s[c]]) / h[c];
                r += (t_hi - t_lo) / h[c];
            } else {
                let edge_nu = |q: usize| {
                    0.25 * (nut[q] + nut[q + s[c]] + nut[q + s[d]] + nut[q + s[c] + s[d]])
                };
                let lo = k - s[d];
                let t_hi = 2.0 * edge_nu(k) * self.edge_strain(c, d, k);
                let t_lo = 2.0 * edge_nu(lo) * self.edge_strain(c, d, lo);
                r += (t_hi - t_lo) / h[d];
            }
        }
        r
    }

    /// Adds `weight` × (diffusive heat flux through every wall face into
    /// the fluid) × face area, K m³. The flux is exactly the one the
    /// temperature right-hand side uses: (κ + ν_t/Pr_t)(T_ghost − T_inner)/Δx
    /// (normal velocity vanishes on walls, so there is no advective part),
    /// which makes Σ wall heat equal the change of [`Self::heat_content`].
    fn accumulate_wall_heat(&mut self, weight: f64) {
        let n = self.n;
        let inv_prt = self.sgs.map_or(0.0, |m| 1.0 / m.prandtl_t);
        let walls: Vec<usize> = (0..3).filter(|&d| !self.periodic(d)).collect();
        for d in walls {
            let (e1, e2) = ((d + 1) % 3, (d + 2) % 3);
            let s = self.stride[d];
            let area = self.h[e1] * self.h[e2];
            for b in 1..=n[e2] {
                for a in 1..=n[e1] {
                    let mut p = [0; 3];
                    p[e1] = a;
                    p[e2] = b;
                    let base = self.id(p);
                    let face = a - 1 + n[e1] * (b - 1);
                    for (w, g, inner) in [
                        (0, base, base + s),
                        (1, base + (n[d] + 1) * s, base + n[d] * s),
                    ] {
                        let mut k = self.fluid.kappa;
                        if self.sgs.is_some() {
                            k += 0.5 * (self.nut[g] + self.nut[inner]) * inv_prt;
                        }
                        let flux = k * (self.temp[g] - self.temp[inner]) / self.h[d];
                        self.wall_heat[d][w][face] += weight * flux * area;
                    }
                }
            }
        }
    }

    /// Prescribes a wall temperature per face on side `side` (0 = lower,
    /// 1 = upper) of direction `d`, overriding the uniform value of a
    /// [`Thermal::Fixed`] wall there (which it requires). Faces are ordered
    /// with the first tangential direction (d + 1) mod 3 fastest, then
    /// (d + 2) mod 3; `None` restores the uniform value. This is how a
    /// coupled solid hands its surface temperature to the fluid.
    pub fn set_wall_temperature(&mut self, d: usize, side: usize, values: Option<&[f64]>) {
        assert!(
            matches!(self.sides[d][side].thermal(), Some(Thermal::Fixed(_))),
            "wall {d}/{side} is not isothermal"
        );
        let m = self.n[(d + 1) % 3] * self.n[(d + 2) % 3];
        self.wall_temp[d][side] = values.map(|v| {
            assert_eq!(v.len(), m, "one temperature per wall face");
            v.to_vec()
        });
        self.fill_ghosts();
    }

    /// Heat that entered the fluid through each face of wall `side` of
    /// direction `d` during the last [`Self::step`], per unit ρc_p, K m³
    /// (multiply by ρ c_p for joules). Ordered as in
    /// [`Self::set_wall_temperature`]. Over a step,
    /// Δ[`Self::heat_content`] = Σ over all walls of this heat, to round-off.
    pub fn wall_heat(&self, d: usize, side: usize) -> &[f64] {
        &self.wall_heat[d][side]
    }

    /// Largest stable step: Δt = CFL / max(Σ_d |u_d|/Δx_d + |2Ω|,
    /// 2 max(ν, κ) Σ_d Δx_d⁻²), over active directions. SSP-RK3 is stable
    /// for central advection and rotation up to √3 on the imaginary axis
    /// and for diffusion up to about 2.5 on the real axis (Gottlieb, Shu &
    /// Tadmor 2001), so CFL ≤ 1 is safe.
    pub fn stable_time_step(&self) -> Time {
        let active: Vec<usize> = (0..3).filter(|&d| self.n[d] > 1).collect();
        let fz = self
            .f_at_v_row(0)
            .abs()
            .max(self.f_at_v_row(self.n[1]).abs());
        let to = self.two_omega;
        let rot = (to[0] * to[0] + to[1] * to[1] + fz * fz).sqrt();
        let mut adv: f64 = 0.0;
        self.for_each(3, |k| {
            let a: f64 = active
                .iter()
                .map(|&d| self.vel[d][k].abs() / self.h[d])
                .sum();
            adv = adv.max(a);
        });
        let mut nut_max: f64 = 0.0;
        if let Some(m) = self.sgs {
            // ν_t from the current field (κ_t = ν_t / Pr_t).
            let scale = 1.0_f64.max(1.0 / m.prandtl_t);
            self.for_each(3, |k| {
                nut_max = nut_max.max(self.eddy_viscosity_at(k) * scale)
            });
        }
        let diff = 2.0
            * (self
                .fluid
                .nu
                .max(self.fluid.kappa)
                .max(self.kappa_s.unwrap_or(0.0))
                + nut_max)
            * active
                .iter()
                .map(|&d| 1.0 / (self.h[d] * self.h[d]))
                .sum::<f64>();
        Time::new::<second>(self.cfl / (adv + rot).max(diff).max(f64::MIN_POSITIVE))
    }

    /// One SSP-RK3 step with a projection after every stage.
    pub fn step(&mut self, dt: Time) {
        let dt = dt.value;
        for c in 0..3 {
            self.vel0[c].copy_from_slice(&self.vel[c]);
        }
        self.temp0.copy_from_slice(&self.temp);
        if self.kappa_s.is_some() {
            self.salt0.copy_from_slice(&self.salt);
        }
        for side in self.wall_heat.iter_mut().flatten() {
            side.iter_mut().for_each(|q| *q = 0.0);
        }
        // Shu–Osher stages; the update equals u⁰ + Δt (L⁰ + L¹ + 4L²)/6,
        // so the wall heat of the step is the same combination of the
        // stage wall fluxes.
        for (stage, (a, b)) in [(0.0, 1.0), (0.75, 0.25), (1.0 / 3.0, 2.0 / 3.0)]
            .into_iter()
            .enumerate()
        {
            self.evaluate_rhs();
            self.accumulate_wall_heat([1.0, 1.0, 4.0][stage] / 6.0 * dt);
            for c in 0..3 {
                let mut v = std::mem::take(&mut self.vel[c]);
                let (v0, r) = (&self.vel0[c], &self.rvel[c]);
                self.for_each(c, |k| v[k] = a * v0[k] + b * (v[k] + dt * r[k]));
                self.vel[c] = v;
            }
            let mut t = std::mem::take(&mut self.temp);
            let (t0, r) = (&self.temp0, &self.rtemp);
            self.for_each(3, |k| t[k] = a * t0[k] + b * (t[k] + dt * r[k]));
            self.temp = t;
            if self.kappa_s.is_some() {
                let mut q = std::mem::take(&mut self.salt);
                let (q0, r) = (&self.salt0, &self.rsalt);
                self.for_each(3, |k| q[k] = a * q0[k] + b * (q[k] + dt * r[k]));
                self.salt = q;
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
        let mut steps = 0;
        while self.t < t_end {
            let dt = self.stable_time_step().value.min(t_end - self.t);
            self.step(Time::new::<second>(dt));
            if t_end - self.t < 1e-14 * t_end.abs().max(1.0) {
                self.t = t_end;
            }
            steps += 1;
        }
        steps
    }

    /// Velocity component `c` (0 = x, 1 = y, 2 = z) on the upper c-face of
    /// cell `p` (1-based; index 0 along c is the lower boundary face), m s⁻¹.
    pub fn velocity(&self, c: usize, p: [usize; 3]) -> f64 {
        self.vel[c][self.id(p)]
    }

    /// Temperature of cell `p`, 1-based; index 0 and n + 1 address ghost
    /// cells, whose mean with the adjacent cell is the wall value, K.
    pub fn temperature(&self, p: [usize; 3]) -> f64 {
        self.temp[self.id(p)]
    }

    /// Salinity (mass fraction) of cell `p`, 1-based, as for
    /// [`Self::temperature`].
    pub fn salinity(&self, p: [usize; 3]) -> f64 {
        self.salt[self.id(p)]
    }

    /// ∫ S dV (salt mass per unit reference density), m³.
    pub fn salt_content(&self) -> f64 {
        let mut s = 0.0;
        self.for_each(3, |k| s += self.salt[k]);
        s * self.volume()
    }

    fn volume(&self) -> f64 {
        self.h[0] * self.h[1] * self.h[2]
    }

    /// Kinetic energy per unit reference density, ½ ∫ |u|² dV, m⁵ s⁻².
    pub fn kinetic_energy(&self) -> f64 {
        let mut e = 0.0;
        for c in 0..3 {
            self.for_each(c, |k| e += self.vel[c][k] * self.vel[c][k]);
        }
        0.5 * e * self.volume()
    }

    /// Momentum per unit reference density, ∫ u dV, m⁴ s⁻¹.
    pub fn momentum(&self) -> [f64; 3] {
        let mut p = [0.0; 3];
        for (c, pc) in p.iter_mut().enumerate() {
            self.for_each(c, |k| *pc += self.vel[c][k]);
        }
        p.map(|v| v * self.volume())
    }

    /// ∫ T dV, K m³.
    pub fn heat_content(&self) -> f64 {
        let mut s = 0.0;
        self.for_each(3, |k| s += self.temp[k]);
        s * self.volume()
    }
}
