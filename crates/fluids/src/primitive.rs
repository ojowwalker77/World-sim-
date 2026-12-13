//! Hydrostatic primitive equations on the sphere in σ = p/p_s coordinates:
//! a dry, global, three-dimensional atmospheric dynamical core by the
//! spectral transform method (Hoskins & Simmons, Q. J. R. Meteorol. Soc.
//! 101, 637–655 (1975); Simmons & Burridge, Mon. Weather Rev. 109, 758–766
//! (1981)).
//!
//! ```text
//! ∂v/∂t = −(ζ + f) k×v − σ̇ ∂v/∂σ − R T ∇ln p_s − ∇(Φ + |v|²/2)
//! ∂T/∂t = −v·∇T − σ̇ ∂T/∂σ + κ T ω/p
//! ∂ln p_s/∂t = −∫₀¹ (δ + v·∇ln p_s) dσ
//! ∂Φ/∂ln σ = −R T,   Φ(σ = 1) = Φ_s
//! ```
//!
//! with κ = R/c_p. Momentum is integrated as vorticity ζ and divergence δ
//! on each level. The vertical discretisation is that of Simmons & Burridge
//! (1981) for σ levels, which conserves mass, total energy and angular
//! momentum in the semi-discrete equations, keeps the isothermal
//! hydrostatic pressure-gradient force exactly zero over topography, and
//! uses α_k = 1 − (σ_{k−½}/Δσ_k) ln(σ_{k+½}/σ_{k−½}) (α₁ = ln 2) for the
//! full-level geopotential. Time: classical RK4.
//!
//! Moist air (optional, [`PrimitiveEquations::with_moisture`]) follows
//! the ECMWF IFS formulation (IFS Documentation Cy49r1, Part III, eqs.
//! 2.1–2.6): specific humidity q is advected like T, the pressure gradient
//! and the hydrostatic equation use the virtual temperature
//! T_v = T(1 + (1/ε − 1)q) with ε = M_w/M_a, and the energy-conversion term
//! becomes κ T_v ω/((1 + (δ − 1)q)p) with δ = c_p,vap/c_p,dry. Large-scale
//! condensation is an isobaric saturation adjustment after each step, with
//! the condensate rained out at once.
//!
//! Model card: `docs/models/primitive-equations.md`.

use crate::clouds::{MicrophysicsColumn, WarmRain};
use crate::sphere::{Planet, SphericalHarmonics};
use crate::tracer_transport::{GaussianCells, TracerTransport};
use crate::water_enthalpy;
use rayon::prelude::*;
use rustfft::num_complex::Complex;
use worldsim_thermo::humid_air;
use worldsim_thermo::iapws95::WATER;
use worldsim_thermo::ice::TRIPLE_POINT_TEMPERATURE;
use worldsim_units::prelude::*;
use worldsim_units::si::{
    mass_density::kilogram_per_cubic_meter, thermodynamic_temperature::kelvin, time::second,
};

type C64 = Complex<f64>;

/// Dry-air gas constants of a [`PrimitiveEquations`] model.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DryAir {
    /// Specific gas constant R, J kg⁻¹ K⁻¹.
    pub r: f64,
    /// Specific heat at constant pressure c_p, J kg⁻¹ K⁻¹.
    pub cp: f64,
}

impl DryAir {
    /// From SI quantities.
    pub fn new(r: SpecificHeatCapacity, cp: SpecificHeatCapacity) -> Self {
        assert!(r.value > 0.0 && cp.value > r.value);
        Self {
            r: r.value,
            cp: cp.value,
        }
    }

    /// κ = R/c_p.
    pub fn kappa(&self) -> f64 {
        self.r / self.cp
    }
}

/// Water vapour carried by a [`PrimitiveEquations`] model.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Moisture {
    /// ε = M_w/M_a, the ratio of the molar masses of water and dry air.
    pub epsilon: f64,
    /// Isobaric heat capacity of water vapour c_p,vap, J kg⁻¹ K⁻¹.
    pub cp_vapour: f64,
    /// Whether supersaturation condenses after each step.
    pub condensation: bool,
    /// Cloud microphysics: with it, condensate stays as prognostic cloud
    /// water and precipitates through [`WarmRain`]; without it, condensate
    /// rains out at once.
    pub clouds: Option<WarmRain>,
}

impl Moisture {
    /// Water vapour in air: ε from the CIPM-2007 dry-air molar mass
    /// ([`humid_air::molar_mass_ratio`]) and c_p,vap of the ideal gas from
    /// IAPWS-95 at the triple-point temperature (1 mg m⁻³). Over
    /// 200–310 K the ideal-gas c_p,vap varies by under 1 %. Condensation on.
    pub fn water_vapour() -> Self {
        let cp = WATER
            .state(
                ThermodynamicTemperature::new::<kelvin>(TRIPLE_POINT_TEMPERATURE),
                MassDensity::new::<kilogram_per_cubic_meter>(1e-6),
            )
            .isobaric_heat_capacity();
        Self {
            epsilon: humid_air::molar_mass_ratio(),
            cp_vapour: cp.value,
            condensation: true,
            clouds: None,
        }
    }

    /// The same vapour with prognostic cloud water and warm-rain
    /// microphysics (condensation on).
    pub fn with_clouds(self, microphysics: WarmRain) -> Self {
        Self {
            condensation: true,
            clouds: Some(microphysics),
            ..self
        }
    }

    /// The same vapour without condensation (adiabatic tracer runs).
    pub fn without_condensation(self) -> Self {
        Self {
            condensation: false,
            ..self
        }
    }
}

/// Isobaric saturation adjustment of a supersaturated parcel: returns
/// (T′, q′) with q′ = q_s(T′, p) and
/// c_p,m (T′ − T) = L(T′)(q − q′), c_p,m = (1 − q)c_p,dry + q c_p,vap,
/// condensing to liquid at or above 273.16 K and to ice below (the stable
/// condensed phase). An unsaturated parcel is returned unchanged.
pub fn saturation_adjustment(t: f64, p: f64, q: f64, cp_dry: f64, cp_vapour: f64) -> (f64, f64) {
    let ice = |x: f64| x < TRIPLE_POINT_TEMPERATURE;
    let qs = |x: f64| humid_air::saturation_specific_humidity_si(x, p, ice(x));
    if q <= qs(t) {
        return (t, q);
    }
    let latent = |x: f64| {
        if ice(x) {
            humid_air::latent_heat_sublimation_si(x)
        } else {
            humid_air::latent_heat_vaporization_si(x)
        }
    };
    let cpm = (1.0 - q) * cp_dry + q * cp_vapour;
    let f = |x: f64| cpm * (x - t) - latent(x) * (q - qs(x));
    let x = increasing_root(f, t);
    (x, qs(x))
}

/// Root of an increasing function `f` of temperature (K), starting from
/// `x0`: a bracket is found by doubling steps from 1 K, then Newton steps
/// with a centred-difference slope are taken while they stay inside the
/// bracket, bisection otherwise. The moist-equilibrium functions this
/// serves have kinks and jumps at 273.16 K (phase switch, and the
/// Murphy–Koop / Wagner–Pruß join of e_s,liq), where plain Newton can
/// leave the physical range; if f jumps across zero there, the result is
/// that point.
pub(crate) fn increasing_root(f: impl Fn(f64) -> f64, x0: f64) -> f64 {
    let f0 = f(x0);
    if f0 == 0.0 {
        return x0;
    }
    let dir = if f0 > 0.0 { -1.0 } else { 1.0 };
    let (mut lo, mut hi) = (x0, x0);
    let mut step = 1.0;
    for _ in 0..60 {
        let y = x0 + dir * step;
        if (f(y) > 0.0) == (f0 > 0.0) {
            if dir > 0.0 {
                lo = y
            } else {
                hi = y
            }
            step *= 2.0;
        } else {
            if dir > 0.0 {
                hi = y
            } else {
                lo = y
            }
            break;
        }
    }
    let mut x = x0;
    for _ in 0..200 {
        let fx = f(x);
        if fx == 0.0 {
            return x;
        }
        if fx > 0.0 {
            hi = x;
        } else {
            lo = x;
        }
        let h = 1e-4;
        let d = (f(x + h) - f(x - h)) / (2.0 * h);
        let newton = x - fx / d;
        let next = if d > 0.0 && newton > lo && newton < hi {
            newton
        } else {
            0.5 * (lo + hi)
        };
        // Converged when a Newton step is at round-off, or the bracket has
        // collapsed (a jump across zero).
        if (next - x).abs() <= 1e-14 * x || hi - lo <= 4.0 * f64::EPSILON * x {
            return next;
        }
        x = next;
    }
    x
}

/// Physics acting on one column: forcing, friction, heating. Called at
/// every grid column at every Runge–Kutta stage with the column's winds
/// (m s⁻¹) and temperatures (K), top to bottom at the full σ levels; adds
/// tendencies (m s⁻², K s⁻¹) to `du`, `dv`, `dt`.
pub trait ColumnForcing: Send + Sync {
    /// Adds the tendencies of one column to `out`.
    fn tendencies(&self, col: &ColumnState, out: &mut ColumnTendency);
}

/// One model column as seen by [`ColumnForcing`], SI units, top to bottom.
#[derive(Debug, Clone, Copy)]
pub struct ColumnState<'a> {
    /// Model time, s.
    pub time: f64,
    /// Length of the current time step, s (the last step's length outside
    /// a step; 0 before the first). Implicit column schemes (vertical
    /// diffusion) return (X(t + Δt) − X(t))/Δt as their tendency.
    pub dt: f64,
    /// Latitude and longitude, rad.
    pub lat: f64,
    /// Longitude, rad.
    pub lon: f64,
    /// Full-level σ (K values).
    pub sigma: &'a [f64],
    /// Half-level σ (K + 1 values, 0 at the top, 1 at the surface).
    pub sigma_half: &'a [f64],
    /// Surface pressure, Pa.
    pub ps: f64,
    /// Eastward and northward wind, m s⁻¹.
    pub u: &'a [f64],
    /// Northward wind, m s⁻¹.
    pub v: &'a [f64],
    /// Temperature, K.
    pub t: &'a [f64],
    /// Specific humidity, kg kg⁻¹ (zero for dry air).
    pub q: &'a [f64],
    /// Cloud liquid water, kg kg⁻¹ of moist air; empty when the model
    /// carries no cloud water ([`Moisture::with_clouds`]).
    pub cloud_water: &'a [f64],
    /// Cloud ice, kg kg⁻¹ of moist air; empty when the model carries no
    /// cloud ice.
    pub cloud_ice: &'a [f64],
    /// Isobaric heat capacity of each layer, c_p,m = c_p(1 + (δ − 1)q),
    /// J kg⁻¹ K⁻¹: heating dT/dt = (g/c_p,m) ∂F/∂p conserves the model's
    /// energy with it.
    pub cp: &'a [f64],
    /// Gravitational acceleration, m s⁻².
    pub gravity: f64,
    /// Dry-air gas constant R, J kg⁻¹ K⁻¹.
    pub r_dry: f64,
    /// Dry-air heat capacity c_p, J kg⁻¹ K⁻¹.
    pub cp_dry: f64,
    /// 1/ε − 1 (T_v = T(1 + (1/ε − 1)q)); zero for dry air.
    pub virtual_factor: f64,
    /// c_p,vap − c_p,dry, J kg⁻¹ K⁻¹; zero for dry air.
    pub cp_vapour_excess: f64,
    /// Height of each full level above the surface, (Φ_k − Φ_s)/g, m, from
    /// the model's own hydrostatic relation with T_v.
    pub height: &'a [f64],
    /// The surface under the column, when the model is coupled to one
    /// ([`PrimitiveEquations::set_surface`]).
    pub surface: Option<&'a SurfaceColumn>,
}

/// Aerodynamic roughness of a surface.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Roughness {
    /// Fixed roughness lengths for momentum, heat and moisture, m (land,
    /// ice).
    Fixed {
        /// Momentum roughness length z₀ₘ, m.
        z0m: f64,
        /// Heat roughness length z₀ₕ, m.
        z0h: f64,
        /// Moisture roughness length z₀q, m.
        z0q: f64,
    },
    /// Open water: roughness from the friction velocity (COARE 3.0,
    /// Fairall et al. 2003), with the kinematic viscosity of the air at the
    /// surface, m² s⁻¹.
    Ocean {
        /// Kinematic viscosity of air ν, m² s⁻¹.
        air_kinematic_viscosity: f64,
    },
}

/// State of the surface under one column, set by the surface model before
/// each step (SI units).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SurfaceColumn {
    /// Skin temperature T_s, K.
    pub t_skin: f64,
    /// Specific humidity of air in equilibrium with the surface, kg kg⁻¹
    /// (saturation over water or ice at T_s and p_s, times any wetness or
    /// salinity factor).
    pub q_surface: f64,
    /// Aerodynamic roughness.
    pub roughness: Roughness,
    /// Albedo for direct sunlight.
    pub albedo_direct: f64,
    /// Albedo for diffuse sunlight.
    pub albedo_diffuse: f64,
    /// Longwave emissivity.
    pub emissivity: f64,
}

/// What passes between the atmosphere and the surface in one column. All
/// fluxes are positive upward (from the surface into the atmosphere),
/// W m⁻², kg m⁻² s⁻¹ or N m⁻². After a step they are means over the step
/// with the RK4 stage weights, i.e. exactly what the atmosphere received.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct SurfaceExchange {
    /// Sensible heat flux H, W m⁻².
    pub sensible_heat: f64,
    /// Water vapour flux E (evaporation), kg m⁻² s⁻¹.
    pub evaporation: f64,
    /// Surface stress on the atmosphere, eastward component, N m⁻² (the
    /// atmosphere loses eastward momentum when positive).
    pub stress_x: f64,
    /// Surface stress, northward component, N m⁻².
    pub stress_y: f64,
    /// ∂H/∂T_s with the transfer coefficient held fixed, W m⁻² K⁻¹.
    pub dsensible_dtskin: f64,
    /// ∂E/∂q_surface with the transfer coefficient held fixed, kg m⁻² s⁻¹.
    pub devaporation_dqsurface: f64,
    /// Total energy the atmosphere gains from the turbulent fluxes, W m⁻²
    /// (H plus the change of c_p,m T as vapour is added).
    pub energy_into_atmosphere: f64,
    /// Downward shortwave at the surface, W m⁻².
    pub sw_down: f64,
    /// Upward shortwave at the surface (reflected), W m⁻².
    pub sw_up: f64,
    /// Downward longwave at the surface, W m⁻².
    pub lw_down: f64,
    /// Upward longwave at the surface, W m⁻².
    pub lw_up: f64,
    /// Rain reaching the surface, kg m⁻² s⁻¹ (downward).
    pub rain: f64,
    /// Snow reaching the surface, kg m⁻² s⁻¹ (downward).
    pub snow: f64,
    /// Incoming shortwave at the top of the atmosphere, W m⁻² (zero
    /// without radiation; the same step weights as the surface terms).
    pub toa_sw_down: f64,
    /// Reflected shortwave leaving the top of the atmosphere, W m⁻².
    pub toa_sw_up: f64,
    /// Downward longwave at the top (normally zero), W m⁻².
    pub toa_lw_down: f64,
    /// Outgoing longwave radiation at the top, W m⁻².
    pub toa_lw_up: f64,
    /// Energy that phase changes inside the column physics (convection)
    /// add to the air, W m⁻², measured as the model's total energy
    /// (Σ c_p,m T Δp/g; see [`PrimitiveEquations::mass_and_energy`]):
    /// Σ_k (c_p,m Ṫ_k + (c_p,v − c_p) T_k q̇_k) Δp_k/g. The large-scale
    /// microphysics after the step is not included here; it is in
    /// [`PrimitiveEquations::latent_energy`].
    pub latent_heating: f64,
    /// Energy the flux correction of [`PrimitiveEquations::add_surface_correction`]
    /// adds to the air, W m⁻²: ΔH + (c_p,v − c_p) T_K ΔE in the lowest
    /// layer K.
    pub correction_heating: f64,
    /// Enthalpy of the water vapour that non-precipitating column physics
    /// (the boundary layer's evaporation and mixing, flux corrections)
    /// adds, W m⁻²: Σ_k h_v(T_k) q̇_k Δp_k/g in the reference of
    /// [`crate::water_enthalpy`] (liquid at the triple point).
    pub evaporation_enthalpy: f64,
    /// Heating by non-radiative, non-precipitating column physics (the
    /// boundary layer, flux corrections, any friction or relaxation),
    /// measured as the rate of change of E it causes minus E's count of
    /// the vapour it adds, Σ_k (c_p,v − c_p) T_k q̇_k Δp_k/g; W m⁻². Unlike
    /// `energy_into_atmosphere` (the surface-layer formula) it includes
    /// what the boundary layer's mixing of dry static energy does to E.
    pub sensible_heating: f64,
    /// Enthalpy carried out of the air by precipitation (convection and
    /// microphysics), W m⁻², in the same reference: defined so that the
    /// air's energy E_R = E + water_reference_energy changes by exactly
    /// −precipitation_enthalpy + water_mass_energy in those processes. It
    /// leaves at the temperature where it formed (no heat exchange while
    /// falling).
    pub precipitation_enthalpy: f64,
    /// Energy of the dry air that changes of water at fixed p_s create or
    /// destroy, −c_p Σ_k T_k ẇ_k Δp_k/g (w = total water), W m⁻²: rain
    /// leaving replaces its mass with dry air, evaporation displaces dry
    /// air, because p_s does not respond to water sources and sinks.
    pub water_mass_energy: f64,
}

impl SurfaceExchange {
    fn axpy(&mut self, o: &SurfaceExchange, w: f64) {
        self.sensible_heat += w * o.sensible_heat;
        self.evaporation += w * o.evaporation;
        self.stress_x += w * o.stress_x;
        self.stress_y += w * o.stress_y;
        self.dsensible_dtskin += w * o.dsensible_dtskin;
        self.devaporation_dqsurface += w * o.devaporation_dqsurface;
        self.energy_into_atmosphere += w * o.energy_into_atmosphere;
        self.sw_down += w * o.sw_down;
        self.sw_up += w * o.sw_up;
        self.lw_down += w * o.lw_down;
        self.lw_up += w * o.lw_up;
        self.rain += w * o.rain;
        self.snow += w * o.snow;
        self.toa_sw_down += w * o.toa_sw_down;
        self.toa_sw_up += w * o.toa_sw_up;
        self.toa_lw_down += w * o.toa_lw_down;
        self.toa_lw_up += w * o.toa_lw_up;
        self.latent_heating += w * o.latent_heating;
        self.correction_heating += w * o.correction_heating;
        self.evaporation_enthalpy += w * o.evaporation_enthalpy;
        self.sensible_heating += w * o.sensible_heating;
        self.precipitation_enthalpy += w * o.precipitation_enthalpy;
        self.water_mass_energy += w * o.water_mass_energy;
    }
}

/// Tendencies a [`ColumnForcing`] adds, per level.
#[derive(Debug)]
pub struct ColumnTendency<'a> {
    /// du/dt, m s⁻².
    pub du: &'a mut [f64],
    /// dv/dt, m s⁻².
    pub dv: &'a mut [f64],
    /// dT/dt, K s⁻¹.
    pub dt: &'a mut [f64],
    /// dq/dt, s⁻¹ (ignored for dry air).
    pub dq: &'a mut [f64],
    /// Surface exchange this forcing contributes (fluxes it computes).
    pub surface: &'a mut SurfaceExchange,
}

/// The Held & Suarez (Bull. Am. Meteorol. Soc. 75, 1825–1830 (1994))
/// idealised climate forcing: Newtonian relaxation of T towards a radiative
/// equilibrium T_eq(φ, p) and Rayleigh friction in the boundary layer,
///
/// ```text
/// T_eq = max{200 K, [315 K − ΔT_y sin²φ − Δθ_z ln(p/p₀) cos²φ] (p/p₀)^κ}
/// k_T = k_a + (k_s − k_a) max(0, (σ − σ_b)/(1 − σ_b)) cos⁴φ
/// k_v = k_f max(0, (σ − σ_b)/(1 − σ_b))
/// ```
///
/// with k_f = 1 day⁻¹, k_a = 1/40 day⁻¹, k_s = 1/4 day⁻¹, σ_b = 0.7,
/// ΔT_y = 60 K, Δθ_z = 10 K, p₀ = 10⁵ Pa. It stands in for radiation and
/// turbulence in benchmark climate runs of dynamical cores; it is a
/// prescribed relaxation, not a physical model of either.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HeldSuarez {
    /// κ = R/c_p of the model's air.
    pub kappa: f64,
}

impl ColumnForcing for HeldSuarez {
    fn tendencies(&self, col: &ColumnState, out: &mut ColumnTendency) {
        let day = 86_400.0;
        let (kf, ka, ks) = (1.0 / day, 1.0 / (40.0 * day), 1.0 / (4.0 * day));
        let (sb, dty, dtz, p0) = (0.7, 60.0, 10.0, 1.0e5);
        let (sn, cs) = col.lat.sin_cos();
        for k in 0..col.sigma.len() {
            let p = col.sigma[k] * col.ps;
            let teq = ((315.0 - dty * sn * sn - dtz * (p / p0).ln() * cs * cs)
                * (p / p0).powf(self.kappa))
            .max(200.0);
            let w = ((col.sigma[k] - sb) / (1.0 - sb)).max(0.0);
            let kt = ka + (ks - ka) * w * cs.powi(4);
            out.du[k] -= kf * w * col.u[k];
            out.dv[k] -= kf * w * col.v[k];
            out.dt[k] -= kt * (col.t[k] - teq);
        }
    }
}

/// Prognostic state: per level ζ, δ, T (spectral), and ln p_s.
#[derive(Debug, Clone)]
struct State {
    zeta: Vec<Vec<C64>>,
    delta: Vec<Vec<C64>>,
    temp: Vec<Vec<C64>>,
    /// Specific humidity per level; empty for dry air.
    q: Vec<Vec<C64>>,
    /// Condensate per species (cloud liquid, then cloud ice when the
    /// microphysics has ice) and level; empty without clouds.
    cloud: Vec<Vec<Vec<C64>>>,
    /// With grid-point water transport: specific humidity per level on the
    /// grid (instead of `q`).
    gq: Vec<Vec<f64>>,
    /// With grid-point water transport: condensate per species and level
    /// on the grid (instead of `cloud`).
    gcloud: Vec<Vec<Vec<f64>>>,
    lnps: Vec<C64>,
}

impl State {
    fn axpy(&self, k: &State, s: f64) -> State {
        let f = |a: &[C64], b: &[C64]| a.iter().zip(b).map(|(x, y)| x + y * s).collect();
        let g = |a: &[Vec<C64>], b: &[Vec<C64>]| -> Vec<Vec<C64>> {
            if b.is_empty() {
                return a.to_vec();
            }
            a.iter().zip(b).map(|(x, y)| f(x, y)).collect()
        };
        // Grid fields; an empty tendency adds nothing.
        let r = |a: &[Vec<f64>], b: &[Vec<f64>]| -> Vec<Vec<f64>> {
            if b.is_empty() {
                return a.to_vec();
            }
            a.iter()
                .zip(b)
                .map(|(x, y)| x.iter().zip(y).map(|(p, q)| p + q * s).collect())
                .collect()
        };
        State {
            zeta: g(&self.zeta, &k.zeta),
            delta: g(&self.delta, &k.delta),
            temp: g(&self.temp, &k.temp),
            q: g(&self.q, &k.q),
            cloud: if k.cloud.is_empty() {
                self.cloud.clone()
            } else {
                self.cloud
                    .iter()
                    .zip(&k.cloud)
                    .map(|(a, b)| g(a, b))
                    .collect()
            },
            gq: r(&self.gq, &k.gq),
            gcloud: if k.gcloud.is_empty() {
                self.gcloud.clone()
            } else {
                self.gcloud
                    .iter()
                    .zip(&k.gcloud)
                    .map(|(a, b)| r(a, b))
                    .collect()
            },
            lnps: f(&self.lnps, &k.lnps),
        }
    }
}

/// Grid fields of one level.
#[derive(Debug, Clone)]
pub struct LevelGrid {
    /// Eastward wind u, m s⁻¹ (latitude-major, nlat × nlon).
    pub u: Vec<f64>,
    /// Northward wind v, m s⁻¹.
    pub v: Vec<f64>,
    /// Temperature T, K.
    pub temperature: Vec<f64>,
    /// Relative vorticity ζ, s⁻¹.
    pub vorticity: Vec<f64>,
    /// Specific humidity q, kg kg⁻¹ (zero for dry air).
    pub humidity: Vec<f64>,
    /// Cloud liquid water q_c, kg kg⁻¹ (zero without clouds).
    pub cloud_water: Vec<f64>,
    /// Cloud ice q_i, kg kg⁻¹ (zero without ice microphysics).
    pub cloud_ice: Vec<f64>,
}

/// Global hydrostatic dynamical core in σ coordinates.
#[derive(Debug)]
pub struct PrimitiveEquations {
    sht: SphericalHarmonics,
    planet: Planet,
    gas: DryAir,
    /// Half-level σ, from 0 (top) to 1 (surface), K + 1 values.
    half: Vec<f64>,
    dsig: Vec<f64>,
    alpha: Vec<f64>,
    /// ln(σ_{k+½}/σ_{k−½}) (infinite for the top layer; never used there).
    logr: Vec<f64>,
    coriolis: Vec<f64>,
    phis: Vec<f64>,
    state: State,
    t: f64,
    /// Length of the current (or last) step, s.
    step_dt: f64,
    /// Surface pressure at the start of the current step (grid-point
    /// water), Pa.
    step_ps0: Vec<f64>,
    forcing: Vec<Box<dyn ColumnForcing>>,
    /// Surface under each grid column, when coupled.
    surface: Option<Vec<SurfaceColumn>>,
    /// Step-mean surface exchange of the last step.
    exchange: Vec<SurfaceExchange>,
    /// Lagged corrections [ΔH (W m⁻²), ΔE (kg m⁻² s⁻¹)] applied in the next
    /// step.
    correction: Option<Vec<[f64; 2]>>,
    moisture: Option<Moisture>,
    /// Accumulated precipitation per grid point, kg m⁻².
    rain: Vec<f64>,
    /// Change of total energy by condensation so far, J.
    latent: f64,
    /// Accumulated energy from phase changes (microphysics, condensation
    /// and convection) per grid column, J m⁻².
    latent_column: Vec<f64>,
    /// Accumulated energy from flux corrections per grid column, J m⁻².
    correction_column: Vec<f64>,
    /// Water (kg) and energy (J) added so far by the spectral truncation
    /// of grid-point microphysics increments.
    defect: [f64; 2],
    /// Grid-point transport of water (vapour and condensate), when on.
    transport: Option<TracerTransport>,
    /// Largest |factor − 1| of the global water fixer so far.
    fixer: f64,
    /// Semi-implicit time stepping, when on.
    semi: Option<SemiImplicit>,
}

/// Linear gravity-wave terms about an isothermal state at rest, for
/// semi-implicit time stepping (Hoskins & Simmons 1975; Simmons, Hoskins &
/// Burridge 1978), discretised exactly as the model's own Simmons–Burridge
/// hydrostatic and energy equations.
#[derive(Debug, Clone)]
struct SemiImplicit {
    /// Reference temperature T_r, K.
    t_ref: f64,
    /// Hydrostatic matrix: Φ_k = Σ_j γ_kj T_j (above the surface).
    gamma: Vec<Vec<f64>>,
    /// Energy matrix: ∂T_k/∂t = −Σ_j τ_kj D_j.
    tau: Vec<Vec<f64>>,
    /// Layer thicknesses Δσ: ∂ln p_s/∂t = −Σ_k Δσ_k D_k.
    nu: Vec<f64>,
    /// Total wavenumber n of each spectral index.
    degree: Vec<usize>,
    /// Cached (β, inverse of I + β² n(n+1)/a² B for every n).
    inverse: Option<(f64, Vec<Vec<Vec<f64>>>)>,
}

/// ARK2 of Giraldo, Kelly & Constantinescu (SIAM J. Sci. Comput. 35,
/// B1162–B1194 (2013)), as `TSARKIMEX2E` in PETSc: second order, explicit
/// and L-stable singly diagonally implicit parts with the same weights.
const ARK2_EXPLICIT: [[f64; 3]; 3] = [
    [0.0, 0.0, 0.0],
    [2.0 - std::f64::consts::SQRT_2, 0.0, 0.0],
    [
        (3.0 - 2.0 * std::f64::consts::SQRT_2) / 6.0,
        (3.0 + 2.0 * std::f64::consts::SQRT_2) / 6.0,
        0.0,
    ],
];
const ARK2_IMPLICIT: [[f64; 3]; 3] = [
    [0.0, 0.0, 0.0],
    [
        1.0 - std::f64::consts::FRAC_1_SQRT_2,
        1.0 - std::f64::consts::FRAC_1_SQRT_2,
        0.0,
    ],
    [
        0.5 * std::f64::consts::FRAC_1_SQRT_2,
        0.5 * std::f64::consts::FRAC_1_SQRT_2,
        1.0 - std::f64::consts::FRAC_1_SQRT_2,
    ],
];

/// Grid winds (U, V) = (u, v) cos φ of every level.
type LevelWinds = Vec<(Vec<f64>, Vec<f64>)>;

/// One stage of a step: surface exchange, grid winds, weight.
type Stage = (Option<Vec<SurfaceExchange>>, Option<LevelWinds>, f64);

/// Inverse of a small dense matrix (Gauss–Jordan, partial pivoting).
fn invert(m: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = m.len();
    let mut a: Vec<Vec<f64>> = m.to_vec();
    let mut inv: Vec<Vec<f64>> = (0..n)
        .map(|i| (0..n).map(|j| if i == j { 1.0 } else { 0.0 }).collect())
        .collect();
    for c in 0..n {
        let p = (c..n)
            .max_by(|&i, &j| a[i][c].abs().total_cmp(&a[j][c].abs()))
            .expect("non-empty");
        a.swap(c, p);
        inv.swap(c, p);
        let d = a[c][c];
        for j in 0..n {
            a[c][j] /= d;
            inv[c][j] /= d;
        }
        for i in 0..n {
            if i != c {
                let f = a[i][c];
                if f != 0.0 {
                    for j in 0..n {
                        a[i][j] -= f * a[c][j];
                        inv[i][j] -= f * inv[c][j];
                    }
                }
            }
        }
    }
    inv
}

impl std::fmt::Debug for dyn ColumnForcing {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("ColumnForcing")
    }
}

impl PrimitiveEquations {
    /// Model at truncation T with the given half-level σ values (strictly
    /// increasing from 0 to 1).
    pub fn new(trunc: usize, planet: Planet, gas: DryAir, half_levels: &[f64]) -> Self {
        let k = half_levels.len() - 1;
        assert!(k >= 1 && half_levels[0] == 0.0 && half_levels[k] == 1.0);
        assert!(half_levels.windows(2).all(|w| w[1] > w[0]));
        let dsig: Vec<f64> = half_levels.windows(2).map(|w| w[1] - w[0]).collect();
        let logr: Vec<f64> = half_levels.windows(2).map(|w| (w[1] / w[0]).ln()).collect();
        let alpha = (0..k)
            .map(|j| {
                if j == 0 {
                    std::f64::consts::LN_2
                } else {
                    1.0 - half_levels[j] / dsig[j] * logr[j]
                }
            })
            .collect();
        let sht = SphericalHarmonics::new(trunc);
        let nlon = sht.nlon();
        let coriolis = sht
            .sin_latitudes()
            .iter()
            .flat_map(|&mu| std::iter::repeat(2.0 * planet.omega * mu).take(nlon))
            .collect();
        let len = sht.len();
        let zero = vec![C64::new(0.0, 0.0); len];
        let size = sht.nlat() * nlon;
        Self {
            sht,
            planet,
            gas,
            half: half_levels.to_vec(),
            dsig,
            alpha,
            logr,
            coriolis,
            phis: vec![0.0; size],
            state: State {
                zeta: vec![zero.clone(); k],
                delta: vec![zero.clone(); k],
                temp: vec![zero.clone(); k],
                q: Vec::new(),
                cloud: Vec::new(),
                gq: Vec::new(),
                gcloud: Vec::new(),
                lnps: zero,
            },
            t: 0.0,
            step_dt: 0.0,
            step_ps0: Vec::new(),
            forcing: Vec::new(),
            surface: None,
            exchange: vec![SurfaceExchange::default(); size],
            correction: None,
            moisture: None,
            rain: vec![0.0; size],
            latent: 0.0,
            latent_column: Vec::new(),
            correction_column: Vec::new(),
            defect: [0.0; 2],
            transport: None,
            fixer: 0.0,
            semi: None,
        }
    }

    /// Adds column physics (forcing, friction, heating), evaluated inside
    /// every Runge–Kutta stage.
    /// Several forcings add up, in the order given.
    pub fn with_forcing(mut self, forcing: impl ColumnForcing + 'static) -> Self {
        self.forcing.push(Box::new(forcing));
        self
    }

    /// Sets the surface under every grid column (grid order, latitude
    /// major), used by forcings until changed. Call before each step when
    /// coupled to a surface model.
    pub fn set_surface(&mut self, surface: Vec<SurfaceColumn>) {
        assert_eq!(
            surface.len(),
            self.exchange.len(),
            "one surface per grid column"
        );
        self.surface = Some(surface);
    }

    /// Step-mean surface exchange of the last step, per grid column.
    pub fn surface_exchange(&self) -> &[SurfaceExchange] {
        &self.exchange
    }

    /// Flux corrections [ΔH (W m⁻²), ΔE (kg m⁻² s⁻¹)] per grid column, from
    /// a surface model that solved its skin implicitly: the atmosphere
    /// receives them in the lowest layer during the next step (in addition
    /// to the fluxes it computes), so the exchange balances exactly.
    pub fn add_surface_correction(&mut self, correction: Vec<[f64; 2]>) {
        assert_eq!(
            correction.len(),
            self.exchange.len(),
            "one correction per grid column"
        );
        self.correction = Some(correction);
    }

    /// Carries water vapour (initially q = 0; see
    /// [`PrimitiveEquations::initialize_humidity`]).
    pub fn with_moisture(mut self, moisture: Moisture) -> Self {
        let zero = vec![C64::new(0.0, 0.0); self.sht.len()];
        self.state.q = vec![zero; self.levels()];
        if let Some(c) = moisture.clouds {
            let species = if c.ice.is_some() { 2 } else { 1 };
            self.state.cloud = vec![self.state.q.clone(); species];
        }
        self.moisture = Some(moisture);
        self
    }

    /// Moves water vapour and condensate on the grid with the conservative,
    /// monotone flux-form semi-Lagrangian scheme of
    /// [`crate::tracer_transport`] instead of spectrally, so that they stay
    /// non-negative next to sharp cloud edges. Call after
    /// [`PrimitiveEquations::with_moisture`]. Mixing ratios are those of
    /// the transported air, and a global factor per species keeps the
    /// model's water exactly conserved ([`PrimitiveEquations::water_fixer`];
    /// docs/models/tracer-transport.md).
    pub fn with_grid_point_water(mut self) -> Self {
        assert!(self.moisture.is_some(), "model has no moisture");
        let cells = GaussianCells::new(
            self.sht.sin_latitudes(),
            self.sht.weights(),
            self.sht.nlon(),
            self.planet.radius,
        );
        self.transport = Some(TracerTransport::new(cells, &self.half));
        let sht = &self.sht;
        self.state.gq = self.state.q.iter().map(|x| sht.synthesis(x)).collect();
        self.state.gcloud = self
            .state
            .cloud
            .iter()
            .map(|c| c.iter().map(|x| sht.synthesis(x)).collect())
            .collect();
        self.state.q.clear();
        self.state.cloud.clear();
        self
    }

    /// Specific humidity of level k of state s on the grid.
    fn humidity_grid(&self, s: &State, k: usize) -> Vec<f64> {
        if self.transport.is_some() {
            s.gq[k].clone()
        } else {
            self.sht.synthesis(&s.q[k])
        }
    }

    /// Condensate species `sp` of level k of state s on the grid.
    fn condensate_grid(&self, s: &State, sp: usize, k: usize) -> Vec<f64> {
        if self.transport.is_some() {
            s.gcloud[sp][k].clone()
        } else {
            self.sht.synthesis(&s.cloud[sp][k])
        }
    }

    /// Number of condensate species carried.
    fn species(&self) -> usize {
        self.state.cloud.len().max(self.state.gcloud.len())
    }

    /// Sets the specific humidity `q(λ, φ, σ)` (kg kg⁻¹) at the full levels.
    pub fn initialize_humidity(&mut self, q: impl Fn(f64, f64, f64) -> f64 + Sync) {
        assert!(self.moisture.is_some(), "model has no moisture");
        let (nlat, nlon) = (self.sht.nlat(), self.sht.nlon());
        let sigma = self.full_levels();
        let grids: Vec<Vec<f64>> = sigma
            .par_iter()
            .map(|&s| {
                let mut g = vec![0.0; nlat * nlon];
                for j in 0..nlat {
                    let lat = self.sht.sin_latitudes()[j].asin();
                    for i in 0..nlon {
                        g[j * nlon + i] = q(self.sht.longitude(i), lat, s);
                    }
                }
                g
            })
            .collect();
        if self.transport.is_some() {
            self.state.gq = grids;
        } else {
            self.state.q = grids.iter().map(|g| self.sht.analysis(g)).collect();
        }
    }

    /// (1/ε − 1, δ − 1) for moist air, zeros for dry air.
    fn moist_factors(&self) -> (f64, f64) {
        match self.moisture {
            Some(m) => (1.0 / m.epsilon - 1.0, m.cp_vapour / self.gas.cp - 1.0),
            None => (0.0, 0.0),
        }
    }

    /// Applies `f` to every grid column of the given level fields (u, v
    /// are U = u cos φ, V = v cos φ; q may be empty for dry air), in
    /// parallel; results in grid order.
    #[allow(clippy::too_many_arguments)]
    fn map_grid_columns<R: Send>(
        &self,
        time: f64,
        lnps_grid: &[f64],
        u: &[&[f64]],
        v: &[&[f64]],
        t: &[&[f64]],
        q: &[&[f64]],
        cloud: &[Vec<&[f64]>],
        f: impl Fn(&ColumnState) -> R + Sync,
    ) -> Vec<R> {
        let nk = self.levels();
        let nlon = self.sht.nlon();
        let sigma = self.full_levels();
        let (virt, dcp) = self.moist_factors();
        let r = self.gas.r;
        (0..lnps_grid.len())
            .into_par_iter()
            .map(|i| {
                let mu = self.sht.sin_latitudes()[i / nlon];
                let c = (1.0 - mu * mu).sqrt();
                let cu: Vec<f64> = (0..nk).map(|k| u[k][i] / c).collect();
                let cv: Vec<f64> = (0..nk).map(|k| v[k][i] / c).collect();
                let ct: Vec<f64> = (0..nk).map(|k| t[k][i]).collect();
                let cq: Vec<f64> = (0..nk)
                    .map(|k| if q.is_empty() { 0.0 } else { q[k][i] })
                    .collect();
                let cp: Vec<f64> = cq.iter().map(|x| self.gas.cp * (1.0 + dcp * x)).collect();
                let species = |n: usize| -> Vec<f64> {
                    cloud
                        .get(n)
                        .map(|c| (0..nk).map(|k| c[k][i]).collect())
                        .unwrap_or_default()
                };
                let (cw, ci) = (species(0), species(1));
                // Heights from the Simmons–Burridge hydrostatic relation.
                let mut height = vec![0.0; nk];
                let mut below = 0.0;
                for k in (0..nk).rev() {
                    let rtv = r * ct[k] * (1.0 + virt * cq[k]);
                    height[k] = (below + self.alpha[k] * rtv) / self.planet.g;
                    if k > 0 {
                        below += rtv * self.logr[k];
                    }
                }
                f(&ColumnState {
                    time,
                    dt: self.step_dt,
                    lat: mu.asin(),
                    lon: self.sht.longitude(i % nlon),
                    sigma: &sigma,
                    sigma_half: &self.half,
                    ps: lnps_grid[i].exp(),
                    u: &cu,
                    v: &cv,
                    t: &ct,
                    q: &cq,
                    cloud_water: &cw,
                    cloud_ice: &ci,
                    cp: &cp,
                    gravity: self.planet.g,
                    r_dry: r,
                    cp_dry: self.gas.cp,
                    virtual_factor: virt,
                    cp_vapour_excess: self.gas.cp * dcp,
                    height: &height,
                    surface: self.surface.as_ref().map(|s| &s[i]),
                })
            })
            .collect()
    }

    /// Evaluates `f` on every column of the current state (diagnostics:
    /// fluxes, column integrals), in grid order (latitude-major).
    pub fn map_columns<R: Send>(&self, f: impl Fn(&ColumnState) -> R + Sync) -> Vec<R> {
        let (lg, uc, vc, tg, qg, cg) = self.grid_columns_now();
        let us: Vec<&[f64]> = uc.iter().map(|x| x.as_slice()).collect();
        let vs: Vec<&[f64]> = vc.iter().map(|x| x.as_slice()).collect();
        let ts: Vec<&[f64]> = tg.iter().map(|x| x.as_slice()).collect();
        let qs: Vec<&[f64]> = qg.iter().map(|x| x.as_slice()).collect();
        let cs: Vec<Vec<&[f64]>> = cg
            .iter()
            .map(|c| c.iter().map(|x| x.as_slice()).collect())
            .collect();
        self.map_grid_columns(self.t, &lg, &us, &vs, &ts, &qs, &cs, f)
    }

    /// Grid ln p_s, per-level U, V, T, q and per-species, per-level
    /// condensate of the current state.
    #[allow(clippy::type_complexity)]
    fn grid_columns_now(
        &self,
    ) -> (
        Vec<f64>,
        Vec<Vec<f64>>,
        Vec<Vec<f64>>,
        Vec<Vec<f64>>,
        Vec<Vec<f64>>,
        Vec<Vec<Vec<f64>>>,
    ) {
        let a = self.planet.radius;
        let lg = self.sht.synthesis(&self.state.lnps);
        let (mut uc, mut vc, mut tg, mut qg) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for k in 0..self.levels() {
            let psi = self.sht.inverse_laplacian(&self.state.zeta[k], a);
            let chi = self.sht.inverse_laplacian(&self.state.delta[k], a);
            let (u, v) = self.sht.velocity(&psi, &chi, a);
            uc.push(u);
            vc.push(v);
            tg.push(self.sht.synthesis(&self.state.temp[k]));
            if self.moisture.is_some() {
                qg.push(self.humidity_grid(&self.state, k));
            }
        }
        let cg = (0..self.species())
            .map(|sp| {
                (0..self.levels())
                    .map(|k| self.condensate_grid(&self.state, sp, k))
                    .collect()
            })
            .collect();
        (lg, uc, vc, tg, qg, cg)
    }

    /// Column-physics tendencies on the grid for the given level fields:
    /// per level (du, dv, dT, dq).
    #[allow(clippy::type_complexity, clippy::too_many_arguments)]
    fn column_tendencies(
        &self,
        time: f64,
        lnps_grid: &[f64],
        u: &[&[f64]],
        v: &[&[f64]],
        t: &[&[f64]],
        q: &[&[f64]],
        cloud: &[Vec<&[f64]>],
    ) -> Option<([Vec<Vec<f64>>; 4], Vec<SurfaceExchange>)> {
        if self.forcing.is_empty() && self.correction.is_none() {
            return None;
        }
        let nk = self.levels();
        let size = lnps_grid.len();
        let moist = self.moisture.is_some();
        let results = self.map_grid_columns(time, lnps_grid, u, v, t, q, cloud, |col| {
            let mut o = [vec![0.0; nk], vec![0.0; nk], vec![0.0; nk], vec![0.0; nk]];
            let mut ex = SurfaceExchange::default();
            let [du, dv, dt, dq] = &mut o;
            let cpv = col.cp_dry + col.cp_vapour_excess;
            for forcing in &self.forcing {
                let (dt0, dq0, du0, dv0) = (dt.clone(), dq.clone(), du.clone(), dv.clone());
                let precip0 = ex.rain + ex.snow;
                let toa0 = ex.toa_sw_down + ex.toa_lw_up + ex.toa_sw_up;
                forcing.tendencies(
                    col,
                    &mut ColumnTendency {
                        du,
                        dv,
                        dt,
                        dq,
                        surface: &mut ex,
                    },
                );
                if ex.toa_sw_down + ex.toa_lw_up + ex.toa_sw_up != toa0 {
                    // Radiation: reported by its fluxes.
                    continue;
                }
                // Energy and water accounting of this forcing in the reference of
                // `water_enthalpy` (E_R = E + Σ m q (h_v − c_p,v T)).
                let (mut power, mut offset, mut evap, mut vap, mut mass) =
                    (0.0, 0.0, 0.0, 0.0, 0.0);
                for k in 0..nk {
                    let m = (col.sigma_half[k + 1] - col.sigma_half[k]) * col.ps / col.gravity;
                    let (tk, x) = (col.t[k], dq[k] - dq0[k]);
                    power += m
                        * (col.cp[k] * (dt[k] - dt0[k])
                            + col.cp_vapour_excess * tk * x
                            + col.u[k] * (du[k] - du0[k])
                            + col.v[k] * (dv[k] - dv0[k]));
                    if x != 0.0 {
                        let hv = water_enthalpy::vapour(tk, cpv);
                        offset += m * (hv - cpv * tk) * x;
                        evap += m * hv * x;
                        vap += m * col.cp_vapour_excess * tk * x;
                        mass -= m * col.cp_dry * tk * x;
                    }
                }
                ex.water_mass_energy += mass;
                if ex.rain + ex.snow != precip0 {
                    // Precipitating: what E_R lost beyond the dry-air term.
                    ex.precipitation_enthalpy += mass - power - offset;
                } else {
                    ex.evaporation_enthalpy += evap;
                    ex.sensible_heating += power - vap;
                }
            }
            (o, ex)
        });
        let mut cols = Vec::with_capacity(size);
        let mut exchange = Vec::with_capacity(size);
        let mut exchange_heating = vec![0.0; size];
        for (i, (mut o, mut ex)) in results.into_iter().enumerate() {
            if let Some(c) = &self.correction {
                // Lowest layer: dT = g ΔH/(c_p,m Δp), dq = g ΔE/Δp.
                let k = nk - 1;
                let dp = self.dsig[k] * lnps_grid[i].exp();
                let qk = if moist { q[k][i] } else { 0.0 };
                let cpm = self.gas.cp * (1.0 + self.moist_factors().1 * qk);
                o[2][k] += self.planet.g * c[i][0] / (cpm * dp);
                let mut heating = c[i][0];
                if moist {
                    o[3][k] += self.planet.g * c[i][1] / dp;
                    let tk = t[k][i];
                    let vap = self.gas.cp * self.moist_factors().1 * tk * c[i][1];
                    heating += vap;
                    ex.evaporation_enthalpy +=
                        water_enthalpy::vapour(tk, self.gas.cp * (1.0 + self.moist_factors().1))
                            * c[i][1];
                    ex.water_mass_energy -= self.gas.cp * tk * c[i][1];
                }
                exchange_heating[i] = heating;
            }
            ex.correction_heating = exchange_heating[i];
            if let Some(c) = &self.correction {
                ex.sensible_heating += c[i][0];
            }
            cols.push(o);
            exchange.push(ex);
        }
        let mut out = [
            vec![vec![0.0; size]; nk],
            vec![vec![0.0; size]; nk],
            vec![vec![0.0; size]; nk],
            vec![vec![0.0; size]; nk],
        ];
        for (i, c) in cols.into_iter().enumerate() {
            for (f, x) in out.iter_mut().zip(c) {
                for k in 0..nk {
                    f[k][i] = x[k];
                }
            }
        }
        Some((out, exchange))
    }

    /// Equally spaced σ half levels for `k` layers.
    pub fn uniform_levels(k: usize) -> Vec<f64> {
        (0..=k).map(|i| i as f64 / k as f64).collect()
    }

    /// The planet (radius, rotation, gravity).
    pub fn planet(&self) -> Planet {
        self.planet
    }

    /// Number of layers.
    pub fn levels(&self) -> usize {
        self.dsig.len()
    }

    /// Full-level σ_k, the mid-points of the layers.
    pub fn full_levels(&self) -> Vec<f64> {
        self.half.windows(2).map(|w| 0.5 * (w[0] + w[1])).collect()
    }

    /// The horizontal transform (grid layout).
    pub fn transform(&self) -> &SphericalHarmonics {
        &self.sht
    }

    /// Model time.
    pub fn time(&self) -> Time {
        Time::new::<second>(self.t)
    }

    /// Sets the state. `surface(λ, φ)` returns [p_s (Pa), Φ_s (m² s⁻²)];
    /// `air(λ, φ, σ)` returns [u, v (m s⁻¹), T (K)] at the full levels.
    pub fn initialize(
        &mut self,
        surface: impl Fn(f64, f64) -> [f64; 2],
        air: impl Fn(f64, f64, f64) -> [f64; 3] + Sync,
    ) {
        let (nlat, nlon) = (self.sht.nlat(), self.sht.nlon());
        let size = nlat * nlon;
        let lat = |j: usize| self.sht.sin_latitudes()[j].asin();
        let (mut lnps, mut phis) = (vec![0.0; size], vec![0.0; size]);
        for j in 0..nlat {
            for i in 0..nlon {
                let [ps, ph] = surface(self.sht.longitude(i), lat(j));
                lnps[j * nlon + i] = ps.ln();
                phis[j * nlon + i] = ph;
            }
        }
        self.state.lnps = self.sht.analysis(&lnps);
        // Keep Φ_s band-limited like every other field.
        self.phis = self.sht.synthesis(&self.sht.analysis(&phis));
        let a = self.planet.radius;
        let sigma = self.full_levels();
        let fields: Vec<_> = sigma
            .par_iter()
            .map(|&s| {
                let (mut uu, mut vv, mut tt) = (vec![0.0; size], vec![0.0; size], vec![0.0; size]);
                for j in 0..nlat {
                    let mu = self.sht.sin_latitudes()[j];
                    let c = (1.0 - mu * mu).sqrt();
                    for i in 0..nlon {
                        let [u, v, t] = air(self.sht.longitude(i), mu.asin(), s);
                        uu[j * nlon + i] = u * c;
                        vv[j * nlon + i] = v * c;
                        tt[j * nlon + i] = t;
                    }
                }
                let mu_: Vec<f64> = uu.iter().map(|x| -x).collect();
                (
                    self.sht.divergence_form(&vv, &mu_, a),
                    self.sht.divergence_form(&uu, &vv, a),
                    self.sht.analysis(&tt),
                )
            })
            .collect();
        for (k, (z, d, t)) in fields.into_iter().enumerate() {
            self.state.zeta[k] = z;
            self.state.delta[k] = d;
            self.state.temp[k] = t;
        }
        self.t = 0.0;
    }

    /// Tendency of a state, the surface exchange of the column physics,
    /// and, with grid-point water transport, the grid winds (U, V) = (u, v)
    /// cos φ of every level.
    #[allow(clippy::type_complexity)]
    fn tendency(
        &self,
        s: &State,
        time: f64,
    ) -> (State, Option<Vec<SurfaceExchange>>, Option<LevelWinds>) {
        let grid_water = self.transport.is_some();
        let ns = s.cloud.len().max(s.gcloud.len());
        let sht = &self.sht;
        let a = self.planet.radius;
        let (r, kappa) = (self.gas.r, self.gas.kappa());
        let nk = self.levels();
        let nlon = sht.nlon();
        let size = sht.nlat() * nlon;
        let zero = vec![C64::new(0.0, 0.0); sht.len()];
        // Surface-pressure gradient: (1/a)∂ln p_s/∂λ and (1−μ²)/a ∂ln p_s/∂μ.
        let (gx, gy) = sht.velocity(&zero, &s.lnps, a);
        let one_minus_mu2: Vec<f64> = (0..size)
            .map(|k| {
                let mu = sht.sin_latitudes()[k / nlon];
                1.0 - mu * mu
            })
            .collect();
        // Level grid fields.
        struct Lv {
            u: Vec<f64>,
            v: Vec<f64>,
            zeta: Vec<f64>,
            delta: Vec<f64>,
            temp: Vec<f64>,
            q: Vec<f64>,
            qc: Vec<Vec<f64>>,
            tv: Vec<f64>,
            dd: Vec<f64>,
            vgl: Vec<f64>,
        }
        let (virt, dcp) = self.moist_factors();
        let moist = self.moisture.is_some();
        let lv: Vec<Lv> = (0..nk)
            .into_par_iter()
            .map(|k| {
                let psi = sht.inverse_laplacian(&s.zeta[k], a);
                let chi = sht.inverse_laplacian(&s.delta[k], a);
                let (u, v) = sht.velocity(&psi, &chi, a);
                let zeta = sht.synthesis(&s.zeta[k]);
                let delta = sht.synthesis(&s.delta[k]);
                let temp = sht.synthesis(&s.temp[k]);
                let q = if moist {
                    self.humidity_grid(s, k)
                } else {
                    vec![0.0; size]
                };
                let qc: Vec<Vec<f64>> = (0..ns).map(|sp| self.condensate_grid(s, sp, k)).collect();
                let tv = (0..size).map(|i| temp[i] * (1.0 + virt * q[i])).collect();
                let vgl: Vec<f64> = (0..size)
                    .map(|q| (u[q] * gx[q] + v[q] * gy[q]) / one_minus_mu2[q])
                    .collect();
                let dd = (0..size).map(|q| delta[q] + vgl[q]).collect();
                Lv {
                    u,
                    v,
                    zeta,
                    delta,
                    temp,
                    q,
                    qc,
                    tv,
                    dd,
                    vgl,
                }
            })
            .collect();
        // Column integrals: ∂ln p_s/∂t, σ̇ at half levels, partial sums.
        let mut partial = vec![vec![0.0; size]; nk + 1]; // Σ_{j<k} D_j Δσ_j
        for k in 0..nk {
            for q in 0..size {
                partial[k + 1][q] = partial[k][q] + lv[k].dd[q] * self.dsig[k];
            }
        }
        let dlnps: Vec<f64> = partial[nk].iter().map(|x| -x).collect();
        let sdot: Vec<Vec<f64>> = (0..=nk)
            .map(|k| {
                if k == 0 || k == nk {
                    vec![0.0; size]
                } else {
                    (0..size)
                        .map(|q| -self.half[k] * dlnps[q] - partial[k][q])
                        .collect()
                }
            })
            .collect();
        // Geopotential at full levels.
        let mut phi = vec![vec![0.0; size]; nk];
        let mut below = self.phis.clone(); // Φ at half level k + ½
        for k in (0..nk).rev() {
            for q in 0..size {
                phi[k][q] = below[q] + self.alpha[k] * r * lv[k].tv[q];
            }
            if k > 0 {
                for q in 0..size {
                    below[q] += r * lv[k].tv[q] * self.logr[k];
                }
            }
        }
        // σ̇ ∂X/∂σ at full level k (Simmons & Burridge 1981, eq. 3.8);
        // `which` selects u cos φ, v cos φ, T or q.
        let field = |j: usize, which: usize, q: usize| -> f64 {
            match which {
                0 => lv[j].u[q],
                1 => lv[j].v[q],
                2 => lv[j].temp[q],
                3 => lv[j].q[q],
                w => lv[j].qc[w - 4][q],
            }
        };
        let vadv = |which: usize, k: usize, q: usize| -> f64 {
            let mut x = 0.0;
            if k + 1 < nk {
                x += sdot[k + 1][q] * (field(k + 1, which, q) - field(k, which, q));
            }
            if k > 0 {
                x += sdot[k][q] * (field(k, which, q) - field(k - 1, which, q));
            }
            x / (2.0 * self.dsig[k])
        };
        let forced_all = if !self.forcing.is_empty() || self.correction.is_some() {
            let lg = sht.synthesis(&s.lnps);
            let us: Vec<&[f64]> = lv.iter().map(|l| l.u.as_slice()).collect();
            let vs: Vec<&[f64]> = lv.iter().map(|l| l.v.as_slice()).collect();
            let ts: Vec<&[f64]> = lv.iter().map(|l| l.temp.as_slice()).collect();
            let qs: Vec<&[f64]> = if moist {
                lv.iter().map(|l| l.q.as_slice()).collect()
            } else {
                Vec::new()
            };
            let cs: Vec<Vec<&[f64]>> = (0..ns)
                .map(|w| lv.iter().map(|l| l.qc[w].as_slice()).collect())
                .collect();
            self.column_tendencies(time, &lg, &us, &vs, &ts, &qs, &cs)
        } else {
            None
        };
        let forced = forced_all.as_ref().map(|(f, _)| f);
        #[allow(clippy::type_complexity)]
        let out: Vec<(Vec<C64>, Vec<C64>, Vec<C64>, Vec<C64>, Vec<Vec<C64>>)> = (0..nk)
            .into_par_iter()
            .map(|k| {
                let l = &lv[k];
                let (mut fu, mut fv) = (vec![0.0; size], vec![0.0; size]);
                let (mut ge, mut tu, mut tv, mut tsrc) = (
                    vec![0.0; size],
                    vec![0.0; size],
                    vec![0.0; size],
                    vec![0.0; size],
                );
                for q in 0..size {
                    let eta = l.zeta[q] + self.coriolis[q];
                    fu[q] = eta * l.v[q] - vadv(0, k, q) - r * l.tv[q] * gx[q];
                    fv[q] = -eta * l.u[q] - vadv(1, k, q) - r * l.tv[q] * gy[q];
                    ge[q] =
                        phi[k][q] + (l.u[q] * l.u[q] + l.v[q] * l.v[q]) / (2.0 * one_minus_mu2[q]);
                    tu[q] = l.u[q] * l.temp[q];
                    tv[q] = l.v[q] * l.temp[q];
                    // ω/p at full level k (Simmons & Burridge 1981).
                    let mut wp = l.vgl[q] - self.alpha[k] * l.dd[q];
                    if k > 0 {
                        wp -= self.logr[k] * partial[k][q] / self.dsig[k];
                    }
                    tsrc[q] = l.temp[q] * l.delta[q] - vadv(2, k, q)
                        + kappa * l.tv[q] * wp / (1.0 + dcp * l.q[q]);
                    if let Some([fdu, fdv, fdt, _]) = forced {
                        // Forcing tendencies of u, v times cos φ for U, V.
                        let c = one_minus_mu2[q].sqrt();
                        fu[q] += fdu[k][q] * c;
                        fv[q] += fdv[k][q] * c;
                        tsrc[q] += fdt[k][q];
                    }
                }
                let mfu: Vec<f64> = fu.iter().map(|x| -x).collect();
                let dz = sht.divergence_form(&fv, &mfu, a);
                let mut dd = sht.divergence_form(&fu, &fv, a);
                let gs = sht.analysis(&ge);
                for m in 0..=sht.truncation() {
                    for n in m..=sht.truncation() {
                        let i = sht.index(m, n);
                        dd[i] += gs[i] * ((n * (n + 1)) as f64 / (a * a));
                    }
                }
                let adv = sht.divergence_form(&tu, &tv, a);
                let src = sht.analysis(&tsrc);
                let dt: Vec<C64> = src.iter().zip(&adv).map(|(x, y)| x - y).collect();
                let dq = if moist && !grid_water {
                    let qu: Vec<f64> = (0..size).map(|q| l.u[q] * l.q[q]).collect();
                    let qv: Vec<f64> = (0..size).map(|q| l.v[q] * l.q[q]).collect();
                    let qsrc: Vec<f64> = (0..size)
                        .map(|q| {
                            let f = forced.map_or(0.0, |[.., fdq]| fdq[k][q]);
                            l.q[q] * l.delta[q] - vadv(3, k, q) + f
                        })
                        .collect();
                    let adv = sht.divergence_form(&qu, &qv, a);
                    let src = sht.analysis(&qsrc);
                    src.iter().zip(&adv).map(|(x, y)| x - y).collect()
                } else {
                    Vec::new()
                };
                // Condensate: advected like q, no forcing (spectral transport
                // only; grid-point water moves after the step).
                let spectral_cloud: &[Vec<f64>] = if grid_water { &[] } else { &l.qc };
                let dqc: Vec<Vec<C64>> = spectral_cloud
                    .iter()
                    .enumerate()
                    .map(|(sp, c)| {
                        let cu: Vec<f64> = (0..size).map(|q| l.u[q] * c[q]).collect();
                        let cv: Vec<f64> = (0..size).map(|q| l.v[q] * c[q]).collect();
                        let csrc: Vec<f64> = (0..size)
                            .map(|q| c[q] * l.delta[q] - vadv(4 + sp, k, q))
                            .collect();
                        let adv = sht.divergence_form(&cu, &cv, a);
                        let src = sht.analysis(&csrc);
                        src.iter().zip(&adv).map(|(x, y)| x - y).collect()
                    })
                    .collect();
                (dz, dd, dt, dq, dqc)
            })
            .collect();
        let mut zeta = Vec::with_capacity(nk);
        let mut delta = Vec::with_capacity(nk);
        let mut temp = Vec::with_capacity(nk);
        let mut q = Vec::new();
        let mut cloud: Vec<Vec<Vec<C64>>> = vec![Vec::with_capacity(nk); s.cloud.len()];
        // Grid-point water: only the column physics changes q within the
        // step.
        // The transport carries Q = q δp* of the air at the start of the
        // step, so a stage's change of q (made with that stage's p_s) is
        // rescaled to the start-of-step air: the column water then changes
        // by exactly the stage-weighted exchange (evaporation − rain).
        let gq: Vec<Vec<f64>> = match (grid_water, forced) {
            (true, Some([.., fdq])) => {
                let ps: Vec<f64> = sht.synthesis(&s.lnps).iter().map(|x| x.exp()).collect();
                let p0 = &self.step_ps0;
                fdq.iter()
                    .map(|lev| {
                        lev.iter()
                            .enumerate()
                            .map(|(i, x)| match p0.get(i) {
                                Some(p) => x * ps[i] / p,
                                None => *x,
                            })
                            .collect()
                    })
                    .collect()
            }
            _ => Vec::new(),
        };
        let winds = grid_water.then(|| {
            lv.iter()
                .map(|l| (l.u.clone(), l.v.clone()))
                .collect::<Vec<_>>()
        });
        for (z, d, t, w, c) in out {
            zeta.push(z);
            delta.push(d);
            temp.push(t);
            if moist && !grid_water {
                q.push(w);
            }
            for (sp, x) in c.into_iter().enumerate() {
                cloud[sp].push(x);
            }
        }
        (
            State {
                zeta,
                delta,
                temp,
                q,
                cloud,
                gq,
                gcloud: Vec::new(),
                lnps: sht.analysis(&dlnps),
            },
            forced_all.map(|(_, e)| e),
            winds,
        )
    }

    /// One time step: classical RK4, or the semi-implicit IMEX scheme when
    /// [`PrimitiveEquations::with_semi_implicit`] is on.
    pub fn step(&mut self, dt: Time) {
        let h = dt.value;
        let s0 = self.state.clone();
        let t0 = self.t;
        self.step_dt = h;
        if self.transport.is_some() {
            self.step_ps0 = self
                .sht
                .synthesis(&s0.lnps)
                .iter()
                .map(|x| x.exp())
                .collect();
        }
        #[allow(clippy::type_complexity)]
        let stages: Vec<Stage> = if self.semi.is_some() {
            self.imex_step(&s0, t0, h)
        } else {
            let (k1, e1, w1) = self.tendency(&s0, t0);
            let (k2, e2, w2) = self.tendency(&s0.axpy(&k1, 0.5 * h), t0 + 0.5 * h);
            let (k3, e3, w3) = self.tendency(&s0.axpy(&k2, 0.5 * h), t0 + 0.5 * h);
            let (k4, e4, w4) = self.tendency(&s0.axpy(&k3, h), t0 + h);
            self.state = s0
                .axpy(&k1, h / 6.0)
                .axpy(&k2, h / 3.0)
                .axpy(&k3, h / 3.0)
                .axpy(&k4, h / 6.0);
            vec![
                (e1, w1, 1.0 / 6.0),
                (e2, w2, 1.0 / 3.0),
                (e3, w3, 1.0 / 3.0),
                (e4, w4, 1.0 / 6.0),
            ]
        };
        self.t += h;
        if self.transport.is_some() {
            let winds: Vec<(LevelWinds, f64)> = stages
                .iter()
                .map(|(_, w, b)| (w.clone().expect("grid winds"), *b))
                .collect();
            self.transport_water(h, &s0, &winds);
        }
        // Step-mean exchange with the stage weights: exactly what the
        // atmosphere received.
        for x in self.exchange.iter_mut() {
            *x = SurfaceExchange::default();
        }
        for (e, _, w) in stages {
            if let Some(e) = e {
                for (x, y) in self.exchange.iter_mut().zip(&e) {
                    x.axpy(y, w);
                }
            }
        }
        self.correction = None;
        // Precipitation from column physics (convection) joins the total,
        // and so do the energies of its phase changes and of the flux
        // corrections.
        for (r, x) in self.rain.iter_mut().zip(&self.exchange) {
            *r += (x.rain + x.snow) * h;
        }
        let size = self.exchange.len();
        self.latent_column.resize(size, 0.0);
        self.correction_column.resize(size, 0.0);
        let mut convective = vec![0.0; size];
        for (i, x) in self.exchange.iter().enumerate() {
            self.latent_column[i] += x.latent_heating * h;
            self.correction_column[i] += x.correction_heating * h;
            convective[i] = x.latent_heating * h;
        }
        let a2 = self.planet.radius * self.planet.radius;
        self.latent += self.sht.integrate(&convective) * a2;
        if self.moisture.is_some_and(|m| m.condensation) {
            self.condense(h);
        }
    }

    /// Grid-point transport of water over a step from `s0` with the RK4
    /// stage winds: the time-mean winds (RK4 weights) on the C grid drive
    /// the flux-form semi-Lagrangian scheme, then the global water fixer.
    #[allow(clippy::type_complexity)]
    fn transport_water(&mut self, h: f64, s0: &State, stages: &[(LevelWinds, f64)]) {
        let transport = self.transport.as_ref().expect("grid-point water");
        let (nlat, nlon) = (self.sht.nlat(), self.sht.nlon());
        let size = nlat * nlon;
        let mu = self.sht.sin_latitudes();
        let me = transport.cells().mu_edges();
        let faces: Vec<(Vec<f64>, Vec<f64>)> = (0..self.levels())
            .into_par_iter()
            .map(|k| {
                let mut um = vec![0.0; size];
                let mut vm = vec![0.0; size];
                for (st, w) in stages {
                    for n in 0..size {
                        um[n] += w * st[k].0[n];
                        vm[n] += w * st[k].1[n];
                    }
                }
                // East faces: u = U/cos φ averaged between neighbours.
                let mut uf = vec![0.0; size];
                for j in 0..nlat {
                    let c = (1.0 - mu[j] * mu[j]).sqrt();
                    for i in 0..nlon {
                        let e = j * nlon + (i + 1) % nlon;
                        uf[j * nlon + i] = 0.5 * (um[j * nlon + i] + um[e]) / c;
                    }
                }
                // μ faces: V = v cos φ interpolated linearly in μ.
                let mut vf = vec![0.0; (nlat + 1) * nlon];
                for j in 1..nlat {
                    let x = (me[j] - mu[j - 1]) / (mu[j] - mu[j - 1]);
                    for i in 0..nlon {
                        let (a, b) = (vm[(j - 1) * nlon + i], vm[j * nlon + i]);
                        vf[j * nlon + i] = a + x * (b - a);
                    }
                }
                (uf, vf)
            })
            .collect();
        let (uf, vf): (Vec<Vec<f64>>, Vec<Vec<f64>>) = faces.into_iter().unzip();
        let ps0: Vec<f64> = self
            .sht
            .synthesis(&s0.lnps)
            .iter()
            .map(|x| x.exp())
            .collect();
        let mut tracers = Vec::with_capacity(1 + self.state.gcloud.len());
        tracers.push(std::mem::take(&mut self.state.gq));
        tracers.append(&mut self.state.gcloud);
        let moved = transport.step(h, &ps0, &uf, &vf, &mut tracers);
        // Mixing ratios are Q/δp* of the transported air (a uniform q
        // stays uniform). The model measures water with its spectral air
        // mass, which differs from the transported one by the truncation of
        // the two discretisations (Jöckel et al. 2001); a global factor per
        // species restores the transported water exactly.
        let ps = self.surface_pressure();
        let column = |t: &[Vec<f64>], p: &[f64]| -> f64 {
            let w: Vec<f64> = (0..size)
                .map(|n| {
                    p[n] * (0..self.levels())
                        .map(|k| t[k][n] * self.dsig[k])
                        .sum::<f64>()
                })
                .collect();
            self.sht.integrate(&w)
        };
        let mut fixer = self.fixer;
        for t in tracers.iter_mut() {
            let target = column(t, &moved.surface_pressure);
            let have = column(t, &ps);
            if have != 0.0 {
                let f = target / have;
                fixer = fixer.max((f - 1.0).abs());
                for lev in t.iter_mut() {
                    for x in lev.iter_mut() {
                        *x *= f;
                    }
                }
            }
        }
        self.fixer = fixer;
        let mut it = tracers.into_iter();
        self.state.gq = it.next().expect("vapour");
        self.state.gcloud = it.collect();
    }

    /// Large-scale condensation: saturation adjustment of every grid point
    /// (p = σ p_s), condensate rained out at once. The increments of T and
    /// q are added to the spectral state; the rain and the energy change
    /// are accumulated.
    fn condense(&mut self, h: f64) {
        let m = self.moisture.expect("moist model");
        if let Some(micro) = m.clouds {
            self.microphysics(&micro, h);
            return;
        }
        let cpd = self.gas.cp;
        let ps = self.surface_pressure();
        let sigma = self.full_levels();
        let g = self.planet.g;
        let sht = &self.sht;
        let st = &self.state;
        let t_old: Vec<Vec<f64>> = (0..self.levels())
            .into_par_iter()
            .map(|k| sht.synthesis(&st.temp[k]))
            .collect();
        let q_old: Vec<Vec<f64>> = (0..self.levels())
            .into_par_iter()
            .map(|k| self.humidity_grid(st, k))
            .collect();
        let inc: Vec<(Vec<f64>, Vec<f64>)> = (0..self.levels())
            .into_par_iter()
            .map(|k| {
                let (t, q) = (&t_old[k], &q_old[k]);
                let mut dt = vec![0.0; t.len()];
                let mut dq = vec![0.0; t.len()];
                for i in 0..t.len() {
                    let (t1, q1) =
                        saturation_adjustment(t[i], sigma[k] * ps[i], q[i], cpd, m.cp_vapour);
                    dt[i] = t1 - t[i];
                    dq[i] = q1 - q[i];
                }
                (dt, dq)
            })
            .collect();
        let mut heat = vec![0.0; ps.len()];
        for (k, (dt, dq)) in inc.iter().enumerate() {
            if dq.iter().all(|&x| x == 0.0) {
                continue;
            }
            let w = self.dsig[k] / g;
            for i in 0..ps.len() {
                let fall = -dq[i] * ps[i] * w;
                self.rain[i] += fall;
                // Condensate phase from the adjusted temperature (ice below
                // the triple point, as in saturation_adjustment).
                if t_old[k][i] + dt[i] < TRIPLE_POINT_TEMPERATURE {
                    self.exchange[i].snow += fall / h;
                } else {
                    self.exchange[i].rain += fall / h;
                }
                // Change of c_p,m T (the energy of mass_and_energy).
                let (t0, q0) = (t_old[k][i], q_old[k][i]);
                let d = m.cp_vapour / cpd - 1.0;
                let mk = ps[i] * w;
                let de = mk * cpd * ((1.0 + d * (q0 + dq[i])) * (t0 + dt[i]) - (1.0 + d * q0) * t0);
                heat[i] += de;
                // Water reference accounting (see SurfaceExchange): the
                // condensate leaves at once, carrying what E_R loses beyond
                // the dry-air term.
                let t1 = t0 + dt[i];
                let o = |t: f64| water_enthalpy::vapour(t, m.cp_vapour) - m.cp_vapour * t;
                let offset = mk * (o(t1) * (q0 + dq[i]) - o(t0) * q0);
                let mass = -mk * cpd * t1 * dq[i];
                self.exchange[i].precipitation_enthalpy += (mass - de - offset) / h;
                self.exchange[i].water_mass_energy += mass / h;
            }
            let at = self.sht.analysis(dt);
            for (x, y) in self.state.temp[k].iter_mut().zip(&at) {
                *x += y;
            }
            if self.transport.is_some() {
                for (x, y) in self.state.gq[k].iter_mut().zip(dq) {
                    *x += y;
                }
            } else {
                let aq = self.sht.analysis(dq);
                for (x, y) in self.state.q[k].iter_mut().zip(&aq) {
                    *x += y;
                }
            }
        }
        let a2 = self.planet.radius * self.planet.radius;
        self.latent += self.sht.integrate(&heat) * a2;
        self.latent_column.resize(heat.len(), 0.0);
        for (x, e) in self.latent_column.iter_mut().zip(&heat) {
            *x += e;
        }
    }

    /// Cloud microphysics of every grid column after a step: the T, q and
    /// q_c increments go into the spectral state; rain and snow at the
    /// surface go into the exchange and the accumulated precipitation, and
    /// the energy change into the condensation budget.
    fn microphysics(&mut self, micro: &WarmRain, h: f64) {
        let m = self.moisture.expect("moist model");
        let nk = self.levels();
        let cpd = self.gas.cp;
        let (virt, dcp) = self.moist_factors();
        let ps = self.surface_pressure();
        let sigma = self.full_levels();
        let g = self.planet.g;
        let sht = &self.sht;
        let st = &self.state;
        let syn = |f: &Vec<Vec<C64>>| -> Vec<Vec<f64>> {
            (0..nk)
                .into_par_iter()
                .map(|k| sht.synthesis(&f[k]))
                .collect()
        };
        let grid_water = self.transport.is_some();
        let (t0, q0) = if grid_water {
            (syn(&st.temp), st.gq.clone())
        } else {
            (syn(&st.temp), syn(&st.q))
        };
        let c0: Vec<Vec<Vec<f64>>> = if grid_water {
            st.gcloud.clone()
        } else {
            st.cloud.iter().map(syn).collect()
        };
        let ns = c0.len();
        let results: Vec<_> = (0..ps.len())
            .into_par_iter()
            .map(|i| {
                let p: Vec<f64> = sigma.iter().map(|s| s * ps[i]).collect();
                let dp: Vec<f64> = self.dsig.iter().map(|d| d * ps[i]).collect();
                let mut t: Vec<f64> = (0..nk).map(|k| t0[k][i]).collect();
                let mut q: Vec<f64> = (0..nk).map(|k| q0[k][i]).collect();
                let mut c: Vec<f64> = (0..nk).map(|k| c0[0][k][i]).collect();
                let mut ci: Vec<f64> = if ns > 1 {
                    (0..nk).map(|k| c0[1][k][i]).collect()
                } else {
                    Vec::new()
                };
                let out = micro.column(
                    &MicrophysicsColumn {
                        p: &p,
                        dp: &dp,
                        gravity: g,
                        r_dry: self.gas.r,
                        virtual_factor: virt,
                        cp_dry: cpd,
                        cp_vapour: m.cp_vapour,
                        dt: h,
                    },
                    &mut t,
                    &mut q,
                    &mut c,
                    &mut ci,
                );
                // Change of Σ c_p,m T Δp/g (the energy of mass_and_energy).
                let mut heat = 0.0;
                // Water reference energy before and after, and the dry-air
                // energy of the water mass change (see SurfaceExchange).
                let (mut offset, mut mass) = (0.0, 0.0);
                let cpv = m.cp_vapour;
                let reference = |tk: f64, qv: f64, ql: f64, qi: f64| -> f64 {
                    qv * (water_enthalpy::vapour(tk, cpv) - cpv * tk)
                        + ql * (water_enthalpy::liquid(tk) - cpd * tk)
                        + qi * (water_enthalpy::ice(tk) - cpd * tk)
                };
                for k in 0..nk {
                    let before = (1.0 + dcp * q0[k][i]) * t0[k][i];
                    let after = (1.0 + dcp * q[k]) * t[k];
                    let mk = dp[k] / g;
                    heat += cpd * (after - before) * mk;
                    let (l0, i0) = (c0[0][k][i], if ns > 1 { c0[1][k][i] } else { 0.0 });
                    let i1 = if ns > 1 { ci[k] } else { 0.0 };
                    let w0 = q0[k][i] + l0 + i0;
                    let w1 = q[k] + c[k] + i1;
                    if w1 != w0 || q[k] != q0[k][i] {
                        offset += mk
                            * (reference(t[k], q[k], c[k], i1)
                                - reference(t0[k][i], q0[k][i], l0, i0));
                        mass -= mk * cpd * t[k] * (w1 - w0);
                    }
                }
                // E_R changes by heat + offset = −precipitation enthalpy +
                // dry-air term.
                let water = [mass - heat - offset, mass];
                (t, q, [c, ci], out, heat, water)
            })
            .collect();
        let size = ps.len();
        let mut heat = vec![0.0; size];
        // Per level: increments of T, q, then each condensate species.
        let mut inc = vec![vec![vec![0.0; size]; 2 + ns]; nk];
        for (i, (t, q, c, out, e, water)) in results.into_iter().enumerate() {
            heat[i] = e;
            self.exchange[i].precipitation_enthalpy += water[0] / h;
            self.exchange[i].water_mass_energy += water[1] / h;
            self.rain[i] += (out.rain + out.snow) * h;
            self.exchange[i].rain += out.rain;
            self.exchange[i].snow += out.snow;
            for k in 0..nk {
                inc[k][0][i] = t[k] - t0[k][i];
                inc[k][1][i] = q[k] - q0[k][i];
                for sp in 0..ns {
                    inc[k][2 + sp][i] = c[sp][k] - c0[sp][k][i];
                }
            }
        }
        // Spectral increments: T always; water only with spectral transport
        // (grid-point water takes its increments exactly).
        let nspec = if grid_water { 1 } else { 2 + ns };
        let spec: Vec<Vec<Vec<C64>>> = inc
            .par_iter()
            .map(|f| f[..nspec].iter().map(|x| sht.analysis(x)).collect())
            .collect();
        // What the truncation to the spectral state adds: water and
        // c_p,m T of the truncated minus the grid-point increments.
        let per_level: Vec<(Vec<f64>, Vec<f64>)> = (0..nk)
            .into_par_iter()
            .map(|k| {
                let mut back: Vec<Vec<f64>> = spec[k].iter().map(|x| sht.synthesis(x)).collect();
                if grid_water {
                    back.extend(inc[k][1..].iter().cloned());
                }
                let (ta, qa) = (&back[0], &back[1]);
                let (dt, dq) = (&inc[k][0], &inc[k][1]);
                let mut w = vec![0.0; size];
                let mut e = vec![0.0; size];
                for i in 0..size {
                    let m = ps[i] * self.dsig[k] / g;
                    let mut dw = qa[i] - dq[i];
                    for sp in 0..ns {
                        dw += back[2 + sp][i] - inc[k][2 + sp][i];
                    }
                    w[i] = dw * m;
                    let spectral = (1.0 + dcp * (q0[k][i] + qa[i])) * (t0[k][i] + ta[i]);
                    let grid = (1.0 + dcp * (q0[k][i] + dq[i])) * (t0[k][i] + dt[i]);
                    e[i] = cpd * (spectral - grid) * m;
                }
                (w, e)
            })
            .collect();
        let (mut dw, mut de) = (vec![0.0; size], vec![0.0; size]);
        for (w, e) in &per_level {
            for i in 0..size {
                dw[i] += w[i];
                de[i] += e[i];
            }
        }
        let a2 = self.planet.radius * self.planet.radius;
        self.defect[0] += sht.integrate(&dw) * a2;
        self.defect[1] += sht.integrate(&de) * a2;
        for (k, f) in spec.into_iter().enumerate() {
            for (x, y) in self.state.temp[k].iter_mut().zip(&f[0]) {
                *x += y;
            }
            if grid_water {
                for (x, y) in self.state.gq[k].iter_mut().zip(&inc[k][1]) {
                    *x += y;
                }
                for sp in 0..ns {
                    for (x, y) in self.state.gcloud[sp][k].iter_mut().zip(&inc[k][2 + sp]) {
                        *x += y;
                    }
                }
                continue;
            }
            for (x, y) in self.state.q[k].iter_mut().zip(&f[1]) {
                *x += y;
            }
            for sp in 0..ns {
                for (x, y) in self.state.cloud[sp][k].iter_mut().zip(&f[2 + sp]) {
                    *x += y;
                }
            }
        }
        self.latent += self.sht.integrate(&heat) * a2;
        self.latent_column.resize(size, 0.0);
        for (x, e) in self.latent_column.iter_mut().zip(&heat) {
            *x += e;
        }
    }

    /// Accumulated energy (J m⁻², per grid column) that phase changes have
    /// added to the air: large-scale condensation or cloud microphysics
    /// after each step, and convection inside it
    /// ([`SurfaceExchange::latent_heating`]). Measured as the change of
    /// the model's total energy (see [`PrimitiveEquations::mass_and_energy`]
    /// for its reference states), so it includes the change of c_p,m as
    /// precipitation leaves at fixed p_s. Its global integral is
    /// [`PrimitiveEquations::water_budget`]'s third value.
    pub fn latent_energy(&self) -> &[f64] {
        &self.latent_column
    }

    /// Energy of the air's water relative to E (J m⁻² per grid column),
    /// in the reference of [`crate::water_enthalpy`]:
    /// Σ_k [q (h_v − c_p,v T) + q_c (h_l − c_p T) + q_i (h_i − c_p T)] Δp_k/g.
    /// E counts vapour as c_p,v T and condensate as dry air, so the air's
    /// energy with liquid water at the triple point as reference is
    /// E_R = E + ∫ water_reference_energy dA.
    pub fn water_reference_energy(&self) -> Vec<f64> {
        let ps = self.surface_pressure();
        let mut out = vec![0.0; ps.len()];
        let Some(m) = self.moisture else {
            return out;
        };
        let cpd = self.gas.cp;
        for k in 0..self.levels() {
            let l = self.level(k);
            for i in 0..ps.len() {
                let t = l.temperature[i];
                let mut e =
                    l.humidity[i] * (water_enthalpy::vapour(t, m.cp_vapour) - m.cp_vapour * t);
                if l.cloud_water[i] != 0.0 {
                    e += l.cloud_water[i] * (water_enthalpy::liquid(t) - cpd * t);
                }
                if l.cloud_ice[i] != 0.0 {
                    e += l.cloud_ice[i] * (water_enthalpy::ice(t) - cpd * t);
                }
                out[i] += e * self.dsig[k] * ps[i] / self.planet.g;
            }
        }
        out
    }

    /// Accumulated energy (J m⁻², per grid column) that the flux corrections
    /// of [`PrimitiveEquations::add_surface_correction`] have added to the
    /// air ([`SurfaceExchange::correction_heating`]).
    pub fn correction_energy(&self) -> &[f64] {
        &self.correction_column
    }

    /// Largest relative correction |f − 1| that the global water fixer of
    /// grid-point transport has applied in one step so far (zero for
    /// spectral transport).
    pub fn water_fixer(&self) -> f64 {
        self.fixer
    }

    /// Water (kg) and total energy (J, as in
    /// [`PrimitiveEquations::mass_and_energy`]) added so far by truncating
    /// the grid-point increments of the cloud microphysics to the spectral
    /// state. The microphysics conserves water exactly on the grid; the
    /// spectral state receives the truncated increments, so the budgets
    /// close as vapour + cloud + precipitation − water defect = const and
    /// ΔE = condensation energy + energy defect.
    pub fn projection_defect(&self) -> (f64, f64) {
        (self.defect[0], self.defect[1])
    }

    /// Total cloud liquid water ∫ Σ_k q_c,k Δσ_k p_s dA / g, kg (zero
    /// without clouds).
    pub fn cloud_water(&self) -> f64 {
        self.condensate_mass(0)
    }

    /// Total cloud ice ∫ Σ_k q_i,k Δσ_k p_s dA / g, kg (zero without ice).
    pub fn cloud_ice(&self) -> f64 {
        self.condensate_mass(1)
    }

    fn condensate_mass(&self, species: usize) -> f64 {
        if self.species() <= species {
            return 0.0;
        }
        let ps = self.surface_pressure();
        let mut w = vec![0.0; ps.len()];
        for k in 0..self.levels() {
            let c = self.condensate_grid(&self.state, species, k);
            for i in 0..ps.len() {
                w[i] += c[i] * ps[i] * self.dsig[k];
            }
        }
        self.sht.integrate(&w) * self.planet.radius * self.planet.radius / self.planet.g
    }

    /// Accumulated precipitation per grid point, kg m⁻² (mm of water).
    pub fn precipitation(&self) -> &[f64] {
        &self.rain
    }

    /// Total water vapour ∫ Σ_k q_k Δσ_k p_s dA / g (kg), total rain so
    /// far (kg), and the change of total energy (as in
    /// [`PrimitiveEquations::mass_and_energy`]) made by condensation so far
    /// (J): latent heating c_p,m ΔT plus the change of c_p,m as vapour is
    /// removed at fixed p_s.
    pub fn water_budget(&self) -> (f64, f64, f64) {
        let ps = self.surface_pressure();
        let a2 = self.planet.radius * self.planet.radius;
        let mut w = vec![0.0; ps.len()];
        if self.moisture.is_some() {
            for k in 0..self.levels() {
                let q = self.humidity_grid(&self.state, k);
                for i in 0..ps.len() {
                    w[i] += q[i] * ps[i] * self.dsig[k];
                }
            }
        }
        (
            self.sht.integrate(&w) * a2 / self.planet.g,
            self.sht.integrate(&self.rain) * a2,
            self.latent,
        )
    }

    /// Advances to `t_end` with steps no longer than `dt`.
    pub fn advance_to(&mut self, t_end: Time, dt: Time) -> usize {
        let mut steps = 0;
        while self.t < t_end.value * (1.0 - 1e-14) {
            let h = dt.value.min(t_end.value - self.t);
            self.step(Time::new::<second>(h));
            steps += 1;
        }
        steps
    }

    /// Grid fields of level k (0 = top).
    pub fn level(&self, k: usize) -> LevelGrid {
        let sht = &self.sht;
        let a = self.planet.radius;
        let psi = sht.inverse_laplacian(&self.state.zeta[k], a);
        let chi = sht.inverse_laplacian(&self.state.delta[k], a);
        let (mut u, mut v) = sht.velocity(&psi, &chi, a);
        let nlon = sht.nlon();
        for q in 0..u.len() {
            let mu = sht.sin_latitudes()[q / nlon];
            let c = (1.0 - mu * mu).sqrt();
            u[q] /= c;
            v[q] /= c;
        }
        LevelGrid {
            u,
            v,
            temperature: sht.synthesis(&self.state.temp[k]),
            vorticity: sht.synthesis(&self.state.zeta[k]),
            humidity: if self.moisture.is_some() {
                self.humidity_grid(&self.state, k)
            } else {
                vec![0.0; nlon * sht.nlat()]
            },
            cloud_water: if self.species() > 0 {
                self.condensate_grid(&self.state, 0, k)
            } else {
                vec![0.0; nlon * sht.nlat()]
            },
            cloud_ice: if self.species() > 1 {
                self.condensate_grid(&self.state, 1, k)
            } else {
                vec![0.0; nlon * sht.nlat()]
            },
        }
    }

    /// Surface pressure on the grid, Pa.
    pub fn surface_pressure(&self) -> Vec<f64> {
        self.sht
            .synthesis(&self.state.lnps)
            .iter()
            .map(|x| x.exp())
            .collect()
    }

    /// Total mass of the atmosphere ∫ p_s dA / g (kg) and total energy
    /// ∫ [Σ_k (c_p,m T_k + |v_k|²/2) Δσ_k + Φ_s] p_s dA / g (J), with
    /// c_p,m = c_p(1 + (δ − 1)q), the invariants of the adiabatic,
    /// frictionless equations (Simmons & Burridge 1981).
    ///
    /// Reference states: dry air and vapour count as c_p T and c_p,v T
    /// (zero enthalpy at 0 K, constant heat capacities); cloud condensate
    /// and precipitation carry no energy in E (their mass is not part of
    /// p_s either), so latent heat appears as heating when vapour
    /// condenses ([`PrimitiveEquations::latent_energy`]) and leaves with
    /// nothing when precipitation falls out.
    pub fn mass_and_energy(&self) -> (f64, f64) {
        let ps = self.surface_pressure();
        let a2 = self.planet.radius * self.planet.radius;
        let g = self.planet.g;
        let (_, dcp) = self.moist_factors();
        let mut e: Vec<f64> = ps.iter().zip(&self.phis).map(|(p, f)| p * f).collect();
        for k in 0..self.levels() {
            let l = self.level(k);
            for q in 0..ps.len() {
                let cpm = self.gas.cp * (1.0 + dcp * l.humidity[q]);
                e[q] += ps[q]
                    * self.dsig[k]
                    * (cpm * l.temperature[q] + 0.5 * (l.u[q] * l.u[q] + l.v[q] * l.v[q]));
            }
        }
        (
            self.sht.integrate(&ps) * a2 / g,
            self.sht.integrate(&e) * a2 / g,
        )
    }

    /// Rate at which the column physics changes total energy,
    /// ∫ Σ_k (c_p,m Ṫ_k + c_p(δ − 1) T_k q̇_k + u_k u̇_k + v_k v̇_k) Δσ_k p_s dA / g
    /// (W), for the current state; zero without forcing.
    pub fn forcing_power(&self) -> f64 {
        let nk = self.levels();
        let (lg, uc, vc, tg, qg, cg) = self.grid_columns_now();
        let us: Vec<&[f64]> = uc.iter().map(|x| x.as_slice()).collect();
        let vs: Vec<&[f64]> = vc.iter().map(|x| x.as_slice()).collect();
        let ts: Vec<&[f64]> = tg.iter().map(|x| x.as_slice()).collect();
        let qs: Vec<&[f64]> = qg.iter().map(|x| x.as_slice()).collect();
        let cs: Vec<Vec<&[f64]>> = cg
            .iter()
            .map(|c| c.iter().map(|x| x.as_slice()).collect())
            .collect();
        let Some(([du, dv, dt, dq], _)) =
            self.column_tendencies(self.t, &lg, &us, &vs, &ts, &qs, &cs)
        else {
            return 0.0;
        };
        let (_, dcp) = self.moist_factors();
        let moist = self.moisture.is_some();
        let nlon = self.sht.nlon();
        let mut p = vec![0.0; lg.len()];
        for k in 0..nk {
            for i in 0..lg.len() {
                let mu = self.sht.sin_latitudes()[i / nlon];
                let c2 = 1.0 - mu * mu;
                let (qk, dqk) = if moist {
                    (qg[k][i], dq[k][i])
                } else {
                    (0.0, 0.0)
                };
                let cpm = self.gas.cp * (1.0 + dcp * qk);
                p[i] += lg[i].exp()
                    * self.dsig[k]
                    * (cpm * dt[k][i]
                        + self.gas.cp * dcp * tg[k][i] * dqk
                        + (uc[k][i] * du[k][i] + vc[k][i] * dv[k][i]) / c2.sqrt());
            }
        }
        self.sht.integrate(&p) * self.planet.radius * self.planet.radius / self.planet.g
    }

    /// A stable step from the fastest signal over the shortest resolved
    /// length a/√(T(T + 1)): for RK4 the Lamb wave c = √(R T/(1 − κ))
    /// plus the largest wind; with semi-implicit stepping (gravity waves
    /// implicit) the largest wind alone.
    pub fn stable_time_step(&self, cfl: f64) -> Time {
        let mut speed: f64 = 0.0;
        let gravity = self.semi.is_none();
        for k in 0..self.levels() {
            let l = self.level(k);
            for q in 0..l.u.len() {
                let c = if gravity {
                    (self.gas.r * l.temperature[q].max(0.0) / (1.0 - self.gas.kappa())).sqrt()
                } else {
                    0.0
                };
                speed = speed.max(l.u[q].hypot(l.v[q]) + c);
            }
        }
        let tt = self.sht.truncation() as f64;
        let kmax = (tt * (tt + 1.0)).sqrt() / self.planet.radius;
        Time::new::<second>(cfl / (speed * kmax + 2.0 * self.planet.omega.abs()))
    }
}

impl PrimitiveEquations {
    /// Semi-implicit time stepping: the linear gravity-wave terms about an
    /// isothermal atmosphere at rest at `reference_temperature` are treated
    /// implicitly and everything else explicitly, with the second-order
    /// IMEX Runge–Kutta scheme ARK2 (Giraldo, Kelly & Constantinescu 2013).
    /// The step is then limited by the winds, not by the Lamb wave.
    /// Simmons, Hoskins & Burridge (1978) show the scheme is stable for
    /// reference temperatures above the atmosphere's (300 K is usual).
    /// Model card: `docs/models/primitive-equations.md`.
    pub fn with_semi_implicit(mut self, reference_temperature: ThermodynamicTemperature) -> Self {
        let tr = reference_temperature.value;
        let nk = self.levels();
        let r = self.gas.r;
        let kappa = self.gas.kappa();
        let mut gamma = vec![vec![0.0; nk]; nk];
        let mut tau = vec![vec![0.0; nk]; nk];
        for k in 0..nk {
            gamma[k][k] = r * self.alpha[k];
            for j in k + 1..nk {
                gamma[k][j] = r * self.logr[j];
            }
            tau[k][k] = kappa * tr * self.alpha[k];
            if k > 0 {
                for j in 0..k {
                    tau[k][j] = kappa * tr * self.logr[k] * self.dsig[j] / self.dsig[k];
                }
            }
        }
        let t = self.sht.truncation();
        let mut degree = vec![0; self.sht.len()];
        for m in 0..=t {
            for n in m..=t {
                degree[self.sht.index(m, n)] = n;
            }
        }
        self.semi = Some(SemiImplicit {
            t_ref: tr,
            gamma,
            tau,
            nu: self.dsig.clone(),
            degree,
            inverse: None,
        });
        self
    }

    /// The linear terms L(s) (only D, T and ln p_s are non-zero).
    fn linear(&self, s: &State) -> State {
        let si = self.semi.as_ref().expect("semi-implicit");
        let nk = self.levels();
        let len = self.sht.len();
        let a2 = self.planet.radius * self.planet.radius;
        let zero = vec![C64::new(0.0, 0.0); len];
        let mut delta = vec![zero.clone(); nk];
        let mut temp = vec![zero.clone(); nk];
        let mut lnps = zero.clone();
        for i in 0..len {
            let c = (si.degree[i] * (si.degree[i] + 1)) as f64 / a2;
            for k in 0..nk {
                let mut phi = self.gas.r * si.t_ref * s.lnps[i];
                let mut dt = C64::new(0.0, 0.0);
                for j in 0..nk {
                    phi += s.temp[j][i] * si.gamma[k][j];
                    dt -= s.delta[j][i] * si.tau[k][j];
                }
                delta[k][i] = phi * c;
                temp[k][i] = dt;
                lnps[i] -= s.delta[k][i] * si.nu[k];
            }
        }
        State {
            zeta: vec![zero; nk],
            delta,
            temp,
            q: Vec::new(),
            cloud: Vec::new(),
            gq: Vec::new(),
            gcloud: Vec::new(),
            lnps,
        }
    }

    /// Solves (I − β L) y = rhs for D, T and ln p_s in place: per spectral
    /// coefficient, (I + β² c B) D = R_D + β c (γ R_T + R T_r R_P) with
    /// c = n(n+1)/a², B = γ τ + R T_r 1 νᵀ, then T = R_T − β τ D and
    /// ln p_s = R_P − β ν·D.
    fn implicit_solve(&mut self, y: &mut State, beta: f64) {
        let nk = self.levels();
        let a2 = self.planet.radius * self.planet.radius;
        let tmax = self.sht.truncation();
        let r = self.gas.r;
        let si = self.semi.as_mut().expect("semi-implicit");
        if si.inverse.as_ref().map(|(b, _)| *b) != Some(beta) {
            let mut b = vec![vec![0.0; nk]; nk];
            for k in 0..nk {
                for j in 0..nk {
                    b[k][j] = (0..nk).map(|l| si.gamma[k][l] * si.tau[l][j]).sum::<f64>()
                        + r * si.t_ref * si.nu[j];
                }
            }
            let inv = (0..=tmax)
                .map(|n| {
                    let c = (n * (n + 1)) as f64 / a2;
                    let m: Vec<Vec<f64>> = (0..nk)
                        .map(|k| {
                            (0..nk)
                                .map(|j| {
                                    (if k == j { 1.0 } else { 0.0 }) + beta * beta * c * b[k][j]
                                })
                                .collect()
                        })
                        .collect();
                    invert(&m)
                })
                .collect();
            si.inverse = Some((beta, inv));
        }
        let si = self.semi.as_ref().expect("semi-implicit");
        let inv = &si.inverse.as_ref().expect("inverse").1;
        for i in 0..self.sht.len() {
            let n = si.degree[i];
            let c = (n * (n + 1)) as f64 / a2;
            let rhs: Vec<C64> = (0..nk)
                .map(|k| {
                    let mut g = r * si.t_ref * y.lnps[i];
                    for j in 0..nk {
                        g += y.temp[j][i] * si.gamma[k][j];
                    }
                    y.delta[k][i] + g * (beta * c)
                })
                .collect();
            let d: Vec<C64> = (0..nk)
                .map(|k| (0..nk).map(|j| rhs[j] * inv[n][k][j]).sum())
                .collect();
            for k in 0..nk {
                let mut t = y.temp[k][i];
                for j in 0..nk {
                    t -= d[j] * (beta * si.tau[k][j]);
                }
                y.temp[k][i] = t;
                y.lnps[i] -= d[k] * (beta * si.nu[k]);
                y.delta[k][i] = d[k];
            }
        }
    }

    /// One ARK2 step from `s0`: sets the new state and returns each stage's
    /// surface exchange, grid winds and weight.
    #[allow(clippy::type_complexity)]
    fn imex_step(&mut self, s0: &State, t0: f64, h: f64) -> Vec<Stage> {
        let (ae, ai) = (ARK2_EXPLICIT, ARK2_IMPLICIT);
        let b = ai[2];
        let c = [0.0, ae[1][0], 1.0];
        let mut full: Vec<State> = Vec::with_capacity(3);
        let mut lin: Vec<State> = Vec::with_capacity(3);
        let mut out = Vec::with_capacity(3);
        for i in 0..3 {
            let mut y = s0.clone();
            for j in 0..i {
                // N_j = F_j − L_j explicitly, L_j implicitly.
                y = y
                    .axpy(&full[j], h * ae[i][j])
                    .axpy(&lin[j], h * (ai[i][j] - ae[i][j]));
            }
            if i > 0 {
                self.implicit_solve(&mut y, h * ai[i][i]);
            }
            let (f, e, w) = self.tendency(&y, t0 + c[i] * h);
            lin.push(self.linear(&y));
            full.push(f);
            out.push((e, w, b[i]));
        }
        let mut next = s0.clone();
        for j in 0..3 {
            next = next.axpy(&full[j], h * b[j]);
        }
        self.state = next;
        out
    }
}
