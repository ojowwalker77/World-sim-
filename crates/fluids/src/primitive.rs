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

use crate::sphere::{Planet, SphericalHarmonics};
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
    /// Whether supersaturation condenses and rains out after each step.
    pub condensation: bool,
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
    // Newton with a centred-difference slope (f is smooth on either side
    // of the triple point; the root lies on one side).
    let mut x = t;
    for _ in 0..50 {
        let h = 1e-4;
        let d = (f(x + h) - f(x - h)) / (2.0 * h);
        let dx = f(x) / d;
        x -= dx;
        if dx.abs() < 1e-12 * x {
            break;
        }
    }
    (x, qs(x))
}

/// Physics acting on one column: forcing, friction, heating. Called at
/// every grid column at every Runge–Kutta stage with the column's winds
/// (m s⁻¹) and temperatures (K), top to bottom at the full σ levels; adds
/// tendencies (m s⁻², K s⁻¹) to `du`, `dv`, `dt`.
pub trait ColumnForcing: Send + Sync {
    /// Adds the tendencies of one column at latitude `lat`, longitude `lon`.
    #[allow(clippy::too_many_arguments)]
    fn tendencies(
        &self,
        lat: f64,
        lon: f64,
        sigma: &[f64],
        ps: f64,
        u: &[f64],
        v: &[f64],
        t: &[f64],
        du: &mut [f64],
        dv: &mut [f64],
        dt: &mut [f64],
    );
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
    fn tendencies(
        &self,
        lat: f64,
        _lon: f64,
        sigma: &[f64],
        ps: f64,
        u: &[f64],
        v: &[f64],
        t: &[f64],
        du: &mut [f64],
        dv: &mut [f64],
        dt: &mut [f64],
    ) {
        let day = 86_400.0;
        let (kf, ka, ks) = (1.0 / day, 1.0 / (40.0 * day), 1.0 / (4.0 * day));
        let (sb, dty, dtz, p0) = (0.7, 60.0, 10.0, 1.0e5);
        let (sn, cs) = lat.sin_cos();
        for k in 0..sigma.len() {
            let p = sigma[k] * ps;
            let teq = ((315.0 - dty * sn * sn - dtz * (p / p0).ln() * cs * cs)
                * (p / p0).powf(self.kappa))
            .max(200.0);
            let w = ((sigma[k] - sb) / (1.0 - sb)).max(0.0);
            let kt = ka + (ks - ka) * w * cs.powi(4);
            du[k] -= kf * w * u[k];
            dv[k] -= kf * w * v[k];
            dt[k] -= kt * (t[k] - teq);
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
    lnps: Vec<C64>,
}

impl State {
    fn axpy(&self, k: &State, s: f64) -> State {
        let f = |a: &[C64], b: &[C64]| a.iter().zip(b).map(|(x, y)| x + y * s).collect();
        let g = |a: &[Vec<C64>], b: &[Vec<C64>]| a.iter().zip(b).map(|(x, y)| f(x, y)).collect();
        State {
            zeta: g(&self.zeta, &k.zeta),
            delta: g(&self.delta, &k.delta),
            temp: g(&self.temp, &k.temp),
            q: g(&self.q, &k.q),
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
    forcing: Option<Box<dyn ColumnForcing>>,
    moisture: Option<Moisture>,
    /// Accumulated precipitation per grid point, kg m⁻².
    rain: Vec<f64>,
    /// Change of total energy by condensation so far, J.
    latent: f64,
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
                lnps: zero,
            },
            t: 0.0,
            forcing: None,
            moisture: None,
            rain: vec![0.0; size],
            latent: 0.0,
        }
    }

    /// Adds column physics (forcing, friction, heating), evaluated inside
    /// every Runge–Kutta stage.
    pub fn with_forcing(mut self, forcing: impl ColumnForcing + 'static) -> Self {
        self.forcing = Some(Box::new(forcing));
        self
    }

    /// Carries water vapour (initially q = 0; see
    /// [`PrimitiveEquations::initialize_humidity`]).
    pub fn with_moisture(mut self, moisture: Moisture) -> Self {
        let zero = vec![C64::new(0.0, 0.0); self.sht.len()];
        self.state.q = vec![zero; self.levels()];
        self.moisture = Some(moisture);
        self
    }

    /// Sets the specific humidity `q(λ, φ, σ)` (kg kg⁻¹) at the full levels.
    pub fn initialize_humidity(&mut self, q: impl Fn(f64, f64, f64) -> f64 + Sync) {
        assert!(self.moisture.is_some(), "model has no moisture");
        let (nlat, nlon) = (self.sht.nlat(), self.sht.nlon());
        let sigma = self.full_levels();
        self.state.q = sigma
            .par_iter()
            .map(|&s| {
                let mut g = vec![0.0; nlat * nlon];
                for j in 0..nlat {
                    let lat = self.sht.sin_latitudes()[j].asin();
                    for i in 0..nlon {
                        g[j * nlon + i] = q(self.sht.longitude(i), lat, s);
                    }
                }
                self.sht.analysis(&g)
            })
            .collect();
    }

    /// (1/ε − 1, δ − 1) for moist air, zeros for dry air.
    fn moist_factors(&self) -> (f64, f64) {
        match self.moisture {
            Some(m) => (1.0 / m.epsilon - 1.0, m.cp_vapour / self.gas.cp - 1.0),
            None => (0.0, 0.0),
        }
    }

    /// Column-physics tendencies on the grid for the given level fields:
    /// per level (du, dv, dT) in m s⁻², m s⁻², K s⁻¹.
    #[allow(clippy::type_complexity)]
    fn column_tendencies(
        &self,
        lnps_grid: &[f64],
        u: &[&[f64]],
        v: &[&[f64]],
        t: &[&[f64]],
    ) -> Option<(Vec<Vec<f64>>, Vec<Vec<f64>>, Vec<Vec<f64>>)> {
        let forcing = self.forcing.as_ref()?;
        let nk = self.levels();
        let nlon = self.sht.nlon();
        let size = lnps_grid.len();
        let sigma = self.full_levels();
        let cols: Vec<(Vec<f64>, Vec<f64>, Vec<f64>)> = (0..size)
            .into_par_iter()
            .map(|q| {
                let mu = self.sht.sin_latitudes()[q / nlon];
                let c = (1.0 - mu * mu).sqrt();
                let cu: Vec<f64> = (0..nk).map(|k| u[k][q] / c).collect();
                let cv: Vec<f64> = (0..nk).map(|k| v[k][q] / c).collect();
                let ct: Vec<f64> = (0..nk).map(|k| t[k][q]).collect();
                let (mut du, mut dv, mut dt) = (vec![0.0; nk], vec![0.0; nk], vec![0.0; nk]);
                forcing.tendencies(
                    mu.asin(),
                    self.sht.longitude(q % nlon),
                    &sigma,
                    lnps_grid[q].exp(),
                    &cu,
                    &cv,
                    &ct,
                    &mut du,
                    &mut dv,
                    &mut dt,
                );
                (du, dv, dt)
            })
            .collect();
        let mut du = vec![vec![0.0; size]; nk];
        let mut dv = vec![vec![0.0; size]; nk];
        let mut dt = vec![vec![0.0; size]; nk];
        for (q, (a, b, c)) in cols.into_iter().enumerate() {
            for k in 0..nk {
                du[k][q] = a[k];
                dv[k][q] = b[k];
                dt[k][q] = c[k];
            }
        }
        Some((du, dv, dt))
    }

    /// Equally spaced σ half levels for `k` layers.
    pub fn uniform_levels(k: usize) -> Vec<f64> {
        (0..=k).map(|i| i as f64 / k as f64).collect()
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

    /// Tendency of a state.
    fn tendency(&self, s: &State) -> State {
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
                    sht.synthesis(&s.q[k])
                } else {
                    vec![0.0; size]
                };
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
                _ => lv[j].q[q],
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
        let forced = if self.forcing.is_some() {
            let lg = sht.synthesis(&s.lnps);
            let us: Vec<&[f64]> = lv.iter().map(|l| l.u.as_slice()).collect();
            let vs: Vec<&[f64]> = lv.iter().map(|l| l.v.as_slice()).collect();
            let ts: Vec<&[f64]> = lv.iter().map(|l| l.temp.as_slice()).collect();
            self.column_tendencies(&lg, &us, &vs, &ts)
        } else {
            None
        };
        #[allow(clippy::type_complexity)]
        let out: Vec<(Vec<C64>, Vec<C64>, Vec<C64>, Vec<C64>)> = (0..nk)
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
                    if let Some((fdu, fdv, fdt)) = &forced {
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
                let dq = if moist {
                    let qu: Vec<f64> = (0..size).map(|q| l.u[q] * l.q[q]).collect();
                    let qv: Vec<f64> = (0..size).map(|q| l.v[q] * l.q[q]).collect();
                    let qsrc: Vec<f64> = (0..size)
                        .map(|q| l.q[q] * l.delta[q] - vadv(3, k, q))
                        .collect();
                    let adv = sht.divergence_form(&qu, &qv, a);
                    let src = sht.analysis(&qsrc);
                    src.iter().zip(&adv).map(|(x, y)| x - y).collect()
                } else {
                    Vec::new()
                };
                (dz, dd, dt, dq)
            })
            .collect();
        let mut zeta = Vec::with_capacity(nk);
        let mut delta = Vec::with_capacity(nk);
        let mut temp = Vec::with_capacity(nk);
        let mut q = Vec::new();
        for (z, d, t, w) in out {
            zeta.push(z);
            delta.push(d);
            temp.push(t);
            if moist {
                q.push(w);
            }
        }
        State {
            zeta,
            delta,
            temp,
            q,
            lnps: sht.analysis(&dlnps),
        }
    }

    /// One classical RK4 step.
    pub fn step(&mut self, dt: Time) {
        let h = dt.value;
        let s0 = self.state.clone();
        let k1 = self.tendency(&s0);
        let k2 = self.tendency(&s0.axpy(&k1, 0.5 * h));
        let k3 = self.tendency(&s0.axpy(&k2, 0.5 * h));
        let k4 = self.tendency(&s0.axpy(&k3, h));
        self.state = s0
            .axpy(&k1, h / 6.0)
            .axpy(&k2, h / 3.0)
            .axpy(&k3, h / 3.0)
            .axpy(&k4, h / 6.0);
        self.t += h;
        if self.moisture.is_some_and(|m| m.condensation) {
            self.condense();
        }
    }

    /// Large-scale condensation: saturation adjustment of every grid point
    /// (p = σ p_s), condensate rained out at once. The increments of T and
    /// q are added to the spectral state; the rain and the energy change
    /// are accumulated.
    fn condense(&mut self) {
        let m = self.moisture.expect("moist model");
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
            .map(|k| sht.synthesis(&st.q[k]))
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
                self.rain[i] -= dq[i] * ps[i] * w;
                // Change of c_p,m T (the energy of mass_and_energy).
                let (t0, q0) = (t_old[k][i], q_old[k][i]);
                let d = m.cp_vapour / cpd - 1.0;
                heat[i] += ps[i]
                    * w
                    * cpd
                    * ((1.0 + d * (q0 + dq[i])) * (t0 + dt[i]) - (1.0 + d * q0) * t0);
            }
            let at = self.sht.analysis(dt);
            let aq = self.sht.analysis(dq);
            for (x, y) in self.state.temp[k].iter_mut().zip(&at) {
                *x += y;
            }
            for (x, y) in self.state.q[k].iter_mut().zip(&aq) {
                *x += y;
            }
        }
        let a2 = self.planet.radius * self.planet.radius;
        self.latent += self.sht.integrate(&heat) * a2;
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
                let q = self.sht.synthesis(&self.state.q[k]);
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
                sht.synthesis(&self.state.q[k])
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
    /// ∫ Σ_k (c_p Ṫ_k + u_k u̇_k + v_k v̇_k) Δσ_k p_s dA / g (W), for the
    /// current state; zero without forcing.
    pub fn forcing_power(&self) -> f64 {
        let nk = self.levels();
        let lg = self.sht.synthesis(&self.state.lnps);
        let lv: Vec<LevelGrid> = (0..nk).map(|k| self.level(k)).collect();
        let nlon = self.sht.nlon();
        let cosf = |q: usize| {
            let mu = self.sht.sin_latitudes()[q / nlon];
            (1.0 - mu * mu).sqrt()
        };
        let uc: Vec<Vec<f64>> = lv
            .iter()
            .map(|l| (0..l.u.len()).map(|q| l.u[q] * cosf(q)).collect())
            .collect();
        let vc: Vec<Vec<f64>> = lv
            .iter()
            .map(|l| (0..l.v.len()).map(|q| l.v[q] * cosf(q)).collect())
            .collect();
        let us: Vec<&[f64]> = uc.iter().map(|x| x.as_slice()).collect();
        let vs: Vec<&[f64]> = vc.iter().map(|x| x.as_slice()).collect();
        let ts: Vec<&[f64]> = lv.iter().map(|l| l.temperature.as_slice()).collect();
        let Some((du, dv, dt)) = self.column_tendencies(&lg, &us, &vs, &ts) else {
            return 0.0;
        };
        let (_, dcp) = self.moist_factors();
        let mut p = vec![0.0; lg.len()];
        for k in 0..nk {
            for q in 0..lg.len() {
                let cpm = self.gas.cp * (1.0 + dcp * lv[k].humidity[q]);
                p[q] += lg[q].exp()
                    * self.dsig[k]
                    * (cpm * dt[k][q] + lv[k].u[q] * du[k][q] + lv[k].v[q] * dv[k][q]);
            }
        }
        self.sht.integrate(&p) * self.planet.radius * self.planet.radius / self.planet.g
    }

    /// A stable RK4 step from the fastest wave, the Lamb wave
    /// c = √(R T/(1 − κ)), plus the largest wind, over the shortest
    /// resolved length a/√(T(T + 1)).
    pub fn stable_time_step(&self, cfl: f64) -> Time {
        let mut speed: f64 = 0.0;
        for k in 0..self.levels() {
            let l = self.level(k);
            for q in 0..l.u.len() {
                let c = (self.gas.r * l.temperature[q].max(0.0) / (1.0 - self.gas.kappa())).sqrt();
                speed = speed.max(l.u[q].hypot(l.v[q]) + c);
            }
        }
        let tt = self.sht.truncation() as f64;
        let kmax = (tt * (tt + 1.0)).sqrt() / self.planet.radius;
        Time::new::<second>(cfl / (speed * kmax + 2.0 * self.planet.omega.abs()))
    }
}
