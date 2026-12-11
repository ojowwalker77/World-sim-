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
//! Model card: `docs/models/primitive-equations.md`.

use crate::sphere::{Planet, SphericalHarmonics};
use rayon::prelude::*;
use rustfft::num_complex::Complex;
use worldsim_units::prelude::*;
use worldsim_units::si::time::second;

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

/// Prognostic state: per level ζ, δ, T (spectral), and ln p_s.
#[derive(Debug, Clone)]
struct State {
    zeta: Vec<Vec<C64>>,
    delta: Vec<Vec<C64>>,
    temp: Vec<Vec<C64>>,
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
                lnps: zero,
            },
            t: 0.0,
        }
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
            dd: Vec<f64>,
            vgl: Vec<f64>,
        }
        let lv: Vec<Lv> = (0..nk)
            .into_par_iter()
            .map(|k| {
                let psi = sht.inverse_laplacian(&s.zeta[k], a);
                let chi = sht.inverse_laplacian(&s.delta[k], a);
                let (u, v) = sht.velocity(&psi, &chi, a);
                let zeta = sht.synthesis(&s.zeta[k]);
                let delta = sht.synthesis(&s.delta[k]);
                let temp = sht.synthesis(&s.temp[k]);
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
                phi[k][q] = below[q] + self.alpha[k] * r * lv[k].temp[q];
            }
            if k > 0 {
                for q in 0..size {
                    below[q] += r * lv[k].temp[q] * self.logr[k];
                }
            }
        }
        // σ̇ ∂X/∂σ at full level k (Simmons & Burridge 1981, eq. 3.8);
        // `which` selects u cos φ, v cos φ or T.
        let field = |j: usize, which: usize, q: usize| -> f64 {
            match which {
                0 => lv[j].u[q],
                1 => lv[j].v[q],
                _ => lv[j].temp[q],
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
        let out: Vec<(Vec<C64>, Vec<C64>, Vec<C64>)> = (0..nk)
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
                    fu[q] = eta * l.v[q] - vadv(0, k, q) - r * l.temp[q] * gx[q];
                    fv[q] = -eta * l.u[q] - vadv(1, k, q) - r * l.temp[q] * gy[q];
                    ge[q] =
                        phi[k][q] + (l.u[q] * l.u[q] + l.v[q] * l.v[q]) / (2.0 * one_minus_mu2[q]);
                    tu[q] = l.u[q] * l.temp[q];
                    tv[q] = l.v[q] * l.temp[q];
                    // ω/p at full level k (Simmons & Burridge 1981).
                    let mut wp = l.vgl[q] - self.alpha[k] * l.dd[q];
                    if k > 0 {
                        wp -= self.logr[k] * partial[k][q] / self.dsig[k];
                    }
                    tsrc[q] = l.temp[q] * l.delta[q] - vadv(2, k, q) + kappa * l.temp[q] * wp;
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
                (dz, dd, dt)
            })
            .collect();
        let mut zeta = Vec::with_capacity(nk);
        let mut delta = Vec::with_capacity(nk);
        let mut temp = Vec::with_capacity(nk);
        for (z, d, t) in out {
            zeta.push(z);
            delta.push(d);
            temp.push(t);
        }
        State {
            zeta,
            delta,
            temp,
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
    /// ∫ [Σ_k (c_p T_k + |v_k|²/2) Δσ_k + Φ_s] p_s dA / g (J), the
    /// invariants of the adiabatic, frictionless equations (Simmons &
    /// Burridge 1981).
    pub fn mass_and_energy(&self) -> (f64, f64) {
        let ps = self.surface_pressure();
        let a2 = self.planet.radius * self.planet.radius;
        let g = self.planet.g;
        let mut e: Vec<f64> = ps.iter().zip(&self.phis).map(|(p, f)| p * f).collect();
        for k in 0..self.levels() {
            let l = self.level(k);
            for q in 0..ps.len() {
                e[q] += ps[q]
                    * self.dsig[k]
                    * (self.gas.cp * l.temperature[q] + 0.5 * (l.u[q] * l.u[q] + l.v[q] * l.v[q]));
            }
        }
        (
            self.sht.integrate(&ps) * a2 / g,
            self.sht.integrate(&e) * a2 / g,
        )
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
