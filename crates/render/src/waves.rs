//! Wind waves on a water surface: the unified directional spectrum of
//! Elfouhaily, Chapron, Katsaros & Vandemark, "A unified directional
//! spectrum for long and short wind-driven waves", J. Geophys. Res.
//! 102(C7), 15781–15796 (1997), doi:10.1029/97JC00467 (equation numbers
//! below are theirs), realised as a random-phase linear wave field that
//! evolves with the capillary–gravity dispersion relation.
//!
//! The water's density (IAPWS-95) and surface tension (IAPWS R1-76) set
//! the capillary wavenumber k_m = √(ρ g / σ) (their eq. 24), so the same
//! water that the renderer refracts light through also sets its ripples.
//!
//! Model card: `docs/models/wind-waves.md`.

use std::f64::consts::PI;

use num_complex::Complex64;

use crate::math::Rng;

/// von Kármán constant used with the logarithmic wind profile (eq. 60).
pub const KARMAN: f64 = 0.40;

/// Surface tension of ordinary water against its vapour, N m⁻¹, IAPWS
/// R1-76(2014), "Revised Release on Surface Tension of Ordinary Water
/// Substance": σ = B τ^μ (1 + b τ), τ = 1 − T/T_c, valid from the triple
/// point to T_c (uncertainty ±0.5 % at ambient temperatures).
pub fn water_surface_tension(t_kelvin: f64) -> f64 {
    const TC: f64 = 647.096;
    const B: f64 = 235.8e-3;
    const SB: f64 = -0.625;
    const MU: f64 = 1.256;
    let tau = 1.0 - t_kelvin / TC;
    B * tau.powf(MU) * (1.0 + SB * tau)
}

/// A wind sea: the conditions that set the Elfouhaily spectrum.
#[derive(Debug, Clone, Copy)]
pub struct WindSea {
    /// Wind speed 10 m above the water, m s⁻¹ (U₁₀).
    pub u10: f64,
    /// Fetch: distance over which the wind has blown over the water, m.
    pub fetch: f64,
    /// Gravitational acceleration, m s⁻².
    pub gravity: f64,
    /// Water density, kg m⁻³.
    pub density: f64,
    /// Surface tension, N m⁻¹.
    pub surface_tension: f64,
    /// Water depth, m (used by the dispersion relation only).
    pub depth: f64,
}

impl WindSea {
    /// Capillary wavenumber k_m = √(ρ g / σ), rad m⁻¹ (eq. 24; 370 for
    /// clean water at 20 °C).
    pub fn k_m(&self) -> f64 {
        (self.density * self.gravity / self.surface_tension).sqrt()
    }

    /// Minimum phase speed c_m = √(2 g / k_m), m s⁻¹ (eq. 59; 0.23).
    pub fn c_m(&self) -> f64 {
        (2.0 * self.gravity / self.k_m()).sqrt()
    }

    /// Deep-water phase speed c(k) = √((g/k)(1 + (k/k_m)²)) (from eq. 24).
    pub fn phase_speed(&self, k: f64) -> f64 {
        let km = self.k_m();
        ((self.gravity / k) * (1.0 + (k / km).powi(2))).sqrt()
    }

    /// Angular frequency of linear capillary–gravity waves on water of
    /// finite depth h: ω² = (g k + σ k³ / ρ) tanh(k h) (Lamb,
    /// *Hydrodynamics*, 6th ed., §267), rad s⁻¹.
    pub fn omega(&self, k: f64) -> f64 {
        ((self.gravity * k + self.surface_tension / self.density * k.powi(3))
            * (k * self.depth).tanh())
        .sqrt()
    }

    /// Inverse wave age Ω_c = U₁₀ / c_p from the fetch (eq. 37):
    /// Ω_c = 0.84 tanh[(X/X₀)^0.4]^(−0.75), X = g x / U₁₀², X₀ = 2.2 × 10⁴.
    pub fn inverse_wave_age(&self) -> f64 {
        let x = self.gravity * self.fetch / (self.u10 * self.u10);
        0.84 * ((x / 2.2e4).powf(0.4)).tanh().powf(-0.75)
    }

    /// Spectral peak wavenumber k_p = k₀ Ω_c², k₀ = g / U₁₀² (§3.1).
    pub fn k_p(&self) -> f64 {
        self.gravity / (self.u10 * self.u10) * self.inverse_wave_age().powi(2)
    }

    /// Friction velocity u* from the logarithmic profile U₁₀ = (u*/κ)
    /// ln(10 m / z₀) (eq. 60) with the sea-state-dependent roughness
    /// z₀ = 3.7 × 10⁻⁵ (U₁₀²/g)(U₁₀/c_p)^0.9 of Donelan et al. (1993)
    /// (eq. 66), m s⁻¹.
    pub fn friction_velocity(&self) -> f64 {
        let cp = self.phase_speed(self.k_p());
        let z0 = 3.7e-5 * self.u10 * self.u10 / self.gravity * (self.u10 / cp).powf(0.9);
        KARMAN * self.u10 / (10.0 / z0).ln()
    }

    /// The spectrum's parameters, computed once.
    pub fn spectrum(&self) -> Spectrum {
        let omega = self.inverse_wave_age();
        let kp = self.k_p();
        let cp = self.phase_speed(kp);
        let us = self.friction_velocity();
        let cm = self.c_m();
        let gamma = if omega <= 1.0 {
            1.7
        } else {
            1.7 + 6.0 * omega.log10()
        };
        let alpha_m = if us < cm {
            1e-2 * (1.0 + (us / cm).ln())
        } else {
            1e-2 * (1.0 + 3.0 * (us / cm).ln())
        };
        Spectrum {
            sea: *self,
            omega,
            kp,
            cp,
            km: self.k_m(),
            cm,
            gamma,
            sigma: 0.08 * (1.0 + 4.0 * omega.powi(-3)),
            alpha_p: 6e-3 * omega.sqrt(),
            alpha_m,
            a_m: 0.13 * us / cm,
        }
    }
}

/// The Elfouhaily et al. (1997) spectrum for one sea state.
#[derive(Debug, Clone, Copy)]
pub struct Spectrum {
    sea: WindSea,
    /// Inverse wave age Ω.
    pub omega: f64,
    /// Peak wavenumber, rad m⁻¹.
    pub kp: f64,
    /// Peak phase speed, m s⁻¹.
    pub cp: f64,
    /// Capillary wavenumber, rad m⁻¹.
    pub km: f64,
    /// Minimum phase speed, m s⁻¹.
    pub cm: f64,
    /// JONSWAP peak enhancement γ (§3.1).
    pub gamma: f64,
    /// Peak width σ (§3.1).
    pub sigma: f64,
    /// Long-wave equilibrium parameter α_p (eq. 34).
    pub alpha_p: f64,
    /// Short-wave equilibrium parameter α_m (eq. 44).
    pub alpha_m: f64,
    /// Spreading coefficient a_m (eq. 59).
    pub a_m: f64,
}

impl Spectrum {
    /// Omnidirectional elevation spectrum S(k), m³ rad⁻¹ (eq. 30):
    /// S = k⁻³ (B_l + B_h), B_l = ½ α_p (c_p/c) F_p (31), B_h = ½ α_m (c_m/c) F_m (40).
    pub fn omni(&self, k: f64) -> f64 {
        if k <= 0.0 {
            return 0.0;
        }
        let c = self.sea.phase_speed(k);
        let r = (k / self.kp).sqrt();
        let l_pm = (-1.25 * (self.kp / k).powi(2)).exp(); // eq. 2
        let big_gamma = (-(r - 1.0).powi(2) / (2.0 * self.sigma * self.sigma)).exp();
        let j_p = self.gamma.powf(big_gamma); // eq. 3
        let f_p = l_pm * j_p * (-self.omega / 10f64.sqrt() * (r - 1.0)).exp(); // eq. 32
        let b_l = 0.5 * self.alpha_p * self.cp / c * f_p;
        // Eq. 41 as corrected: the printed equation omits the factor
        // L_PM J_p, without which S diverges as k → 0 (Mobley, Ocean Optics
        // Web Book, "Wave variance spectra: examples", erratum note).
        let f_m = l_pm * j_p * (-0.25 * (k / self.km - 1.0).powi(2)).exp();
        let b_h = 0.5 * self.alpha_m * self.cm / c * f_m;
        (b_l + b_h) / k.powi(3)
    }

    /// Up/crosswind ratio Δ(k) of the spreading function (eq. 57):
    /// Δ = tanh[a₀ + a_p (c/c_p)^2.5 + a_m (c_m/c)^2.5], a₀ = ln 2 / 4, a_p = 4.
    pub fn delta(&self, k: f64) -> f64 {
        let c = self.sea.phase_speed(k);
        (2f64.ln() / 4.0 + 4.0 * (c / self.cp).powf(2.5) + self.a_m * (self.cm / c).powf(2.5))
            .tanh()
    }

    /// Directional spectrum Ψ(k, φ) = S(k) Φ(k, φ) / k with
    /// Φ = [1 + Δ(k) cos 2φ] / (2π) (eqs. 45, 49), φ from the wind
    /// direction; ∫∫ Ψ k dk dφ is the elevation variance.
    pub fn directional(&self, k: f64, phi: f64) -> f64 {
        self.omni(k) / k * (1.0 + self.delta(k) * (2.0 * phi).cos()) / (2.0 * PI)
    }

    /// Mean-square slopes (upwind, crosswind) of the waves with k in
    /// [k0, k1], by quadrature on a logarithmic grid:
    /// mss_u = ∫ k² S (1 + Δ/2)/2 dk, mss_c = ∫ k² S (1 − Δ/2)/2 dk.
    pub fn mean_square_slopes(&self, k0: f64, k1: f64) -> (f64, f64) {
        let n = 4000;
        let (l0, l1) = (k0.ln(), k1.ln());
        let mut up = 0.0;
        let mut cross = 0.0;
        for i in 0..n {
            let lk = l0 + (l1 - l0) * (i as f64 + 0.5) / n as f64;
            let k = lk.exp();
            let w = k * (l1 - l0) / n as f64; // dk
            let s = k * k * self.omni(k) * w;
            let d = self.delta(k);
            up += 0.5 * s * (1.0 + 0.5 * d);
            cross += 0.5 * s * (1.0 - 0.5 * d);
        }
        (up, cross)
    }

    /// Elevation variance of waves with k in [k0, k1], m².
    pub fn variance(&self, k0: f64, k1: f64) -> f64 {
        let n = 4000;
        let (l0, l1) = (k0.ln(), k1.ln());
        (0..n)
            .map(|i| {
                let k = (l0 + (l1 - l0) * (i as f64 + 0.5) / n as f64).exp();
                self.omni(k) * k * (l1 - l0) / n as f64
            })
            .sum()
    }
}

/// Largest wavenumber carried by the slope statistics, rad m⁻¹: the
/// viscous cutoff of the spectrum makes the remainder negligible (< 1e-4
/// of the slope variance; tested).
pub const K_TOP: f64 = 2.0e4;

/// One realisation of the wind sea at an instant on a periodic square
/// patch: surface slopes on an N × N grid by FFT of random-phase linear
/// waves (the standard spectral synthesis, e.g. Tessendorf, "Simulating
/// ocean water", SIGGRAPH course notes 2001), each component moving with
/// ω(k). Waves shorter than the grid resolves are added as Gaussian random
/// slopes with the spectrum's remaining mean-square slope.
#[derive(Debug, Clone)]
pub struct WaveField {
    /// Patch size, m.
    pub size: f64,
    n: usize,
    /// (∂h/∂x, ∂h/∂z) on the grid, row-major in z.
    slopes: Vec<(f64, f64)>,
    /// Unit wind direction (x, z).
    wind: (f64, f64),
    /// Slope variance of unresolved waves along / across the wind.
    pub unresolved_mss: (f64, f64),
    /// Slope variance carried by the grid along / across the wind.
    pub resolved_mss: (f64, f64),
}

fn fft_in_place(a: &mut [Complex64], inverse: bool) {
    let n = a.len();
    let mut j = 0;
    for i in 1..n {
        let mut bit = n >> 1;
        while j & bit != 0 {
            j ^= bit;
            bit >>= 1;
        }
        j ^= bit;
        if i < j {
            a.swap(i, j);
        }
    }
    let mut len = 2;
    while len <= n {
        let ang = 2.0 * PI / len as f64 * if inverse { 1.0 } else { -1.0 };
        let wl = Complex64::new(ang.cos(), ang.sin());
        for start in (0..n).step_by(len) {
            let mut w = Complex64::new(1.0, 0.0);
            for k in 0..len / 2 {
                let u = a[start + k];
                let v = a[start + k + len / 2] * w;
                a[start + k] = u + v;
                a[start + k + len / 2] = u - v;
                w *= wl;
            }
        }
        len <<= 1;
    }
}

/// 2-D inverse DFT without normalisation: f(x) = Σ_k F(k) e^{i k·x}.
fn ifft2(data: &mut [Complex64], n: usize) {
    for row in data.chunks_mut(n) {
        fft_in_place(row, true);
    }
    let mut col = vec![Complex64::new(0.0, 0.0); n];
    for c in 0..n {
        for r in 0..n {
            col[r] = data[r * n + c];
        }
        fft_in_place(&mut col, true);
        for r in 0..n {
            data[r * n + c] = col[r];
        }
    }
}

impl WaveField {
    /// Realisation at time `t` (s) on a patch of `size` m with `n` × `n`
    /// samples (n a power of two), wind blowing toward unit (wx, wz), from
    /// random amplitudes and phases seeded by `seed` (fixed in time).
    pub fn new(sea: &WindSea, size: f64, n: usize, wind: (f64, f64), t: f64, seed: u64) -> Self {
        Self::on_current(sea, size, n, wind, (0.0, 0.0), t, seed)
    }

    /// As [`WaveField::new`], on water moving with uniform surface current
    /// `current` (m s⁻¹, x and z): each wave is advected by the current, so
    /// its phase turns at the Doppler-shifted frequency ω(k) + k·U
    /// (Phillips 1977 §3.6). `sea` describes the waves relative to the
    /// water (its wind should be the wind relative to the current).
    pub fn on_current(
        sea: &WindSea,
        size: f64,
        n: usize,
        wind: (f64, f64),
        current: (f64, f64),
        t: f64,
        seed: u64,
    ) -> Self {
        assert!(n.is_power_of_two() && n >= 8);
        let spec = sea.spectrum();
        let dk = 2.0 * PI / size;
        let mut rng = Rng::new(seed, 7);
        let mut grid = vec![Complex64::new(0.0, 0.0); n * n];
        let idx = |i: i64| -> usize { i.rem_euclid(n as i64) as usize };
        let half = n as i64 / 2;
        let (mut res_u, mut res_c) = (0.0, 0.0);
        // Waves travel downwind: each mode pair (k, −k) is one travelling
        // wave carried by the k with k·w > 0, holding the energy of both
        // halves of the centrosymmetric spectrum. E|H(k)|² = Ψ Δk² per mode
        // gives the variance Σ_pairs 2 Ψ Δk² = ∫ Ψ d²k.
        for iz in -half..half {
            for ix in -half..half {
                let (kx, kz) = (ix as f64 * dk, iz as f64 * dk);
                // Gaussian amplitudes drawn for every mode, in a fixed order.
                let (g1, g2) = gaussian_pair(&mut rng);
                let k = (kx * kx + kz * kz).sqrt();
                let along = kx * wind.0 + kz * wind.1;
                if k == 0.0 || ix == -half || iz == -half {
                    continue;
                }
                let downwind =
                    along > 0.0 || (along == 0.0 && (kx > 0.0 || (kx == 0.0 && kz > 0.0)));
                if !downwind {
                    continue;
                }
                let phi = (along / k).clamp(-1.0, 1.0).acos();
                let psi = spec.directional(k, phi);
                let var = psi * dk * dk;
                let amp = (var / 2.0).sqrt();
                let h0 = Complex64::new(g1 * amp, g2 * amp);
                let omega = sea.omega(k) + kx * current.0 + kz * current.1;
                let h = h0 * Complex64::from_polar(1.0, -omega * t);
                // Slope components of this travelling wave (both modes).
                let cross = (-kx * wind.1 + kz * wind.0) / k;
                res_u += 2.0 * var * (along / k * k).powi(2);
                res_c += 2.0 * var * (cross * k).powi(2);
                let gx = Complex64::new(0.0, kx) * h;
                let gz = Complex64::new(0.0, kz) * h;
                // C(k) = Gx + i Gz with Hermitian partners so that
                // IFFT(C) = ∂x h + i ∂z h.
                grid[idx(iz) * n + idx(ix)] += gx + Complex64::new(0.0, 1.0) * gz;
                grid[idx(-iz) * n + idx(-ix)] += gx.conj() + Complex64::new(0.0, 1.0) * gz.conj();
            }
        }
        ifft2(&mut grid, n);
        let slopes = grid.iter().map(|c| (c.re, c.im)).collect();
        // Expected resolved slope variance (for the tail): use the
        // ensemble values above rather than this realisation's.
        let (tot_u, tot_c) = spec.mean_square_slopes(1e-4, K_TOP);
        Self {
            size,
            n,
            slopes,
            wind,
            unresolved_mss: ((tot_u - res_u).max(0.0), (tot_c - res_c).max(0.0)),
            resolved_mss: (res_u, res_c),
        }
    }

    /// Surface slopes (∂h/∂x, ∂h/∂z) at (x, z): the sample of the grid
    /// cell containing the point. (Bilinear interpolation would smooth away
    /// part of the slope variance of the shortest resolved waves; cells are
    /// far smaller than a pixel's footprint.)
    pub fn slope(&self, x: f64, z: f64) -> (f64, f64) {
        let n = self.n;
        let ix = ((x / self.size).rem_euclid(1.0) * n as f64) as usize % n;
        let iz = ((z / self.size).rem_euclid(1.0) * n as f64) as usize % n;
        self.slopes[iz * n + ix]
    }

    /// Slopes at (x, z) including a random draw of the unresolved waves.
    pub fn slope_sample(&self, x: f64, z: f64, rng: &mut Rng) -> (f64, f64) {
        let (sx, sz) = self.slope(x, z);
        let (g1, g2) = gaussian_pair(rng);
        let su = g1 * self.unresolved_mss.0.sqrt();
        let sc = g2 * self.unresolved_mss.1.sqrt();
        let (wx, wz) = self.wind;
        (sx + su * wx - sc * wz, sz + su * wz + sc * wx)
    }

    /// Sample variance of the resolved slopes over the grid (x, z).
    pub fn grid_mss(&self) -> (f64, f64) {
        let m = self.slopes.len() as f64;
        let sx = self.slopes.iter().map(|s| s.0 * s.0).sum::<f64>() / m;
        let sz = self.slopes.iter().map(|s| s.1 * s.1).sum::<f64>() / m;
        (sx, sz)
    }
}

/// Two independent standard normal variates (Box–Muller).
pub fn gaussian_pair(rng: &mut Rng) -> (f64, f64) {
    let u1 = 1.0 - rng.uniform();
    let u2 = rng.uniform();
    let r = (-2.0 * u1.ln()).sqrt();
    let a = 2.0 * PI * u2;
    (r * a.cos(), r * a.sin())
}
