//! Global flow on a rotating sphere by the spectral transform method.
//!
//! Fields are expanded in spherical harmonics with triangular truncation T:
//!
//! ```text
//! f(λ, μ) = Σ_{m=−T}^{T} Σ_{n=|m|}^{T} f_n^m P̄_n^m(μ) e^{imλ},   μ = sin φ
//! ```
//!
//! with associated Legendre functions normalised to ∫_{−1}^{1} (P̄_n^m)² dμ = 1.
//! Products are formed on a Gaussian grid (Gauss–Legendre latitudes, equally
//! spaced longitudes) large enough that quadratic terms are computed without
//! aliasing (nlat ≥ (3T + 1)/2, nlon ≥ 3T + 1), and transformed back with
//! Gaussian quadrature, which is exact for the band-limited integrands
//! (Orszag, J. Atmos. Sci. 27, 890–895 (1970); Eliasen, Machenhauer
//! & Rasmussen, Rep. 2, Inst. Theor. Meteorol., Copenhagen (1970); Durran,
//! *Numerical Methods for Fluid Dynamics*, 2nd ed., Springer (2010), §6.6).
//! The method has no pole problem: the harmonics are the natural basis of
//! the sphere and the Laplacian is diagonal, ∇² Y_n^m = −n(n+1)/a² Y_n^m.
//!
//! [`ShallowWaterSphere`] integrates the shallow-water equations in
//! vorticity–divergence form (Hack & Jakob, NCAR Tech. Note TN-343+STR
//! (1992); Williamson et al., J. Comput. Phys. 102,
//! 211–224 (1992), doi:10.1016/S0021-9991(05)80016-6):
//!
//! ```text
//! ∂ζ/∂t = −∇·(η v)
//! ∂δ/∂t = k·∇×(η v) − ∇²(Φ + |v|²/2)
//! ∂Φ/∂t = −∇·(Φ v)
//! ```
//!
//! where ζ is relative vorticity, η = ζ + f absolute vorticity, f = 2Ω sin φ,
//! δ divergence and Φ = g h the geopotential of the free surface (h is the
//! fluid depth). This is the standard first step of a global weather or
//! ocean model: the layer equations of a hydrostatic fluid on the sphere,
//! carrying gravity waves, Rossby waves and geostrophic adjustment.
//! A non-divergent (barotropic vorticity) mode keeps δ ≡ 0.
//!
//! Model card: `docs/models/shallow-water-sphere.md`.

use rustfft::num_complex::Complex;
use rustfft::{Fft, FftPlannerScalar};
use std::f64::consts::PI;
use std::sync::Arc;
use worldsim_units::prelude::*;

type C64 = Complex<f64>;

/// Gauss–Legendre nodes μ_j (ascending) and weights for ∫_{−1}^{1} dμ, by
/// Newton iteration on P_n (Abramowitz & Stegun 25.4.29; Press et al.,
/// *Numerical Recipes*, 3rd ed., §4.6).
pub fn gauss_legendre(n: usize) -> (Vec<f64>, Vec<f64>) {
    let mut x = vec![0.0; n];
    let mut w = vec![0.0; n];
    for i in 0..n.div_ceil(2) {
        let mut z = (PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
        let mut dp = 0.0;
        for _ in 0..100 {
            let (mut p0, mut p1) = (1.0, z);
            for k in 2..=n {
                let p2 = ((2 * k - 1) as f64 * z * p1 - (k - 1) as f64 * p0) / k as f64;
                p0 = p1;
                p1 = p2;
            }
            let pn = if n == 0 { 1.0 } else { p1 };
            let pm = if n == 0 { 0.0 } else { p0 };
            dp = n as f64 * (z * pn - pm) / (z * z - 1.0);
            let dz = pn / dp;
            z -= dz;
            if dz.abs() < 1e-16 {
                break;
            }
        }
        // Final derivative at the converged node.
        let (mut p0, mut p1) = (1.0, z);
        for k in 2..=n {
            let p2 = ((2 * k - 1) as f64 * z * p1 - (k - 1) as f64 * p0) / k as f64;
            p0 = p1;
            p1 = p2;
        }
        if n >= 1 {
            dp = n as f64 * (z * p1 - p0) / (z * z - 1.0);
        }
        let wi = 2.0 / ((1.0 - z * z) * dp * dp);
        x[i] = -z;
        x[n - 1 - i] = z;
        w[i] = wi;
        w[n - 1 - i] = wi;
    }
    (x, w)
}

/// Spherical-harmonic transform with triangular truncation on a Gaussian
/// grid. Spectral coefficients of a real field are stored for m ≥ 0 only
/// (f_n^{−m} = conj f_n^m), ordered by m then n.
pub struct SphericalHarmonics {
    trunc: usize,
    nlat: usize,
    nlon: usize,
    mu: Vec<f64>,
    weight: Vec<f64>,
    /// P̄_n^m(μ_j) for n ≤ T + 1, indexed [j][idx1(m, n)].
    p: Vec<Vec<f64>>,
    /// H_n^m(μ_j) = (1 − μ_j²) dP̄_n^m/dμ for n ≤ T.
    h: Vec<Vec<f64>>,
    offset: Vec<usize>,
    offset1: Vec<usize>,
    fwd: Arc<dyn Fft<f64>>,
    inv: Arc<dyn Fft<f64>>,
}

impl std::fmt::Debug for SphericalHarmonics {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("SphericalHarmonics")
            .field("trunc", &self.trunc)
            .field("nlat", &self.nlat)
            .field("nlon", &self.nlon)
            .finish()
    }
}

/// ε_n^m = √((n² − m²)/(4n² − 1)).
fn eps(n: usize, m: usize) -> f64 {
    let (n, m) = (n as f64, m as f64);
    ((n * n - m * m) / (4.0 * n * n - 1.0)).sqrt()
}

impl SphericalHarmonics {
    /// Transform for truncation T on the smallest alias-free Gaussian grid
    /// (nlat = ⌈(3T + 1)/2⌉, nlon = 3T + 1 rounded up to an even number).
    pub fn new(trunc: usize) -> Self {
        let nlat = (3 * trunc + 1).div_ceil(2);
        let nlon = (3 * trunc + 1).next_multiple_of(2);
        Self::with_grid(trunc, nlat, nlon)
    }

    /// Transform for truncation T on a given Gaussian grid.
    pub fn with_grid(trunc: usize, nlat: usize, nlon: usize) -> Self {
        assert!(
            nlat > trunc && nlon > 2 * trunc,
            "grid too coarse for T{trunc}"
        );
        let (mu, weight) = gauss_legendre(nlat);
        let mut offset = Vec::with_capacity(trunc + 1);
        let mut offset1 = Vec::with_capacity(trunc + 1);
        let (mut o, mut o1) = (0, 0);
        for m in 0..=trunc {
            offset.push(o);
            offset1.push(o1);
            o += trunc - m + 1;
            o1 += trunc - m + 2;
        }
        let mut p = Vec::with_capacity(nlat);
        let mut h = Vec::with_capacity(nlat);
        for &x in &mu {
            let s = (1.0 - x * x).sqrt();
            let mut pj = vec![0.0; o1];
            let mut pmm = 1.0 / 2f64.sqrt();
            for m in 0..=trunc {
                if m > 0 {
                    pmm *= ((2 * m + 1) as f64 / (2 * m) as f64).sqrt() * s;
                }
                let base = offset1[m];
                pj[base] = pmm;
                if m < trunc + 1 {
                    pj[base + 1] = ((2 * m + 3) as f64).sqrt() * x * pmm;
                }
                for n in m + 2..=trunc + 1 {
                    pj[base + n - m] = (x * pj[base + n - m - 1]
                        - eps(n - 1, m) * pj[base + n - m - 2])
                        / eps(n, m);
                }
            }
            let mut hj = vec![0.0; o];
            for m in 0..=trunc {
                for n in m..=trunc {
                    let up = -(n as f64) * eps(n + 1, m) * pj[offset1[m] + n + 1 - m];
                    let down = if n > m {
                        (n + 1) as f64 * eps(n, m) * pj[offset1[m] + n - 1 - m]
                    } else {
                        0.0
                    };
                    hj[offset[m] + n - m] = up + down;
                }
            }
            p.push(pj);
            h.push(hj);
        }
        let mut planner = FftPlannerScalar::new();
        Self {
            trunc,
            nlat,
            nlon,
            mu,
            weight,
            p,
            h,
            offset,
            offset1,
            fwd: planner.plan_fft_forward(nlon),
            inv: planner.plan_fft_inverse(nlon),
        }
    }

    /// Truncation T.
    pub fn truncation(&self) -> usize {
        self.trunc
    }

    /// Number of Gaussian latitudes.
    pub fn nlat(&self) -> usize {
        self.nlat
    }

    /// Number of longitudes.
    pub fn nlon(&self) -> usize {
        self.nlon
    }

    /// sin φ of the Gaussian latitudes (ascending, south to north).
    pub fn sin_latitudes(&self) -> &[f64] {
        &self.mu
    }

    /// Gaussian weights (they sum to 2).
    pub fn weights(&self) -> &[f64] {
        &self.weight
    }

    /// Longitude of column i, rad.
    pub fn longitude(&self, i: usize) -> f64 {
        2.0 * PI * i as f64 / self.nlon as f64
    }

    /// Number of stored spectral coefficients.
    pub fn len(&self) -> usize {
        (self.trunc + 1) * (self.trunc + 2) / 2
    }

    /// Whether the transform has no coefficients (never: T ≥ 0).
    pub fn is_empty(&self) -> bool {
        false
    }

    /// Storage index of coefficient (m, n), 0 ≤ m ≤ n ≤ T.
    #[inline]
    pub fn index(&self, m: usize, n: usize) -> usize {
        self.offset[m] + n - m
    }

    /// Value P̄_n^m(μ_j) at Gaussian latitude j.
    pub fn legendre(&self, j: usize, m: usize, n: usize) -> f64 {
        self.p[j][self.offset1[m] + n - m]
    }

    /// Fourier coefficients F_m(μ_j), m = 0..=T, of grid row `row`.
    fn row_analysis(&self, row: &[f64], buf: &mut [C64]) {
        for (b, &v) in buf.iter_mut().zip(row) {
            *b = C64::new(v, 0.0);
        }
        self.fwd.process(buf);
        let s = 1.0 / self.nlon as f64;
        for b in buf.iter_mut().take(self.trunc + 1) {
            *b *= s;
        }
    }

    /// Grid row from Fourier coefficients F_m, m = 0..=T.
    fn row_synthesis(&self, fm: &[C64], buf: &mut [C64], row: &mut [f64]) {
        buf.iter_mut().for_each(|b| *b = C64::new(0.0, 0.0));
        buf[0] = C64::new(fm[0].re, 0.0);
        for m in 1..=self.trunc {
            buf[m] = fm[m];
            buf[self.nlon - m] = fm[m].conj();
        }
        self.inv.process(buf);
        for (r, b) in row.iter_mut().zip(buf.iter()) {
            *r = b.re;
        }
    }

    /// Grid (nlat × nlon, latitude-major) to spectral coefficients.
    pub fn analysis(&self, grid: &[f64]) -> Vec<C64> {
        let mut spec = vec![C64::new(0.0, 0.0); self.len()];
        let mut buf = vec![C64::new(0.0, 0.0); self.nlon];
        for j in 0..self.nlat {
            self.row_analysis(&grid[j * self.nlon..(j + 1) * self.nlon], &mut buf);
            let w = self.weight[j];
            for m in 0..=self.trunc {
                let fm = buf[m] * w;
                for n in m..=self.trunc {
                    spec[self.index(m, n)] += fm * self.legendre(j, m, n);
                }
            }
        }
        spec
    }

    /// Spectral coefficients to grid values.
    pub fn synthesis(&self, spec: &[C64]) -> Vec<f64> {
        let mut grid = vec![0.0; self.nlat * self.nlon];
        let mut fm = vec![C64::new(0.0, 0.0); self.trunc + 1];
        let mut buf = vec![C64::new(0.0, 0.0); self.nlon];
        for j in 0..self.nlat {
            for (m, f) in fm.iter_mut().enumerate() {
                *f = (m..=self.trunc)
                    .map(|n| spec[self.index(m, n)] * self.legendre(j, m, n))
                    .sum();
            }
            self.row_synthesis(&fm, &mut buf, &mut grid[j * self.nlon..(j + 1) * self.nlon]);
        }
        grid
    }

    /// Spectral coefficients of (1/(a(1 − μ²))) ∂X/∂λ + (1/a) ∂Y/∂μ from
    /// grid fields X and Y, where Y vanishes at the poles (Y = (·) cos φ).
    /// The μ-derivative is moved onto P̄ by parts, so only H_n^m appears:
    /// Σ_j w_j [i m X_m P̄_n^m − Y_m H_n^m] / (a (1 − μ_j²)).
    pub fn divergence_form(&self, x: &[f64], y: &[f64], radius: f64) -> Vec<C64> {
        let mut spec = vec![C64::new(0.0, 0.0); self.len()];
        let mut bx = vec![C64::new(0.0, 0.0); self.nlon];
        let mut by = vec![C64::new(0.0, 0.0); self.nlon];
        for j in 0..self.nlat {
            let r = j * self.nlon..(j + 1) * self.nlon;
            self.row_analysis(&x[r.clone()], &mut bx);
            self.row_analysis(&y[r], &mut by);
            let c = self.weight[j] / (radius * (1.0 - self.mu[j] * self.mu[j]));
            for m in 0..=self.trunc {
                let xm = bx[m] * C64::new(0.0, m as f64) * c;
                let ym = by[m] * c;
                for n in m..=self.trunc {
                    let k = self.index(m, n);
                    spec[k] += xm * self.legendre(j, m, n) - ym * self.h[j][k];
                }
            }
        }
        spec
    }

    /// Grid fields U = u cos φ and V = v cos φ of the velocity with stream
    /// function ψ and velocity potential χ (spectral):
    /// U = −(1 − μ²)/a ∂ψ/∂μ + (1/a) ∂χ/∂λ, V = (1/a) ∂ψ/∂λ + (1 − μ²)/a ∂χ/∂μ.
    pub fn velocity(&self, psi: &[C64], chi: &[C64], radius: f64) -> (Vec<f64>, Vec<f64>) {
        let size = self.nlat * self.nlon;
        let (mut u, mut v) = (vec![0.0; size], vec![0.0; size]);
        let mut um = vec![C64::new(0.0, 0.0); self.trunc + 1];
        let mut vm = vec![C64::new(0.0, 0.0); self.trunc + 1];
        let mut buf = vec![C64::new(0.0, 0.0); self.nlon];
        for j in 0..self.nlat {
            for m in 0..=self.trunc {
                let im = C64::new(0.0, m as f64);
                let (mut a, mut b) = (C64::new(0.0, 0.0), C64::new(0.0, 0.0));
                for n in m..=self.trunc {
                    let k = self.index(m, n);
                    let (pp, hh) = (self.legendre(j, m, n), self.h[j][k]);
                    a += -psi[k] * hh + im * chi[k] * pp;
                    b += im * psi[k] * pp + chi[k] * hh;
                }
                um[m] = a / radius;
                vm[m] = b / radius;
            }
            let r = j * self.nlon..(j + 1) * self.nlon;
            self.row_synthesis(&um, &mut buf, &mut u[r.clone()]);
            self.row_synthesis(&vm, &mut buf, &mut v[r]);
        }
        (u, v)
    }

    /// Applies ∇⁻² on a sphere of radius a (the n = 0 mode is set to zero).
    pub fn inverse_laplacian(&self, spec: &[C64], radius: f64) -> Vec<C64> {
        let mut out = vec![C64::new(0.0, 0.0); self.len()];
        for m in 0..=self.trunc {
            for n in m.max(1)..=self.trunc {
                let k = self.index(m, n);
                out[k] = -spec[k] * radius * radius / (n * (n + 1)) as f64;
            }
        }
        out
    }

    /// Area-weighted global integral ∫ f dA / a² = Σ_j w_j (2π/nlon) Σ_i f.
    pub fn integrate(&self, grid: &[f64]) -> f64 {
        let dl = 2.0 * PI / self.nlon as f64;
        (0..self.nlat)
            .map(|j| self.weight[j] * grid[j * self.nlon..(j + 1) * self.nlon].iter().sum::<f64>())
            .sum::<f64>()
            * dl
    }
}

/// Planet and fluid layer of a [`ShallowWaterSphere`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Planet {
    /// Radius a, m.
    pub radius: f64,
    /// Rotation rate Ω, rad s⁻¹.
    pub omega: f64,
    /// Gravity g, m s⁻².
    pub g: f64,
}

impl Planet {
    /// From SI quantities.
    pub fn new(radius: Length, omega: AngularVelocity, g: Acceleration) -> Self {
        assert!(radius.value > 0.0 && g.value > 0.0);
        Self {
            radius: radius.value,
            omega: omega.value,
            g: g.value,
        }
    }
}

/// Global shallow-water (or, with [`ShallowWaterSphere::nondivergent`],
/// barotropic vorticity) model by the spectral transform method, with
/// classical fourth-order Runge–Kutta time stepping.
#[derive(Debug)]
pub struct ShallowWaterSphere {
    sht: SphericalHarmonics,
    planet: Planet,
    nondivergent: bool,
    t: f64,
    zeta: Vec<C64>,
    delta: Vec<C64>,
    phi: Vec<C64>,
    /// Coriolis parameter f = 2Ω μ on the grid.
    coriolis: Vec<f64>,
}

/// Grid fields of a state.
#[derive(Debug, Clone)]
pub struct SphereGrid {
    /// Eastward velocity u, m s⁻¹ (latitude-major, nlat × nlon).
    pub u: Vec<f64>,
    /// Northward velocity v, m s⁻¹.
    pub v: Vec<f64>,
    /// Fluid depth h = Φ/g, m.
    pub h: Vec<f64>,
    /// Relative vorticity ζ, s⁻¹.
    pub vorticity: Vec<f64>,
}

impl ShallowWaterSphere {
    /// Shallow-water model at truncation T on the alias-free Gaussian grid.
    pub fn new(trunc: usize, planet: Planet) -> Self {
        let sht = SphericalHarmonics::new(trunc);
        let nlon = sht.nlon();
        let coriolis = sht
            .sin_latitudes()
            .iter()
            .flat_map(|&mu| std::iter::repeat(2.0 * planet.omega * mu).take(nlon))
            .collect();
        let len = sht.len();
        Self {
            sht,
            planet,
            nondivergent: false,
            t: 0.0,
            zeta: vec![C64::new(0.0, 0.0); len],
            delta: vec![C64::new(0.0, 0.0); len],
            phi: vec![C64::new(0.0, 0.0); len],
            coriolis,
        }
    }

    /// Barotropic vorticity equation ∂ζ/∂t = −∇·(η v) with v non-divergent:
    /// the divergence is held at zero and the depth is not evolved (rigid
    /// lid).
    pub fn nondivergent(mut self) -> Self {
        self.nondivergent = true;
        self
    }

    /// Places the planet's rotation axis (north pole) at latitude
    /// `pole_lat` and longitude `pole_lon` of the grid's coordinates, so
    /// f = 2Ω (sin φ sin φ_p + cos φ cos φ_p cos(λ − λ_p)). Physically the
    /// same planet seen in rotated coordinates; it lets a flow cross the
    /// grid's poles, as in Williamson et al. (1992) case 2.
    pub fn with_rotation_pole(mut self, pole_lat: f64, pole_lon: f64) -> Self {
        let (sp, cp) = pole_lat.sin_cos();
        let nlon = self.sht.nlon();
        for j in 0..self.sht.nlat() {
            let mu = self.sht.sin_latitudes()[j];
            let c = (1.0 - mu * mu).sqrt();
            for i in 0..nlon {
                let lon = self.sht.longitude(i);
                self.coriolis[j * nlon + i] =
                    2.0 * self.planet.omega * (mu * sp + c * cp * (lon - pole_lon).cos());
            }
        }
        self
    }

    /// The transform (grid layout and coordinates).
    pub fn transform(&self) -> &SphericalHarmonics {
        &self.sht
    }

    /// Model time, s.
    pub fn time(&self) -> Time {
        Time::new::<worldsim_units::si::time::second>(self.t)
    }

    /// Sets the state from u, v (m s⁻¹) and depth h (m) as functions of
    /// longitude λ and latitude φ (rad). Vorticity and divergence are
    /// computed spectrally from U = u cos φ, V = v cos φ.
    pub fn initialize(&mut self, f: impl Fn(f64, f64) -> [f64; 3]) {
        let (nlat, nlon) = (self.sht.nlat(), self.sht.nlon());
        let size = nlat * nlon;
        let (mut uu, mut vv, mut ph) = (vec![0.0; size], vec![0.0; size], vec![0.0; size]);
        for j in 0..nlat {
            let mu = self.sht.sin_latitudes()[j];
            let (lat, cos) = (mu.asin(), (1.0 - mu * mu).sqrt());
            for i in 0..nlon {
                let [u, v, h] = f(self.sht.longitude(i), lat);
                uu[j * nlon + i] = u * cos;
                vv[j * nlon + i] = v * cos;
                ph[j * nlon + i] = self.planet.g * h;
            }
        }
        let a = self.planet.radius;
        let minus_u: Vec<f64> = uu.iter().map(|x| -x).collect();
        self.zeta = self.sht.divergence_form(&vv, &minus_u, a);
        self.delta = if self.nondivergent {
            vec![C64::new(0.0, 0.0); self.sht.len()]
        } else {
            self.sht.divergence_form(&uu, &vv, a)
        };
        self.phi = self.sht.analysis(&ph);
        self.t = 0.0;
    }

    /// Tendencies (∂ζ/∂t, ∂δ/∂t, ∂Φ/∂t) of a spectral state.
    fn tendency(&self, zeta: &[C64], delta: &[C64], phi: &[C64]) -> [Vec<C64>; 3] {
        let a = self.planet.radius;
        let sht = &self.sht;
        let psi = sht.inverse_laplacian(zeta, a);
        let chi = sht.inverse_laplacian(delta, a);
        let (uu, vv) = sht.velocity(&psi, &chi, a);
        let zg = sht.synthesis(zeta);
        let nlon = sht.nlon();
        let size = uu.len();
        let (mut ax, mut bx) = (vec![0.0; size], vec![0.0; size]);
        for k in 0..size {
            let eta = zg[k] + self.coriolis[k];
            ax[k] = uu[k] * eta;
            bx[k] = vv[k] * eta;
        }
        let dzeta: Vec<C64> = sht
            .divergence_form(&ax, &bx, a)
            .iter()
            .map(|c| -c)
            .collect();
        if self.nondivergent {
            let z = vec![C64::new(0.0, 0.0); sht.len()];
            return [dzeta, z.clone(), z];
        }
        let pg = sht.synthesis(phi);
        let (mut cx, mut dx, mut e) = (vec![0.0; size], vec![0.0; size], vec![0.0; size]);
        for k in 0..size {
            let mu = sht.sin_latitudes()[k / nlon];
            cx[k] = uu[k] * pg[k];
            dx[k] = vv[k] * pg[k];
            e[k] = (uu[k] * uu[k] + vv[k] * vv[k]) / (2.0 * (1.0 - mu * mu)) + pg[k];
        }
        let minus_a: Vec<f64> = ax.iter().map(|x| -x).collect();
        let mut ddelta = sht.divergence_form(&bx, &minus_a, a);
        let es = sht.analysis(&e);
        for m in 0..=sht.truncation() {
            for n in m..=sht.truncation() {
                let k = sht.index(m, n);
                ddelta[k] += es[k] * ((n * (n + 1)) as f64 / (a * a));
            }
        }
        let dphi: Vec<C64> = sht
            .divergence_form(&cx, &dx, a)
            .iter()
            .map(|c| -c)
            .collect();
        [dzeta, ddelta, dphi]
    }

    /// Grid-point maximum of |∂δ/∂t| for the current state, s⁻².
    pub fn max_divergence_tendency(&self) -> f64 {
        let [_, dd, _] = self.tendency(&self.zeta, &self.delta, &self.phi);
        self.sht
            .synthesis(&dd)
            .iter()
            .fold(0.0, |m, v| m.max(v.abs()))
    }

    /// One classical RK4 step.
    pub fn step(&mut self, dt: Time) {
        let dt = dt.value;
        let axpy = |x: &[C64], k: &[C64], s: f64| -> Vec<C64> {
            x.iter().zip(k).map(|(a, b)| a + b * s).collect()
        };
        let (z0, d0, p0) = (self.zeta.clone(), self.delta.clone(), self.phi.clone());
        let k1 = self.tendency(&z0, &d0, &p0);
        let k2 = self.tendency(
            &axpy(&z0, &k1[0], 0.5 * dt),
            &axpy(&d0, &k1[1], 0.5 * dt),
            &axpy(&p0, &k1[2], 0.5 * dt),
        );
        let k3 = self.tendency(
            &axpy(&z0, &k2[0], 0.5 * dt),
            &axpy(&d0, &k2[1], 0.5 * dt),
            &axpy(&p0, &k2[2], 0.5 * dt),
        );
        let k4 = self.tendency(
            &axpy(&z0, &k3[0], dt),
            &axpy(&d0, &k3[1], dt),
            &axpy(&p0, &k3[2], dt),
        );
        let comb = |x: &[C64], i: usize| -> Vec<C64> {
            (0..x.len())
                .map(|k| {
                    x[k] + (k1[i][k] + 2.0 * k2[i][k] + 2.0 * k3[i][k] + k4[i][k]) * (dt / 6.0)
                })
                .collect()
        };
        self.zeta = comb(&z0, 0);
        if !self.nondivergent {
            self.delta = comb(&d0, 1);
            self.phi = comb(&p0, 2);
        }
        self.t += dt;
    }

    /// Advances to `t_end` with steps no longer than `dt`.
    pub fn advance_to(&mut self, t_end: Time, dt: Time) -> usize {
        let mut steps = 0;
        while self.t < t_end.value * (1.0 - 1e-14) {
            let h = dt.value.min(t_end.value - self.t);
            self.step(Time::new::<worldsim_units::si::time::second>(h));
            steps += 1;
        }
        steps
    }

    /// Grid fields of the current state.
    pub fn grid(&self) -> SphereGrid {
        let a = self.planet.radius;
        let sht = &self.sht;
        let psi = sht.inverse_laplacian(&self.zeta, a);
        let chi = sht.inverse_laplacian(&self.delta, a);
        let (mut u, mut v) = sht.velocity(&psi, &chi, a);
        let nlon = sht.nlon();
        for k in 0..u.len() {
            let mu = sht.sin_latitudes()[k / nlon];
            let c = (1.0 - mu * mu).sqrt();
            u[k] /= c;
            v[k] /= c;
        }
        let h = sht
            .synthesis(&self.phi)
            .iter()
            .map(|p| p / self.planet.g)
            .collect();
        SphereGrid {
            u,
            v,
            h,
            vorticity: sht.synthesis(&self.zeta),
        }
    }

    /// Global invariants of the shallow-water equations (Williamson et al.
    /// 1992, §4): volume ∫ h dA (m³), total energy per unit density
    /// ∫ (h|v|²/2 + g h²/2) dA (m⁵ s⁻²) and potential enstrophy
    /// ∫ (ζ + f)²/(2h) dA (s⁻² m).
    pub fn invariants(&self) -> (f64, f64, f64) {
        let gr = self.grid();
        let a2 = self.planet.radius * self.planet.radius;
        let g = self.planet.g;
        let mass: Vec<f64> = gr.h.clone();
        let energy: Vec<f64> = (0..gr.h.len())
            .map(|k| {
                0.5 * gr.h[k] * (gr.u[k] * gr.u[k] + gr.v[k] * gr.v[k])
                    + 0.5 * g * gr.h[k] * gr.h[k]
            })
            .collect();
        let ens: Vec<f64> = (0..gr.h.len())
            .map(|k| {
                let eta = gr.vorticity[k] + self.coriolis[k];
                eta * eta / (2.0 * gr.h[k])
            })
            .collect();
        (
            self.sht.integrate(&mass) * a2,
            self.sht.integrate(&energy) * a2,
            self.sht.integrate(&ens) * a2,
        )
    }

    /// A stable RK4 step: the fastest signal, |v| + √Φ, crossing the
    /// shortest resolved length a/√(T(T + 1)) in time Δt must satisfy
    /// ω Δt ≤ `cfl` (RK4 is stable up to 2√2 on the imaginary axis).
    pub fn stable_time_step(&self, cfl: f64) -> Time {
        let gr = self.grid();
        let speed = (0..gr.h.len())
            .map(|k| (gr.u[k].hypot(gr.v[k])) + (self.planet.g * gr.h[k].max(0.0)).sqrt())
            .fold(0.0, f64::max);
        let tt = self.sht.truncation() as f64;
        let kmax = (tt * (tt + 1.0)).sqrt() / self.planet.radius;
        let rot = 2.0 * self.planet.omega.abs();
        Time::new::<worldsim_units::si::time::second>(cfl / (speed * kmax + rot))
    }
}
