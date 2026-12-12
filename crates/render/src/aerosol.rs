//! Atmospheric aerosol from AERONET retrievals, by Mie theory.
//!
//! Dubovik, Holben, Eck, Smirnov, Kaufman, King, Tanré & Slutsker,
//! "Variability of absorption and optical properties of key aerosol types
//! observed in worldwide locations", J. Atmos. Sci. 59, 590–608 (2002),
//! Table 1, gives for each site the column volume size distribution as two
//! lognormal modes,
//!
//! ```text
//! dV/d ln r = Σ_{f,c} C_V / (√(2π) σ) exp[−(ln r − ln r_V)² / (2σ²)]   (µm³ µm⁻²)
//! ```
//!
//! whose parameters depend on the optical thickness τ(440 nm), and the
//! complex refractive index n + i k. With Mie theory ([`crate::mie`]) these
//! give the column optical thickness τ(λ), single-scattering albedo ω₀(λ)
//! and phase function P(Θ, λ) at every wavelength. The aerosol is spread in
//! height with an exponential profile of scale height H.

use std::f64::consts::PI;

use num_complex::Complex64;

use crate::mie::mie;

/// One AERONET aerosol model (Dubovik et al. 2002, Table 1).
#[derive(Debug, Clone, Copy)]
pub struct AerosolModel {
    /// Real part of the refractive index.
    pub n: f64,
    /// Imaginary part of the refractive index.
    pub k: f64,
    /// Fine mode: (r_V µm, σ, C_V µm) as functions of τ(440): value a + b τ.
    pub fine: Mode,
    /// Coarse mode.
    pub coarse: Mode,
}

/// A lognormal mode whose parameters are linear in τ(440).
#[derive(Debug, Clone, Copy)]
pub struct Mode {
    /// Volume median radius r_V = r0 + r1 τ, µm.
    pub r: (f64, f64),
    /// Geometric standard deviation of ln r.
    pub sigma: f64,
    /// Column volume C_V = c0 + c1 τ, µm³ µm⁻².
    pub c: (f64, f64),
}

/// Urban–industrial aerosol of Créteil–Paris, France (1999): Table 1 of
/// Dubovik et al. (2002). Retrieved ω₀(440/670/870/1020) =
/// 0.94/0.93/0.92/0.91 ± 0.03, g = 0.68/0.61/0.58/0.57 ± 0.07.
pub const PARIS: AerosolModel = AerosolModel {
    n: 1.40,
    k: 0.009,
    fine: Mode {
        r: (0.11, 0.13),
        sigma: 0.43,
        c: (0.01, 0.12),
    },
    coarse: Mode {
        r: (2.76, 0.48),
        sigma: 0.79,
        c: (0.01, 0.05),
    },
};

/// Urban–industrial aerosol of GSFC, Greenbelt, MD (1993–2000), Table 1:
/// ω₀ = 0.98/0.97/0.96/0.95 ± 0.02, g = 0.68/0.59/0.54/0.53 ± 0.08.
/// (The fine-mode real index is n = 1.41 − 0.03 τ(440).)
pub fn gsfc(tau440: f64) -> AerosolModel {
    AerosolModel {
        n: 1.41 - 0.03 * tau440,
        k: 0.003,
        fine: Mode {
            r: (0.12, 0.11),
            sigma: 0.38,
            c: (0.0, 0.15),
        },
        coarse: Mode {
            r: (3.03, 0.49),
            sigma: 0.75,
            c: (0.01, 0.04),
        },
    }
}

/// Cosines of the tabulated scattering angles: Θ = 180° (i/(N−1))²,
/// dense near the forward peak of large particles.
const N_ANGLES: usize = 240;

fn angle(i: usize) -> f64 {
    let u = i as f64 / (N_ANGLES - 1) as f64;
    PI * u * u
}

/// Optical properties of an aerosol column at one wavelength.
#[derive(Debug, Clone)]
pub struct Optics {
    /// Wavelength, nm.
    pub lambda: f64,
    /// Column extinction optical thickness.
    pub tau_ext: f64,
    /// Single-scattering albedo.
    pub omega0: f64,
    /// Asymmetry parameter.
    pub g: f64,
    /// Phase function at the tabulated angles, sr⁻¹ (∫ P dΩ = 1).
    phase: Vec<f64>,
}

impl Optics {
    /// Phase function at scattering-angle cosine `mu`, sr⁻¹ (linear in Θ).
    pub fn phase(&self, mu: f64) -> f64 {
        let th = mu.clamp(-1.0, 1.0).acos();
        let u = (th / PI).sqrt() * (N_ANGLES - 1) as f64;
        let i = (u.floor() as usize).min(N_ANGLES - 2);
        let (a0, a1) = (angle(i), angle(i + 1));
        let t = ((th - a0) / (a1 - a0)).clamp(0.0, 1.0);
        self.phase[i] * (1.0 - t) + self.phase[i + 1] * t
    }
}

impl AerosolModel {
    /// Column optics at `lambda_nm` for optical thickness `tau440` at 440 nm
    /// (which sets the size distribution), by Mie theory integrated over
    /// ln r with the trapezoidal rule (`n_r` radii, 0.01–30 µm).
    pub fn optics(&self, tau440: f64, lambda_nm: f64, n_r: usize) -> Optics {
        let m = Complex64::new(self.n, self.k);
        let mu: Vec<f64> = (0..N_ANGLES).map(|i| angle(i).cos()).collect();
        let lambda_um = lambda_nm * 1e-3;
        let (l0, l1) = (0.01f64.ln(), 30f64.ln());
        let dl = (l1 - l0) / (n_r - 1) as f64;
        let mut ext = 0.0;
        let mut sca = 0.0;
        let mut gsum = 0.0;
        let mut ph = vec![0.0; N_ANGLES];
        for i in 0..n_r {
            let lr = l0 + dl * i as f64;
            let r = lr.exp();
            let mut dv = 0.0;
            for mode in [self.fine, self.coarse] {
                let rv = mode.r.0 + mode.r.1 * tau440;
                let cv = (mode.c.0 + mode.c.1 * tau440).max(0.0);
                dv += cv / ((2.0 * PI).sqrt() * mode.sigma)
                    * (-(lr - rv.ln()).powi(2) / (2.0 * mode.sigma * mode.sigma)).exp();
            }
            // Number per ln r per µm² of column.
            let dn = dv / (4.0 / 3.0 * PI * r.powi(3));
            let w = if i == 0 || i == n_r - 1 { 0.5 } else { 1.0 } * dl * dn;
            let x = 2.0 * PI * r / lambda_um;
            let res = mie(x, m, &mu);
            let area = PI * r * r;
            ext += w * res.q_ext * area;
            sca += w * res.q_sca * area;
            gsum += w * res.q_sca * area * res.g;
            // ½(|S1|²+|S2|²) / k² is the differential cross section (µm² sr⁻¹).
            let k2 = (2.0 * PI / lambda_um).powi(2);
            for (p, s) in ph.iter_mut().zip(&res.intensity) {
                *p += w * s / k2;
            }
        }
        for p in &mut ph {
            *p /= sca;
        }
        Optics {
            lambda: lambda_nm,
            tau_ext: ext,
            omega0: sca / ext,
            g: gsum / sca,
            phase: ph,
        }
    }
}

/// An aerosol layer in the scene's sky.
#[derive(Debug, Clone)]
pub struct AerosolLayer {
    /// Optics per wavelength on the sky's grid.
    pub optics: Vec<Optics>,
    /// Scale height of the exponential profile, m.
    pub scale_height: f64,
}

impl AerosolLayer {
    /// Layer of `model` with τ(440) = `tau440`, scale height `h` m, on the
    /// wavelengths `lambdas` (nm).
    pub fn new(model: &AerosolModel, tau440: f64, h: f64, lambdas: &[f64]) -> Self {
        Self {
            optics: lambdas
                .iter()
                .map(|&l| model.optics(tau440, l, 160))
                .collect(),
            scale_height: h,
        }
    }

    /// Fraction of the vertical column per metre at height z (m⁻¹).
    pub fn profile(&self, z: f64) -> f64 {
        (-z.max(0.0) / self.scale_height).exp() / self.scale_height
    }
}
