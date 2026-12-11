//! Mixture-averaged transport properties of ideal-gas mixtures: viscosity,
//! thermal conductivity and diffusion coefficients from the Chapman–Enskog
//! kinetic theory of dilute gases.
//!
//! Sources: J. O. Hirschfelder, C. F. Curtiss & R. B. Bird, *Molecular
//! Theory of Gases and Liquids*, Wiley 1954 (Chapman–Enskog first
//! approximations); R. J. Kee et al., CHEMKIN Collection Release 3.6,
//! TRANSPORT manual TRA-036-1 (Reaction Design, 2000), §2.1–2.5, which this
//! module follows equation by equation; the exact forms of the rotational
//! relaxation factor and of the B factor are those of Cantera 3.2.0
//! (`GasTransport::fitProperties`, after Kee, Coltrin & Glarborg,
//! *Chemically Reacting Flow*, Wiley 2003, Eq. 12.112). Model card:
//! `docs/models/gas-transport.md`.
//!
//! Pure species k (mass m_k = W_k/N_A, Lennard-Jones σ_k, ε_k, dipole μ_k):
//!
//! ```text
//! η_k  = (5/16) √(π m_k k_B T) / (π σ_k² Ω(2,2)*)                      (TRANSPORT eq. 1)
//! D_jk = (3/16) √(2π (k_B T)³/m_jk) / (p π σ_jk² Ω(1,1)*)               (eq. 3)
//! λ_k  = (η_k/W_k) (f_trans c_v,trans + f_rot c_v,rot + f_vib c_v,vib)  (eq. 16, Warnatz)
//! ```
//!
//! and the mixture rules of Wilke (viscosity), the half-sum of the
//! arithmetic and harmonic means (conductivity), and the mixture-averaged
//! diffusion coefficient D_km = (1 − Y_k)/Σ_{j≠k} X_j/D_jk.

use crate::collision::CollisionIntegrals;
use crate::thermo::{gas_constant, Nasa7};
use crate::Mechanism;
use std::fmt;
use worldsim_constants::si;

/// GRI-Mech 3.0 transport data file, CHEMKIN format (vendored).
pub const GRI30_TRANSPORT: &str = include_str!("../data/transport30.dat");

/// Smallest mole fraction used in the mixture rules, so that a species
/// absent from the mixture still has a finite mixture-averaged diffusion
/// coefficient (the value Cantera uses; CHEMKIN adds 10⁻¹²).
pub const TRACE_MOLE_FRACTION: f64 = 1e-20;

/// Molecular shape, which fixes the rotational heat capacity.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Geometry {
    /// Single atom: no rotation.
    Atom,
    /// Linear molecule: c_v,rot = R.
    Linear,
    /// Non-linear molecule: c_v,rot = 3R/2.
    Nonlinear,
}

impl Geometry {
    /// Rotational heat capacity over R.
    pub fn cv_rot_r(&self) -> f64 {
        match self {
            Geometry::Atom => 0.0,
            Geometry::Linear => 1.0,
            Geometry::Nonlinear => 1.5,
        }
    }
}

/// Molecular parameters of one species (SI).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SpeciesTransport {
    /// Shape.
    pub geometry: Geometry,
    /// Lennard-Jones well depth ε, J.
    pub well_depth: f64,
    /// Lennard-Jones collision diameter σ, m.
    pub diameter: f64,
    /// Dipole moment μ, C m.
    pub dipole: f64,
    /// Polarizability volume α, m³.
    pub polarizability: f64,
    /// Rotational relaxation collision number at 298 K.
    pub rotational_relaxation: f64,
}

/// A malformed transport file line.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TransportParseError {
    /// Line number (1-based).
    pub line: usize,
    /// What is wrong.
    pub message: String,
}

impl fmt::Display for TransportParseError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "line {}: {}", self.line, self.message)
    }
}

impl std::error::Error for TransportParseError {}

/// One debye, C m: 10⁻²¹/c (c in m s⁻¹).
pub fn debye() -> f64 {
    1e-21 / si::C
}

/// Reads a CHEMKIN transport database: per line the species name, the
/// geometry index (0 atom, 1 linear, 2 non-linear), ε/k_B (K), σ (Å),
/// μ (debye), α (Å³) and Z_rot(298 K); text after `!` is a comment.
pub fn parse_transport(text: &str) -> Result<Vec<(String, SpeciesTransport)>, TransportParseError> {
    let mut out = Vec::new();
    for (n, raw) in text.lines().enumerate() {
        let line = raw.split('!').next().unwrap_or("").trim();
        if line.is_empty() {
            continue;
        }
        let err = |m: &str| TransportParseError {
            line: n + 1,
            message: m.to_string(),
        };
        let f: Vec<&str> = line.split_whitespace().collect();
        if f.len() < 7 {
            return Err(err("expected 7 fields"));
        }
        let num = |i: usize| -> Result<f64, TransportParseError> {
            f[i].parse::<f64>()
                .map_err(|_| err(&format!("bad number '{}'", f[i])))
        };
        let geometry = match f[1] {
            "0" => Geometry::Atom,
            "1" => Geometry::Linear,
            "2" => Geometry::Nonlinear,
            g => return Err(err(&format!("bad geometry '{g}'"))),
        };
        out.push((
            f[0].to_string(),
            SpeciesTransport {
                geometry,
                well_depth: num(2)? * si::K,
                diameter: num(3)? * 1e-10,
                dipole: num(4)? * debye(),
                polarizability: num(5)? * 1e-30,
                rotational_relaxation: num(6)?,
            },
        ));
    }
    Ok(out)
}

/// A species of the mechanism has no transport data.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MissingTransportData(pub String);

impl fmt::Display for MissingTransportData {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "no transport data for species {}", self.0)
    }
}

impl std::error::Error for MissingTransportData {}

/// 4π ε₀, F m⁻¹ (CODATA 2022).
fn four_pi_eps0() -> f64 {
    let eps0 = worldsim_constants::get("vacuum electric permittivity")
        .expect("CODATA table has ε₀")
        .value;
    4.0 * std::f64::consts::PI * eps0
}

/// Mixture-averaged transport model of a mechanism's species.
#[derive(Debug, Clone)]
pub struct MixtureAveraged {
    species: Vec<SpeciesTransport>,
    thermo: Vec<Nasa7>,
    /// Molar masses, kg mol⁻¹.
    w: Vec<f64>,
    /// Pair parameters (row-major n × n): σ_jk (m), ε_jk (J), δ*_jk,
    /// reduced mass m_jk (kg).
    sigma: Vec<f64>,
    eps: Vec<f64>,
    delta: Vec<f64>,
    mass: Vec<f64>,
    integrals: CollisionIntegrals,
}

impl MixtureAveraged {
    /// Model for the species of `mech`, with molecular parameters looked up
    /// by name in `data`.
    pub fn new(
        mech: &Mechanism,
        data: &[(String, SpeciesTransport)],
    ) -> Result<Self, MissingTransportData> {
        let species: Vec<SpeciesTransport> = mech
            .species
            .iter()
            .map(|s| {
                data.iter()
                    .find(|(n, _)| n.eq_ignore_ascii_case(&s.name))
                    .map(|(_, d)| *d)
                    .ok_or_else(|| MissingTransportData(s.name.clone()))
            })
            .collect::<Result<_, _>>()?;
        let n = species.len();
        let w: Vec<f64> = mech.species.iter().map(|s| s.molar_mass).collect();
        let fpe = four_pi_eps0();
        let (mut sigma, mut eps, mut delta, mut mass) = (
            vec![0.0; n * n],
            vec![0.0; n * n],
            vec![0.0; n * n],
            vec![0.0; n * n],
        );
        for j in 0..n {
            for k in 0..n {
                let (a, b) = (&species[j], &species[k]);
                // TRANSPORT eqs. 4–15.
                let mut s = 0.5 * (a.diameter + b.diameter);
                let mut e = (a.well_depth * b.well_depth).sqrt();
                let mu2 = a.dipole * b.dipole;
                let (pa, pb) = (a.dipole > 0.0, b.dipole > 0.0);
                if pa != pb {
                    let (p, np) = if pa { (a, b) } else { (b, a) };
                    let alpha_n = np.polarizability / np.diameter.powi(3);
                    let mu_p = p.dipole / (fpe * p.diameter.powi(3) * p.well_depth).sqrt();
                    let xi =
                        1.0 + 0.25 * alpha_n * mu_p * mu_p * (p.well_depth / np.well_depth).sqrt();
                    s *= xi.powf(-1.0 / 6.0);
                    e *= xi * xi;
                }
                let i = j * n + k;
                sigma[i] = s;
                eps[i] = e;
                // δ* from the uncorrected σ_jk, ε_jk (as in CHEMKIN and
                // Cantera); zero when either partner is non-polar.
                let s0 = 0.5 * (a.diameter + b.diameter);
                let e0 = (a.well_depth * b.well_depth).sqrt();
                delta[i] = 0.5 * mu2 / (fpe * e0 * s0.powi(3));
                mass[i] = w[j] * w[k] / (si::N_A * (w[j] + w[k]));
            }
        }
        Ok(Self {
            species,
            thermo: mech.species.iter().map(|s| s.thermo).collect(),
            w,
            sigma,
            eps,
            delta,
            mass,
            integrals: CollisionIntegrals::new(),
        })
    }

    /// GRI-Mech 3.0 transport data for the species of `mech`.
    pub fn gri30(mech: &Mechanism) -> Result<Self, MissingTransportData> {
        let data = parse_transport(GRI30_TRANSPORT).expect("vendored file parses");
        Self::new(mech, &data)
    }

    /// Number of species.
    pub fn n_species(&self) -> usize {
        self.species.len()
    }

    /// p D_jk for every pair at temperature `t` (K), row-major, m² Pa s⁻¹.
    fn pressure_diffusion(&self, t: f64) -> Vec<f64> {
        let n = self.n_species();
        let kt = si::K * t;
        let mut d = vec![0.0; n * n];
        for j in 0..n {
            for k in j..n {
                let i = j * n + k;
                let om11 = self.integrals.omega11(kt / self.eps[i], self.delta[i]);
                let v = 3.0 / 16.0
                    * (2.0 * std::f64::consts::PI * kt.powi(3) / self.mass[i]).sqrt()
                    / (std::f64::consts::PI * self.sigma[i].powi(2) * om11);
                d[i] = v;
                d[k * n + j] = v;
            }
        }
        d
    }

    /// Binary diffusion coefficients D_jk at `t` (K) and `p` (Pa),
    /// row-major n × n, m² s⁻¹ (TRANSPORT eq. 3).
    pub fn binary_diffusion(&self, t: f64, p: f64) -> Vec<f64> {
        self.pressure_diffusion(t)
            .into_iter()
            .map(|v| v / p)
            .collect()
    }

    /// Pure-species viscosities η_k at `t` (K), Pa s (TRANSPORT eq. 1).
    pub fn species_viscosities(&self, t: f64) -> Vec<f64> {
        let kt = si::K * t;
        let n = self.n_species();
        (0..n)
            .map(|k| {
                let sp = &self.species[k];
                let om22 = self
                    .integrals
                    .omega22(kt / sp.well_depth, self.delta[k * n + k]);
                5.0 / 16.0 * (std::f64::consts::PI * self.w[k] / si::N_A * kt).sqrt()
                    / (om22 * std::f64::consts::PI * sp.diameter * sp.diameter)
            })
            .collect()
    }

    /// Pure-species thermal conductivities λ_k at `t` (K), W m⁻¹ K⁻¹
    /// (TRANSPORT eqs. 16–33, Warnatz's translational, rotational and
    /// vibrational parts with Parker's temperature dependence of Z_rot).
    pub fn species_conductivities(&self, t: f64) -> Vec<f64> {
        let r = gas_constant();
        let kt = si::K * t;
        let n = self.n_species();
        let visc = self.species_viscosities(t);
        let pi = std::f64::consts::PI;
        // Parker: Z_rot(T) = Z_rot(298) F(298)/F(T),
        // F = 1 + π^{3/2}/√T* (1/2 + 1/T*) + (π²/4 + 2)/T*.
        let parker = |ts: f64| {
            1.0 + pi.powf(1.5) / ts.sqrt() * (0.5 + 1.0 / ts) + (0.25 * pi * pi + 2.0) / ts
        };
        (0..n)
            .map(|k| {
                let sp = &self.species[k];
                let kk = k * n + k;
                let ts = kt / sp.well_depth;
                // Self-diffusion p D_kk with the pure-species σ, ε (eq. 30).
                let om11 = self.integrals.omega11(ts, self.delta[kk]);
                let pd = 3.0 / 16.0 * (2.0 * pi * kt.powi(3) / self.mass[kk]).sqrt()
                    / (pi * sp.diameter * sp.diameter * om11);
                // ρ D_kk / η_k with ρ = p W_k/(RT) (eq. 31).
                let f_int = self.w[k] / (r * t) * pd / visc[k];
                let cv_rot = sp.geometry.cv_rot_r();
                let a = 2.5 - f_int;
                let zrot =
                    sp.rotational_relaxation * parker(si::K * 298.0 / sp.well_depth) / parker(ts);
                let b = zrot + 2.0 / pi * (5.0 / 3.0 * cv_rot + f_int);
                let c1 = 2.0 / pi * a / b;
                let cv_int = self.thermo[k].cp_r(t) - 2.5 - cv_rot;
                let f_rot = f_int * (1.0 + c1);
                let f_trans = 2.5 * (1.0 - c1 * cv_rot / 1.5);
                visc[k] / self.w[k] * r * (f_trans * 1.5 + f_rot * cv_rot + f_int * cv_int)
            })
            .collect()
    }

    fn floored(x: &[f64]) -> Vec<f64> {
        x.iter().map(|v| v.max(TRACE_MOLE_FRACTION)).collect()
    }

    /// Mixture viscosity at `t` (K) and mole fractions `x`, Pa s: Wilke's
    /// rule η = Σ_k X_k η_k / Σ_j X_j Φ_kj with
    /// Φ_kj = [1 + (η_k/η_j)^½ (W_j/W_k)^¼]² / [√8 (1 + W_k/W_j)^½]
    /// (TRANSPORT eqs. 48–49).
    pub fn viscosity(&self, t: f64, x: &[f64]) -> f64 {
        let x = Self::floored(x);
        let eta = self.species_viscosities(t);
        let n = self.n_species();
        (0..n)
            .map(|k| {
                let den: f64 = (0..n)
                    .map(|j| {
                        let num =
                            1.0 + (eta[k] / eta[j]).sqrt() * (self.w[j] / self.w[k]).powf(0.25);
                        x[j] * num * num / (8.0f64.sqrt() * (1.0 + self.w[k] / self.w[j]).sqrt())
                    })
                    .sum();
                x[k] * eta[k] / den
            })
            .sum()
    }

    /// Mixture thermal conductivity at `t` (K) and mole fractions `x`,
    /// W m⁻¹ K⁻¹: λ = ½ [Σ X_k λ_k + 1/Σ (X_k/λ_k)] (TRANSPORT eq. 50).
    pub fn conductivity(&self, t: f64, x: &[f64]) -> f64 {
        let x = Self::floored(x);
        let lam = self.species_conductivities(t);
        let s1: f64 = x.iter().zip(&lam).map(|(a, b)| a * b).sum();
        let s2: f64 = x.iter().zip(&lam).map(|(a, b)| a / b).sum();
        0.5 * (s1 + 1.0 / s2)
    }

    /// Mixture-averaged diffusion coefficients of every species at `t`
    /// (K), `p` (Pa) and mole fractions `x`, m² s⁻¹:
    /// D_km = (1 − Y_k) / Σ_{j≠k} X_j/D_jk (TRANSPORT eq. 43), for the
    /// diffusion velocity V_k = −(D_km/X_k) ∇X_k.
    pub fn mixture_diffusion(&self, t: f64, p: f64, x: &[f64]) -> Vec<f64> {
        let x = Self::floored(x);
        let pd = self.pressure_diffusion(t);
        let n = self.n_species();
        let wbar: f64 =
            x.iter().zip(&self.w).map(|(a, b)| a * b).sum::<f64>() / x.iter().sum::<f64>();
        let xs: f64 = x.iter().sum();
        (0..n)
            .map(|k| {
                let s: f64 = (0..n)
                    .filter(|&j| j != k)
                    .map(|j| x[j] / xs / pd[j * n + k])
                    .sum();
                // 1 − Y_k = (W̄ − X_k W_k)/W̄.
                (wbar - x[k] / xs * self.w[k]) / (p * wbar * s)
            })
            .collect()
    }
}
