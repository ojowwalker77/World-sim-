//! Molecular line data in the HITRAN conventions.
//!
//! **Line parameters** follow the HITRAN definitions (Rothman et al., JQSRT
//! 60, 665 (1998), appendix; hitran.org/docs/definitions-and-units, read
//! 2026-12-11), with reference temperature T_ref = 296 K and pressure
//! p_ref = 1 atm:
//!
//! ```text
//! S(T) = S(T_ref) · Q(T_ref)/Q(T) · exp(−c₂E″/T)/exp(−c₂E″/T_ref)
//!        · (1 − exp(−c₂ν/T)) / (1 − exp(−c₂ν/T_ref))
//! γ_L(p, T) = (T_ref/T)^{n_air} [γ_air (p − p_self) + γ_self p_self]
//! ν* = ν + δ_air (p − p_self)
//! ```
//!
//! S is per molecule of the *gas* (it includes the natural terrestrial
//! isotopologue abundance), γ and δ are per unit pressure. The 160-character
//! `.par` record layout (HITRAN2004 and later) is that of HAPI's
//! `HITRAN_DEFAULT_HEADER`: molecule (2), isotopologue (1), ν (12),
//! S (10), A (10), γ_air (5), γ_self (5), E″ (10), n_air (4), δ_air (8),
//! then quantum numbers, error and reference codes, flag and statistical
//! weights.
//!
//! **Isotopologues and partition sums**: natural abundances and molar
//! masses from HITRAN's isotopologue table, and total internal partition
//! sums Q(T) from TIPS-2025 (Gamache et al., JQSRT 345, 109568 (2025),
//! doi:10.1016/j.jqsrt.2025.109568), both as distributed in HAPI 1.3.0.0 and
//! vendored by `tools/radiation/gen_hitran_metadata.py`. Q between the 10-K
//! grid points uses the four-point Lagrange interpolation of the TIPS code
//! (three-point at the ends), exactly as HAPI's `AtoB`.
//!
//! Internally everything is SI: wavenumbers in m⁻¹, S in m per molecule
//! (HITRAN cm⁻¹/(molecule cm⁻²) × 10⁻²), widths and shifts in m⁻¹ Pa⁻¹.
//!
//! Model card: `docs/models/gas-absorption.md`.

use std::sync::OnceLock;
use worldsim_constants::exact;

/// HITRAN reference temperature, K.
pub const T_REF: f64 = 296.0;
/// HITRAN reference pressure (1 atm), Pa.
pub const P_REF: f64 = 101_325.0;

/// HITRAN molecule numbers used by the radiation crate.
pub mod molecule {
    /// Water vapour.
    pub const H2O: u8 = 1;
    /// Carbon dioxide.
    pub const CO2: u8 = 2;
    /// Ozone.
    pub const O3: u8 = 3;
    /// Nitrous oxide.
    pub const N2O: u8 = 4;
    /// Carbon monoxide.
    pub const CO: u8 = 5;
    /// Methane.
    pub const CH4: u8 = 6;
    /// Oxygen.
    pub const O2: u8 = 7;
    /// Nitrogen.
    pub const N2: u8 = 22;
}

/// One isotopologue: identity, abundance, mass and partition sum.
#[derive(Debug, Clone)]
pub struct Isotopologue {
    /// HITRAN molecule number.
    pub molecule: u8,
    /// HITRAN local isotopologue number.
    pub iso: u8,
    /// HITRAN global isotopologue id.
    pub global_id: u16,
    /// Natural terrestrial abundance (fraction of the molecule).
    pub abundance: f64,
    /// Molar mass, kg mol⁻¹.
    pub molar_mass: f64,
    /// Formula as HITRAN writes it.
    pub formula: String,
    temperatures: Vec<f64>,
    q: Vec<f64>,
}

impl Isotopologue {
    /// Range of temperatures with partition-sum data, K.
    pub fn temperature_range(&self) -> (f64, f64) {
        (self.temperatures[0], *self.temperatures.last().unwrap())
    }

    /// Total internal partition sum Q(T) (TIPS-2025 with TIPS interpolation).
    pub fn partition_sum(&self, t: f64) -> f64 {
        let a = &self.temperatures;
        let b = &self.q;
        let n = a.len();
        let (lo, hi) = self.temperature_range();
        assert!(
            t >= lo && t <= hi,
            "TIPS-2025: T = {t} K outside [{lo}, {hi}] for {}",
            self.formula
        );
        // First 1-based index I ≥ 2 with A[I−1] ≥ T (HAPI AtoB).
        let i = (2..=n).find(|&i| a[i - 1] >= t).unwrap_or(n);
        if i < 3 || i == n {
            let j = if i < 3 { 3 } else { n } - 1;
            let (x0, x1, x2) = (a[j - 2], a[j - 1], a[j]);
            let l0 = (t - x1) * (t - x2) / ((x0 - x1) * (x0 - x2));
            let l1 = (t - x0) * (t - x2) / ((x1 - x0) * (x1 - x2));
            let l2 = (t - x0) * (t - x1) / ((x2 - x0) * (x2 - x1));
            l0 * b[j - 2] + l1 * b[j - 1] + l2 * b[j]
        } else {
            let j = i - 1;
            let x = [a[j - 2], a[j - 1], a[j], a[j + 1]];
            let y = [b[j - 2], b[j - 1], b[j], b[j + 1]];
            let mut s = 0.0;
            for p in 0..4 {
                let mut l = 1.0;
                for q in 0..4 {
                    if q != p {
                        l *= (t - x[q]) / (x[p] - x[q]);
                    }
                }
                s += l * y[p];
            }
            s
        }
    }
}

fn table() -> &'static Vec<Isotopologue> {
    static T: OnceLock<Vec<Isotopologue>> = OnceLock::new();
    T.get_or_init(|| {
        let text = include_str!("../data/hitran_isotopologues.txt");
        let mut lines = text.lines().filter(|l| !l.starts_with('#'));
        let mut out = Vec::new();
        while let Some(h) = lines.next() {
            let f: Vec<&str> = h.split_whitespace().collect();
            let n: usize = f[5].parse().unwrap();
            let mut temperatures = Vec::with_capacity(n);
            let mut q = Vec::with_capacity(n);
            for _ in 0..n {
                let v: Vec<f64> = lines
                    .next()
                    .unwrap()
                    .split_whitespace()
                    .map(|s| s.parse().unwrap())
                    .collect();
                temperatures.push(v[0]);
                q.push(v[1]);
            }
            out.push(Isotopologue {
                molecule: f[0].parse().unwrap(),
                iso: f[1].parse().unwrap(),
                global_id: f[2].parse().unwrap(),
                abundance: f[3].parse().unwrap(),
                molar_mass: f[4].parse::<f64>().unwrap() * 1e-3,
                formula: f[6..].join(" "),
                temperatures,
                q,
            });
        }
        out
    })
}

/// Looks up an isotopologue by HITRAN molecule and local isotopologue number.
pub fn isotopologue(molecule: u8, iso: u8) -> Option<&'static Isotopologue> {
    table()
        .iter()
        .find(|x| x.molecule == molecule && x.iso == iso)
}

/// All vendored isotopologues.
pub fn isotopologues() -> &'static [Isotopologue] {
    table()
}

/// One spectral line, SI units.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Line {
    /// HITRAN molecule number.
    pub molecule: u8,
    /// HITRAN local isotopologue number.
    pub iso: u8,
    /// Vacuum wavenumber of the transition, m⁻¹.
    pub nu: f64,
    /// Intensity at 296 K per molecule of the gas (abundance-weighted), m.
    pub sw: f64,
    /// Einstein A coefficient, s⁻¹.
    pub a: f64,
    /// Air-broadened Lorentz half width at 296 K, m⁻¹ Pa⁻¹.
    pub gamma_air: f64,
    /// Self-broadened Lorentz half width at 296 K, m⁻¹ Pa⁻¹.
    pub gamma_self: f64,
    /// Lower-state energy E″, m⁻¹.
    pub elower: f64,
    /// Temperature exponent of γ_air.
    pub n_air: f64,
    /// Air pressure shift at 296 K, m⁻¹ Pa⁻¹.
    pub delta_air: f64,
}

/// A `.par` record that could not be read.
#[derive(Debug, Clone, PartialEq)]
pub struct ParseError {
    /// 1-based line number in the input.
    pub line: usize,
    /// What was wrong.
    pub message: String,
}

impl std::fmt::Display for ParseError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "HITRAN .par line {}: {}", self.line, self.message)
    }
}

impl std::error::Error for ParseError {}

/// Hundredths: cm⁻¹ → m⁻¹ is ×100; cm⁻¹ atm⁻¹ → m⁻¹ Pa⁻¹ is ×100/101325.
const PER_ATM: f64 = 100.0 / P_REF;

/// Parses one 160-character HITRAN record.
pub fn parse_record(rec: &str) -> Result<Line, String> {
    if rec.len() < 160 {
        return Err(format!("record has {} characters, expected 160", rec.len()));
    }
    if !rec.is_ascii() {
        return Err("record is not ASCII".into());
    }
    let field = |pos: usize, len: usize, name: &str| -> Result<f64, String> {
        let s = rec[pos - 1..pos - 1 + len].trim();
        s.parse::<f64>()
            .map_err(|_| format!("bad {name} field {s:?}"))
    };
    let m = rec[0..2]
        .trim()
        .parse::<u8>()
        .map_err(|_| "bad molecule number")?;
    // Isotopologue numbers above 9 are written 0, A, B, ... (HITRAN2012+).
    let iso = match rec.as_bytes()[2] {
        c @ b'1'..=b'9' => c - b'0',
        b'0' => 10,
        c @ b'A'..=b'Z' => 11 + (c - b'A'),
        c => return Err(format!("bad isotopologue code {:?}", c as char)),
    };
    Ok(Line {
        molecule: m,
        iso,
        nu: field(4, 12, "nu")? * 100.0,
        sw: field(16, 10, "S")? * 1e-2,
        a: field(26, 10, "A")?,
        gamma_air: field(36, 5, "gamma_air")? * PER_ATM,
        gamma_self: field(41, 5, "gamma_self")? * PER_ATM,
        elower: field(46, 10, "E''")? * 100.0,
        n_air: field(56, 4, "n_air")?,
        delta_air: field(60, 8, "delta_air")? * PER_ATM,
    })
}

/// Parses a `.par` file (one record per line; blank lines ignored).
pub fn parse_par(text: &str) -> Result<Vec<Line>, ParseError> {
    text.lines()
        .enumerate()
        .filter(|(_, l)| !l.trim().is_empty())
        .map(|(i, l)| {
            parse_record(l.trim_end_matches('\r')).map_err(|message| ParseError {
                line: i + 1,
                message,
            })
        })
        .collect()
}

impl Line {
    /// Isotopologue data for this line.
    pub fn isotopologue(&self) -> &'static Isotopologue {
        isotopologue(self.molecule, self.iso).unwrap_or_else(|| {
            panic!(
                "no isotopologue data for molecule {} iso {}",
                self.molecule, self.iso
            )
        })
    }

    /// Line intensity at temperature `t` (K), m per molecule, given the
    /// partition-sum ratio Q(T_ref)/Q(T).
    pub fn intensity_with_q_ratio(&self, t: f64, q_ratio: f64) -> f64 {
        let c2 = exact::second_radiation_constant();
        let boltz = (-c2 * self.elower * (1.0 / t - 1.0 / T_REF)).exp();
        let stim = (-c2 * self.nu / t).exp_m1() / (-c2 * self.nu / T_REF).exp_m1();
        self.sw * q_ratio * boltz * stim
    }

    /// Line intensity at temperature `t` (K), m per molecule.
    pub fn intensity(&self, t: f64) -> f64 {
        let iso = self.isotopologue();
        self.intensity_with_q_ratio(t, iso.partition_sum(T_REF) / iso.partition_sum(t))
    }

    /// Lorentz half width, m⁻¹, at temperature `t` (K), total pressure `p`
    /// and partial pressure of the absorbing gas `p_self` (Pa). The
    /// self-width uses n_air, as HITRAN prescribes when no n_self is given.
    pub fn lorentz_hwhm(&self, t: f64, p: f64, p_self: f64) -> f64 {
        (T_REF / t).powf(self.n_air) * (self.gamma_air * (p - p_self) + self.gamma_self * p_self)
    }

    /// Pressure-shifted line centre, m⁻¹, at total pressure `p` and partial
    /// pressure of the absorbing gas `p_self` (Pa). Only air shifts are
    /// catalogued, so the shift is δ_air (p − p_self), the self-shift being
    /// taken as zero (as HAPI does when δ_self is absent).
    pub fn center(&self, p: f64, p_self: f64) -> f64 {
        self.nu + self.delta_air * (p - p_self)
    }
}
