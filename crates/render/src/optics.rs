//! Optical properties of the materials in a scene: Fresnel reflection at
//! dielectric and metal interfaces, the refractive index and absorption of
//! liquid water, and the optical constants of gold.
//!
//! Model card: `docs/models/spectral-rendering.md`.

use num_complex::Complex64;
use std::sync::OnceLock;
use worldsim_units::prelude::{MassDensity, Pressure, ThermodynamicTemperature};
use worldsim_units::si::{
    mass_density::kilogram_per_cubic_meter, pressure::pascal, thermodynamic_temperature::kelvin,
};

use crate::spectrum::Tabulated;

/// Unpolarised Fresnel reflectance of a smooth interface between
/// dielectrics, light arriving from the side of index `n1` into `n2` at
/// incidence cosine `cos_i` (≥ 0). Returns 1 under total internal
/// reflection. (Born & Wolf, *Principles of Optics*, 7th ed., §1.5.)
pub fn fresnel_dielectric(cos_i: f64, n1: f64, n2: f64) -> f64 {
    let cos_i = cos_i.clamp(0.0, 1.0);
    let eta = n1 / n2;
    let sin2_t = eta * eta * (1.0 - cos_i * cos_i);
    if sin2_t >= 1.0 {
        return 1.0;
    }
    let cos_t = (1.0 - sin2_t).sqrt();
    let rs = (n1 * cos_i - n2 * cos_t) / (n1 * cos_i + n2 * cos_t);
    let rp = (n2 * cos_i - n1 * cos_t) / (n2 * cos_i + n1 * cos_t);
    0.5 * (rs * rs + rp * rp)
}

/// Unpolarised Fresnel reflectance of a smooth metal of complex index
/// n + i k seen from vacuum/air (index 1) at incidence cosine `cos_i`.
/// Exact complex-amplitude form (Born & Wolf §14.2).
pub fn fresnel_conductor(cos_i: f64, n: f64, k: f64) -> f64 {
    let cos_i = cos_i.clamp(0.0, 1.0);
    let eta = Complex64::new(n, k);
    let sin2_i = 1.0 - cos_i * cos_i;
    let cos_t = (Complex64::new(1.0, 0.0) - sin2_i / (eta * eta)).sqrt();
    let rs = (cos_i - eta * cos_t) / (cos_i + eta * cos_t);
    let rp = (eta * cos_i - cos_t) / (eta * cos_i + cos_t);
    0.5 * (rs.norm_sqr() + rp.norm_sqr())
}

/// Refractive index of water from IAPWS R9-97, "Release on the Refractive
/// Index of Ordinary Water Substance as a Function of Wavelength,
/// Temperature and Pressure" (Erlangen 1997; Harvey, Gallagher & Levelt
/// Sengers, J. Phys. Chem. Ref. Data 27, 761 (1998)).
///
/// `density` from an equation of state (IAPWS-95), `lambda_nm` the vacuum
/// wavelength. Valid 0 ≤ ρ ≤ 1060 kg m⁻³, 261.15 ≤ T ≤ 773.15 K,
/// 200 ≤ λ ≤ 1100 nm; the release states an uncertainty of 1.5e-5 in n for
/// the liquid at ambient conditions in the visible.
pub fn water_refractive_index_r9_97(
    density: MassDensity,
    temperature: ThermodynamicTemperature,
    lambda_nm: f64,
) -> f64 {
    const A: [f64; 8] = [
        0.244_257_733,
        0.974_634_476e-2,
        -0.373_234_996e-2,
        0.268_678_472e-3,
        0.158_920_570e-2,
        0.245_934_259e-2,
        0.900_704_920,
        -0.166_626_219e-1,
    ];
    const LAMBDA_UV: f64 = 0.229_202;
    const LAMBDA_IR: f64 = 5.432_937;
    // Reference values of the release: ρ* = 1000 kg m⁻³, T* = 273.15 K, λ* = 589 nm.
    let d = density.get::<kilogram_per_cubic_meter>() / 1000.0;
    let t = temperature.get::<kelvin>() / 273.15;
    let l = lambda_nm / 589.0;
    let l2 = l * l;
    let a = d
        * (A[0]
            + A[1] * d
            + A[2] * t
            + A[3] * l2 * t
            + A[4] / l2
            + A[5] / (l2 - LAMBDA_UV * LAMBDA_UV)
            + A[6] / (l2 - LAMBDA_IR * LAMBDA_IR)
            + A[7] * d * d);
    ((2.0 * a + 1.0) / (1.0 - a)).sqrt()
}

/// Liquid water at temperature T and pressure p, with its density from
/// IAPWS-95 (`worldsim-thermo`) and its refractive index from R9-97
/// tabulated over the renderer's wavelength range.
#[derive(Debug, Clone)]
pub struct Water {
    /// Density from IAPWS-95.
    pub density: MassDensity,
    /// Temperature.
    pub temperature: ThermodynamicTemperature,
    /// Refractive index n(λ) (R9-97).
    pub refractive_index: Tabulated,
    /// Absorption coefficient a(λ), m⁻¹ (Pope & Fry 1997).
    pub absorption: Tabulated,
}

impl Water {
    /// Liquid water at (T, p). Panics if IAPWS-95 does not give a stable
    /// liquid state there.
    pub fn new(temperature: ThermodynamicTemperature, pressure: Pressure) -> Self {
        let state = worldsim_thermo::iapws95::WATER
            .state_tp(temperature, pressure)
            .expect("IAPWS-95 state");
        let density = state.density();
        assert!(
            density.get::<kilogram_per_cubic_meter>() > 500.0 && pressure.get::<pascal>() > 0.0,
            "not a liquid state"
        );
        let refractive_index = Tabulated::sample(5.0, |l| {
            water_refractive_index_r9_97(density, temperature, l)
        });
        Self {
            density,
            temperature,
            refractive_index,
            absorption: pure_water_absorption().clone(),
        }
    }
}

/// Exact copy of the distributed file (Latin-1 dash in its header line).
const POPE_FRY: &[u8] = include_bytes!("../data/water_absorption_pope_fry_1997.txt");

/// Absorption coefficient of pure water, m⁻¹, 380–727.5 nm every 2.5 nm:
/// Pope & Fry, "Absorption spectrum (380–700 nm) of pure water. II.
/// Integrating cavity measurements", Appl. Opt. 36, 8710–8723 (1997),
/// table as distributed by S. Prahl, omlc.org (values in cm⁻¹ there).
pub fn pure_water_absorption() -> &'static Tabulated {
    static T: OnceLock<Tabulated> = OnceLock::new();
    T.get_or_init(|| {
        let mut rows = Vec::new();
        for line in String::from_utf8_lossy(POPE_FRY).lines() {
            let mut it = line.split_whitespace();
            if let (Some(a), Some(b)) = (it.next(), it.next()) {
                if let (Ok(l), Ok(v)) = (a.parse::<f64>(), b.parse::<f64>()) {
                    rows.push((l, v * 100.0));
                }
            }
        }
        assert!(rows
            .windows(2)
            .all(|w| (w[1].0 - w[0].0 - 2.5).abs() < 1e-9));
        Tabulated::new(rows[0].0, 2.5, rows.into_iter().map(|r| r.1).collect())
    })
}

/// Complex refractive index n + i k of a metal, tabulated on an irregular
/// wavelength grid and linearly interpolated.
#[derive(Debug, Clone)]
pub struct MetalIndex {
    rows: Vec<(f64, f64, f64)>,
}

impl MetalIndex {
    /// (n, k) at `lambda_nm`.
    pub fn at(&self, lambda_nm: f64) -> (f64, f64) {
        let r = &self.rows;
        if lambda_nm <= r[0].0 {
            return (r[0].1, r[0].2);
        }
        for w in r.windows(2) {
            if lambda_nm <= w[1].0 {
                let f = (lambda_nm - w[0].0) / (w[1].0 - w[0].0);
                return (
                    w[0].1 + f * (w[1].1 - w[0].1),
                    w[0].2 + f * (w[1].2 - w[0].2),
                );
            }
        }
        let l = r[r.len() - 1];
        (l.1, l.2)
    }
}

const GOLD_JC: &str = include_str!("../data/gold_johnson_christy_1972.yml");

/// Optical constants of gold at room temperature: Johnson & Christy,
/// "Optical constants of the noble metals", Phys. Rev. B 6, 4370 (1972),
/// from the refractiveindex.info database (CC0).
pub fn gold() -> &'static MetalIndex {
    static G: OnceLock<MetalIndex> = OnceLock::new();
    G.get_or_init(|| {
        let rows: Vec<(f64, f64, f64)> = GOLD_JC
            .lines()
            .filter_map(|line| {
                let v: Vec<f64> = line
                    .split_whitespace()
                    .map(|t| t.parse::<f64>())
                    .collect::<Result<_, _>>()
                    .ok()?;
                (v.len() == 3).then(|| (v[0] * 1000.0, v[1], v[2]))
            })
            .collect();
        assert!(rows.len() > 40);
        MetalIndex { rows }
    })
}

/// Refractive index of SCHOTT N-BK7 from its three-term Sellmeier equation
/// n² − 1 = Σ Bᵢ λ² / (λ² − Cᵢ) (λ in µm; SCHOTT optical glass data sheet,
/// N-BK7 517642.251). Stands in for window glass (soda-lime float glass
/// has n_d ≈ 1.52 against 1.5168 here).
pub fn bk7_refractive_index(lambda_nm: f64) -> f64 {
    const B: [f64; 3] = [1.039_612_12, 0.231_792_344, 1.010_469_45];
    const C: [f64; 3] = [0.006_000_698_67, 0.020_017_914_4, 103.560_653];
    let l2 = (lambda_nm * 1e-3).powi(2);
    (1.0 + (0..3).map(|i| B[i] * l2 / (l2 - C[i])).sum::<f64>()).sqrt()
}
