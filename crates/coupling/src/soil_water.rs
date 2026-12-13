//! Soil water: vertical flow of liquid water through an unsaturated soil
//! column by the Richards equation in mixed form,
//!
//! ```text
//!   ∂θ/∂t = ∂/∂d [ K(ψ) (∂ψ/∂d − 1) ] − S,
//! ```
//!
//! with d the depth (m, positive down), ψ the matric (pressure) head (m,
//! negative when unsaturated), θ(ψ) the volumetric water content, K(ψ) the
//! hydraulic conductivity (m s⁻¹) and S a volumetric sink (s⁻¹, e.g. root
//! uptake). The downward Darcy flux is q = K (1 − ∂ψ/∂d).
//!
//! Discretisation: cell-centred finite volumes, interface conductivity the
//! arithmetic mean of the neighbours, backward Euler in time on the water
//! content itself (the "mixed form" of Celia, Bouloutas & Zarba 1990), so
//! the discrete water balance closes to the Newton tolerance whatever the
//! time step. The nonlinear system is solved by Newton's method on the
//! heads (tridiagonal Jacobian); a step that does not converge is retried
//! as two half steps.
//!
//! Boundaries:
//! - top: a prescribed head, or a supply rate (rain and snowmelt reaching
//!   the ground, less evaporation). A supply larger than the soil can take
//!   with water just ponding at the surface (ψ = 0) is cut to that
//!   infiltration capacity and the rest leaves as infiltration-excess
//!   (Hortonian) runoff; a demand (evaporation) larger than the soil can
//!   deliver with the surface at a given dry head is cut likewise.
//! - bottom: free drainage (unit gradient, q = K), a prescribed head
//!   (water table) or no flow.
//!
//! Above air entry the pores store water by its compressibility (the
//! specific storage of a rigid matrix). Cells may hold ice
//! ([`SoilWaterColumn::set_freezing`]): the liquid then flows under the
//! head the ice imposes, as in [`crate::ground`].
//!
//! Soil hydraulic functions: Clapp & Hornberger (1978) power laws from
//! [`crate::soil::Hydraulics`], Haverkamp et al. (1977) rational fits and
//! Gardner (1958) exponential conductivity.
//! Model card: `docs/models/soil-water.md`.

use std::sync::OnceLock;

use worldsim_constants::typed;
use worldsim_thermo::seawater::{freezing_temperature_si, water_part_si, STANDARD_PRESSURE};
use worldsim_units::si::acceleration::meter_per_second_squared;

use crate::soil::Hydraulics;

/// ρ_w g of liquid water at its melting point, Pa per m of head, set on
/// first use.
static WEIGHT: OnceLock<(f64, f64)> = OnceLock::new();

fn water_weight_and_compressibility() -> (f64, f64) {
    *WEIGHT.get_or_init(|| {
        let t = freezing_temperature_si(0.0, STANDARD_PRESSURE).expect("pure water freezes");
        let g = water_part_si(t, STANDARD_PRESSURE);
        let grav = typed::standard_gravity().get::<meter_per_second_squared>();
        (grav / g.g_p, -g.g_pp / g.g_p)
    })
}

/// Isothermal compressibility of liquid water at its melting point and
/// 101 325 Pa (TEOS-10), Pa⁻¹.
pub fn water_compressibility() -> f64 {
    water_weight_and_compressibility().1
}

/// Hydraulic functions θ(ψ) and K(ψ) of one soil, heads in m.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Retention {
    /// Clapp & Hornberger (1978): θ = θ_s (ψ/ψ_s)^(−1/B) and
    /// K = K_s (θ/θ_s)^(2B+3) below the air-entry head ψ_s < 0; saturated
    /// above it.
    ClappHornberger {
        /// Porosity θ_s.
        porosity: f64,
        /// Exponent B.
        b: f64,
        /// Air-entry head ψ_s, m (negative).
        psi_sat: f64,
        /// Saturated conductivity, m/s.
        k_sat: f64,
    },
    /// Haverkamp et al. (1977): θ = θ_r + α(θ_s − θ_r)/(α + |ψ|^β),
    /// K = K_s A/(A + |ψ|^γ), with |ψ| in the length unit `unit` (m) the
    /// fit was made in (Celia et al. 1990 used centimetres).
    Haverkamp {
        /// Residual water content θ_r.
        theta_r: f64,
        /// Saturated water content θ_s.
        theta_s: f64,
        /// α, in unit^β.
        alpha: f64,
        /// β.
        beta: f64,
        /// Saturated conductivity, m/s.
        k_sat: f64,
        /// A, in unit^γ.
        a: f64,
        /// γ.
        gamma: f64,
        /// Length unit of the fit, m (0.01 for centimetres).
        unit: f64,
    },
    /// Gardner (1958) exponential conductivity K = K_s e^(αψ), with water
    /// content linear in K: θ = θ_r + (θ_s − θ_r) e^(αψ) (the pair for
    /// which Richards' equation has closed-form solutions).
    Gardner {
        /// Residual water content θ_r.
        theta_r: f64,
        /// Saturated water content θ_s.
        theta_s: f64,
        /// α, m⁻¹.
        alpha: f64,
        /// Saturated conductivity, m/s.
        k_sat: f64,
    },
}

impl From<Hydraulics> for Retention {
    fn from(h: Hydraulics) -> Self {
        Retention::ClappHornberger {
            porosity: h.porosity,
            b: h.b,
            psi_sat: h.psi_sat,
            k_sat: h.k_sat,
        }
    }
}

impl Retention {
    /// Saturated water content.
    pub fn porosity(&self) -> f64 {
        match *self {
            Retention::ClappHornberger { porosity, .. } => porosity,
            Retention::Haverkamp { theta_s, .. } | Retention::Gardner { theta_s, .. } => theta_s,
        }
    }

    /// Air-entry head: the soil is saturated at and above it, m.
    pub fn air_entry(&self) -> f64 {
        match *self {
            Retention::ClappHornberger { psi_sat, .. } => psi_sat,
            _ => 0.0,
        }
    }

    /// Water content θ(ψ) and capacity dθ/dψ (m⁻¹).
    pub fn theta(&self, psi: f64) -> (f64, f64) {
        match *self {
            Retention::ClappHornberger {
                porosity,
                b,
                psi_sat,
                ..
            } => {
                if psi >= psi_sat {
                    (porosity, 0.0)
                } else {
                    let th = porosity * (psi / psi_sat).powf(-1.0 / b);
                    (th, -th / (b * psi))
                }
            }
            Retention::Haverkamp {
                theta_r,
                theta_s,
                alpha,
                beta,
                unit,
                ..
            } => {
                if psi >= 0.0 {
                    (theta_s, 0.0)
                } else {
                    let x = -psi / unit;
                    let xb = x.powf(beta);
                    let den = alpha + xb;
                    let th = theta_r + alpha * (theta_s - theta_r) / den;
                    // dθ/dψ = dθ/dx · dx/dψ, dx/dψ = −1/unit.
                    let dth_dx = -alpha * (theta_s - theta_r) * beta * xb / (x * den * den);
                    (th, -dth_dx / unit)
                }
            }
            Retention::Gardner {
                theta_r,
                theta_s,
                alpha,
                ..
            } => {
                if psi >= 0.0 {
                    (theta_s, 0.0)
                } else {
                    let e = (alpha * psi).exp();
                    (
                        theta_r + (theta_s - theta_r) * e,
                        (theta_s - theta_r) * alpha * e,
                    )
                }
            }
        }
    }

    /// Conductivity K(ψ) (m/s) and dK/dψ (s⁻¹).
    pub fn conductivity(&self, psi: f64) -> (f64, f64) {
        match *self {
            Retention::ClappHornberger {
                b, psi_sat, k_sat, ..
            } => {
                if psi >= psi_sat {
                    (k_sat, 0.0)
                } else {
                    let n = (2.0 * b + 3.0) / b;
                    let k = k_sat * (psi / psi_sat).powf(-n);
                    (k, -n * k / psi)
                }
            }
            Retention::Haverkamp {
                k_sat,
                a,
                gamma,
                unit,
                ..
            } => {
                if psi >= 0.0 {
                    (k_sat, 0.0)
                } else {
                    let x = -psi / unit;
                    let xg = x.powf(gamma);
                    let den = a + xg;
                    let k = k_sat * a / den;
                    let dk_dx = -k_sat * a * gamma * xg / (x * den * den);
                    (k, -dk_dx / unit)
                }
            }
            Retention::Gardner { alpha, k_sat, .. } => {
                if psi >= 0.0 {
                    (k_sat, 0.0)
                } else {
                    let k = k_sat * (alpha * psi).exp();
                    (k, alpha * k)
                }
            }
        }
    }
}

/// Conductivity of a face between two cells.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FaceMean {
    /// (K_a + K_b)/2: second order where K varies smoothly (Celia et al.
    /// 1990).
    Arithmetic,
    /// 2 K_a K_b/(K_a + K_b): the two half cells in series, exact for a
    /// steady flux through two materials; a face next to an impermeable
    /// (e.g. ice-filled) cell passes nothing.
    Harmonic,
}

impl FaceMean {
    /// Face conductivity and its derivatives with K_a and K_b.
    pub fn of(self, ka: f64, kb: f64) -> (f64, f64, f64) {
        match self {
            FaceMean::Arithmetic => (0.5 * (ka + kb), 0.5, 0.5),
            FaceMean::Harmonic => {
                let s = ka + kb;
                if s <= 0.0 {
                    (0.0, 0.0, 0.0)
                } else {
                    let (fa, fb) = (ka / s, kb / s);
                    (2.0 * ka * fb, 2.0 * fb * fb, 2.0 * fa * fa)
                }
            }
        }
    }
}

/// Conductivity of the half cell between the surface, held at head h,
/// and the top cell's centre, at head ψ₁.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SurfaceMean {
    /// The [`FaceMean`] of K(h) and K(ψ₁).
    Face,
    /// The integral (Kirchhoff) mean K̄ = ∫_h^ψ₁ K dψ / (ψ₁ − h), exact
    /// for steady flow through the half cell when gravity is negligible
    /// beside the head gradient (q = −dΦ/dz with Φ = ∫K dψ). It lets a
    /// drying surface pass what the soil just below it can deliver, which
    /// a two-point mean of K(h) ≈ 0 does not; under ice K is the frozen
    /// cell's throughout.
    Integral,
}

/// ∫ f over [a, b] by 8-point Gauss–Legendre on `panels` equal panels.
fn gauss_panels(f: &dyn Fn(f64) -> f64, a: f64, b: f64, panels: usize) -> f64 {
    const X: [f64; 4] = [
        0.183_434_642_495_649_8,
        0.525_532_409_916_329,
        0.796_666_477_413_626_7,
        0.960_289_856_497_536_3,
    ];
    const W: [f64; 4] = [
        0.362_683_783_378_362,
        0.313_706_645_877_887_3,
        0.222_381_034_453_374_5,
        0.101_228_536_290_376_3,
    ];
    let h = (b - a) / panels as f64;
    let mut sum = 0.0;
    for p in 0..panels {
        let mid = a + (p as f64 + 0.5) * h;
        for (x, w) in X.iter().zip(&W) {
            sum += w * (f(mid - 0.5 * h * x) + f(mid + 0.5 * h * x));
        }
    }
    0.5 * h * sum
}

/// Upper boundary of a soil-water column.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum TopBoundary {
    /// Water supplied at the surface at `rate` (m/s of liquid water,
    /// positive into the soil; negative for evaporation). Infiltration is
    /// limited to what the soil takes with the surface at ψ = 0 (the
    /// excess runs off) and evaporation to what it delivers with the
    /// surface at `dry_head` (m, negative).
    Supply {
        /// Supply rate, m/s (positive downward).
        rate: f64,
        /// Surface head that limits evaporation, m.
        dry_head: f64,
    },
    /// Prescribed head at the surface, m.
    Head(f64),
    /// Water standing on the surface to `depth` m, plus `rate` m/s more
    /// arriving (rain; negative for evaporation from the soil once the
    /// pond is gone). The soil takes what it can with the surface at
    /// ψ = `depth` (the pond's weight adds to the suction), up to all that
    /// is available, depth + rate·dt; [`WaterStep::runoff`] is then the
    /// water still standing at the end of the step.
    Pond {
        /// Pond depth at the start of the step, m.
        depth: f64,
        /// Further supply, m/s (positive downward).
        rate: f64,
        /// Surface head that limits evaporation, m.
        dry_head: f64,
    },
}

/// Lower boundary of a soil-water column.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum BottomBoundary {
    /// Unit hydraulic gradient: drainage at the bottom cell's conductivity.
    FreeDrainage,
    /// Prescribed head at the base, m (a water table is ψ = 0).
    Head(f64),
    /// Impermeable base.
    NoFlow,
}

/// What one step of a soil-water column did, all in m of liquid water
/// (volume per area) over the step.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WaterStep {
    /// Water that entered the soil through the surface (negative when it
    /// left, by evaporation).
    pub infiltration: f64,
    /// Supply that could not infiltrate (infiltration-excess runoff).
    pub runoff: f64,
    /// Evaporation demand the soil could not meet.
    pub unmet_demand: f64,
    /// Water that left through the base (negative when it came in).
    pub drainage: f64,
    /// Water taken out by the volumetric sink.
    pub extracted: f64,
}

/// Failure of a soil-water step.
#[derive(Debug, Clone, PartialEq)]
pub enum SoilWaterError {
    /// Newton did not converge even after repeated step halving.
    NoConvergence {
        /// Step length at which it gave up, s.
        dt: f64,
    },
    /// Inconsistent input.
    Invalid(&'static str),
}

impl std::fmt::Display for SoilWaterError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            SoilWaterError::NoConvergence { dt } => {
                write!(f, "Richards solve did not converge (dt = {dt} s)")
            }
            SoilWaterError::Invalid(s) => write!(f, "invalid soil-water input: {s}"),
        }
    }
}

impl std::error::Error for SoilWaterError {}

/// Boundary actually applied in one solve.
#[derive(Debug, Clone, Copy)]
enum Top {
    Flux(f64),
    Head(f64),
}

/// A vertical soil column of finite-volume cells holding liquid water.
#[derive(Debug, Clone, PartialEq)]
pub struct SoilWaterColumn {
    dz: Vec<f64>,
    depth: Vec<f64>,
    soil: Vec<Retention>,
    psi: Vec<f64>,
    /// Liquid head of each cell's pore ice, ψ_T (m); +∞ where the cell
    /// cannot freeze (see [`SoilWaterColumn::set_freezing`]).
    freeze_head: Vec<f64>,
    /// Ice-to-liquid density ratio ρ_i/ρ_w per cell.
    ice_ratio: Vec<f64>,
    /// Water through each face over the last step, m (downward), top
    /// face first.
    face_water: Vec<f64>,
    /// Compressibility of the pore water, Pa⁻¹: above air entry the pores
    /// hold θ_s ρ_w g κ (ψ − ψ_e) more water (specific storage of a rigid
    /// matrix). Isothermal compressibility of water at its melting point
    /// (TEOS-10) by default.
    pub compressibility: f64,
    /// How a face's conductivity is formed from the two cells beside it.
    pub face_mean: FaceMean,
    /// How the surface face's conductivity is formed under a head
    /// condition (ponding or drying limits, prescribed head).
    pub surface_mean: SurfaceMean,
    /// Newton tolerance on the water balance of a cell, m of water per
    /// step.
    pub tolerance: f64,
    /// Maximum Newton iterations per solve.
    pub max_iterations: usize,
    /// Maximum number of times a step may be halved.
    pub max_halvings: u32,
}

impl SoilWaterColumn {
    /// Column of cells (thickness m, soil), top first, all at head `psi`.
    pub fn new(cells: &[(f64, Retention)], psi: f64) -> Result<Self, SoilWaterError> {
        if cells.is_empty() {
            return Err(SoilWaterError::Invalid("no cells"));
        }
        if cells.iter().any(|(dz, _)| !dz.is_finite() || *dz <= 0.0) {
            return Err(SoilWaterError::Invalid("cell thickness must be > 0"));
        }
        let dz: Vec<f64> = cells.iter().map(|c| c.0).collect();
        let mut depth = Vec::with_capacity(dz.len());
        let mut top = 0.0;
        for &h in &dz {
            depth.push(top + 0.5 * h);
            top += h;
        }
        Ok(Self {
            dz,
            depth,
            soil: cells.iter().map(|c| c.1).collect(),
            psi: vec![psi; cells.len()],
            freeze_head: vec![f64::INFINITY; cells.len()],
            ice_ratio: vec![1.0; cells.len()],
            face_water: vec![0.0; cells.len() + 1],
            compressibility: water_compressibility(),
            face_mean: FaceMean::Arithmetic,
            surface_mean: SurfaceMean::Face,
            tolerance: 1e-14,
            max_iterations: 60,
            max_halvings: 12,
        })
    }

    /// Uniform column of `n` cells over `thickness` m.
    pub fn uniform(
        soil: Retention,
        thickness: f64,
        n: usize,
        psi: f64,
    ) -> Result<Self, SoilWaterError> {
        Self::new(&vec![(thickness / n as f64, soil); n], psi)
    }

    /// Cell thicknesses, m.
    pub fn thicknesses(&self) -> &[f64] {
        &self.dz
    }

    /// Cell-centre depths, m.
    pub fn depths(&self) -> &[f64] {
        &self.depth
    }

    /// Matric heads, m.
    pub fn heads(&self) -> &[f64] {
        &self.psi
    }

    /// Sets the matric heads, m.
    pub fn set_heads(&mut self, psi: &[f64]) {
        self.psi.copy_from_slice(psi);
    }

    /// Volumetric liquid water contents.
    pub fn water_contents(&self) -> Vec<f64> {
        (0..self.psi.len())
            .map(|i| self.cell(i, self.psi[i]).liquid)
            .collect()
    }

    /// Volumetric ice contents.
    pub fn ice_contents(&self) -> Vec<f64> {
        (0..self.psi.len())
            .map(|i| {
                let c = self.cell(i, self.psi[i]);
                (c.store - c.liquid) / self.ice_ratio[i]
            })
            .collect()
    }

    /// Water (liquid and ice) per cell as liquid-equivalent volume
    /// fraction Θ_m = θ_w + (ρ_i/ρ_w) θ_i.
    pub fn water_fractions(&self) -> Vec<f64> {
        (0..self.psi.len())
            .map(|i| self.cell(i, self.psi[i]).store)
            .collect()
    }

    /// Water stored in the column (liquid and ice, as liquid), m.
    pub fn storage(&self) -> f64 {
        self.water_fractions()
            .iter()
            .zip(&self.dz)
            .map(|(t, d)| t * d)
            .sum()
    }

    /// Hydraulic functions per cell.
    pub fn soils(&self) -> &[Retention] {
        &self.soil
    }

    /// Water that crossed each face during the last step, m, downward
    /// positive; `n + 1` faces from the surface down.
    pub fn face_water(&self) -> &[f64] {
        &self.face_water
    }

    /// Freezing state for the next steps: `heads[i]` is the liquid head
    /// that pore ice imposes in cell i at its temperature (generalised
    /// Clapeyron, ψ_T = L_f (T − T_m)/(g T_m); +∞ for no ice) and
    /// `ice_ratio[i]` = ρ_i/ρ_w. With ice present the liquid content is
    /// θ(ψ_T), the rest of the water is ice, and the liquid flows under
    /// ψ_T ("freezing = drying", Dall'Amico et al. 2011).
    pub fn set_freezing(&mut self, heads: &[f64], ice_ratio: &[f64]) {
        self.freeze_head.copy_from_slice(heads);
        self.ice_ratio.copy_from_slice(ice_ratio);
    }

    /// Water state of cell `i` at total-water head `x`.
    fn cell(&self, i: usize, x: f64) -> CellWater {
        let soil = &self.soil[i];
        let pt = self.freeze_head[i];
        let pe = soil.air_entry();
        let xe = x.min(pe);
        let (mut tx, mut cx) = soil.theta(x);
        if x >= pe {
            // Specific storage of the saturated pores (from the air-entry
            // head up, so a saturated cell always has some capacity).
            let ss = soil.porosity() * water_weight_and_compressibility().0 * self.compressibility;
            tx += ss * (x - pe);
            cx += ss;
        }
        if pt < xe {
            // Frozen: liquid set by temperature, the rest is ice.
            let (tl, _) = soil.theta(pt);
            let r = self.ice_ratio[i];
            let (k, _) = soil.conductivity(pt);
            CellWater {
                store: tl + r * (tx - tl),
                dstore: r * cx,
                liquid: tl,
                head: pt + (x - xe),
                dhead: if x >= pe { 1.0 } else { 0.0 },
                k,
                dk: 0.0,
            }
        } else {
            let (k, dk) = soil.conductivity(xe);
            CellWater {
                store: tx,
                dstore: cx,
                liquid: tx,
                head: x,
                dhead: 1.0,
                k,
                dk: if x < pe { dk } else { 0.0 },
            }
        }
    }

    /// Integral mean of cell `i`'s conductivity (seen through its ice)
    /// between heads `h` and `a`, and its derivative with `a`.
    fn integral_mean_k(&self, i: usize, h: f64, a: f64) -> (f64, f64) {
        let ka = self.boundary_k(i, a);
        let span = a - h;
        if span.abs() <= 1e-9 * (1.0 + h.abs().max(a.abs())) {
            return (ka, 0.0);
        }
        let (lo, hi) = if span > 0.0 { (h, a) } else { (a, h) };
        let m = self.integral_k(i, lo, hi) / (hi - lo);
        (m, (ka - m) / span)
    }

    /// ∫ K dψ over [lo, hi] for cell `i` (K constant above air entry and
    /// above the freezing head): Gauss–Legendre, on ln|ψ| where ψ < −1 m
    /// (K falls as a power of |ψ| there) and on ψ above.
    fn integral_k(&self, i: usize, lo: f64, hi: f64) -> f64 {
        let cap = self.soil[i].air_entry().min(self.freeze_head[i]);
        let mut total = 0.0;
        if hi > cap {
            total += (hi - lo.max(cap)) * self.boundary_k(i, cap);
        }
        let hi = hi.min(cap);
        if hi <= lo {
            return total;
        }
        let k = |psi: f64| self.boundary_k(i, psi);
        let split = -1.0f64;
        if hi > split {
            let a = lo.max(split);
            total += gauss_panels(&k, a, hi, 8);
        }
        if lo < split {
            let (s0, s1) = ((-hi.min(split)).ln(), (-lo).ln());
            let panels = (((s1 - s0) / 0.5).ceil() as usize).max(1);
            total += gauss_panels(&|s: f64| k(-s.exp()) * s.exp(), s0, s1, panels);
        }
        total
    }

    /// Conductivity at the far side of a boundary face held at head `h`,
    /// seen through cell `i`'s ice.
    fn boundary_k(&self, i: usize, h: f64) -> f64 {
        let pe = self.soil[i].air_entry();
        self.soil[i]
            .conductivity(h.min(pe).min(self.freeze_head[i]))
            .0
    }

    /// Advances the column by `dt` s. `sink` is a volumetric sink per cell
    /// (s⁻¹), or empty for none.
    pub fn step(
        &mut self,
        dt: f64,
        top: TopBoundary,
        bottom: BottomBoundary,
        sink: &[f64],
    ) -> Result<WaterStep, SoilWaterError> {
        if !sink.is_empty() && sink.len() != self.psi.len() {
            return Err(SoilWaterError::Invalid("sink length"));
        }
        if !dt.is_finite() || dt <= 0.0 {
            return Err(SoilWaterError::Invalid("dt must be > 0"));
        }
        if let TopBoundary::Pond { depth, .. } = top {
            if depth.is_nan() || depth < 0.0 {
                return Err(SoilWaterError::Invalid("pond depth must be >= 0"));
            }
        }
        self.face_water.iter_mut().for_each(|w| *w = 0.0);
        let saved = self.face_water.clone();
        let out = self.advance(dt, top, bottom, sink, 0);
        if out.is_err() {
            self.face_water = saved;
        }
        out
    }

    fn advance(
        &mut self,
        dt: f64,
        top: TopBoundary,
        bottom: BottomBoundary,
        sink: &[f64],
        depth: u32,
    ) -> Result<WaterStep, SoilWaterError> {
        match self.step_once(dt, top, bottom, sink) {
            Some(out) => Ok(out),
            None if depth < self.max_halvings => {
                let saved = self.psi.clone();
                let saved_faces = self.face_water.clone();
                let a = self.advance(0.5 * dt, top, bottom, sink, depth + 1);
                // What still stands on a pond after the first half is the
                // pond of the second.
                let second = |a: &WaterStep| match top {
                    TopBoundary::Pond { rate, dry_head, .. } => TopBoundary::Pond {
                        depth: a.runoff,
                        rate,
                        dry_head,
                    },
                    other => other,
                };
                let b = a.and_then(|a| {
                    self.advance(0.5 * dt, second(&a), bottom, sink, depth + 1)
                        .map(|b| (a, b))
                });
                let pond = matches!(top, TopBoundary::Pond { .. });
                match b {
                    Ok((a, b)) => Ok(WaterStep {
                        infiltration: a.infiltration + b.infiltration,
                        runoff: if pond { b.runoff } else { a.runoff + b.runoff },
                        unmet_demand: a.unmet_demand + b.unmet_demand,
                        drainage: a.drainage + b.drainage,
                        extracted: a.extracted + b.extracted,
                    }),
                    Err(e) => {
                        self.psi = saved;
                        self.face_water = saved_faces;
                        Err(e)
                    }
                }
            }
            None => Err(SoilWaterError::NoConvergence { dt }),
        }
    }

    /// One backward-Euler step, choosing the top condition; None if Newton
    /// fails (state unchanged).
    fn step_once(
        &mut self,
        dt: f64,
        top: TopBoundary,
        bottom: BottomBoundary,
        sink: &[f64],
    ) -> Option<WaterStep> {
        let (top_used, runoff, unmet) = match top {
            TopBoundary::Head(h) => (Top::Head(h), 0.0, 0.0),
            TopBoundary::Supply { .. } | TopBoundary::Pond { .. } => {
                let (rate, pond, dry_head) = match top {
                    TopBoundary::Pond {
                        depth,
                        rate,
                        dry_head,
                    } => (rate + depth / dt, depth, dry_head),
                    TopBoundary::Supply { rate, dry_head } => (rate, 0.0, dry_head),
                    TopBoundary::Head(_) => unreachable!(),
                };
                // Limiting head: ponding for supply, dry surface for demand.
                let limit = if rate > 0.0 { pond } else { dry_head };
                if rate == 0.0 {
                    (Top::Flux(0.0), 0.0, 0.0)
                } else {
                    let (psi, q, _) = self.solve(dt, Top::Head(limit), bottom, sink)?;
                    let capacity_exceeded = if rate > 0.0 { rate > q } else { rate < q };
                    if capacity_exceeded {
                        // The limit holds: keep that solution.
                        let excess = (rate - q) * dt;
                        let (runoff, unmet) = if rate > 0.0 {
                            (excess, 0.0)
                        } else {
                            (0.0, -excess)
                        };
                        return Some(self.commit(dt, psi, q, bottom, sink, runoff, unmet));
                    }
                    (Top::Flux(rate), 0.0, 0.0)
                }
            }
        };
        let (psi, q, _) = self.solve(dt, top_used, bottom, sink)?;
        Some(self.commit(dt, psi, q, bottom, sink, runoff, unmet))
    }

    #[allow(clippy::too_many_arguments)]
    fn commit(
        &mut self,
        dt: f64,
        psi: Vec<f64>,
        q_top: f64,
        bottom: BottomBoundary,
        sink: &[f64],
        runoff: f64,
        unmet: f64,
    ) -> WaterStep {
        self.psi = psi;
        let q_bot = self.bottom_flux(bottom).0;
        let n = self.psi.len();
        self.face_water[0] += q_top * dt;
        for i in 0..n - 1 {
            let (a, b) = (self.cell(i, self.psi[i]), self.cell(i + 1, self.psi[i + 1]));
            let gap = self.depth[i + 1] - self.depth[i];
            self.face_water[i + 1] +=
                dt * self.face_mean.of(a.k, b.k).0 * (1.0 - (b.head - a.head) / gap);
        }
        self.face_water[n] += q_bot * dt;
        let extracted = if sink.is_empty() {
            0.0
        } else {
            dt * sink.iter().zip(&self.dz).map(|(s, d)| s * d).sum::<f64>()
        };
        WaterStep {
            infiltration: q_top * dt,
            runoff,
            unmet_demand: unmet,
            drainage: q_bot * dt,
            extracted,
        }
    }

    /// Downward flux through the base and its derivative with respect to
    /// the bottom cell's head.
    fn bottom_flux(&self, bottom: BottomBoundary) -> (f64, f64) {
        let n = self.psi.len() - 1;
        self.bottom_flux_at(bottom, self.psi[n])
    }

    fn bottom_flux_at(&self, bottom: BottomBoundary, psi: f64) -> (f64, f64) {
        let n = self.psi.len() - 1;
        let c = self.cell(n, psi);
        match bottom {
            BottomBoundary::NoFlow => (0.0, 0.0),
            BottomBoundary::FreeDrainage => (c.k, c.dk),
            BottomBoundary::Head(hb) => {
                let kb = self.boundary_k(n, hb);
                let (kf, w, _) = self.face_mean.of(c.k, kb);
                let half = 0.5 * self.dz[n];
                let g = 1.0 - (hb - c.head) / half;
                (kf * g, w * c.dk * g + kf * c.dhead / half)
            }
        }
    }

    /// Residual (m/s per cell, positive = excess of storage over net
    /// inflow) and tridiagonal Jacobian at heads `psi`; also the surface
    /// flux.
    #[allow(clippy::too_many_arguments)]
    fn assemble(
        &self,
        psi: &[f64],
        old: &[f64],
        dt: f64,
        top: Top,
        bottom: BottomBoundary,
        sink: &[f64],
        a: &mut Assembly,
    ) {
        let n = psi.len();
        let props: Vec<CellWater> = (0..n).map(|i| self.cell(i, psi[i])).collect();
        for i in 0..n {
            let c = props[i];
            let s = sink.get(i).copied().unwrap_or(0.0);
            a.res[i] = self.dz[i] * (c.store - old[i]) / dt + self.dz[i] * s;
            a.di[i] = self.dz[i] * c.dstore / dt;
            a.lo[i] = 0.0;
            a.up[i] = 0.0;
        }
        // Interior faces: q = K_f (1 − (ψ_{i+1} − ψ_i)/Δ), downward.
        for i in 0..n - 1 {
            let (ca, cb) = (props[i], props[i + 1]);
            let (kf, wa, wb) = self.face_mean.of(ca.k, cb.k);
            let gap = self.depth[i + 1] - self.depth[i];
            let g = 1.0 - (cb.head - ca.head) / gap;
            let q = kf * g;
            let dq_da = wa * ca.dk * g + kf * ca.dhead / gap;
            let dq_db = wb * cb.dk * g - kf * cb.dhead / gap;
            // Out of cell i, into cell i+1.
            a.res[i] += q;
            a.di[i] += dq_da;
            a.up[i] += dq_db;
            a.res[i + 1] -= q;
            a.di[i + 1] -= dq_db;
            a.lo[i + 1] -= dq_da;
        }
        let (q_top, dq_top) = match top {
            Top::Flux(r) => (r, 0.0),
            Top::Head(h) => {
                let c = props[0];
                let half = 0.5 * self.dz[0];
                let g = 1.0 - (c.head - h) / half;
                match self.surface_mean {
                    SurfaceMean::Face => {
                        let (kf, w, _) = self.face_mean.of(c.k, self.boundary_k(0, h));
                        (kf * g, w * c.dk * g - kf * c.dhead / half)
                    }
                    SurfaceMean::Integral => {
                        let (km, dkm) = self.integral_mean_k(0, h, c.head);
                        (km * g, dkm * c.dhead * g - km * c.dhead / half)
                    }
                }
            }
        };
        a.res[0] -= q_top;
        a.di[0] -= dq_top;
        let (q_bot, dq_bot) = self.bottom_flux_at(bottom, psi[n - 1]);
        a.res[n - 1] += q_bot;
        a.di[n - 1] += dq_bot;
        a.q_top = q_top;
        a.norm = a.res.iter().map(|r| (r * dt).abs()).fold(0.0, f64::max);
    }

    /// Newton solve of the implicit step, with backtracking on the largest
    /// cell imbalance (the hydraulic functions have kinks at air entry and
    /// at the freezing head, where a full Newton step can cycle). Returns
    /// the new heads, the downward flux through the surface and the
    /// iteration count.
    fn solve(
        &self,
        dt: f64,
        top: Top,
        bottom: BottomBoundary,
        sink: &[f64],
    ) -> Option<(Vec<f64>, f64, usize)> {
        let n = self.psi.len();
        let old: Vec<f64> = (0..n).map(|i| self.cell(i, self.psi[i]).store).collect();
        let mut psi = self.psi.clone();
        let mut a = Assembly::new(n);
        let mut trial = Assembly::new(n);
        self.assemble(&psi, &old, dt, top, bottom, sink, &mut a);
        let mut polished = false;
        for iter in 0..self.max_iterations {
            if !a.norm.is_finite() {
                return None;
            }
            if a.norm <= self.tolerance {
                // One more Newton update past the tolerance takes the
                // balance down to round-off.
                if polished || a.norm == 0.0 {
                    return Some((psi, a.q_top, iter));
                }
                polished = true;
            }
            // A cell that neither stores nor passes water has an empty
            // row: it can only balance with no net inflow, and its head is
            // then left as it is.
            for i in 0..n {
                if a.di[i] == 0.0 && a.lo[i] == 0.0 && a.up[i] == 0.0 {
                    if a.res[i] != 0.0 {
                        return None;
                    }
                    a.di[i] = 1.0;
                }
            }
            let delta = thomas(&a.lo, &a.di, &a.up, &a.res)?;
            if delta.iter().any(|d| !d.is_finite()) {
                return None;
            }
            let mut lambda = 1.0;
            let mut next = psi.clone();
            for _ in 0..30 {
                for i in 0..n {
                    next[i] = psi[i] - lambda * delta[i];
                }
                self.assemble(&next, &old, dt, top, bottom, sink, &mut trial);
                if trial.norm <= a.norm || trial.norm <= self.tolerance {
                    break;
                }
                lambda *= 0.5;
            }
            let moved = next
                .iter()
                .zip(&psi)
                .fold(0.0f64, |m, (x, y)| m.max((x - y).abs() / (1.0 + y.abs())));
            psi.copy_from_slice(&next);
            std::mem::swap(&mut a, &mut trial);
            if moved < 1e-15 && a.norm <= 1e3 * self.tolerance {
                // Update at round-off: accept if the balance is tight.
                return Some((psi, a.q_top, iter));
            }
        }
        None
    }
}

/// Residual and Jacobian of one Newton iterate.
#[derive(Debug, Clone)]
struct Assembly {
    res: Vec<f64>,
    lo: Vec<f64>,
    di: Vec<f64>,
    up: Vec<f64>,
    q_top: f64,
    norm: f64,
}

impl Assembly {
    fn new(n: usize) -> Self {
        Self {
            res: vec![0.0; n],
            lo: vec![0.0; n],
            di: vec![0.0; n],
            up: vec![0.0; n],
            q_top: 0.0,
            norm: f64::INFINITY,
        }
    }
}

/// Water state of one cell at a given total-water head.
#[derive(Debug, Clone, Copy)]
struct CellWater {
    /// Liquid-equivalent water fraction Θ_m and dΘ_m/dx.
    store: f64,
    dstore: f64,
    /// Liquid water fraction θ_w.
    liquid: f64,
    /// Head driving the liquid, ψ_l, and dψ_l/dx.
    head: f64,
    dhead: f64,
    /// Liquid conductivity and dK/dx.
    k: f64,
    dk: f64,
}

/// Tridiagonal solve; None on a zero pivot.
fn thomas(lo: &[f64], di: &[f64], up: &[f64], rhs: &[f64]) -> Option<Vec<f64>> {
    let n = di.len();
    let mut c = vec![0.0; n];
    let mut d = vec![0.0; n];
    let mut m = di[0];
    if m == 0.0 {
        return None;
    }
    c[0] = up[0] / m;
    d[0] = rhs[0] / m;
    for i in 1..n {
        m = di[i] - lo[i] * c[i - 1];
        if m == 0.0 || !m.is_finite() {
            return None;
        }
        c[i] = up[i] / m;
        d[i] = (rhs[i] - lo[i] * d[i - 1]) / m;
    }
    for i in (0..n - 1).rev() {
        d[i] -= c[i] * d[i + 1];
    }
    Some(d)
}
