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
//! Soil hydraulic functions: Clapp & Hornberger (1978) power laws from
//! [`crate::soil::Hydraulics`], Haverkamp et al. (1977) rational fits and
//! Gardner (1958) exponential conductivity.
//! Model card: `docs/models/soil-water.md`.

use crate::soil::Hydraulics;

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
#[derive(Debug, Clone)]
pub struct SoilWaterColumn {
    dz: Vec<f64>,
    depth: Vec<f64>,
    soil: Vec<Retention>,
    psi: Vec<f64>,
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
            tolerance: 1e-14,
            max_iterations: 40,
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

    /// Volumetric water contents.
    pub fn water_contents(&self) -> Vec<f64> {
        self.soil
            .iter()
            .zip(&self.psi)
            .map(|(s, &p)| s.theta(p).0)
            .collect()
    }

    /// Water stored in the column, m (volume per area).
    pub fn storage(&self) -> f64 {
        self.water_contents()
            .iter()
            .zip(&self.dz)
            .map(|(t, d)| t * d)
            .sum()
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
        self.advance(dt, top, bottom, sink, 0)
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
                let a = self.advance(0.5 * dt, top, bottom, sink, depth + 1);
                let b = a.and_then(|a| {
                    self.advance(0.5 * dt, top, bottom, sink, depth + 1)
                        .map(|b| (a, b))
                });
                match b {
                    Ok((a, b)) => Ok(WaterStep {
                        infiltration: a.infiltration + b.infiltration,
                        runoff: a.runoff + b.runoff,
                        unmet_demand: a.unmet_demand + b.unmet_demand,
                        drainage: a.drainage + b.drainage,
                        extracted: a.extracted + b.extracted,
                    }),
                    Err(e) => {
                        self.psi = saved;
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
            TopBoundary::Supply { rate, dry_head } => {
                // Limiting head: ponding for supply, dry surface for demand.
                let limit = if rate > 0.0 { 0.0 } else { dry_head };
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
        match bottom {
            BottomBoundary::NoFlow => (0.0, 0.0),
            BottomBoundary::FreeDrainage => self.soil[n].conductivity(psi),
            BottomBoundary::Head(hb) => {
                let (k, dk) = self.soil[n].conductivity(psi);
                let (kb, _) = self.soil[n].conductivity(hb);
                let kf = 0.5 * (k + kb);
                let half = 0.5 * self.dz[n];
                let g = 1.0 - (hb - psi) / half;
                (kf * g, 0.5 * dk * g + kf / half)
            }
        }
    }

    /// Newton solve of the implicit step. Returns the new heads, the
    /// downward flux through the surface and the iteration count.
    fn solve(
        &self,
        dt: f64,
        top: Top,
        bottom: BottomBoundary,
        sink: &[f64],
    ) -> Option<(Vec<f64>, f64, usize)> {
        let n = self.psi.len();
        let old: Vec<f64> = self
            .soil
            .iter()
            .zip(&self.psi)
            .map(|(s, &p)| s.theta(p).0)
            .collect();
        let mut psi = self.psi.clone();
        let mut res = vec![0.0; n];
        let (mut lo, mut di, mut up) = (vec![0.0; n], vec![0.0; n], vec![0.0; n]);
        let mut polished = false;
        for iter in 0..self.max_iterations {
            // Cell properties.
            let props: Vec<_> = (0..n)
                .map(|i| {
                    (
                        self.soil[i].theta(psi[i]),
                        self.soil[i].conductivity(psi[i]),
                    )
                })
                .collect();
            for i in 0..n {
                let ((th, c), _) = props[i];
                let s = sink.get(i).copied().unwrap_or(0.0);
                res[i] = self.dz[i] * (th - old[i]) / dt + self.dz[i] * s;
                di[i] = self.dz[i] * c / dt;
                lo[i] = 0.0;
                up[i] = 0.0;
            }
            // Interior faces: q = K_f (1 − (ψ_{i+1} − ψ_i)/Δ), downward.
            for i in 0..n - 1 {
                let (_, (ka, dka)) = props[i];
                let (_, (kb, dkb)) = props[i + 1];
                let kf = 0.5 * (ka + kb);
                let gap = self.depth[i + 1] - self.depth[i];
                let g = 1.0 - (psi[i + 1] - psi[i]) / gap;
                let q = kf * g;
                let dq_da = 0.5 * dka * g + kf / gap;
                let dq_db = 0.5 * dkb * g - kf / gap;
                // Out of cell i, into cell i+1.
                res[i] += q;
                di[i] += dq_da;
                up[i] += dq_db;
                res[i + 1] -= q;
                di[i + 1] -= dq_db;
                lo[i + 1] -= dq_da;
            }
            // Surface.
            let (q_top, dq_top) = match top {
                Top::Flux(r) => (r, 0.0),
                Top::Head(h) => {
                    let (_, (k0, dk0)) = props[0];
                    let (kh, _) = self.soil[0].conductivity(h);
                    let kf = 0.5 * (k0 + kh);
                    let half = 0.5 * self.dz[0];
                    let g = 1.0 - (psi[0] - h) / half;
                    (kf * g, 0.5 * dk0 * g - kf / half)
                }
            };
            res[0] -= q_top;
            di[0] -= dq_top;
            // Base.
            let (q_bot, dq_bot) = self.bottom_flux_at(bottom, psi[n - 1]);
            res[n - 1] += q_bot;
            di[n - 1] += dq_bot;

            let norm = res.iter().map(|r| (r * dt).abs()).fold(0.0, f64::max);
            if !norm.is_finite() {
                return None;
            }
            if norm <= self.tolerance && iter > 0 {
                // One more Newton update past the tolerance takes the
                // balance down to round-off.
                if polished {
                    return Some((psi, q_top, iter));
                }
                polished = true;
            }
            let delta = thomas(&lo, &di, &up, &res)?;
            let mut biggest: f64 = 0.0;
            for i in 0..n {
                let d = delta[i];
                biggest = biggest.max(d.abs() / (1.0 + psi[i].abs()));
                psi[i] -= d;
            }
            if !biggest.is_finite() {
                return None;
            }
            if biggest < 1e-15 {
                // Update at round-off: accept if the balance is tight.
                if norm <= 1e3 * self.tolerance {
                    let q = q_top_at(self, top, &psi);
                    return Some((psi, q, iter));
                }
            }
        }
        None
    }
}

/// Surface flux for given heads (used when Newton stops on a round-off
/// update).
fn q_top_at(col: &SoilWaterColumn, top: Top, psi: &[f64]) -> f64 {
    match top {
        Top::Flux(r) => r,
        Top::Head(h) => {
            let (k0, _) = col.soil[0].conductivity(psi[0]);
            let (kh, _) = col.soil[0].conductivity(h);
            0.5 * (k0 + kh) * (1.0 - (psi[0] - h) / (0.5 * col.dz[0]))
        }
    }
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
