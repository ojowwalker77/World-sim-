//! One-dimensional heat conduction by finite volumes, written as a coupling
//! participant.
//!
//! Fourier's law q = −k ∂T/∂x and energy conservation give
//! ρ c_p ∂T/∂t = ∂/∂x (k ∂T/∂x) (Carslaw & Jaeger, *Conduction of Heat in
//! Solids*, 2nd ed., OUP 1959, §1.6). Cells i = 0 … n−1 have heat capacity
//! per unit area Cᵢ = ρᵢ c_{p,i} Δxᵢ (J m⁻² K⁻¹); neighbouring cells exchange
//! heat through face conductances G (W m⁻² K⁻¹), which are the reciprocal
//! of the two half-cell resistances in series, Δxᵢ/(2kᵢ) + Δx_{i+1}/(2k_{i+1}).
//! Time stepping is the θ-method (θ = ½ Crank–Nicolson, second order;
//! θ = 1 backward Euler, first order and L-stable).
//!
//! Every boundary reports the heat that crossed it during the step,
//! computed from the same θ-weighted flux the update used, so for every
//! step and every θ:
//!
//! ```text
//! Σ Cᵢ (Tᵢⁿ⁺¹ − Tᵢⁿ) = heat_in(left) + heat_in(right)      (to round-off)
//! ```
//!
//! That identity is what lets [`crate::interface`] couple two bodies
//! without creating or destroying energy.

use worldsim_units::prelude::*;
use worldsim_units::si::{
    mass_density::kilogram_per_cubic_meter, specific_heat_capacity::joule_per_kilogram_kelvin,
    thermal_conductivity::watt_per_meter_kelvin,
};

/// Constant thermal properties of a conducting medium (kernel SI units).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ConductionMaterial {
    /// Thermal conductivity k, W m⁻¹ K⁻¹.
    pub conductivity: f64,
    /// Density ρ, kg m⁻³.
    pub density: f64,
    /// Specific isobaric heat capacity c_p, J kg⁻¹ K⁻¹.
    pub specific_heat: f64,
}

impl ConductionMaterial {
    /// From typed quantities.
    pub fn new(
        conductivity: ThermalConductivity,
        density: MassDensity,
        specific_heat: SpecificHeatCapacity,
    ) -> Self {
        Self {
            conductivity: conductivity.get::<watt_per_meter_kelvin>(),
            density: density.get::<kilogram_per_cubic_meter>(),
            specific_heat: specific_heat.get::<joule_per_kilogram_kelvin>(),
        }
    }

    /// Thermal diffusivity κ = k/(ρ c_p), m² s⁻¹.
    pub fn diffusivity(&self) -> f64 {
        self.conductivity / (self.density * self.specific_heat)
    }

    /// Thermal effusivity e = √(k ρ c_p), J m⁻² K⁻¹ s⁻½. Two bodies brought
    /// into contact meet at the effusivity-weighted mean temperature.
    pub fn effusivity(&self) -> f64 {
        (self.conductivity * self.density * self.specific_heat).sqrt()
    }

    /// Volumetric heat capacity ρ c_p, J m⁻³ K⁻¹.
    pub fn volumetric_heat_capacity(&self) -> f64 {
        self.density * self.specific_heat
    }
}

/// What holds at one end of the line during a step.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum StepBoundary {
    /// No heat crosses.
    Insulated,
    /// Prescribed boundary temperature (K) at the start and the end of the
    /// step; the θ-method weights the two.
    Temperature {
        /// Boundary temperature at tⁿ, K.
        start: f64,
        /// Boundary temperature at tⁿ⁺¹, K.
        end: f64,
    },
    /// Prescribed inward heat flux, W m⁻², as its mean over the step.
    Flux(f64),
}

/// Heat that crossed one boundary during a step.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BoundaryExchange {
    /// Heat that entered through this boundary during the step, J m⁻².
    pub heat: f64,
    /// Inward flux at the end of the step, W m⁻² (for a prescribed flux,
    /// the prescribed mean).
    pub end_flux: f64,
}

/// A line of finite-volume cells: capacities and face conductances.
#[derive(Debug, Clone, PartialEq)]
pub struct ConductionLine {
    /// Cᵢ, J m⁻² K⁻¹.
    capacity: Vec<f64>,
    /// Interior face conductances G_{i+½}, i = 0 … n−2, W m⁻² K⁻¹.
    faces: Vec<f64>,
    /// Conductance from the first cell's centre to the left boundary.
    left: f64,
    /// Conductance from the last cell's centre to the right boundary.
    right: f64,
}

impl ConductionLine {
    /// Uniform cells of `material` filling `length` (m).
    pub fn uniform(material: ConductionMaterial, length: f64, cells: usize) -> Self {
        assert!(cells >= 1 && length > 0.0);
        let dx = length / cells as f64;
        let g_half = 2.0 * material.conductivity / dx;
        Self {
            capacity: vec![material.volumetric_heat_capacity() * dx; cells],
            faces: vec![material.conductivity / dx; cells - 1],
            left: g_half,
            right: g_half,
        }
    }

    /// Joins two lines end to end (`self` on the left) with perfect
    /// thermal contact: the joining face's conductance is the two
    /// half-cell resistances in series.
    pub fn join(&self, other: &ConductionLine) -> ConductionLine {
        let mut capacity = self.capacity.clone();
        capacity.extend_from_slice(&other.capacity);
        let mut faces = self.faces.clone();
        faces.push(1.0 / (1.0 / self.right + 1.0 / other.left));
        faces.extend_from_slice(&other.faces);
        ConductionLine {
            capacity,
            faces,
            left: self.left,
            right: other.right,
        }
    }

    /// Number of cells.
    pub fn len(&self) -> usize {
        self.capacity.len()
    }

    /// Always false: a line has at least one cell.
    pub fn is_empty(&self) -> bool {
        self.capacity.is_empty()
    }

    /// Half-cell conductance to the left boundary, W m⁻² K⁻¹.
    pub fn left_conductance(&self) -> f64 {
        self.left
    }

    /// Half-cell conductance to the right boundary, W m⁻² K⁻¹.
    pub fn right_conductance(&self) -> f64 {
        self.right
    }

    /// Heat content Σ Cᵢ Tᵢ, J m⁻² (relative to T = 0 K at constant c_p).
    pub fn heat_content(&self, t: &[f64]) -> f64 {
        self.capacity.iter().zip(t).map(|(c, t)| c * t).sum()
    }

    /// Net conductive heating rate of each cell, W m⁻², with the given
    /// boundary temperatures or fluxes at one time level.
    fn rate(&self, t: &[f64], left: Option<f64>, right: Option<f64>, out: &mut [f64]) {
        let n = t.len();
        out.iter_mut().for_each(|r| *r = 0.0);
        for i in 0..n - 1 {
            let q = self.faces[i] * (t[i] - t[i + 1]);
            out[i] -= q;
            out[i + 1] += q;
        }
        if let Some(tb) = left {
            out[0] += self.left * (tb - t[0]);
        }
        if let Some(tb) = right {
            out[n - 1] += self.right * (tb - t[n - 1]);
        }
    }

    /// One θ-method step of length `dt` from temperatures `t`. Returns the
    /// new temperatures and the heat exchanged at each end.
    pub fn step(
        &self,
        t: &[f64],
        dt: f64,
        theta: f64,
        left: StepBoundary,
        right: StepBoundary,
    ) -> (Vec<f64>, BoundaryExchange, BoundaryExchange) {
        assert!(
            (0.5..=1.0).contains(&theta),
            "θ must be in [½, 1] for unconditional stability"
        );
        let n = self.len();
        assert_eq!(t.len(), n);
        let dirichlet = |b: StepBoundary| match b {
            StepBoundary::Temperature { start, end } => (Some(start), Some(end)),
            _ => (None, None),
        };
        let (l0, l1) = dirichlet(left);
        let (r0, r1) = dirichlet(right);

        let mut explicit = vec![0.0; n];
        self.rate(t, l0, r0, &mut explicit);

        // Tridiagonal system  a_i T_{i-1} + b_i T_i + c_i T_{i+1} = d_i.
        let mut a = vec![0.0; n];
        let mut b = vec![0.0; n];
        let mut c = vec![0.0; n];
        let mut d = vec![0.0; n];
        for i in 0..n {
            b[i] = self.capacity[i] / dt;
            d[i] = self.capacity[i] / dt * t[i] + (1.0 - theta) * explicit[i];
        }
        for i in 0..n - 1 {
            let g = theta * self.faces[i];
            b[i] += g;
            b[i + 1] += g;
            c[i] = -g;
            a[i + 1] = -g;
        }
        if let Some(tb) = l1 {
            b[0] += theta * self.left;
            d[0] += theta * self.left * tb;
        }
        if let Some(tb) = r1 {
            b[n - 1] += theta * self.right;
            d[n - 1] += theta * self.right * tb;
        }
        if let StepBoundary::Flux(q) = left {
            d[0] += q;
        }
        if let StepBoundary::Flux(q) = right {
            d[n - 1] += q;
        }
        let new = thomas(&a, &b, &c, d);

        let exchange = |bnd: StepBoundary, g: f64, t_old: f64, t_new: f64| match bnd {
            StepBoundary::Insulated => BoundaryExchange {
                heat: 0.0,
                end_flux: 0.0,
            },
            StepBoundary::Flux(q) => BoundaryExchange {
                heat: q * dt,
                end_flux: q,
            },
            StepBoundary::Temperature { start, end } => {
                let q0 = g * (start - t_old);
                let q1 = g * (end - t_new);
                BoundaryExchange {
                    heat: dt * (theta * q1 + (1.0 - theta) * q0),
                    end_flux: q1,
                }
            }
        };
        let el = exchange(left, self.left, t[0], new[0]);
        let er = exchange(right, self.right, t[n - 1], new[n - 1]);
        (new, el, er)
    }
}

/// Thomas algorithm for a diagonally dominant tridiagonal system.
fn thomas(a: &[f64], b: &[f64], c: &[f64], mut d: Vec<f64>) -> Vec<f64> {
    let n = d.len();
    let mut cp = vec![0.0; n];
    let mut beta = b[0];
    cp[0] = c[0] / beta;
    d[0] /= beta;
    for i in 1..n {
        beta = b[i] - a[i] * cp[i - 1];
        cp[i] = c[i] / beta;
        d[i] = (d[i] - a[i] * d[i - 1]) / beta;
    }
    for i in (0..n - 1).rev() {
        d[i] -= cp[i] * d[i + 1];
    }
    d
}

/// A uniform slab of one material: the conduction participant used by the
/// coupling tests and by [`crate::interface`].
#[derive(Debug, Clone, PartialEq)]
pub struct Slab {
    material: ConductionMaterial,
    length: f64,
    line: ConductionLine,
    t: Vec<f64>,
}

impl Slab {
    /// A slab of `length` (m) in `cells` uniform cells, with initial
    /// cell temperatures from `t0(x)` (x from the slab's left face, m).
    pub fn new(
        material: ConductionMaterial,
        length: f64,
        cells: usize,
        t0: impl Fn(f64) -> f64,
    ) -> Self {
        let line = ConductionLine::uniform(material, length, cells);
        let dx = length / cells as f64;
        let t = (0..cells).map(|i| t0((i as f64 + 0.5) * dx)).collect();
        Self {
            material,
            length,
            line,
            t,
        }
    }

    /// The material.
    pub fn material(&self) -> ConductionMaterial {
        self.material
    }

    /// The discretisation.
    pub fn line(&self) -> &ConductionLine {
        &self.line
    }

    /// Cell width, m.
    pub fn dx(&self) -> f64 {
        self.length / self.t.len() as f64
    }

    /// Slab thickness, m.
    pub fn length(&self) -> f64 {
        self.length
    }

    /// Cell-centre positions from the left face, m.
    pub fn centres(&self) -> Vec<f64> {
        let dx = self.dx();
        (0..self.t.len()).map(|i| (i as f64 + 0.5) * dx).collect()
    }

    /// Cell temperatures, K.
    pub fn temperatures(&self) -> &[f64] {
        &self.t
    }

    /// Replaces the cell temperatures.
    pub fn set_temperatures(&mut self, t: Vec<f64>) {
        assert_eq!(t.len(), self.t.len());
        self.t = t;
    }

    /// Heat content Σ ρ c_p T Δx, J m⁻².
    pub fn heat_content(&self) -> f64 {
        self.line.heat_content(&self.t)
    }

    /// Computes one step without changing the slab.
    pub fn trial(
        &self,
        dt: f64,
        theta: f64,
        left: StepBoundary,
        right: StepBoundary,
    ) -> (Vec<f64>, BoundaryExchange, BoundaryExchange) {
        self.line.step(&self.t, dt, theta, left, right)
    }

    /// Advances one step and returns the heat exchanged at each end.
    pub fn step(
        &mut self,
        dt: f64,
        theta: f64,
        left: StepBoundary,
        right: StepBoundary,
    ) -> (BoundaryExchange, BoundaryExchange) {
        let (t, l, r) = self.trial(dt, theta, left, right);
        self.t = t;
        (l, r)
    }

    /// Temperature of the left face implied by the first cell and an inward
    /// flux q there: T_face = T₀ + q Δx/(2k).
    pub fn left_face_temperature(&self, inward_flux: f64) -> f64 {
        self.t[0] + inward_flux / self.line.left
    }

    /// Temperature of the right face implied by the last cell and an inward
    /// flux q there.
    pub fn right_face_temperature(&self, inward_flux: f64) -> f64 {
        self.t[self.t.len() - 1] + inward_flux / self.line.right
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // Arbitrary values: these tests check discrete identities, not data.
    const MEDIUM: ConductionMaterial = ConductionMaterial {
        conductivity: 3.0,
        density: 2650.0,
        specific_heat: 800.0,
    };

    #[test]
    fn steady_dirichlet_is_linear() {
        let mut s = Slab::new(MEDIUM, 1.0, 10, |_| 300.0);
        let bc_l = StepBoundary::Temperature {
            start: 400.0,
            end: 400.0,
        };
        let bc_r = StepBoundary::Temperature {
            start: 300.0,
            end: 300.0,
        };
        for _ in 0..200 {
            s.step(1e7, 1.0, bc_l, bc_r);
        }
        for (x, t) in s.centres().iter().zip(s.temperatures()) {
            assert!((t - (400.0 - 100.0 * x)).abs() < 1e-9, "{x} {t}");
        }
        let (l, r) = s.step(1e7, 1.0, bc_l, bc_r);
        // q = k ΔT / L = 300 W m⁻² in at the left, out at the right.
        assert!((l.end_flux - 300.0).abs() < 1e-9);
        assert!((r.end_flux + 300.0).abs() < 1e-9);
    }

    #[test]
    fn exact_energy_accounting_every_step() {
        for theta in [0.5, 0.75, 1.0] {
            let mut s = Slab::new(MEDIUM, 0.3, 17, |x| 280.0 + 40.0 * (7.0 * x).sin());
            for k in 0..100 {
                let e0 = s.heat_content();
                let tk = k as f64;
                let (l, r) = s.step(
                    500.0,
                    theta,
                    StepBoundary::Temperature {
                        start: 350.0 + tk,
                        end: 351.0 + tk,
                    },
                    StepBoundary::Flux(-120.0),
                );
                let de = s.heat_content() - e0;
                assert!(
                    (de - l.heat - r.heat).abs() <= 1e-12 * e0,
                    "θ={theta}: ΔE {de} vs in {}",
                    l.heat + r.heat
                );
            }
        }
    }
}
