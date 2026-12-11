//! Heat conduction driving thermal stress: transient conduction in a solid
//! feeding its thermoelastic stress field.
//!
//! ## Model
//!
//! Fully coupled linear thermoelasticity (Duhamel–Neumann) is
//!
//! ```text
//! ∇·σ = ρ ü,                σ = C:ε − (3λ+2μ) α ΔT I
//! ρ c ∂T/∂t = ∇·(k∇T) − (3λ+2μ) α T₀ ∂(tr ε)/∂t
//! ```
//!
//! Two terms are dropped here, each with a check that it is negligible:
//!
//! - the strain-rate heating term in the energy equation, whose size
//!   relative to conduction is the thermoelastic coupling parameter
//!   δ = (3λ+2μ)² α² T₀ / ((λ+2μ) ρ c) = E α² T₀ (1+ν) / ((1−2ν)(1−ν) ρ c)
//!   ([`coupling_parameter`]; ~1e-3 for rocks and metals);
//! - inertia, when the thermal time scale L²/κ is much longer than the
//!   elastic transit time L/c_P ([`inertia_ratio`]).
//!
//! What remains is *uncoupled quasi-static thermoelasticity*: solve the
//! heat equation, then at any time solve the static elastic problem with
//! the current temperature change ΔT = T − T_ref as load. The coupling is
//! one-way and exact in time (no splitting error): the stress at t uses
//! the temperature at t.
//!
//! Sources: B. A. Boley, J. H. Weiner, *Theory of Thermal Stresses*, Wiley
//! (1960), ch. 1–2 (equations, coupling parameter, quasi-static and
//! uncoupled approximations); S. P. Timoshenko, J. N. Goodier, *Theory of
//! Elasticity*, 3rd ed., McGraw-Hill (1970), ch. 13.
//!
//! The solvers are `worldsim-solids`' finite elements
//! ([`HeatProblem`](worldsim_solids::fem::HeatProblem) with its θ-method
//! [`Transient`], and [`ElasticProblem`]), used unchanged.

use worldsim_solids::fem::skyline::NotPositiveDefinite;
use worldsim_solids::fem::{ElasticProblem, ElasticSolution, Transient};

/// Thermoelastic coupling parameter δ = E α² T₀ (1+ν) / ((1−2ν)(1−ν) ρ c)
/// (dimensionless): the ratio of strain-rate heating to conduction. The
/// uncoupled theory is valid when δ ≪ 1.
///
/// Units: E in Pa, α in K⁻¹, T₀ in K, ρ in kg m⁻³, c in J kg⁻¹ K⁻¹.
pub fn coupling_parameter(
    young: f64,
    poisson: f64,
    expansion: f64,
    temperature: f64,
    density: f64,
    specific_heat: f64,
) -> f64 {
    young * expansion * expansion * temperature * (1.0 + poisson)
        / ((1.0 - 2.0 * poisson) * (1.0 - poisson) * density * specific_heat)
}

/// Ratio of the elastic transit time L/c_P to the thermal time L²/κ,
/// i.e. κ/(L c_P), with c_P = √((λ+2μ)/ρ) the P-wave speed. Inertia is
/// negligible (quasi-static) when it is ≪ 1.
pub fn inertia_ratio(length: f64, diffusivity: f64, young: f64, poisson: f64, density: f64) -> f64 {
    let m = young * (1.0 - poisson) / ((1.0 + poisson) * (1.0 - 2.0 * poisson));
    let cp = (m / density).sqrt();
    diffusivity / (length * cp)
}

/// A conducting solid whose thermal stress is evaluated from its current
/// temperature: transient heat conduction feeding quasi-static
/// thermoelasticity on the same mesh.
pub struct ThermalStress<'m> {
    heat: Transient,
    elastic: ElasticProblem<'m>,
    reference: Vec<f64>,
}

impl<'m> ThermalStress<'m> {
    /// `heat`: the transient conduction integrator; `elastic`: the elastic
    /// problem with its supports and loads; `reference`: the stress-free
    /// nodal temperatures, K.
    pub fn new(heat: Transient, elastic: ElasticProblem<'m>, reference: Vec<f64>) -> Self {
        assert_eq!(heat.temperature().len(), reference.len());
        Self {
            heat,
            elastic,
            reference,
        }
    }

    /// Advances the conduction by `steps` time steps.
    pub fn advance(&mut self, steps: usize) {
        for _ in 0..steps {
            self.heat.step();
        }
    }

    /// Elapsed time of the conduction, s.
    pub fn time(&self) -> f64 {
        self.heat.time()
    }

    /// Current nodal temperatures, K.
    pub fn temperature(&self) -> &[f64] {
        self.heat.temperature()
    }

    /// Solves the elastic problem under the current temperature change.
    pub fn stress(&mut self) -> Result<ElasticSolution, NotPositiveDefinite> {
        let dt = self
            .heat
            .temperature()
            .iter()
            .zip(&self.reference)
            .map(|(t, r)| t - r)
            .collect();
        self.elastic.set_temperature_change(dt);
        self.elastic.solve()
    }
}
