//! Closed, adiabatic, homogeneous ideal-gas reactors (the "0-D" combustion
//! model used to compute ignition delays).
//!
//! Governing equations (e.g. Kee, Coltrin & Glarborg, *Chemically Reacting
//! Flow*, Wiley (2003), §9.2; Turns, *An Introduction to Combustion*, 3rd
//! ed. (2012), ch. 6), state (T, Y₁ … Y_K):
//!
//! ```text
//! dYₖ/dt = ω̇ₖ Wₖ / ρ
//! constant pressure: dT/dt = −Σₖ Hₖ ω̇ₖ / (ρ c_p),   ρ = p W̄/(RT)
//! constant volume:   dT/dt = −Σₖ Uₖ ω̇ₖ / (ρ c_v),   ρ fixed
//! ```
//!
//! with ω̇ₖ from [`crate::kinetics`], Hₖ = H°ₖ(T) and Uₖ = Hₖ − RT the molar
//! enthalpy and internal energy (ideal gas), c_p = Σ Yₖ c°ₚ,ₖ/Wₖ and
//! c_v = c_p − R/W̄. These conserve every element exactly, and enthalpy
//! (constant p) or internal energy (constant V). The system is stiff, so it
//! is integrated with the Rosenbrock method [`worldsim_integrate::Rodas4`].

use crate::ideal_gas::GasState;
use crate::mechanism::Mechanism;
use crate::thermo::gas_constant;
use worldsim_integrate::{
    IntegrationError, OdeSystem, Rodas4, RosenbrockStats, StiffOdeSystem, Tolerance,
};
use worldsim_units::si::{
    mass_density::kilogram_per_cubic_meter, pressure::pascal, thermodynamic_temperature::kelvin,
};

/// What the reactor holds fixed besides adiabaticity and mass.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Constraint {
    /// Fixed pressure, Pa.
    Pressure(f64),
    /// Fixed density, kg m⁻³ (rigid, closed vessel).
    Density(f64),
}

/// A homogeneous adiabatic reactor; its ODE state is [T, Y₁ … Y_K].
#[derive(Debug, Clone)]
pub struct Reactor<'a> {
    /// The reaction mechanism.
    pub mechanism: &'a Mechanism,
    /// Fixed pressure or fixed density.
    pub constraint: Constraint,
}

impl<'a> Reactor<'a> {
    /// Constant-pressure reactor at the pressure of `gas`.
    pub fn constant_pressure(mechanism: &'a Mechanism, gas: &GasState) -> Self {
        Self {
            mechanism,
            constraint: Constraint::Pressure(gas.pressure.get::<pascal>()),
        }
    }

    /// Constant-volume reactor at the density of `gas`.
    pub fn constant_volume(mechanism: &'a Mechanism, gas: &GasState) -> Self {
        Self {
            mechanism,
            constraint: Constraint::Density(
                gas.density(mechanism).get::<kilogram_per_cubic_meter>(),
            ),
        }
    }

    /// ODE state [T, Y…] of a gas state.
    pub fn state(&self, gas: &GasState) -> Vec<f64> {
        let mut y = vec![gas.temperature.get::<kelvin>()];
        y.extend(self.mechanism.x_to_y(&gas.mole_fractions));
        y
    }

    /// Density ρ (kg m⁻³) and pressure p (Pa) of an ODE state.
    pub fn density_pressure(&self, y: &[f64]) -> (f64, f64) {
        let t = y[0];
        let w = self.mechanism.mean_molar_mass_y(&y[1..]);
        match self.constraint {
            Constraint::Pressure(p) => (p * w / (gas_constant() * t), p),
            Constraint::Density(rho) => (rho, rho * gas_constant() * t / w),
        }
    }
}

impl OdeSystem for Reactor<'_> {
    fn dim(&self) -> usize {
        self.mechanism.n_species() + 1
    }

    fn rhs(&self, _t: f64, y: &[f64], dydt: &mut [f64]) {
        let m = self.mechanism;
        let temp = y[0];
        let mass_fr = &y[1..];
        let (rho, _) = self.density_pressure(y);
        let conc: Vec<f64> = mass_fr
            .iter()
            .zip(&m.species)
            .map(|(yk, s)| rho * yk / s.molar_mass)
            .collect();
        let (dt, dy) = dydt.split_at_mut(1);
        m.net_production_rates(temp, &conc, dy);
        let r = gas_constant();
        let cp = m.cp_mass(temp, mass_fr);
        let mut heat = 0.0;
        for (k, s) in m.species.iter().enumerate() {
            let h = s.thermo.h_rt(temp) * r * temp;
            let e = match self.constraint {
                Constraint::Pressure(_) => h,
                Constraint::Density(_) => h - r * temp,
            };
            heat += e * dy[k];
            dy[k] *= s.molar_mass / rho;
        }
        let c = match self.constraint {
            Constraint::Pressure(_) => cp,
            Constraint::Density(_) => cp - r / m.mean_molar_mass_y(mass_fr),
        };
        dt[0] = -heat / (rho * c);
    }
}

impl StiffOdeSystem for Reactor<'_> {
    fn is_autonomous(&self) -> bool {
        true
    }
}

/// Result of an ignition computation.
#[derive(Debug, Clone, PartialEq)]
pub struct Ignition {
    /// Ignition delay: first time T reaches T₀ + ΔT, s (None if it never
    /// does within the run).
    pub delay: Option<f64>,
    /// ODE state [T, Y…] at the end of the run.
    pub final_state: Vec<f64>,
    /// Integrator work.
    pub stats: RosenbrockStats,
}

/// Integrates the reactor from `gas` for `duration` seconds and returns
/// the first time at which T = T₀ + `delta_t` (K), located by cubic
/// Hermite interpolation of T between accepted steps (using dT/dt at both
/// ends, so the interpolation error is O(h⁴)).
pub fn ignition_delay(
    reactor: &Reactor<'_>,
    gas: &GasState,
    delta_t: f64,
    duration: f64,
    tol: Tolerance,
) -> Result<Ignition, IntegrationError> {
    let mut y = reactor.state(gas);
    let target = y[0] + delta_t;
    let n = y.len();
    let mut prev: Option<(f64, f64, f64)> = None;
    let mut found: Option<f64> = None;
    let mut f = vec![0.0; n];
    let stats = Rodas4::new().integrate_observed(
        reactor,
        0.0,
        &mut y,
        duration,
        tol,
        None,
        |t, state| {
            if found.is_some() {
                return;
            }
            reactor.rhs(t, state, &mut f);
            let cur = (t, state[0], f[0]);
            if let Some(p) = prev {
                if p.1 < target && cur.1 >= target {
                    found = Some(hermite_crossing(p, cur, target));
                }
            }
            prev = Some(cur);
        },
    )?;
    Ok(Ignition {
        delay: found,
        final_state: y,
        stats,
    })
}

/// Time in [t₀, t₁] where the cubic Hermite interpolant through
/// (t₀, T₀, T′₀), (t₁, T₁, T′₁) equals `target`, by bisection.
fn hermite_crossing(a: (f64, f64, f64), b: (f64, f64, f64), target: f64) -> f64 {
    let h = b.0 - a.0;
    let value = |s: f64| {
        let s2 = s * s;
        let s3 = s2 * s;
        (2.0 * s3 - 3.0 * s2 + 1.0) * a.1
            + (s3 - 2.0 * s2 + s) * h * a.2
            + (-2.0 * s3 + 3.0 * s2) * b.1
            + (s3 - s2) * h * b.2
    };
    let (mut lo, mut hi) = (0.0, 1.0);
    for _ in 0..100 {
        let mid = 0.5 * (lo + hi);
        if value(mid) < target {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    a.0 + 0.5 * (lo + hi) * h
}

#[cfg(test)]
mod tests {
    use super::hermite_crossing;

    #[test]
    fn hermite_crossing_is_exact_for_cubics() {
        // T(t) = t³ on [1, 2]: T′ = 3t²; crossing of 5 at t = 5^(1/3).
        let t = hermite_crossing((1.0, 1.0, 3.0), (2.0, 8.0, 12.0), 5.0);
        assert!((t - 5f64.cbrt()).abs() < 1e-14);
    }
}
