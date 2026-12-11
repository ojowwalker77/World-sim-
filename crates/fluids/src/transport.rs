//! Molecular transport properties: dynamic viscosity μ(T) and thermal
//! conductivity k(T).
//!
//! Kernel units: T in K, μ in Pa s, k in W m⁻¹ K⁻¹, c_p in J kg⁻¹ K⁻¹.

use worldsim_units::prelude::*;

/// Viscosity and heat conductivity of a Newtonian, Fourier-conducting fluid.
pub trait Transport: Sync {
    /// Dynamic shear viscosity μ(T), Pa s.
    fn viscosity(&self, t: f64) -> f64;
    /// Thermal conductivity k(T), W m⁻¹ K⁻¹, given c_p at that state.
    fn conductivity(&self, t: f64, cp: f64) -> f64;
}

/// Temperature-independent viscosity with a constant Prandtl number
/// Pr = μ c_p / k.
///
/// This is the exact assumption of several analytic Navier–Stokes solutions
/// (Taylor–Green decay, Becker's shock profile), so it is the transport
/// model of the verification suite. Real gases are better described by
/// [`Sutherland`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ConstantTransport {
    mu: f64,
    prandtl: f64,
}

impl ConstantTransport {
    /// Constant μ and Prandtl number.
    pub fn new(viscosity: DynamicViscosity, prandtl: f64) -> Self {
        assert!(viscosity.value >= 0.0 && prandtl > 0.0);
        Self {
            mu: viscosity.value,
            prandtl,
        }
    }
}

impl Transport for ConstantTransport {
    fn viscosity(&self, _t: f64) -> f64 {
        self.mu
    }
    fn conductivity(&self, _t: f64, cp: f64) -> f64 {
        self.mu * cp / self.prandtl
    }
}

/// Sutherland's law μ(T) = μ_ref (T/T_ref)^{3/2} (T_ref + S)/(T + S), with a
/// constant Prandtl number for k.
///
/// Sutherland, "The viscosity of gases and molecular force", *Phil. Mag.*
/// S5, 36, 507–531 (1893), doi:10.1080/14786449308620508. Parameters must be
/// taken from a fit for the gas in question, for example White, *Viscous
/// Fluid Flow*, 3rd ed., McGraw-Hill (2006), Table 1-2, together with the
/// temperature range of that fit.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Sutherland {
    mu_ref: f64,
    t_ref: f64,
    s: f64,
    prandtl: f64,
}

impl Sutherland {
    /// Sutherland's law with reference viscosity μ_ref at T_ref, Sutherland
    /// temperature S, and Prandtl number.
    pub fn new(
        mu_ref: DynamicViscosity,
        t_ref: ThermodynamicTemperature,
        s: TemperatureInterval,
        prandtl: f64,
    ) -> Self {
        assert!(mu_ref.value > 0.0 && t_ref.value > 0.0 && s.value >= 0.0 && prandtl > 0.0);
        Self {
            mu_ref: mu_ref.value,
            t_ref: t_ref.value,
            s: s.value,
            prandtl,
        }
    }
}

impl Transport for Sutherland {
    fn viscosity(&self, t: f64) -> f64 {
        self.mu_ref * (t / self.t_ref).powf(1.5) * (self.t_ref + self.s) / (t + self.s)
    }
    fn conductivity(&self, t: f64, cp: f64) -> f64 {
        self.viscosity(t) * cp / self.prandtl
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use worldsim_units::si::{
        dynamic_viscosity::pascal_second, temperature_interval, thermodynamic_temperature::kelvin,
    };

    #[test]
    fn sutherland_reproduces_reference_and_limits() {
        let law = Sutherland::new(
            DynamicViscosity::new::<pascal_second>(2.0e-5),
            ThermodynamicTemperature::new::<kelvin>(300.0),
            TemperatureInterval::new::<temperature_interval::kelvin>(100.0),
            0.7,
        );
        assert!((law.viscosity(300.0) - 2.0e-5).abs() < 1e-18);
        // For T ≫ S, μ ∝ √T (hard-sphere kinetic theory limit).
        let r = law.viscosity(4.0e6) / law.viscosity(1.0e6);
        assert!((r - 2.0).abs() < 1e-3);
        assert!((law.conductivity(300.0, 1000.0) - 2.0e-5 * 1000.0 / 0.7).abs() < 1e-15);
    }
}
