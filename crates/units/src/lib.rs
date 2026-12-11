//! SI quantities with compile-time dimensional analysis.
//!
//! Every physical value stored or passed around in world-sim is a typed
//! quantity from this crate, never a bare `f64`. The types come from
//! [`uom`], which encodes the seven SI base dimensions (length, mass, time,
//! electric current, thermodynamic temperature, amount of substance,
//! luminous intensity) in the type system, so dimension errors are compile
//! errors and the checks cost nothing at run time.
//!
//! Values are stored internally in coherent SI base units (metre, kilogram,
//! second, ampere, kelvin, mole, candela) as defined in the BIPM SI Brochure,
//! 9th edition (2019).
//!
//! ```
//! use worldsim_units::prelude::*;
//! use worldsim_units::si::{length::meter, time::second, velocity::meter_per_second};
//!
//! let d = Length::new::<meter>(100.0);
//! let t = Time::new::<second>(9.58);
//! let v: Velocity = d / t;
//! assert!((v.get::<meter_per_second>() - 10.438_413_361_169_102).abs() < 1e-12);
//! ```
//!
//! Adding quantities of different dimensions does not compile:
//!
//! ```compile_fail
//! use worldsim_units::prelude::*;
//! use worldsim_units::si::{length::meter, time::second};
//!
//! let nonsense = Length::new::<meter>(1.0) + Time::new::<second>(1.0);
//! ```
//!
//! Nor does assigning a result to the wrong dimension:
//!
//! ```compile_fail
//! use worldsim_units::prelude::*;
//! use worldsim_units::si::{length::meter, time::second};
//!
//! let wrong: Velocity = Length::new::<meter>(1.0) * Time::new::<second>(1.0);
//! ```

/// Unit modules (`si::length::meter`, `si::energy::joule`, ...) from `uom`.
pub use uom::si;

/// `f64` quantity types (`Length`, `Mass`, `Energy`, ...) in SI storage units.
pub mod prelude {
    pub use uom::si::f64::*;
}

/// Quantity types for which `uom` has no named alias, built from base
/// dimensions. Exponents are, in order: length, mass, time, electric current,
/// thermodynamic temperature, amount of substance, luminous intensity.
pub mod derived {
    use uom::si::{Quantity, ISQ, SI};
    use uom::typenum::{N1, N2, N3, N4, P1, P2, P3, Z0};

    /// Quantity with the given base-dimension exponents, stored as `f64` SI.
    pub type Q<L, M, T, I, Th, N, J> = Quantity<ISQ<L, M, T, I, Th, N, J>, SI<f64>, f64>;

    /// Power per area per temperature⁴, W m⁻² K⁻⁴ (Stefan–Boltzmann constant).
    pub type StefanBoltzmannCoefficient = Q<Z0, P1, N3, Z0, N4, Z0, Z0>;
    /// Gravitational parameter GM, m³ s⁻² (known far more precisely than G or M).
    pub type GravitationalParameter = Q<P3, Z0, N2, Z0, Z0, Z0, Z0>;
    /// m³ kg⁻¹ s⁻² (Newtonian constant of gravitation).
    pub type GravitationalCoefficient = Q<P3, N1, N2, Z0, Z0, Z0, Z0>;
    /// Electric charge per amount of substance, C mol⁻¹ (Faraday constant).
    pub type MolarCharge = Q<Z0, Z0, P1, P1, Z0, N1, Z0>;
    /// Force per length, N m⁻¹ = kg s⁻² (spring constant, stiffness).
    pub type Stiffness = Q<Z0, P1, N2, Z0, Z0, Z0, Z0>;
    /// Reciprocal amount of substance, mol⁻¹ (Avogadro constant).
    pub type PerAmount = Q<Z0, Z0, Z0, Z0, Z0, N1, Z0>;
    /// Temperature per pressure, K Pa⁻¹ = K m s² kg⁻¹ (Joule–Thomson coefficient).
    pub type JouleThomsonCoefficient = Q<P1, N1, P2, Z0, P1, Z0, Z0>;
    /// Pressure per temperature, Pa K⁻¹ = kg m⁻¹ s⁻² K⁻¹ ((∂p/∂T)_v).
    pub type PressureCoefficient = Q<N1, P1, N2, Z0, N1, Z0, Z0>;
    /// Reciprocal length times reciprocal time, m⁻¹ s⁻¹ (Rossby parameter
    /// β = df/dy).
    pub type RossbyParameter = Q<N1, Z0, N1, Z0, Z0, Z0, Z0>;
}

#[cfg(test)]
mod tests {
    use super::prelude::*;
    use super::si::{energy::joule, length::meter, mass::kilogram, time::second};

    #[test]
    fn kinetic_energy_has_dimension_of_energy() {
        let m = Mass::new::<kilogram>(2.0);
        let v = Length::new::<meter>(3.0) / Time::new::<second>(1.0);
        let e: Energy = 0.5 * m * v * v;
        assert_eq!(e.get::<joule>(), 9.0);
    }

    #[test]
    fn boltzmann_times_temperature_is_energy() {
        use super::si::{heat_capacity::joule_per_kelvin, temperature_interval};
        let k = HeatCapacity::new::<joule_per_kelvin>(2.0);
        let dt = TemperatureInterval::new::<temperature_interval::kelvin>(150.0);
        let e: Energy = k * dt;
        assert_eq!(e.get::<joule>(), 300.0);
    }
}
