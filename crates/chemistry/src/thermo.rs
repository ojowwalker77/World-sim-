//! Ideal-gas standard-state thermochemistry from NASA 7-coefficient
//! polynomials.
//!
//! Functional form: B. J. McBride, S. Gordon & M. A. Reno, *Coefficients
//! for Calculating Thermodynamic and Transport Properties of Individual
//! Species*, NASA TM-4513 (1993), eqs. (1)–(3); also S. Gordon &
//! B. J. McBride, NASA RP-1311 (1994), and the CHEMKIN-II manual (R. J. Kee,
//! F. M. Rupley & J. A. Miller, Sandia report SAND89-8009, 1989), eqs.
//! (19)–(21). On each of two temperature intervals,
//!
//! ```text
//! c°ₚ/R  = a₁ + a₂T + a₃T² + a₄T³ + a₅T⁴
//! H°/RT  = a₁ + a₂T/2 + a₃T²/3 + a₄T³/4 + a₅T⁴/5 + a₆/T
//! S°/R   = a₁ ln T + a₂T + a₃T²/2 + a₄T³/3 + a₅T⁴/4 + a₇
//! G°/RT  = H°/RT − S°/R
//! ```
//!
//! with T in kelvin. H° includes the standard enthalpy of formation (the
//! reference state is the elements in their standard states at 298.15 K),
//! so enthalpy differences between species are heats of reaction. The
//! standard state is the ideal gas at the reference pressure p° of the data
//! set, which the polynomial itself does not record: see
//! [`crate::Mechanism::reference_pressure`].

use worldsim_units::prelude::{MolarEnergy, MolarHeatCapacity, ThermodynamicTemperature};
use worldsim_units::si::molar_energy::joule_per_mole;
use worldsim_units::si::molar_heat_capacity::joule_per_kelvin_mole;
use worldsim_units::si::thermodynamic_temperature::kelvin;

/// One standard atmosphere, 101 325 Pa (exact, CODATA 2022): the reference
/// pressure that CHEMKIN-II assumes for its thermodynamic data (CHEMKIN-II
/// manual, eq. (52)).
pub fn standard_atmosphere() -> f64 {
    worldsim_constants::get("standard atmosphere")
        .expect("CODATA entry")
        .value
}

/// The IUPAC standard-state pressure, 1 bar = 100 000 Pa (exact, CODATA
/// 2022), used by NIST-JANAF (since 1982) and most modern thermochemical
/// tables.
pub fn standard_state_pressure() -> f64 {
    worldsim_constants::get("standard-state pressure")
        .expect("CODATA entry")
        .value
}

/// Molar gas constant R = N_A k (exact), J mol⁻¹ K⁻¹.
pub fn gas_constant() -> f64 {
    worldsim_constants::exact::molar_gas_constant()
}

/// What happens outside the fitted temperature range.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OutOfRange {
    /// T < T_min.
    Below,
    /// T > T_max.
    Above,
}

/// A NASA 7-coefficient polynomial on two temperature intervals.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Nasa7 {
    /// Lowest temperature of the fit, K.
    pub t_min: f64,
    /// Temperature joining the two intervals, K.
    pub t_mid: f64,
    /// Highest temperature of the fit, K.
    pub t_max: f64,
    /// Coefficients a₁..a₇ for t_min ≤ T ≤ t_mid.
    pub low: [f64; 7],
    /// Coefficients a₁..a₇ for t_mid < T ≤ t_max.
    pub high: [f64; 7],
}

impl Nasa7 {
    fn coeffs(&self, t: f64) -> &[f64; 7] {
        if t <= self.t_mid {
            &self.low
        } else {
            &self.high
        }
    }

    /// Checks that T lies in the fitted range.
    pub fn check_range(&self, t: f64) -> Result<(), OutOfRange> {
        if t < self.t_min {
            Err(OutOfRange::Below)
        } else if t > self.t_max {
            Err(OutOfRange::Above)
        } else {
            Ok(())
        }
    }

    /// c°ₚ/R at T (K). Evaluates the polynomial even outside the fitted
    /// range; callers that care use [`Nasa7::check_range`].
    pub fn cp_r(&self, t: f64) -> f64 {
        let a = self.coeffs(t);
        a[0] + t * (a[1] + t * (a[2] + t * (a[3] + t * a[4])))
    }

    /// H°/(RT) at T (K).
    pub fn h_rt(&self, t: f64) -> f64 {
        let a = self.coeffs(t);
        a[0] + t * (a[1] / 2.0 + t * (a[2] / 3.0 + t * (a[3] / 4.0 + t * a[4] / 5.0))) + a[5] / t
    }

    /// S°/R at T (K).
    pub fn s_r(&self, t: f64) -> f64 {
        let a = self.coeffs(t);
        a[0] * t.ln() + t * (a[1] + t * (a[2] / 2.0 + t * (a[3] / 3.0 + t * a[4] / 4.0))) + a[6]
    }

    /// G°/(RT) = H°/(RT) − S°/R at T (K).
    pub fn g_rt(&self, t: f64) -> f64 {
        self.h_rt(t) - self.s_r(t)
    }

    /// Standard molar heat capacity c°ₚ.
    pub fn cp(&self, t: ThermodynamicTemperature) -> MolarHeatCapacity {
        let t = t.get::<kelvin>();
        MolarHeatCapacity::new::<joule_per_kelvin_mole>(self.cp_r(t) * gas_constant())
    }

    /// Standard molar enthalpy H° (including the enthalpy of formation).
    pub fn enthalpy(&self, t: ThermodynamicTemperature) -> MolarEnergy {
        let t = t.get::<kelvin>();
        MolarEnergy::new::<joule_per_mole>(self.h_rt(t) * gas_constant() * t)
    }

    /// Standard molar entropy S° at the reference pressure.
    pub fn entropy(&self, t: ThermodynamicTemperature) -> MolarHeatCapacity {
        let t = t.get::<kelvin>();
        MolarHeatCapacity::new::<joule_per_kelvin_mole>(self.s_r(t) * gas_constant())
    }

    /// Standard molar Gibbs energy G° = H° − T S°.
    pub fn gibbs(&self, t: ThermodynamicTemperature) -> MolarEnergy {
        let t = t.get::<kelvin>();
        MolarEnergy::new::<joule_per_mole>(self.g_rt(t) * gas_constant() * t)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A polynomial whose coefficients are chosen so the integrals can be
    /// checked by hand: c_p/R = 3.5 (diatomic rigid rotor), a₆ = a₇ = 0.
    fn constant_cp() -> Nasa7 {
        let c = [3.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0];
        Nasa7 {
            t_min: 200.0,
            t_mid: 1000.0,
            t_max: 3500.0,
            low: c,
            high: c,
        }
    }

    #[test]
    fn constant_heat_capacity_integrates_exactly() {
        let p = constant_cp();
        for t in [300.0, 1500.0] {
            assert_eq!(p.cp_r(t), 3.5);
            assert!((p.h_rt(t) - 3.5).abs() < 1e-15);
            assert!((p.s_r(t) - 3.5 * f64::ln(t)).abs() < 1e-13);
        }
    }

    #[test]
    fn enthalpy_and_entropy_are_consistent_with_heat_capacity() {
        // dH/dT = c_p and dS/dT = c_p / T, checked by central differences on
        // a polynomial with all coefficients non-zero.
        let low = [3.0, 1e-3, -2e-6, 1.5e-9, -4e-13, -1000.0, 4.0];
        let p = Nasa7 {
            t_min: 200.0,
            t_mid: 1000.0,
            t_max: 3500.0,
            low,
            high: low,
        };
        for t in [300.0, 700.0, 1800.0] {
            let d = 1e-3;
            let dh = ((p.h_rt(t + d) * (t + d)) - (p.h_rt(t - d) * (t - d))) / (2.0 * d);
            let ds = (p.s_r(t + d) - p.s_r(t - d)) / (2.0 * d);
            assert!((dh - p.cp_r(t)).abs() < 1e-8, "dH/dT at {t}");
            assert!((ds - p.cp_r(t) / t).abs() < 1e-10, "dS/dT at {t}");
        }
    }

    #[test]
    fn range_check() {
        let p = constant_cp();
        assert_eq!(p.check_range(100.0), Err(OutOfRange::Below));
        assert_eq!(p.check_range(4000.0), Err(OutOfRange::Above));
        assert!(p.check_range(298.15).is_ok());
    }
}
