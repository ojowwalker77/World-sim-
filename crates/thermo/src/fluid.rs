//! A pure fluid described by a Helmholtz fundamental equation of state, and
//! every equilibrium property derived from it.
//!
//! Property relations are Table 3 of Wagner & Pruß (2002) and IAPWS R6-95
//! (2018); they hold for any equation of the form φ = φ° + φʳ. Phase
//! equilibrium uses the Maxwell criterion (equal T, p and Gibbs energy in
//! both phases) solved with the Newton scheme of Akasaka, *J. Thermal Sci.
//! Tech.* 3, 442 (2008).
//!
//! The private kernels work in coherent SI `f64` (K, kg m⁻³, Pa, J kg⁻¹,
//! J kg⁻¹ K⁻¹); the public API takes and returns `worldsim-units` quantities.

use crate::helmholtz::{residual, Derivs, IdealPart, ResidualTerm};
use core::fmt;
use worldsim_units::derived::JouleThomsonCoefficient;
use worldsim_units::prelude::*;
use worldsim_units::si::{
    available_energy::joule_per_kilogram, compressibility_coefficient::per_pascal,
    mass_density::kilogram_per_cubic_meter, molar_mass::kilogram_per_mole, pressure::pascal,
    specific_heat_capacity::joule_per_kilogram_kelvin, specific_volume::cubic_meter_per_kilogram,
    temperature_coefficient::per_kelvin, thermodynamic_temperature::kelvin,
    velocity::meter_per_second,
};

/// Where an equation of state is valid, as stated by its source.
#[derive(Debug, Clone, Copy)]
pub struct Validity {
    /// Lowest temperature of the validated range, K.
    pub t_min: f64,
    /// Highest temperature of the validated range, K.
    pub t_max: f64,
    /// Highest pressure of the validated range, Pa.
    pub p_max: f64,
    /// Highest temperature to which the source says extrapolation is reasonable, K.
    pub t_max_extrapolated: f64,
    /// Highest pressure to which the source says extrapolation is reasonable, Pa.
    pub p_max_extrapolated: f64,
}

/// Whether a state lies in the validated range or in the range of
/// reasonable extrapolation stated by the source.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Region {
    /// Inside the range the formulation was fitted and validated in.
    Validated,
    /// Outside it, but inside the range where the source says the equation
    /// extrapolates reasonably. Uncertainty is larger and unquantified.
    Extrapolated,
}

/// Errors from state construction and phase-equilibrium solvers.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ThermoError {
    /// The requested state is outside the range the model covers, even by
    /// extrapolation. Values in K and Pa.
    OutsideValidity {
        /// Temperature, K.
        temperature: f64,
        /// Pressure, Pa (NaN when not given).
        pressure: f64,
    },
    /// Saturation exists only between the triple and critical temperatures.
    NotOnSaturationCurve {
        /// Temperature, K.
        temperature: f64,
    },
    /// The pressure equals the saturation pressure to rounding: the phase
    /// cannot be decided from (T, p) alone.
    AmbiguousPhase,
    /// An iterative solver did not converge.
    NoConvergence(&'static str),
    /// The equilibrium state contains ice (or lies below the triple point
    /// where only ice and vapour coexist); a fluid-only query cannot
    /// represent it. Use [`crate::phase`].
    SolidPhase,
    /// The stable phase is a high-pressure ice (II, III, V, VI, VII, …) for
    /// which IAPWS provides melting curves but no property formulation.
    UnsupportedIcePhase,
    /// A non-physical input (non-positive temperature, density or pressure,
    /// quality outside [0, 1]).
    InvalidInput(&'static str),
}

impl fmt::Display for ThermoError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            ThermoError::OutsideValidity {
                temperature,
                pressure,
            } => write!(
                f,
                "state T = {temperature} K, p = {pressure} Pa is outside the model's range"
            ),
            ThermoError::NotOnSaturationCurve { temperature } => write!(
                f,
                "no vapour-liquid saturation at T = {temperature} K (outside triple..critical)"
            ),
            ThermoError::AmbiguousPhase => write!(f, "p equals p_sat(T): phase is ambiguous"),
            ThermoError::NoConvergence(what) => write!(f, "{what} did not converge"),
            ThermoError::SolidPhase => write!(f, "the equilibrium state contains ice"),
            ThermoError::UnsupportedIcePhase => {
                write!(f, "high-pressure ice: no property formulation available")
            }
            ThermoError::InvalidInput(what) => write!(f, "invalid input: {what}"),
        }
    }
}

impl std::error::Error for ThermoError {}

/// A pure fluid with a Helmholtz fundamental equation of state.
#[derive(Debug, Clone, Copy)]
pub struct HelmholtzFluid {
    /// Fluid and formulation name.
    pub name: &'static str,
    /// Specific gas constant R used by the formulation, J kg⁻¹ K⁻¹. This is
    /// a parameter of the fitted equation, not necessarily R_m/M with the
    /// current CODATA molar gas constant (see the model card).
    pub specific_gas_constant: f64,
    /// Molar mass, kg mol⁻¹.
    pub molar_mass: f64,
    /// Reducing temperature T_r, K (τ = T_r/T).
    pub reducing_temperature: f64,
    /// Reducing density ρ_r, kg m⁻³ (δ = ρ/ρ_r).
    pub reducing_density: f64,
    /// Critical temperature, K.
    pub critical_temperature: f64,
    /// Critical density, kg m⁻³.
    pub critical_density: f64,
    /// Critical pressure, Pa.
    pub critical_pressure: f64,
    /// Triple-point temperature, K.
    pub triple_point_temperature: f64,
    /// Ideal-gas part φ°.
    pub ideal: IdealPart,
    /// Residual part φʳ.
    pub residual: &'static [ResidualTerm],
    /// Stated range of validity.
    pub validity: Validity,
    /// Starting values (ρ′, ρ″) in kg m⁻³ for the saturation solver at
    /// temperature T (K), from the source's auxiliary equations.
    pub saturation_guess: fn(f64) -> (f64, f64),
    /// Starting value of p_sat(T) in Pa, from the auxiliary equations.
    pub saturation_pressure_guess: fn(f64) -> f64,
}

/// An equilibrium single-phase state (T, ρ) with φ evaluated there.
#[derive(Debug, Clone, Copy)]
pub struct State<'f> {
    fluid: &'f HelmholtzFluid,
    t: f64,
    rho: f64,
    tau: f64,
    delta: f64,
    ideal: Derivs,
    res: Derivs,
}

impl HelmholtzFluid {
    /// Evaluates the equation at temperature T and density ρ.
    ///
    /// This is the fundamental equation itself: no range check and no phase
    /// split. Inside the two-phase dome it returns the homogeneous
    /// (metastable or unstable) state; use [`HelmholtzFluid::equilibrium`]
    /// to get the stable equilibrium instead.
    pub fn state(&self, temperature: ThermodynamicTemperature, density: MassDensity) -> State<'_> {
        self.state_si(
            temperature.get::<kelvin>(),
            density.get::<kilogram_per_cubic_meter>(),
        )
    }

    pub(crate) fn state_si(&self, t: f64, rho: f64) -> State<'_> {
        let tau = self.reducing_temperature / t;
        let delta = rho / self.reducing_density;
        State {
            fluid: self,
            t,
            rho,
            tau,
            delta,
            ideal: self.ideal.eval(delta, tau),
            res: residual(self.residual, delta, tau),
        }
    }

    /// Classifies (T, p) against the stated validity range.
    pub fn region(
        &self,
        temperature: ThermodynamicTemperature,
        pressure: Pressure,
    ) -> Result<Region, ThermoError> {
        self.region_si(temperature.get::<kelvin>(), pressure.get::<pascal>())
    }

    fn region_si(&self, t: f64, p: f64) -> Result<Region, ThermoError> {
        let v = &self.validity;
        let outside = ThermoError::OutsideValidity {
            temperature: t,
            pressure: p,
        };
        if !(t.is_finite() && p.is_finite()) || t < v.t_min || p <= 0.0 {
            return Err(outside);
        }
        if t <= v.t_max && p <= v.p_max {
            Ok(Region::Validated)
        } else if t <= v.t_max_extrapolated && p <= v.p_max_extrapolated {
            Ok(Region::Extrapolated)
        } else {
            Err(outside)
        }
    }

    /// Second virial coefficient B(T), from the zero-density limit of φʳ:
    /// B = lim_{δ→0} (∂φʳ/∂δ)/ρ_r. Then p = ρRT(1 + Bρ + O(ρ²)).
    pub fn second_virial_coefficient(
        &self,
        temperature: ThermodynamicTemperature,
    ) -> SpecificVolume {
        let tau = self.reducing_temperature / temperature.get::<kelvin>();
        let s: f64 = self
            .residual
            .iter()
            .map(|term| term.d_at_zero_density(tau))
            .sum();
        SpecificVolume::new::<cubic_meter_per_kilogram>(s / self.reducing_density)
    }

    /// [`Self::second_virial_coefficient`] in m³/kg (SI kernel).
    pub(crate) fn second_virial_coefficient_si(&self, t: f64) -> f64 {
        let tau = self.reducing_temperature / t;
        let s: f64 = self
            .residual
            .iter()
            .map(|term| term.d_at_zero_density(tau))
            .sum();
        s / self.reducing_density
    }

    /// Molar mass.
    pub fn molar_mass(&self) -> MolarMass {
        MolarMass::new::<kilogram_per_mole>(self.molar_mass)
    }

    /// Specific gas constant of the formulation.
    pub fn gas_constant(&self) -> SpecificHeatCapacity {
        SpecificHeatCapacity::new::<joule_per_kilogram_kelvin>(self.specific_gas_constant)
    }

    // ---------------------------------------------------------------
    // Phase equilibrium.

    /// Vapour–liquid saturation at temperature T, for T_triple ≤ T < T_c.
    pub fn saturation_at_temperature(
        &self,
        temperature: ThermodynamicTemperature,
    ) -> Result<Saturation<'_>, ThermoError> {
        let t = temperature.get::<kelvin>();
        if !(t >= self.triple_point_temperature && t < self.critical_temperature) {
            return Err(ThermoError::NotOnSaturationCurve { temperature: t });
        }
        self.saturation_si(t)
    }

    /// Vapour–liquid saturation at pressure p, for p_triple ≤ p < p_c.
    pub fn saturation_at_pressure(
        &self,
        pressure: Pressure,
    ) -> Result<Saturation<'_>, ThermoError> {
        let p = pressure.get::<pascal>();
        let t_lo = self.triple_point_temperature;
        let t_hi = self.critical_temperature;
        let p_lo = self.saturation_si(t_lo)?.pressure_si();
        if !(p >= p_lo && p < self.critical_pressure) {
            return Err(ThermoError::InvalidInput(
                "pressure outside triple-point..critical-point range",
            ));
        }
        // Starting value: invert the auxiliary p_sat(T) by bisection (it is
        // monotonic), then Newton with the Clausius–Clapeyron slope
        // dp/dT = (s″ − s′)/(v″ − v′), which is exact on the saturation curve.
        let (mut a, mut b) = (t_lo, t_hi);
        for _ in 0..200 {
            let m = 0.5 * (a + b);
            if (self.saturation_pressure_guess)(m) < p {
                a = m;
            } else {
                b = m;
            }
        }
        let mut t = 0.5 * (a + b);
        // Stay strictly below T_c, where the two phases merge.
        let t_cap = t_hi * (1.0 - 1e-9);
        for _ in 0..50 {
            t = t.clamp(t_lo, t_cap);
            let sat = self.saturation_si(t)?;
            let f = sat.pressure_si() - p;
            let slope = (sat.vapor.entropy_si() - sat.liquid.entropy_si())
                / (1.0 / sat.vapor.rho - 1.0 / sat.liquid.rho);
            let step = f / slope;
            t -= step;
            if step.abs() <= 1e-14 * t {
                return self.saturation_si(t.clamp(t_lo, t_cap));
            }
        }
        Err(ThermoError::NoConvergence(
            "saturation temperature at given pressure",
        ))
    }

    /// Saturation without the triple-point check: below T_triple the
    /// vapour–liquid equilibrium is metastable but still defined by the
    /// equation. Used to choose the density branch of a (T, p) state.
    fn saturation_si(&self, t: f64) -> Result<Saturation<'_>, ThermoError> {
        if !(t >= self.validity.t_min && t < self.critical_temperature) {
            return Err(ThermoError::NotOnSaturationCurve { temperature: t });
        }
        self.saturation_unchecked(t)
    }

    /// Vapour–liquid equilibrium of the equation with no lower temperature
    /// bound. Below the validity range this is an extrapolation, used only
    /// to locate the liquid and vapour density branches.
    fn saturation_unchecked(&self, t: f64) -> Result<Saturation<'_>, ThermoError> {
        if !(t > 0.0 && t < self.critical_temperature) {
            return Err(ThermoError::NotOnSaturationCurve { temperature: t });
        }
        let tau = self.reducing_temperature / t;
        let (rl0, rv0) = (self.saturation_guess)(t);
        let mut dl = rl0 / self.reducing_density;
        let mut dv = rv0 / self.reducing_density;
        let mut prev_step = f64::INFINITY;
        // Akasaka (2008): equal pressure J(δ) = δ(1 + δφʳ_δ) and equal
        // Gibbs energy K(δ) = δφʳ_δ + φʳ + ln δ at fixed τ.
        for _ in 0..100 {
            let rl = residual(self.residual, dl, tau);
            let rv = residual(self.residual, dv, tau);
            let jl = dl * (1.0 + dl * rl.d);
            let jv = dv * (1.0 + dv * rv.d);
            let kl = dl * rl.d + rl.phi + dl.ln();
            let kv = dv * rv.d + rv.phi + dv.ln();
            let jdl = 1.0 + 2.0 * dl * rl.d + dl * dl * rl.dd;
            let jdv = 1.0 + 2.0 * dv * rv.d + dv * dv * rv.dd;
            let kdl = 2.0 * rl.d + dl * rl.dd + 1.0 / dl;
            let kdv = 2.0 * rv.d + dv * rv.dd + 1.0 / dv;
            let det = jdv * kdl - jdl * kdv;
            let step_l = ((kv - kl) * jdv - (jv - jl) * kdv) / det;
            let step_v = ((kv - kl) * jdl - (jv - jl) * kdl) / det;
            dl += step_l;
            dv += step_v;
            if !(dl.is_finite() && dv.is_finite()) || dv <= 0.0 || dl <= dv {
                return Err(ThermoError::NoConvergence("saturation densities"));
            }
            // Converged when the Newton step is negligible, or when both
            // residuals are at the rounding floor of J and K (near T_c the
            // problem is ill-conditioned and steps stall at ~1e-12 noise).
            let floor = 64.0 * f64::EPSILON;
            let at_floor = (jv - jl).abs() <= floor * jl.abs().max(1.0)
                && (kv - kl).abs() <= floor * kl.abs().max(kv.abs()).max(1.0);
            // At low T the liquid side is so stiff that steps stall at a
            // few 1e-14 relative: accept once they stop shrinking.
            let rel_step = (step_l / dl).abs().max((step_v / dv).abs());
            let stalled = rel_step <= 1e-12 && rel_step >= 0.5 * prev_step;
            prev_step = rel_step;
            if rel_step <= 1e-14 || at_floor || stalled {
                return Ok(Saturation {
                    liquid: self.state_si(t, dl * self.reducing_density),
                    vapor: self.state_si(t, dv * self.reducing_density),
                });
            }
        }
        Err(ThermoError::NoConvergence("saturation densities"))
    }

    // ---------------------------------------------------------------
    // States from (T, p).

    /// The stable single-phase state at temperature T and pressure p.
    ///
    /// Below T_c the phase is liquid when p > p_sat(T) and vapour when
    /// p < p_sat(T); exactly on the curve the phase is ambiguous and an
    /// error is returned (use [`HelmholtzFluid::saturation_at_temperature`]).
    /// The melting curve is not checked: states that are solid in nature
    /// return the (metastable) fluid state; see the model card.
    pub fn state_tp(
        &self,
        temperature: ThermodynamicTemperature,
        pressure: Pressure,
    ) -> Result<State<'_>, ThermoError> {
        let t = temperature.get::<kelvin>();
        let p = pressure.get::<pascal>();
        self.region_si(t, p)?;
        let rho = self.density_tp_si(t, p)?;
        Ok(self.state_si(t, rho))
    }

    fn density_tp_si(&self, t: f64, p: f64) -> Result<f64, ThermoError> {
        let r = self.specific_gas_constant;
        // Ideal-gas density divided by 1000 has p(ρ) < p on the vapour
        // branch because p → ρRT as ρ → 0.
        let tiny = p / (r * t) * 1e-3;
        let (lo, hi) = if t < self.critical_temperature {
            let sat = self.saturation_si(t)?;
            let psat = sat.pressure_si();
            if (p - psat).abs() <= 4.0 * f64::EPSILON * psat {
                return Err(ThermoError::AmbiguousPhase);
            }
            if p < psat {
                (tiny, sat.vapor.rho)
            } else {
                (sat.liquid.rho, self.expand_upper(t, sat.liquid.rho, p)?)
            }
        } else {
            (tiny, self.expand_upper(t, self.critical_density, p)?)
        };
        self.solve_density(t, p, lo, hi)
    }

    /// Finds ρ ≥ start with p(T, ρ) > p, by geometric steps.
    fn expand_upper(&self, t: f64, start: f64, p: f64) -> Result<f64, ThermoError> {
        let mut hi = start;
        for _ in 0..200 {
            if self.state_si(t, hi).pressure_si() > p {
                return Ok(hi);
            }
            hi *= 1.02;
        }
        Err(ThermoError::NoConvergence("density bracket"))
    }

    /// Safeguarded Newton on p(T, ρ) = p inside a bracket [lo, hi] where p
    /// increases with ρ.
    fn solve_density(&self, t: f64, p: f64, mut lo: f64, mut hi: f64) -> Result<f64, ThermoError> {
        let mut rho = 0.5 * (lo + hi);
        // Better start on the vapour side: the ideal-gas density.
        let ideal = p / (self.specific_gas_constant * t);
        if ideal > lo && ideal < hi {
            rho = ideal;
        }
        for _ in 0..300 {
            let s = self.state_si(t, rho);
            let f = s.pressure_si() - p;
            if f == 0.0 {
                return Ok(rho);
            }
            if f < 0.0 {
                lo = rho;
            } else {
                hi = rho;
            }
            let dpdrho = s.dp_drho_t_si();
            let mut next = rho - f / dpdrho;
            if dpdrho.is_nan() || dpdrho <= 0.0 || next <= lo || next >= hi {
                next = 0.5 * (lo + hi);
            }
            if (next - rho).abs() <= 1e-15 * rho || (hi - lo) <= 1e-15 * hi {
                return Ok(next);
            }
            rho = next;
        }
        Err(ThermoError::NoConvergence("density from (T, p)"))
    }

    /// Density on the liquid (`liquid = true`) or vapour branch at (T, p),
    /// including slightly metastable states (stretched liquid with
    /// p < p_sat(T), supersaturated vapour with p > p_sat(T)), as phase
    /// equilibria with ice need near the triple point. Supercritical T has
    /// one branch.
    pub(crate) fn branch_density_si(
        &self,
        t: f64,
        p: f64,
        liquid: bool,
    ) -> Result<f64, ThermoError> {
        if t >= self.critical_temperature {
            return self.density_tp_si(t, p);
        }
        let sat = self.saturation_unchecked(t)?;
        let psat = sat.pressure_si();
        if liquid {
            let rl = sat.liquid.rho;
            if p >= psat {
                let hi = self.expand_upper(t, rl, p)?;
                return self.solve_density(t, p, rl, hi);
            }
            // Walk down the liquid branch until p(ρ) < p; stop at the spinodal.
            let mut lo = rl;
            for _ in 0..500 {
                lo *= 0.999;
                let s = self.state_si(t, lo);
                if s.dp_drho_t_si() <= 0.0 {
                    return Err(ThermoError::NoConvergence("liquid branch (past spinodal)"));
                }
                if s.pressure_si() < p {
                    return self.solve_density(t, p, lo, rl);
                }
            }
            Err(ThermoError::NoConvergence("liquid branch"))
        } else {
            let rv = sat.vapor.rho;
            if p <= psat {
                return self.solve_density(t, p, p / (self.specific_gas_constant * t) * 1e-3, rv);
            }
            // Walk up the vapour branch until p(ρ) > p; stop at the spinodal.
            let mut hi = rv;
            for _ in 0..500 {
                hi *= 1.001;
                let s = self.state_si(t, hi);
                if s.dp_drho_t_si() <= 0.0 {
                    return Err(ThermoError::NoConvergence("vapour branch (past spinodal)"));
                }
                if s.pressure_si() > p {
                    return self.solve_density(t, p, rv, hi);
                }
            }
            Err(ThermoError::NoConvergence("vapour branch"))
        }
    }

    /// The fluid state at (T, p) without the validity check (internal use
    /// by phase-equilibrium solvers that iterate near range edges).
    pub(crate) fn state_tp_si(&self, t: f64, p: f64) -> Result<State<'_>, ThermoError> {
        Ok(self.state_si(t, self.density_tp_si(t, p)?))
    }

    /// Internal energy of the equilibrium state at (T, ρ), and c_v when the
    /// state is single-phase.
    fn equilibrium_u_si(&self, t: f64, rho: f64) -> Result<(f64, Option<f64>), ThermoError> {
        Ok(
            match self.equilibrium(
                ThermodynamicTemperature::new::<kelvin>(t),
                MassDensity::new::<kilogram_per_cubic_meter>(rho),
            )? {
                Equilibrium::SinglePhase(s) => (s.internal_energy_si(), Some(s.cv_si())),
                Equilibrium::TwoPhase(tp) => {
                    (tp.internal_energy().get::<joule_per_kilogram>(), None)
                }
            },
        )
    }

    /// The stable fluid equilibrium with density ρ and specific internal
    /// energy u: the conserved variables of a flow solver.
    ///
    /// At fixed ρ the equilibrium u(T) rises strictly with T (c_v > 0 in one
    /// phase; latent heat across the dome), so the state is unique. The
    /// search covers T_triple … the extrapolation limit. A u below the
    /// triple-point value at this ρ means ice would form:
    /// [`ThermoError::SolidPhase`].
    pub fn equilibrium_rho_u(
        &self,
        density: MassDensity,
        internal_energy: AvailableEnergy,
    ) -> Result<Equilibrium<'_>, ThermoError> {
        let rho = density.get::<kilogram_per_cubic_meter>();
        let u = internal_energy.get::<joule_per_kilogram>();
        if !(rho > 0.0 && u.is_finite()) {
            return Err(ThermoError::InvalidInput("ρ must be positive and u finite"));
        }
        let lo = self.triple_point_temperature;
        let hi = self.validity.t_max_extrapolated;
        let (u_lo, _) = self.equilibrium_u_si(lo, rho)?;
        if u < u_lo {
            return Err(ThermoError::SolidPhase);
        }
        let (u_hi, _) = self.equilibrium_u_si(hi, rho)?;
        if u > u_hi {
            return Err(ThermoError::OutsideValidity {
                temperature: hi,
                pressure: f64::NAN,
            });
        }
        let t = crate::solve::bracketed(
            |t| {
                let (ut, cv) = self.equilibrium_u_si(t, rho)?;
                Ok((ut - u, cv))
            },
            lo,
            hi,
            1e-14,
            "temperature from (ρ, u)",
        )?;
        self.equilibrium(
            ThermodynamicTemperature::new::<kelvin>(t),
            MassDensity::new::<kilogram_per_cubic_meter>(rho),
        )
    }

    /// The stable equilibrium at temperature T and overall density ρ (a
    /// closed, rigid container): one phase, or saturated liquid and vapour
    /// with vapour mass fraction x when ρ″ < ρ < ρ′.
    pub fn equilibrium(
        &self,
        temperature: ThermodynamicTemperature,
        density: MassDensity,
    ) -> Result<Equilibrium<'_>, ThermoError> {
        let t = temperature.get::<kelvin>();
        let rho = density.get::<kilogram_per_cubic_meter>();
        if !(t > 0.0 && rho > 0.0) {
            return Err(ThermoError::InvalidInput("T and ρ must be positive"));
        }
        if t >= self.triple_point_temperature && t < self.critical_temperature {
            let sat = self.saturation_si(t)?;
            if rho > sat.vapor.rho && rho < sat.liquid.rho {
                let v = 1.0 / rho;
                let vl = 1.0 / sat.liquid.rho;
                let vv = 1.0 / sat.vapor.rho;
                let quality = (v - vl) / (vv - vl);
                return Ok(Equilibrium::TwoPhase(TwoPhase {
                    saturation: sat,
                    quality,
                }));
            }
        }
        Ok(Equilibrium::SinglePhase(self.state_si(t, rho)))
    }
}

/// The stable equilibrium of a closed system at given (T, ρ).
#[derive(Debug, Clone, Copy)]
pub enum Equilibrium<'f> {
    /// One homogeneous phase.
    SinglePhase(State<'f>),
    /// Coexisting saturated liquid and vapour.
    TwoPhase(TwoPhase<'f>),
}

/// Saturated liquid and vapour in equilibrium at one temperature.
#[derive(Debug, Clone, Copy)]
pub struct Saturation<'f> {
    /// Saturated liquid (′).
    pub liquid: State<'f>,
    /// Saturated vapour (″).
    pub vapor: State<'f>,
}

impl<'f> Saturation<'f> {
    fn pressure_si(&self) -> f64 {
        // Both phases have the same pressure to solver precision, but the
        // liquid value ρ′RT(1 + δφʳ_δ) suffers cancellation (Z′ ~ 10⁻⁵ near
        // the triple point) and amplifies the last-bit uncertainty of ρ′ by
        // the bulk modulus. The vapour value is well conditioned.
        self.vapor.pressure_si()
    }

    /// Saturation temperature.
    pub fn temperature(&self) -> ThermodynamicTemperature {
        self.liquid.temperature()
    }

    /// Saturation (vapour) pressure.
    pub fn pressure(&self) -> Pressure {
        Pressure::new::<pascal>(self.pressure_si())
    }

    /// Specific enthalpy of vaporisation h″ − h′.
    pub fn enthalpy_of_vaporization(&self) -> AvailableEnergy {
        self.vapor.enthalpy() - self.liquid.enthalpy()
    }

    /// Liquid–vapour mixture with vapour mass fraction `quality` ∈ [0, 1].
    pub fn mixture(&self, quality: f64) -> Result<TwoPhase<'f>, ThermoError> {
        if !(0.0..=1.0).contains(&quality) {
            return Err(ThermoError::InvalidInput("quality must be in [0, 1]"));
        }
        Ok(TwoPhase {
            saturation: *self,
            quality,
        })
    }
}

/// A two-phase mixture: saturated liquid and vapour, vapour mass fraction x.
/// Specific extensive properties are mass-weighted: z = (1 − x) z′ + x z″.
#[derive(Debug, Clone, Copy)]
pub struct TwoPhase<'f> {
    /// The coexisting phases.
    pub saturation: Saturation<'f>,
    /// Vapour mass fraction x.
    pub quality: f64,
}

impl TwoPhase<'_> {
    fn mix(&self, l: f64, v: f64) -> f64 {
        (1.0 - self.quality) * l + self.quality * v
    }
    /// Temperature.
    pub fn temperature(&self) -> ThermodynamicTemperature {
        self.saturation.temperature()
    }
    /// Pressure.
    pub fn pressure(&self) -> Pressure {
        self.saturation.pressure()
    }
    /// Overall specific volume.
    pub fn specific_volume(&self) -> SpecificVolume {
        let s = &self.saturation;
        SpecificVolume::new::<cubic_meter_per_kilogram>(
            self.mix(1.0 / s.liquid.rho, 1.0 / s.vapor.rho),
        )
    }
    /// Overall density.
    pub fn density(&self) -> MassDensity {
        MassDensity::new::<kilogram_per_cubic_meter>(
            1.0 / self.specific_volume().get::<cubic_meter_per_kilogram>(),
        )
    }
    /// Specific internal energy.
    pub fn internal_energy(&self) -> AvailableEnergy {
        let s = &self.saturation;
        AvailableEnergy::new::<joule_per_kilogram>(
            self.mix(s.liquid.internal_energy_si(), s.vapor.internal_energy_si()),
        )
    }
    /// Specific enthalpy.
    pub fn enthalpy(&self) -> AvailableEnergy {
        let s = &self.saturation;
        AvailableEnergy::new::<joule_per_kilogram>(
            self.mix(s.liquid.enthalpy_si(), s.vapor.enthalpy_si()),
        )
    }
    /// Specific entropy.
    pub fn entropy(&self) -> SpecificHeatCapacity {
        let s = &self.saturation;
        SpecificHeatCapacity::new::<joule_per_kilogram_kelvin>(
            self.mix(s.liquid.entropy_si(), s.vapor.entropy_si()),
        )
    }
}

impl<'f> State<'f> {
    /// The fluid this state belongs to.
    pub fn fluid(&self) -> &'f HelmholtzFluid {
        self.fluid
    }

    /// Reduced variables (δ, τ).
    pub fn reduced(&self) -> (f64, f64) {
        (self.delta, self.tau)
    }

    /// Ideal-gas part φ° and its derivatives at this state.
    pub fn ideal_part(&self) -> Derivs {
        self.ideal
    }

    /// Residual part φʳ and its derivatives at this state.
    pub fn residual_part(&self) -> Derivs {
        self.res
    }

    fn rt(&self) -> f64 {
        self.fluid.specific_gas_constant * self.t
    }

    /// 1 + δφʳ_δ − δτφʳ_δτ, appears in c_p, w and (∂p/∂T)_ρ.
    fn a(&self) -> f64 {
        1.0 + self.delta * self.res.d - self.delta * self.tau * self.res.dt
    }

    /// 1 + 2δφʳ_δ + δ²φʳ_δδ = (∂p/∂ρ)_T / (RT).
    fn b(&self) -> f64 {
        1.0 + 2.0 * self.delta * self.res.d + self.delta * self.delta * self.res.dd
    }

    /// −τ²(φ°_ττ + φʳ_ττ) = c_v/R.
    fn cv_r(&self) -> f64 {
        -self.tau * self.tau * (self.ideal.tt + self.res.tt)
    }

    pub(crate) fn density_si(&self) -> f64 {
        self.rho
    }
    pub(crate) fn pressure_si(&self) -> f64 {
        self.rho * self.rt() * (1.0 + self.delta * self.res.d)
    }
    pub(crate) fn dp_drho_t_si(&self) -> f64 {
        self.rt() * self.b()
    }
    pub(crate) fn internal_energy_si(&self) -> f64 {
        self.rt() * self.tau * (self.ideal.t + self.res.t)
    }
    pub(crate) fn enthalpy_si(&self) -> f64 {
        self.rt() * (1.0 + self.tau * (self.ideal.t + self.res.t) + self.delta * self.res.d)
    }
    pub(crate) fn entropy_si(&self) -> f64 {
        self.fluid.specific_gas_constant
            * (self.tau * (self.ideal.t + self.res.t) - self.ideal.phi - self.res.phi)
    }
    pub(crate) fn gibbs_si(&self) -> f64 {
        self.rt() * (1.0 + self.ideal.phi + self.res.phi + self.delta * self.res.d)
    }
    pub(crate) fn cv_si(&self) -> f64 {
        self.fluid.specific_gas_constant * self.cv_r()
    }
    pub(crate) fn cp_si(&self) -> f64 {
        let a = self.a();
        self.fluid.specific_gas_constant * (self.cv_r() + a * a / self.b())
    }

    /// Temperature.
    pub fn temperature(&self) -> ThermodynamicTemperature {
        ThermodynamicTemperature::new::<kelvin>(self.t)
    }
    /// Density.
    pub fn density(&self) -> MassDensity {
        MassDensity::new::<kilogram_per_cubic_meter>(self.rho)
    }
    /// Specific volume 1/ρ.
    pub fn specific_volume(&self) -> SpecificVolume {
        SpecificVolume::new::<cubic_meter_per_kilogram>(1.0 / self.rho)
    }
    /// Pressure p = ρRT(1 + δφʳ_δ).
    pub fn pressure(&self) -> Pressure {
        Pressure::new::<pascal>(self.pressure_si())
    }
    /// Compressibility factor Z = p/(ρRT) = 1 + δφʳ_δ.
    pub fn compressibility_factor(&self) -> f64 {
        1.0 + self.delta * self.res.d
    }
    /// Specific internal energy u = RTτ(φ°_τ + φʳ_τ).
    pub fn internal_energy(&self) -> AvailableEnergy {
        AvailableEnergy::new::<joule_per_kilogram>(self.internal_energy_si())
    }
    /// Specific enthalpy h = RT(1 + τ(φ°_τ + φʳ_τ) + δφʳ_δ).
    pub fn enthalpy(&self) -> AvailableEnergy {
        AvailableEnergy::new::<joule_per_kilogram>(self.enthalpy_si())
    }
    /// Specific entropy s = R(τ(φ°_τ + φʳ_τ) − φ° − φʳ).
    pub fn entropy(&self) -> SpecificHeatCapacity {
        SpecificHeatCapacity::new::<joule_per_kilogram_kelvin>(self.entropy_si())
    }
    /// Specific Gibbs energy g = RT(1 + φ° + φʳ + δφʳ_δ).
    pub fn gibbs_energy(&self) -> AvailableEnergy {
        AvailableEnergy::new::<joule_per_kilogram>(self.gibbs_si())
    }
    /// Specific Helmholtz energy f = RT(φ° + φʳ).
    pub fn helmholtz_energy(&self) -> AvailableEnergy {
        AvailableEnergy::new::<joule_per_kilogram>(self.rt() * (self.ideal.phi + self.res.phi))
    }
    /// Specific isochoric heat capacity c_v = −Rτ²(φ°_ττ + φʳ_ττ).
    pub fn isochoric_heat_capacity(&self) -> SpecificHeatCapacity {
        SpecificHeatCapacity::new::<joule_per_kilogram_kelvin>(self.cv_si())
    }
    /// Specific isobaric heat capacity
    /// c_p = c_v + R(1 + δφʳ_δ − δτφʳ_δτ)²/(1 + 2δφʳ_δ + δ²φʳ_δδ).
    pub fn isobaric_heat_capacity(&self) -> SpecificHeatCapacity {
        SpecificHeatCapacity::new::<joule_per_kilogram_kelvin>(self.cp_si())
    }
    /// Speed of sound w, from w² = RT[b − a²/(τ²(φ°_ττ + φʳ_ττ))]
    /// = (∂p/∂ρ)_s.
    pub fn speed_of_sound(&self) -> Velocity {
        let a = self.a();
        let w2 = self.rt() * (self.b() + a * a / self.cv_r());
        Velocity::new::<meter_per_second>(w2.sqrt())
    }
    /// Joule–Thomson coefficient μ = (∂T/∂p)_h.
    pub fn joule_thomson_coefficient(&self) -> JouleThomsonCoefficient {
        let (d, t) = (self.delta, self.tau);
        let num = -(d * self.res.d + d * d * self.res.dd + d * t * self.res.dt);
        let a = self.a();
        let den = a * a + self.cv_r() * self.b();
        let mu = num / den / (self.fluid.specific_gas_constant * self.rho);
        // K Pa⁻¹ in SI base units: K m s² kg⁻¹.
        JouleThomsonCoefficient {
            dimension: core::marker::PhantomData,
            units: core::marker::PhantomData,
            value: mu,
        }
    }
    /// Isothermal compressibility κ_T = (1/ρ)(∂ρ/∂p)_T.
    pub fn isothermal_compressibility(&self) -> CompressibilityCoefficient {
        CompressibilityCoefficient::new::<per_pascal>(1.0 / (self.rho * self.dp_drho_t_si()))
    }
    /// Cubic expansion coefficient α_v = −(1/ρ)(∂ρ/∂T)_p.
    pub fn thermal_expansion_coefficient(&self) -> TemperatureCoefficient {
        // (∂p/∂T)_ρ = ρR·a; α_v = (∂p/∂T)_ρ / (ρ (∂p/∂ρ)_T).
        let dpdt = self.rho * self.fluid.specific_gas_constant * self.a();
        TemperatureCoefficient::new::<per_kelvin>(dpdt / (self.rho * self.dp_drho_t_si()))
    }
}
