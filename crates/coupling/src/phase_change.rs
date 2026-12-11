//! Melting and freezing of a pure substance: heat conduction coupled to
//! phase equilibrium through the enthalpy.
//!
//! ## Formulation
//!
//! In one dimension, write position as the mass coordinate
//! m = ∫₀ˣ ρ dx' (kg m⁻²), measured from a fixed wall at x = 0. A material
//! element keeps its m while it expands or contracts (ice shrinks by ~8 %
//! when it melts), so the isobaric energy balance per unit mass is a pure
//! diffusion with no advection term:
//!
//! ```text
//! ∂h/∂t |_m = −∂q/∂m,       q = −k ∂T/∂x = −ρk ∂T/∂m
//! ```
//!
//! with h the specific enthalpy (pressure fixed, kinetic energy and
//! viscous heating negligible). Across a melt front at m = M(t) the jump
//! in q supplies the latent heat: (h_l − h_s) dM/dt = q_l − q_s. These are
//! the classical Stefan-problem equations with K = ρk as conductivity and
//! c_p as capacity, which makes the two-phase Neumann solution exact here
//! *including* the density change (see `docs/models/stefan-melting.md`;
//! Alexiades & Solomon 1993, §2.3 discuss the density-change problem in
//! Eulerian coordinates, where it needs an advection term).
//!
//! ## Numerical method
//!
//! The enthalpy method (Voller & Cross 1981; Alexiades & Solomon 1993,
//! ch. 4): cells of fixed mass μᵢ carry the cell-mean specific enthalpy
//! hᵢ. The state of a cell follows from h and the material's equations of
//! state: solid if h ≤ h_s(T_m), liquid if h ≥ h_l(T_m), otherwise a
//! mixture at T_m with liquid fraction f = (h − h_s(T_m))/(h_l(T_m) − h_s(T_m)).
//! Neighbouring cells exchange q = ΔT / (R⁺ᵢ + R⁻ᵢ₊₁), with the half-cell
//! thermal resistance R = ½ μ [f/(ρ_l k_l) + (1−f)/(ρ_s k_s)] (the solid
//! and liquid parts of the cell in series). Time stepping is forward Euler,
//! stable and monotone for Δt ≤ min μᵢ c_{p,i} / Σ G (Gershgorin bound),
//! with G = 1/R the face conductances. The update is conservative: Σ μᵢhᵢ
//! changes by exactly the heat that crossed the wall.
//!
//! Sources: V. R. Voller, M. Cross, Int. J. Heat Mass Transfer 24 (1981)
//! 545–556; V. Alexiades, A. D. Solomon, *Mathematical Modeling of Melting
//! and Freezing Processes*, Hemisphere (1993).

use worldsim_thermo::iapws95::WATER;
use worldsim_thermo::ice::ice_ih;
use worldsim_thermo::phase::ice_liquid_equilibrium;
use worldsim_thermo::ThermoError;
use worldsim_units::prelude::*;
use worldsim_units::si::{
    available_energy::joule_per_kilogram, mass_density::kilogram_per_cubic_meter, pressure::pascal,
    specific_heat_capacity::joule_per_kilogram_kelvin, thermodynamic_temperature::kelvin,
};

/// Equations of state and conductivities of a substance's solid and
/// liquid phases at a fixed pressure (kernel SI units). Enthalpies of
/// both phases share one reference state, so h_l(T_m) − h_s(T_m) is the
/// latent heat.
pub trait PhaseChangeMaterial {
    /// Melting temperature at this pressure, K.
    fn melting_temperature(&self) -> f64;
    /// Specific enthalpy of the solid, J kg⁻¹.
    fn solid_enthalpy(&self, t: f64) -> f64;
    /// Specific enthalpy of the liquid, J kg⁻¹.
    fn liquid_enthalpy(&self, t: f64) -> f64;
    /// Isobaric heat capacity of the solid, J kg⁻¹ K⁻¹.
    fn solid_heat_capacity(&self, t: f64) -> f64;
    /// Isobaric heat capacity of the liquid, J kg⁻¹ K⁻¹.
    fn liquid_heat_capacity(&self, t: f64) -> f64;
    /// Density of the solid, kg m⁻³.
    fn solid_density(&self, t: f64) -> f64;
    /// Density of the liquid, kg m⁻³.
    fn liquid_density(&self, t: f64) -> f64;
    /// Thermal conductivity of the solid, W m⁻¹ K⁻¹.
    fn solid_conductivity(&self, t: f64) -> f64;
    /// Thermal conductivity of the liquid, W m⁻¹ K⁻¹.
    fn liquid_conductivity(&self, t: f64) -> f64;
}

/// A material with temperature-independent properties: the setting of the
/// Neumann solution. Values usually come from a real equation of state
/// evaluated at the melting point (see [`ConstantProperties::linearised`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ConstantProperties {
    /// Melting temperature, K.
    pub t_melt: f64,
    /// Latent heat of fusion, J kg⁻¹.
    pub latent: f64,
    /// Solid c_p, J kg⁻¹ K⁻¹.
    pub c_solid: f64,
    /// Liquid c_p, J kg⁻¹ K⁻¹.
    pub c_liquid: f64,
    /// Solid density, kg m⁻³.
    pub rho_solid: f64,
    /// Liquid density, kg m⁻³.
    pub rho_liquid: f64,
    /// Solid conductivity, W m⁻¹ K⁻¹.
    pub k_solid: f64,
    /// Liquid conductivity, W m⁻¹ K⁻¹.
    pub k_liquid: f64,
}

impl ConstantProperties {
    /// The properties of `m` frozen at its melting point.
    pub fn linearised(m: &impl PhaseChangeMaterial) -> Self {
        let tm = m.melting_temperature();
        Self {
            t_melt: tm,
            latent: m.liquid_enthalpy(tm) - m.solid_enthalpy(tm),
            c_solid: m.solid_heat_capacity(tm),
            c_liquid: m.liquid_heat_capacity(tm),
            rho_solid: m.solid_density(tm),
            rho_liquid: m.liquid_density(tm),
            k_solid: m.solid_conductivity(tm),
            k_liquid: m.liquid_conductivity(tm),
        }
    }
}

impl PhaseChangeMaterial for ConstantProperties {
    fn melting_temperature(&self) -> f64 {
        self.t_melt
    }
    fn solid_enthalpy(&self, t: f64) -> f64 {
        self.c_solid * (t - self.t_melt)
    }
    fn liquid_enthalpy(&self, t: f64) -> f64 {
        self.latent + self.c_liquid * (t - self.t_melt)
    }
    fn solid_heat_capacity(&self, _t: f64) -> f64 {
        self.c_solid
    }
    fn liquid_heat_capacity(&self, _t: f64) -> f64 {
        self.c_liquid
    }
    fn solid_density(&self, _t: f64) -> f64 {
        self.rho_solid
    }
    fn liquid_density(&self, _t: f64) -> f64 {
        self.rho_liquid
    }
    fn solid_conductivity(&self, _t: f64) -> f64 {
        self.k_solid
    }
    fn liquid_conductivity(&self, _t: f64) -> f64 {
        self.k_liquid
    }
}

/// Ice Ih and liquid water at a fixed pressure from the engine's real
/// equations of state: IAPWS-06 for ice (via `worldsim-thermo`), IAPWS-95
/// for the liquid, the melting point from equal Gibbs energies. Both
/// enthalpies use the IAPWS reference state (liquid triple point), so
/// their difference at T_m is the enthalpy of fusion.
///
/// Thermal conductivities are not yet in `worldsim-thermo`:
/// - ice Ih: k = 612 W m⁻¹ / T (Carnahan, Wolfenbarger, Jordan & Hesse,
///   "New insights into temperature-dependent ice properties and their
///   effect on ice shell convection for icy ocean worlds",
///   arXiv:2011.12502, Supporting Information eq. 1d; fit to the compiled
///   data set of Wolfenbarger et al., Data in Brief 36 (2021) 107079,
///   30–273 K, deviations mostly within 10 %);
/// - liquid: 0.555 656 W m⁻¹ K⁻¹, the IAPWS R15-11 (Huber et al., J. Phys.
///   Chem. Ref. Data 41 (2012) 033102) value at the melting point at
///   101 325 Pa, as computed by CoolProp 8.1.0 (whose R15-11 matches the
///   release's check values to 9 digits), held constant over the
///   0–4 °C liquid range used here (R15-11 rises 1.4 % to 4 °C).
///
/// Both will be replaced by `worldsim_thermo::transport` when it lands.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct IceWater {
    p: f64,
    t_melt: f64,
}

/// Liquid-water conductivity at the 101 325 Pa melting point (IAPWS
/// R15-11 via CoolProp 8.1.0), W m⁻¹ K⁻¹. See [`IceWater`].
pub const WATER_CONDUCTIVITY_AT_MELTING_1ATM: f64 = 0.555_656;

/// Coefficient of the ice Ih conductivity fit k = A/T (Carnahan et al.,
/// arXiv:2011.12502, SI eq. 1d), W m⁻¹.
pub const ICE_CONDUCTIVITY_COEFFICIENT: f64 = 612.0;

impl IceWater {
    /// Ice and water at `pressure`. The liquid conductivity constant is
    /// for 101 325 Pa; other pressures are refused until the R15-11
    /// implementation lands in `worldsim-thermo`.
    pub fn new(pressure: Pressure) -> Result<Self, ThermoError> {
        let p = pressure.get::<pascal>();
        if (p - 101_325.0).abs() > 1e-6 {
            return Err(ThermoError::InvalidInput(
                "IceWater liquid conductivity is only tabulated at 101 325 Pa",
            ));
        }
        let eq = ice_liquid_equilibrium(pressure)?;
        Ok(Self {
            p,
            t_melt: eq.temperature().get::<kelvin>(),
        })
    }

    fn ice(&self, t: f64) -> worldsim_thermo::ice::IceState {
        ice_ih(
            ThermodynamicTemperature::new::<kelvin>(t.min(self.t_melt)),
            Pressure::new::<pascal>(self.p),
        )
        .expect("ice Ih state inside IAPWS-06 range")
    }

    fn liquid(&self, t: f64) -> worldsim_thermo::State<'static> {
        WATER
            .state_tp(
                ThermodynamicTemperature::new::<kelvin>(t),
                Pressure::new::<pascal>(self.p),
            )
            .expect("liquid water state inside IAPWS-95 range")
    }
}

impl PhaseChangeMaterial for IceWater {
    fn melting_temperature(&self) -> f64 {
        self.t_melt
    }
    fn solid_enthalpy(&self, t: f64) -> f64 {
        self.ice(t).enthalpy().get::<joule_per_kilogram>()
    }
    fn liquid_enthalpy(&self, t: f64) -> f64 {
        self.liquid(t).enthalpy().get::<joule_per_kilogram>()
    }
    fn solid_heat_capacity(&self, t: f64) -> f64 {
        self.ice(t)
            .isobaric_heat_capacity()
            .get::<joule_per_kilogram_kelvin>()
    }
    fn liquid_heat_capacity(&self, t: f64) -> f64 {
        self.liquid(t)
            .isobaric_heat_capacity()
            .get::<joule_per_kilogram_kelvin>()
    }
    fn solid_density(&self, t: f64) -> f64 {
        self.ice(t).density().get::<kilogram_per_cubic_meter>()
    }
    fn liquid_density(&self, t: f64) -> f64 {
        self.liquid(t).density().get::<kilogram_per_cubic_meter>()
    }
    fn solid_conductivity(&self, t: f64) -> f64 {
        ICE_CONDUCTIVITY_COEFFICIENT / t
    }
    fn liquid_conductivity(&self, _t: f64) -> f64 {
        WATER_CONDUCTIVITY_AT_MELTING_1ATM
    }
}

/// The thermodynamic state of one cell.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CellState {
    /// Temperature, K.
    pub temperature: f64,
    /// Liquid mass fraction, 0 (solid) to 1 (liquid).
    pub liquid_fraction: f64,
}

/// A 1-D column of cells of fixed mass between a wall at m = 0 and an
/// insulated far end, solved by the explicit enthalpy method.
#[derive(Debug, Clone)]
pub struct EnthalpyColumn<M: PhaseChangeMaterial> {
    material: M,
    /// Cell masses μᵢ, kg m⁻².
    mass: Vec<f64>,
    /// Cell specific enthalpies hᵢ, J kg⁻¹.
    h: Vec<f64>,
    h_solid_melt: f64,
    h_liquid_melt: f64,
    time: f64,
}

impl<M: PhaseChangeMaterial> EnthalpyColumn<M> {
    /// A column with the given cell masses (kg m⁻², from the wall
    /// outwards) and specific enthalpies (J kg⁻¹).
    pub fn new(material: M, mass: Vec<f64>, h: Vec<f64>) -> Self {
        assert_eq!(mass.len(), h.len());
        assert!(mass.iter().all(|&m| m > 0.0));
        let tm = material.melting_temperature();
        let h_solid_melt = material.solid_enthalpy(tm);
        let h_liquid_melt = material.liquid_enthalpy(tm);
        Self {
            material,
            mass,
            h,
            h_solid_melt,
            h_liquid_melt,
            time: 0.0,
        }
    }

    /// The material.
    pub fn material(&self) -> &M {
        &self.material
    }

    /// Cell masses, kg m⁻².
    pub fn masses(&self) -> &[f64] {
        &self.mass
    }

    /// Mass coordinate of each cell centre, kg m⁻².
    pub fn centres(&self) -> Vec<f64> {
        let mut m = 0.0;
        self.mass
            .iter()
            .map(|&mu| {
                let c = m + 0.5 * mu;
                m += mu;
                c
            })
            .collect()
    }

    /// Elapsed time, s.
    pub fn time(&self) -> f64 {
        self.time
    }

    /// Total enthalpy Σ μᵢ hᵢ, J m⁻².
    pub fn enthalpy(&self) -> f64 {
        self.mass.iter().zip(&self.h).map(|(m, h)| m * h).sum()
    }

    /// Liquid mass per unit area, Σ μᵢ fᵢ, kg m⁻²: the melt front position
    /// in the mass coordinate.
    pub fn melted_mass(&self) -> f64 {
        (0..self.h.len())
            .map(|i| self.mass[i] * self.state(i).liquid_fraction)
            .sum()
    }

    /// Thickness of the column, m (changes as it melts).
    pub fn thickness(&self) -> f64 {
        (0..self.h.len()).map(|i| self.cell_thickness(i)).sum()
    }

    /// The state of cell i.
    pub fn state(&self, i: usize) -> CellState {
        state_from_enthalpy(
            &self.material,
            self.h[i],
            self.h_solid_melt,
            self.h_liquid_melt,
        )
    }

    fn cell_thickness(&self, i: usize) -> f64 {
        let s = self.state(i);
        let f = s.liquid_fraction;
        let t = s.temperature;
        let mut v = 0.0;
        if f > 0.0 {
            v += f / self.material.liquid_density(t);
        }
        if f < 1.0 {
            v += (1.0 - f) / self.material.solid_density(t);
        }
        self.mass[i] * v
    }

    /// Half-cell thermal resistance, m² K W⁻¹, and the cell's smallest
    /// heat capacity μ c_p, J m⁻² K⁻¹.
    fn half_resistance_and_capacity(&self, s: CellState, mu: f64) -> (f64, f64) {
        let m = &self.material;
        let (t, f) = (s.temperature, s.liquid_fraction);
        let mut per_mass = 0.0;
        let mut c = f64::INFINITY;
        if f > 0.0 {
            per_mass += f / (m.liquid_density(t) * m.liquid_conductivity(t));
            c = c.min(m.liquid_heat_capacity(t));
        }
        if f < 1.0 {
            per_mass += (1.0 - f) / (m.solid_density(t) * m.solid_conductivity(t));
            c = c.min(m.solid_heat_capacity(t));
        }
        (0.5 * mu * per_mass, mu * c)
    }

    /// Wall flux into the column and face fluxes for the current state,
    /// with the wall held at `t_wall`; also the stable time step.
    fn fluxes(&self, t_wall: f64) -> (Vec<f64>, f64) {
        let n = self.h.len();
        let states: Vec<CellState> = (0..n).map(|i| self.state(i)).collect();
        let rc: Vec<(f64, f64)> = states
            .iter()
            .zip(&self.mass)
            .map(|(s, &mu)| self.half_resistance_and_capacity(*s, mu))
            .collect();
        // q[j] is the flux through face j (j = 0 the wall, j = n the
        // insulated end), positive away from the wall.
        let mut q = vec![0.0; n + 1];
        let mut gsum = vec![0.0; n];
        let g0 = 1.0 / rc[0].0;
        q[0] = g0 * (t_wall - states[0].temperature);
        gsum[0] += g0;
        for j in 1..n {
            let g = 1.0 / (rc[j - 1].0 + rc[j].0);
            q[j] = g * (states[j - 1].temperature - states[j].temperature);
            gsum[j - 1] += g;
            gsum[j] += g;
        }
        let dt_max = rc
            .iter()
            .zip(&gsum)
            .map(|((_, c), g)| c / g)
            .fold(f64::INFINITY, f64::min);
        (q, dt_max)
    }

    /// Largest stable forward-Euler step for the current state with the
    /// wall at `t_wall`, s.
    pub fn stable_time_step(&self, t_wall: f64) -> f64 {
        self.fluxes(t_wall).1
    }

    /// Advances by `dt` (s) with the wall held at `t_wall` (K). Returns
    /// the heat that entered through the wall, J m⁻². Panics if `dt`
    /// exceeds the stability limit.
    pub fn step(&mut self, dt: f64, t_wall: f64) -> f64 {
        let (q, dt_max) = self.fluxes(t_wall);
        assert!(
            dt <= dt_max * (1.0 + 1e-12),
            "time step {dt} s exceeds the stability limit {dt_max} s"
        );
        for i in 0..self.h.len() {
            self.h[i] += dt * (q[i] - q[i + 1]) / self.mass[i];
        }
        self.time += dt;
        q[0] * dt
    }
}

/// Temperature and liquid fraction from specific enthalpy.
fn state_from_enthalpy<M: PhaseChangeMaterial>(m: &M, h: f64, hs: f64, hl: f64) -> CellState {
    let tm = m.melting_temperature();
    if h <= hs {
        CellState {
            temperature: invert(h, tm, |t| m.solid_enthalpy(t), |t| m.solid_heat_capacity(t)),
            liquid_fraction: 0.0,
        }
    } else if h >= hl {
        CellState {
            temperature: invert(
                h,
                tm,
                |t| m.liquid_enthalpy(t),
                |t| m.liquid_heat_capacity(t),
            ),
            liquid_fraction: 1.0,
        }
    } else {
        CellState {
            temperature: tm,
            liquid_fraction: (h - hs) / (hl - hs),
        }
    }
}

/// Solves h(T) = target by Newton's method from T_m (h is monotone with
/// slope c_p > 0).
fn invert(target: f64, tm: f64, h: impl Fn(f64) -> f64, cp: impl Fn(f64) -> f64) -> f64 {
    let mut t = tm + (target - h(tm)) / cp(tm);
    for _ in 0..50 {
        let dt = (target - h(t)) / cp(t);
        t += dt;
        if dt.abs() <= 1e-12 * t {
            return t;
        }
    }
    panic!("enthalpy inversion did not converge for h = {target} J/kg");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ice_water_properties_at_one_atmosphere() {
        let w = IceWater::new(Pressure::new::<pascal>(101_325.0)).unwrap();
        let c = ConstantProperties::linearised(&w);
        // Melting point and enthalpy of fusion from IAPWS-06 + IAPWS-95
        // (Feistel & Wagner 2006 give T_m = 273.152 519 K at 101 325 Pa
        // and Δh_fus ≈ 333.4 kJ kg⁻¹).
        assert!((c.t_melt - 273.152_519).abs() < 1e-5, "{}", c.t_melt);
        assert!((c.latent - 333_430.0).abs() < 100.0, "{}", c.latent);
        assert!((c.rho_solid - 916.72).abs() < 0.05, "{}", c.rho_solid);
        assert!((c.rho_liquid - 999.843).abs() < 0.01, "{}", c.rho_liquid);
        assert!((c.k_solid - 2.2405).abs() < 1e-3);
    }

    #[test]
    fn inversion_round_trips() {
        let w = IceWater::new(Pressure::new::<pascal>(101_325.0)).unwrap();
        let hs = w.solid_enthalpy(w.t_melt);
        let hl = w.liquid_enthalpy(w.t_melt);
        for t in [240.0, 260.0, 273.0] {
            let s = state_from_enthalpy(&w, w.solid_enthalpy(t), hs, hl);
            assert!((s.temperature - t).abs() < 1e-9 && s.liquid_fraction == 0.0);
        }
        for t in [273.5, 277.0, 290.0] {
            let s = state_from_enthalpy(&w, w.liquid_enthalpy(t), hs, hl);
            assert!((s.temperature - t).abs() < 1e-9 && s.liquid_fraction == 1.0);
        }
        let s = state_from_enthalpy(&w, 0.25 * hl + 0.75 * hs, hs, hl);
        assert!((s.liquid_fraction - 0.25).abs() < 1e-12);
    }
}
