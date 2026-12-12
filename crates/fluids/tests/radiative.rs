//! Verification of the radiation adapter of the global atmosphere core.

use std::f64::consts::PI;
use worldsim_fluids::primitive::{DryAir, Moisture, PrimitiveEquations};
use worldsim_fluids::radiative_heating::{atmospheric_absorption, RadiativeHeating};
use worldsim_fluids::sphere::Planet;
use worldsim_radiation::column::{ColumnRadiation, GreyLongwave, GreyShortwave, Surface};
use worldsim_radiation::solar::julian_date;
use worldsim_units::prelude::*;
use worldsim_units::si::{
    acceleration::meter_per_second_squared, angular_velocity::radian_per_second, length::meter,
    specific_heat_capacity::joule_per_kilogram_kelvin, time::second,
};

const A: f64 = 6.371_229e6;
const OMEGA: f64 = 7.292_12e-5;
const G: f64 = 9.806_16;
const R: f64 = 287.0;
const CP: f64 = 1004.5;
const P0: f64 = 1.0e5;

fn model(trunc: usize, k: usize) -> PrimitiveEquations {
    PrimitiveEquations::new(
        trunc,
        Planet::new(
            Length::new::<meter>(A),
            AngularVelocity::new::<radian_per_second>(OMEGA),
            Acceleration::new::<meter_per_second_squared>(G),
        ),
        DryAir::new(
            SpecificHeatCapacity::new::<joule_per_kilogram_kelvin>(R),
            SpecificHeatCapacity::new::<joule_per_kilogram_kelvin>(CP),
        ),
        &PrimitiveEquations::uniform_levels(k),
    )
}

/// Grey radiation (an idealisation used for verification): longwave
/// optical depth ≈ 1 at the surface, a thin scattering shortwave layer,
/// surface albedo 0.3, SST 300 K at the equator falling to 260 K at the
/// poles, equinox start, 1 h zenith-angle averaging.
fn grey(averaging: f64) -> RadiativeHeating<GreyLongwave, GreyShortwave> {
    RadiativeHeating::new(
        ColumnRadiation::new(
            GreyLongwave {
                mass_absorption: 1.0e-4,
            },
            GreyShortwave {
                mass_extinction: 1.0e-5,
                ssa: 0.9,
                asymmetry: 0.85,
            },
        ),
        julian_date(2000, 3, 20, 12, 0, 0.0),
        averaging,
        Surface {
            albedo_direct: 0.3,
            albedo_diffuse: 0.3,
            emissivity: 1.0,
        },
        |lat: f64, _| 260.0 + 40.0 * lat.cos().powi(2),
    )
}

fn atmosphere(m: &mut PrimitiveEquations) {
    // Resting, flat, stably stratified: T = 230 + 60σ K.
    m.initialize(|_, _| [P0, 0.0], |_, _, s| [0.0, 0.0, 230.0 + 60.0 * s]);
}

#[test]
fn radiative_power_equals_net_flux_into_the_atmosphere() {
    // The energy the model gains per second, ∫Σ c_p,m Ṫ Δp/g dA, must equal
    // the radiative flux absorbed between the top and the surface,
    // integrated over the globe, column by column (dry and moist air).
    for moist in [false, true] {
        let mut m = model(10, 8);
        if moist {
            m = m.with_moisture(Moisture::water_vapour().without_condensation());
        }
        atmosphere(&mut m);
        if moist {
            m.initialize_humidity(|_, lat, s| 0.015 * lat.cos().powi(2) * s.powi(3));
        }
        let rad = grey(3600.0);
        let absorbed = m.map_columns(|c| atmospheric_absorption(&rad.column_output(c)));
        let total = m.transform().integrate(&absorbed) * A * A;
        let m = m.with_forcing(grey(3600.0));
        let power = m.forcing_power();
        let rel = (power - total) / total.abs();
        eprintln!("moist = {moist}: radiative power {power:.6e} W, absorbed flux {total:.6e} W, rel {rel:.1e}");
        assert!(rel.abs() < 1e-12, "{rel}");
    }
}

#[test]
fn radiative_heating_closes_the_energy_budget_over_a_day() {
    // Over a diurnal cycle with the Sun moving, E(t) − E(0) must equal the
    // time integral of the radiative power (trapezoid rule, Δt = 30 min).
    let dt = 1800.0;
    let mut m = model(10, 8).with_forcing(grey(dt));
    atmosphere(&mut m);
    let (_, e0) = m.mass_and_energy();
    let mut p_prev = m.forcing_power();
    let mut work = 0.0;
    for _ in 0..48 {
        m.step(Time::new::<second>(dt));
        let p = m.forcing_power();
        work += 0.5 * (p + p_prev) * dt;
        p_prev = p;
    }
    let (_, e1) = m.mass_and_energy();
    let resid = (e1 - e0 - work) / work.abs();
    eprintln!(
        "1 day of grey radiation: ΔE {:.4e} J, ∫P dt {work:.4e} J, residual {resid:.2e}",
        e1 - e0
    );
    assert!(resid.abs() < 1e-5, "{resid}");
    // The Sun is on the dayside: at the start (noon UT at equinox), columns
    // near longitude 0 receive sunlight, those near 180° do not.
    let rad = grey(dt);
    let nlon = m.transform().nlon();
    let eq = m.transform().nlat() / 2;
    let mut mm = model(10, 8);
    atmosphere(&mut mm);
    let sw: Vec<f64> = mm.map_columns(|c| rad.column_output(c).sw_down[0]);
    let lon = |i: usize| m.transform().longitude(i);
    let day = (0..nlon).find(|&i| lon(i).cos() > 0.99).unwrap();
    let night = (0..nlon).find(|&i| (lon(i) - PI).cos() > 0.99).unwrap();
    assert!(sw[eq * nlon + day] > 1000.0 && sw[eq * nlon + night] == 0.0);
}

#[test]
fn top_and_surface_fluxes_in_the_exchange_close_the_energy_budget() {
    // The step-mean fluxes reported at the top of the atmosphere and at the
    // surface carry the step's own weights, so over a day
    // E(t) − E(0) = Σ Δt ∫ (net down at top − net down at surface) dA.
    // Pre-registered: 1e-5 relative (as the trapezoid check above).
    let dt = 1800.0;
    let mut m = model(10, 8).with_forcing(grey(dt));
    atmosphere(&mut m);
    let (_, e0) = m.mass_and_energy();
    let (mut work, mut olr_mean) = (0.0, 0.0);
    for _ in 0..48 {
        m.step(Time::new::<second>(dt));
        let x = m.surface_exchange();
        let net: Vec<f64> = x
            .iter()
            .map(|e| {
                (e.toa_sw_down - e.toa_sw_up + e.toa_lw_down - e.toa_lw_up)
                    - (e.sw_down - e.sw_up + e.lw_down - e.lw_up)
            })
            .collect();
        let olr: Vec<f64> = x.iter().map(|e| e.toa_lw_up).collect();
        work += dt * m.transform().integrate(&net) * A * A;
        olr_mean += m.transform().integrate(&olr) / (4.0 * PI) / 48.0;
        assert!(x
            .iter()
            .all(|e| e.toa_lw_down == 0.0 && e.toa_sw_down >= 0.0));
    }
    let (_, e1) = m.mass_and_energy();
    let resid = (e1 - e0 - work) / work.abs();
    eprintln!(
        "1 day, top − surface fluxes: ΔE {:.4e} J, Σ flux {work:.4e} J, residual {resid:.2e}, mean OLR {olr_mean:.1} W/m²",
        e1 - e0
    );
    assert!(resid.abs() < 1e-5, "{resid}");
    assert!(olr_mean > 100.0 && olr_mean < 400.0);
}
