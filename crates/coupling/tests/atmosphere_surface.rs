//! The surface models coupled to the global atmosphere. Model card:
//! `docs/models/surface-energy-balance.md` (tolerances pre-registered
//! there).

use worldsim_coupling::atmosphere_surface::{AirViscosity, PlanetSurface, SurfaceTile};
use worldsim_coupling::sea_ice::SeaIceSlab;
use worldsim_fluids::boundary_layer::BoundaryLayer;
use worldsim_fluids::primitive::{DryAir, Moisture, PrimitiveEquations};
use worldsim_fluids::sphere::Planet;
use worldsim_units::prelude::*;
use worldsim_units::si::{
    acceleration::meter_per_second_squared, angular_velocity::radian_per_second, length::meter,
    specific_heat_capacity::joule_per_kilogram_kelvin,
};

// Earth-like planet and dry-air constants of the dynamical-core tests
// (Williamson/Jablonowski values used across the fluids test suite).
const A: f64 = 6.371_229e6;
const OMEGA: f64 = 7.292_12e-5;
const G: f64 = 9.806_16;
const R: f64 = 287.0;
const CP: f64 = 1004.5;
const P0: f64 = 1.0e5;

#[test]
fn air_viscosity_matches_coolprop() {
    // Pre-registered: 3 % (kinetic theory of the four main constituents
    // with Wilke mixing vs the Lemmon et al. 2004 correlation).
    let air = AirViscosity::new();
    let mut worst = 0.0f64;
    for line in include_str!("data/air_coolprop.txt")
        .lines()
        .filter(|l| !l.starts_with('#'))
    {
        let v: Vec<f64> = line
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect();
        let rel = air.dynamic(v[0]) / v[1] - 1.0;
        eprintln!(
            "T {} K: mu {:.5e} vs CoolProp {:.5e} ({:+.2}%)",
            v[0],
            air.dynamic(v[0]),
            v[1],
            100.0 * rel
        );
        worst = worst.max(rel.abs());
    }
    assert!(worst < 0.03);
}

fn area(m: &PrimitiveEquations, v: &[f64]) -> f64 {
    m.transform().integrate(v) * A * A
}

fn model() -> PrimitiveEquations {
    PrimitiveEquations::new(
        10,
        Planet::new(
            Length::new::<meter>(A),
            AngularVelocity::new::<radian_per_second>(OMEGA),
            Acceleration::new::<meter_per_second_squared>(G),
        ),
        DryAir::new(
            SpecificHeatCapacity::new::<joule_per_kilogram_kelvin>(R),
            SpecificHeatCapacity::new::<joule_per_kilogram_kelvin>(CP),
        ),
        &PrimitiveEquations::uniform_levels(8),
    )
    .with_moisture(Moisture::water_vapour().without_condensation())
    .with_forcing(BoundaryLayer::new())
}

/// An aquaplanet: zonal flow over a 50 m slab ocean warm in the tropics
/// and frozen near the poles.
#[test]
fn aquaplanet_water_balances_between_atmosphere_and_ocean() {
    let mut m = model();
    m.initialize(
        |_, _| [P0, 0.0],
        |_, lat, s| [15.0 * lat.cos() * s, 0.0, 230.0 + 55.0 * s],
    );
    m.initialize_humidity(|_, lat, s| 0.012 * lat.cos().powi(2) * s.powi(3));
    let nlon = m.transform().nlon();
    let mus = m.transform().sin_latitudes().to_vec();
    let tiles: Vec<SurfaceTile> = mus
        .iter()
        .flat_map(|&mu| {
            let t = 271.0 + 30.0 * (1.0 - mu * mu);
            let mut slab = SeaIceSlab::new(50.0, 0.035, t).unwrap();
            if mu.abs() > 0.95 {
                slab = slab.with_ice(900.0, 10, |_| 260.0).unwrap();
            }
            std::iter::repeat(SurfaceTile::Ocean {
                slab,
                ice_roughness: [1e-3, 1e-4, 1e-4],
            })
            .take(nlon)
        })
        .collect();
    let mut surface = PlanetSurface::new(tiles);
    let w_surf0 = area(&m, &surface.water());
    let (w_atm0, _, _) = m.water_budget();
    let dt = 600.0;
    let mut last_corr_e = Vec::new();
    for _ in 0..12 {
        surface.couple(&mut m, dt).unwrap();
        last_corr_e = surface
            .last_exchange()
            .iter()
            .map(|x| x.unwrap().correction[1])
            .collect();
    }
    let w_surf1 = area(&m, &surface.water());
    let (w_atm1, _, _) = m.water_budget();
    // The last step's evaporation correction is queued, not yet applied.
    let pending = dt * area(&m, &last_corr_e);
    let d_atm = w_atm1 - w_atm0;
    let imbalance = d_atm + (w_surf1 - w_surf0) + pending;
    eprintln!(
        "2 h coupled: atmosphere gained {d_atm:.4e} kg, ocean lost {:.4e} kg, pending {pending:.3e}, imbalance {:.2e} of the exchange",
        w_surf0 - w_surf1,
        imbalance / d_atm
    );
    // Pre-registered: 1e-6 of the water exchanged (the atmosphere's own
    // water budget closes to that level).
    assert!(d_atm > 0.0);
    assert!((imbalance / d_atm).abs() < 1e-6);
}
