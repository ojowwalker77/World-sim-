//! The coupled climate loop. Model card: `docs/models/climate-loop.md`
//! (tolerances registered there).

use std::f64::consts::PI;

use worldsim_coupling::atmosphere_surface::{PlanetSurface, SurfaceTile};
use worldsim_coupling::climate::Climate;
use worldsim_coupling::ground::{Ground, GroundLayer};
use worldsim_coupling::sea_ice::SeaIceSlab;
use worldsim_coupling::soil::SoilTexture;
use worldsim_coupling::surface::LandColumn;
use worldsim_fluids::earth;
use worldsim_fluids::primitive::PrimitiveEquations;
use worldsim_fluids::radiative_heating::RadiativeHeating;
use worldsim_radiation::column::{ColumnRadiation, GreyLongwave, GreyShortwave, Surface};
use worldsim_radiation::solar::julian_date;

const P0: f64 = 1.0e5;

/// Grey radiation (an idealisation for verification, as in the fluids
/// radiation tests), equinox start, 1 h zenith-angle averaging.
fn grey() -> RadiativeHeating<GreyLongwave, GreyShortwave> {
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
        3600.0,
        Surface {
            albedo_direct: 0.3,
            albedo_diffuse: 0.3,
            emissivity: 1.0,
        },
        |lat: f64, _| 260.0 + 40.0 * lat.cos().powi(2),
    )
}

fn earth_atmosphere() -> PrimitiveEquations {
    let mut m = earth::atmosphere(10, &PrimitiveEquations::uniform_levels(8)).with_forcing(grey());
    m.initialize(
        |_, _| [P0, 0.0],
        |_, lat, s| [15.0 * lat.cos() * s, 0.0, 230.0 + 55.0 * s],
    );
    m.initialize_humidity(|_, lat, s| 0.012 * lat.cos().powi(2) * s.powi(3));
    m
}

/// Land on loam ground between 0° and 90° E within 60° of the equator,
/// a 50 m slab ocean elsewhere, ice-covered poleward of 72°.
fn surface(m: &PrimitiveEquations) -> PlanetSurface {
    let t = m.transform();
    let nlon = t.nlon();
    let loam = SoilTexture::new(40.0, 20.0, 0.0);
    let layer = |thickness, cells| GroundLayer {
        thickness,
        cells,
        retention: loam.hydraulics(0.0).into(),
        thermal: loam.thermal(0.0),
    };
    let mut tiles = Vec::new();
    for &mu in t.sin_latitudes() {
        let lat = mu.asin();
        let t_surf = 271.0 + 30.0 * lat.cos().powi(2);
        for i in 0..nlon {
            let lon = t.longitude(i);
            if lon < 0.5 * PI && lat.abs() < PI / 3.0 {
                let ground =
                    Ground::new(&[layer(0.3, 4), layer(1.7, 4)], |_| -1.0, |_| t_surf).unwrap();
                tiles.push(SurfaceTile::Land {
                    column: LandColumn::with_ground(ground, 0.2, 0.95),
                    roughness: [0.05, 0.005, 0.005],
                });
            } else {
                let mut slab = SeaIceSlab::new(50.0, 0.035, t_surf.max(272.0)).unwrap();
                if lat.abs() > 0.4 * PI {
                    slab = slab.with_ice(900.0, 10, |_| 260.0).unwrap();
                }
                tiles.push(SurfaceTile::Ocean {
                    slab,
                    ice_roughness: [1e-3, 1e-4, 1e-4],
                });
            }
        }
    }
    PlanetSurface::new(tiles)
}

/// Per tile: (enthalpy of soil + snow or slab + ice + snow, J m⁻²;
/// enthalpy carried in by water so far, J m⁻²).
fn surface_heat(c: &Climate) -> Vec<(f64, f64)> {
    c.surface
        .tiles
        .iter()
        .map(|t| match t {
            SurfaceTile::Land { column, .. } => (
                column.heat_content() + column.snow.enthalpy(),
                column.water_enthalpy(),
            ),
            SurfaceTile::Ocean { slab, .. } => (slab.enthalpy(), slab.water_enthalpy()),
        })
        .collect()
}

#[test]
fn a_day_of_earth_climate_conserves_water() {
    let m = earth_atmosphere();
    let s = surface(&m);
    let mut climate = Climate::new(m, s);
    let w0 = climate.water_budget();
    let tiles0 = climate.surface.water();
    let heat0 = surface_heat(&climate);
    let mut stored = vec![0.0; heat0.len()];
    let mut gross_heat = 0.0;
    let dt = 3600.0;
    let mut gross = 0.0;
    let (mut t_min, mut t_max) = (f64::MAX, f64::MIN);
    climate
        .advance(86_400.0, dt, |c| {
            let x = c.atmosphere.surface_exchange();
            let flux: Vec<f64> = x
                .iter()
                .map(|x| x.evaporation.abs() + x.rain + x.snow)
                .collect();
            gross += dt * c.integrate(&flux);
            let mut abs = Vec::new();
            for (i, e) in c.surface.last_exchange().iter().flatten().enumerate() {
                t_min = t_min.min(e.t_skin);
                t_max = t_max.max(e.t_skin);
                stored[i] += dt * e.storage;
                abs.push(dt * e.storage.abs());
            }
            gross_heat += c.integrate(&abs);
        })
        .unwrap();
    let w1 = climate.water_budget();
    // Differences taken part by part, the surface tile by tile: the
    // ocean's 2e19 kg would swamp the total's last digit.
    let d_tiles: Vec<f64> = climate
        .surface
        .water()
        .iter()
        .zip(&tiles0)
        .map(|(a, b)| a - b)
        .collect();
    let imbalance = (w1.vapour - w0.vapour)
        + (w1.condensate - w0.condensate)
        + climate.integrate(&d_tiles)
        + (w1.pending - w0.pending)
        - (w1.truncation - w0.truncation);
    eprintln!(
        "start {w0:?}\nend   {w1:?}\ngross exchange {gross:.4e} kg, imbalance {imbalance:.3e} kg ({:.2e}); skin {t_min:.1}–{t_max:.1} K",
        imbalance / gross
    );
    assert!(gross > 0.0);
    assert!((imbalance / gross).abs() < 1e-9);
    let heat1 = surface_heat(&climate);
    let d_heat: Vec<f64> = (0..heat1.len())
        .map(|i| (heat1[i].0 - heat0[i].0) - stored[i] - (heat1[i].1 - heat0[i].1))
        .collect();
    let heat_residual = climate.integrate(&d_heat);
    eprintln!(
        "surface heat residual {heat_residual:.3e} J of {gross_heat:.3e} J ({:.2e})",
        heat_residual / gross_heat
    );
    assert!((heat_residual / gross_heat).abs() < 1e-9);
    let e = climate.energy_budget();
    let w = |x: f64| x / (4.0 * PI * climate.atmosphere.planet().radius.powi(2) * 86_400.0);
    eprintln!(
        "energy, day-mean global W/m²: top {:.4}, ΔE_a {:.4}, ΔH_s {:.4}, R_s {:.4}, T {:.4}, ΔL {:.4}, ΔC {:.4}, ΔD {:.4}, S {:.4}, ΔW_h {:.4}",
        w(e.top), w(e.atmosphere), w(e.surface), w(e.surface_radiation), w(e.turbulent),
        w(e.latent), w(e.correction), w(e.truncation), w(e.storage), w(e.water_enthalpy)
    );
    eprintln!(
        "residuals W/m²: atmosphere {:.4}, surface {:.3e} ({:.2e} of stored), exchange {:.4}, planet {:.4}",
        w(e.atmosphere_residual()),
        w(e.surface_residual()),
        e.surface_residual() / gross_heat,
        w(e.exchange()),
        w(e.planet_residual())
    );
    assert!(w(e.atmosphere_residual()).abs() < 1.0);
    assert!((e.surface_residual() / gross_heat).abs() < 1e-9);
    assert!(w(e.exchange()).abs() < 5.0);
    // The same books with the air's water in the surface's reference
    // (liquid at the triple point): no L_v (P − E) term left between them.
    eprintln!(
        "reference W/m²: ΔW_R {:.4}, sensible {:.4}, evaporation h {:.4}, precipitation h {:.4}, dry-air term {:.4}; residuals atmosphere {:.4}, exchange {:.4}, planet {:.4}",
        w(e.water_reference), w(e.sensible), w(e.evaporation_enthalpy),
        w(e.precipitation_enthalpy), w(e.water_mass),
        w(e.atmosphere_reference_residual()),
        w(e.reference_exchange()),
        w(e.planet_reference_residual())
    );
    assert!(w(e.atmosphere_reference_residual()).abs() < 1.0);
    assert!(w(e.reference_exchange()).abs() < 5.0);
    assert!(t_min > 180.0 && t_max < 340.0);
}
