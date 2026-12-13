//! Land surface over ground (soil water, ice and heat). Model card:
//! `docs/models/surface-energy-balance.md`, "Land over ground" (tolerances
//! registered there).

use std::f64::consts::PI;

use worldsim_constants::exact;
use worldsim_coupling::ground::{Ground, GroundLayer};
use worldsim_coupling::soil::SoilTexture;
use worldsim_coupling::surface::{saturation_humidity, LandColumn, SurfaceForcing};
use worldsim_thermo::seawater::STANDARD_PRESSURE as P0;

const DAY: f64 = 86_400.0;

fn layers(soil: SoilTexture, top: (f64, usize), rest: (f64, usize)) -> [GroundLayer; 2] {
    let layer = |(thickness, cells): (f64, usize)| GroundLayer {
        thickness,
        cells,
        retention: soil.hydraulics(0.0).into(),
        thermal: soil.thermal(0.0),
    };
    [layer(top), layer(rest)]
}

fn loam() -> SoilTexture {
    SoilTexture::new(40.0, 20.0, 0.0)
}

/// Bulk transfer standing in for the atmosphere: ρ C_H U = `rho_cu`.
#[allow(clippy::too_many_arguments)]
fn forcing(
    land: &LandColumn,
    rho_cu: f64,
    t_air: f64,
    q_air: f64,
    sw: f64,
    lw: f64,
    rain: f64,
    snow: f64,
) -> SurfaceForcing {
    let v = land.view(P0);
    SurfaceForcing {
        pressure: P0,
        shortwave_down: sw,
        longwave_down: lw,
        sensible: rho_cu * 1005.0 * (v.t_skin - t_air),
        evaporation: rho_cu * (v.q_surface - q_air),
        dsensible_dts: rho_cu * 1005.0,
        devaporation_dqs: rho_cu,
        rain,
        snow,
        air_temperature: t_air,
        wind_speed: 3.0,
    }
}

/// Heat held by snow and ground, J m⁻².
fn heat(land: &LandColumn) -> f64 {
    land.heat_content() + land.snow.enthalpy()
}

/// The snow season of `snow.md` on loam ground: every step the skin
/// balance closes; water and heat budgets close over the season; and
/// meltwater soaks into the ground.
#[test]
fn snow_season_on_ground_closes_budgets_and_meltwater_soaks_in() {
    let ground = Ground::new(&layers(loam(), (0.5, 10), (2.5, 10)), |_| -1.0, |_| 278.15).unwrap();
    let mut land = LandColumn::with_ground(ground, 0.2, 0.95);
    let dt = 1800.0;
    let days = 150.0;
    let rho_cu = 1.3 * 1.3e-3 * 4.0;
    let mut worst = 0.0f64;
    let (mut precipitation, mut evaporation, mut stored) = (0.0, 0.0, 0.0);
    let (w0, e0) = (land.water(), heat(&land));
    let mut peak = (0.0f64, 0.0, 0.0);
    for n in 0..(days * DAY / dt) as usize {
        let t = (n as f64 + 0.5) * dt;
        let day = t / DAY;
        let season = if day < 90.0 {
            -8.0
        } else {
            -8.0 + 16.0 * (day - 90.0) / 30.0
        };
        let t_air = 273.15 + season.min(8.0) + 5.0 * (2.0 * PI * (day - 0.25)).sin();
        let sw = (500.0 * (2.0 * PI * (day - 0.25)).sin()).max(0.0) * (0.3 + 0.7 * day / days);
        let q_air = 0.8 * saturation_humidity(t_air, P0).0;
        let snowing = day < 80.0 && (day as usize) % 5 == 0;
        let raining = (95.0..96.0).contains(&day);
        let lw = 0.8 * exact::stefan_boltzmann() * t_air.powi(4);
        let f = forcing(
            &land,
            rho_cu,
            t_air,
            q_air,
            sw,
            lw,
            if raining { 5.0 / DAY } else { 0.0 },
            if snowing { 10.0 / DAY } else { 0.0 },
        );
        let x = land.step(dt, &f).unwrap();
        let net = x.shortwave_absorbed + lw - x.longwave_up - x.sensible - x.latent;
        worst = worst.max((net - x.storage).abs());
        precipitation += dt * (f.rain + f.snow);
        evaporation += dt * x.evaporation;
        stored += dt * x.storage;
        if land.snow.mass() > peak.0 {
            peak = (
                land.snow.mass(),
                land.ground_water() + land.drainage(),
                evaporation,
            );
        }
    }
    let dw = land.water() - w0 - (precipitation - evaporation);
    let de = heat(&land) - e0 - stored - land.water_enthalpy();
    let soaked = land.ground_water() + land.drainage() - peak.1;
    eprintln!(
        "peak SWE {:.1} kg/m², soaked in {soaked:.1} kg/m², runoff {:.2} kg/m², worst skin residual {worst:.2e} W/m², water imbalance {dw:.2e} kg/m², heat imbalance {de:.2e} J/m²",
        peak.0,
        land.runoff()
    );
    assert!(land.snow.is_empty(), "the pack should melt out");
    assert!(worst < 1e-6);
    assert!(dw.abs() < 1e-9 * precipitation);
    assert!(de.abs() < 1e-3);
    assert!(soaked >= 0.5 * peak.0);
}

/// Bare sand drying under clear-sky days: the Kelvin surface humidity
/// throttles evaporation as the top dries.
#[test]
fn drying_sand_evaporates_less() {
    let sand = SoilTexture::new(92.0, 3.0, 0.0);
    let ground = Ground::new(&layers(sand, (0.2, 20), (0.8, 16)), |_| -0.3, |_| 293.15).unwrap();
    let mut land = LandColumn::with_ground(ground, 0.25, 0.95);
    let dt = 1800.0;
    let rho_cu = 1.2 * 1.5e-3 * 4.0;
    let (w0, e0) = (land.water(), heat(&land));
    let (mut evaporation, mut stored, mut worst) = (0.0, 0.0, 0.0f64);
    let mut daily = [0.0; 10];
    for n in 0..(10.0 * DAY / dt) as usize {
        let t = (n as f64 + 0.5) * dt;
        let day = t / DAY;
        let t_air = 293.15 + 5.0 * (2.0 * PI * (day - 0.375)).sin();
        let sw = (800.0 * (2.0 * PI * (day - 0.25)).sin()).max(0.0);
        let f = forcing(&land, rho_cu, t_air, 0.006, sw, 330.0, 0.0, 0.0);
        let x = land.step(dt, &f).unwrap();
        let net = x.shortwave_absorbed + 330.0 - x.longwave_up - x.sensible - x.latent;
        worst = worst.max((net - x.storage).abs());
        evaporation += dt * x.evaporation;
        stored += dt * x.storage;
        daily[day as usize] += dt * x.evaporation;
    }
    let dw = land.water() - w0 + evaporation;
    let de = heat(&land) - e0 - stored - land.water_enthalpy();
    eprintln!(
        "daily evaporation {:?} kg/m², top head {:.1} m, skin residual {worst:.2e}, water {dw:.2e} kg/m², heat {de:.2e} J/m²",
        daily
            .iter()
            .map(|d| (d * 100.0f64).round() / 100.0)
            .collect::<Vec<_>>(),
        land.ground().unwrap().water().heads()[0]
    );
    assert!(daily[9] < 0.5 * daily[0]);
    assert!(worst < 1e-6);
    assert!(dw.abs() < 1e-9 * evaporation);
    assert!(de.abs() < 1e-3);
}

/// Rain on frozen and on thawed loam under cold air: frozen ground sheds
/// most of it.
#[test]
fn frozen_ground_sheds_rain() {
    let tm = Ground::melting_temperature().unwrap();
    let rain = 20e-3 / 3600.0 * 1000.0; // 20 mm/h, kg m⁻² s⁻¹
    let run = |t0: f64| {
        let ground = Ground::new(&layers(loam(), (0.2, 10), (0.8, 15)), |_| -0.5, |_| t0).unwrap();
        let mut land = LandColumn::with_ground(ground, 0.2, 0.95);
        let lw = 0.8 * exact::stefan_boltzmann() * t0.powi(4);
        for _ in 0..6 {
            let f = forcing(&land, 0.01, t0, 0.0, 0.0, lw, rain, 0.0);
            land.step(3600.0, &f).unwrap();
        }
        land.runoff()
    };
    let total = 6.0 * 3600.0 * rain;
    let (thawed, frozen) = (run(tm + 5.0), run(tm - 5.0));
    eprintln!("rain {total:.1} kg/m², runoff thawed {thawed:.2}, frozen {frozen:.2}");
    assert!(frozen > thawed && frozen > 0.5 * total);
}

#[test]
fn a_trace_of_snow_in_rain_melts_on_warm_ground() {
    // Found by the first Earth run: 10⁻¹³ kg m⁻² s⁻¹ of snow with 3×10⁻⁵
    // of rain on 280 K ground started a pack of 10⁻¹⁰ kg m⁻² that took
    // the rain and had no finite temperature. A fall below the minimum
    // pack melts on arrival, its latent heat taken from the skin; water
    // and heat close as for rain.
    let g = Ground::new(&layers(loam(), (0.3, 4), (1.7, 4)), |_| -1.0, |z| 280.0 - z).unwrap();
    let mut land = LandColumn::with_ground(g, 0.265, 0.95);
    let w0 = land.water();
    let h0 = heat(&land);
    let dt = 3600.0;
    let (mut fallen, mut stored, mut evaporated) = (0.0, 0.0, 0.0);
    for i in 0..24 {
        let snow = if i % 2 == 0 { 1.28e-13 } else { 2.0e-7 };
        let f = forcing(&land, 0.01, 275.2, 0.004, 405.0, 242.0, 3.2e-5, snow);
        let out = land.step(dt, &f).unwrap();
        assert!(land.snow.is_empty());
        assert!((out.snowmelt - 333_550.0 * snow).abs() < 1e3 * snow);
        fallen += dt * (3.2e-5 + snow);
        evaporated += dt * out.evaporation;
        stored += dt * out.storage;
    }
    let dw = land.water() - w0 - (fallen - evaporated);
    let de = heat(&land) - h0 - stored - land.water_enthalpy();
    eprintln!("water {dw:.3e} kg/m², heat {de:.3e} J/m²");
    assert!(dw.abs() < 1e-9 * fallen);
    assert!(de.abs() < 1e-3);
}
