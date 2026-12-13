//! Layered snowpack. Model card: `docs/models/snow.md` (tolerances
//! pre-registered there).

use std::f64::consts::PI;

use worldsim_constants::{exact, typed};
use worldsim_coupling::conduction::ConductionMaterial;
use worldsim_coupling::snow::{
    band_albedos, extinction, sturm_conductivity, viscosity, wet_grain_growth, AirState,
    SnowConductivity, SnowPack, Substrate, BAND_WEIGHTS,
};
use worldsim_coupling::surface::{saturation_humidity, LandColumn, SoilLayer, SurfaceForcing};
use worldsim_thermo::ice::ice_ih;
use worldsim_thermo::sea_ice::bulk_enthalpy_si;
use worldsim_thermo::seawater::{freezing_temperature_si, gibbs_si, STANDARD_PRESSURE as P0};
use worldsim_units::prelude::*;
use worldsim_units::si::{
    acceleration::meter_per_second_squared, available_energy::joule_per_kilogram, pressure::pascal,
    thermodynamic_temperature::kelvin,
};

const DAY: f64 = 86_400.0;

fn t_m() -> f64 {
    freezing_temperature_si(0.0, P0).unwrap()
}

fn h_ice(t: f64) -> f64 {
    ice_ih(
        ThermodynamicTemperature::new::<kelvin>(t),
        Pressure::new::<pascal>(P0),
    )
    .unwrap()
    .enthalpy()
    .get::<joule_per_kilogram>()
}

fn ice_rho(t: f64) -> f64 {
    1.0 / ice_ih(
        ThermodynamicTemperature::new::<kelvin>(t),
        Pressure::new::<pascal>(P0),
    )
    .unwrap()
    .specific_volume()
    .get::<worldsim_units::si::specific_volume::cubic_meter_per_kilogram>()
}

/// No radiation, no turbulent exchange.
fn calm() -> SurfaceForcing {
    SurfaceForcing {
        pressure: P0,
        shortwave_down: 0.0,
        longwave_down: 0.0,
        sensible: 0.0,
        evaporation: 0.0,
        dsensible_dts: 0.0,
        devaporation_dqs: 0.0,
        rain: 0.0,
        snow: 0.0,
        air_temperature: 263.15,
        wind_speed: 0.0,
    }
}

const STILL: AirState = AirState {
    temperature: 263.15,
    wind_speed: 0.0,
};

/// A pack that exchanges nothing with the air (ε = 0, calm).
fn isolated(mut s: SnowPack) -> SnowPack {
    s.emissivity = 0.0;
    s.grain_growth = false;
    s
}

#[test]
fn settling_matches_independent_integration() {
    let (mass, rho0, t) = (100.0, 150.0, 263.15);
    let g = typed::standard_gravity().get::<meter_per_second_squared>();
    let sigma = 0.5 * g * mass;
    let total = 100.0 * 3600.0;
    // Independent RK4 of dD/dt = −σ D/η(ρ = μ/D).
    let rate = |d: f64| -sigma * d / viscosity(t, mass / d, 0.0);
    let n = 100_000;
    let h = total / n as f64;
    let mut d = mass / rho0;
    for _ in 0..n {
        let k1 = rate(d);
        let k2 = rate(d + 0.5 * h * k1);
        let k3 = rate(d + 0.5 * h * k2);
        let k4 = rate(d + h * k3);
        d += h / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
    }
    let rho_ref = mass / d;

    let run = |steps: usize| {
        let mut s = isolated(SnowPack::uniform(mass, 1, rho0, 1e-4, |_| t).unwrap());
        let dt = total / steps as f64;
        for _ in 0..steps {
            s.step(dt, &calm(), STILL, Substrate::Insulated).unwrap();
        }
        s.densities()[0]
    };
    let one = run(1);
    let many = run(100);
    eprintln!("settled density {many:.6} vs RK4 {rho_ref:.6} (from {rho0})");
    assert!(((many - rho_ref) / rho_ref).abs() < 1e-6);
    assert!(((one - many) / many).abs() < 1e-12, "{one} vs {many}");
}

#[test]
fn steady_conduction_matches_series_resistance() {
    let (t_air, t_g) = (263.15, 253.15);
    let mut s = SnowPack::uniform(60.0, 3, 350.0, 1e-4, |_| 258.0).unwrap();
    s.add_snowfall(10.0, 258.0, 120.0).unwrap();
    s.compaction = false;
    s.grain_growth = false;
    s.emissivity = 0.0;
    let g = 1e7;
    let mut out = None;
    for _ in 0..(60.0 * DAY / 3600.0) as usize {
        let mut f = calm();
        f.sensible = g * (s.t_skin() - t_air);
        f.dsensible_dts = g;
        out = Some(
            s.step(3600.0, &f, STILL, Substrate::Temperature(t_g))
                .unwrap(),
        );
    }
    let out = out.unwrap();
    let r: f64 = s
        .thicknesses()
        .iter()
        .zip(s.densities())
        .map(|(d, rho)| d / sturm_conductivity(rho))
        .sum::<f64>()
        + 1.0 / g;
    let flux = (t_air - t_g) / r;
    eprintln!(
        "steady flux {:.9} vs {:.9} W/m² (densities {:?})",
        out.into_ground,
        flux,
        s.densities()
    );
    assert!(((out.into_ground - flux) / flux).abs() < 1e-6);
}

/// Final temperature of `mass` kg of ice with total enthalpy `h_total`.
fn ice_temperature(h_total: f64, mass: f64) -> f64 {
    let h = h_total / mass;
    let (mut lo, mut hi) = (200.0, t_m());
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if h_ice(mid) < h {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

#[test]
fn rain_refreezes_in_cold_snow() {
    let (m0, t0, rain, t_rain) = (50.0, 263.15, 2.0, 275.15);
    let mut s = isolated(SnowPack::uniform(m0, 5, 300.0, 1e-4, |_| t0).unwrap());
    s.compaction = false;
    let dt = 3600.0;
    let mut f = calm();
    f.rain = rain / dt;
    let air = AirState {
        temperature: t_rain,
        wind_speed: 0.0,
    };
    let mut runoff = s.step(dt, &f, air, Substrate::Insulated).unwrap().runoff;
    for _ in 0..(60.0 * DAY / dt) as usize {
        runoff += s
            .step(dt, &calm(), STILL, Substrate::Insulated)
            .unwrap()
            .runoff;
    }
    let h_total = m0 * h_ice(t0) + rain * bulk_enthalpy_si(0.0, t_rain, P0).unwrap();
    let t_ref = ice_temperature(h_total, m0 + rain);
    let ts = s.temperatures().unwrap();
    let worst = ts.iter().fold(0.0f64, |w, t| w.max((t - t_ref).abs()));
    eprintln!("refrozen pack at {ts:?} K, analytic {t_ref:.6} K, runoff {runoff}");
    assert_eq!(runoff, 0.0);
    assert!(s.liquid().unwrap().iter().all(|&l| l == 0.0));
    assert!(((s.mass() - (m0 + rain)) / s.mass()).abs() < 1e-12);
    assert!(worst < 1e-6, "{worst}");
}

#[test]
fn rain_beyond_holding_capacity_runs_off() {
    let (m0, rain) = (50.0, 20.0);
    let tm = t_m();
    let mut s = isolated(SnowPack::uniform(m0, 5, 300.0, 1e-4, |_| tm).unwrap());
    s.compaction = false;
    let dt = 3600.0;
    let mut f = calm();
    f.rain = rain / dt;
    let air = AirState {
        temperature: tm,
        wind_speed: 0.0,
    };
    let out = s.step(dt, &f, air, Substrate::Insulated).unwrap();
    let rho_w = 1.0 / gibbs_si(0.0, tm, P0).g_p;
    let rho_i = ice_rho(tm);
    let liquid = s.liquid().unwrap();
    let mut worst = 0.0f64;
    for ((l, d), rho) in liquid.iter().zip(s.thicknesses()).zip(s.densities()) {
        let cap = 0.05 * rho_w * d * (1.0 - rho / rho_i);
        worst = worst.max(((l - cap) / cap).abs());
    }
    let balance = (s.mass() + out.runoff - (m0 + rain)) / (m0 + rain);
    eprintln!(
        "retained {:?} kg/m², runoff {:.6} kg/m², worst capacity mismatch {worst:.1e}",
        liquid, out.runoff
    );
    assert!(out.runoff > 0.0);
    assert!(worst < 1e-9);
    assert!(balance.abs() < 1e-9);
}

#[test]
fn melt_rate_matches_surface_flux() {
    let (m0, q) = (100.0, 100.0);
    let tm = t_m();
    let mut s = SnowPack::uniform(m0, 5, 350.0, 1e-4, |_| tm).unwrap();
    s.compaction = false;
    s.grain_growth = false;
    let sigma = exact::stefan_boltzmann();
    let mut f = calm();
    f.longwave_down = sigma * tm.powi(4) + q;
    let dt = 1800.0;
    let steps = (2.0 * DAY / dt) as usize;
    let mut runoff = 0.0;
    for _ in 0..steps {
        runoff += s.step(dt, &f, STILL, Substrate::Insulated).unwrap().runoff;
    }
    let melted = runoff + s.liquid().unwrap().iter().sum::<f64>();
    let lf = bulk_enthalpy_si(0.0, tm, P0).unwrap() - h_ice(tm);
    let expect = q * steps as f64 * dt / lf;
    eprintln!("melted {melted:.9} vs {expect:.9} kg/m² (runoff {runoff:.3}, L_f {lf:.1})");
    assert!(((melted - expect) / expect).abs() < 1e-9);
}

#[test]
fn shortwave_partition_follows_exponential_absorption() {
    let (rho, d) = (250.0, 2e-4);
    let s = SnowPack::uniform(30.0, 3, rho, d, |_| 263.15).unwrap();
    let sw = 1000.0;
    let (absorbed, through) = s.shortwave_profile(sw);
    let a = band_albedos(d);
    let beta = extinction(rho, d);
    let dz = 10.0 / rho;
    let mut expect = [0.0; 3];
    let mut expect_through = 0.0;
    for k in 0..3 {
        let top = BAND_WEIGHTS[k] * (1.0 - a[k]) * sw;
        if beta[k].is_infinite() {
            expect[0] += top;
            continue;
        }
        for (i, e) in expect.iter_mut().enumerate() {
            let z = i as f64 * dz;
            *e += top * (-beta[k] * z).exp() * (1.0 - (-beta[k] * dz).exp());
        }
        expect_through += top * (-beta[k] * 3.0 * dz).exp();
    }
    let total: f64 = (0..3).map(|k| BAND_WEIGHTS[k] * (1.0 - a[k]) * sw).sum();
    let sum = absorbed.iter().sum::<f64>() + through;
    eprintln!(
        "absorbed {absorbed:?}, through {through:.3e}, albedo {:.4}",
        1.0 - total / sw
    );
    assert!(((sum - total) / total).abs() < 1e-12);
    for (x, e) in absorbed.iter().zip(expect) {
        assert!(((x - e) / e).abs() < 1e-12, "{x} vs {e}");
    }
    assert!((through - expect_through).abs() <= 1e-12 * total);
}

#[test]
fn wet_grains_grow_by_brun_law() {
    let (d0, theta, t): (f64, f64, f64) = (1e-4, 5.0, 10.0 * DAY);
    let v_rate = 1.28e-17 + 4.22e-19 * theta.powi(3);
    let expect = (d0.powi(3) + 6.0 * t * v_rate / PI).cbrt();
    let d = wet_grain_growth(d0, theta, t);
    let halves = wet_grain_growth(wet_grain_growth(d0, theta, 0.5 * t), theta, 0.5 * t);
    eprintln!("d_opt after 10 wet days at 5 %: {d:.4e} m");
    assert!(((d - expect) / expect).abs() < 1e-12);
    assert!(((halves - d) / d).abs() < 1e-12);
    assert_eq!(wet_grain_growth(d0, 0.0, t), d0);
}

/// A snow season on a soil column: snowfall, sun, cold nights, sublimation,
/// rain on snow and melt-out, with bulk fluxes standing in for the
/// atmosphere. Every step the net surface flux must equal the heat taken
/// up by snow and soil, and the water must balance.
#[test]
fn snow_season_on_soil_conserves_energy_and_water() {
    let soil = ConductionMaterial {
        conductivity: 1.0,
        density: 1250.0,
        specific_heat: 1000.0,
    };
    let mut land = LandColumn::new(
        &[
            SoilLayer {
                material: soil,
                thickness: 0.5,
                cells: 10,
            },
            SoilLayer {
                material: soil,
                thickness: 4.5,
                cells: 15,
            },
        ],
        |_| 278.15,
        0.2,
        0.95,
        0.3,
    );
    let dt = 1800.0;
    let days = 150.0;
    let rho_cu = 1.3 * 1.3e-3 * 4.0;
    let mut worst = 0.0f64;
    let mut precipitation = 0.0;
    let mut evaporation = 0.0;
    let w0 = land.water();
    let mut max_swe = 0.0f64;
    let mut max_depth = 0.0f64;
    for n in 0..(days * DAY / dt) as usize {
        let t = (n as f64 + 0.5) * dt;
        let day = t / DAY;
        // Winter until day 90, then spring warming.
        let season = if day < 90.0 {
            -8.0
        } else {
            -8.0 + 16.0 * (day - 90.0) / 30.0
        };
        let t_air = 273.15 + season.min(8.0) + 5.0 * (2.0 * PI * (day - 0.25)).sin();
        let sw = (500.0 * (2.0 * PI * (day - 0.25)).sin()).max(0.0) * (0.3 + 0.7 * day / days);
        let v = land.view(P0);
        let q_air = 0.8 * saturation_humidity(t_air, P0).0;
        let snowing = day < 80.0 && (day as usize) % 5 == 0;
        let raining = (95.0..96.0).contains(&day);
        let f = SurfaceForcing {
            pressure: P0,
            shortwave_down: sw,
            longwave_down: 0.8 * exact::stefan_boltzmann() * t_air.powi(4),
            sensible: rho_cu * 1005.0 * (v.t_skin - t_air),
            evaporation: rho_cu * (v.q_surface - q_air),
            dsensible_dts: rho_cu * 1005.0,
            devaporation_dqs: rho_cu,
            rain: if raining { 5.0 / DAY } else { 0.0 },
            snow: if snowing { 10.0 / DAY } else { 0.0 },
            air_temperature: t_air,
            wind_speed: 3.0,
        };
        let x = land.step(dt, &f).unwrap();
        let net = x.shortwave_absorbed + f.longwave_down - x.longwave_up - x.sensible - x.latent;
        worst = worst.max((net - x.storage).abs());
        precipitation += dt * (f.rain + f.snow);
        evaporation += dt * x.evaporation;
        max_swe = max_swe.max(land.snow.mass());
        max_depth = max_depth.max(land.snow.depth());
    }
    let dw = land.water() - w0 - (precipitation - evaporation);
    eprintln!(
        "max SWE {max_swe:.1} kg/m², max depth {max_depth:.3} m, final SWE {:.3}, worst energy residual {worst:.2e} W/m², water imbalance {dw:.2e} kg/m²",
        land.snow.mass()
    );
    assert!(max_swe > 50.0, "the season should build a pack");
    assert!(
        land.snow.is_empty(),
        "the pack should melt out by day {days}"
    );
    assert!(worst < 1e-6);
    assert!(dw.abs() < 1e-9 * precipitation);
}

/// Sturm's regression and the Crocus fresh density at reference points.
#[test]
fn regressions_at_reference_points() {
    // Sturm et al. 1997 eq. 4 at 0.3 g/cm³: 0.138 − 0.303 + 0.29097.
    assert!((sturm_conductivity(300.0) - 0.12597).abs() < 1e-12);
    assert!((sturm_conductivity(100.0) - 0.0464).abs() < 1e-12);
    let _ = SnowConductivity::Constant(0.3);
    // Crocus eq. 1: −5 °C, 4 m/s → 109 − 30 + 52 = 131 kg/m³.
    let rho = worldsim_coupling::snow::fresh_snow_density(268.15, 4.0);
    assert!((rho - 131.0).abs() < 1e-9);
    assert_eq!(
        worldsim_coupling::snow::fresh_snow_density(233.15, 0.0),
        50.0
    );
}

#[test]
fn a_vanishing_snowfall_joins_a_full_top_layer() {
    // Found by the first Earth run: 10⁻⁴⁶ kg m⁻² s⁻¹ of snow on a pack
    // whose top layer was full made a new layer of ~10⁻⁴² kg m⁻² with no
    // finite temperature. It must join the top layer instead, with its
    // mass and enthalpy.
    let mut s = SnowPack::uniform(100.0, 10, 300.0, 1e-4, |_| 260.0).unwrap();
    let (m0, h0, n0) = (s.mass(), s.enthalpy(), s.temperatures().unwrap().len());
    let h = s.add_snowfall(3600.0 * 1.3e-46, 250.0, 100.0).unwrap();
    let t = s.temperatures().unwrap();
    assert_eq!(t.len(), n0);
    assert!(t.iter().all(|x| x.is_finite()));
    assert_eq!(s.mass(), m0 + 3600.0 * 1.3e-46);
    assert_eq!(s.enthalpy(), h0 + h);
    // A fall of a tenth of the target still starts a layer of its own.
    s.add_snowfall(1.0, 250.0, 100.0).unwrap();
    assert_eq!(s.temperatures().unwrap().len(), n0 + 1);
}
