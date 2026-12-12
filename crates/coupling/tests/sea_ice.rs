//! Sea ice on a slab ocean. Model card: `docs/models/sea-ice.md`
//! (tolerances pre-registered there).

use std::f64::consts::PI;

use worldsim_constants::exact;
use worldsim_coupling::analytic::{NeumannMelting, NeumannPhase};
use worldsim_coupling::sea_ice::{IceConductivity, SeaIceSlab};
use worldsim_coupling::snow::{sturm_conductivity, SnowPack};
use worldsim_coupling::surface::SurfaceForcing;
use worldsim_thermo::sea_ice::bulk_enthalpy_si;
use worldsim_thermo::seawater::{freezing_temperature_si, STANDARD_PRESSURE};

const DAY: f64 = 86_400.0;
const P0: f64 = STANDARD_PRESSURE;

/// Forcing that holds the surface at `t_air` (a stiff sensible-heat
/// coupling) with no radiation or evaporation: a Dirichlet condition.
fn clamp_surface(t_skin: f64, t_air: f64) -> SurfaceForcing {
    let g = 1e7;
    SurfaceForcing {
        pressure: P0,
        shortwave_down: 0.0,
        longwave_down: 0.0,
        sensible: g * (t_skin - t_air),
        evaporation: 0.0,
        dsensible_dts: g,
        devaporation_dqs: 0.0,
        rain: 0.0,
        snow: 0.0,
        air_temperature: t_air,
        wind_speed: 0.0,
    }
}

/// Ice grown on fresh water at its melting point from a surface held at
/// −20 °C, with constant conductivity: the one-phase Neumann (Stefan)
/// solution in mass coordinates, Z(t) = 2λ√(D t), D = ρk/c.
fn stefan_error(layers: usize, dt: f64) -> f64 {
    let t_m = freezing_temperature_si(0.0, P0).unwrap();
    let t_air = t_m - 20.0;
    let k = 2.2;
    // Ice density and heat capacity at the mean temperature of the ice;
    // the latent heat at the melting point (IAPWS-95/09 liquid − IAPWS-06).
    let t_mean = 0.5 * (t_m + t_air);
    let h = |t: f64| bulk_enthalpy_si(0.0, t, P0).unwrap();
    let c = (h(t_mean + 0.5) - h(t_mean - 0.5)) / 1.0;
    let rho = worldsim_coupling::sea_ice::ice_density(t_mean).unwrap();
    let latent = h(t_m + 1e-9) - h(t_m - 1e-9);
    let ice = NeumannPhase { k: rho * k, c };
    // Temperatures mirrored (T → −T) to turn freezing into melting.
    let n = NeumannMelting::new(ice, ice, latent, -t_air, -t_m, -t_m);
    let t0 = 2.0 * DAY;
    let profile = |m: f64| -n.temperature(m, t0);
    let mut s = SeaIceSlab::new(10.0, 0.0, t_m + 0.0).unwrap();
    s = s.with_ice(n.front(t0), layers, profile).unwrap();
    s.conductivity = IceConductivity::Constant(k);
    let t_end = 22.0 * DAY;
    let steps = ((t_end - t0) / dt).round() as usize;
    for _ in 0..steps {
        let f = clamp_surface(s.t_skin(), t_air);
        s.step(dt, &f).unwrap();
    }
    let exact_mass = n.front(t_end);
    (s.ice_mass() - exact_mass) / exact_mass
}

#[test]
fn ice_growth_follows_the_stefan_solution() {
    // Pre-registered: ice mass within 1 % after 20 days of growth
    // (the analytic solution takes c_p of ice at the mean temperature;
    // IAPWS-06 c_p varies by ~4 % over the range).
    let e = stefan_error(10, 3600.0);
    eprintln!("ice mass error {:+.3}%", 100.0 * e);
    assert!(e.abs() < 0.01);
}

/// Seasonal forcing for the annual-cycle test: sun, sky long-wave and air
/// temperature as sinusoids, bulk fluxes with fixed transfer coefficients
/// as a stand-in for the atmosphere.
fn season(day: f64, t_skin: f64, q_s: f64, dqs: f64) -> SurfaceForcing {
    let phase = 2.0 * PI * (day - 172.0) / 365.0; // warmest near day 172 + lag
    let t_air = 263.15 + 16.0 * phase.cos();
    let sw = (170.0 + 170.0 * phase.cos()).max(0.0);
    let lw = 0.75 * exact::stefan_boltzmann() * t_air.powi(4);
    let rho_cu = 1.3 * 1.3e-3 * 5.0;
    let q_air = 0.8 * worldsim_coupling::surface::saturation_humidity(t_air, P0).0;
    let _ = dqs;
    SurfaceForcing {
        pressure: P0,
        shortwave_down: sw,
        longwave_down: lw,
        sensible: rho_cu * 1005.0 * (t_skin - t_air),
        evaporation: rho_cu * (q_s - q_air),
        dsensible_dts: rho_cu * 1005.0,
        devaporation_dqs: rho_cu,
        rain: 1e-5,
        snow: 5e-6,
        air_temperature: t_air,
        wind_speed: 5.0,
    }
}

/// Two seasonal cycles; with `snow_as_rain` the snowfall arrives as rain
/// (no snow cover). Returns the largest ice thickness and the ice-free
/// days of year 2, after checking the budgets.
fn annual_cycle(snow_as_rain: bool) -> (f64, usize) {
    let mut s = SeaIceSlab::new(30.0, 0.034, 274.0).unwrap();
    let salt = s.salt();
    let m0 = s.total_mass();
    let dt = 3.0 * 3600.0;
    let mut water = 0.0;
    let mut max_thick = 0.0f64;
    let mut max_snow = 0.0f64;
    let mut open_days_year2 = 0usize;
    let mut worst = 0.0f64;
    let h0 = s.enthalpy();
    let (mut stored, mut gross) = (0.0, 0.0);
    let steps_per_day = (DAY / dt) as usize;
    for n in 0..(2 * 365 * steps_per_day) {
        let day = n as f64 * dt / DAY;
        let v = s.view(P0).unwrap();
        let mut f = season(day, v.t_skin, v.q_surface, v.dqs_dts);
        if snow_as_rain {
            f.rain += f.snow;
            f.snow = 0.0;
        }
        let x = s.step(dt, &f).unwrap();
        let lw_net = f.longwave_down - x.longwave_up;
        let residual =
            x.shortwave_absorbed + lw_net - x.sensible - x.latent - x.snowmelt - x.storage;
        worst = worst.max(residual.abs());
        stored += dt * x.storage;
        gross += dt * x.storage.abs();
        water += dt * (f.rain + f.snow - x.evaporation);
        max_thick = max_thick.max(s.ice_thickness().unwrap());
        max_snow = max_snow.max(s.snow.depth());
        if s.ice_covered() {
            // Under ice the slab sits at its freezing point.
            let t_f = freezing_temperature_si(s.absolute_salinity(), P0).unwrap();
            assert!((s.slab_temperature().unwrap() - t_f).abs() < 1e-6);
        }
        if day > 365.0 && !s.ice_covered() && n % steps_per_day == 0 {
            open_days_year2 += 1;
        }
    }
    eprintln!(
        "snow as rain {snow_as_rain}: max ice {max_thick:.3} m, max snow {max_snow:.3} m, open days in year 2: {open_days_year2}, worst skin residual {worst:.1e} W/m2"
    );
    assert_eq!(s.salt(), salt);
    assert!((s.total_mass() - m0 - water).abs() < 1e-9 * m0);
    let heat = s.enthalpy() - h0 - stored - s.water_enthalpy();
    eprintln!("heat ledger residual {heat:.3e} J/m2 of {gross:.3e} J/m2 stored, H0 {h0:.3e}");
    assert!(heat.abs() < 1e-12 * (gross + h0.abs()));
    // Pre-registered: skin balance closed to 1e-6 W m⁻² (Newton tolerance)
    // with storage measured from the total enthalpy change.
    assert!(worst < 1e-6);
    assert!(max_thick > 0.2 && open_days_year2 > 0);
    (max_thick, open_days_year2)
}

#[test]
fn annual_cycle_conserves_energy_water_and_salt() {
    let (bare, _) = annual_cycle(true);
    let (snowy, _) = annual_cycle(false);
    // Pre-registered: a snow cover insulates the ice, so less ice grows.
    assert!(snowy < bare, "{snowy} vs {bare}");
}

/// Thick ice under a snow layer, surface held at −30 °C, base at the
/// freezing point: once the profile is steady, the base grows at the rate
/// the series resistance of snow and ice conducts, ṁ (h_f − h_Ih(T_b)) =
/// ΔT / (Σ D_s/k_s + Σ D_i/k_i).
#[test]
fn snow_on_ice_conducts_in_series() {
    let t_m = freezing_temperature_si(0.0, P0).unwrap();
    let t_air = t_m - 30.0;
    let k_ice = 2.2;
    let mut s = SeaIceSlab::new(50.0, 0.0, t_m).unwrap();
    s = s
        .with_ice(1800.0, 20, |m| t_air + (t_m - t_air) * m / 1800.0)
        .unwrap();
    s.conductivity = IceConductivity::Constant(k_ice);
    let mut snow = SnowPack::uniform(90.0, 3, 300.0, 1e-4, |_| t_air).unwrap();
    snow.compaction = false;
    snow.grain_growth = false;
    snow.emissivity = 0.0;
    s.snow = snow;
    let g = 1e7;
    let dt = 3600.0;
    for _ in 0..(60.0 * DAY / dt) as usize {
        let mut f = clamp_surface(s.view(P0).unwrap().t_skin, t_air);
        f.sensible = g * (s.snow.t_skin() - t_air);
        s.step(dt, &f).unwrap();
    }
    let before = s.ice_mass();
    let mut f = clamp_surface(s.snow.t_skin(), t_air);
    f.sensible = g * (s.snow.t_skin() - t_air);
    s.step(dt, &f).unwrap();
    let grown = s.ice_mass() - before;
    let t_b = freezing_temperature_si(s.absolute_salinity(), P0).unwrap();
    let latent = bulk_enthalpy_si(0.0, t_b + 1e-9, P0).unwrap()
        - worldsim_thermo::ice::ice_ih(
            worldsim_units::prelude::ThermodynamicTemperature::new::<
                worldsim_units::si::thermodynamic_temperature::kelvin,
            >(t_b),
            worldsim_units::prelude::Pressure::new::<worldsim_units::si::pressure::pascal>(P0),
        )
        .unwrap()
        .enthalpy()
        .get::<worldsim_units::si::available_energy::joule_per_kilogram>();
    let flux = grown * latent / dt;
    let r_snow: f64 = s
        .snow
        .thicknesses()
        .iter()
        .zip(s.snow.densities())
        .map(|(d, rho)| d / sturm_conductivity(rho))
        .sum();
    // Ice thickness from its mass and the IAPWS-06 density of each cell.
    let r_ice: f64 = s
        .ice_cell_masses()
        .iter()
        .zip(s.ice_temperatures().unwrap())
        .map(|(m, t)| m / worldsim_coupling::sea_ice::ice_density(t).unwrap() / k_ice)
        .sum();
    let expect = (t_b - t_air) / (r_snow + r_ice + 1.0 / g);
    eprintln!("base growth flux {flux:.6} vs series conduction {expect:.6} W/m²");
    assert!(((flux - expect) / expect).abs() < 1e-3);
}
