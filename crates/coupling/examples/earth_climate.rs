//! The present-day Earth climate run: the Earth atmosphere with ecCKD gas
//! optics (clear sky), present-day gases, over continents, ice sheets,
//! slab ocean and sea ice. Writes daily global diagnostics and, at the
//! end, zonal means.
//!
//! cargo run --release -p worldsim-coupling --example earth_climate -- \
//!     TRUNC LEVELS DAYS DT_SECONDS OUT_DIR
//!
//! Model card: `docs/models/climate-loop.md` ("Present-day Earth").

use std::f64::consts::PI;
use std::fmt::Write as _;
use std::time::Instant;

use worldsim_coupling::atmosphere_surface::SurfaceTile;
use worldsim_coupling::climate::Climate;
use worldsim_coupling::earth::{
    ape_control_sst, land_fraction_at, present_day_surface, surface_fractions, PresentDayAir,
    PresentDayGases, SurfaceSetup,
};
use worldsim_coupling::surface::latent_heat;
use worldsim_fluids::cloud_cover::XuRandall;
use worldsim_fluids::earth;
use worldsim_fluids::primitive::PrimitiveEquations;
use worldsim_fluids::radiative_heating::RadiativeHeating;
use worldsim_radiation::ckd_model::{CkdLongwave, CkdShortwave};
use worldsim_radiation::column::{ColumnRadiation, Surface};
use worldsim_radiation::solar::julian_date;
use worldsim_thermo::humid_air;

fn arg<T: std::str::FromStr>(i: usize, default: T) -> T {
    std::env::args()
        .nth(i)
        .and_then(|s| s.parse().ok())
        .unwrap_or(default)
}

fn main() {
    let trunc: usize = arg(1, 21);
    let levels: usize = arg(2, 20);
    let days: f64 = arg(3, 30.0);
    let dt: f64 = arg(4, 3600.0);
    let out: String = arg(5, "earth_climate".to_string());
    std::fs::create_dir_all(&out).unwrap();

    let gases = PresentDayGases::new();
    let [co2, ch4, n2o] = gases.well_mixed;
    let o3 = gases.clone();
    let radiation = RadiativeHeating::new(
        ColumnRadiation::new(CkdLongwave::default(), CkdShortwave::default()),
        julian_date(2000, 3, 20, 0, 0, 0.0),
        dt,
        // Used only where no surface is coupled (never here).
        Surface {
            albedo_direct: 0.06,
            albedo_diffuse: 0.06,
            emissivity: 1.0,
        },
        |lat: f64, _| ape_control_sst(lat),
    )
    .with_gases(co2, ch4, n2o, move |p, lat| o3.ozone(p, lat));
    // Clouds (Xu–Randall cover, IFS effective radii, Tripleclouds) unless
    // EARTH_CLEAR_SKY is set; continental or maritime droplets from the
    // land map.
    let radiation = if std::env::var_os("EARTH_CLEAR_SKY").is_some() {
        radiation
    } else {
        radiation.with_clouds(XuRandall::default(), Some(Box::new(land_fraction_at)), None)
    };

    let half = PrimitiveEquations::uniform_levels(levels);
    let mut m = earth::atmosphere(trunc, &half).with_forcing(radiation);
    // Start: resting air at 1000 hPa. EARTH_START=formula gives the
    // idealised start of the first runs (pole-to-equator contrast, 80 %
    // relative humidity below σ = 0.3, aqua-planet control SST); the
    // default takes air temperature, humidity and surface temperature from
    // the RFMIP present-day zonal means.
    let formula = std::env::var("EARTH_START").is_ok_and(|v| v == "formula");
    let air = PresentDayAir::new();
    let t_formula = |lat: f64, s: f64| (300.0 - 40.0 * lat.sin().powi(2)) * s.powf(0.19);
    let t_air = |lat: f64, s: f64| {
        if formula {
            t_formula(lat, s)
        } else {
            air.temperature(s * 1.0e5, lat)
        }
    };
    m.initialize(|_, _| [1.0e5, 0.0], |_, lat, s| [0.0, 0.0, t_air(lat, s)]);
    m.initialize_humidity(|_, lat, s| {
        if !formula {
            air.specific_humidity(s * 1.0e5, lat)
        } else if s < 0.3 {
            0.0
        } else {
            let tt = t_formula(lat, s);
            0.8 * humid_air::saturation_specific_humidity_si(tt, s * 1.0e5, tt < 273.16)
        }
    });
    let t_skin = |lat: f64| {
        if formula {
            ape_control_sst(lat)
        } else {
            air.surface_temperature(lat)
        }
    };
    let (land_frac, _) = surface_fractions(m.transform());
    let surface = present_day_surface(m.transform(), &SurfaceSetup::default(), |lat, _| {
        t_skin(lat)
    })
    .unwrap();
    let is_land: Vec<f64> = surface
        .tiles
        .iter()
        .map(|t| matches!(t, SurfaceTile::Land { .. }) as u8 as f64)
        .collect();
    let mut c = Climate::new(m, surface);
    let area = 4.0 * PI * c.atmosphere.planet().radius.powi(2);
    let land_area = c.integrate(&is_land);
    eprintln!(
        "T{trunc} L{levels}, {} columns; land tiles {:.1} % of the area (map land {:.1} %)",
        is_land.len(),
        100.0 * land_area / area,
        100.0 * c.integrate(&land_frac) / area
    );

    let w0 = c.water_budget();
    let tiles0 = c.surface.water();
    let mut csv = String::from(
        "day,t_skin_global_K,t_skin_land_K,t_skin_ocean_K,t_skin_min_K,t_skin_max_K,precip_mm_d,evap_mm_d,olr_W_m2,asr_W_m2,net_toa_W_m2,sfc_net_rad_W_m2,sensible_W_m2,sea_ice_nh_1e6km2,sea_ice_sh_1e6km2,snow_land_kg_m2,r_atmos_W_m2,r_surface_W_m2,exchange_W_m2,exchange_less_Lv_P_minus_E_W_m2,planet_W_m2,r_atmos_ref_W_m2,exchange_ref_W_m2,planet_ref_W_m2,water_rel,wall_s\n",
    );
    let lv = latent_heat(273.16);
    let steps_per_day = (86_400.0 / dt).round() as usize;
    let nlon = c.atmosphere.transform().nlon();
    let mus = c.atmosphere.transform().sin_latitudes().to_vec();
    let mut e_prev = c.energy_budget();
    let start = Instant::now();
    let n_days = days.round() as usize;
    // The air of every column before the latest step, to report the
    // column if a step fails.
    type Snapshot = Vec<(f64, [Vec<f64>; 6])>;
    let snap = |c: &Climate| -> Snapshot {
        c.atmosphere.map_columns(|col| {
            (
                col.ps,
                [
                    col.t.to_vec(),
                    col.q.to_vec(),
                    col.cloud_water.to_vec(),
                    col.cloud_ice.to_vec(),
                    col.u.to_vec(),
                    col.v.to_vec(),
                ],
            )
        })
    };
    let mut before = snap(&c);
    for day in 1..=n_days {
        let mut acc = [0.0; 6];
        let (mut tmin, mut tmax) = (f64::MAX, f64::MIN);
        let result = c.advance(86_400.0, dt, |c| {
            let x = c.atmosphere.surface_exchange();
            let f = |g: &dyn Fn(&worldsim_fluids::primitive::SurfaceExchange) -> f64| {
                c.integrate(&x.iter().map(g).collect::<Vec<_>>()) / area
            };
            acc[0] += f(&|e| e.rain + e.snow);
            acc[1] += f(&|e| e.evaporation);
            acc[2] += f(&|e| e.toa_lw_up - e.toa_lw_down);
            acc[3] += f(&|e| e.toa_sw_down - e.toa_sw_up);
            acc[4] += f(&|e| e.sw_down - e.sw_up + e.lw_down - e.lw_up);
            acc[5] += f(&|e| e.sensible_heat);
            let (mut lo, mut hi) = (f64::MAX, f64::MIN);
            for e in c.surface.last_exchange().iter().flatten() {
                lo = lo.min(e.t_skin);
                hi = hi.max(e.t_skin);
            }
            tmin = tmin.min(lo);
            tmax = tmax.max(hi);
            if std::env::var_os("EARTH_VERBOSE").is_some() {
                let ps = c.atmosphere.surface_pressure();
                let (pl, ph) = ps
                    .iter()
                    .fold((f64::MAX, f64::MIN), |(a, b), &p| (a.min(p), b.max(p)));
                eprintln!(
                    "step {} t={:.0} s skin {lo:.2}..{hi:.2} K ps {:.0}..{:.0} Pa wall {:.1} s",
                    c.steps(),
                    c.time(),
                    pl,
                    ph,
                    start.elapsed().as_secs_f64()
                );
            }
            before = snap(c);
        });
        if let Err(err) = result {
            eprintln!("step {} failed: {err:?}", c.steps() + 1);
            for (i, x) in c.atmosphere.surface_exchange().iter().enumerate() {
                let bad = [
                    x.rain,
                    x.snow,
                    x.evaporation,
                    x.sensible_heat,
                    x.sw_down,
                    x.lw_down,
                ];
                if bad.iter().any(|v| !v.is_finite()) {
                    let (ps, f) = &before[i];
                    eprintln!(
                        "column {i} (lat {:.2}°, lon {:.2}°): exchange {x:?}\nair before the step: ps {ps:?}\nT {:?}\nq {:?}\nq_c {:?}\nq_i {:?}\nu {:?}\nv {:?}",
                        mus[i / nlon].asin().to_degrees(),
                        c.atmosphere.transform().longitude(i % nlon).to_degrees(),
                        f[0], f[1], f[2], f[3], f[4], f[5]
                    );
                }
            }
            std::process::exit(1);
        }
        let n = steps_per_day as f64;
        let ts: Vec<f64> = c
            .surface
            .tiles
            .iter()
            .map(|t| match t {
                SurfaceTile::Land { column, .. } => column.t_skin(),
                SurfaceTile::Ocean { slab, .. } => slab.t_skin(),
            })
            .collect();
        let tw: Vec<f64> = ts.iter().zip(&is_land).map(|(t, l)| t * l).collect();
        let t_global = c.integrate(&ts) / area;
        let t_land = c.integrate(&tw) / land_area;
        let t_ocean = (t_global * area - t_land * land_area) / (area - land_area);
        let mut ice_n = vec![0.0; ts.len()];
        let mut ice_s = vec![0.0; ts.len()];
        let mut snow = vec![0.0; ts.len()];
        for (q, t) in c.surface.tiles.iter().enumerate() {
            match t {
                SurfaceTile::Ocean { slab, .. } if slab.ice_covered() => {
                    if mus[q / nlon] > 0.0 {
                        ice_n[q] = 1.0;
                    } else {
                        ice_s[q] = 1.0;
                    }
                }
                SurfaceTile::Land { column, .. } => snow[q] = column.snow.mass(),
                _ => {}
            }
        }
        let e = c.energy_budget();
        let per = |a: f64, b: f64| (a - b) / (area * 86_400.0);
        let w1 = c.water_budget();
        let d_tiles: Vec<f64> = c
            .surface
            .water()
            .iter()
            .zip(&tiles0)
            .map(|(a, b)| a - b)
            .collect();
        let imbalance = (w1.vapour - w0.vapour)
            + (w1.condensate - w0.condensate)
            + c.integrate(&d_tiles)
            + (w1.pending - w0.pending)
            - (w1.truncation - w0.truncation);
        let line = format!(
            "{day},{t_global:.3},{t_land:.3},{t_ocean:.3},{tmin:.2},{tmax:.2},{:.4},{:.4},{:.3},{:.3},{:.3},{:.3},{:.3},{:.4},{:.4},{:.3},{:.4},{:.3e},{:.4},{:.4},{:.4},{:.4},{:.4},{:.4},{:.3e},{:.0}",
            acc[0] / n * 86_400.0,
            acc[1] / n * 86_400.0,
            acc[2] / n,
            acc[3] / n,
            (acc[3] - acc[2]) / n,
            acc[4] / n,
            acc[5] / n,
            c.integrate(&ice_n) / 1e12,
            c.integrate(&ice_s) / 1e12,
            c.integrate(&snow) / land_area,
            per(e.atmosphere_residual(), e_prev.atmosphere_residual()),
            per(e.surface_residual(), e_prev.surface_residual()),
            per(e.exchange(), e_prev.exchange()),
            // The air holds vapour without its latent heat, so a day that
            // rains out more than it evaporates shows L_v (P − E) here.
            per(e.exchange(), e_prev.exchange()) - lv * (acc[0] - acc[1]) / n,
            per(e.planet_residual(), e_prev.planet_residual()),
            per(
                e.atmosphere_reference_residual(),
                e_prev.atmosphere_reference_residual()
            ),
            per(e.reference_exchange(), e_prev.reference_exchange()),
            per(
                e.planet_reference_residual(),
                e_prev.planet_reference_residual()
            ),
            imbalance / w1.vapour,
            start.elapsed().as_secs_f64()
        );
        eprintln!("{line}");
        csv.push_str(&line);
        csv.push('\n');
        std::fs::write(format!("{out}/daily.csv"), &csv).unwrap();
        e_prev = e;
    }

    // Zonal means of the last day's state.
    let x = c.atmosphere.surface_exchange().to_vec();
    let mut z =
        String::from("lat_deg,t_skin_K,precip_mm_d,evap_mm_d,olr_W_m2,asr_W_m2,land_fraction\n");
    for (j, &mu) in mus.iter().enumerate() {
        let r = j * nlon..(j + 1) * nlon;
        let mean = |v: &dyn Fn(usize) -> f64| r.clone().map(v).sum::<f64>() / nlon as f64;
        let _ = writeln!(
            z,
            "{:.3},{:.3},{:.4},{:.4},{:.3},{:.3},{:.3}",
            mu.asin().to_degrees(),
            mean(&|q| match &c.surface.tiles[q] {
                SurfaceTile::Land { column, .. } => column.t_skin(),
                SurfaceTile::Ocean { slab, .. } => slab.t_skin(),
            }),
            mean(&|q| (x[q].rain + x[q].snow) * 86_400.0),
            mean(&|q| x[q].evaporation * 86_400.0),
            mean(&|q| x[q].toa_lw_up - x[q].toa_lw_down),
            mean(&|q| x[q].toa_sw_down - x[q].toa_sw_up),
            mean(&|q| is_land[q]),
        );
    }
    std::fs::write(format!("{out}/zonal.csv"), z).unwrap();

    // Zonal-mean temperature and humidity per level at the end.
    let sigma = c.atmosphere.full_levels();
    let mut p = String::from("sigma,lat_deg,t_K,q_kg_kg\n");
    for (k, s) in sigma.iter().enumerate() {
        let l = c.atmosphere.level(k);
        for (j, &mu) in mus.iter().enumerate() {
            let r = j * nlon..(j + 1) * nlon;
            let t: f64 = l.temperature[r.clone()].iter().sum::<f64>() / nlon as f64;
            let q: f64 = l.humidity[r].iter().sum::<f64>() / nlon as f64;
            let _ = writeln!(p, "{s:.4},{:.3},{t:.3},{q:.4e}", mu.asin().to_degrees());
        }
    }
    std::fs::write(format!("{out}/profiles.csv"), p).unwrap();
}
