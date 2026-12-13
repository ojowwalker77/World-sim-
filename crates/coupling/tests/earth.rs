//! Present-day Earth inputs. Model card: `docs/models/climate-loop.md`
//! ("Present-day Earth").

use std::f64::consts::PI;

use worldsim_coupling::atmosphere_surface::SurfaceTile;
use worldsim_coupling::earth::{
    ape_control_sst, land_fraction_at, present_day_surface, surface_fractions, PresentDayAir,
    PresentDayGases, SurfaceSetup,
};
use worldsim_fluids::sphere::SphericalHarmonics;

fn global_mean(t: &SphericalHarmonics, f: &[f64]) -> f64 {
    t.integrate(f) / (4.0 * PI)
}

#[test]
fn land_and_ice_cover_the_right_share_of_the_planet() {
    // The 1° map holds 28.9 % land and 2.7 % glaciated (generator
    // output); cell averaging on any grid must keep those shares to the
    // accuracy of the grid's cell areas against the 1° cells.
    for trunc in [10, 21, 42] {
        let t = SphericalHarmonics::new(trunc);
        let (land, ice) = surface_fractions(&t);
        let (l, g) = (global_mean(&t, &land), global_mean(&t, &ice));
        eprintln!("T{trunc}: land {:.4}, glaciated {:.4}", l, g);
        assert!((l - 0.2887).abs() < 0.01, "land {l}");
        assert!((g - 0.0274).abs() < 0.003, "glaciated {g}");
        assert!(land.iter().chain(&ice).all(|&x| (0.0..=1.0).contains(&x)));
    }
}

#[test]
fn present_day_gases_are_rfmip_and_ozone_columns_are_earthlike() {
    let g = PresentDayGases::new();
    assert_eq!(g.well_mixed, [3.97546967e-4, 1.83147095e-6, 3.26988007e-7]);
    // Total ozone column, Dobson units (2.6867e20 molecules m⁻²):
    // ∫ x dp / (g M_air) N_A. Observed zonal means span roughly
    // 250–450 DU.
    let du = |lat: f64| {
        let n = 2000;
        let (p0, p1) = (1.0f64, 1.0e5f64);
        let mut s = 0.0;
        for i in 0..n {
            let a = p0 * (p1 / p0).powf(i as f64 / n as f64);
            let b = p0 * (p1 / p0).powf((i + 1) as f64 / n as f64);
            s += g.ozone((a * b).sqrt(), lat) * (b - a);
        }
        s / (9.80665 * 0.0289647) * 6.02214076e23 / 2.6867e20
    };
    for lat in [-80.0f64, -45.0, 0.0, 45.0, 80.0] {
        let d = du(lat.to_radians());
        eprintln!("{lat:>5}°: {d:.0} DU");
        assert!((230.0..450.0).contains(&d));
    }
    // Tropical ozone peak ~10 ppm near 10 hPa.
    let x = g.ozone(953.0, 0.0);
    assert!((8e-6..11e-6).contains(&x), "{x}");
}

#[test]
fn the_present_day_surface_puts_land_where_the_map_has_it() {
    let t = SphericalHarmonics::new(10);
    let s =
        present_day_surface(&t, &SurfaceSetup::default(), |lat, _| ape_control_sst(lat)).unwrap();
    let (land, _) = surface_fractions(&t);
    let tiles: Vec<f64> = s
        .tiles
        .iter()
        .map(|x| matches!(x, SurfaceTile::Land { .. }) as u8 as f64)
        .collect();
    for (a, b) in tiles.iter().zip(&land) {
        assert_eq!(*a == 1.0, *b >= 0.5);
    }
    let share = global_mean(&t, &tiles);
    eprintln!("land tiles {share:.4}");
    assert!((share - 0.289).abs() < 0.03);
    // Snow sits on the ice sheets only.
    let snowy = s
        .tiles
        .iter()
        .filter(|x| matches!(x, SurfaceTile::Land { column, .. } if column.snow.mass() > 0.0))
        .count();
    assert!(snowy > 0);
    assert_eq!(ape_control_sst(0.0), 300.15);
    assert_eq!(ape_control_sst(1.2), 273.15);
}

#[test]
fn point_lookups_find_land_and_sea() {
    let at = |lat: f64, lon: f64| land_fraction_at(lat.to_radians(), lon.to_radians());
    assert_eq!(at(23.5, 10.5), 1.0); // Sahara
    assert_eq!(at(0.5, -150.5), 0.0); // central Pacific
    assert_eq!(at(-80.5, 60.5), 1.0); // East Antarctica
    assert_eq!(at(47.5, 360.0 + 2.5), 1.0); // France, longitude past 360°
}

#[test]
fn present_day_air_has_an_earthlike_tropical_column_and_stratosphere() {
    // Bounds are textbook values of the tropical and polar atmosphere
    // (a few band values had been printed while generating the table),
    // wide because the table holds a few reanalysis snapshots per band,
    // not a climatology.
    let a = PresentDayAir::new();
    let eq = 5f64.to_radians();
    let ts = a.surface_temperature(eq);
    assert!((295.0..305.0).contains(&ts), "tropical surface {ts}");
    let cold = (5..=20)
        .map(|k| {
            let p = 5.0e3 + 1.0e3 * k as f64;
            (a.temperature(p, eq), p)
        })
        .fold((f64::MAX, 0.0), |m, x| if x.0 < m.0 { x } else { m });
    assert!((185.0..205.0).contains(&cold.0), "tropopause {cold:?}");
    assert!((7.0e3..1.3e4).contains(&cold.1), "tropopause {cold:?}");
    let x = a.water_vapour(1.0e5, eq);
    assert!((0.015..0.04).contains(&x), "tropical surface vapour {x}");
    let q = a.specific_humidity(1.0e5, eq);
    assert!(q < x && q > 0.6 * x, "q {q} vs x {x}");
    for lat in [-75.0f64, 5.0, 45.0] {
        let t = a.temperature(1.0e3, lat.to_radians());
        assert!((205.0..245.0).contains(&t), "10 hPa at {lat}: {t}");
    }
    let pole = a.surface_temperature((-85f64).to_radians());
    assert!((220.0..265.0).contains(&pole), "Antarctic surface {pole}");
    eprintln!(
        "tropical surface {ts:.1} K, tropopause {cold:?}, vapour {x:.4}, Antarctic {pole:.1} K"
    );
}
