//! Rain, infiltration and runoff over soil. Tolerances as pre-registered in
//! `docs/models/surface-runoff-infiltration.md`.

use worldsim_coupling::soil::SoilTexture;
use worldsim_coupling::soil_water::{BottomBoundary, Retention, SoilWaterColumn, TopBoundary};
use worldsim_coupling::surface_runoff::SurfaceRunoff;
use worldsim_fluids::shallow_water::{Boundary, ShallowWater, Side};
use worldsim_units::prelude::*;
use worldsim_units::si::{
    acceleration::meter_per_second_squared, length::meter, time::second, volume::cubic_meter,
};

const HEAVY: f64 = 50e-3 / 3600.0;
const LIGHT: f64 = 5e-3 / 3600.0;

fn m(v: f64) -> Length {
    Length::new::<meter>(v)
}

fn s(v: f64) -> Time {
    Time::new::<second>(v)
}

fn gravity() -> Acceleration {
    Acceleration::new::<meter_per_second_squared>(9.81)
}

fn loam() -> Retention {
    SoilTexture::new(40.0, 20.0, 0.0).hydraulics(0.0).into()
}

fn column() -> SoilWaterColumn {
    SoilWaterColumn::uniform(loam(), 0.5, 20, -0.5).unwrap()
}

fn k_sat() -> f64 {
    SoilTexture::new(40.0, 20.0, 0.0).hydraulics(0.0).k_sat
}

#[test]
fn loam_conductivity_is_as_pre_registered() {
    assert!((k_sat() - 3.77e-6).abs() < 0.005e-6, "K_s = {}", k_sat());
}

#[test]
fn flat_field_ponds_what_a_standalone_column_refuses() {
    let mut sw = ShallowWater::new([2, 2], [m(0.0), m(0.0)], [m(2.0), m(2.0)], gravity());
    sw.set_state(|_, _, _| (0.0, 0.0, 0.0));
    let soil = (0..4).map(|_| Some(column())).collect();
    let mut field = SurfaceRunoff::new(sw, soil, BottomBoundary::FreeDrainage).unwrap();
    field.set_rain(&[HEAVY; 4]);
    let mut alone = column();
    let dt = 60.0;
    let (mut pond, mut worst, mut ponded_at) = (0.0, 0.0f64, None);
    for k in 1..=180 {
        let w = alone
            .step(
                dt,
                TopBoundary::Pond {
                    depth: pond,
                    rate: HEAVY,
                    dry_head: -1.0e3,
                },
                BottomBoundary::FreeDrainage,
                &[],
            )
            .unwrap();
        pond = w.runoff;
        field.step(s(dt)).unwrap();
        for h in field.surface().depths() {
            worst = worst.max((h - pond).abs());
        }
        if ponded_at.is_none() && pond > 0.0 {
            ponded_at = Some(k as f64 * dt);
        }
    }
    println!(
        "ponding after {:?} s, pond {:.4} m, worst |h − pond| {worst:.1e} m",
        ponded_at, pond
    );
    assert!(pond > 0.0);
    assert!(worst <= 1e-12);
}

/// Plane of length 100 m, slope 0.01, Manning 0.03, one cell across,
/// open outlet at the east; soil where `pervious(x)`.
fn plane(pervious: impl Fn(f64) -> bool) -> SurfaceRunoff {
    let mut sw = ShallowWater::new([100, 1], [m(0.0), m(0.0)], [m(100.0), m(1.0)], gravity())
        .with_boundary(Side::East, Boundary::Open);
    sw.set_bed(|x, _| -0.01 * x);
    sw.set_manning(|_, _| 0.03);
    sw.set_state(|_, _, _| (0.0, 0.0, 0.0));
    let soil = (0..100)
        .map(|i| pervious(i as f64 + 0.5).then(column))
        .collect();
    SurfaceRunoff::new(sw, soil, BottomBoundary::FreeDrainage).unwrap()
}

fn outflow(f: &SurfaceRunoff) -> f64 {
    -f.surface().boundary_inflow().get::<cubic_meter>()
}

#[test]
fn light_rain_on_a_soil_plane_all_soaks_in() {
    let mut f = plane(|_| true);
    f.set_rain(&[LIGHT; 100]);
    for _ in 0..1080 {
        f.step(s(10.0)).unwrap();
    }
    let rain = f.rain_volume().get::<cubic_meter>();
    let gained = f.soil_storage().get::<cubic_meter>()
        - f.initial_soil_storage().get::<cubic_meter>()
        + f.drainage_volume().get::<cubic_meter>();
    println!(
        "outflow {:e} m³, surface {:e} m³, rain {rain:.6} m³, soil gained + drained {gained:.6} m³",
        outflow(&f),
        f.surface().volume().get::<cubic_meter>()
    );
    assert_eq!(outflow(&f), 0.0);
    assert_eq!(f.surface().volume().get::<cubic_meter>(), 0.0);
    assert!((gained - rain).abs() <= 1e-10 * rain);
}

/// Runs the run-on plane for 12 h with coupling step `dt`; returns the
/// outlet discharge per unit width as 1-minute means, and the ledger
/// error relative to the rain volume.
fn run_on_plane(dt: f64) -> (Vec<f64>, f64) {
    let mut f = plane(|x| x > 50.0);
    f.set_rain(&[HEAVY; 100]);
    let per_minute = (60.0 / dt).round() as usize;
    let mut q = Vec::new();
    let mut last = 0.0;
    for _ in 0..720 {
        for _ in 0..per_minute {
            f.step(s(dt)).unwrap();
        }
        let out = outflow(&f);
        q.push((out - last) / 60.0);
        last = out;
    }
    let stored = f.surface().volume().get::<cubic_meter>() + f.soil_storage().get::<cubic_meter>()
        - f.initial_soil_storage().get::<cubic_meter>();
    let net = f.rain_volume().get::<cubic_meter>()
        + f.surface().boundary_inflow().get::<cubic_meter>()
        - f.drainage_volume().get::<cubic_meter>();
    let ledger = (stored - net).abs() / f.rain_volume().get::<cubic_meter>();
    (q, ledger)
}

#[test]
fn run_on_plane_reaches_the_continuity_discharge() {
    let expected = HEAVY * 100.0 - k_sat() * 50.0;
    let (q, ledger) = run_on_plane(10.0);
    let last: f64 = q[q.len() - 10..].iter().sum::<f64>() / 10.0;
    let err = (last - expected).abs() / expected;
    for h in [1, 2, 3, 4, 6, 8, 10, 12] {
        println!("{h:>2} h: q = {:.4e} m²/s", q[h * 60 - 1]);
    }
    println!(
        "steady q {last:.5e} vs {expected:.5e} m²/s ({:.3}%), ledger {ledger:.1e}",
        100.0 * err
    );
    assert!(err <= 0.005);
    assert!(ledger <= 1e-10);

    let (coarse, _) = run_on_plane(20.0);
    let (fine, _) = run_on_plane(5.0);
    let num: f64 = coarse.iter().zip(&fine).map(|(a, b)| (a - b).abs()).sum();
    let den: f64 = fine.iter().map(|b| b.abs()).sum();
    println!("Δt_c 20 s vs 5 s: L1 {:.3}%", 100.0 * num / den);
    assert!(num / den <= 0.02);
}
