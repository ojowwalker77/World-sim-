//! Renders the riverside-town diorama to a PNG.
//!
//! ```text
//! cargo run --release -p worldsim-render --bin diorama -- \
//!     [--width 1600] [--height 680] [--spp 64] [--utc 2026-09-21T16:30] \
//!     [--out diorama.png] [--ev auto|<EV100>] [--f 4] [--focus <m at model scale; default: the look-at point>]
//!     [--cam dx,y,dz (from the hall)] [--look x,y,z]
//!     [--wind 4 (U10 m/s; 0 = flat)] [--wind-dir 90 (toward, deg from north)]
//!     [--fetch 800 (m)] [--time 0 (s)]
//! ```

use std::path::PathBuf;

use worldsim_radiation::solar::julian_date;
use worldsim_render::aerosol::{AerosolLayer, PARIS};
use worldsim_render::camera::MiniatureCamera;
use worldsim_render::diorama::{build, materials, river_sea, TownLayout};
use worldsim_render::integrator::{render, Environment, RenderSettings, Scene};
use worldsim_render::math::Vec3;
use worldsim_render::sky::{Sky, SunPlacement};
use worldsim_render::waves::WaveField;

fn main() {
    let mut width = 1600;
    let mut height = 680;
    let mut spp = 64;
    let mut out = PathBuf::from("diorama.png");
    let mut utc = (2026, 9, 21, 16, 30);
    let mut ev: Option<f64> = None;
    let mut focus: Option<f64> = None;
    let mut f_number = 4.0;
    let mut cam = (520.0, 95.0, 330.0);
    let mut look: Option<(f64, f64, f64)> = None;
    let mut wind = 4.0;
    let mut wind_dir: f64 = 90.0;
    let mut fetch = 800.0;
    let mut time = 0.0;
    // AERONET Paris urban-industrial model (Dubovik et al. 2002, Table 1);
    // 0.26 is the site's mean tau(440). Scale height is a scene input.
    let mut aerosol_tau = 0.26;
    let mut aerosol_h = 1500.0;
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut i = 0;
    while i < args.len() {
        let v = args.get(i + 1).cloned().unwrap_or_default();
        match args[i].as_str() {
            "--width" => width = v.parse().expect("width"),
            "--height" => height = v.parse().expect("height"),
            "--spp" => spp = v.parse().expect("spp"),
            "--out" => out = PathBuf::from(v),
            "--ev" => ev = (v != "auto").then(|| v.parse().expect("ev")),
            "--focus" => focus = Some(v.parse().expect("focus distance (m, model scale)")),
            "--f" => f_number = v.parse().expect("f-number"),
            "--cam" => {
                let p: Vec<f64> = v.split(',').map(|s| s.parse().expect("x,y,z")).collect();
                cam = (p[0], p[1], p[2]);
            }
            "--wind" => wind = v.parse().expect("U10, m/s (0: flat water)"),
            "--wind-dir" => {
                wind_dir = v
                    .parse()
                    .expect("direction the wind blows toward, deg from north")
            }
            "--fetch" => fetch = v.parse().expect("fetch, m"),
            "--time" => time = v.parse().expect("time, s"),
            "--aerosol-tau440" => {
                aerosol_tau = v
                    .parse()
                    .expect("aerosol optical depth at 440 nm (0: clear)")
            }
            "--aerosol-height" => aerosol_h = v.parse().expect("aerosol scale height, m"),
            "--look" => {
                let p: Vec<f64> = v.split(',').map(|s| s.parse().expect("x,y,z")).collect();
                look = Some((p[0], p[1], p[2]));
            }
            "--utc" => {
                // YYYY-MM-DDTHH:MM
                let (d, t) = v.split_once('T').expect("YYYY-MM-DDTHH:MM");
                let d: Vec<u32> = d.split('-').map(|s| s.parse().expect("date")).collect();
                let t: Vec<u32> = t.split(':').map(|s| s.parse().expect("time")).collect();
                utc = (d[0] as i32, d[1], d[2], t[0], t[1]);
            }
            other => panic!("unknown argument {other}"),
        }
        i += 2;
    }

    let layout = TownLayout::default();
    let place = SunPlacement {
        latitude: 45.0_f64.to_radians(),
        longitude: 10.0_f64.to_radians(),
        julian_date: julian_date(utc.0, utc.1, utc.2, utc.3, utc.4, 0.0),
        scene_heading: 0.0,
    };
    let t0 = std::time::Instant::now();
    let aerosol = (aerosol_tau > 0.0)
        .then(|| AerosolLayer::new(&PARIS, aerosol_tau, aerosol_h, &Sky::lambdas()));
    let sky = Sky::with_aerosol(place.direction(), place.distance_au(), aerosol.as_ref());
    let sd = sky.sun_dir;
    eprintln!(
        "sun elevation {:.2} deg, azimuth-from-north {:.1} deg (sky {:.1} s)",
        sd.y.asin().to_degrees(),
        sd.x.atan2(-sd.z).to_degrees().rem_euclid(360.0),
        t0.elapsed().as_secs_f64()
    );
    let waves = (wind > 0.0).then(|| {
        let sea = river_sea(&layout, 288.15, wind, fetch);
        let a = wind_dir.to_radians();
        // Scene: +x east, −z north.
        let dir = (a.sin(), -a.cos());
        let sp = sea.spectrum();
        eprintln!(
            "wind sea: U10 {wind} m/s, fetch {fetch} m, inverse wave age {:.2}, peak wavelength {:.2} m, u* {:.3} m/s",
            sp.omega,
            std::f64::consts::TAU / sp.kp,
            sea.friction_velocity()
        );
        WaveField::new(&sea, 16.0, 1024, dir, time, 11)
    });
    let scene = Scene {
        bvh: build(&layout),
        materials: materials(288.15, waves),
        environment: Environment::Sky(Box::new(sky)),
    };
    eprintln!("{} triangles", scene.bvh.triangles.len());
    let (hx, hz) = layout.hall;
    let position = Vec3::new(hx + cam.0, cam.1, hz + cam.2);
    let look_at = look.map_or(Vec3::new(hx, 14.0, hz), |l| Vec3::new(l.0, l.1, l.2));
    // Default: focus on the point looked at.
    let focus = focus.unwrap_or_else(|| (look_at - position).length() / 1000.0);
    let camera = MiniatureCamera {
        scale: 1000.0,
        focal_length: 0.050,
        f_number,
        sensor_width: 0.036,
        focus_distance: focus,
        position,
        look_at,
    };
    let lens = camera.lens(width as f64 / height as f64);
    let threads = std::thread::available_parallelism().map_or(4, |n| n.get());
    let t1 = std::time::Instant::now();
    let img = render(
        &scene,
        &lens,
        RenderSettings {
            width,
            height,
            samples: spp,
            seed: 1,
            threads,
        },
    );
    let ev100 = ev.unwrap_or_else(|| img.metered_ev100());
    eprintln!(
        "rendered {width}x{height} at {spp} spp in {:.1} s; EV100 {:.2}",
        t1.elapsed().as_secs_f64(),
        ev100
    );
    img.write_png(&out, ev100, 4.0).expect("write png");
}
