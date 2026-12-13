//! Verification of the live view's physics against the engine itself.
//! Pre-registered tolerances: docs/models/what-if-box.md.

use worldsim_demo::light::{mat, reflectance, sample_map, Lighting, Moment, IRR_H, IRR_W};
use worldsim_demo::sim::{Flood, DISCHARGE};
use worldsim_demo::world::World;
use worldsim_render::camera::MiniatureCamera;
use worldsim_render::geometry::{Bvh, MeshBuilder};
use worldsim_render::integrator::{render, Environment, RenderSettings, Scene};
use worldsim_render::material::Material;
use worldsim_render::math::Vec3;
use worldsim_render::sky::Sky;
use worldsim_render::spectrum::{cie1931, xyz_to_linear_srgb, K_M};

fn sky_of(m: &Moment) -> Sky {
    let p = m.placement();
    Sky::with_sun(p.direction(), p.distance_au())
}

/// The live shading of sunlit ground (Sun at normal incidence × cos θ plus
/// the sky's horizontal irradiance, both reduced spectrally) against the
/// reference spectral path tracer on the same sky: a white ColorChecker
/// plane seen from above.
#[test]
fn sunlit_ground_matches_the_reference_path_tracer() {
    for hours in [9.0, 18.5] {
        let moment = Moment {
            local_hours: hours,
            aerosol_tau440: 0.0,
            ..Moment::default()
        };
        let sky = sky_of(&moment);
        let live = Lighting::from_sky(&sky, 288.15);
        let mut m = MeshBuilder::default();
        let t = 50_000.0;
        let v = Vec3::new;
        m.quad(
            v(-t, 0.0, -t),
            v(-t, 0.0, t),
            v(t, 0.0, t),
            v(t, 0.0, -t),
            0,
        );
        let white = reflectance(mat::WHITE).unwrap();
        let scene = Scene {
            bvh: Bvh::new(m.triangles),
            materials: vec![Material::Diffuse(white)],
            environment: Environment::Sky(Box::new(sky.clone())),
        };
        let cam = MiniatureCamera {
            scale: 1.0,
            focal_length: 0.05,
            f_number: 1e6,
            sensor_width: 0.036,
            focus_distance: 100.0,
            position: v(0.0, 100.0, 0.1),
            look_at: v(0.0, 0.0, 0.0),
        };
        let img = render(
            &scene,
            &cam.lens(1.0),
            RenderSettings {
                width: 16,
                height: 16,
                samples: 256,
                seed: 3,
                threads: 4,
            },
        );
        let n = img.xyz.len() as f64;
        let mean = [0, 1, 2].map(|k| img.xyz.iter().map(|p| p[k]).sum::<f64>() / n);
        let l_max = 1.2 * 2f64.powf(live.ev100);
        let reference = xyz_to_linear_srgb(mean.map(|c| c * K_M / l_max));
        let mu = live.sun_dir.y.max(0.0);
        let w = mat::WHITE as usize;
        for c in 0..3 {
            let ours = live.sun_lit[w][c] * mu + live.sky_lit[w][c];
            let rel = (ours - reference[c]).abs() / reference[c];
            assert!(
                rel < 0.03,
                "{hours} h channel {c}: live {ours:.4} vs path tracer {:.4} ({:.1}%)",
                reference[c],
                100.0 * rel
            );
        }
    }
}

/// The irradiance map, sampled between its texels as the page does,
/// against direct integration of the same sky and ground for several
/// orientations.
#[test]
fn irradiance_map_matches_direct_integration() {
    let moment = Moment {
        local_hours: 17.0,
        aerosol_tau440: 0.0,
        ..Moment::default()
    };
    let sky = sky_of(&moment);
    let live = Lighting::from_sky(&sky, 288.15);
    // Luminance of the map's directions, by the map itself (sky above,
    // lit streets below), integrated directly.
    let (w, h) = (worldsim_demo::light::SKY_W, worldsim_demo::light::SKY_H);
    let lum = |rgb: [f64; 3]| 0.2126 * rgb[0] + 0.7152 * rgb[1] + 0.0722 * rgb[2];
    let direct = |n: Vec3| {
        let mut e = 0.0;
        for r in 0..h {
            let th = (r as f64 + 0.5) / h as f64 * std::f64::consts::PI;
            let dw = std::f64::consts::PI / h as f64 * std::f64::consts::TAU / w as f64 * th.sin();
            for c in 0..w {
                let ph = (c as f64 + 0.5) / w as f64 * std::f64::consts::TAU;
                let d = Vec3::new(th.sin() * ph.cos(), th.cos(), th.sin() * ph.sin());
                e += lum(live.sky_map[r * w + c]) * n.dot(d).max(0.0) * dw;
            }
        }
        e
    };
    let up = direct(Vec3::UP);
    for n in [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(-1.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(0.0, 0.0, -1.0),
        Vec3::new(1.0, 1.0, 0.0).normalize(),
        Vec3::new(0.3, 0.2, -0.9).normalize(),
        Vec3::new(0.0, -1.0, 0.0),
    ] {
        let reference = direct(n) / up;
        let ours = sample_map(&live.irradiance_map, IRR_W, IRR_H, n);
        assert!(
            (ours - reference).abs() < 0.02 * reference.max(0.2),
            "n {n:?}: map {ours:.4} vs direct {reference:.4}"
        );
    }
}

/// The meter: EV₁₀₀ = log₂(E_v / 2.5) with E_v the horizontal
/// illuminance of Sun and sky (ISO 2720, C = 250).
#[test]
fn exposure_is_the_incident_meter_reading() {
    let moment = Moment::default();
    let sky = sky_of(&moment);
    let live = Lighting::from_sky(&sky, 288.15);
    let lambdas = Sky::lambdas();
    let mu = sky.sun_dir.y.max(0.0);
    let e_sun = K_M * cie1931().integrate(|l| sky.sun_irradiance.at(l))[1] * mu;
    assert!(live.illuminance > e_sun, "skylight adds to the Sun");
    assert!(
        (live.ev100 - (live.illuminance / 2.5).log2()).abs() < 1e-12,
        "{} vs {}",
        live.ev100,
        (live.illuminance / 2.5).log2()
    );
    assert!(lambdas.len() > 10);
}

/// Water moves only through the edges: the valley's volume changes by
/// the boundary inflow alone, with the dam standing (the outlet moves
/// water within the valley) and after the break.
#[test]
fn the_flood_conserves_water() {
    let mut f = Flood::new(World::default(), 8.0);
    let v0 = f.volume();
    f.advance(30.0).unwrap();
    f.break_dam();
    f.advance(30.0).unwrap();
    let dv = f.volume() - v0;
    let inflow = f.inflow_volume();
    assert!(
        (dv - inflow).abs() < 1e-9 * v0,
        "volume change {dv} m3 vs inflow {inflow} m3"
    );
    assert!(f.since_break().unwrap() > 29.9);
}

/// The state the page starts from (web/settled.bin, written by
/// examples/settle.rs) is this world's settled river: it carries the
/// river's discharge under the bridge and holds still.
#[test]
fn the_shipped_settled_river_is_steady() {
    let bytes = std::fs::read(concat!(env!("CARGO_MANIFEST_DIR"), "/web/settled.bin")).unwrap();
    let word = |i: usize| <[u8; 4]>::try_from(&bytes[4 * i..4 * i + 4]).unwrap();
    let (nx, ny) = (
        u32::from_le_bytes(word(0)) as usize,
        u32::from_le_bytes(word(1)) as usize,
    );
    let cell = f32::from_le_bytes(word(2)) as f64;
    let mut f = Flood::new(World::default(), cell);
    assert_eq!(f.cells(), [nx, ny], "settled state is for another grid");
    let n = nx * ny;
    let vals: Vec<f32> = (0..3 * n)
        .map(|i| f32::from_le_bytes(word(3 + i)))
        .collect();
    f.restore(&vals[..n], &vals[n..2 * n], &vals[2 * n..]);
    let s = f.snapshot();
    for (k, &d) in vals[..n].iter().enumerate() {
        assert_eq!(s.depth[k], f64::from(d), "restore changes cell {k}");
    }
    let discharge = |f: &Flood, x: f64| {
        let s = f.snapshot();
        let i = ((x - s.x0) / s.dx).round() as usize;
        (0..s.ny)
            .map(|j| s.depth[s.index(i, j)] * s.u[s.index(i, j)] * s.dy)
            .sum::<f64>()
    };
    let level = |f: &Flood, x: f64| {
        f.snapshot()
            .sample(x, f.world.river_z(x))
            .map(|w| w.surface)
            .unwrap()
    };
    let bridge = f.world.layout.bridge_x;
    let q = discharge(&f, bridge - 40.0);
    assert!(
        (q - DISCHARGE).abs() < 0.05 * DISCHARGE,
        "{q} m3/s under the bridge"
    );
    let (r0, b0) = (level(&f, -900.0), level(&f, bridge - 40.0));
    f.advance(60.0).unwrap();
    let (r1, b1) = (level(&f, -900.0), level(&f, bridge - 40.0));
    // The 600 m reservoir keeps a seiche of a few centimetres (period
    // ≈ 2L/√(gh) ≈ 90 s) that its deep water barely damps.
    assert!((r1 - r0).abs() < 0.10, "reservoir moved {} m", r1 - r0);
    assert!(
        (b1 - b0).abs() < 0.05,
        "river at the bridge moved {} m",
        b1 - b0
    );
}
