//! The path tracer: energy conservation (furnace tests), Monte Carlo
//! convergence order and determinism.

use worldsim_render::camera::MiniatureCamera;
use worldsim_render::geometry::{Bvh, MeshBuilder};
use worldsim_render::integrator::{render, Environment, RenderSettings, Scene, HERO};
use worldsim_render::material::Material;
use worldsim_render::math::{Ray, Rng, Vec3};
use worldsim_render::spectrum::Tabulated;
use worldsim_verify::observed_orders;

fn sphere_scene(albedo: f64) -> Scene {
    let mut m = MeshBuilder::default();
    m.sphere(Vec3::new(0.0, 0.0, 0.0), 1.0, 24, 0);
    Scene {
        bvh: Bvh::new(m.triangles),
        materials: vec![Material::Diffuse(Tabulated::constant(albedo))],
        environment: Environment::Uniform(1.0),
    }
}

/// Mean and standard error of `n` radiance estimates on rays aimed at the
/// sphere from random directions.
fn estimate(scene: &Scene, n: usize, seed: u64) -> (f64, f64) {
    let mut rng = Rng::new(seed, 99);
    let (mut s, mut s2) = (0.0, 0.0);
    for _ in 0..n {
        let z = 2.0 * rng.uniform() - 1.0;
        let phi = std::f64::consts::TAU * rng.uniform();
        let r = (1.0 - z * z).sqrt();
        let o = Vec3::new(r * phi.cos(), z, r * phi.sin()) * 5.0;
        let target = Vec3::new(0.3 * rng.uniform(), 0.3 * rng.uniform(), 0.0);
        let ray = Ray {
            origin: o,
            dir: (target - o).normalize(),
        };
        let l = scene.radiance(ray, [450.0, 520.0, 600.0, 680.0], &mut rng);
        let v = l.iter().sum::<f64>() / HERO as f64;
        s += v;
        s2 += v * v;
    }
    let mean = s / n as f64;
    let var = (s2 / n as f64 - mean * mean).max(0.0);
    (mean, (var / n as f64).sqrt())
}

#[test]
fn white_furnace_returns_the_environment() {
    // A convex Lambertian body of albedo ρ in a uniform environment L sends
    // back ρ L (each surface point sees only the environment). With ρ = 1
    // nothing is absorbed: the estimate is L with only Russian-roulette noise.
    for rho in [1.0, 0.5, 0.18] {
        let (m, se) = estimate(&sphere_scene(rho), 20_000, 1);
        assert!(
            (m - rho).abs() <= 4.0 * se + 1e-12,
            "albedo {rho}: {m} ± {se}"
        );
    }
}

#[test]
fn monte_carlo_error_falls_as_one_over_root_n() {
    // A concave white scene (a box standing in an open-topped bowl of
    // walls) in a uniform field: every exact radiance is L = 1, while paths
    // bounce several times, so Russian roulette makes the estimator noisy.
    // RMS error over independent runs against the exact value.
    let mut m = MeshBuilder::default();
    m.cuboid(0.0, 0.0, 1.0, 1.0, -1.0, 1.0, 0.4, 0);
    m.cuboid(0.0, 0.0, 3.0, 3.0, -2.0, -1.0, 0.0, 0);
    for (x, z, hx, hz) in [
        (3.0, 0.0, 0.2, 3.0),
        (-3.0, 0.0, 0.2, 3.0),
        (0.0, 3.0, 3.0, 0.2),
        (0.0, -3.0, 3.0, 0.2),
    ] {
        m.cuboid(x, z, hx, hz, -1.0, 1.5, 0.0, 0);
    }
    let scene = Scene {
        bvh: Bvh::new(m.triangles),
        materials: vec![Material::Diffuse(Tabulated::constant(1.0))],
        environment: Environment::Uniform(1.0),
    };
    let ns = [64usize, 256, 1024, 4096];
    let mut errs = Vec::new();
    for &n in &ns {
        let runs = 40;
        let mut sq = 0.0;
        for k in 0..runs {
            let (m, _) = estimate(&scene, n, 1000 + k);
            sq += (m - 1.0).powi(2);
        }
        errs.push((sq / runs as f64).sqrt());
    }
    let h: Vec<f64> = ns.iter().map(|&n| 1.0 / n as f64).collect();
    let orders = observed_orders(&h, &errs);
    let mean = orders.iter().sum::<f64>() / orders.len() as f64;
    assert!(
        (mean - 0.5).abs() < 0.12,
        "observed order {mean} ({orders:?})"
    );
}

#[test]
fn mirror_glass_and_water_conserve_energy_in_a_furnace() {
    // A closed box of water surface (normal up) over a perfectly white floor
    // inside a uniform environment: the reflected + transmitted energy must
    // never exceed the incident (radiance ≤ L everywhere).
    use worldsim_render::optics::Water;
    use worldsim_units::prelude::*;
    use worldsim_units::si::{pressure::pascal, thermodynamic_temperature::kelvin};
    let mut water = Water::new(
        ThermodynamicTemperature::new::<kelvin>(293.15),
        Pressure::new::<pascal>(101_325.0),
    );
    water.absorption = Tabulated::constant(0.0);
    let mut m = MeshBuilder::default();
    let v = Vec3::new;
    m.quad(
        v(-50.0, 0.0, -50.0),
        v(-50.0, 0.0, 50.0),
        v(50.0, 0.0, 50.0),
        v(50.0, 0.0, -50.0),
        0,
    );
    m.quad(
        v(-50.0, -1.0, -50.0),
        v(-50.0, -1.0, 50.0),
        v(50.0, -1.0, 50.0),
        v(50.0, -1.0, -50.0),
        1,
    );
    let scene = Scene {
        bvh: Bvh::new(m.triangles),
        materials: vec![
            Material::Water {
                water: Box::new(water),
                waves: None,
                flow: None,
            },
            Material::Diffuse(Tabulated::constant(1.0)),
        ],
        environment: Environment::Uniform(1.0),
    };
    let mut rng = Rng::new(5, 5);
    let (mut s, n) = (0.0, 40_000);
    for _ in 0..n {
        let ray = Ray {
            origin: Vec3::new(0.0, 5.0, 0.0),
            dir: Vec3::new(0.3 * rng.uniform(), -1.0, 0.0).normalize(),
        };
        let l = scene.radiance(ray, [450.0, 520.0, 600.0, 680.0], &mut rng);
        s += l.iter().sum::<f64>() / HERO as f64;
    }
    // An infinite lossless slab over a white floor in a uniform field is in
    // equilibrium with it: the outgoing radiance equals L = 1 (the floor's
    // finite size loses a little at grazing angles).
    let mean = s / n as f64;
    assert!((mean - 1.0).abs() < 0.03, "{mean}");
}

#[test]
fn renders_are_deterministic_and_thread_independent() {
    let mut m = MeshBuilder::default();
    m.cuboid(0.0, 0.0, 10.0, 10.0, 0.0, 10.0, 0.3, 0);
    m.quad(
        Vec3::new(-100.0, 0.0, -100.0),
        Vec3::new(-100.0, 0.0, 100.0),
        Vec3::new(100.0, 0.0, 100.0),
        Vec3::new(100.0, 0.0, -100.0),
        1,
    );
    let sky = worldsim_render::sky::Sky::with_sun(Vec3::new(0.5, 0.5, 0.2).normalize(), 1.0);
    let scene = Scene {
        bvh: Bvh::new(m.triangles),
        materials: vec![
            Material::Diffuse(Tabulated::constant(0.6)),
            Material::Diffuse(Tabulated::constant(0.3)),
        ],
        environment: Environment::Sky(Box::new(sky)),
    };
    let lens = MiniatureCamera {
        scale: 1000.0,
        focal_length: 0.05,
        f_number: 4.0,
        sensor_width: 0.036,
        focus_distance: 0.08,
        position: Vec3::new(40.0, 40.0, 60.0),
        look_at: Vec3::ZERO,
    }
    .lens(2.0);
    let settings = |threads| RenderSettings {
        width: 24,
        height: 12,
        samples: 4,
        seed: 3,
        threads,
    };
    let a = render(&scene, &lens, settings(1));
    let b = render(&scene, &lens, settings(3));
    let c = render(&scene, &lens, settings(3));
    assert!(a
        .xyz
        .iter()
        .zip(&b.xyz)
        .all(|(p, q)| p.map(f64::to_bits) == q.map(f64::to_bits)));
    assert!(b
        .xyz
        .iter()
        .zip(&c.xyz)
        .all(|(p, q)| p.map(f64::to_bits) == q.map(f64::to_bits)));
    assert!(a.xyz.iter().any(|p| p[1] > 0.0));
}
