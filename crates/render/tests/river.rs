//! The diorama's river flow from the engine's shallow-water solver.

use worldsim_render::diorama::{river_flow, TownLayout, PIER_HALF};

/// Discharge through the cross-section at column `i`, m³ s⁻¹.
fn section_flow(f: &worldsim_fluids::shallow_water::WaterField, i: usize) -> f64 {
    (0..f.ny)
        .map(|j| {
            let k = f.index(i, j);
            f.depth[k] * f.u[k] * f.dy
        })
        .sum()
}

#[test]
fn river_carries_its_discharge_and_backs_up_at_the_bridge() {
    let l = TownLayout::default();
    let q = 170.0;
    // Coarse (2 m) cells keep the test fast; the renders use 1 m.
    let f = river_flow(&l, q, 0.03, (-200.0, 100.0), 2.0, 900.0);
    let g = river_flow(&l, q, 0.03, (-200.0, 100.0), 2.0, 600.0);
    // Mass: every section carries Q at steady state.
    for x in [-180.0, -100.0, -20.0, 80.0] {
        let i = ((x - f.x0) / f.dx).round() as usize;
        let flow = section_flow(&f, i);
        println!("x = {x}: {flow:.3} m³/s");
        assert!((flow - q).abs() < 0.01 * q, "{flow}");
    }
    // Steady: the surface no longer changes (mm over 300 s).
    let eta = |f: &worldsim_fluids::shallow_water::WaterField, x: f64| {
        f.sample(x, l.river_z(x)).expect("in domain").surface
    };
    for x in [-150.0, -70.0, 50.0] {
        println!("eta({x}) {:.4} vs {:.4}", eta(&f, x), eta(&g, x));
        assert!((eta(&f, x) - eta(&g, x)).abs() < 2e-3);
    }
    // The piers stay dry and the flow speeds up between them.
    let between = 0.5 * (l.pier_centres()[0] + l.pier_centres()[1]);
    let s = f.sample(l.bridge_x, between).unwrap();
    assert!(s.wet);
    assert!(f
        .sample(l.bridge_x, l.pier_centres()[1])
        .is_some_and(|s| !s.wet));
    // Afflux: the surface stands higher upstream of the bridge. Bernoulli
    // through the pier contraction with d'Aubuisson's coefficient
    // (K ≈ 0.9 for square piers; Chow 1959 §17-6, Hamill 1999 §6) gives
    // Δh ≈ V₂²/(2gK²) − V₁²/(2g); the solver also loses energy in the
    // expansion behind the piers and to bed friction, so it may exceed this
    // but not by more than a factor of three.
    let depth = l.water_level - l.bed_level;
    let v1 = q / (l.river_width * depth);
    let open = l.river_width - 3.0 * 4.0; // dry width at 2 m cells: 2 cells per pier
    let v2 = q / (open * depth);
    let gr = 9.80665;
    let estimate = v2 * v2 / (2.0 * gr * 0.9 * 0.9) - v1 * v1 / (2.0 * gr);
    let afflux = eta(&f, l.bridge_x - 3.0 * PIER_HALF.0 - 6.0) - eta(&f, l.bridge_x + 30.0);
    println!(
        "V1 {v1:.2} m/s, V2 {v2:.2} m/s, afflux {:.1} mm vs d'Aubuisson {:.1} mm",
        1e3 * afflux,
        1e3 * estimate
    );
    assert!(afflux > estimate && afflux < 3.0 * estimate);
    // Subcritical everywhere (a lowland river).
    for k in 0..f.nx * f.ny {
        if f.is_wet(k) {
            let fr = f.u[k].hypot(f.v[k]) / (f.gravity * f.depth[k]).sqrt();
            assert!(fr < 0.5, "{fr}");
        }
    }
}
