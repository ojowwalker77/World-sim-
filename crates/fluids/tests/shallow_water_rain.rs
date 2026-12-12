//! Rain and ground exchange in the planar shallow-water solver. Tolerances
//! as pre-registered in `docs/models/shallow-water-planar.md`.

use worldsim_fluids::shallow_water::{Boundary, ShallowWater, Side};
use worldsim_units::prelude::*;
use worldsim_units::si::{
    acceleration::meter_per_second_squared, length::meter, time::second, volume::cubic_meter,
};

fn m(v: f64) -> Length {
    Length::new::<meter>(v)
}

fn gravity() -> Acceleration {
    Acceleration::new::<meter_per_second_squared>(9.81)
}

/// Mean outflow over [t0, t1] of the kinematic-wave solution for constant
/// rain `r` on a dry plane of length `l` with q = α h^{5/3}: the outlet
/// depth is r t until t_e = (l / (α r^{2/3}))^{3/5}, then q = r l.
fn kinematic_mean_outflow(alpha: f64, r: f64, l: f64, t0: f64, t1: f64) -> f64 {
    let te = (l / (alpha * r.powf(2.0 / 3.0))).powf(0.6);
    // ∫ α (r t)^{5/3} dt = α r^{5/3} t^{8/3} · 3/8.
    let rising = |t: f64| alpha * r.powf(5.0 / 3.0) * 0.375 * t.powf(8.0 / 3.0);
    let integral = if t1 <= te {
        rising(t1) - rising(t0)
    } else if t0 >= te {
        r * l * (t1 - t0)
    } else {
        rising(te) - rising(t0) + r * l * (t1 - te)
    };
    integral / (t1 - t0)
}

#[test]
fn rain_on_an_impervious_plane_follows_the_kinematic_hydrograph() {
    let (l, slope, n, r): (f64, f64, f64, f64) = (100.0, 0.01, 0.03, 50e-3 / 3600.0);
    let alpha = slope.sqrt() / n;
    let mut sw = ShallowWater::new([100, 1], [m(0.0), m(0.0)], [m(l), m(1.0)], gravity())
        .with_boundary(Side::East, Boundary::Open);
    sw.set_bed(|x, _| -slope * x);
    sw.set_manning(|_, _| n);
    sw.set_state(|_, _, _| (0.0, 0.0, 0.0));
    sw.set_rain(|_, _| r);
    let window = 10.0;
    let (mut num, mut den) = (0.0, 0.0);
    let mut last_out = 0.0;
    let mut q_end = 0.0;
    for k in 1..=150 {
        let (t0, t1) = ((k - 1) as f64 * window, k as f64 * window);
        sw.advance_to(Time::new::<second>(t1)).unwrap();
        // Outflow per unit width from the boundary ledger (width 1 m).
        let out = -sw.boundary_inflow().get::<cubic_meter>();
        let q = (out - last_out) / window;
        last_out = out;
        let qk = kinematic_mean_outflow(alpha, r, l, t0, t1);
        num += (q - qk).abs();
        den += qk;
        q_end = q;
    }
    let l1 = num / den;
    let eq = (q_end - r * l).abs() / (r * l);
    let stored = sw.volume().get::<cubic_meter>();
    let ledger =
        sw.source_volume().get::<cubic_meter>() + sw.boundary_inflow().get::<cubic_meter>();
    println!(
        "hydrograph L1 {:.3}%, equilibrium {:.3}%, ledger {:.1e}",
        100.0 * l1,
        100.0 * eq,
        (stored - ledger).abs() / stored
    );
    assert!(l1 <= 0.03);
    assert!(eq <= 0.005);
    assert!((stored - ledger).abs() <= 1e-12 * stored);
}

#[test]
fn add_water_limits_removal_and_keeps_the_ledger() {
    let mut sw = ShallowWater::new([3, 1], [m(0.0), m(0.0)], [m(3.0), m(1.0)], gravity());
    sw.set_state(|x, _, _| (if x < 1.0 { 0.0 } else { 0.5 }, 0.2, 0.0));
    let done = sw.add_water(&[0.1, -0.2, -0.8]);
    assert_eq!(done, vec![0.1, -0.2, -0.5]);
    let f = sw.snapshot();
    assert_eq!(f.depth, vec![0.1, 0.3, 0.0]);
    // Added water has no momentum; removal keeps the velocity.
    assert_eq!(f.u[0], 0.0);
    assert!((f.u[1] - 0.2).abs() < 1e-15);
    assert_eq!(f.u[2], 0.0);
    assert!((sw.source_volume().get::<cubic_meter>() + 0.6).abs() < 1e-15);
}
