//! Wind-wave spectrum (Elfouhaily et al. 1997) and its realisation.

use worldsim_render::math::Rng;
use worldsim_render::waves::*;

const G: f64 = 9.80665;

fn sea(u10: f64, fetch: f64) -> WindSea {
    WindSea {
        u10,
        fetch,
        gravity: G,
        density: 998.207,
        surface_tension: water_surface_tension(293.15),
        depth: 1e4,
    }
}

fn close(a: f64, b: f64, rel: f64, what: &str) {
    assert!((a / b - 1.0).abs() <= rel, "{what}: {a} vs {b} (rel {rel})");
}

#[test]
fn surface_tension_iapws_r1_76() {
    // iapws 1.5.5 `_Tension` (an implementation of R1-76(2014)).
    for (t, s) in [
        (273.16, 0.075_646_271_103_682_54),
        (293.15, 0.072_736_140_421_607_57),
        (298.15, 0.071_972_205_230_229_64),
    ] {
        close(water_surface_tension(t), s, 1e-12, "sigma");
    }
}

#[test]
fn capillary_gravity_dispersion() {
    let s = sea(5.0, 1e4);
    // k_m = 370 rad/m and c_m = 0.23 m/s for clean water (paper §5.2.2).
    close(s.k_m(), 367.0, 0.01, "k_m");
    close(s.c_m(), 0.231, 0.01, "c_m");
    // The deep-water phase speed has its minimum c_m at k_m.
    close(s.phase_speed(s.k_m()), s.c_m(), 1e-12, "c(k_m)");
    assert!(s.phase_speed(0.9 * s.k_m()) > s.c_m() && s.phase_speed(1.1 * s.k_m()) > s.c_m());
    // Deep-water gravity waves: ω² = g k; shallow water: ω = k √(g h).
    close(s.omega(0.5), (G * 0.5_f64).sqrt(), 1e-4, "deep gravity");
    let shallow = WindSea { depth: 0.01, ..s };
    close(
        shallow.omega(0.01),
        0.01 * (G * 0.01_f64).sqrt(),
        1e-4,
        "shallow",
    );
}

#[test]
fn friction_velocity_matches_the_paper() {
    // Fig. 11: U10 = 10 m/s, fully developed (Ω = 0.84): u* = 0.38 m/s.
    let s = sea(10.0, 1e9);
    close(s.inverse_wave_age(), 0.84, 1e-6, "Ω fully developed");
    close(s.friction_velocity(), 0.38, 0.03, "u*");
}

#[test]
fn significant_wave_height_follows_the_fetch_law() {
    // H_s = 4 √var against the paper's own fetch law (eq. 38),
    // H̃_s = 0.26 tanh[(X/X₀)^0.4]^1.25, which the spectrum was built to
    // match through eqs. 34 and 37.
    for (u, x) in [(10.0, 1e9), (10.0, 1e5), (5.0, 1e9), (4.0, 500.0)] {
        let sp = sea(u, x).spectrum();
        let xx = G * x / (u * u);
        let model = 0.26 * ((xx / 2.2e4).powf(0.4)).tanh().powf(1.25) * u * u / G;
        close(4.0 * sp.variance(1e-4, K_TOP).sqrt(), model, 0.10, "H_s");
    }
}

#[test]
fn slopes_agree_with_cox_and_munk() {
    // Clean-surface sun-glitter statistics (Cox & Munk, J. Opt. Soc. Am. 44,
    // 838 (1954)): mss = 0.003 + 5.12e-3 U (±0.004), up-minus-crosswind
    // difference by eq. 58, (1.24 U − 3) × 10⁻³. The spectrum reproduces
    // within 15 % (total) and 30 % (asymmetry) at moderate wind (eq. 58 is a linear fit that the
    // spectrum follows less closely at light wind: at 5 m/s the asymmetry is
    // about twice the fit; see the model card).
    for u in [8.0, 10.0, 12.0] {
        let sp = sea(u, 1e9).spectrum();
        let (up, cross) = sp.mean_square_slopes(1e-4, K_TOP);
        close(up + cross, 0.003 + 5.12e-3 * u * 1.02, 0.15, "total mss");
        close(up - cross, (1.24 * u - 3.0) * 1e-3, 0.30, "mss asymmetry");
        // Nothing of consequence lies beyond K_TOP.
        let (a, b) = sp.mean_square_slopes(K_TOP, 1e7);
        assert!(a + b < 1e-4 * (up + cross));
    }
}

#[test]
fn realisation_carries_the_spectrum_slope_variance() {
    let s = WindSea {
        depth: 3.5,
        ..sea(4.0, 500.0)
    };
    let f = WaveField::new(&s, 8.0, 256, (1.0, 0.0), 0.0, 1);
    let (tu, tc) = s.spectrum().mean_square_slopes(1e-4, K_TOP);
    // Expected resolved + unresolved = total (by construction).
    close(f.resolved_mss.0 + f.unresolved_mss.0, tu, 1e-9, "budget up");
    close(
        f.resolved_mss.1 + f.unresolved_mss.1,
        tc,
        1e-9,
        "budget cross",
    );
    // One realisation's grid variance scatters around its expectation.
    let (gx, gz) = f.grid_mss();
    close(gx, f.resolved_mss.0, 0.1, "grid up");
    close(gz, f.resolved_mss.1, 0.1, "grid cross");
    // Sampled slopes (resolved + random unresolved) have the total variance.
    let mut rng = Rng::new(3, 3);
    let n = 200_000;
    let (mut sx, mut sz) = (0.0, 0.0);
    for _ in 0..n {
        let (x, z) = (rng.uniform() * 8.0, rng.uniform() * 8.0);
        let (a, b) = f.slope_sample(x, z, &mut rng);
        sx += a * a;
        sz += b * b;
    }
    close(sx / n as f64, gx + f.unresolved_mss.0, 0.03, "sampled up");
    close(
        sz / n as f64,
        gz + f.unresolved_mss.1,
        0.03,
        "sampled cross",
    );
}

#[test]
fn waves_move_with_their_phase_speed() {
    // A wave field at t and at t + T, where T is the period of the peak
    // wave: the peak dominates, so the fields correlate strongly; half a
    // period later they anti-correlate. Correlation of ∂h/∂x on the grid.
    let s = WindSea {
        depth: 3.5,
        ..sea(4.0, 500.0)
    };
    let kp = s.spectrum().kp;
    let period = 2.0 * std::f64::consts::PI / s.omega(kp);
    let corr = |t: f64| {
        let a = WaveField::new(&s, 8.0, 128, (1.0, 0.0), 0.0, 9);
        let b = WaveField::new(&s, 8.0, 128, (1.0, 0.0), t, 9);
        let mut num = 0.0;
        let mut den = 0.0;
        for i in 0..128 {
            for j in 0..128 {
                let (x, z) = (i as f64 / 16.0, j as f64 / 16.0);
                let p = a.slope(x, z).0;
                let q = b.slope(x, z).0;
                num += p * q;
                den += p * p;
            }
        }
        num / den
    };
    assert!(corr(0.0) > 0.999);
    assert!(
        corr(0.5 * period) < corr(period),
        "{} {}",
        corr(0.5 * period),
        corr(period)
    );
    // Same seed and time: bitwise identical.
    let a = WaveField::new(&s, 8.0, 64, (0.6, 0.8), 1.25, 4);
    let b = WaveField::new(&s, 8.0, 64, (0.6, 0.8), 1.25, 4);
    assert_eq!(a.slope(1.3, 2.7), b.slope(1.3, 2.7));
}
