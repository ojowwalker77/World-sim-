//! Multigrid line summation against direct summation of every line at
//! every output point.

use worldsim_radiation::multigrid::*;

/// Deterministic uniform numbers in [0, 1) (64-bit LCG, Knuth MMIX).
struct Lcg(u64);
impl Lcg {
    fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
}

struct Case {
    lines: Vec<LayerLine>,
    shape: LineShape,
    origin: f64,
    delta: f64,
    n: usize,
}

/// `count` lines with centres spread over the block and up to the cut-off
/// beyond it, Doppler width `alpha` and log-uniform Lorentz widths.
fn case(count: usize, alpha: f64, gamma: (f64, f64), pedestal: Pedestal, seed: u64) -> Case {
    let shape = LineShape {
        cutoff: 2500.0,
        pedestal,
    };
    // 1000–1005 cm⁻¹ at 0.0002 cm⁻¹, m⁻¹.
    let origin = 100_000.0 + 0.01;
    let delta = 0.02;
    let n = 25_000;
    let mut rng = Lcg(seed);
    let lines = (0..count)
        .map(|i| {
            // Half the lines inside the block, half anywhere within the cut.
            let centre = if i % 2 == 0 {
                origin + rng.next() * n as f64 * delta
            } else {
                origin - shape.cutoff + rng.next() * (n as f64 * delta + 2.0 * shape.cutoff)
            };
            let g = gamma.0 * (gamma.1 / gamma.0).powf(rng.next());
            LayerLine {
                centre,
                amplitude: 10f64.powf(-3.0 * rng.next()),
                alpha: alpha as f32,
                gamma: g as f32,
                tail_tolerance: 0.0,
            }
        })
        .collect();
    Case {
        lines,
        shape,
        origin,
        delta,
        n,
    }
}

fn direct(c: &Case) -> Vec<f64> {
    let mut out = vec![0.0; c.n];
    for l in &c.lines {
        for (j, o) in out.iter_mut().enumerate() {
            let x = c.origin + j as f64 * c.delta - l.centre;
            *o += l.amplitude * l.profile(x, &c.shape);
        }
    }
    out
}

fn multigrid(c: &Case, m: u32) -> Vec<f64> {
    let h0 = c.delta * (1u32 << m) as f64;
    let mut g = Multigrid::new(c.origin, (c.n - 1) as f64 * c.delta, h0, c.shape);
    for l in &c.lines {
        g.add_line(l);
    }
    g.finish();
    let mut out = vec![0.0; c.n];
    g.add_to_output(m, &mut out);
    out
}

/// Largest error relative to the local value, and to the largest value.
fn errors(a: &[f64], b: &[f64]) -> (f64, f64) {
    let max = b.iter().fold(0.0f64, |m, &v| m.max(v.abs()));
    let mut rel_local = 0.0f64;
    let mut rel_max = 0.0f64;
    for (x, y) in a.iter().zip(b) {
        rel_local = rel_local.max((x - y).abs() / y.abs());
        rel_max = rel_max.max((x - y).abs() / max);
    }
    (rel_local, rel_max)
}

#[test]
fn output_on_level_zero_is_exact_near_every_line() {
    // h₀ equal to the output spacing: every output point is a level-0
    // node, so only the far-wing interpolation contributes error.
    for (pedestal, seed) in [
        (Pedestal::Constant, 1),
        (Pedestal::Quadratic, 2),
        (Pedestal::None, 3),
    ] {
        let c = case(400, 0.1, (1e-3, 10.0), pedestal, seed);
        let (local, max) = errors(&multigrid(&c, 0), &direct(&c));
        assert!(
            local < 1e-4 && max < 1e-6,
            "{pedestal:?}: {local:e} {max:e}"
        );
    }
}

#[test]
fn coarse_level_zero_resolves_lines_sampled_four_per_half_width() {
    // Lorentz widths ≥ 0.64 m⁻¹ and h₀ = 8 δ = 0.16 m⁻¹: at least four
    // level-0 nodes per half width, as LBLRTM samples (SAMPLE = 4).
    let c = case(400, 0.05, (0.64, 20.0), Pedestal::Constant, 4);
    let (_, max) = errors(&multigrid(&c, 3), &direct(&c));
    assert!(max < 1e-3, "{max:e}");
    // The integral over the block is kept far better than the peaks.
    let a: f64 = multigrid(&c, 3).iter().sum();
    let b: f64 = direct(&c).iter().sum();
    assert!(((a - b) / b).abs() < 1e-5, "{}", (a - b) / b);
}

#[test]
fn tail_tolerance_bounds_the_dropped_area() {
    // Narrow lines (an upper-stratosphere layer): dropping wings beyond the
    // level where at most a fraction ε of the area remains loses at most
    // ε of the total area.
    let mut c = case(200, 0.1, (1e-4, 1e-2), Pedestal::Constant, 5);
    // Lines entirely within the block so that all their area is counted.
    for (i, l) in c.lines.iter_mut().enumerate() {
        l.centre = c.origin + 25.0 + (i as f64 / 200.0) * 400.0;
    }
    let full = multigrid(&c, 0);
    let eps = 1e-4;
    for l in &mut c.lines {
        l.tail_tolerance = eps as f32;
    }
    let cut = multigrid(&c, 0);
    let a: f64 = full.iter().sum::<f64>() * c.delta;
    let b: f64 = cut.iter().sum::<f64>() * c.delta;
    let area: f64 = c.lines.iter().map(|l| l.amplitude).sum();
    assert!(b <= a * (1.0 + 1e-9));
    assert!(a - b <= eps * area, "{} > {}", a - b, eps * area);
}

#[test]
fn tail_fraction_is_an_upper_bound() {
    // Numerical Voigt area beyond r against the bound.
    let l = LayerLine {
        centre: 0.0,
        amplitude: 1.0,
        alpha: 0.3,
        gamma: 0.05,
        tail_tolerance: 0.0,
    };
    let shape = LineShape {
        cutoff: 1e9,
        pedestal: Pedestal::None,
    };
    for &r in &[0.1, 0.3, 1.0, 3.0, 10.0] {
        // ∫_r^R g dx by Simpson's rule on a fine grid, plus the Lorentz tail
        // beyond R (where the profile is Lorentzian to 1e-6).
        let big = 2000.0;
        let n = 2_000_000;
        let h = (big - r) / n as f64;
        let mut s = l.profile(r, &shape) + l.profile(big, &shape);
        for i in 1..n {
            let w = if i % 2 == 1 { 4.0 } else { 2.0 };
            s += w * l.profile(r + i as f64 * h, &shape);
        }
        let tail = 2.0 * (s * h / 3.0 + (0.05 / std::f64::consts::PI) / big);
        assert!(
            tail <= l.tail_fraction(r),
            "r = {r}: {tail} > {}",
            l.tail_fraction(r)
        );
    }
}

#[test]
fn half_width_matches_the_profile() {
    for &(a, g) in &[(1.0, 0.0), (1.0, 0.3), (0.5, 2.0), (1e-3, 1.0)] {
        let l = LayerLine {
            centre: 0.0,
            amplitude: 1.0,
            alpha: a as f32,
            gamma: g as f32,
            tail_tolerance: 0.0,
        };
        let shape = LineShape {
            cutoff: 1e9,
            pedestal: Pedestal::None,
        };
        let w = l.half_width();
        let ratio = l.profile(w, &shape) / l.profile(0.0, &shape);
        assert!((ratio - 0.5).abs() < 3e-4, "{a} {g}: {ratio}");
    }
}
