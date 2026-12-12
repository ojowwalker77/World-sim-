//! Exact solutions of the shallow-water equations used as verification
//! references (SWASHES, Delestre et al. 2013, arXiv:1110.0288v5).
//!
//! All inputs and outputs are SI `f64` (m, s, m s⁻¹, m² s⁻¹); g is in
//! m s⁻².

/// Ritter (1892) dam break onto a dry bed, flat and frictionless: depth
/// h_l at rest for x < x0 at t = 0, dry beyond. Returns (h, u) at (x, t > 0).
pub fn ritter(g: f64, h_l: f64, x0: f64, x: f64, t: f64) -> (f64, f64) {
    let c = (g * h_l).sqrt();
    let xa = x0 - c * t;
    let xb = x0 + 2.0 * c * t;
    if x <= xa {
        (h_l, 0.0)
    } else if x <= xb {
        let s = c - (x - x0) / (2.0 * t);
        (4.0 / (9.0 * g) * s * s, 2.0 / 3.0 * ((x - x0) / t + c))
    } else {
        (0.0, 0.0)
    }
}

/// Celerity c_m = √(g h_m) of the middle state of Stoker's wet dam break:
/// the root in (√(g h_r), √(g h_l)) of
/// −8 g h_r c² (√(g h_l) − c)² + (c² − g h_r)² (c² + g h_r) = 0.
pub fn stoker_middle_celerity(g: f64, h_l: f64, h_r: f64) -> f64 {
    assert!(h_l > h_r && h_r > 0.0);
    let cl = (g * h_l).sqrt();
    let f = |c: f64| {
        let a = cl - c;
        let b = c * c - g * h_r;
        -8.0 * g * h_r * c * c * a * a + b * b * (c * c + g * h_r)
    };
    let (mut lo, mut hi) = ((g * h_r).sqrt(), cl);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if f(mid) < 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// Stoker (1957) dam break onto a wet bed (h_l > h_r > 0), flat and
/// frictionless. Returns (h, u) at (x, t > 0).
pub fn stoker(g: f64, h_l: f64, h_r: f64, x0: f64, x: f64, t: f64) -> (f64, f64) {
    let cl = (g * h_l).sqrt();
    let cm = stoker_middle_celerity(g, h_l, h_r);
    let xa = x0 - cl * t;
    let xb = x0 + t * (2.0 * cl - 3.0 * cm);
    let xc = x0 + t * (2.0 * cm * cm * (cl - cm)) / (cm * cm - g * h_r);
    if x <= xa {
        (h_l, 0.0)
    } else if x <= xb {
        let s = cl - (x - x0) / (2.0 * t);
        (4.0 / (9.0 * g) * s * s, 2.0 / 3.0 * ((x - x0) / t + cl))
    } else if x <= xc {
        (cm * cm / g, 2.0 * (cl - cm))
    } else {
        (h_r, 0.0)
    }
}

/// Position of Stoker's bore (shock) at time t.
pub fn stoker_shock_position(g: f64, h_l: f64, h_r: f64, x0: f64, t: f64) -> f64 {
    let cl = (g * h_l).sqrt();
    let cm = stoker_middle_celerity(g, h_l, h_r);
    x0 + t * (2.0 * cm * cm * (cl - cm)) / (cm * cm - g * h_r)
}

/// Thacker (1981) planar free surface oscillating in a paraboloid of
/// revolution z(r) = −h0 (1 − r²/a²) centred in the square [0, L]²
/// (SWASHES §4.2.2, "planar surface in a paraboloid").
#[derive(Debug, Clone, Copy)]
pub struct ThackerPlanar {
    /// Gravity, m s⁻².
    pub g: f64,
    /// Bowl radius at zero elevation, m.
    pub a: f64,
    /// Depth at the centre for zero elevation, m.
    pub h0: f64,
    /// Amplitude parameter η, m.
    pub eta: f64,
    /// Side of the square domain, m.
    pub l: f64,
}

impl ThackerPlanar {
    /// Angular frequency ω = √(2 g h0)/a.
    pub fn omega(&self) -> f64 {
        (2.0 * self.g * self.h0).sqrt() / self.a
    }

    /// Bed elevation.
    pub fn bed(&self, x: f64, y: f64) -> f64 {
        paraboloid(self.h0, self.a, self.l, x, y)
    }

    /// (h, u, v) at (x, y, t).
    pub fn state(&self, x: f64, y: f64, t: f64) -> (f64, f64, f64) {
        let w = self.omega();
        let (xc, yc) = (x - 0.5 * self.l, y - 0.5 * self.l);
        let (s, c) = (w * t).sin_cos();
        let surface =
            self.eta * self.h0 / (self.a * self.a) * (2.0 * xc * c + 2.0 * yc * s - self.eta);
        let h = (surface - self.bed(x, y)).max(0.0);
        if h > 0.0 {
            (h, -self.eta * w * s, self.eta * w * c)
        } else {
            (0.0, 0.0, 0.0)
        }
    }
}

/// Thacker (1981) radially symmetric oscillation in the paraboloid
/// z(r) = −h0 (1 − r²/a²) (SWASHES §4.2.2), shoreline initially at r0.
#[derive(Debug, Clone, Copy)]
pub struct ThackerRadial {
    /// Gravity, m s⁻².
    pub g: f64,
    /// Bowl radius at zero elevation, m.
    pub a: f64,
    /// Initial shoreline radius, m.
    pub r0: f64,
    /// Depth at the centre for zero elevation, m.
    pub h0: f64,
    /// Side of the square domain, m.
    pub l: f64,
}

impl ThackerRadial {
    /// Angular frequency ω = √(8 g h0)/a.
    pub fn omega(&self) -> f64 {
        (8.0 * self.g * self.h0).sqrt() / self.a
    }

    /// A = (a² − r0²)/(a² + r0²).
    pub fn amplitude(&self) -> f64 {
        let (a2, r2) = (self.a * self.a, self.r0 * self.r0);
        (a2 - r2) / (a2 + r2)
    }

    /// Bed elevation.
    pub fn bed(&self, x: f64, y: f64) -> f64 {
        paraboloid(self.h0, self.a, self.l, x, y)
    }

    /// (h, u, v) at (x, y, t).
    pub fn state(&self, x: f64, y: f64, t: f64) -> (f64, f64, f64) {
        let w = self.omega();
        let aa = self.amplitude();
        let (xc, yc) = (x - 0.5 * self.l, y - 0.5 * self.l);
        let r2 = xc * xc + yc * yc;
        let d = 1.0 - aa * (w * t).cos();
        let surface = self.h0
            * ((1.0 - aa * aa).sqrt() / d
                - 1.0
                - r2 / (self.a * self.a) * ((1.0 - aa * aa) / (d * d) - 1.0));
        let h = (surface - self.bed(x, y)).max(0.0);
        if h > 0.0 {
            let k = 0.5 * w * aa * (w * t).sin() / d;
            (h, k * xc, k * yc)
        } else {
            (0.0, 0.0, 0.0)
        }
    }
}

fn paraboloid(h0: f64, a: f64, l: f64, x: f64, y: f64) -> f64 {
    let (xc, yc) = (x - 0.5 * l, y - 0.5 * l);
    -h0 * (1.0 - (xc * xc + yc * yc) / (a * a))
}

/// Critical depth h_c = (q²/g)^{1/3} for unit discharge q.
pub fn critical_depth(g: f64, q: f64) -> f64 {
    (q * q / g).cbrt()
}

/// Depth of steady frictionless flow with unit discharge q and specific
/// energy e = H − z_b (Bernoulli: q²/(2 g h²) + h = e). `supercritical`
/// picks the branch below the critical depth. Requires e ≥ 3 h_c / 2; at
/// equality both branches return h_c.
pub fn bernoulli_depth(g: f64, q: f64, e: f64, supercritical: bool) -> f64 {
    let hc = critical_depth(g, q);
    let f = |h: f64| q * q / (2.0 * g * h * h) + h - e;
    if f(hc) >= 0.0 {
        assert!(f(hc) < 1e-12 * e.max(1.0), "specific energy below critical");
        return hc;
    }
    let (mut lo, mut hi) = if supercritical {
        // f decreases on (0, h_c].
        let mut lo = hc;
        while f(lo) <= 0.0 {
            lo *= 0.5;
        }
        (lo, hc)
    } else {
        // f increases on [h_c, ∞).
        (hc, e.max(hc) + hc)
    };
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        let up = f(mid) > 0.0;
        if up == supercritical {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// The bump of Goutal & Maurel (1997) used by SWASHES §3.1:
/// z = 0.2 − 0.05 (x − 10)² m for 8 < x < 12 m, else 0.
pub fn bump_bed(x: f64) -> f64 {
    if x > 8.0 && x < 12.0 {
        0.2 - 0.05 * (x - 10.0) * (x - 10.0)
    } else {
        0.0
    }
}

/// Steady subcritical flow over a bed z(x) with z = z_out at the outlet:
/// depth at a point with bed z, for unit discharge q and outlet depth
/// h_out (SWASHES §3.1.3).
pub fn subcritical_depth(g: f64, q: f64, h_out: f64, z_out: f64, z: f64) -> f64 {
    let head = q * q / (2.0 * g * h_out * h_out) + h_out + z_out;
    bernoulli_depth(g, q, head - z, false)
}

/// Steady transcritical flow (critical at the crest z_max, no shock):
/// subcritical upstream of the crest, supercritical downstream
/// (SWASHES §3.1.4).
pub fn transcritical_depth(g: f64, q: f64, z_max: f64, z: f64, downstream: bool) -> f64 {
    let head = 1.5 * critical_depth(g, q) + z_max;
    bernoulli_depth(g, q, head - z, downstream)
}

/// Momentum function q²/h + g h²/2 (conserved across a hydraulic jump).
pub fn momentum_function(g: f64, q: f64, h: f64) -> f64 {
    q * q / h + 0.5 * g * h * h
}

/// Position of the hydraulic jump of transcritical flow over a bed
/// `bed(x)`, crest at `x_crest` with elevation `z_max`, outlet depth h_out
/// on bed `z_out`: the x in (x_crest, x_end) where the supercritical branch
/// (critical head) and the subcritical branch (outlet head) have equal
/// momentum function (Rankine–Hugoniot; SWASHES §3.1.5 eq. 10).
#[allow(clippy::too_many_arguments)]
pub fn hydraulic_jump_position(
    g: f64,
    q: f64,
    h_out: f64,
    z_out: f64,
    z_max: f64,
    x_crest: f64,
    x_end: f64,
    bed: impl Fn(f64) -> f64,
) -> f64 {
    let head_out = q * q / (2.0 * g * h_out * h_out) + h_out + z_out;
    let hc = critical_depth(g, q);
    // The subcritical branch exists only where H_out − z ≥ 3 h_c / 2.
    let exists = |x: f64| head_out - bed(x) >= 1.5 * hc;
    let (mut lo, mut hi) = (x_crest, x_end);
    assert!(exists(hi), "no subcritical branch at the outlet");
    if !exists(lo) {
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if exists(mid) {
                hi = mid;
            } else {
                lo = mid;
            }
        }
        lo = hi;
        hi = x_end;
    }
    let d = |x: f64| {
        let z = bed(x);
        let h1 = transcritical_depth(g, q, z_max, z, true);
        let h2 = bernoulli_depth(g, q, head_out - z, false);
        momentum_function(g, q, h1) - momentum_function(g, q, h2)
    };
    let s_lo = d(lo).signum();
    assert!(s_lo != d(hi).signum(), "no jump in the interval");
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if d(mid).signum() == s_lo {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// Normal (uniform-flow) depth in a wide channel with Manning roughness n
/// (s m⁻¹ᐟ³), unit discharge q and bed slope S: h_n = (n q / √S)^{3/5}
/// (Chow 1959, ch. 6).
pub fn normal_depth(n: f64, q: f64, slope: f64) -> f64 {
    (n * q / slope.sqrt()).powf(0.6)
}
