//! Multigrid summation of spectral lines: the line-by-line absorption of
//! many lines on a fine spectral grid at a cost that grows with the number
//! of lines, not with lines × grid points.
//!
//! A line's profile is sharp near its centre and smooth in its wings, so
//! each part is sampled only as finely as it needs. Level k is a uniform
//! grid with spacing h_k = 4ᵏ h₀ (every node of level k + 1 is a node of
//! level k). On level k a line is evaluated exactly at the nodes within
//! ρ_k = 64 h_k of its centre, and what is stored there is the difference
//! between the exact value and the cubic interpolation of the line's own
//! samples on level k + 1:
//!
//! ```text
//! own_K(x) = f(x),                        |x| < ρ_K   (the line's top level)
//! own_k(x) = f(x) − (I_{k+1} f)(x),       |x| < ρ_k,  k < K
//! total_k  = I_{k+1} total_{k+1} + own_k
//! ```
//!
//! where I is four-point Lagrange interpolation. By induction, total_k
//! equals f exactly at every level-k node within ρ_k of the line; further
//! out it is the interpolation of level k + 1, at least 14 of its spacings
//! from the line centre, where cubic interpolation of a Lorentzian wing is
//! accurate to ~10⁻⁴ (error ∝ (h/x)⁴); against direct summation the sum is
//! within 3·10⁻⁵ of the local value (`tests/multigrid.rs`). The same idea (sampling the line core finely
//! and the wings on progressively coarser grids, then interpolating) is
//! used by LBLRTM's line convolution (Clough & Iacono, JGR 100, 16519
//! (1995); Clough et al., JQSRT 91, 233 (2005)) and the RFM's wide/fine
//! meshes (Dudhia, JQSRT 186, 243 (2017)); the formulation here is exact
//! at all level-0 nodes within ρ₀ of every line, which makes it testable
//! against direct summation.
//!
//! A line's top level is the coarsest it needs: the first level whose
//! radius reaches the line's cut-off, or whose wing beyond the radius
//! carries less than a given fraction of the line's area (a rigorous bound
//! on the dropped absorption, see [`LayerLine::tail_fraction`]).
//!
//! Level 0 (spacing h₀ = 2ᵐ δ, a power-of-two multiple of the output
//! spacing δ) is finally interpolated, again with four-point Lagrange, to
//! the output grid. When m = 0 the output points are level-0 nodes and the
//! result is exact near every line.
//!
//! Model card: `docs/models/gas-absorption.md`.

use std::f64::consts::{LN_2, PI};

use crate::lineshape::voigt;

/// Region radius in units of the spacing of the level it is sampled on.
const RADIUS: f64 = 64.0;
/// Ratio of the spacings of consecutive levels.
const RATIO: i64 = 4;

/// What is subtracted from a line inside its cut-off.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Pedestal {
    /// Nothing: the profile drops to zero at the cut-off.
    None,
    /// The Lorentz value at the cut-off, L(c) (LBLRTM, MT_CKD; continuous
    /// at the cut-off).
    Constant,
    /// (2 − x²/c²) L(c): matches the Lorentz value and slope at the
    /// cut-off (LBLRTM's treatment of CO₂, `CONVF4` in `oprop.f90`).
    Quadratic,
}

/// Wing treatment of a gas's lines.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LineShape {
    /// Cut-off distance from the line centre, m⁻¹.
    pub cutoff: f64,
    /// Pedestal subtracted inside the cut-off.
    pub pedestal: Pedestal,
}

impl LineShape {
    /// LBLRTM's convention, which the MT_CKD continua are defined against
    /// (LBLRTM `oprop.f90`, `CONVF4`; Mlawer et al., Phil. Trans. R. Soc. A
    /// 370, 2520 (2012)): every line cut at 25 cm⁻¹ with the Lorentz value
    /// at 25 cm⁻¹ subtracted, CO₂ with the quadratic pedestal. (LBLRTM's
    /// sub-Lorentzian χ factor for CO₂ is set to 1 in the code; the CO₂
    /// continuum carries the far-wing shape.)
    pub fn lblrtm(molecule: u8) -> Self {
        Self {
            cutoff: 2500.0,
            pedestal: if molecule == crate::hitran::molecule::CO2 {
                Pedestal::Quadratic
            } else {
                Pedestal::Constant
            },
        }
    }
}

/// One line in one layer, ready for summation.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LayerLine {
    /// Line centre (pressure-shifted), m⁻¹. Negative for the mirror line
    /// of the Van Vleck–Weisskopf/Huber profile.
    pub centre: f64,
    /// Area factor: the line's contribution is `amplitude · (g_V − pedestal)`.
    pub amplitude: f64,
    /// Doppler half width, m⁻¹.
    pub alpha: f32,
    /// Lorentz half width, m⁻¹.
    pub gamma: f32,
    /// Largest fraction of the line's area that may be dropped from its
    /// wings.
    pub tail_tolerance: f32,
}

impl LayerLine {
    /// Profile value (per unit `amplitude`) at distance `x` from the centre.
    #[inline]
    pub fn profile(&self, x: f64, shape: &LineShape) -> f64 {
        let ax = x.abs();
        if ax > shape.cutoff {
            return 0.0;
        }
        let (a, g) = (self.alpha as f64, self.gamma as f64);
        let c = shape.cutoff;
        let ped = match shape.pedestal {
            Pedestal::None => 0.0,
            Pedestal::Constant => g / (PI * (c * c + g * g)),
            Pedestal::Quadratic => (2.0 - ax * ax / (c * c)) * g / (PI * (c * c + g * g)),
        };
        voigt(x, a, g) - ped
    }

    /// Upper bound on the fraction of the Voigt area beyond distance `r`
    /// from the centre. A Voigt variate is the sum of a Lorentz and a
    /// Gauss variate, so |L + G| > r needs |L| > r/2 or |G| > r/2:
    /// P ≤ 1 − (2/π) atan(r/2γ) + erfc(r√ln2 / 2α), with erfc(u) ≤ e^{−u²}.
    pub fn tail_fraction(&self, r: f64) -> f64 {
        let (a, g) = (self.alpha as f64, self.gamma as f64);
        let lorentz = if g > 0.0 {
            1.0 - 2.0 / PI * (0.5 * r / g).atan()
        } else {
            0.0
        };
        let u = 0.5 * r * LN_2.sqrt() / a;
        lorentz + (-u * u).exp()
    }

    /// Voigt half width at half maximum, Olivero & Longbothum, JQSRT 17,
    /// 233 (1977) (accurate to 0.02 %).
    pub fn half_width(&self) -> f64 {
        let (a, g) = (self.alpha as f64, self.gamma as f64);
        0.5346 * g + (0.2166 * g * g + a * a).sqrt()
    }
}

/// Lagrange weights for nodes −1, 0, 1, 2 at fractional position t.
#[inline]
pub fn lagrange_weights(t: f64) -> [f64; 4] {
    [
        -t * (t - 1.0) * (t - 2.0) / 6.0,
        (t + 1.0) * (t - 1.0) * (t - 2.0) / 2.0,
        -(t + 1.0) * t * (t - 2.0) / 2.0,
        (t + 1.0) * t * (t - 1.0) / 6.0,
    ]
}

/// The level hierarchy for one block of the spectrum and its sums.
#[derive(Debug, Clone)]
pub struct Multigrid {
    origin: f64,
    shape: LineShape,
    h: Vec<f64>,
    lo: Vec<i64>,
    vals: Vec<Vec<f64>>,
    // Per-line scratch: samples on the level above and the current level.
    prev: Vec<f64>,
    cur: Vec<f64>,
    weights: [[f64; 4]; RATIO as usize],
}

impl Multigrid {
    /// Levels over [origin, origin + length] with level-0 spacing `h0`, for
    /// lines with wing treatment `shape`. Enough levels are made that the
    /// top one's radius reaches the cut-off.
    pub fn new(origin: f64, length: f64, h0: f64, shape: LineShape) -> Self {
        assert!(h0 > 0.0 && length >= 0.0);
        let mut h = vec![h0];
        while RADIUS * h[h.len() - 1] < shape.cutoff {
            let last = h[h.len() - 1];
            h.push(last * RATIO as f64);
        }
        let mut lo = Vec::with_capacity(h.len());
        let mut vals = Vec::with_capacity(h.len());
        let mut margin = 0.0;
        for &hk in &h {
            margin += 2.0 * hk;
            let l = (-margin / hk).floor() as i64 - 1;
            let u = ((length + margin) / hk).ceil() as i64 + 1;
            lo.push(l);
            vals.push(vec![0.0; (u - l + 1) as usize]);
        }
        let mut weights = [[0.0; 4]; RATIO as usize];
        for (r, w) in weights.iter_mut().enumerate() {
            *w = lagrange_weights(r as f64 / RATIO as f64);
        }
        Self {
            origin,
            shape,
            h,
            lo,
            vals,
            prev: Vec::new(),
            cur: Vec::new(),
            weights,
        }
    }

    /// Number of levels.
    pub fn levels(&self) -> usize {
        self.h.len()
    }

    /// Spacing of level k.
    pub fn spacing(&self, k: usize) -> f64 {
        self.h[k]
    }

    /// Wavenumbers of the nodes of level k.
    pub fn nodes(&self, k: usize) -> impl Iterator<Item = f64> + '_ {
        let (o, h, l) = (self.origin, self.h[k], self.lo[k]);
        (0..self.vals[k].len()).map(move |i| o + (l + i as i64) as f64 * h)
    }

    /// Values on level k (after [`Self::finish`], level 0 holds the sum).
    pub fn values(&self, k: usize) -> &[f64] {
        &self.vals[k]
    }

    /// Mutable values on level k, e.g. to add a smooth contribution on a
    /// coarse level before [`Self::finish`].
    pub fn values_mut(&mut self, k: usize) -> &mut [f64] {
        &mut self.vals[k]
    }

    /// Sets every level to zero.
    pub fn clear(&mut self) {
        for v in &mut self.vals {
            v.fill(0.0);
        }
    }

    /// The line's top level: the first whose radius reaches the cut-off or
    /// beyond whose radius at most `tail_tolerance` of its area lies.
    pub fn top_level(&self, line: &LayerLine) -> usize {
        let n = self.h.len();
        for k in 0..n {
            let rho = RADIUS * self.h[k];
            if rho >= self.shape.cutoff || line.tail_fraction(rho) <= line.tail_tolerance as f64 {
                return k;
            }
        }
        n - 1
    }

    #[inline]
    fn interp_prev(&self, prev_lo: i64, i: i64) -> f64 {
        let ic = i.div_euclid(RATIO);
        let r = i.rem_euclid(RATIO) as usize;
        let get = |j: i64| -> f64 {
            let q = j - prev_lo;
            if q >= 0 && (q as usize) < self.prev.len() {
                self.prev[q as usize]
            } else {
                0.0
            }
        };
        if r == 0 {
            return get(ic);
        }
        let w = &self.weights[r];
        w[0] * get(ic - 1) + w[1] * get(ic) + w[2] * get(ic + 1) + w[3] * get(ic + 2)
    }

    /// Adds one line.
    pub fn add_line(&mut self, line: &LayerLine) {
        let top = self.top_level(line);
        let c = line.centre - self.origin;
        let mut prev_lo = 0i64;
        self.prev.clear();
        for k in (0..=top).rev() {
            let h = self.h[k];
            let rho = if k == top {
                (RADIUS * h).min(self.shape.cutoff)
            } else {
                RADIUS * h
            };
            let lo = self.lo[k];
            let hi = lo + self.vals[k].len() as i64 - 1;
            let i_min = lo.max(((c - rho) / h).ceil() as i64);
            let i_max = hi.min(((c + rho) / h).floor() as i64);
            if i_min > i_max {
                break;
            }
            self.cur.clear();
            for i in i_min..=i_max {
                let x = i as f64 * h - c;
                let v = line.amplitude * line.profile(x, &self.shape);
                self.cur.push(v);
                let own = if k == top {
                    v
                } else {
                    v - self.interp_prev(prev_lo, i)
                };
                self.vals[k][(i - lo) as usize] += own;
            }
            std::mem::swap(&mut self.prev, &mut self.cur);
            prev_lo = i_min;
        }
    }

    /// Interpolates every level down onto level 0, which then holds the
    /// sum of all lines and smooth contributions.
    pub fn finish(&mut self) {
        for k in (1..self.h.len()).rev() {
            let (fine, coarse) = self.vals.split_at_mut(k);
            let fine = &mut fine[k - 1];
            let coarse = &coarse[0];
            let (lo_f, lo_c) = (self.lo[k - 1], self.lo[k]);
            for (q, v) in fine.iter_mut().enumerate() {
                let i = lo_f + q as i64;
                let ic = i.div_euclid(RATIO);
                let r = i.rem_euclid(RATIO) as usize;
                let b = (ic - lo_c) as usize;
                if r == 0 {
                    *v += coarse[b];
                } else {
                    let w = &self.weights[r];
                    *v += w[0] * coarse[b - 1]
                        + w[1] * coarse[b]
                        + w[2] * coarse[b + 1]
                        + w[3] * coarse[b + 2];
                }
            }
        }
    }

    /// Multiplies level 0 by `f(ν)` at its nodes (after [`Self::finish`]).
    pub fn scale_level0(&mut self, f: impl Fn(f64) -> f64) {
        let (o, h, l) = (self.origin, self.h[0], self.lo[0]);
        for (i, v) in self.vals[0].iter_mut().enumerate() {
            *v *= f(o + (l + i as i64) as f64 * h);
        }
    }

    /// Wavenumber range covered by the levels (lines centred further than
    /// the cut-off outside it cannot contribute).
    pub fn coverage(&self) -> (f64, f64) {
        let k = self.h.len() - 1;
        let (h, l) = (self.h[k], self.lo[k]);
        let n = self.vals[k].len() as i64;
        (
            self.origin + l as f64 * h,
            self.origin + (l + n - 1) as f64 * h,
        )
    }

    /// Adds level 0, interpolated, to the output grid `origin + j δ`,
    /// j = 0 … out.len()−1, where h₀ = 2^`m` δ.
    pub fn add_to_output(&self, m: u32, out: &mut [f64]) {
        let ratio = 1usize << m;
        let w: Vec<[f64; 4]> = (0..ratio)
            .map(|r| lagrange_weights(r as f64 / ratio as f64))
            .collect();
        let v = &self.vals[0];
        let lo = self.lo[0];
        for (j, o) in out.iter_mut().enumerate() {
            let ic = (j >> m) as i64;
            let r = j & (ratio - 1);
            let b = (ic - lo) as usize;
            if r == 0 {
                *o += v[b];
            } else {
                let w = &w[r];
                *o += w[0] * v[b - 1] + w[1] * v[b] + w[2] * v[b + 1] + w[3] * v[b + 2];
            }
        }
    }
}
