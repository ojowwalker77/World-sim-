//! Grid-point transport of water and other tracers on the Gaussian grid
//! of the spectral model: the flux-form semi-Lagrangian scheme of Lin &
//! Rood (Mon. Wea. Rev. 124, 2046–2070 (1996); LR96), in the form of Lin
//! (Mon. Wea. Rev. 132, 2293–2307 (2004), eqs. 7–17 and 29–31), with the
//! piecewise-parabolic method of Colella & Woodward (J. Comput. Phys. 54,
//! 174–201 (1984); CW84) as the one-dimensional flux.
//!
//! Spectral transport of moisture and condensate undershoots below zero
//! next to sharp edges (Gibbs oscillations); this scheme is conservative,
//! keeps a constant mixing ratio constant, and is monotone, so mixing
//! ratios stay non-negative.
//!
//! # Grid
//!
//! Finite-volume cells around the Gaussian points: in longitude, faces
//! halfway between the points; in μ = sin φ, the cell of latitude j spans
//! the Gaussian weight w_j, μ_{j+½} = −1 + Σ_{i≤j} w_i, so that cell
//! areas a² Δλ w_j are exactly the quadrature weights of the spectral
//! model and the poles are cell faces with no flux.
//!
//! # One step (per σ layer, then per column)
//!
//! With pseudo-density δp = Δσ p_s, Courant numbers from the time-mean
//! winds (C-grid: u at east faces, V = v cos φ at μ faces) and the 1-D
//! flux operators F (zonal) and G (meridional) of the swept volumes:
//!
//! ```text
//! inner (advective) half steps   q^λ = q + ½ [F(q) + q C_λ]
//!                                q^μ = q + ½ [G(q) + q C_μ]
//! mass fluxes                    X = flux of δp^μ,   Y = flux of δp^λ
//! air                            δp* = δp − δ_λX − δ_μY
//! tracer                         Q*  = δp q − δ_λ(X q̂^μ) − δ_μ(Y q̂^λ)
//! ```
//!
//! where C = −F(1) is the deformation of the swept volumes and q̂ the mean
//! mixing ratio over a swept volume (Lin 2004 eqs. 7–14, 17). The vertical
//! mass flux then follows from the σ continuity equation so that every
//! layer ends as δp = Δσ p_s*, p_s* = Σ δp* (exact consistency of the
//! horizontal and vertical fluxes); the vertical transport is the same
//! flux form with PPM in the vertical, and q = Q/δp.
//!
//! Model card: `docs/models/tracer-transport.md`.

use rayon::prelude::*;

/// Finite-volume cells of a Gaussian grid (latitude-major, south to
/// north, as `SphericalHarmonics`).
#[derive(Debug, Clone)]
pub struct GaussianCells {
    nlat: usize,
    nlon: usize,
    /// μ at the cell faces, nlat + 1 values from −1 to 1.
    mu_edge: Vec<f64>,
    /// Cell widths in μ (Gaussian weights).
    width: Vec<f64>,
    /// cos φ at the Gaussian latitudes.
    cos_center: Vec<f64>,
    radius: f64,
}

impl GaussianCells {
    /// Cells for Gaussian latitudes `sin_lat` (ascending) with weights
    /// `weights` (summing to 2), `nlon` (even) longitudes and sphere radius
    /// `radius` (m).
    pub fn new(sin_lat: &[f64], weights: &[f64], nlon: usize, radius: f64) -> Self {
        assert!(nlon % 2 == 0, "the pole treatment needs an even nlon");
        let nlat = sin_lat.len();
        let mut mu_edge = vec![-1.0; nlat + 1];
        for j in 0..nlat {
            mu_edge[j + 1] = mu_edge[j] + weights[j];
        }
        debug_assert!((mu_edge[nlat] - 1.0).abs() < 1e-12);
        mu_edge[nlat] = 1.0;
        Self {
            nlat,
            nlon,
            mu_edge,
            width: weights.to_vec(),
            cos_center: sin_lat.iter().map(|m| (1.0 - m * m).sqrt()).collect(),
            radius,
        }
    }

    /// Number of latitudes.
    pub fn nlat(&self) -> usize {
        self.nlat
    }

    /// Number of longitudes.
    pub fn nlon(&self) -> usize {
        self.nlon
    }

    /// μ = sin φ at the cell faces (nlat + 1 values, −1 to 1).
    pub fn mu_edges(&self) -> &[f64] {
        &self.mu_edge
    }

    /// Area of a cell of latitude row j, m².
    pub fn area(&self, j: usize) -> f64 {
        self.radius * self.radius * self.dlambda() * self.width[j]
    }

    /// ∫ f dA over the sphere for a grid field (latitude-major).
    pub fn integrate(&self, f: &[f64]) -> f64 {
        (0..self.nlat)
            .map(|j| self.area(j) * f[j * self.nlon..(j + 1) * self.nlon].iter().sum::<f64>())
            .sum()
    }

    fn dlambda(&self) -> f64 {
        2.0 * std::f64::consts::PI / self.nlon as f64
    }

    /// Zonal Courant numbers at the east faces from u there (m s⁻¹).
    fn zonal_courant(&self, u_face: &[f64], dt: f64) -> Vec<f64> {
        let d = self.radius * self.dlambda();
        u_face
            .iter()
            .enumerate()
            .map(|(n, u)| u * dt / (d * self.cos_center[n / self.nlon]))
            .collect()
    }

    /// Meridional swept μ-widths at the interior μ faces from V = v cos φ
    /// there (m s⁻¹): (nlat + 1) × nlon, zero at the poles.
    fn meridional_sweep(&self, v_cos_face: &[f64], dt: f64) -> Vec<f64> {
        let nlon = self.nlon;
        let mut d = vec![0.0; (self.nlat + 1) * nlon];
        for j in 1..self.nlat {
            for i in 0..nlon {
                d[j * nlon + i] = v_cos_face[j * nlon + i] * dt / self.radius;
            }
        }
        d
    }

    /// Largest meridional Courant number |Δμ|/w of the upstream cell.
    fn max_meridional_courant(&self, sweep: &[f64]) -> f64 {
        let nlon = self.nlon;
        let mut c: f64 = 0.0;
        for j in 1..self.nlat {
            for i in 0..nlon {
                let s = sweep[j * nlon + i];
                let up = if s > 0.0 { j - 1 } else { j };
                c = c.max(s.abs() / self.width[up]);
            }
        }
        c
    }
}

/// PPM parabola of a cell: left and right edge values and the curvature
/// coefficient q₆ (CW84 eqs. 1.5–1.10, monotonicity constraint 1.10).
#[derive(Debug, Clone, Copy)]
struct Parabola {
    left: f64,
    right: f64,
    q6: f64,
}

impl Parabola {
    /// Mean over the rightmost fraction y of the cell (CW84 eq. 1.12).
    fn right_mean(&self, y: f64) -> f64 {
        let da = self.right - self.left;
        self.right - 0.5 * y * (da - (1.0 - 2.0 / 3.0 * y) * self.q6)
    }

    /// Mean over the leftmost fraction y of the cell.
    fn left_mean(&self, y: f64) -> f64 {
        let da = self.right - self.left;
        self.left + 0.5 * y * (da + (1.0 - 2.0 / 3.0 * y) * self.q6)
    }
}

/// Monotone PPM parabolas of the n cells of `ext`, which holds the n cell
/// means with two ghost cells on each side.
fn parabolas(ext: &[f64]) -> Vec<Parabola> {
    let n = ext.len() - 4;
    // Limited mean slopes δ_m a (CW84 eq. 1.8), cells 1..n+2 of ext.
    let mut dm = vec![0.0; ext.len()];
    for c in 1..ext.len() - 1 {
        let (l, m, r) = (ext[c - 1], ext[c], ext[c + 1]);
        if (r - m) * (m - l) > 0.0 {
            let d = 0.5 * (r - l);
            let lim = (2.0 * (m - l).abs()).min(2.0 * (r - m).abs());
            dm[c] = d.abs().min(lim).copysign(d);
        }
    }
    // Right-edge value of cell c of ext (CW84 eq. 1.6, uniform cells).
    let edge = |c: usize| 0.5 * (ext[c] + ext[c + 1]) - (dm[c + 1] - dm[c]) / 6.0;
    (0..n)
        .map(|i| {
            let c = i + 2;
            let a = ext[c];
            let (mut l, mut r) = (edge(c - 1), edge(c));
            if (r - a) * (a - l) <= 0.0 {
                l = a;
                r = a;
            } else {
                let da = r - l;
                let x = da * (a - 0.5 * (l + r));
                if x > da * da / 6.0 {
                    l = 3.0 * a - 2.0 * r;
                } else if -da * da / 6.0 > x {
                    r = 3.0 * a - 2.0 * l;
                }
            }
            Parabola {
                left: l,
                right: r,
                q6: 6.0 * (a - 0.5 * (l + r)),
            }
        })
        .collect()
}

/// Zonal fluxes along one periodic row: for Courant numbers `c` at the
/// east faces (in cells, any size), the integral of f over the volume
/// swept through each east face, in cell units.
fn zonal_fluxes(f: &[f64], c: &[f64]) -> Vec<f64> {
    let n = f.len();
    let mut ext = Vec::with_capacity(n + 4);
    ext.extend_from_slice(&f[n - 2..]);
    ext.extend_from_slice(f);
    ext.extend_from_slice(&f[..2]);
    let p = parabolas(&ext);
    let wrap = |k: isize| k.rem_euclid(n as isize) as usize;
    (0..n)
        .map(|i| {
            let ci = c[i];
            let m = ci.abs().floor() as isize;
            let y = ci.abs() - m as f64;
            if ci >= 0.0 {
                let mut s: f64 = (0..m).map(|k| f[wrap(i as isize - k)]).sum();
                if y > 0.0 {
                    s += y * p[wrap(i as isize - m)].right_mean(y);
                }
                s
            } else {
                let mut s: f64 = (0..m).map(|k| f[wrap(i as isize + 1 + k)]).sum();
                if y > 0.0 {
                    s += y * p[wrap(i as isize + 1 + m)].left_mean(y);
                }
                -s
            }
        })
        .collect()
}

impl GaussianCells {
    /// Zonal flux-form operator over the whole grid: fluxes at east faces
    /// (cell units) of field f.
    fn zonal(&self, f: &[f64], c: &[f64]) -> Vec<f64> {
        let nlon = self.nlon;
        let mut out = Vec::with_capacity(f.len());
        for j in 0..self.nlat {
            let r = j * nlon..(j + 1) * nlon;
            out.extend(zonal_fluxes(&f[r.clone()], &c[r]));
        }
        out
    }

    /// Meridional fluxes (μ-width units) at the μ faces of field f, for
    /// swept μ-widths `s` with |s| ≤ the upstream width: (nlat + 1) × nlon,
    /// zero at the poles. Ghost cells across a pole are the cells at the
    /// opposite longitude.
    fn meridional(&self, f: &[f64], s: &[f64]) -> Vec<f64> {
        let (nlat, nlon) = (self.nlat, self.nlon);
        let half = nlon / 2;
        let mut flux = vec![0.0; (nlat + 1) * nlon];
        let mut ext = vec![0.0; nlat + 4];
        for i in 0..nlon {
            let o = (i + half) % nlon;
            ext[0] = f[nlon + o];
            ext[1] = f[o];
            for j in 0..nlat {
                ext[j + 2] = f[j * nlon + i];
            }
            ext[nlat + 2] = f[(nlat - 1) * nlon + o];
            ext[nlat + 3] = f[(nlat - 2) * nlon + o];
            let p = parabolas(&ext);
            for j in 1..nlat {
                let sw = s[j * nlon + i];
                flux[j * nlon + i] = if sw > 0.0 {
                    sw * p[j - 1].right_mean(sw / self.width[j - 1])
                } else if sw < 0.0 {
                    sw * p[j].left_mean(-sw / self.width[j])
                } else {
                    0.0
                };
            }
        }
        flux
    }

    /// One 2-D LR96 step of one layer: pseudo-density `dp` and the mixing
    /// ratios `q` (each a grid field) for Courant numbers `cx` and swept
    /// widths `sy`. Returns the new δp; the tracers become tracer masses
    /// Q = δp q (divide by the final δp after the vertical step).
    fn horizontal(&self, dp: &[f64], q: &mut [Vec<f64>], cx: &[f64], sy: &[f64]) -> Vec<f64> {
        let (nlat, nlon) = (self.nlat, self.nlon);
        let size = nlat * nlon;
        // Deformations C = δ(Courant) per cell.
        let cdx: Vec<f64> = (0..size)
            .map(|n| {
                let (j, i) = (n / nlon, n % nlon);
                cx[n] - cx[j * nlon + (i + nlon - 1) % nlon]
            })
            .collect();
        let cdy: Vec<f64> = (0..size)
            .map(|n| {
                let j = n / nlon;
                (sy[n + nlon] - sy[n]) / self.width[j]
            })
            .collect();
        let div_x = |fl: &[f64], n: usize| {
            let (j, i) = (n / nlon, n % nlon);
            fl[n] - fl[j * nlon + (i + nlon - 1) % nlon]
        };
        let div_y = |fl: &[f64], n: usize| (fl[n + nlon] - fl[n]) / self.width[n / nlon];
        // Inner advective half steps of a field.
        let inner = |f: &[f64]| -> (Vec<f64>, Vec<f64>) {
            let fx = self.zonal(f, cx);
            let fy = self.meridional(f, sy);
            let fl: Vec<f64> = (0..size)
                .map(|n| f[n] + 0.5 * (-div_x(&fx, n) + f[n] * cdx[n]))
                .collect();
            let fm: Vec<f64> = (0..size)
                .map(|n| f[n] + 0.5 * (-div_y(&fy, n) + f[n] * cdy[n]))
                .collect();
            (fl, fm)
        };
        let (dp_l, dp_m) = inner(dp);
        let x = self.zonal(&dp_m, cx);
        let y = self.meridional(&dp_l, sy);
        let dp_new: Vec<f64> = (0..size)
            .map(|n| dp[n] - div_x(&x, n) - div_y(&y, n))
            .collect();
        for qs in q.iter_mut() {
            let (q_l, q_m) = inner(qs);
            // Mean mixing ratio over each swept volume.
            let fx = self.zonal(&q_m, cx);
            let fy = self.meridional(&q_l, sy);
            let tx: Vec<f64> = (0..size)
                .map(|n| {
                    if cx[n] != 0.0 {
                        x[n] * fx[n] / cx[n]
                    } else {
                        0.0
                    }
                })
                .collect();
            let ty: Vec<f64> = (0..(nlat + 1) * nlon)
                .map(|n| {
                    if sy[n] != 0.0 {
                        y[n] * fy[n] / sy[n]
                    } else {
                        0.0
                    }
                })
                .collect();
            for n in 0..size {
                qs[n] = dp[n] * qs[n] - div_x(&tx, n) - div_y(&ty, n);
            }
        }
        dp_new
    }
}

/// Vertical flux-form transport of one column, top (k = 0) to bottom:
/// layer air masses `dp` (Pa) and tracer masses `q` (Q = δp q, per
/// tracer) with downward mass fluxes `w` through the K − 1 interior half
/// levels accumulated over the step (Pa). Sub-steps keep the Courant
/// number below one. Returns the final δp and leaves mixing ratios in `q`.
fn vertical(dp: &mut [f64], q: &mut [Vec<f64>], w: &[f64]) {
    let nk = dp.len();
    let end: Vec<f64> = (0..nk)
        .map(|k| {
            let top = if k > 0 { w[k - 1] } else { 0.0 };
            let bot = if k + 1 < nk { w[k] } else { 0.0 };
            dp[k] + top - bot
        })
        .collect();
    // Courant numbers against the smaller of the start and end masses
    // (δp changes linearly through the sub-steps).
    let mut courant: f64 = 0.0;
    for k in 0..nk - 1 {
        let up = if w[k] > 0.0 { k } else { k + 1 };
        courant = courant.max(w[k].abs() / dp[up].min(end[up]));
    }
    let steps = (courant / 0.95).ceil().max(1.0) as usize;
    let frac = 1.0 / steps as f64;
    let mut mix: Vec<Vec<f64>> = q
        .iter()
        .map(|t| t.iter().zip(dp.iter()).map(|(a, b)| a / b).collect())
        .collect();
    let mut ext = vec![0.0; nk + 4];
    for _ in 0..steps {
        let new_dp: Vec<f64> = (0..nk)
            .map(|k| {
                let top = if k > 0 { w[k - 1] } else { 0.0 };
                let bot = if k + 1 < nk { w[k] } else { 0.0 };
                dp[k] + frac * (top - bot)
            })
            .collect();
        for m in mix.iter_mut() {
            ext[0] = m[0];
            ext[1] = m[0];
            ext[2..nk + 2].copy_from_slice(m);
            ext[nk + 2] = m[nk - 1];
            ext[nk + 3] = m[nk - 1];
            let p = parabolas(&ext);
            // Tracer flux through each interior half level.
            let flux: Vec<f64> = (0..nk - 1)
                .map(|k| {
                    let s = frac * w[k];
                    if s > 0.0 {
                        s * p[k].right_mean(s / dp[k])
                    } else if s < 0.0 {
                        s * p[k + 1].left_mean(-s / dp[k + 1])
                    } else {
                        0.0
                    }
                })
                .collect();
            for k in 0..nk {
                let top = if k > 0 { flux[k - 1] } else { 0.0 };
                let bot = if k + 1 < nk { flux[k] } else { 0.0 };
                m[k] = (dp[k] * m[k] + top - bot) / new_dp[k];
            }
        }
        dp.copy_from_slice(&new_dp);
    }
    for (t, m) in q.iter_mut().zip(mix) {
        *t = m;
    }
}

/// Grid-point tracer transport for a σ-level model.
#[derive(Debug, Clone)]
pub struct TracerTransport {
    cells: GaussianCells,
    /// Δσ of each layer, top to bottom.
    dsigma: Vec<f64>,
}

/// Result of a transport step.
#[derive(Debug, Clone, PartialEq)]
pub struct TransportStep {
    /// Surface pressure implied by the transported air, p_s* = Σ δp*, Pa
    /// (grid).
    pub surface_pressure: Vec<f64>,
    /// Number of horizontal sub-steps taken (meridional Courant < 1).
    pub substeps: usize,
}

impl TracerTransport {
    /// Transport on `cells` for layers with σ half levels `sigma_half`
    /// (K + 1 values, 0 at the top, 1 at the surface).
    pub fn new(cells: GaussianCells, sigma_half: &[f64]) -> Self {
        Self {
            cells,
            dsigma: sigma_half.windows(2).map(|w| w[1] - w[0]).collect(),
        }
    }

    /// The finite-volume cells.
    pub fn cells(&self) -> &GaussianCells {
        &self.cells
    }

    /// Moves the mixing ratios `tracers` (tracer × level × grid, kg kg⁻¹)
    /// over `dt` seconds with the time-mean winds of the step: zonal wind
    /// at the east faces `u_face` and V = v cos φ at the μ faces
    /// `v_cos_face` ((nlat + 1) × nlon per level; pole rows ignored), m
    /// s⁻¹, starting from surface pressure `ps` (Pa, grid). The vertical
    /// mass flux is the one that keeps the layers on σ levels of the
    /// transported surface pressure, which is returned.
    pub fn step(
        &self,
        dt: f64,
        ps: &[f64],
        u_face: &[Vec<f64>],
        v_cos_face: &[Vec<f64>],
        tracers: &mut [Vec<Vec<f64>>],
    ) -> TransportStep {
        let cells = &self.cells;
        let nk = self.dsigma.len();
        let size = ps.len();
        // Horizontal sub-steps from the largest meridional Courant number.
        let cmax = (0..nk)
            .into_par_iter()
            .map(|k| cells.max_meridional_courant(&cells.meridional_sweep(&v_cos_face[k], dt)))
            .reduce(|| 0.0, f64::max);
        let substeps = (cmax / 0.95).ceil().max(1.0) as usize;
        let h = dt / substeps as f64;
        // Per layer: horizontal transport of δp and tracer mass.
        let layers: Vec<(Vec<f64>, Vec<Vec<f64>>)> = (0..nk)
            .into_par_iter()
            .map(|k| {
                let cx = cells.zonal_courant(&u_face[k], h);
                let sy = cells.meridional_sweep(&v_cos_face[k], h);
                let mut dp: Vec<f64> = ps.iter().map(|p| p * self.dsigma[k]).collect();
                let mut q: Vec<Vec<f64>> = tracers.iter().map(|t| t[k].clone()).collect();
                for s in 0..substeps {
                    let next = cells.horizontal(&dp, &mut q, &cx, &sy);
                    if s + 1 < substeps {
                        for t in q.iter_mut() {
                            for (x, d) in t.iter_mut().zip(&next) {
                                *x /= d;
                            }
                        }
                    }
                    dp = next;
                }
                (dp, q)
            })
            .collect();
        // New surface pressure and, per column, the vertical step.
        let ps_new: Vec<f64> = (0..size)
            .map(|n| layers.iter().map(|(d, _)| d[n]).sum())
            .collect();
        let nt = tracers.len();
        let columns: Vec<Vec<Vec<f64>>> = (0..size)
            .into_par_iter()
            .map(|n| {
                let mut dp: Vec<f64> = layers.iter().map(|(d, _)| d[n]).collect();
                let mut q: Vec<Vec<f64>> = (0..nt)
                    .map(|t| layers.iter().map(|(_, l)| l[t][n]).collect())
                    .collect();
                // Downward mass flux through each interior half level that
                // brings every layer to Δσ p_s*.
                let mut w = vec![0.0; nk.saturating_sub(1)];
                let mut acc = 0.0;
                for k in 0..nk - 1 {
                    acc += dp[k] - self.dsigma[k] * ps_new[n];
                    w[k] = acc;
                }
                vertical(&mut dp, &mut q, &w);
                q
            })
            .collect();
        for (t, tr) in tracers.iter_mut().enumerate() {
            for (k, lev) in tr.iter_mut().enumerate() {
                for (n, x) in lev.iter_mut().enumerate() {
                    *x = columns[n][t][k];
                }
            }
        }
        TransportStep {
            surface_pressure: ps_new,
            substeps,
        }
    }
}
