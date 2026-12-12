//! Line-by-line longwave reference: spectrally resolved thermal fluxes of a
//! clear-sky column from HITRAN lines and the MT_CKD continua.
//!
//! This is the benchmark that fast gas optics are fitted to and checked
//! against. For each layer the absorption optical depth is
//!
//! ```text
//! τ(ν) = R(ν, T) Σ_lines N S(T) / R(ν*, T) [g_V(ν − ν*) − pedestal + mirror]
//!        + continua(ν)
//! ```
//!
//! - S(T), ν* (pressure-shifted), Doppler and Lorentz widths from
//!   [`crate::hitran`]; the Voigt profile g_V from [`crate::lineshape`];
//! - R(ν, T) = ν tanh(c₂ν/2T), the radiation term: with it the profile is
//!   the Van Vleck–Huber form, symmetric about ν = 0 (each line has a mirror
//!   at −ν*, which matters below 25 cm⁻¹), and the intensity at the line
//!   centre is exactly S(T) (Clough, Kneizys & Davies, Atmos. Res. 23, 229
//!   (1989), eq. 3; LBLRTM `RADFN`);
//! - lines cut at 25 cm⁻¹ with the LBLRTM pedestal
//!   ([`crate::multigrid::LineShape::lblrtm`]), the convention the MT_CKD
//!   continua are defined against;
//! - continua: water vapour [`crate::continuum`], CO₂, O₃, O₂, N₂
//!   [`crate::continua`];
//! - summation by [`crate::multigrid`], each layer on its own level-0 grid
//!   (at least `sample` points per Voigt half width, as LBLRTM's
//!   `SAMPLE = 4`), interpolated to the common output grid.
//!
//! Weak lines are dropped with a rigorous bound: per gas and layer the
//! weakest lines are dropped while the sum of their areas N S φ (φ the
//! largest ratio R(ν)/R(ν*) over the line's range) stays below half of the
//! layer's share of `budget`, and the wings of the rest are cut once less
//! than the other half (shared equally) lies beyond
//! ([`crate::multigrid::LayerLine::tail_fraction`]). So per gas the dropped
//! ∫τ dν summed over the column is at most `budget`.
//!
//! Radiative transfer is that of [`crate::longwave::fluxes_no_scattering`]
//! (Gauss–Legendre angles, no scattering) with a Planck source linear in
//! optical depth between the half-level temperatures across each layer,
//! as CKDMIP prescribes (Hogan & Matricardi 2020, §3.4); the tests check
//! it against `fluxes_no_scattering` with the layer source at the mean of
//! the two half-level values, which is the same straight line.
//!
//! Optical depths are kept in four groups (base = H₂O, O₃, O₂, N₂; CO₂;
//! CH₄; N₂O) so that one line-by-line pass serves several concentration
//! scenarios, each a scale factor per group. This is exact for the lines'
//! areas and the CO₂ continuum; it neglects the change of self-broadening
//! with concentration, as CKDMIP does for its well-mixed gases (Hogan &
//! Matricardi, GMD 13, 6501 (2020), §3.1).
//!
//! Model card: `docs/models/gas-absorption.md`.

use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

use crate::continua::{self, Selection};
use crate::continuum::{mt_ckd_h2o, radiation_term};
use crate::hitran::{molecule, Line, T_REF};
use crate::lbl::Conditions;
use crate::lineshape::doppler_hwhm;
use crate::longwave::{linear_source_weights, AngularQuadrature};
use crate::multigrid::{LayerLine, LineShape, Multigrid};
use crate::planck::radiance_wavenumber;

/// The gases with lines, in the order of [`Layer::amounts`].
pub const GASES: [u8; 7] = [
    molecule::H2O,
    molecule::CO2,
    molecule::O3,
    molecule::N2O,
    molecule::CH4,
    molecule::O2,
    molecule::N2,
];

/// Number of optical-depth groups that scenarios scale independently.
pub const GROUPS: usize = 4;

/// Group of a molecule: 0 base (H₂O, O₃, O₂, N₂), 1 CO₂, 2 CH₄, 3 N₂O.
pub fn group_of(m: u8) -> usize {
    match m {
        molecule::CO2 => 1,
        molecule::CH4 => 2,
        molecule::N2O => 3,
        _ => 0,
    }
}

/// One homogeneous layer.
#[derive(Debug, Clone, PartialEq)]
pub struct Layer {
    /// Pressure, Pa.
    pub pressure: f64,
    /// Temperature, K.
    pub temperature: f64,
    /// Column amounts of [`GASES`], molecules m⁻².
    pub amounts: [f64; 7],
    /// Column amount of all molecules, molecules m⁻².
    pub total: f64,
}

/// A column: layers from the top down and the half-level temperatures.
#[derive(Debug, Clone, PartialEq)]
pub struct Column {
    /// Layers, k = 0 at the top.
    pub layers: Vec<Layer>,
    /// Temperatures of the K + 1 half levels, K.
    pub t_half: Vec<f64>,
    /// Surface skin temperature, K.
    pub t_surface: f64,
    /// Surface emissivity (grey).
    pub emissivity: f64,
}

/// A uniform piece of the output grid: points at start + (j + ½) step.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Range {
    /// Lower edge, m⁻¹.
    pub start: f64,
    /// Upper edge, m⁻¹.
    pub end: f64,
    /// Spacing, m⁻¹.
    pub step: f64,
}

/// Numerical settings.
#[derive(Debug, Clone, PartialEq)]
pub struct Settings {
    /// Output grid, contiguous ranges in ascending order.
    pub ranges: Vec<Range>,
    /// Width of the blocks the spectrum is processed in, m⁻¹; band edges
    /// and range edges must be multiples of it.
    pub block: f64,
    /// Band edges for the reported fluxes, m⁻¹.
    pub band_edges: Vec<f64>,
    /// Largest ∫τ dν (m⁻¹) dropped per gas over the column.
    pub budget: f64,
    /// Smallest number of level-0 points per Voigt half width.
    pub sample: f64,
    /// Largest level-0 spacing, m⁻¹.
    pub max_h0: f64,
    /// Number of Gauss–Legendre angles per hemisphere.
    pub angles: usize,
    /// Also compute every scenario with one angle at μ = 1/d (CKDMIP's
    /// single-angle files use d = 1.66); [`fluxes`] returns those after
    /// the Gauss–Legendre results.
    pub also_diffusivity: Option<f64>,
    /// Worker threads (0: all available).
    pub threads: usize,
    /// Concentration scenarios: scale factor per group.
    pub scenarios: Vec<[f64; GROUPS]>,
    /// Line centres (m⁻¹) taking part in the weak-line selection; `None`:
    /// the output range widened by two cut-offs. Setting it to a full
    /// run's range makes a run over part of the spectrum select the same
    /// lines, and so reproduce that part of the full run.
    pub line_range: Option<(f64, f64)>,
}

impl Settings {
    /// The CKDMIP longwave protocol (Hogan & Matricardi 2020, §3): 0–3260
    /// cm⁻¹ at 0.0002 (below 1300), 0.001 (1300–1700) and 0.005 cm⁻¹, four
    /// Gauss–Legendre angles, the 13 RRTMG bands.
    pub fn ckdmip() -> Self {
        let cm = 100.0;
        Self {
            ranges: vec![
                Range {
                    start: 0.0,
                    end: 1300.0 * cm,
                    step: 0.0002 * cm,
                },
                Range {
                    start: 1300.0 * cm,
                    end: 1700.0 * cm,
                    step: 0.001 * cm,
                },
                Range {
                    start: 1700.0 * cm,
                    end: 3260.0 * cm,
                    step: 0.005 * cm,
                },
            ],
            block: 5.0 * cm,
            band_edges: [
                0.0, 350.0, 500.0, 630.0, 700.0, 820.0, 980.0, 1080.0, 1180.0, 1390.0, 1480.0,
                1800.0, 2080.0, 3260.0,
            ]
            .iter()
            .map(|v| v * cm)
            .collect(),
            budget: 0.002 * cm,
            sample: 4.0,
            max_h0: 0.02 * cm,
            angles: 4,
            also_diffusivity: None,
            threads: 0,
            scenarios: vec![[1.0; GROUPS]],
            line_range: None,
        }
    }
}

/// Fluxes of one scenario.
#[derive(Debug, Clone, PartialEq)]
pub struct Fluxes {
    /// Band edges, m⁻¹.
    pub band_edges: Vec<f64>,
    /// Upward flux per band and half level (top first), W m⁻².
    pub up: Vec<Vec<f64>>,
    /// Downward flux per band and half level, W m⁻².
    pub dn: Vec<Vec<f64>>,
    /// Block edges, m⁻¹.
    pub block_edges: Vec<f64>,
    /// Upward flux at the top per block, W m⁻².
    pub block_toa_up: Vec<f64>,
    /// Downward flux at the surface per block, W m⁻².
    pub block_surface_dn: Vec<f64>,
}

impl Fluxes {
    /// Upward flux summed over bands, per half level.
    pub fn total_up(&self) -> Vec<f64> {
        sum_bands(&self.up)
    }
    /// Downward flux summed over bands, per half level.
    pub fn total_dn(&self) -> Vec<f64> {
        sum_bands(&self.dn)
    }
}

fn sum_bands(b: &[Vec<f64>]) -> Vec<f64> {
    let mut out = vec![0.0; b[0].len()];
    for band in b {
        for (o, v) in out.iter_mut().zip(band) {
            *o += v;
        }
    }
    out
}

/// Statistics of the line selection.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct SelectionStats {
    /// Lines considered per gas (in range).
    pub considered: [usize; 7],
    /// Lines kept per gas, summed over layers.
    pub kept: [usize; 7],
    /// ∫τ dν dropped per gas (upper bound), summed over layers, m⁻¹.
    pub dropped: [f64; 7],
    /// Thread time spent on optical depths, s.
    pub optics_seconds: f64,
    /// Thread time spent on radiative transfer, s.
    pub transfer_seconds: f64,
}

/// Lines of one layer ready for summation, per group, sorted by centre.
struct LayerLines {
    groups: [Vec<LayerLine>; GROUPS],
}

fn gas_index(m: u8) -> Option<usize> {
    GASES.iter().position(|&g| g == m)
}

fn prepare_layer(
    lines: &[Vec<&Line>; 7],
    layer: &Layer,
    budget: f64,
    stats: &mut SelectionStats,
) -> LayerLines {
    let t = layer.temperature;
    let p = layer.pressure;
    let mut groups: [Vec<LayerLine>; GROUPS] = Default::default();
    for (gi, gas_lines) in lines.iter().enumerate() {
        let n = layer.amounts[gi];
        if n <= 0.0 || gas_lines.is_empty() {
            continue;
        }
        let shape = LineShape::lblrtm(GASES[gi]);
        let p_self = p * n / layer.total;
        let mut q_cache: Vec<((u8, u8), f64)> = Vec::new();
        // (area bound N S φ, prepared line)
        let mut cand: Vec<(f64, LayerLine)> = Vec::with_capacity(gas_lines.len());
        for line in gas_lines {
            let key = (line.molecule, line.iso);
            let q = match q_cache.iter().find(|(k, _)| *k == key) {
                Some((_, q)) => *q,
                None => {
                    let iso = line.isotopologue();
                    let q = iso.partition_sum(T_REF) / iso.partition_sum(t);
                    q_cache.push((key, q));
                    q
                }
            };
            let s = n * line.intensity_with_q_ratio(t, q);
            let c = line.center(p, p_self);
            if c <= 0.0 || s <= 0.0 {
                continue;
            }
            let r_c = radiation_term(c, t);
            let phi = radiation_term(c + shape.cutoff, t) / r_c;
            let alpha = doppler_hwhm(line.nu, t, line.isotopologue().molar_mass);
            let gamma = line.lorentz_hwhm(t, p, p_self);
            cand.push((
                s * phi,
                LayerLine {
                    centre: c,
                    amplitude: s / r_c,
                    alpha: alpha as f32,
                    gamma: gamma as f32,
                    tail_tolerance: 0.0,
                },
            ));
        }
        stats.considered[gi] = gas_lines.len();
        // Drop the weakest within half the budget.
        cand.sort_by(|a, b| a.0.total_cmp(&b.0));
        let half = 0.5 * budget;
        let mut acc = 0.0;
        let mut first = 0;
        while first < cand.len() && acc + cand[first].0 <= half {
            acc += cand[first].0;
            first += 1;
        }
        let kept = cand.len() - first;
        stats.kept[gi] += kept;
        stats.dropped[gi] += acc + if kept > 0 { half } else { 0.0 };
        let per_line = if kept > 0 { half / kept as f64 } else { 0.0 };
        let g = &mut groups[group_of(GASES[gi])];
        for (w, mut l) in cand.drain(first..) {
            l.tail_tolerance = (per_line / w).min(1.0) as f32;
            g.push(l);
            if l.centre < shape.cutoff {
                g.push(LayerLine {
                    centre: -l.centre,
                    ..l
                });
            }
        }
    }
    for g in &mut groups {
        g.sort_by(|a, b| a.centre.total_cmp(&b.centre));
    }
    LayerLines { groups }
}

/// One block of the output grid.
#[derive(Debug, Clone, Copy)]
struct Block {
    start: f64,
    step: f64,
    n: usize,
    band: usize,
}

fn blocks(s: &Settings) -> Vec<Block> {
    let mut out = Vec::new();
    for r in &s.ranges {
        let nb = ((r.end - r.start) / s.block).round() as usize;
        assert!(
            ((r.end - r.start) - nb as f64 * s.block).abs() < 1e-6 * s.block,
            "range not a multiple of the block"
        );
        let n = (s.block / r.step).round() as usize;
        for b in 0..nb {
            let start = r.start + b as f64 * s.block;
            let mid = start + 0.5 * s.block;
            let band = s
                .band_edges
                .windows(2)
                .position(|w| mid >= w[0] && mid < w[1])
                .expect("block outside the bands");
            out.push(Block {
                start,
                step: r.step,
                n,
                band,
            });
        }
    }
    out
}

/// Per-block result: for each scenario, up and down per half level.
struct BlockResult {
    up: Vec<Vec<f64>>,
    dn: Vec<Vec<f64>>,
}

fn group_shape(g: usize) -> LineShape {
    LineShape::lblrtm(if g == 1 { molecule::CO2 } else { molecule::H2O })
}

/// Optical depths of every group and layer on one block's output grid,
/// `tau[g][k][j]`.
fn block_optical_depths(
    block: &Block,
    col: &Column,
    prepared: &[LayerLines],
    s: &Settings,
    with_continua: bool,
) -> Vec<Vec<Vec<f64>>> {
    let nk = col.layers.len();
    let length = (block.n - 1) as f64 * block.step;
    let origin = block.start + 0.5 * block.step;
    let end = origin + length;
    let mut tau = vec![vec![vec![0.0; block.n]; nk]; GROUPS];
    let mt_ckd = mt_ckd_h2o();
    for (k, layer) in col.layers.iter().enumerate() {
        let t = layer.temperature;
        for g in 0..GROUPS {
            let shape = group_shape(g);
            let lines = &prepared[k].groups[g];
            // Level-0 spacing from the narrowest line near the block.
            let near = 100.0;
            let a = lines.partition_point(|l| l.centre < origin - near);
            let b = lines.partition_point(|l| l.centre <= end + near);
            let w_min = lines[a..b]
                .iter()
                .map(|l| l.half_width())
                .fold(f64::INFINITY, f64::min);
            let h_max = (w_min / s.sample).min(s.max_h0);
            let mut m = 0u32;
            while block.step * (1u64 << (m + 1)) as f64 <= h_max && (1usize << (m + 1)) < block.n {
                m += 1;
            }
            let h0 = block.step * (1u64 << m) as f64;
            let mut grid = Multigrid::new(origin, length, h0, shape);
            let (lo, hi) = grid.coverage();
            let a = lines.partition_point(|l| l.centre < lo - shape.cutoff);
            let b = lines.partition_point(|l| l.centre <= hi + shape.cutoff);
            for l in &lines[a..b] {
                grid.add_line(l);
            }
            // Continua on the coarsest level no wider than max_h0, divided by
            // R so that the final multiplication by R restores them.
            if with_continua && g <= 1 {
                let mut kc = 0;
                while kc + 1 < grid.levels() && grid.spacing(kc + 1) <= s.max_h0 {
                    kc += 1;
                }
                let nodes: Vec<f64> = grid.nodes(kc).collect();
                let mut c = vec![0.0; nodes.len()];
                let n = &layer.amounts;
                let path = continua::Path {
                    pressure: layer.pressure,
                    temperature: t,
                    h2o: n[0],
                    co2: n[1],
                    o3: n[2],
                    o2: n[5],
                    total: layer.total,
                };
                if g == 0 {
                    let mut cs = vec![0.0; nodes.len()];
                    let mut cf = vec![0.0; nodes.len()];
                    let cond = Conditions {
                        temperature: t,
                        pressure: layer.pressure,
                        partial_pressure: layer.pressure * n[0] / layer.total,
                    };
                    mt_ckd.add_cross_sections(cond, &nodes, &mut cs, &mut cf);
                    for i in 0..c.len() {
                        c[i] = n[0] * (cs[i] + cf[i]);
                    }
                    let sel = Selection {
                        co2: false,
                        o3: true,
                        o2: true,
                        n2: true,
                    };
                    continua::add_optical_depth(&path, sel, &nodes, &mut c);
                } else {
                    let sel = Selection {
                        co2: true,
                        o3: false,
                        o2: false,
                        n2: false,
                    };
                    continua::add_optical_depth(&path, sel, &nodes, &mut c);
                }
                let v = grid.values_mut(kc);
                for ((vi, &ci), &nu) in v.iter_mut().zip(&c).zip(&nodes) {
                    if nu > 0.0 {
                        *vi += ci / radiation_term(nu, t);
                    }
                }
            }
            grid.finish();
            grid.scale_level0(|nu| radiation_term(nu, t));
            grid.add_to_output(m, &mut tau[g][k]);
        }
    }
    tau
}

fn block_fluxes(block: &Block, col: &Column, tau: &[Vec<Vec<f64>>], s: &Settings) -> BlockResult {
    let nk = col.layers.len();
    let mut quads = vec![AngularQuadrature::gauss(s.angles)];
    if let Some(d) = s.also_diffusivity {
        quads.push(AngularQuadrature::diffusivity(d));
    }
    let ns = s.scenarios.len();
    let mut up = vec![vec![0.0; nk + 1]; ns * quads.len()];
    let mut dn = vec![vec![0.0; nk + 1]; ns * quads.len()];
    let mut b = vec![0.0; nk + 1];
    // Per layer and angle: exit-source weight, entry-source weight,
    // transmittance (linear-in-τ source between the half levels; the
    // same as `fluxes_no_scattering` with the layer value at the mean).
    let mut w = Vec::new();
    let mut rad = vec![0.0; nk + 1];
    let mut t = vec![0.0; nk];
    for j in 0..block.n {
        let nu = block.start + (j as f64 + 0.5) * block.step;
        for (bk, &th) in b.iter_mut().zip(&col.t_half) {
            *bk = radiance_wavenumber(nu, th) * block.step;
        }
        let b_surf = radiance_wavenumber(nu, col.t_surface) * block.step;
        for (sc, scale) in s.scenarios.iter().enumerate() {
            for (k, tk) in t.iter_mut().enumerate() {
                *tk = (0..GROUPS).map(|g| scale[g] * tau[g][k][j]).sum();
            }
            for (q, quad) in quads.iter().enumerate() {
                let (mu, wt) = (quad.mu(), quad.weight());
                let na = mu.len();
                w.clear();
                for &tk in &t {
                    for &m in mu {
                        w.push(linear_source_weights(tk / m));
                    }
                }
                let (up, dn) = (&mut up[q * ns + sc], &mut dn[q * ns + sc]);
                let mut dn_surface = 0.0;
                for a in 0..na {
                    let mut i = 0.0;
                    for k in 0..nk {
                        let (w_out, w_in, e) = w[k * na + a];
                        i = i * e + b[k + 1] * w_out + b[k] * w_in;
                        dn[k + 1] += wt[a] * i;
                    }
                    dn_surface += wt[a] * i;
                }
                let i_surface = col.emissivity * b_surf
                    + (1.0 - col.emissivity) * dn_surface / std::f64::consts::PI;
                for a in 0..na {
                    let mut i = i_surface;
                    rad[nk] = i;
                    for k in (0..nk).rev() {
                        let (w_out, w_in, e) = w[k * na + a];
                        i = i * e + b[k] * w_out + b[k + 1] * w_in;
                        rad[k] = i;
                    }
                    for k in 0..=nk {
                        up[k] += wt[a] * rad[k];
                    }
                }
            }
        }
    }
    BlockResult { up, dn }
}

fn prepare_column(
    lines: &[Line],
    col: &Column,
    s: &Settings,
    lo: f64,
    hi: f64,
    stats: &mut SelectionStats,
) -> Vec<LayerLines> {
    let cut = LineShape::lblrtm(molecule::H2O).cutoff;
    let (l_lo, l_hi) = s.line_range.unwrap_or((lo - 2.0 * cut, hi + 2.0 * cut));
    let mut by_gas: [Vec<&Line>; 7] = Default::default();
    for l in lines {
        if let Some(g) = gas_index(l.molecule) {
            if l.nu >= l_lo && l.nu <= l_hi {
                by_gas[g].push(l);
            }
        }
    }
    let total: f64 = col.layers.iter().map(|l| l.total).sum();
    col.layers
        .iter()
        .map(|layer| prepare_layer(&by_gas, layer, s.budget * layer.total / total, stats))
        .collect()
}

/// Layer optical depths `tau[k][j]` (all gases summed) at the centres of
/// the `n` output points `start + (j + ½)·step`, with or without the
/// continua. Same lines, line shape, selection and numerics as
/// [`fluxes`]; for cross-checks against other line-by-line codes.
pub fn optical_depths(
    lines: &[Line],
    col: &Column,
    s: &Settings,
    start: f64,
    step: f64,
    n: usize,
    with_continua: bool,
) -> Vec<Vec<f64>> {
    let hi = start + n as f64 * step;
    let mut stats = SelectionStats::default();
    let prepared = prepare_column(lines, col, s, start, hi, &mut stats);
    let block = Block {
        start,
        step,
        n,
        band: 0,
    };
    let tau = block_optical_depths(&block, col, &prepared, s, with_continua);
    (0..col.layers.len())
        .map(|k| {
            (0..n)
                .map(|j| (0..GROUPS).map(|g| tau[g][k][j]).sum())
                .collect()
        })
        .collect()
}

/// Longwave fluxes of `col` for every scenario of `s`, from `lines` (any
/// gases of [`GASES`], any order; others are ignored).
pub fn fluxes(lines: &[Line], col: &Column, s: &Settings) -> (Vec<Fluxes>, SelectionStats) {
    let nk = col.layers.len();
    assert_eq!(col.t_half.len(), nk + 1);
    let lo = s.ranges[0].start;
    let hi = s.ranges[s.ranges.len() - 1].end;
    let mut stats = SelectionStats::default();
    let prepared = prepare_column(lines, col, s, lo, hi, &mut stats);
    let blocks = blocks(s);
    let threads = if s.threads == 0 {
        std::thread::available_parallelism().map_or(1, |n| n.get())
    } else {
        s.threads
    };
    let next = AtomicUsize::new(0);
    let results: Mutex<Vec<Option<BlockResult>>> =
        Mutex::new((0..blocks.len()).map(|_| None).collect());
    let timing = Mutex::new((0.0, 0.0));
    std::thread::scope(|scope| {
        for _ in 0..threads {
            scope.spawn(|| loop {
                let i = next.fetch_add(1, Ordering::Relaxed);
                if i >= blocks.len() {
                    break;
                }
                let t0 = std::time::Instant::now();
                let tau = block_optical_depths(&blocks[i], col, &prepared, s, true);
                let t1 = std::time::Instant::now();
                let r = block_fluxes(&blocks[i], col, &tau, s);
                let t2 = std::time::Instant::now();
                results.lock().unwrap()[i] = Some(r);
                let mut tm = timing.lock().unwrap();
                tm.0 += (t1 - t0).as_secs_f64();
                tm.1 += (t2 - t1).as_secs_f64();
            });
        }
    });
    let results: Vec<BlockResult> = results
        .into_inner()
        .unwrap()
        .into_iter()
        .map(|r| r.expect("block not computed"))
        .collect();
    (stats.optics_seconds, stats.transfer_seconds) = timing.into_inner().unwrap();
    let nb = s.band_edges.len() - 1;
    let mut block_edges: Vec<f64> = blocks.iter().map(|b| b.start).collect();
    block_edges.push(hi);
    let n_out = s.scenarios.len() * if s.also_diffusivity.is_some() { 2 } else { 1 };
    let out = (0..n_out)
        .map(|sc| {
            let mut up = vec![vec![0.0; nk + 1]; nb];
            let mut dn = vec![vec![0.0; nk + 1]; nb];
            for (b, r) in blocks.iter().zip(&results) {
                for k in 0..=nk {
                    up[b.band][k] += r.up[sc][k];
                    dn[b.band][k] += r.dn[sc][k];
                }
            }
            Fluxes {
                band_edges: s.band_edges.clone(),
                up,
                dn,
                block_edges: block_edges.clone(),
                block_toa_up: results.iter().map(|r| r.up[sc][0]).collect(),
                block_surface_dn: results.iter().map(|r| r.dn[sc][nk]).collect(),
            }
        })
        .collect();
    (out, stats)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::longwave::fluxes_no_scattering;

    #[test]
    fn transfer_matches_fluxes_no_scattering() {
        // Random-ish optical depths from 10⁻⁶ to 30 on 50 points, three
        // layers, grey surface.
        let t_half = vec![200.0, 230.0, 260.0, 290.0];
        let layer = |t| Layer {
            pressure: 1e4,
            temperature: t,
            amounts: [0.0; 7],
            total: 1.0,
        };
        let col = Column {
            layers: vec![layer(215.0), layer(245.0), layer(275.0)],
            t_half: t_half.clone(),
            t_surface: 295.0,
            emissivity: 0.9,
        };
        let n = 50;
        let block = Block {
            start: 60_000.0,
            step: 2.0,
            n,
            band: 0,
        };
        let mut tau = vec![vec![vec![0.0; n]; 3]; GROUPS];
        for j in 0..n {
            for k in 0..3 {
                tau[0][k][j] = 1e-6 * 10f64.powf(7.5 * ((j * 7 + k * 3) % n) as f64 / n as f64);
                tau[1][k][j] = 0.1 * tau[0][k][j];
            }
        }
        let mut s = Settings::ckdmip();
        s.scenarios = vec![[1.0; GROUPS], [1.0, 3.0, 1.0, 1.0]];
        s.also_diffusivity = Some(1.66);
        let r = block_fluxes(&block, &col, &tau, &s);
        let ns = s.scenarios.len();
        assert_eq!(r.up.len(), 2 * ns);
        for i in 0..2 * ns {
            let (sc, quad) = if i < ns {
                (i, AngularQuadrature::gauss(s.angles))
            } else {
                (i - ns, AngularQuadrature::diffusivity(1.66))
            };
            let scale = &s.scenarios[sc];
            let mut up = vec![0.0; 4];
            let mut dn = vec![0.0; 4];
            let mut scratch = vec![0.0; 4];
            for j in 0..n {
                let nu = block.start + (j as f64 + 0.5) * block.step;
                let bh: Vec<f64> = t_half
                    .iter()
                    .map(|&t| radiance_wavenumber(nu, t) * block.step)
                    .collect();
                let bl: Vec<f64> = (0..3).map(|k| 0.5 * (bh[k] + bh[k + 1])).collect();
                let t: Vec<f64> = (0..3)
                    .map(|k| tau[0][k][j] * scale[0] + tau[1][k][j] * scale[1])
                    .collect();
                let bs = radiance_wavenumber(nu, 295.0) * block.step;
                fluxes_no_scattering(
                    &quad,
                    &t,
                    &bl,
                    &bh,
                    bs,
                    0.9,
                    0.0,
                    &mut up,
                    &mut dn,
                    &mut scratch,
                );
            }
            for k in 0..4 {
                assert!((r.up[i][k] - up[k]).abs() < 1e-12 * up[k], "{i} {k}");
                assert!((r.dn[i][k] - dn[k]).abs() < 1e-12 * up[0], "{i} {k}");
            }
        }
    }
}
