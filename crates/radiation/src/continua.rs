//! Continuum absorption by CO₂, O₃, O₂ and N₂: the non-water continua of
//! MT_CKD 4.3.
//!
//! These are the smooth absorption features that line lists do not carry:
//!
//! | Absorber | Range (cm⁻¹) | Origin |
//! | --- | --- | --- |
//! | CO₂ | 0–10 000 | far wings of CO₂ lines beyond the line-by-line cut, sub-Lorentzian χ factor and line mixing (Hartmann P-Q-R; AERI/IASI/AIRS fits), T-dependent band head 2386–2434 |
//! | N₂ | −10–350 | collision-induced pure rotation (Borysow & Frommhold; ×1.35 Boissoles et al. 2003), O₂ and H₂O broadeners |
//! | N₂ | 1998–2902 | collision-induced fundamental (Lafferty et al. 1996), N₂–H₂O (Mlawer/Alvarado 2016) |
//! | N₂ | 4340–4910 | first overtone (Shapiro & Gush 1966, modified by Mlawer & Gombos 2015) |
//! | O₂ | 1340–1850 | collision-induced fundamental (Thibault et al. 1997) |
//! | O₂ | 7536–8500 | 1.27 µm a¹Δg band, O₂–O₂/O₂–N₂ (Maté et al. 1999) |
//! | O₂ | 9100–11 000 | 1.06 µm collision band (Mlawer et al. 1998), two damped Lorentzians |
//! | O₂ | 12 961.5–13 221.5 | A-band collision-induced (Mlawer, TCCON/OCO-2, 2020) |
//! | O₂ | 15 140–29 870 | O₂–O₂ visible bands (Greenblatt et al. 1990) |
//! | O₂ | ≥ 36 000 | Herzberg continuum with pressure dependence |
//! | O₂ | 56 740–86 960 | far ultraviolet (Lu et al. 2010) |
//! | O₃ | 8920–24 665 | Chappuis and Wulf bands, quadratic in T |
//! | O₃ | 27 370–40 800 | Hartley–Huggins, quadratic in T |
//! | O₃ | 40 800–54 000 | Hartley band |
//!
//! The tables are those of LBLRTM's `contnm.f90` (AER-RC/LBLRTM commit
//! a85ac73, the code of MT_CKD 4.3), read from its compiled COMMON blocks
//! by `tools/radiation/gen_lblrtm_continua.py`. Each band is formed on its
//! table nodes, including the amount factor and the radiation term
//! R(ν, T) = ν tanh(c₂ν/2T), and interpolated with LBLRTM's four-point
//! `XINT` ([`crate::continuum::xint_weights`]); nodes outside a table are
//! zero. This reproduces `CONTNM` with these differences:
//!
//! - R uses tanh exactly with the CODATA 2022 c₂ (the Fortran: c₂ of CODATA
//!   1998 and series/limit branches, differences < 10⁻⁴).
//! - The 1.06 µm O₂ band is evaluated on 2 cm⁻¹ nodes at even wavenumbers
//!   over 9100–11 000 cm⁻¹. `CONTNM` inherits its node grid and output
//!   range from whichever band it computed before (variables `V1C`, `DVC`,
//!   `v1ss`, `v2ss` are not set in `O2INF2`), which drops the band above
//!   10 000 cm⁻¹ when the CO₂ continuum precedes it. The Herzberg band
//!   likewise does not set `v1ss`. We use the ranges the bands are
//!   documented for.
//! - O₃ above and below 40 800 cm⁻¹ uses only the Hartley and the
//!   Hartley–Huggins table respectively, which `CONTNM` does except when
//!   its output grid ends within 15 cm⁻¹ above 40 800 cm⁻¹.
//!
//! Amounts follow `CONTNM`: column amounts of each gas along the path, and
//! "N₂" for the collision-induced bands is every molecule that is not H₂O
//! or O₂ (x_N₂ = 1 − x_H₂O − x_O₂), as in LBLRTM.
//!
//! Model card: `docs/models/gas-absorption.md`.

use std::sync::OnceLock;

use crate::continuum::{radiation_term, xint_weights};

/// Gas amounts along a path through a homogeneous layer.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Path {
    /// Pressure, Pa.
    pub pressure: f64,
    /// Temperature, K.
    pub temperature: f64,
    /// Column amounts along the path, molecules m⁻².
    pub h2o: f64,
    /// CO₂, molecules m⁻².
    pub co2: f64,
    /// O₃, molecules m⁻².
    pub o3: f64,
    /// O₂, molecules m⁻².
    pub o2: f64,
    /// All molecules (dry air plus water vapour), molecules m⁻².
    pub total: f64,
}

/// Which continua to include.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Selection {
    /// CO₂ continuum.
    pub co2: bool,
    /// O₃ Chappuis, Hartley–Huggins and Hartley bands.
    pub o3: bool,
    /// O₂ collision-induced bands, Herzberg and far-UV continua.
    pub o2: bool,
    /// N₂ collision-induced bands.
    pub n2: bool,
}

impl Selection {
    /// All four.
    pub const ALL: Self = Self {
        co2: true,
        o3: true,
        o2: true,
        n2: true,
    };
}

#[derive(Debug, Clone)]
struct Table {
    v1: f64,
    v2: f64,
    dv: f64,
    cols: Vec<Vec<f64>>,
}

impl Table {
    fn n(&self) -> usize {
        self.cols[0].len()
    }
    /// Column `c` at 1-based node `i`, zero outside the table.
    fn get(&self, c: usize, i: i64) -> f64 {
        if i >= 1 && (i as usize) <= self.n() {
            self.cols[c][i as usize - 1]
        } else {
            0.0
        }
    }
}

#[derive(Debug, Clone)]
struct Tables {
    co2: Table,
    co2_texp: Table,
    co2_xfac: Table,
    n2_rot_296: Table,
    n2_rot_220: Table,
    n2_fund: Table,
    n2_overtone: Table,
    o3_chappuis: Table,
    o3_hh0: Table,
    o3_hh1: Table,
    o3_hh2: Table,
    o3_huv: Table,
    o2_fund: Table,
    o2_1p27: Table,
    o2_a: Table,
    o2_vis: Table,
    o2_fuv: Table,
}

const DATA: &str = include_str!("../data/mt_ckd_continua_4.3.txt");

fn tables() -> &'static Tables {
    static T: OnceLock<Tables> = OnceLock::new();
    T.get_or_init(|| parse(DATA).expect("vendored continuum tables are valid"))
}

fn parse(text: &str) -> Result<Tables, String> {
    let mut map = std::collections::HashMap::new();
    let mut lines = text.lines().filter(|l| !l.starts_with('#'));
    while let Some(h) = lines.next() {
        let f: Vec<&str> = h.split_whitespace().collect();
        if f.len() != 7 || f[0] != "table" {
            return Err(format!("bad table header {h:?}"));
        }
        let num = |s: &str| s.parse::<f64>().map_err(|e| format!("{s}: {e}"));
        let (v1, v2, dv) = (num(f[2])?, num(f[3])?, num(f[4])?);
        let n: usize = f[5].parse().map_err(|_| "bad n")?;
        let ncol: usize = f[6].parse().map_err(|_| "bad ncol")?;
        let mut cols = vec![Vec::with_capacity(n); ncol];
        for _ in 0..n {
            let row = lines.next().ok_or("truncated table")?;
            let v: Vec<f64> = row.split_whitespace().map(num).collect::<Result<_, _>>()?;
            if v.len() != ncol {
                return Err(format!("{}: row with {} columns", f[1], v.len()));
            }
            for (c, x) in v.into_iter().enumerate() {
                cols[c].push(x);
            }
        }
        map.insert(f[1].to_string(), Table { v1, v2, dv, cols });
    }
    let mut take = |name: &str| map.remove(name).ok_or(format!("missing table {name}"));
    Ok(Tables {
        co2: take("co2_frnco2")?,
        co2_texp: take("co2_bandhead_texp")?,
        co2_xfac: take("co2_xfac")?,
        n2_rot_296: take("n2_rot_296")?,
        n2_rot_220: take("n2_rot_220")?,
        n2_fund: take("n2_fundamental")?,
        n2_overtone: take("n2_overtone")?,
        o3_chappuis: take("o3_chappuis")?,
        o3_hh0: take("o3_hartley_huggins_0")?,
        o3_hh1: take("o3_hartley_huggins_1")?,
        o3_hh2: take("o3_hartley_huggins_2")?,
        o3_huv: take("o3_hartley_huggins_uv")?,
        o2_fund: take("o2_fundamental")?,
        o2_1p27: take("o2_1p27um")?,
        o2_a: take("o2_a_band")?,
        o2_vis: take("o2_visible")?,
        o2_fuv: take("o2_far_uv")?,
    })
}

/// MT_CKD's reference pressure, hPa, and temperatures of its density
/// factors, K (definitions of the parameterisation, from `CONTNM`).
const P0_HPA: f64 = 1013.0;
const T0: f64 = 296.0;
const T_AMAGAT: f64 = 273.0;
/// Loschmidt number used by `CONTNM`, molecules cm⁻³ (a parameter of the
/// tabulated coefficients, which were normalised with it).
const XLOSMT: f64 = 2.68675e19;

/// Adds the optical depth of the selected continua along `path` at the
/// wavenumbers `grid` (m⁻¹, any order) to `out`.
pub fn add_optical_depth(path: &Path, which: Selection, grid: &[f64], out: &mut [f64]) {
    assert_eq!(grid.len(), out.len());
    if grid.is_empty() {
        return;
    }
    let tb = tables();
    // Work in the units of the tables: cm⁻¹, hPa, molecules cm⁻².
    let nu: Vec<f64> = grid.iter().map(|g| g * 1e-2).collect();
    let t = path.temperature;
    let p = path.pressure * 1e-2;
    let wk = |n: f64| n * 1e-4;
    let (w_h2o, w_co2, w_o3, w_o2, w_tot) = (
        wk(path.h2o),
        wk(path.co2),
        wk(path.o3),
        wk(path.o2),
        wk(path.total),
    );
    let rhoave = (p / P0_HPA) * (T0 / t);
    let amagat = (p / P0_HPA) * (T_AMAGAT / t);
    let x_h2o = w_h2o / w_tot;
    let x_o2 = w_o2 / w_tot;
    let x_n2 = 1.0 - x_h2o - x_o2;
    let w_n2 = x_n2 * w_tot;
    // R in cm⁻¹ at a node in cm⁻¹.
    let rad = |v: f64| radiation_term(v * 100.0, t) * 1e-2;

    if which.co2 {
        let tab = &tb.co2;
        let wco2 = w_co2 * rhoave * 1e-20;
        let trat = t / 246.0;
        band(&nu, out, (tab.v1, tab.dv), tab.v1, tab.v2, |i, v| {
            let mut s = tab.get(0, i);
            if (1196..=1220).contains(&i) {
                s *= trat.powf(tb.co2_texp.get(0, i - 1195));
            }
            if (2000.0..=2998.0).contains(&v) {
                let jfac = ((v - 1998.0) / 2.0 + 1e-5).floor() as i64;
                s *= tb.co2_xfac.get(0, jfac);
            }
            s * wco2 * rad(v)
        });
    }
    if which.o3 {
        let wo3 = w_o3 * 1e-20;
        let dt = t - 273.15;
        let tab = &tb.o3_chappuis;
        band(&nu, out, (tab.v1, tab.dv), tab.v1, tab.v2, |i, v| {
            if !(1..=tab.n() as i64).contains(&i) {
                return 0.0;
            }
            (tab.get(0, i) + (tab.get(1, i) + tab.get(2, i) * dt) * dt) / v * wo3 * rad(v)
        });
        let tab = &tb.o3_hh0;
        band_below(&nu, out, (tab.v1, tab.dv), tab.v1, 40_800.0, |i, v| {
            if !(1..=tab.n() as i64).contains(&i) {
                return 0.0;
            }
            tab.get(0, i) / v
                * wo3
                * rad(v)
                * (1.0 + tb.o3_hh1.get(0, i) * dt + tb.o3_hh2.get(0, i) * dt * dt)
        });
        let tab = &tb.o3_huv;
        band(&nu, out, (tab.v1, tab.dv), 40_800.0, tab.v2, |i, v| {
            if !(1..=tab.n() as i64).contains(&i) {
                return 0.0;
            }
            tab.get(0, i) / v * w_o3 * rad(v)
        });
    }
    if which.o2 {
        let tab = &tb.o2_fund;
        let fac = w_o2 * 1e-20 * amagat * (1e20 / XLOSMT);
        let xktfac = 1.0 / T0 - 1.0 / t;
        band(&nu, out, (tab.v1, tab.dv), tab.v1, tab.v2, |i, v| {
            if !(1..=tab.n() as i64).contains(&i) {
                return 0.0;
            }
            fac * tab.get(0, i) * (tab.get(1, i) * xktfac).exp() / v * rad(v)
        });
        let tab = &tb.o2_1p27;
        let fac = (w_o2 / XLOSMT) * amagat * (x_o2 / 0.446 + (0.3 / 0.446) * x_n2 + x_h2o);
        band(&nu, out, (tab.v1, tab.dv), tab.v1, tab.v2, |i, v| {
            if !(1..=tab.n() as i64).contains(&i) {
                return 0.0;
            }
            fac * tab.get(0, i) / v * rad(v)
        });
        // 1.06 µm band: analytic, on 2 cm⁻¹ nodes at even wavenumbers.
        let fac = (w_o2 / w_tot) * (1.0 / 0.209) * w_o2 * 1e-20 * rhoave;
        band(&nu, out, (9100.0, 2.0), 9100.0, 11_000.0, |_, v| {
            if v > 9100.0 && v < 11_000.0 {
                fac * o2_1p06(v) / v * rad(v)
            } else {
                0.0
            }
        });
        let tab = &tb.o2_a;
        let fac = (w_o2 / XLOSMT) * amagat;
        band(&nu, out, (tab.v1, tab.dv), tab.v1, tab.v2, |i, v| {
            if !(1..=tab.n() as i64).contains(&i) {
                return 0.0;
            }
            fac * tab.get(0, i) / v * rad(v)
        });
        let tab = &tb.o2_vis;
        let factor = 1.0 / ((XLOSMT * 1e-20 * (55.0 * 273.0 / 296.0_f64).powi(2)) * 89.5);
        let fac = (w_o2 / w_tot) * w_o2 * 1e-20 * (p / P0_HPA) * (T_AMAGAT / t);
        band(&nu, out, (tab.v1, tab.dv), tab.v1, tab.v2, |i, v| {
            if !(1..=tab.n() as i64).contains(&i) {
                return 0.0;
            }
            fac * factor * tab.get(0, i) / v * rad(v)
        });
        // Herzberg: analytic on 10 cm⁻¹ nodes from 36 000 cm⁻¹, no upper end.
        {
            let fac = w_o2 * 1e-20;
            let pfac = 1.0 + 0.83 * (p / 1013.0) * (273.16 / t);
            band(
                &nu,
                out,
                (36_000.0, 10.0),
                36_000.0,
                f64::INFINITY,
                |_, v| fac * herzberg(v) * pfac / v * rad(v),
            );
        }
        let tab = &tb.o2_fuv;
        let fac = w_o2 * 1e-20;
        band(&nu, out, (tab.v1, tab.dv), tab.v1, tab.v2, |i, v| {
            if !(1..=tab.n() as i64).contains(&i) {
                return 0.0;
            }
            fac * tab.get(0, i) / v * rad(v)
        });
    }
    if which.n2 {
        let base = (w_n2 / XLOSMT) * amagat;
        let (t296, t220) = (&tb.n2_rot_296, &tb.n2_rot_220);
        let tfac = (t - 296.0) / (220.0 - 296.0);
        band(&nu, out, (t296.v1, t296.dv), t296.v1, t296.v2, |i, v| {
            if !(1..=t296.n() as i64).contains(&i) {
                return 0.0;
            }
            let c0 = t296.get(0, i) * (t220.get(0, i) / t296.get(0, i)).powf(tfac);
            let sf = t296.get(1, i) * (t220.get(1, i) / t296.get(1, i)).powf(tfac);
            let fo2 = (sf - 1.0) * 0.79 / 0.21;
            base * c0 * (x_n2 + fo2 * x_o2 + x_h2o) * rad(v)
        });
        let tab = &tb.n2_fund;
        let xtfac = (1.0 / t - 1.0 / 272.0) / (1.0 / 228.0 - 1.0 / 272.0);
        let xt_lin = (t - 272.0) / (228.0 - 272.0);
        let a_o2 = 1.294 - 0.4545 * t / 296.0;
        band(&nu, out, (tab.v1, tab.dv), tab.v1, tab.v2, |i, v| {
            if !(1..=tab.n() as i64).contains(&i) {
                return 0.0;
            }
            let (c272, c228) = (tab.get(0, i), tab.get(1, i));
            let c = if c272 > 0.0 && c228 > 0.0 {
                c272 * (c228 / c272).powf(xtfac)
            } else {
                c272 + (c228 - c272) * xt_lin
            } / v;
            let c_h2o = (9.0 / 7.0) * tab.get(2, i) * c;
            base * (x_n2 * c + x_o2 * a_o2 * c + x_h2o * c_h2o) * rad(v)
        });
        let tab = &tb.n2_overtone;
        let fac = base * (x_n2 + x_o2 + x_h2o);
        band(&nu, out, (tab.v1, tab.dv), tab.v1, tab.v2, |i, v| {
            if !(1..=tab.n() as i64).contains(&i) {
                return 0.0;
            }
            fac * tab.get(0, i) / v * rad(v)
        });
    }
}

/// O₂ 1.06 µm collision-induced band (`O2INF2`): two Lorentzians at 9375
/// and 9439 cm⁻¹, damped below their centres, in `CONTNM`'s units
/// (multiplied by x_O₂/0.209 · W_O₂ 10⁻²⁰ ρ/ρ₀ R/ν).
// 0.31831 is `O2INF2`'s rounded 1/π, kept as the parameterisation defines it.
#[allow(clippy::approx_constant)]
pub fn o2_1p06(v: f64) -> f64 {
    let (v1, hw1, v2, hw2) = (9375.0, 58.96, 9439.0, 45.04);
    let (s1, s2) = (1.166e-4, 3.086e-5);
    let damp = |dv: f64| if dv < 0.0 { (dv / 176.1).exp() } else { 1.0 };
    let (d1, d2) = (v - v1, v - v2);
    0.31831
        * ((s1 * damp(d1) / hw1) / (1.0 + (d1 / hw1).powi(2))
            + (s2 * damp(d2) / hw2) / (1.0 + (d2 / hw2).powi(2)))
        * 1.054
}

/// O₂ Herzberg continuum in the zero-density limit (`HERTDA`), in
/// `CONTNM`'s units (multiplied by the pressure factor, W_O₂ 10⁻²⁰ R/ν).
pub fn herzberg(v: f64) -> f64 {
    if v <= 36_000.0 {
        return 0.0;
    }
    let corr = if v <= 40_000.0 {
        ((40_000.0 - v) / 4000.0) * 7.917e-7
    } else {
        0.0
    };
    let y = v / 48_811.0;
    6.884e-4 * y * (-69.738 * y.ln().powi(2)).exp() - corr
}

/// Adds one band, its node values given by `node(i, ν_i)` on the node grid
/// `(v1, dv)` (1-based node i at v1 + (i − 1) dv, ν in cm⁻¹, amount factor
/// and radiation term included), interpolated with `XINT` to the grid
/// points in [lo, hi].
fn band(
    nu: &[f64],
    out: &mut [f64],
    tab: (f64, f64),
    lo: f64,
    hi: f64,
    node: impl Fn(i64, f64) -> f64,
) {
    add_interpolated(nu, out, tab, |x| x >= lo && x <= hi, node);
}

/// As [`band`] for the points in [lo, hi).
fn band_below(
    nu: &[f64],
    out: &mut [f64],
    tab: (f64, f64),
    lo: f64,
    hi: f64,
    node: impl Fn(i64, f64) -> f64,
) {
    add_interpolated(nu, out, tab, |x| x >= lo && x < hi, node);
}

fn add_interpolated(
    nu: &[f64],
    out: &mut [f64],
    (v1, dv): (f64, f64),
    inside: impl Fn(f64) -> bool,
    node: impl Fn(i64, f64) -> f64,
) {
    let (mut smin, mut smax) = (f64::INFINITY, f64::NEG_INFINITY);
    for &x in nu {
        if inside(x) {
            let s = (x - v1) / dv;
            smin = smin.min(s);
            smax = smax.max(s);
        }
    }
    if smin > smax {
        return;
    }
    // 1-based node indices: position s is past node floor(s) + 1.
    let i0 = smin.floor() as i64; // node j − 1 for the first point
    let i1 = smax.floor() as i64 + 3; // node j + 2 for the last point
    let vals: Vec<f64> = (i0..=i1)
        .map(|i| node(i, v1 + dv * (i - 1) as f64))
        .collect();
    for (k, &x) in nu.iter().enumerate() {
        if !inside(x) {
            continue;
        }
        let s = (x - v1) / dv;
        let j = s.floor();
        let w = xint_weights(s - j);
        let base = (j as i64 - i0) as usize; // index of node floor(s)
        out[k] += w[0] * vals[base]
            + w[1] * vals[base + 1]
            + w[2] * vals[base + 2]
            + w[3] * vals[base + 3];
    }
}
