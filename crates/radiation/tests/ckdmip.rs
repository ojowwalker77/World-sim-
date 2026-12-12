//! The line-by-line longwave reference against the CKDMIP benchmark
//! (Hogan & Matricardi, GMD 13, 6501 (2020)): LBLRTM fluxes for the 50
//! Evaluation-1 profiles.
//!
//! The full calculation (7.2 million spectral points × 54 layers × 50
//! profiles) takes hours, so it is run by `examples/ckdmip_longwave.rs`
//! and its output vendored in `data/ckdmip/worldsim_lw_fluxes.txt`. These
//! tests (1) recompute one spectral block of one profile from the vendored
//! HITRAN files and check it reproduces the vendored output, and (2)
//! compare the vendored output with CKDMIP.

use std::io::{BufReader, Write};
use std::path::Path;

use worldsim_radiation::ckdmip::{self, Scenario};
use worldsim_radiation::hitran::{parse_par, Line};
use worldsim_radiation::lbl_longwave::{fluxes, optical_depths, Column, Range, Settings, GROUPS};

fn data(name: &str) -> String {
    std::fs::read_to_string(
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("data/ckdmip")
            .join(name),
    )
    .unwrap()
}

/// Writer that keeps records below `limit` cm⁻¹ and stops the decoder
/// (by failing) once past it (the files are sorted by wavenumber).
struct Below {
    limit: f64,
    buf: Vec<u8>,
    done: bool,
}

impl Write for Below {
    fn write(&mut self, b: &[u8]) -> std::io::Result<usize> {
        if self.done {
            return Err(std::io::Error::other("done"));
        }
        self.buf.extend_from_slice(b);
        // Check the last complete record.
        if let Some(end) = self.buf[..self.buf.len().saturating_sub(1)]
            .iter()
            .rposition(|&c| c == b'\n')
        {
            let start = self.buf[..end]
                .iter()
                .rposition(|&c| c == b'\n')
                .map_or(0, |i| i + 1);
            let rec = &self.buf[start..end];
            if rec.len() >= 15 {
                let nu: f64 = std::str::from_utf8(&rec[3..15])
                    .unwrap()
                    .trim()
                    .parse()
                    .unwrap();
                if nu > self.limit {
                    self.done = true;
                }
            }
        }
        Ok(b.len())
    }
    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

/// The vendored lines below 3300 cm⁻¹ (what the example reads).
fn longwave_lines() -> Vec<Line> {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("data/hitran");
    let mut lines = Vec::new();
    for gas in ["h2o", "co2", "o3", "n2o", "ch4", "o2", "n2"] {
        let f = std::fs::File::open(dir.join(format!("{gas}.par.xz"))).unwrap();
        let mut w = Below {
            limit: 3300.0,
            buf: Vec::new(),
            done: false,
        };
        let r = lzma_rs::xz_decompress(&mut BufReader::new(f), &mut w);
        assert!(r.is_ok() || w.done, "{gas}: {r:?}");
        let text = String::from_utf8(w.buf).unwrap();
        let lw: String = text
            .lines()
            .filter(|l| l.len() >= 160)
            .filter(|l| l[3..15].trim().parse::<f64>().unwrap() < 3300.0)
            .map(|l| format!("{l}\n"))
            .collect();
        lines.extend(parse_par(&lw).unwrap());
    }
    lines
}

struct Ours {
    scenarios: Vec<Scenario>,
    /// Present-day TOA upward flux per 5 cm⁻¹ block, per column.
    toa_spectrum: Vec<(usize, Vec<f64>)>,
}

fn ours() -> Ours {
    let text = data("worldsim_lw_fluxes.txt");
    let mut spectra = Vec::new();
    let mut rest = String::new();
    for l in text.lines() {
        if let Some(r) = l.strip_prefix("toa_spectrum ") {
            let v: Vec<f64> = r.split_whitespace().map(|x| x.parse().unwrap()).collect();
            spectra.push((v[0] as usize, v[1..].to_vec()));
        } else {
            rest.push_str(l);
            rest.push('\n');
        }
    }
    Ours {
        scenarios: ckdmip::parse_fluxes(&rest).unwrap(),
        toa_spectrum: spectra,
    }
}

#[test]
fn one_block_from_the_vendored_lines_reproduces_the_benchmark_run() {
    let profiles = ckdmip::parse_profiles(&data("evaluation1_profiles.txt")).unwrap();
    let ours = ours();
    let (c, spectrum) = &ours.toa_spectrum[0];
    let col = profiles[*c].longwave_column();
    let lines = longwave_lines();
    // 2600–2605 cm⁻¹: block 340 + (2600 − 1700)/5 of the CKDMIP grid.
    let full = Settings::ckdmip();
    let mut s = Settings::ckdmip();
    s.ranges = vec![Range {
        start: 260_000.0,
        end: 260_500.0,
        step: 0.5,
    }];
    s.band_edges = vec![260_000.0, 260_500.0];
    s.scenarios = vec![[1.0; GROUPS]];
    let cut = 2500.0;
    s.line_range = Some((
        full.ranges[0].start - 2.0 * cut,
        full.ranges[2].end + 2.0 * cut,
    ));
    let (f, _) = fluxes(&lines, &col, &s);
    let got = f[0].block_toa_up[0];
    let want = spectrum[520];
    assert!(
        ((got - want) / want).abs() < 1e-9,
        "{got} vs vendored {want}"
    );
}

/// AER's LBLRTM v12.17, run on the same HITRAN2024 lines and MT_CKD 4.3
/// continuum (`tools/radiation/gen_lblrtm_layer_reference.py`), gives the
/// same layer optical depths: an independent check of the line shape
/// (25 cm⁻¹ cut-off with pedestal, CO2 quadratic pedestal), the radiation
/// term, line intensities, widths and shifts, and the continua. The worst
/// case seen is 1.1×10⁻³ relative in the mean τ (Doppler-limited lines at
/// 4 Pa, where LBLRTM's grid is interpolated) and 1.9×10⁻⁴ in the mean
/// transmittance.
#[test]
fn layer_optical_depths_agree_with_lblrtm() {
    let profiles = ckdmip::parse_profiles(&data("evaluation1_profiles.txt")).unwrap();
    let full = profiles[0].longwave_column();
    // LNFL cannot index these isotopologues, so the LBLRTM run lacks them.
    let lines: Vec<Line> = longwave_lines()
        .into_iter()
        .filter(|l| !(l.molecule == 1 && l.iso == 7) && !(l.molecule == 2 && l.iso >= 10))
        .collect();
    let mut rows: Vec<(f64, f64, usize, f64, f64)> = Vec::new();
    for l in data("lblrtm_layer_optical_depths.txt").lines() {
        if let Some(r) = l.strip_prefix("window ") {
            let v: Vec<f64> = r.split_whitespace().map(|x| x.parse().unwrap()).collect();
            rows.push((v[0], v[1], v[2] as usize, v[3], v[4]));
        }
    }
    assert_eq!(rows.len(), 44);
    let layers: Vec<usize> = vec![3, 20, 35, 53];
    let col = Column {
        layers: layers
            .iter()
            .map(|&k| {
                let mut l = full.layers[k].clone();
                l.amounts[6] = 0.0; // N2 is only a broadener in the LBLRTM run.
                l
            })
            .collect(),
        t_half: vec![250.0; layers.len() + 1],
        t_surface: 250.0,
        emissivity: 1.0,
    };
    let mut s = Settings::ckdmip();
    s.budget = 0.0;
    let mut windows: Vec<(f64, f64)> = rows.iter().map(|r| (r.0, r.1)).collect();
    windows.dedup();
    let (mut worst_tau, mut worst_t) = (0.0f64, 0.0f64);
    for (v1, step) in windows {
        let n = (10.0 / step).round() as usize;
        let tau = optical_depths(&lines, &col, &s, v1 * 100.0, step * 100.0, n, true);
        for r in rows.iter().filter(|r| r.0 == v1) {
            let i = layers.iter().position(|&k| k == r.2).unwrap();
            let mean = tau[i].iter().sum::<f64>() / n as f64;
            let trans = tau[i].iter().map(|t| (-t).exp()).sum::<f64>() / n as f64;
            let e_tau = (mean - r.3).abs() / r.3;
            let e_t = (trans - r.4).abs();
            println!("{v1:6} cm⁻¹ layer {:2}: τ {mean:.6e} vs LBLRTM {:.6e} ({e_tau:.1e}), T diff {e_t:.1e}", r.2, r.3);
            worst_tau = worst_tau.max(e_tau);
            worst_t = worst_t.max(e_t);
        }
    }
    assert!(
        worst_tau < 2e-3,
        "mean optical depth differs by {worst_tau:e}"
    );
    assert!(worst_t < 3e-4, "mean transmittance differs by {worst_t:e}");
}

/// CKDMIP's present-day flux with the CFC effect removed (our line lists
/// have no CFCs): F − (F − F_cfc11-0) − (F − F_cfc12-0). The two CFCs'
/// bands barely overlap, so their effects add (CKDMIP Table 4 lists them
/// separately).
fn cfc_free(
    reference: &[Scenario],
    name: &str,
    field: fn(&Scenario) -> &Vec<Vec<f64>>,
) -> Vec<Vec<f64>> {
    let get = |n: &str| reference.iter().find(|s| s.name == n).unwrap();
    let (p, a, b, s) = (get("present"), get("cfc11-0"), get("cfc12-0"), get(name));
    field(s)
        .iter()
        .enumerate()
        .map(|(c, row)| {
            row.iter()
                .enumerate()
                .map(|(k, &v)| {
                    v + (field(a)[c][k] - field(p)[c][k]) + (field(b)[c][k] - field(p)[c][k])
                })
                .collect()
        })
        .collect()
}

struct Stats {
    mean: f64,
    rms: f64,
    max: f64,
}

fn stats(d: &[f64]) -> Stats {
    let n = d.len() as f64;
    Stats {
        mean: d.iter().sum::<f64>() / n,
        rms: (d.iter().map(|x| x * x).sum::<f64>() / n).sqrt(),
        max: d.iter().fold(0.0f64, |m, x| m.max(x.abs())),
    }
}

/// CKDMIP's 4-angle files (software 0.8) have wrong upward fluxes (an
/// n-stream upwelling bug fixed in CKDMIP 1.1), so upward fluxes and
/// heating rates are compared with the single-angle files (diffusivity
/// 1.66, computed by the separate single-stream routine) and our
/// single-angle results; downward fluxes with both.
struct Reference {
    four: Vec<Scenario>,
    one: Vec<Scenario>,
}

fn reference() -> Reference {
    Reference {
        four: ckdmip::parse_fluxes(&data("evaluation1_lw_fluxes.txt")).unwrap(),
        one: ckdmip::parse_fluxes(&data("evaluation1_lw_fluxes_1angle.txt")).unwrap(),
    }
}

/// Our minus CKDMIP (CFC-free) for scenario `name` at every half level, per
/// computed column: `one` selects the single-angle results.
fn differences(ours: &Ours, r: &Reference, name: &str, one: bool, up: bool) -> Vec<Vec<f64>> {
    let field: fn(&Scenario) -> &Vec<Vec<f64>> = if up { |s| &s.up } else { |s| &s.dn };
    let (reference, ours_name) = if one {
        (&r.one, format!("{name}-1angle"))
    } else {
        (&r.four, name.to_string())
    };
    let refs = cfc_free(reference, name, field);
    let s = ours.scenarios.iter().find(|s| s.name == ours_name).unwrap();
    field(s)
        .iter()
        .zip(&ours.toa_spectrum)
        .map(|(row, (c, _))| row.iter().zip(&refs[*c]).map(|(a, b)| a - b).collect())
        .collect()
}

fn top(d: &[Vec<f64>]) -> Vec<f64> {
    d.iter().map(|r| r[0]).collect()
}

fn bottom(d: &[Vec<f64>]) -> Vec<f64> {
    d.iter().map(|r| r[r.len() - 1]).collect()
}

fn report(what: &str, st: &Stats) {
    eprintln!(
        "{what}: mean {:+.3} rms {:.3} max {:.3}",
        st.mean, st.rms, st.max
    );
}

#[test]
fn fluxes_agree_with_lblrtm_within_the_spectroscopy_difference() {
    let r = reference();
    let ours = ours();
    let up1 = differences(&ours, &r, "present", true, true);
    let dn1 = differences(&ours, &r, "present", true, false);
    let dn4 = differences(&ours, &r, "present", false, false);
    let olr = stats(&top(&up1));
    let up_all = stats(&up1.concat());
    let sfc1 = stats(&bottom(&dn1));
    let sfc4 = stats(&bottom(&dn4));
    let dn_all = stats(&dn4.concat());
    report("OLR (1 angle)", &olr);
    report("upward, all levels (1 angle)", &up_all);
    report("surface down (1 angle)", &sfc1);
    report("surface down (4 angles)", &sfc4);
    report("downward, all levels (4 angles)", &dn_all);
    // Tolerances (model card): HITRAN2024 vs AER 3.6 lines, MT_CKD 4.3 vs
    // 3.2 (surface down ~−0.7, Mlawer et al. 2024), no CO2 line mixing.
    // Measured: OLR rms 0.73, max 1.9; upward rms 0.70; surface down mean
    // −0.75, rms 2.1, max 4.9; downward all levels rms 0.79, max 11.7 (at
    // layers where H2O jumps tenfold, in both reference files).
    assert!(olr.rms < 1.0 && olr.max < 2.5, "OLR");
    assert!(up_all.rms < 1.0 && up_all.max < 3.0, "upward");
    for s in [&sfc1, &sfc4] {
        assert!(s.mean.abs() < 1.5 && s.rms < 3.0 && s.max < 6.0, "surface");
    }
    assert!(dn_all.rms < 1.2 && dn_all.max < 15.0, "downward");
}

#[test]
fn heating_rates_agree_with_lblrtm() {
    let profiles = ckdmip::parse_profiles(&data("evaluation1_profiles.txt")).unwrap();
    let r = reference();
    let ours = ours();
    let up = differences(&ours, &r, "present", true, true);
    let dn = differences(&ours, &r, "present", true, false);
    // Difference of dT/dt = −(g/c_p) dF_net/dp; c_p of dry air.
    let g_over_cp = 9.80665 / 1004.0 * 86400.0;
    let (mut trop, mut strat) = (Vec::new(), Vec::new());
    for (i, (c, _)) in ours.toa_spectrum.iter().enumerate() {
        let p = &profiles[*c].p_half;
        for k in 0..p.len() - 1 {
            let net = |k: usize| up[i][k] - dn[i][k];
            let h = g_over_cp * (net(k + 1) - net(k)) / (p[k + 1] - p[k]);
            let pm = 0.5 * (p[k] + p[k + 1]);
            if pm >= 10_000.0 {
                trop.push(h);
            } else if pm >= 2.0 {
                strat.push(h);
            }
        }
    }
    let (t, st) = (stats(&trop), stats(&strat));
    report("heating rate, p ≥ 100 hPa, K/day", &t);
    report("heating rate, 0.02–100 hPa, K/day", &st);
    // Measured rms 0.12 and 0.047 K/day.
    assert!(t.rms < 0.2 && t.max < 2.0, "tropospheric heating rate");
    assert!(st.rms < 0.08 && st.max < 0.5, "stratospheric heating rate");
}

#[test]
fn greenhouse_forcing_agrees_with_lblrtm() {
    let r = reference();
    let ours = ours();
    // rms limits ≈ 2× measured (TOA 0.030/0.118/0.017/0.009, surface
    // 0.070/0.254/0.028/0.014 W m⁻²).
    for (a, b, tol_toa, tol_sfc) in [
        ("co2-280", "co2-560", 0.06, 0.15),
        ("co2-180", "co2-2240", 0.25, 0.5),
        ("ch4-350", "ch4-3500", 0.04, 0.06),
        ("n2o-190", "n2o-540", 0.02, 0.03),
    ] {
        // TOA: upward (1 angle); surface: downward (4 angles).
        for (one, up, what) in [(true, true, "TOA"), (false, false, "surface")] {
            let pick = |d: Vec<Vec<f64>>| if up { top(&d) } else { bottom(&d) };
            let da = pick(differences(&ours, &r, a, one, up));
            let db = pick(differences(&ours, &r, b, one, up));
            let err: Vec<f64> = da.iter().zip(&db).map(|(x, y)| y - x).collect();
            let st = stats(&err);
            report(&format!("{a} -> {b} forcing error, {what}"), &st);
            let tol = if up { tol_toa } else { tol_sfc };
            assert!(st.rms < tol, "{a} -> {b} {what}: rms {}", st.rms);
        }
    }
}
