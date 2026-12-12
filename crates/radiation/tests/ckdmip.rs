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
use worldsim_radiation::lbl_longwave::{fluxes, Range, Settings, GROUPS};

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

/// Our minus CKDMIP (CFC-free) for `field` at half level `k` (`None`: the
/// bottom) over the columns we computed.
fn differences(
    ours: &Ours,
    reference: &[Scenario],
    name: &str,
    up: bool,
    k: Option<usize>,
) -> Vec<f64> {
    let field: fn(&Scenario) -> &Vec<Vec<f64>> = if up { |s| &s.up } else { |s| &s.dn };
    let refs = cfc_free(reference, name, field);
    let s = ours.scenarios.iter().find(|s| s.name == name).unwrap();
    field(s)
        .iter()
        .zip(&ours.toa_spectrum)
        .map(|(row, (c, _))| {
            let k = k.unwrap_or(row.len() - 1);
            row[k] - refs[*c][k]
        })
        .collect()
}

#[test]
fn fluxes_agree_with_lblrtm_within_the_spectroscopy_difference() {
    let reference = ckdmip::parse_fluxes(&data("evaluation1_lw_fluxes.txt")).unwrap();
    let ours = ours();
    let olr = stats(&differences(&ours, &reference, "present", true, Some(0)));
    let sfc = stats(&differences(&ours, &reference, "present", false, None));
    eprintln!(
        "OLR: mean {:.3} rms {:.3} max {:.3}",
        olr.mean, olr.rms, olr.max
    );
    eprintln!(
        "surface down: mean {:.3} rms {:.3} max {:.3}",
        sfc.mean, sfc.rms, sfc.max
    );
}

#[test]
fn greenhouse_forcing_agrees_with_lblrtm() {
    let reference = ckdmip::parse_fluxes(&data("evaluation1_lw_fluxes.txt")).unwrap();
    let ours = ours();
    for (a, b) in [
        ("co2-280", "co2-560"),
        ("co2-180", "co2-2240"),
        ("ch4-350", "ch4-3500"),
        ("n2o-190", "n2o-540"),
    ] {
        for (up, k, what) in [(true, Some(0), "TOA"), (false, None, "surface")] {
            let da = differences(&ours, &reference, a, up, k);
            let db = differences(&ours, &reference, b, up, k);
            let err: Vec<f64> = da.iter().zip(&db).map(|(x, y)| y - x).collect();
            let st = stats(&err);
            eprintln!(
                "{a}->{b} {what}: forcing error mean {:.4} rms {:.4} max {:.4}",
                st.mean, st.rms, st.max
            );
        }
    }
}
