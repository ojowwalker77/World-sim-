//! Line-by-line longwave fluxes of the CKDMIP Evaluation-1 profiles.
//!
//! ```text
//! cargo run --release -p worldsim-radiation --example ckdmip_longwave -- \
//!     LINES_DIR OUT_FILE [COLUMNS] [ANGLES] [SAMPLE] [BUDGET_CM]
//! ```
//!
//! LINES_DIR holds the uncompressed HITRAN files of `data/hitran`
//! (`xz -dk data/hitran/*.par.xz`); COLUMNS is a comma list or `all`
//! (default); ANGLES the Gauss–Legendre angles per hemisphere (default 4);
//! SAMPLE and BUDGET_CM override the level-0 sampling and the dropped-line
//! budget (cm⁻¹) of `Settings::ckdmip` for convergence checks.
//! The output has the layout of `data/ckdmip/evaluation1_lw_fluxes.txt`
//! for the scenarios the vendored lines can represent (no CFCs), plus
//! the top-of-atmosphere spectrum per 5 cm⁻¹ block of the present day, and
//! every scenario again with one angle at diffusivity 1.66 (`-1angle`).

use std::fmt::Write as _;
use std::time::Instant;

use worldsim_radiation::ckdmip;
use worldsim_radiation::hitran::parse_par;
use worldsim_radiation::lbl_longwave::{fluxes, Settings, GROUPS};

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 3 {
        eprintln!(
            "usage: ckdmip_longwave LINES_DIR OUT_FILE [COLUMNS] [ANGLES] [SAMPLE] [BUDGET_CM]"
        );
        std::process::exit(2);
    }
    let dir = std::path::Path::new(&args[1]);
    let data = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("data/ckdmip");
    let profiles = ckdmip::parse_profiles(
        &std::fs::read_to_string(data.join("evaluation1_profiles.txt")).unwrap(),
    )
    .unwrap();
    let reference = ckdmip::parse_fluxes(
        &std::fs::read_to_string(data.join("evaluation1_lw_fluxes.txt")).unwrap(),
    )
    .unwrap();
    let columns: Vec<usize> = match args.get(3).map(String::as_str) {
        None | Some("all") => (0..profiles.len()).collect(),
        Some(list) => list.split(',').map(|s| s.parse().unwrap()).collect(),
    };
    let angles: usize = args.get(4).map_or(4, |s| s.parse().unwrap());
    let sample: Option<f64> = args.get(5).map(|s| s.parse().unwrap());
    let budget: Option<f64> = args.get(6).map(|s| s.parse().unwrap());

    let t0 = Instant::now();
    let mut lines = Vec::new();
    for gas in ["h2o", "co2", "o3", "n2o", "ch4", "o2", "n2"] {
        let text = std::fs::read_to_string(dir.join(format!("{gas}.par"))).unwrap();
        // Only what the longwave range (0–3260 cm⁻¹ plus the 25 cm⁻¹ cut-off) can use.
        let lw: String = text
            .lines()
            .filter(|l| {
                l.get(3..15)
                    .and_then(|s| s.trim().parse::<f64>().ok())
                    .is_some_and(|v| v < 3300.0)
            })
            .map(|l| format!("{l}\n"))
            .collect();
        lines.extend(parse_par(&lw).unwrap());
    }
    eprintln!(
        "{} lines read in {:.1} s",
        lines.len(),
        t0.elapsed().as_secs_f64()
    );

    // Scenarios without CFC changes; scale per group (base, CO₂, CH₄, N₂O).
    // Plus each well-mixed gas removed (the forcing of CKDMIP's Table 4).
    let mut scen: Vec<(String, [f64; 5])> = reference
        .iter()
        .filter(|s| s.scale[3] == 1.0 && s.scale[4] == 1.0)
        .map(|s| (s.name.clone(), s.scale))
        .collect();
    scen.push(("co2-0".into(), [0.0, 1.0, 1.0, 1.0, 1.0]));
    scen.push(("ch4-0".into(), [1.0, 0.0, 1.0, 1.0, 1.0]));
    scen.push(("n2o-0".into(), [1.0, 1.0, 0.0, 1.0, 1.0]));
    let mut settings = Settings::ckdmip();
    settings.angles = angles;
    // CKDMIP also publishes single-angle (diffusivity 1.66) fluxes.
    settings.also_diffusivity = Some(1.66);
    if let Some(v) = sample {
        settings.sample = v;
    }
    if let Some(v) = budget {
        settings.budget = v * 100.0;
    }
    settings.scenarios = scen
        .iter()
        .map(|(_, scale)| {
            let mut g = [1.0; GROUPS];
            g[1] = scale[0];
            g[2] = scale[1];
            g[3] = scale[2];
            g
        })
        .collect();

    let mut results = Vec::new();
    for &c in &columns {
        let t = Instant::now();
        let col = profiles[c].longwave_column();
        let (f, stats) = fluxes(&lines, &col, &settings);
        let present = &f[0];
        eprintln!(
            "column {c}: {:.1} s (optics {:.0} s, transfer {:.0} s thread time), OLR {:.3} (CKDMIP {:.3}), surface down {:.3} (CKDMIP {:.3}); kept {:?} of {:?}",
            t.elapsed().as_secs_f64(),
            stats.optics_seconds,
            stats.transfer_seconds,
            present.total_up()[0],
            reference[0].up[c][0],
            present.total_dn()[col.layers.len()],
            reference[0].dn[c][col.layers.len()],
            stats.kept.map(|k| k / col.layers.len()),
            stats.considered,
        );
        results.push((c, f));
    }

    let mut out = String::new();
    writeln!(
        out,
        "# worldsim-radiation line-by-line longwave fluxes of the CKDMIP Evaluation-1 profiles"
    )
    .unwrap();
    writeln!(out, "# (examples/ckdmip_longwave.rs, {angles} Gauss-Legendre angles, and one angle at diffusivity 1.66 for the\n# '-1angle' scenarios; HITRAN2024 lines, MT_CKD 4.3).").unwrap();
    writeln!(
        out,
        "# Same layout as evaluation1_lw_fluxes.txt; 'toa_spectrum c ...' is the present-day"
    )
    .unwrap();
    writeln!(
        out,
        "# upward flux at the top per 5 cm-1 block from 0 to 3260 cm-1, W m-2."
    )
    .unwrap();
    let ns = scen.len();
    for si in 0..2 * ns {
        let (name, scale) = &scen[si % ns];
        let name = if si < ns {
            name.clone()
        } else {
            format!("{name}-1angle")
        };
        writeln!(out, "scenario {name}").unwrap();
        writeln!(out, "scale {}", scale.map(|v| format!("{v:.9}")).join(" ")).unwrap();
        for (c, f) in &results {
            let f = &f[si];
            let row = |v: &[f64]| {
                v.iter()
                    .map(|x| format!("{x:.6}"))
                    .collect::<Vec<_>>()
                    .join(" ")
            };
            let nk = f.up[0].len() - 1;
            writeln!(out, "up {c} {}", row(&f.total_up())).unwrap();
            writeln!(out, "dn {c} {}", row(&f.total_dn())).unwrap();
            let toa: Vec<f64> = f.up.iter().map(|b| b[0]).collect();
            let sfc: Vec<f64> = f.dn.iter().map(|b| b[nk]).collect();
            writeln!(out, "band_toa_up {c} {}", row(&toa)).unwrap();
            writeln!(out, "band_surface_dn {c} {}", row(&sfc)).unwrap();
            if si == 0 {
                let sp = f
                    .block_toa_up
                    .iter()
                    .map(|x| format!("{x:.9e}"))
                    .collect::<Vec<_>>()
                    .join(" ");
                writeln!(out, "toa_spectrum {c} {sp}").unwrap();
            }
        }
    }
    std::fs::write(&args[2], out).unwrap();
}
