//! Line-by-line longwave fluxes of an AFGL reference atmosphere, with its
//! CO₂ as tabulated and doubled.
//!
//! ```text
//! cargo run --release -p worldsim-radiation --example afgl_longwave -- \
//!     LINES_DIR ATMOSPHERE OUT_FILE
//! ```
//!
//! LINES_DIR holds the uncompressed HITRAN files of `data/hitran`;
//! ATMOSPHERE is a name from `data/afgl/afgl_atmospheres.txt` (e.g.
//! `us_standard_1976`). CKDMIP protocol (`Settings::ckdmip`): 0–3260 cm⁻¹,
//! emissivity 1, skin temperature of the lowest level; fluxes with four
//! Gauss–Legendre angles and with one angle at diffusivity 1.66.

use std::fmt::Write as _;

use worldsim_radiation::afgl;
use worldsim_radiation::hitran::parse_par;
use worldsim_radiation::lbl_longwave::{fluxes, Settings, GROUPS};

fn main() {
    let a: Vec<String> = std::env::args().collect();
    assert!(
        a.len() == 4,
        "usage: afgl_longwave LINES_DIR ATMOSPHERE OUT_FILE"
    );
    let dir = std::path::Path::new(&a[1]);
    let atm = afgl::atmosphere(&a[2]).expect("unknown atmosphere");
    let mut lines = Vec::new();
    for gas in ["h2o", "co2", "o3", "n2o", "ch4", "o2", "n2"] {
        let text = std::fs::read_to_string(dir.join(format!("{gas}.par"))).unwrap();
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
    let profile = atm.profile();
    let col = profile.longwave_column();
    let mut s = Settings::ckdmip();
    s.also_diffusivity = Some(1.66);
    let mut doubled = [1.0; GROUPS];
    doubled[1] = 2.0;
    s.scenarios = vec![[1.0; GROUPS], doubled];
    let t = std::time::Instant::now();
    let (f, _) = fluxes(&lines, &col, &s);
    eprintln!("{} s", t.elapsed().as_secs());
    let names = [
        "co2x1-4angle",
        "co2x2-4angle",
        "co2x1-1angle",
        "co2x2-1angle",
    ];
    let mut out = String::new();
    writeln!(
        out,
        "# worldsim-radiation line-by-line longwave fluxes, AFGL {} (examples/afgl_longwave.rs;",
        atm.name
    )
    .unwrap();
    writeln!(out, "# HITRAN2024 lines, MT_CKD 4.3, 0-3260 cm-1). Per case: 'case NAME', then 'p' (half-level pressures,").unwrap();
    writeln!(
        out,
        "# Pa, top down), 'up' and 'dn' (W m-2). co2x2: the CO2 profile doubled."
    )
    .unwrap();
    let row = |v: &[f64]| {
        v.iter()
            .map(|x| format!("{x:.6}"))
            .collect::<Vec<_>>()
            .join(" ")
    };
    for (name, fl) in names.iter().zip(&f) {
        writeln!(out, "case {name}").unwrap();
        writeln!(out, "p {}", row(&profile.p_half)).unwrap();
        writeln!(out, "up {}", row(&fl.total_up())).unwrap();
        writeln!(out, "dn {}", row(&fl.total_dn())).unwrap();
    }
    std::fs::write(&a[3], out).unwrap();
}
