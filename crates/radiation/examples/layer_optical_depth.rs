//! Optical depths of single homogeneous layers, for cross-checks against
//! other line-by-line codes (e.g. AER's LBLRTM run on the same lines).
//!
//! ```text
//! cargo run --release -p worldsim-radiation --example layer_optical_depth -- \
//!     PAR_FILE LAYER_FILE START_CM END_CM STEP_CM CONTINUA(0|1)
//! ```
//!
//! LAYER_FILE has one layer per line: pressure (Pa), temperature (K),
//! total column (molecules cm⁻²) and the volume mixing ratios of H2O, CO2,
//! O3, N2O, CH4, O2 and N2. Prints one line per output point: wavenumber
//! (cm⁻¹) and the optical depth of every layer.

use worldsim_radiation::hitran::parse_par;
use worldsim_radiation::lbl_longwave::{optical_depths, Column, Layer, Settings};

fn main() {
    let a: Vec<String> = std::env::args().collect();
    assert!(
        a.len() == 7,
        "usage: PAR_FILE LAYER_FILE START END STEP CONTINUA"
    );
    let lines = parse_par(&std::fs::read_to_string(&a[1]).unwrap()).unwrap();
    let layers: Vec<Layer> = std::fs::read_to_string(&a[2])
        .unwrap()
        .lines()
        .filter(|l| !l.trim().is_empty())
        .map(|l| {
            let v: Vec<f64> = l.split_whitespace().map(|x| x.parse().unwrap()).collect();
            let total = v[2] * 1e4;
            let mut amounts = [0.0; 7];
            for (g, x) in amounts.iter_mut().zip(&v[3..10]) {
                *g = x * total;
            }
            Layer {
                pressure: v[0],
                temperature: v[1],
                amounts,
                total,
            }
        })
        .collect();
    let nk = layers.len();
    let col = Column {
        layers,
        t_half: vec![250.0; nk + 1],
        t_surface: 250.0,
        emissivity: 1.0,
    };
    let cm = 100.0;
    let start: f64 = a[3].parse::<f64>().unwrap() * cm;
    let end: f64 = a[4].parse::<f64>().unwrap() * cm;
    let step: f64 = a[5].parse::<f64>().unwrap() * cm;
    let n = ((end - start) / step).round() as usize;
    let mut s = Settings::ckdmip();
    s.budget = 0.0;
    let tau = optical_depths(&lines, &col, &s, start, step, n, a[6] == "1");
    for j in 0..n {
        let nu = (start + (j as f64 + 0.5) * step) / cm;
        let row: Vec<String> = tau.iter().map(|t| format!("{:.9e}", t[j])).collect();
        println!("{nu:.6} {}", row.join(" "));
    }
}
