//! Non-water continua (CO₂, O₃, O₂, N₂) against LBLRTM's own `CONTNM`
//! (MT_CKD 4.3, built from source; `tools/radiation/gen_continua_reference.py`).

use worldsim_radiation::continua::*;

fn selection(species: &str) -> Selection {
    let none = Selection {
        co2: false,
        o3: false,
        o2: false,
        n2: false,
    };
    match species {
        "co2" => Selection { co2: true, ..none },
        "o3" => Selection { o3: true, ..none },
        "o2" => Selection { o2: true, ..none },
        "n2" => Selection { n2: true, ..none },
        _ => panic!("{species}"),
    }
}

struct Case {
    species: String,
    path: Path,
    /// Output step of the Fortran run, cm⁻¹.
    dv: f64,
    nu: Vec<f64>,
    tau: Vec<f64>,
}

fn cases() -> Vec<Case> {
    let mut out: Vec<Case> = Vec::new();
    let mut dv_out = Vec::new();
    for l in include_str!("data/continua_reference.txt").lines() {
        if l.starts_with('#') {
            continue;
        }
        let f: Vec<&str> = l.split_whitespace().collect();
        if f[0] == "case" {
            let v: Vec<f64> = f[2..].iter().map(|s| s.parse().unwrap()).collect();
            dv_out.push(v[7]);
            out.push(Case {
                species: f[1].to_string(),
                path: Path {
                    pressure: v[0] * 100.0,
                    temperature: v[1],
                    h2o: v[2] * 1e4,
                    co2: v[3] * 1e4,
                    o3: v[4] * 1e4,
                    o2: v[5] * 1e4,
                    total: v[6] * 1e4,
                },
                dv: *dv_out.last().unwrap(),
                nu: vec![],
                tau: vec![],
            });
        } else {
            let c = out.last_mut().unwrap();
            c.nu.push(f[0].parse::<f64>().unwrap() * 100.0);
            c.tau.push(f[1].parse().unwrap());
        }
    }
    out
}

/// Lower edges of the bands' output ranges, cm⁻¹.
const BAND_STARTS: [f64; 14] = [
    -10.0,
    -4.0,
    1340.0,
    1_997.784_896,
    4340.0,
    7536.0,
    8920.0,
    9100.0,
    12_961.5,
    15_140.0,
    27_370.0,
    36_000.0,
    40_800.0,
    56_740.0,
];

/// Relative difference from the Fortran's approximations of the radiation
/// term on the stencil's nodes (c₂ of CODATA 1998; series below
/// c₂ν/T = 0.01, including every node at or below zero; R = ν above
/// c₂ν/T = 10); see tests/continuum.rs.
fn allowed(nu_cm: f64, t: f64, dv: f64) -> f64 {
    let c2 = 1.438_776_877;
    let mut worst: f64 = 3e-6;
    for k in -2..=3 {
        let node = ((nu_cm / dv).floor() + k as f64) * dv;
        let x = c2 * node / t;
        if x > 10.0 {
            worst = worst.max(2.0 * (-x).exp() * 1.2);
        } else if x <= 0.01 {
            worst = worst.max(x * x / 12.0 * 1.2);
        }
    }
    worst
}

/// Node spacing of the band covering `nu_cm`, cm⁻¹ (largest that applies,
/// for the tolerance).
fn node_spacing(nu_cm: f64) -> f64 {
    if nu_cm < 360.0 {
        5.0
    } else {
        10.0
    }
}

#[test]
fn matches_lblrtm_contnm() {
    let mut worst = std::collections::BTreeMap::<String, (f64, f64)>::new();
    let mut n = 0;
    for c in cases() {
        let mut ours = vec![0.0; c.nu.len()];
        add_optical_depth(&c.path, selection(&c.species), &c.nu, &mut ours);
        let peak = c.tau.iter().cloned().fold(0.0, f64::max);
        let dnu = c.dv;
        for k in 0..c.nu.len() {
            let (a, b) = (ours[k], c.tau[k]);
            let nu_cm = c.nu[k] / 100.0;
            // CONTNM's pre_xint starts each band's output one output step
            // above the band edge; skip that first step.
            if b == 0.0 && BAND_STARTS.iter().any(|&s| nu_cm >= s && nu_cm < s + dnu) {
                continue;
            }
            let tol = allowed(nu_cm, c.path.temperature, node_spacing(nu_cm));
            let err = (a - b).abs() / (b.abs() + 1e-9 * peak) / tol;
            let e = worst.entry(c.species.clone()).or_insert((0.0, 0.0));
            if err > e.0 {
                *e = (err, c.nu[k] / 100.0);
            }
            n += 1;
        }
    }
    for (s, (e, nu)) in &worst {
        eprintln!("{s}: worst error/tolerance {e:.3} at {nu} cm-1");
    }
    assert!(n > 10_000, "{n} points");
    for (s, (e, nu)) in &worst {
        assert!(*e <= 1.0, "{s}: error/tolerance {e} at {nu} cm-1");
    }
}

fn air(p_hpa: f64, t: f64, scale: f64) -> Path {
    let total = 2e27 * scale;
    Path {
        pressure: p_hpa * 100.0,
        temperature: t,
        h2o: 0.005 * total,
        co2: 4.2e-4 * total,
        o3: 1e-7 * total,
        o2: 0.2095 * total,
        total,
    }
}

/// `Selection::ALL` is the sum of the four absorbers, 100–94 900 cm⁻¹.
#[test]
fn selection_is_additive() {
    let path = air(800.0, 260.0, 1.0);
    let grid: Vec<f64> = (0..4000).map(|k| 1e4 + 2.37e3 * k as f64).collect();
    let mut all = vec![0.0; grid.len()];
    add_optical_depth(&path, Selection::ALL, &grid, &mut all);
    let mut sum = vec![0.0; grid.len()];
    for s in ["co2", "o3", "o2", "n2"] {
        add_optical_depth(&path, selection(s), &grid, &mut sum);
    }
    for k in 0..grid.len() {
        assert!((all[k] - sum[k]).abs() <= 1e-14 * all[k].abs());
    }
}

/// CO₂ and O₃ continua are linear in the absorber amount at fixed
/// pressure and temperature (one-molecule absorption); the O₂–O₂
/// collision-induced visible band is quadratic in O₂ at fixed total.
#[test]
fn amount_scaling() {
    let grid = [150_000.0, 240_000.0, 2_000_000.0, 3_500_000.0];
    let base = air(500.0, 240.0, 1.0);
    let mut double_co2_o3 = base;
    double_co2_o3.co2 *= 2.0;
    double_co2_o3.o3 *= 2.0;
    for s in ["co2", "o3"] {
        let (mut a, mut b) = ([0.0; 4], [0.0; 4]);
        add_optical_depth(&base, selection(s), &grid, &mut a);
        add_optical_depth(&double_co2_o3, selection(s), &grid, &mut b);
        for k in 0..4 {
            assert!((b[k] - 2.0 * a[k]).abs() <= 1e-13 * a[k].abs(), "{s} {k}");
        }
    }
    let vis = [2_000_000.0]; // 20 000 cm⁻¹, O₂–O₂ visible band
    let mut more_o2 = base;
    more_o2.o2 *= 1.5;
    let (mut a, mut b) = ([0.0], [0.0]);
    add_optical_depth(&base, selection("o2"), &vis, &mut a);
    add_optical_depth(&more_o2, selection("o2"), &vis, &mut b);
    assert!(a[0] > 0.0 && (b[0] / a[0] - 2.25).abs() < 1e-12);
}
