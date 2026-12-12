//! The ecCKD shortwave k-distribution (`CkdModel::sw_climate`) against
//! CKDMIP's line-by-line shortwave fluxes, with CKDMIP's protocol: the
//! two-stream PIFM solver with the adding method (our
//! `shortwave::{layer_response, adding}`, the same equations), Rayleigh
//! scattering with asymmetry 0, surface albedo 0.15, total solar irradiance
//! 1361 W m⁻², μ₀ = 0.1, 0.3, 0.5, 0.7, 0.9. Evaluation-1 is the model's
//! training set; Evaluation-2 is independent (Hogan & Matricardi 2022).

use std::path::Path;

use worldsim_radiation::ckd_model::{
    molar_mass_h2o, CkdModel, CkdShortwave, MoleFractions, MOLAR_MASS_AIR,
};
use worldsim_radiation::ckdmip::{self, Profile};
use worldsim_radiation::column::{
    Column, ColumnOutput, ColumnRadiation, Gases, GreyLongwave, Surface, Workspace,
};
use worldsim_radiation::shortwave::{adding, layer_response, LayerResponse};

fn data(name: &str) -> String {
    std::fs::read_to_string(
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("data/ckdmip")
            .join(name),
    )
    .unwrap()
}

const ALBEDO: f64 = 0.15;

/// One scenario of `<set>_sw_fluxes.txt`.
struct Scenario {
    name: String,
    /// CO₂, CH₄, N₂O relative to present day.
    scale: [f64; 3],
    /// Present day only: [column][mu0] half-level fluxes.
    up: Vec<Vec<Vec<f64>>>,
    dn: Vec<Vec<Vec<f64>>>,
    direct: Vec<Vec<Vec<f64>>>,
    /// [column][mu0] boundary fluxes (all scenarios).
    toa_up: Vec<Vec<f64>>,
    surface_dn: Vec<Vec<f64>>,
}

struct Reference {
    mu0: Vec<f64>,
    scenarios: Vec<Scenario>,
}

fn reference(set: &str) -> Reference {
    let text = data(&format!("{set}_sw_fluxes.txt"));
    let mut r = Reference {
        mu0: vec![],
        scenarios: vec![],
    };
    for line in text.lines().filter(|l| !l.starts_with('#')) {
        let mut it = line.split_whitespace();
        let tag = it.next().unwrap();
        if tag == "scenario" {
            r.scenarios.push(Scenario {
                name: it.next().unwrap().to_string(),
                scale: [0.0; 3],
                up: vec![],
                dn: vec![],
                direct: vec![],
                toa_up: vec![],
                surface_dn: vec![],
            });
            continue;
        }
        let v: Vec<f64> = it.map(|x| x.parse().unwrap()).collect();
        if tag == "mu0" {
            r.mu0 = v;
            continue;
        }
        let s = r.scenarios.last_mut().unwrap();
        let push = |t: &mut Vec<Vec<Vec<f64>>>, v: &[f64]| {
            let (c, i) = (v[0] as usize, v[1] as usize);
            if t.len() <= c {
                t.push(vec![]);
            }
            assert_eq!(t[c].len(), i);
            t[c].push(v[2..].to_vec());
        };
        match tag {
            "scale" => s.scale = [v[0], v[1], v[2]],
            "up" => push(&mut s.up, &v),
            "dn" => push(&mut s.dn, &v),
            "direct" => push(&mut s.direct, &v),
            "toa_up" => s.toa_up.push(v[1..].to_vec()),
            "surface_dn" => s.surface_dn.push(v[1..].to_vec()),
            _ => panic!("unknown record {tag}"),
        }
    }
    // Present day: boundary fluxes from the profiles.
    let s = &mut r.scenarios[0];
    assert_eq!(s.name, "present");
    s.toa_up =
        s.up.iter()
            .map(|c| c.iter().map(|f| f[0]).collect())
            .collect();
    s.surface_dn =
        s.dn.iter()
            .map(|c| c.iter().map(|f| f[f.len() - 1]).collect())
            .collect();
    r
}

struct Fluxes {
    up: Vec<f64>,
    dn: Vec<f64>,
    direct: Vec<f64>,
}

/// ecCKD fluxes of one profile at `mu0`, CO₂/CH₄/N₂O scaled by `scale`.
fn ckd_fluxes(m: &CkdModel, p: &Profile, scale: [f64; 3], mu0: f64) -> Fluxes {
    let nk = p.layers();
    let ng = m.n_g();
    let x: Vec<MoleFractions> = p
        .mole_fraction
        .iter()
        // ckdmip order: h2o o3 co2 ch4 n2o o2 n2 cfc11 cfc12.
        .map(|f| {
            [
                f[0],
                f[1],
                f[2] * scale[0],
                f[3] * scale[1],
                f[4] * scale[2],
                0.0,
                0.0,
            ]
        })
        .collect();
    let mut out = Fluxes {
        up: vec![0.0; nk + 1],
        dn: vec![0.0; nk + 1],
        direct: vec![0.0; nk + 1],
    };
    let (mut tau, mut ray) = (vec![0.0; nk], vec![0.0; nk]);
    let (mut s1, mut s2) = (vec![0.0; nk + 1], vec![0.0; nk + 1]);
    let mut layers = vec![LayerResponse::default(); nk];
    for g in 0..ng {
        m.optical_depths_at(g, &p.p_half, &p.t_layer, &x, 9.80665, &mut tau);
        m.rayleigh_optical_depths_at(g, &p.p_half, 9.80665, &mut ray);
        for k in 0..nk {
            let t = tau[k] + ray[k];
            let w = if t > 0.0 { ray[k] / t } else { 0.0 };
            layers[k] = layer_response(t, w, 0.0, mu0);
        }
        adding(
            &layers,
            m.solar_irradiance[g] * mu0,
            ALBEDO,
            ALBEDO,
            &mut out.up,
            &mut out.dn,
            &mut out.direct,
            &mut s1,
            &mut s2,
        );
    }
    out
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

fn report(what: &str, s: &Stats) {
    eprintln!(
        "{what}: mean {:+.3} rms {:.3} max {:.3}",
        s.mean, s.rms, s.max
    );
}

/// Heating rate, K day⁻¹ (g/c_p = 9.80665/1004, as CKDMIP).
fn heating(p: &Profile, up: &[f64], dn: &[f64]) -> Vec<f64> {
    let c = 9.80665 / 1004.0 * 86400.0;
    (0..p.layers())
        .map(|k| {
            let net = |k: usize| up[k] - dn[k];
            c * (net(k + 1) - net(k)) / (p.p_half[k + 1] - p.p_half[k])
        })
        .collect()
}

struct Errors {
    toa_up: Stats,
    surface_dn: Stats,
    direct: Stats,
    hr_trop: Stats,
    hr_strat: Stats,
}

fn present_errors(set: &str) -> Errors {
    let m = CkdModel::sw_climate();
    let profiles = ckdmip::parse_profiles(&data(&format!("{set}_profiles.txt"))).unwrap();
    let r = reference(set);
    let s = &r.scenarios[0];
    let (mut toa, mut sfc, mut dir, mut trop, mut strat) = (vec![], vec![], vec![], vec![], vec![]);
    for (c, p) in profiles.iter().enumerate() {
        let nk = p.layers();
        for (i, &mu0) in r.mu0.iter().enumerate() {
            let f = ckd_fluxes(m, p, s.scale, mu0);
            toa.push(f.up[0] - s.up[c][i][0]);
            sfc.push(f.dn[nk] - s.dn[c][i][nk]);
            dir.push(f.direct[nk] - s.direct[c][i][nk]);
            let (h, h_ref) = (
                heating(p, &f.up, &f.dn),
                heating(p, &s.up[c][i], &s.dn[c][i]),
            );
            for k in 0..nk {
                let pm = 0.5 * (p.p_half[k] + p.p_half[k + 1]);
                if pm >= 10_000.0 {
                    trop.push(h[k] - h_ref[k]);
                } else if pm >= 2.0 {
                    strat.push(h[k] - h_ref[k]);
                }
            }
        }
    }
    let e = Errors {
        toa_up: stats(&toa),
        surface_dn: stats(&sfc),
        direct: stats(&dir),
        hr_trop: stats(&trop),
        hr_strat: stats(&strat),
    };
    report(&format!("{set} TOA up"), &e.toa_up);
    report(&format!("{set} surface down"), &e.surface_dn);
    report(&format!("{set} surface direct"), &e.direct);
    report(
        &format!("{set} heating rate, p ≥ 100 hPa, K/day"),
        &e.hr_trop,
    );
    report(
        &format!("{set} heating rate, 0.02–100 hPa, K/day"),
        &e.hr_strat,
    );
    e
}

fn forcing_errors(set: &str) -> Vec<(String, Stats, Stats)> {
    let m = CkdModel::sw_climate();
    let profiles = ckdmip::parse_profiles(&data(&format!("{set}_profiles.txt"))).unwrap();
    let r = reference(set);
    let get = |n: &str| r.scenarios.iter().find(|s| s.name == n).unwrap();
    let mut out = vec![];
    for (a, b) in [
        ("co2-280", "co2-560"),
        ("co2-180", "co2-2240"),
        ("ch4-350", "ch4-3500"),
        ("n2o-190", "n2o-540"),
    ] {
        let (sa, sb) = (get(a), get(b));
        let (mut toa, mut sfc) = (vec![], vec![]);
        for (c, p) in profiles.iter().enumerate() {
            let nk = p.layers();
            for (i, &mu0) in r.mu0.iter().enumerate() {
                let (fa, fb) = (
                    ckd_fluxes(m, p, sa.scale, mu0),
                    ckd_fluxes(m, p, sb.scale, mu0),
                );
                // Forcing as the change in net downward flux.
                let ours_toa = -(fb.up[0] - fa.up[0]);
                let ref_toa = -(sb.toa_up[c][i] - sa.toa_up[c][i]);
                toa.push(ours_toa - ref_toa);
                let ours_sfc = (1.0 - ALBEDO) * (fb.dn[nk] - fa.dn[nk]);
                let ref_sfc = (1.0 - ALBEDO) * (sb.surface_dn[c][i] - sa.surface_dn[c][i]);
                sfc.push(ours_sfc - ref_sfc);
            }
        }
        let (t, s) = (stats(&toa), stats(&sfc));
        report(&format!("{set} {a} -> {b} forcing error, TOA"), &t);
        report(&format!("{set} {a} -> {b} forcing error, surface"), &s);
        out.push((format!("{a}->{b}"), t, s));
    }
    out
}

#[test]
fn vendored_reference_is_consistent() {
    for set in ["evaluation1", "evaluation2"] {
        let r = reference(set);
        assert_eq!(r.mu0, vec![0.1, 0.3, 0.5, 0.7, 0.9]);
        let s = &r.scenarios[0];
        assert_eq!(s.up.len(), 50);
        for c in 0..50 {
            for (i, &mu0) in r.mu0.iter().enumerate() {
                // Incoming flux 1361 μ₀, all direct at the top; surface
                // albedo 0.15.
                assert!((s.dn[c][i][0] - 1361.0 * mu0).abs() < 1e-3 * mu0);
                assert!((s.direct[c][i][0] - s.dn[c][i][0]).abs() < 1e-3);
                let n = s.dn[c][i].len() - 1;
                assert!((s.up[c][i][n] - ALBEDO * s.dn[c][i][n]).abs() < 1e-3);
            }
        }
    }
}

#[test]
fn model_solar_irradiance_and_rayleigh_optical_depth() {
    let m = CkdModel::sw_climate();
    assert!(m.is_shortwave());
    assert_eq!(m.n_g(), 32);
    let total: f64 = m.solar_irradiance.iter().sum();
    assert!((total - 1361.0).abs() < 1e-3, "{total}");
    // Rayleigh optical depth of the whole atmosphere (1013.25 hPa),
    // summed with the solar weights: about 0.1 for the solar spectrum
    // (Bodhaine et al. 1999 give τ = 0.36 at 400 nm, 0.097 at 550 nm,
    // 0.016 at 1 µm).
    let mut tau = [0.0];
    let mut t550 = 0.0;
    for g in 0..32 {
        m.rayleigh_optical_depths_at(g, &[0.0, 101_325.0], 9.80665, &mut tau);
        t550 += tau[0] * m.solar_irradiance[g] / total;
    }
    assert!(t550 > 0.05 && t550 < 0.15, "{t550}");
}

fn check(e: &Errors) {
    // Measured (Evaluation-1 / Evaluation-2): TOA up rms 0.35 / 0.30, max
    // 0.98 / 0.73; surface down rms 0.26 / 0.47, max 0.75 / 2.3; heating
    // rms 0.056 / 0.063 (p ≥ 100 hPa), 0.096 / 0.109 K/day (above).
    assert!(e.toa_up.rms < 0.6 && e.toa_up.max < 1.5 && e.toa_up.mean.abs() < 0.5);
    assert!(e.surface_dn.rms < 0.8 && e.surface_dn.max < 3.5 && e.surface_dn.mean.abs() < 0.3);
    assert!(e.direct.rms < 0.8 && e.direct.max < 3.5);
    assert!(e.hr_trop.rms < 0.1 && e.hr_trop.max < 1.5);
    assert!(e.hr_strat.rms < 0.16 && e.hr_strat.max < 2.5);
}

#[test]
fn fluxes_agree_with_ckdmip_training_set() {
    check(&present_errors("evaluation1"));
}

#[test]
fn fluxes_agree_with_ckdmip_independent_set() {
    check(&present_errors("evaluation2"));
}

#[test]
fn forcing_agrees_with_ckdmip() {
    // rms limits about twice the measured values (both sets): TOA 0.018,
    // 0.075, 0.071, 0.009; surface 0.067, 0.166, 0.221, 0.034 W m⁻².
    let tol = [(0.04, 0.14), (0.15, 0.35), (0.14, 0.45), (0.02, 0.07)];
    for set in ["evaluation1", "evaluation2"] {
        for ((name, toa, sfc), (t_toa, t_sfc)) in forcing_errors(set).iter().zip(tol) {
            assert!(toa.rms < t_toa, "{set} {name} TOA rms {}", toa.rms);
            assert!(sfc.rms < t_sfc, "{set} {name} surface rms {}", sfc.rms);
        }
    }
}

/// `CkdShortwave` through `ColumnRadiation` gives the direct calculation
/// above (CO₂, CH₄, N₂O set to their surface values, which the column
/// interface holds constant).
#[test]
fn column_interface_reproduces_the_direct_calculation() {
    let m = CkdModel::sw_climate();
    let profiles = ckdmip::parse_profiles(&data("evaluation1_profiles.txt")).unwrap();
    for c in [0, 17, 42] {
        let mut p = profiles[c].clone();
        let nk = p.layers();
        let f0 = p.mole_fraction[nk - 1];
        for f in &mut p.mole_fraction {
            f[2] = f0[2];
            f[3] = f0[3];
            f[4] = f0[4];
        }
        let q: Vec<f64> = p
            .mole_fraction
            .iter()
            .map(|f| f[0] * molar_mass_h2o() / MOLAR_MASS_AIR)
            .collect();
        let o3: Vec<f64> = p.mole_fraction.iter().map(|f| f[1]).collect();
        let cp = vec![1004.0; nk];
        for mu0 in [0.1, 0.5, 0.9] {
            let want = ckd_fluxes(m, &p, [1.0; 3], mu0);
            let col = Column {
                p_half: &p.p_half,
                t_layer: &p.t_layer,
                t_half: Some(&p.t_half),
                t_surface: p.t_half[nk],
                cp: &cp,
                gravity: 9.80665,
                q_vapour: &q,
                gases: Gases {
                    co2: f0[2],
                    ch4: f0[3],
                    n2o: f0[4],
                    o3: &o3,
                },
                surface: Surface {
                    albedo_direct: ALBEDO,
                    albedo_diffuse: ALBEDO,
                    emissivity: 1.0,
                },
                cos_zenith: mu0,
                toa_solar_flux: 1361.0,
            };
            let rad = ColumnRadiation::new(
                GreyLongwave {
                    mass_absorption: 0.0,
                },
                CkdShortwave::default(),
            );
            let mut ws = Workspace::new(nk);
            let mut out = ColumnOutput::new(nk);
            rad.compute(&col, &mut ws, &mut out);
            for k in 0..=nk {
                // The differences: the q → x → q round trip, and the solar
                // fractions renormalised to the given 1361 W m⁻² (the
                // single-precision table sums to 1361.0000115).
                let tol = 1e-7 * 1361.0;
                assert!(
                    (out.sw_up[k] - want.up[k]).abs() < tol,
                    "{c} {mu0} {k} {} {}",
                    out.sw_up[k],
                    want.up[k]
                );
                assert!(
                    (out.sw_down[k] - want.dn[k]).abs() < tol,
                    "{c} {mu0} {k} {} {}",
                    out.sw_down[k],
                    want.dn[k]
                );
                assert!((out.sw_down_direct[k] - want.direct[k]).abs() < tol);
            }
        }
    }
}
