//! The ecCKD k-distribution (`ckd_model`) against line-by-line fluxes:
//! CKDMIP's LBLRTM single-angle fluxes on the Evaluation-1 profiles (the
//! model's training set; Hogan & Matricardi 2022) and our own line-by-line
//! reference (`data/ckdmip/worldsim_lw_fluxes.txt`), with the protocol of
//! both: one angle per hemisphere at diffusivity 1.66, Planck source linear
//! in optical depth between half levels, surface emissivity 1, skin
//! temperature of the lowest half level.

use std::path::Path;

use worldsim_radiation::ckd_model::{CkdModel, MoleFractions};
use worldsim_radiation::ckdmip::{self, Profile, Scenario};
use worldsim_radiation::longwave::{fluxes_no_scattering, AngularQuadrature};

fn data(name: &str) -> String {
    std::fs::read_to_string(
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("data/ckdmip")
            .join(name),
    )
    .unwrap()
}

/// Upward and downward fluxes of one CKDMIP profile with the mole fractions
/// of CO₂, CH₄, N₂O, CFC-11, CFC-12 scaled by `scale`.
fn ckd_fluxes(m: &CkdModel, p: &Profile, scale: [f64; 5]) -> (Vec<f64>, Vec<f64>) {
    ckd_fluxes_with(m, p, scale, &AngularQuadrature::diffusivity(1.66))
}

fn ckd_fluxes_with(
    m: &CkdModel,
    p: &Profile,
    scale: [f64; 5],
    quad: &AngularQuadrature,
) -> (Vec<f64>, Vec<f64>) {
    let nk = p.layers();
    let x: Vec<MoleFractions> = p
        .mole_fraction
        .iter()
        .map(|f| {
            // ckdmip order: h2o o3 co2 ch4 n2o o2 n2 cfc11 cfc12.
            [
                f[0],
                f[1],
                f[2] * scale[0],
                f[3] * scale[1],
                f[4] * scale[2],
                f[7] * scale[3],
                f[8] * scale[4],
            ]
        })
        .collect();
    let ng = m.n_g();
    let mut tau = vec![0.0; nk * ng];
    m.optical_depths(&p.p_half, &p.t_layer, &x, 9.80665, &mut tau);
    let pi = std::f64::consts::PI;
    let planck: Vec<Vec<f64>> = p
        .t_half
        .iter()
        .map(|&t| {
            let mut f = vec![0.0; ng];
            m.planck_flux(t, &mut f);
            f
        })
        .collect();
    let (mut up, mut dn) = (vec![0.0; nk + 1], vec![0.0; nk + 1]);
    let mut scratch = vec![0.0; nk + 1];
    for g in 0..ng {
        let t: Vec<f64> = (0..nk).map(|k| tau[k * ng + g]).collect();
        let bh: Vec<f64> = planck.iter().map(|f| f[g] / pi).collect();
        let bl: Vec<f64> = (0..nk).map(|k| 0.5 * (bh[k] + bh[k + 1])).collect();
        fluxes_no_scattering(
            quad,
            &t,
            &bl,
            &bh,
            bh[nk],
            1.0,
            0.0,
            &mut up,
            &mut dn,
            &mut scratch,
        );
    }
    (up, dn)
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

/// Heating rates (K day⁻¹, g/c_p of CKDMIP's evaluation: 9.80665/1004) of
/// one profile from its fluxes.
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
    olr: Vec<f64>,
    sfc: Vec<f64>,
    hr_trop: Vec<f64>,
    hr_strat: Vec<f64>,
}

fn errors(m: &CkdModel, profiles: &[Profile], r: &Scenario) -> Errors {
    let mut e = Errors {
        olr: vec![],
        sfc: vec![],
        hr_trop: vec![],
        hr_strat: vec![],
    };
    for (c, p) in profiles.iter().enumerate() {
        let (up, dn) = ckd_fluxes(m, p, r.scale);
        let nk = p.layers();
        e.olr.push(up[0] - r.up[c][0]);
        e.sfc.push(dn[nk] - r.dn[c][nk]);
        let h = heating(p, &up, &dn);
        let h_ref = heating(p, &r.up[c], &r.dn[c]);
        for k in 0..nk {
            let pm = 0.5 * (p.p_half[k] + p.p_half[k + 1]);
            if pm >= 10_000.0 {
                e.hr_trop.push(h[k] - h_ref[k]);
            } else if pm >= 2.0 {
                e.hr_strat.push(h[k] - h_ref[k]);
            }
        }
    }
    e
}

#[test]
fn fluxes_and_heating_rates_agree_with_ckdmip_lblrtm() {
    let m = CkdModel::lw_climate();
    let profiles = ckdmip::parse_profiles(&data("evaluation1_profiles.txt")).unwrap();
    let reference = ckdmip::parse_fluxes(&data("evaluation1_lw_fluxes_1angle.txt")).unwrap();
    let present = reference.iter().find(|s| s.name == "present").unwrap();
    let e = errors(m, &profiles, present);
    let (olr, sfc, trop, strat) = (
        stats(&e.olr),
        stats(&e.sfc),
        stats(&e.hr_trop),
        stats(&e.hr_strat),
    );
    report("OLR", &olr);
    report("surface down", &sfc);
    report("heating rate, p ≥ 100 hPa, K/day", &trop);
    report("heating rate, 0.02–100 hPa, K/day", &strat);
    // Measured: OLR rms 0.14, max 0.45; surface rms 0.42, max 1.28; heating
    // rms 0.22 (max 4.1 in the 2–3 hPa thick bottom layers) and 0.062 K/day.
    assert!(olr.rms < 0.3 && olr.max < 1.0 && olr.mean.abs() < 0.1);
    assert!(sfc.rms < 0.8 && sfc.max < 2.5 && sfc.mean.abs() < 0.2);
    assert!(trop.rms < 0.4 && strat.rms < 0.15);
}

#[test]
fn greenhouse_forcing_agrees_with_ckdmip_lblrtm() {
    let m = CkdModel::lw_climate();
    let profiles = ckdmip::parse_profiles(&data("evaluation1_profiles.txt")).unwrap();
    let reference = ckdmip::parse_fluxes(&data("evaluation1_lw_fluxes_1angle.txt")).unwrap();
    let get = |n: &str| reference.iter().find(|s| s.name == n).unwrap();
    // (from, to, TOA rms tolerance, surface rms tolerance), W m⁻²; measured
    // rms 0.074/0.26, 0.21/0.27, 0.074/0.075, 0.027/0.044, 0.004/0.009,
    // 0.003/0.006.
    for (a, b, tol_toa, tol_sfc) in [
        ("co2-280", "co2-560", 0.15, 0.5),
        ("co2-180", "co2-2240", 0.4, 0.5),
        ("ch4-350", "ch4-3500", 0.15, 0.15),
        ("n2o-190", "n2o-540", 0.06, 0.1),
        ("cfc11-0", "present", 0.01, 0.02),
        ("cfc12-0", "present", 0.01, 0.02),
    ] {
        let (ra, rb) = (get(a), get(b));
        let (mut toa, mut sfc) = (vec![], vec![]);
        let mut forcing = 0.0;
        for (c, p) in profiles.iter().enumerate() {
            let nk = p.layers();
            let (ua, da) = ckd_fluxes(m, p, ra.scale);
            let (ub, db) = ckd_fluxes(m, p, rb.scale);
            let f_ref = -(rb.up[c][0] - ra.up[c][0]);
            forcing += f_ref / profiles.len() as f64;
            toa.push(-(ub[0] - ua[0]) - f_ref);
            sfc.push((db[nk] - da[nk]) - (rb.dn[c][nk] - ra.dn[c][nk]));
        }
        eprintln!("{a} -> {b}: mean LBL TOA forcing {forcing:.3}");
        let (st, ss) = (stats(&toa), stats(&sfc));
        report("  TOA forcing error", &st);
        report("  surface forcing error", &ss);
        assert!(st.rms < tol_toa, "{a} -> {b} TOA");
        assert!(ss.rms < tol_sfc, "{a} -> {b} surface");
    }
}

/// Through the column interface (`CkdLongwave`), water vapour entering as
/// specific humidity: the same optical depths and half-level sources as
/// the direct calculation, and fluxes from `ColumnRadiation` (single angle,
/// CKDMIP half-level temperatures) that differ from it only by the
/// solver's layer-temperature source.
#[test]
fn column_interface_reproduces_the_direct_calculation() {
    use worldsim_radiation::ckd_model::{molar_mass_h2o, CkdLongwave, MOLAR_MASS_AIR};
    use worldsim_radiation::column::LongwaveOptics;
    use worldsim_radiation::column::{
        Column, ColumnOutput, ColumnRadiation, Gases, GreyShortwave, Surface, Workspace,
    };
    let m = CkdModel::lw_climate();
    let profiles = ckdmip::parse_profiles(&data("evaluation1_profiles.txt")).unwrap();
    for p in [&profiles[0], &profiles[7]] {
        let nk = p.layers();
        // The column interface takes CO2, CH4 and N2O as constant through
        // the column (CKDMIP's CH4 and N2O fall off in the stratosphere):
        // use the surface values throughout.
        let mut p = p.clone();
        let f0 = p.mole_fraction[nk - 1];
        for f in &mut p.mole_fraction {
            f[2] = f0[2];
            f[3] = f0[3];
            f[4] = f0[4];
        }
        let p = &p;
        // No CFCs in the column interface; CO2, CH4, N2O are constant in
        // CKDMIP profiles.
        let (up, dn) = ckd_fluxes(m, p, [1.0, 1.0, 1.0, 0.0, 0.0]);
        let q: Vec<f64> = p
            .mole_fraction
            .iter()
            .map(|f| f[0] * molar_mass_h2o() / MOLAR_MASS_AIR)
            .collect();
        let o3: Vec<f64> = p.mole_fraction.iter().map(|f| f[1]).collect();
        let cp = vec![1004.0; nk];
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
                albedo_direct: 0.0,
                albedo_diffuse: 0.0,
                emissivity: 1.0,
            },
            cos_zenith: 0.0,
            toa_solar_flux: 0.0,
        };
        let lw = CkdLongwave::default();
        let x: Vec<MoleFractions> = p
            .mole_fraction
            .iter()
            .map(|f| [f[0], f[1], f[2], f[3], f[4], 0.0, 0.0])
            .collect();
        let ng = m.n_g();
        let mut tau_all = vec![0.0; nk * ng];
        m.optical_depths(&p.p_half, &p.t_layer, &x, 9.80665, &mut tau_all);
        let (mut tau, mut bl, mut bh) = (vec![0.0; nk], vec![0.0; nk], vec![0.0; nk + 1]);
        let mut f = vec![0.0; ng];
        for g in 0..ng {
            let bs = lw.point(&col, &p.t_half, g, &mut tau, &mut bl, &mut bh);
            for k in 0..nk {
                let want = tau_all[k * ng + g];
                assert!((tau[k] - want).abs() <= 1e-12 * want, "{g} {k}");
            }
            for k in 0..=nk {
                m.planck_flux(p.t_half[k], &mut f);
                assert_eq!(bh[k], f[g] / std::f64::consts::PI);
            }
            assert_eq!(bs, bh[nk]);
        }
        let mut rad = ColumnRadiation::new(
            CkdLongwave::default(),
            GreyShortwave {
                mass_extinction: 0.0,
                ssa: 0.0,
                asymmetry: 0.0,
            },
        );
        rad.quadrature = AngularQuadrature::diffusivity(1.66);
        let mut ws = Workspace::new(nk);
        let mut out = ColumnOutput::new(nk);
        rad.compute(&col, &mut ws, &mut out);
        let worst = (0..=nk)
            .map(|k| {
                (out.lw_up[k] - up[k])
                    .abs()
                    .max((out.lw_down[k] - dn[k]).abs())
            })
            .fold(0.0, f64::max);
        eprintln!(
            "column {}: largest flux difference {worst:.3} W m⁻²",
            p.index
        );
        // Measured 0.18 and 0.24 W m⁻².
        assert!(worst < 0.5);
    }
}

/// Independent data: the Evaluation-2 profiles, not used in training
/// (ECMWF ecCKD page, confluence.ecmwf.int/x/XwU0Dw).
/// CKDMIP published them with 4 angles only, from software whose n-stream
/// upwelling was wrong (fixed in CKDMIP 1.1), so only downward fluxes are
/// compared, with our 4-angle Gauss–Legendre quadrature.
#[test]
fn downward_fluxes_agree_on_the_independent_evaluation2_profiles() {
    let m = CkdModel::lw_climate();
    let profiles = ckdmip::parse_profiles(&data("evaluation2_profiles.txt")).unwrap();
    let reference = ckdmip::parse_fluxes(&data("evaluation2_lw_fluxes.txt")).unwrap();
    let quad = AngularQuadrature::gauss(4);
    for name in ["present", "co2-560", "co2-2240", "ch4-3500"] {
        let r = reference.iter().find(|s| s.name == name).unwrap();
        let (mut sfc, mut all) = (vec![], vec![]);
        for (c, p) in profiles.iter().enumerate() {
            let nk = p.layers();
            let (_, dn) = ckd_fluxes_with(m, p, r.scale, &quad);
            sfc.push(dn[nk] - r.dn[c][nk]);
            all.extend((0..=nk).map(|k| dn[k] - r.dn[c][k]));
        }
        let (s1, s2) = (stats(&sfc), stats(&all));
        report(&format!("{name}: surface down"), &s1);
        report(&format!("{name}: downward, all levels"), &s2);
        // Measured (present): surface rms 0.77, max 2.6; all levels rms
        // 0.37, max 9.0 at two half levels below layers where the water
        // vapour mole fraction jumps by 2–3 orders of magnitude (columns 18
        // and 44), where the correlated-k assumption is weakest.
        assert!(
            s1.rms < 1.2 && s1.max < 4.0 && s1.mean.abs() < 0.3,
            "{name}"
        );
        assert!(s2.rms < 0.6 && s2.max < 12.0, "{name}");
    }
}

/// The U.S. Standard Atmosphere 1976 (AFGL constituents, CO₂ 330 ppmv):
/// ecCKD against our line-by-line reference
/// (`data/afgl/us_standard_1976_lbl_fluxes.txt`, `examples/afgl_longwave.rs`)
/// for the clear-sky OLR and the instantaneous forcing of doubling CO₂ at
/// the top, at the 11 km tropopause and at the surface, single angle.
#[test]
fn us_standard_atmosphere_olr_and_co2_doubling() {
    use worldsim_radiation::afgl;
    let m = CkdModel::lw_climate();
    let p = afgl::atmosphere("us_standard_1976").unwrap().profile();
    let nk = p.layers();
    let text = std::fs::read_to_string(
        Path::new(env!("CARGO_MANIFEST_DIR")).join("data/afgl/us_standard_1976_lbl_fluxes.txt"),
    )
    .unwrap();
    let mut cases: Vec<(String, Vec<f64>, Vec<f64>)> = vec![];
    for l in text.lines() {
        let mut it = l.split_whitespace();
        match it.next() {
            Some("case") => cases.push((it.next().unwrap().into(), vec![], vec![])),
            Some("up") => cases.last_mut().unwrap().1 = it.map(|x| x.parse().unwrap()).collect(),
            Some("dn") => cases.last_mut().unwrap().2 = it.map(|x| x.parse().unwrap()).collect(),
            _ => {}
        }
    }
    let lbl = |n: &str| cases.iter().find(|c| c.0 == n).unwrap();
    let (a, b) = (lbl("co2x1-1angle"), lbl("co2x2-1angle"));
    let (ua, da) = ckd_fluxes(m, &p, [1.0, 1.0, 1.0, 0.0, 0.0]);
    let (ub, db) = ckd_fluxes(m, &p, [2.0, 1.0, 1.0, 0.0, 0.0]);
    let trop = p.p_half.iter().position(|&x| x == 22_700.0).unwrap();
    let net = |u: &[f64], d: &[f64], k: usize| u[k] - d[k];
    let f_lbl = [
        a.1[0] - b.1[0],
        net(&a.1, &a.2, trop) - net(&b.1, &b.2, trop),
        b.2[nk] - a.2[nk],
    ];
    let f_ckd = [
        ua[0] - ub[0],
        net(&ua, &da, trop) - net(&ub, &db, trop),
        db[nk] - da[nk],
    ];
    eprintln!("OLR: line-by-line {:.2}, ecCKD {:.2}", a.1[0], ua[0]);
    eprintln!(
        "surface down: line-by-line {:.2}, ecCKD {:.2}",
        a.2[nk], da[nk]
    );
    for (i, w) in ["top", "tropopause", "surface"].iter().enumerate() {
        eprintln!(
            "2xCO2 forcing at the {w}: line-by-line {:.3}, ecCKD {:.3}",
            f_lbl[i], f_ckd[i]
        );
    }
}

/// ecCKD against our own line-by-line reference (HITRAN2024, MT_CKD 4.3,
/// no CFCs) on all 50 Evaluation-1 columns, single angle as above. This
/// bounds what the fast scheme loses relative to the reference it replaces
/// in this engine; the difference includes the spectroscopy change between
/// ecCKD's training data (CKDMIP: AER 3.6 lines, MT_CKD 3.2) and ours.
#[test]
fn fluxes_agree_with_our_line_by_line_reference() {
    let m = CkdModel::lw_climate();
    let profiles = ckdmip::parse_profiles(&data("evaluation1_profiles.txt")).unwrap();
    let text = data("worldsim_lw_fluxes.txt");
    let rest: String = text
        .lines()
        .filter(|l| !l.starts_with("toa_spectrum "))
        .map(|l| format!("{l}\n"))
        .collect();
    let columns: Vec<usize> = text
        .lines()
        .filter_map(|l| l.strip_prefix("toa_spectrum "))
        .map(|r| r.split_whitespace().next().unwrap().parse::<f64>().unwrap() as usize)
        .collect();
    let ours = ckdmip::parse_fluxes(&rest).unwrap();
    let lbl = ours.iter().find(|s| s.name == "present-1angle").unwrap();
    let (mut olr, mut sfc, mut trop, mut strat) = (vec![], vec![], vec![], vec![]);
    for (i, &c) in columns.iter().enumerate() {
        let p = &profiles[c];
        let nk = p.layers();
        let (up, dn) = ckd_fluxes(m, p, [1.0, 1.0, 1.0, 0.0, 0.0]);
        olr.push(up[0] - lbl.up[i][0]);
        sfc.push(dn[nk] - lbl.dn[i][nk]);
        let (h, h_ref) = (heating(p, &up, &dn), heating(p, &lbl.up[i], &lbl.dn[i]));
        for k in 0..nk {
            let pm = 0.5 * (p.p_half[k] + p.p_half[k + 1]);
            if pm >= 10_000.0 {
                trop.push(h[k] - h_ref[k]);
            } else if pm >= 2.0 {
                strat.push(h[k] - h_ref[k]);
            }
        }
    }
    assert_eq!(columns.len(), 50);
    let (olr, sfc, trop, strat) = (stats(&olr), stats(&sfc), stats(&trop), stats(&strat));
    report("OLR vs our LBL", &olr);
    report("surface down vs our LBL", &sfc);
    report("heating rate vs our LBL, p ≥ 100 hPa, K/day", &trop);
    report("heating rate vs our LBL, 0.02–100 hPa, K/day", &strat);
    // Measured: OLR +0.42 mean, 0.75 rms, 2.0 max; surface +0.72, 2.0, 4.6;
    // heating 0.23 and 0.072 K/day rms. These are the ecCKD-vs-CKDMIP
    // errors above plus our-LBL-vs-CKDMIP (tests/ckdmip.rs), with sign
    // reversed: the spectroscopy difference dominates.
    assert!(olr.rms < 1.0 && olr.max < 2.5);
    assert!(sfc.rms < 3.0 && sfc.max < 6.0 && sfc.mean.abs() < 1.5);
    assert!(trop.rms < 0.4 && strat.rms < 0.12);
}
