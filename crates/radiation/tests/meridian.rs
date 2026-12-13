//! The full ecRad scheme as ported here (ecCKD gas optics, general cloud
//! and aerosol optics, Tripleclouds with exponential–random overlap)
//! against ecRad's own output on its IFS meridian test case: 32 columns
//! of an IFS forecast along a meridian from 86° N to 86° S, 137 levels,
//! with clouds and the 13 IFS aerosol classes (ecRad commit 646ee28,
//! `test/ifs/ecrad_meridian.nc`, reference
//! `ecrad_meridian_ecckd_tc_out_REFERENCE.nc` from `configCY50R1_ecckd.nam`).
//!
//! Inputs are used as ecRad uses them: layer temperature the
//! pressure-weighted mean of the half levels, mass mixing ratios converted
//! with ecRad's molar masses, the given overlap parameters and fractional
//! standard deviations, surface albedo per g point from the nearest of six
//! wavelength bands and emissivity weighted over two.

use std::collections::HashMap;
use std::path::Path;

use worldsim_radiation::aerosol_optics::relative_humidity;
use worldsim_radiation::ckd_model::{CkdLongwave, CkdModel, CkdShortwave};
use worldsim_radiation::column::{LongwaveOptics, ShortwaveOptics};
use worldsim_radiation::tripleclouds::{self, CloudGeometry, Optics, Settings};

const GRAVITY: f64 = 9.80665;
/// ecRad's molar masses (g mol⁻¹), for its mass-to-volume conversion.
const M_AIR: f64 = 28.970;
const M_H2O: f64 = 18.0152833;
const M_O3: f64 = 47.9982;

type Record = HashMap<String, Vec<f64>>;

fn read(name: &str) -> (Option<f64>, Vec<Record>) {
    let text = std::fs::read_to_string(
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("data/ecrad_meridian")
            .join(name),
    )
    .unwrap();
    let mut s0 = None;
    let mut cols: Vec<Record> = vec![];
    for line in text.lines().filter(|l| !l.starts_with('#')) {
        let mut it = line.split_whitespace();
        let tag = it.next().unwrap();
        if tag == "column" {
            cols.push(HashMap::new());
            continue;
        }
        let n: usize = it.next().unwrap().parse().unwrap();
        let v: Vec<f64> = it.map(|x| x.parse().unwrap()).collect();
        assert_eq!(v.len(), n, "{tag}");
        if tag == "solar_irradiance" {
            s0 = Some(v[0]);
        } else {
            cols.last_mut().unwrap().insert(tag.to_string(), v);
        }
    }
    (s0, cols)
}

struct Result {
    lw: tripleclouds::Fluxes,
    sw: tripleclouds::Fluxes,
}

fn run(c: &Record, solar: f64, with_aerosols: bool) -> Result {
    let f = |k: &str| &c[k];
    let p = f("pressure_hl");
    let th = f("temperature_hl");
    let nk = p.len() - 1;
    let t_layer: Vec<f64> = (0..nk)
        .map(|k| (th[k] * p[k] + th[k + 1] * p[k + 1]) / (p[k] + p[k + 1]))
        .collect();
    let x: Vec<[f64; 7]> = (0..nk)
        .map(|k| {
            [
                f("q")[k] * M_AIR / M_H2O,
                f("o3_mmr")[k] * M_AIR / M_O3,
                f("co2_vmr")[k],
                f("ch4_vmr")[k],
                f("n2o_vmr")[k],
                f("cfc11_vmr")[k],
                f("cfc12_vmr")[k],
            ]
        })
        .collect();
    let lwm = CkdModel::lw_climate();
    let swm = CkdModel::sw_climate();
    let lw = CkdLongwave::default();
    let sw = CkdShortwave::default();
    let lw_aer = lw.aerosol().unwrap();
    let sw_aer = sw.aerosol().unwrap();

    // Clouds: in-cloud water paths, ecRad's threshold.
    let settings = Settings::default();
    let cf = f("cloud_fraction");
    let in_cloud = |k: usize| {
        let air = (p[k + 1] - p[k]) / GRAVITY;
        let c = cf[k].max(settings.cloud_fraction_threshold);
        (
            (f("q_liquid")[k] * air / c, f("re_liquid")[k]),
            (f("q_ice")[k] * air / c, f("re_ice")[k]),
        )
    };
    let geometry = CloudGeometry {
        fraction: cf,
        fractional_std: f("fractional_std"),
        overlap_param: f("overlap_param"),
    };
    // Aerosols.
    let irh: Vec<usize> = (0..nk)
        .map(|k| {
            let pm = 0.5 * (p[k] + p[k + 1]);
            let tm = 0.5 * (th[k] + th[k + 1]);
            sw_aer.rh_index(relative_humidity(f("q")[k], pm, tm))
        })
        .collect();
    let aer = |opt: &worldsim_radiation::aerosol_optics::AerosolOptics, g: usize, k: usize| {
        if !with_aerosols {
            return [0.0; 3];
        }
        let m: Vec<f64> = (1..=13)
            .map(|t| f(&format!("aerosol_mmr_{t}"))[k])
            .collect();
        opt.layer(g, &m, irh[k], (p[k + 1] - p[k]) / GRAVITY)
    };

    // Longwave.
    let ng = lwm.n_g();
    let emiss_map = lwm.band_mapping(&[8e-6, 13e-6], &[0, 1, 0]);
    let emiss_band = f("lw_emissivity");
    let mut planck = vec![0.0; ng];
    let mut planck_hl = vec![vec![0.0; nk + 1]; ng];
    for (k, &t) in th.iter().enumerate() {
        lwm.planck_flux(t, &mut planck);
        for g in 0..ng {
            planck_hl[g][k] = planck[g];
        }
    }
    lwm.planck_flux(f("skin_temperature")[0], &mut planck);
    let (mut gas, mut cloud, mut emission, mut albedo) = (vec![], vec![], vec![], vec![]);
    let mut tau = vec![0.0; nk];
    for g in 0..ng {
        lwm.optical_depths_at(g, p, &t_layer, &x, GRAVITY, &mut tau);
        for (k, t) in tau.iter_mut().enumerate() {
            let [od, scat, _] = aer(lw_aer, g, k);
            *t += od - scat;
        }
        gas.push(tau.clone());
        let e: f64 = (0..2).map(|i| emiss_map[g][i] * emiss_band[i]).sum();
        emission.push(e * planck[g]);
        albedo.push(1.0 - e);
        cloud.push(
            (0..nk)
                .map(|k| {
                    let (l, i) = in_cloud(k);
                    lw.cloud(g, l, i).unwrap()
                })
                .collect::<Vec<_>>(),
        );
    }
    let lw_fluxes = tripleclouds::longwave(
        &gas, &cloud, &planck_hl, &emission, &albedo, &geometry, &settings,
    );

    // Shortwave.
    let ng = swm.n_g();
    let mu0 = f("cos_solar_zenith_angle")[0];
    let alb_map = swm.band_mapping(
        &[0.25e-6, 0.44e-6, 0.69e-6, 1.19e-6, 2.38e-6],
        &[0, 1, 2, 3, 4, 5],
    );
    let nearest = |g: usize| {
        (0..6)
            .max_by(|&a, &b| alb_map[g][a].partial_cmp(&alb_map[g][b]).unwrap())
            .unwrap()
    };
    let total: f64 = swm.solar_irradiance.iter().sum();
    let (mut gas, mut cloud, mut incoming, mut alb_dir, mut alb_dif) =
        (vec![], vec![], vec![], vec![], vec![]);
    let mut ray = vec![0.0; nk];
    for g in 0..ng {
        swm.optical_depths_at(g, p, &t_layer, &x, GRAVITY, &mut tau);
        swm.rayleigh_optical_depths_at(g, p, GRAVITY, &mut ray);
        gas.push(
            (0..nk)
                .map(|k| {
                    let od = tau[k] + ray[k];
                    let [a_od, a_scat, a_scat_g] = aer(sw_aer, g, k);
                    let ag = if a_scat > 0.0 { a_scat_g / a_scat } else { 0.0 };
                    let fr = ag * ag;
                    let a_od = a_od - a_scat * fr;
                    let a_scat_g = a_scat_g - a_scat * fr;
                    let a_scat = a_scat * (1.0 - fr);
                    let scat = ray[k] + a_scat;
                    let total_od = od + a_od;
                    Optics {
                        od: total_od,
                        ssa: (scat / total_od.max(1e-24)).min(1.0),
                        asym: a_scat_g / scat.max(1e-24),
                    }
                })
                .collect::<Vec<_>>(),
        );
        cloud.push(
            (0..nk)
                .map(|k| {
                    let (l, i) = in_cloud(k);
                    sw.cloud(g, l, i).unwrap()
                })
                .collect::<Vec<_>>(),
        );
        incoming.push(solar * swm.solar_irradiance[g] / total);
        alb_dir.push(f("sw_albedo_direct")[nearest(g)]);
        alb_dif.push(f("sw_albedo")[nearest(g)]);
    }
    let sw_fluxes = if mu0 > 0.0 {
        tripleclouds::shortwave(
            &gas, &cloud, &incoming, mu0, &alb_dir, &alb_dif, &geometry, &settings,
        )
    } else {
        let mut z = tripleclouds::shortwave(
            &gas, &cloud, &incoming, 0.5, &alb_dir, &alb_dif, &geometry, &settings,
        );
        for v in [
            &mut z.up,
            &mut z.dn,
            &mut z.dn_direct,
            &mut z.up_clear,
            &mut z.dn_clear,
            &mut z.dn_direct_clear,
        ] {
            v.iter_mut().for_each(|x| *x = 0.0);
        }
        z
    };
    Result {
        lw: lw_fluxes,
        sw: sw_fluxes,
    }
}

/// Max |difference| and rms over all half levels and columns, per flux.
fn compare(name: &str, ours: &[Vec<f64>], theirs: &[&Vec<f64>]) -> (f64, f64) {
    let (mut max, mut ss, mut n) = (0.0f64, 0.0, 0.0);
    for (a, b) in ours.iter().zip(theirs) {
        for (x, y) in a.iter().zip(b.iter()) {
            max = max.max((x - y).abs());
            ss += (x - y).powi(2);
            n += 1.0;
        }
    }
    let rms = (ss / n).sqrt();
    let mean_abs = theirs
        .iter()
        .flat_map(|v| v.iter())
        .map(|x| x.abs())
        .sum::<f64>()
        / n;
    assert!(n > 4000.0 && mean_abs > 1.0, "{name}: nothing compared");
    println!("{name:>24}: max |Δ| {max:.2e} W m⁻², rms {rms:.2e}");
    (max, rms)
}

#[test]
fn fluxes_match_ecrad_on_the_ifs_meridian() {
    let (s0, input) = read("input.txt");
    let (_, reference) = read("reference.txt");
    let s0 = s0.unwrap();
    assert_eq!(input.len(), 32);
    let results: Vec<Result> = input.iter().map(|c| run(c, s0, true)).collect();
    let r = |k: &str| reference.iter().map(|c| &c[k]).collect::<Vec<_>>();
    let pick = |f: &dyn Fn(&Result) -> Vec<f64>| results.iter().map(f).collect::<Vec<_>>();
    let checks = [
        ("flux_up_lw", pick(&|x| x.lw.up.clone()), 1e-3),
        ("flux_dn_lw", pick(&|x| x.lw.dn.clone()), 1e-3),
        ("flux_up_lw_clear", pick(&|x| x.lw.up_clear.clone()), 1e-3),
        ("flux_dn_lw_clear", pick(&|x| x.lw.dn_clear.clone()), 1e-3),
        ("flux_up_sw", pick(&|x| x.sw.up.clone()), 1e-3),
        ("flux_dn_sw", pick(&|x| x.sw.dn.clone()), 1e-3),
        ("flux_dn_direct_sw", pick(&|x| x.sw.dn_direct.clone()), 1e-3),
        ("flux_up_sw_clear", pick(&|x| x.sw.up_clear.clone()), 1e-3),
        ("flux_dn_sw_clear", pick(&|x| x.sw.dn_clear.clone()), 1e-3),
        (
            "flux_dn_direct_sw_clear",
            pick(&|x| x.sw.dn_direct_clear.clone()),
            1e-3,
        ),
    ];
    let mut worst: f64 = 0.0;
    for (name, ours, tol) in &checks {
        let (max, _) = compare(name, ours, &r(name));
        worst = worst.max(max / tol);
    }
    for (c, x) in results.iter().zip(&reference) {
        assert!((c.sw.cloud_cover - x["cloud_cover_sw"][0]).abs() < 1e-4);
    }
    assert!(worst <= 1.0, "worst/tolerance {worst}");
}

/// The aerosols matter: without them the fluxes depart from the reference
/// (up to tens of W m⁻² in surface sunlight), so the agreement above tests
/// the aerosol optics too.
#[test]
fn aerosols_change_the_fluxes() {
    let (s0, input) = read("input.txt");
    let (_, reference) = read("reference.txt");
    let s0 = s0.unwrap();
    let (mut max_sw, mut max_lw) = (0.0f64, 0.0f64);
    for (c, r) in input.iter().zip(&reference) {
        let x = run(c, s0, false);
        let nk = x.sw.dn.len() - 1;
        max_sw = max_sw.max((x.sw.dn[nk] - r["flux_dn_sw"][nk]).abs());
        max_lw = max_lw.max((x.lw.dn[nk] - r["flux_dn_lw"][nk]).abs());
    }
    println!("no aerosols: surface SW down off by up to {max_sw:.1}, LW {max_lw:.2} W m⁻²");
    assert!(max_sw > 10.0 && max_lw > 0.5);
}
