//! RFMIP-IRF (Pincus, Forster & Stevens, Geosci. Model Dev. 9, 3447
//! (2016)): clear-sky fluxes of the ecCKD k-distributions with our solvers
//! on the 100 RFMIP sites × 18 greenhouse-gas and temperature experiments,
//! against AER's LBLRTM v12.8 line-by-line benchmark (CMIP6 RFMIP,
//! forcing index 1: all 40 greenhouse gases explicit), as profile-weighted
//! global means: the fluxes and the instantaneous radiative forcing of
//! each experiment relative to present day.
//!
//! Gases as the ecCKD models represent them: H₂O, O₃, CO₂, CH₄, N₂O,
//! CFC-11 equivalent (RFMIP `cfc11eq`, the forcing of the minor halocarbons
//! folded into CFC-11, as CKDMIP's "present-equivalent") and CFC-12; O₂ and
//! N₂ in the fixed composite. Longwave: no scattering, three-point Gauss
//! quadrature, surface emissivity 0.98 at the surface temperature;
//! shortwave: the PIFM two-stream adding method with Rayleigh scattering
//! and the site's albedo, solar zenith angle and total solar irradiance.

use std::collections::HashMap;
use std::path::Path;

use worldsim_radiation::ckd_model::{CkdModel, MoleFractions};
use worldsim_radiation::longwave::{fluxes_no_scattering, AngularQuadrature};
use worldsim_radiation::shortwave::{adding, layer_response, LayerResponse};

const GRAVITY: f64 = 9.80665;
const N_EXPT: usize = 18;

fn data(name: &str) -> String {
    std::fs::read_to_string(
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("data/rfmip")
            .join(name),
    )
    .unwrap()
}

struct Site {
    weight: f64,
    sza: f64,
    albedo: f64,
    emissivity: f64,
    tsi: f64,
    p_half: Vec<f64>,
}

struct Expt {
    gases: HashMap<String, f64>,
    /// Experiment whose temperature, water vapour, ozone profiles apply.
    fields: [usize; 3],
}

struct Input {
    sites: Vec<Site>,
    expts: Vec<Expt>,
    /// (expt, site, name) → values.
    profiles: HashMap<(usize, usize, String), Vec<f64>>,
}

fn input() -> Input {
    let mut r = Input {
        sites: vec![],
        expts: vec![],
        profiles: HashMap::new(),
    };
    let nums =
        |it: std::str::SplitWhitespace| -> Vec<f64> { it.map(|x| x.parse().unwrap()).collect() };
    for line in data("input.txt").lines().filter(|l| !l.starts_with('#')) {
        let mut it = line.split_whitespace();
        match it.next().unwrap() {
            "site" => {
                let w: Vec<&str> = it.collect();
                let get = |k: &str| {
                    let i = w.iter().position(|x| *x == k).unwrap();
                    w[i + 1].parse::<f64>().unwrap()
                };
                r.sites.push(Site {
                    weight: get("weight"),
                    sza: get("sza"),
                    albedo: get("albedo"),
                    emissivity: get("emissivity"),
                    tsi: get("tsi"),
                    p_half: vec![],
                });
            }
            "pres_level" => r.sites.last_mut().unwrap().p_half = nums(it),
            "expt" => {
                let w: Vec<&str> = it.collect();
                let mut gases = HashMap::new();
                let mut i = 1;
                while w[i] != "label" {
                    gases.insert(w[i].to_string(), w[i + 1].parse().unwrap());
                    i += 2;
                }
                r.expts.push(Expt {
                    gases,
                    fields: [0; 3],
                });
            }
            "fields" => {
                let w: Vec<&str> = it.collect();
                let e: usize = w[0].parse().unwrap();
                r.expts[e].fields = [
                    w[2].parse().unwrap(),
                    w[4].parse().unwrap(),
                    w[6].parse().unwrap(),
                ];
            }
            "profile" => {
                let e: usize = it.next().unwrap().parse().unwrap();
                let s: usize = it.next().unwrap().parse().unwrap();
                let name = it.next().unwrap().to_string();
                r.profiles.insert((e, s, name), nums(it));
            }
            t => panic!("unknown record {t}"),
        }
    }
    r
}

/// LBLRTM means per experiment: [rlu, rld, rsu, rsd] at TOA then surface.
fn lblrtm() -> Vec<[f64; 8]> {
    data("lblrtm_means.txt")
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| {
            let v: Vec<f64> = l
                .split_whitespace()
                .skip(2)
                .map(|x| x.parse().unwrap())
                .collect();
            v.try_into().unwrap()
        })
        .collect()
}

/// [rlu, rld, rsu, rsd] at TOA and surface for one site and experiment.
fn fluxes(inp: &Input, e: usize, s: usize, lw: &CkdModel, sw: &CkdModel) -> [f64; 8] {
    let ex = &inp.expts[e];
    let site = &inp.sites[s];
    let prof = |which: usize, name: &str| &inp.profiles[&(ex.fields[which], s, name.to_string())];
    let p = &site.p_half;
    let nk = p.len() - 1;
    let t_half = prof(0, "temp_level");
    let t_layer = prof(0, "temp_layer");
    let t_s = prof(0, "surface_temperature")[0];
    let h2o = prof(1, "water_vapor");
    let o3 = prof(2, "ozone");
    let g = |n: &str| ex.gases[n];
    let x: Vec<MoleFractions> = (0..nk)
        .map(|k| {
            [
                h2o[k],
                o3[k],
                g("co2"),
                g("ch4"),
                g("n2o"),
                g("cfc11eq"),
                g("cfc12"),
            ]
        })
        .collect();
    let pi = std::f64::consts::PI;
    let mut out = [0.0; 8];

    // Longwave.
    let ng = lw.n_g();
    let mut tau = vec![0.0; nk * ng];
    lw.optical_depths(p, t_layer, &x, GRAVITY, &mut tau);
    let planck = |t: f64| {
        let mut f = vec![0.0; ng];
        lw.planck_flux(t, &mut f);
        f
    };
    let b_half: Vec<Vec<f64>> = t_half.iter().map(|&t| planck(t)).collect();
    let b_layer: Vec<Vec<f64>> = t_layer.iter().map(|&t| planck(t)).collect();
    let b_s = planck(t_s);
    let quad = AngularQuadrature::default();
    let (mut up, mut dn, mut scratch) = (vec![0.0; nk + 1], vec![0.0; nk + 1], vec![0.0; nk + 1]);
    for gi in 0..ng {
        let t: Vec<f64> = (0..nk).map(|k| tau[k * ng + gi]).collect();
        let bh: Vec<f64> = b_half.iter().map(|f| f[gi] / pi).collect();
        let bl: Vec<f64> = b_layer.iter().map(|f| f[gi] / pi).collect();
        fluxes_no_scattering(
            &quad,
            &t,
            &bl,
            &bh,
            b_s[gi] / pi,
            site.emissivity,
            0.0,
            &mut up,
            &mut dn,
            &mut scratch,
        );
    }
    out[0] = up[0];
    out[1] = dn[0];
    out[4] = up[nk];
    out[5] = dn[nk];

    // Shortwave.
    let mu0 = site.sza.to_radians().cos();
    // The LBLRTM benchmark has no sunlight at the one site with the sun
    // within 3° of the horizon (site 45, 87.6°); it is treated as night
    // here too.
    if site.sza < 87.0 {
        let ng = sw.n_g();
        let total: f64 = sw.solar_irradiance.iter().sum();
        let (mut tau, mut ray) = (vec![0.0; nk], vec![0.0; nk]);
        let (mut s1, mut s2) = (vec![0.0; nk + 1], vec![0.0; nk + 1]);
        let mut layers = vec![LayerResponse::default(); nk];
        let (mut up, mut dn, mut direct) =
            (vec![0.0; nk + 1], vec![0.0; nk + 1], vec![0.0; nk + 1]);
        for gi in 0..ng {
            sw.optical_depths_at(gi, p, t_layer, &x, GRAVITY, &mut tau);
            sw.rayleigh_optical_depths_at(gi, p, GRAVITY, &mut ray);
            for k in 0..nk {
                let t = tau[k] + ray[k];
                let w = if t > 0.0 { ray[k] / t } else { 0.0 };
                layers[k] = layer_response(t, w, 0.0, mu0);
            }
            adding(
                &layers,
                site.tsi * sw.solar_irradiance[gi] / total * mu0,
                site.albedo,
                site.albedo,
                &mut up,
                &mut dn,
                &mut direct,
                &mut s1,
                &mut s2,
            );
        }
        out[2] = up[0];
        out[3] = dn[0];
        out[6] = up[nk];
        out[7] = dn[nk];
    }
    out
}

#[test]
fn rfmip_global_means_and_forcing_agree_with_lblrtm() {
    let inp = input();
    assert_eq!(inp.sites.len(), 100);
    assert_eq!(inp.expts.len(), N_EXPT);
    let reference = lblrtm();
    let (lw, sw) = (CkdModel::lw_climate(), CkdModel::sw_climate());
    let wsum: f64 = inp.sites.iter().map(|s| s.weight).sum();
    let ours: Vec<[f64; 8]> = (0..N_EXPT)
        .map(|e| {
            let mut m = [0.0; 8];
            for s in 0..inp.sites.len() {
                let f = fluxes(&inp, e, s, lw, sw);
                for i in 0..8 {
                    m[i] += f[i] * inp.sites[s].weight / wsum;
                }
            }
            m
        })
        .collect();
    let names = ["OLR", "TOA SW up", "sfc LW down", "sfc SW down"];
    let idx = [0, 2, 5, 7];
    println!(
        "expt   {:>22} {:>22} {:>22} {:>22}",
        names[0], names[1], names[2], names[3]
    );
    let mut worst_flux = [0.0f64; 4];
    let mut worst_forcing = [0.0f64; 4];
    for e in 0..N_EXPT {
        let mut line = format!("{e:>4}");
        for (j, &i) in idx.iter().enumerate() {
            let d = ours[e][i] - reference[e][i];
            let f = (ours[e][i] - ours[0][i]) - (reference[e][i] - reference[0][i]);
            worst_flux[j] = worst_flux[j].max(d.abs());
            worst_forcing[j] = worst_forcing[j].max(f.abs());
            line += &format!("  {:7.2} {:+6.2} {:+6.3}", ours[e][i], d, f);
        }
        println!("{line}");
    }
    println!("max |Δflux| {worst_flux:?}\nmax |Δforcing| {worst_forcing:?}");
    // The same solar input at the top.
    for e in 0..N_EXPT {
        assert!(
            (ours[e][3] - reference[e][3]).abs() < 0.01,
            "{e} {} {}",
            ours[e][3],
            reference[e][3]
        );
    }
    // Global means: OLR, reflected sunlight, surface longwave and
    // shortwave down (W m⁻²); forcing relative to present day.
    let flux_tol = [0.6, 0.05, 1.5, 0.6];
    let forcing_tol = [0.3, 0.03, 0.7, 0.2];
    for j in 0..4 {
        assert!(
            worst_flux[j] < flux_tol[j],
            "{}: {}",
            names[j],
            worst_flux[j]
        );
        assert!(
            worst_forcing[j] < forcing_tol[j],
            "{}: {}",
            names[j],
            worst_forcing[j]
        );
    }
}
