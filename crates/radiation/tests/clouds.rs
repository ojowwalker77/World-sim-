//! Clouds through the column interface (`ColumnRadiation::compute_all_sky`)
//! with the ecCKD gas optics and ecRad's general cloud optics: the
//! cloudless limit, the black-body limit of a thick cloud, and the sign
//! and size of known cloud effects.

use worldsim_radiation::afgl;
use worldsim_radiation::ckd_model::{molar_mass_h2o, CkdLongwave, CkdShortwave, MOLAR_MASS_AIR};
use worldsim_radiation::ckdmip::Profile;
use worldsim_radiation::column::{
    Clouds, Column, ColumnOutput, ColumnRadiation, Gases, Surface, Workspace,
};

struct Setup {
    p: Profile,
    q: Vec<f64>,
    o3: Vec<f64>,
    cp: Vec<f64>,
}

fn setup() -> Setup {
    let p = afgl::atmosphere("us_standard_1976").unwrap().profile();
    let nk = p.layers();
    let q = p
        .mole_fraction
        .iter()
        .map(|f| f[0] * molar_mass_h2o() / MOLAR_MASS_AIR)
        .collect();
    let o3 = p.mole_fraction.iter().map(|f| f[1]).collect();
    Setup {
        p,
        q,
        o3,
        cp: vec![1004.0; nk],
    }
}

fn column<'a>(s: &'a Setup, mu0: f64) -> Column<'a> {
    let nk = s.p.layers();
    Column {
        p_half: &s.p.p_half,
        t_layer: &s.p.t_layer,
        t_half: Some(&s.p.t_half),
        t_surface: s.p.t_half[nk],
        cp: &s.cp,
        gravity: 9.80665,
        q_vapour: &s.q,
        gases: Gases {
            co2: 415e-6,
            ch4: 1.921e-6,
            n2o: 332e-9,
            o3: &s.o3,
        },
        surface: Surface {
            albedo_direct: 0.15,
            albedo_diffuse: 0.15,
            emissivity: 1.0,
        },
        cos_zenith: mu0,
        toa_solar_flux: 1361.0,
    }
}

struct Cloud {
    fraction: Vec<f64>,
    lwp: Vec<f64>,
    iwp: Vec<f64>,
    rel: Vec<f64>,
    rei: Vec<f64>,
}

impl Cloud {
    fn clear(nk: usize) -> Self {
        Cloud {
            fraction: vec![0.0; nk],
            lwp: vec![0.0; nk],
            iwp: vec![0.0; nk],
            rel: vec![10e-6; nk],
            rei: vec![40e-6; nk],
        }
    }
    fn clouds(&self, fsd: f64, decorrelation_length: f64) -> Clouds<'_> {
        Clouds {
            fraction: &self.fraction,
            liquid_water_path: &self.lwp,
            ice_water_path: &self.iwp,
            liquid_effective_radius: &self.rel,
            ice_effective_radius: &self.rei,
            fractional_std: fsd,
            decorrelation_length,
        }
    }
}

/// Index of the layer whose midpoint pressure is nearest `p` (Pa).
fn layer_at(s: &Setup, p: f64) -> usize {
    (0..s.p.layers())
        .min_by(|&a, &b| {
            (s.p.p_layer[a] - p)
                .abs()
                .partial_cmp(&(s.p.p_layer[b] - p).abs())
                .unwrap()
        })
        .unwrap()
}

fn run(s: &Setup, cloud: &Cloud, mu0: f64, fsd: f64, l: f64) -> ColumnOutput {
    let nk = s.p.layers();
    let rad = ColumnRadiation::new(CkdLongwave::default(), CkdShortwave::default());
    let mut ws = Workspace::new(nk);
    let mut out = ColumnOutput::new(nk);
    rad.compute_all_sky(&column(s, mu0), &cloud.clouds(fsd, l), &mut ws, &mut out);
    out
}

/// Without clouds the all-sky path gives the shortwave fluxes of the
/// ordinary column calculation exactly (the same two-stream equations), and
/// its longwave fluxes to within the difference of the two longwave
/// schemes: ecRad's diffusivity 1.66 with a source linear in optical depth
/// against the driver's angular quadrature with the layer-temperature
/// source (a few tenths of a W m⁻² on the US standard atmosphere).
#[test]
fn cloudless_all_sky_equals_clear_sky() {
    let s = setup();
    let nk = s.p.layers();
    let rad = ColumnRadiation::new(CkdLongwave::default(), CkdShortwave::default());
    let mut ws = Workspace::new(nk);
    let mut clear = ColumnOutput::new(nk);
    rad.compute(&column(&s, 0.5), &mut ws, &mut clear);
    let all = run(&s, &Cloud::clear(nk), 0.5, 1.0, 2000.0);
    let mut worst = [0.0f64; 4];
    for k in 0..=nk {
        worst[0] = worst[0].max((all.sw_up[k] - clear.sw_up[k]).abs());
        worst[1] = worst[1].max((all.sw_down[k] - clear.sw_down[k]).abs());
        worst[2] = worst[2].max((all.lw_up[k] - clear.lw_up[k]).abs());
        worst[3] = worst[3].max((all.lw_down[k] - clear.lw_down[k]).abs());
    }
    println!("max |all-sky − clear| sw up/dn lw up/dn: {worst:?}");
    assert!(worst[0] < 1e-6 && worst[1] < 1e-6, "{worst:?}");
    assert!(worst[2] < 1.0 && worst[3] < 1.5, "{worst:?}");
}

/// An optically thick overcast liquid layer radiates as a black body: the
/// downward longwave flux at its base is σT⁴ of the base temperature, and
/// the upward flux at its top σT⁴ of the top temperature (to the few per
/// cent by which the gas above and below adds or removes radiation and the
/// Planck source varies across the layer).
#[test]
fn thick_cloud_is_a_black_body() {
    let s = setup();
    let nk = s.p.layers();
    let k = layer_at(&s, 80_000.0);
    let mut c = Cloud::clear(nk);
    c.fraction[k] = 1.0;
    c.lwp[k] = 0.5;
    let out = run(&s, &c, 0.5, 1.0, 2000.0);
    let sigma = worldsim_constants::exact::stefan_boltzmann();
    let base = sigma * s.p.t_half[k + 1].powi(4);
    let top = sigma * s.p.t_half[k].powi(4);
    println!(
        "base dn {} σT⁴ {base}; top up {} σT⁴ {top}",
        out.lw_down[k + 1],
        out.lw_up[k]
    );
    assert!((out.lw_down[k + 1] / base - 1.0).abs() < 0.03);
    assert!((out.lw_up[k] / top - 1.0).abs() < 0.03);
}

/// Known signs and sizes: a low overcast stratocumulus (LWP 100 g m⁻²,
/// r_e 10 µm) brightens the planet strongly and changes the OLR little; a
/// high ice cloud lowers the OLR by tens of W m⁻²; both raise the
/// downward longwave flux at the surface.
#[test]
fn cloud_radiative_effects_have_the_known_signs() {
    let s = setup();
    let nk = s.p.layers();
    let clear = run(&s, &Cloud::clear(nk), 0.5, 1.0, 2000.0);

    let mut sc = Cloud::clear(nk);
    let k = layer_at(&s, 90_000.0);
    sc.fraction[k] = 1.0;
    sc.lwp[k] = 0.1;
    let low = run(&s, &sc, 0.5, 1.0, 2000.0);
    let sw_cre = clear.sw_up[0] - low.sw_up[0];
    let lw_cre = clear.lw_up[0] - low.lw_up[0];
    let sfc_lw = low.lw_down[nk] - clear.lw_down[nk];
    println!("stratocumulus: SW CRE {sw_cre}, LW CRE {lw_cre}, sfc LW {sfc_lw}");
    assert!(sw_cre < -150.0, "{sw_cre}");
    assert!(lw_cre > 0.0 && lw_cre < 30.0, "{lw_cre}");
    assert!(sfc_lw > 20.0, "{sfc_lw}");
    assert!(low.sw_down[nk] < 0.6 * clear.sw_down[nk]);

    let mut ci = Cloud::clear(nk);
    let k = layer_at(&s, 25_000.0);
    ci.fraction[k] = 1.0;
    ci.iwp[k] = 0.02;
    let high = run(&s, &ci, 0.5, 1.0, 2000.0);
    let lw_cre = clear.lw_up[0] - high.lw_up[0];
    let sw_cre = clear.sw_up[0] - high.sw_up[0];
    println!("cirrus: SW CRE {sw_cre}, LW CRE {lw_cre}");
    assert!(lw_cre > 30.0, "{lw_cre}");
    assert!(sw_cre < 0.0, "{sw_cre}");
    assert!(high.lw_down[nk] > clear.lw_down[nk]);
}

/// Two adjacent cloud layers of fraction 0.5: maximum overlap (very long
/// decorrelation length) gives a cloud cover of 0.5, random overlap
/// (very short) 0.75 (layers separated by clear sky overlap randomly in
/// either case, the exponential–random rule), so random overlap reflects more sunlight and
/// traps more longwave. Cloud inhomogeneity (larger FSD) makes the same
/// mean water path less reflective (the plane-parallel albedo bias).
#[test]
fn overlap_and_inhomogeneity_act_in_the_known_direction() {
    let s = setup();
    let nk = s.p.layers();
    let mut c = Cloud::clear(nk);
    let k0 = layer_at(&s, 80_000.0);
    for k in [k0, k0 + 1] {
        c.fraction[k] = 0.5;
        c.lwp[k] = 0.05;
    }
    let max = run(&s, &c, 0.5, 1.0, 1e9);
    let ran = run(&s, &c, 0.5, 1.0, 1e-3);
    println!(
        "TOA up SW max {} random {}; OLR max {} random {}",
        max.sw_up[0], ran.sw_up[0], max.lw_up[0], ran.lw_up[0]
    );
    assert!(ran.sw_up[0] > max.sw_up[0] + 10.0);
    assert!(ran.lw_up[0] < max.lw_up[0]);

    let smooth = run(&s, &c, 0.5, 0.1, 2000.0);
    let lumpy = run(&s, &c, 0.5, 1.5, 2000.0);
    println!(
        "TOA up SW fsd 0.1 {} fsd 1.5 {}",
        smooth.sw_up[0], lumpy.sw_up[0]
    );
    assert!(lumpy.sw_up[0] < smooth.sw_up[0]);
}

/// The heating rates close the energy budget: the column-integrated
/// heating equals the net flux into the column at the top minus that
/// leaving at the surface, and nothing is lost at night in the shortwave.
#[test]
fn heating_closes_the_budget_and_night_has_no_sunlight() {
    let s = setup();
    let nk = s.p.layers();
    let mut c = Cloud::clear(nk);
    let k = layer_at(&s, 70_000.0);
    c.fraction[k] = 0.6;
    c.lwp[k] = 0.08;
    c.iwp[k] = 0.01;
    let out = run(&s, &c, 0.4, 1.0, 2000.0);
    let g = 9.80665;
    let (mut sw, mut lw) = (0.0, 0.0);
    for k in 0..nk {
        let m = (s.p.p_half[k + 1] - s.p.p_half[k]) / g;
        sw += out.dtdt_sw[k] * s.cp[k] * m;
        lw += out.dtdt_lw[k] * s.cp[k] * m;
    }
    let sw_in = (out.sw_down[0] - out.sw_up[0]) - (out.sw_down[nk] - out.sw_up[nk]);
    let lw_in = (out.lw_down[0] - out.lw_up[0]) - (out.lw_down[nk] - out.lw_up[nk]);
    assert!((sw - sw_in).abs() < 1e-9 * sw_in.abs().max(1.0));
    assert!((lw - lw_in).abs() < 1e-9 * lw_in.abs().max(1.0));
    let night = run(&s, &c, 0.0, 1.0, 2000.0);
    assert!(night.sw_down.iter().chain(&night.sw_up).all(|&f| f == 0.0));
}

/// Effective radii diagnosed from the column (Martin 1994, Sun 2001) are
/// those of the point formulas at the layer's in-cloud water content, and
/// drive the same all-sky calculation.
#[test]
fn diagnosed_effective_radii() {
    use worldsim_radiation::effective_radius::{self, DropletSource};
    let s = setup();
    let nk = s.p.layers();
    let mut c = Cloud::clear(nk);
    let kl = layer_at(&s, 85_000.0);
    let ki = layer_at(&s, 30_000.0);
    c.fraction[kl] = 0.8;
    c.lwp[kl] = 0.08;
    c.fraction[ki] = 0.5;
    c.iwp[ki] = 0.01;
    let col = column(&s, 0.5);
    let src = DropletSource {
        land_fraction: 0.0,
        ccn: None,
    };
    let (rl, ri) = effective_radius::diagnose(&col, &c.fraction, &c.lwp, &c.iwp, &src, 0.5);
    let r_d = worldsim_constants::si::K * worldsim_constants::si::N_A
        / worldsim_radiation::rayleigh::dry_air_molar_mass(415e-6);
    let content = |k: usize, w: f64| {
        let dp = s.p.p_half[k + 1] - s.p.p_half[k];
        let p = 0.5 * (s.p.p_half[k] + s.p.p_half[k + 1]);
        w * 9.80665 / dp * p / (r_d * s.p.t_layer[k]) / c.fraction[k]
    };
    let want_l = effective_radius::liquid(content(kl, 0.08), 0.0, &src);
    let want_i = effective_radius::ice(content(ki, 0.01), s.p.t_layer[ki], 0.5);
    println!("re liquid {want_l}, ice {want_i}");
    assert!((rl[kl] - want_l).abs() < 1e-18 && (ri[ki] - want_i).abs() < 1e-18);
    assert!(want_l > 5e-6 && want_l < 20e-6);
    assert!(want_i > 10e-6 && want_i < 100e-6);
    c.rel = rl;
    c.rei = ri;
    let out = run(&s, &c, 0.5, 1.0, 2000.0);
    assert!(out.sw_up[0].is_finite() && out.lw_up[0].is_finite());
}

/// Aerosols through the column interface: without clouds or aerosols the
/// Tripleclouds path equals the cloudless all-sky one; a heavy dust
/// layer (1 g m⁻² of the two finer IFS dust bins, a dust-storm load)
/// dims the surface sunlight, heats the layer and adds downward longwave.
#[test]
fn aerosols_through_the_column() {
    use worldsim_radiation::column::Aerosols;
    let s = setup();
    let nk = s.p.layers();
    let rad = ColumnRadiation::new(CkdLongwave::default(), CkdShortwave::default());
    let mut ws = Workspace::new(nk);
    let col = column(&s, 0.5);
    let mut bare = ColumnOutput::new(nk);
    rad.compute_tripleclouds(&col, None, None, &mut ws, &mut bare);
    let clear = run(&s, &Cloud::clear(nk), 0.5, 1.0, 2000.0);
    for k in 0..=nk {
        assert!((bare.sw_down[k] - clear.sw_down[k]).abs() < 1e-9);
        assert!((bare.lw_up[k] - clear.lw_up[k]).abs() < 1e-9);
    }
    // 0.5 g m⁻² each of dust bins 1 and 2, spread over 800–600 hPa.
    let mut mmr = vec![vec![0.0; nk]; 13];
    let layers: Vec<usize> = (0..nk)
        .filter(|&k| s.p.p_layer[k] > 60_000.0 && s.p.p_layer[k] < 80_000.0)
        .collect();
    let air: f64 = layers
        .iter()
        .map(|&k| (s.p.p_half[k + 1] - s.p.p_half[k]) / 9.80665)
        .sum();
    for &k in &layers {
        mmr[3][k] = 0.5e-3 / air;
        mmr[4][k] = 0.5e-3 / air;
    }
    let mut dusty = ColumnOutput::new(nk);
    let aer = Aerosols {
        mass_mixing_ratio: &mmr,
    };
    rad.compute_tripleclouds(&col, None, Some(&aer), &mut ws, &mut dusty);
    let dimming = bare.sw_down[nk] - dusty.sw_down[nk];
    let k = layers[layers.len() / 2];
    println!(
        "dust: surface SW −{dimming:.1} W m⁻², heating {:.3} → {:.3} K/day",
        bare.dtdt_sw[k] * 86400.0,
        dusty.dtdt_sw[k] * 86400.0
    );
    assert!(dimming > 10.0);
    assert!(dusty.dtdt_sw[k] > bare.dtdt_sw[k]);
    assert!(dusty.lw_down[nk] > bare.lw_down[nk]);
}
