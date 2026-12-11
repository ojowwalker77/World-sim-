//! The column driver: energy closure of heating rates, analytic grey
//! columns, and the interface contract used by the atmosphere core.

mod common;
use common::e3;
use std::f64::consts::PI;
use worldsim_radiation::column::*;
use worldsim_radiation::longwave::AngularQuadrature;

const SIGMA: fn() -> f64 = worldsim_constants::exact::stefan_boltzmann;

struct Profile {
    p_half: Vec<f64>,
    t_layer: Vec<f64>,
    cp: Vec<f64>,
    q: Vec<f64>,
}

/// A 30-layer column on uneven pressure levels with a tropospheric lapse
/// rate and a stratosphere, cp varying with moisture.
fn profile() -> Profile {
    let nk = 30;
    let p_half: Vec<f64> = (0..=nk)
        .map(|i| 101_325.0 * (i as f64 / nk as f64).powf(1.7))
        .collect();
    let t_layer: Vec<f64> = (0..nk)
        .map(|k| {
            let p = 0.5 * (p_half[k] + p_half[k + 1]);
            (288.0 * (p / 101_325.0).powf(0.19)).max(215.0)
        })
        .collect();
    let q: Vec<f64> = (0..nk)
        .map(|k| 0.015 * (k as f64 / nk as f64).powi(3))
        .collect();
    // c_p of moist air: (1 − q) c_pd + q c_pv (any per-layer values will do here).
    let cp = q.iter().map(|q| (1.0 - q) * 1004.7 + q * 1860.0).collect();
    Profile {
        p_half,
        t_layer,
        cp,
        q,
    }
}

fn column<'a>(p: &'a Profile, mu0: f64) -> Column<'a> {
    Column {
        p_half: &p.p_half,
        t_layer: &p.t_layer,
        t_half: None,
        t_surface: 290.0,
        cp: &p.cp,
        gravity: 9.80665,
        q_vapour: &p.q,
        gases: Gases::default(),
        surface: Surface {
            albedo_direct: 0.12,
            albedo_diffuse: 0.08,
            emissivity: 0.97,
        },
        cos_zenith: mu0,
        toa_solar_flux: 1361.0,
    }
}

/// Σ c_p,k (∂T/∂t)_k Δp_k / g equals the net flux into the column,
/// F_net(surface) − F_net(top), to rounding, for shortwave and longwave.
#[test]
fn heating_rates_close_the_column_energy_budget() {
    let p = profile();
    let col = column(&p, 0.6);
    let nk = p.t_layer.len();
    let rad = ColumnRadiation::new(
        GreyLongwave {
            mass_absorption: 1e-4,
        },
        GreyShortwave {
            mass_extinction: 2e-5,
            ssa: 0.8,
            asymmetry: 0.7,
        },
    );
    let mut ws = Workspace::new(nk);
    let mut out = ColumnOutput::new(nk);
    rad.compute(&col, &mut ws, &mut out);
    let budget = |dtdt: &[f64], up: &[f64], dn: &[f64]| {
        let heat: f64 = (0..nk)
            .map(|k| p.cp[k] * dtdt[k] * (p.p_half[k + 1] - p.p_half[k]) / col.gravity)
            .sum();
        let net_in = (up[nk] - dn[nk]) - (up[0] - dn[0]);
        (heat, net_in)
    };
    let (h, f) = budget(&out.dtdt_sw, &out.sw_up, &out.sw_down);
    assert!((h - f).abs() < 1e-12 * 1361.0, "SW {h} vs {f}");
    assert!(h > 0.0, "absorbing air warms in sunlight");
    let (h, f) = budget(&out.dtdt_lw, &out.lw_up, &out.lw_down);
    assert!((h - f).abs() < 1e-12 * 400.0, "LW {h} vs {f}");
    assert!(h < 0.0, "the atmosphere cools to space");
    // Surface terms.
    assert!((out.surface_sw_absorbed - (out.sw_down[nk] - out.sw_up[nk])).abs() < 1e-12);
    assert!((out.surface_lw_down - out.lw_down[nk]).abs() < 1e-12);
    // Top-of-atmosphere balance: incoming = reflected + absorbed (air + surface).
    let absorbed_air: f64 = (0..nk)
        .map(|k| p.cp[k] * out.dtdt_sw[k] * (p.p_half[k + 1] - p.p_half[k]) / col.gravity)
        .sum();
    assert!((1361.0 * 0.6 - out.sw_up[0] - absorbed_air - out.surface_sw_absorbed).abs() < 1e-9);
}

/// Grey isothermal atmosphere over a black surface at the same temperature:
/// F↑ = σT⁴ everywhere and F↓(τ) = σT⁴ (1 − 2E₃(τ)), so layer k heats at
/// (g/c_p) 2σT⁴ [E₃(τ_k+1) − E₃(τ_k)] / Δp (Goody & Yung 1989, §2.4). With
/// 32 angles the angular error is below 5·10⁻⁷ σT⁴.
#[test]
fn grey_isothermal_column_matches_exponential_integrals() {
    let mut p = profile();
    let t = 250.0;
    p.t_layer.iter_mut().for_each(|x| *x = t);
    let nk = p.t_layer.len();
    let mut col = column(&p, 0.0);
    col.t_surface = t;
    col.surface.emissivity = 1.0;
    let kappa = 5e-5; // total τ ≈ 0.52
    let mut rad = ColumnRadiation::new(
        GreyLongwave {
            mass_absorption: kappa,
        },
        GreyShortwave {
            mass_extinction: 0.0,
            ssa: 0.0,
            asymmetry: 0.0,
        },
    );
    rad.quadrature = AngularQuadrature::gauss(32);
    let mut ws = Workspace::new(nk);
    let mut out = ColumnOutput::new(nk);
    rad.compute(&col, &mut ws, &mut out);
    let s = SIGMA() * t.powi(4);
    for k in 0..=nk {
        let tau = kappa * p.p_half[k] / col.gravity;
        assert!((out.lw_up[k] - s).abs() < 1e-10 * s);
        assert!(
            (out.lw_down[k] - s * (1.0 - 2.0 * e3(tau))).abs() < 5e-7 * s,
            "level {k}"
        );
    }
    for k in 0..nk {
        let (ta, tb) = (
            kappa * p.p_half[k] / col.gravity,
            kappa * p.p_half[k + 1] / col.gravity,
        );
        let exact =
            col.gravity / p.cp[k] * 2.0 * s * (e3(tb) - e3(ta)) / (p.p_half[k + 1] - p.p_half[k]);
        // The heating error is the flux-difference error over the layer mass.
        let tol = col.gravity / p.cp[k] * 2.0 * 5e-7 * s / (p.p_half[k + 1] - p.p_half[k]);
        assert!(
            (out.dtdt_lw[k] - exact).abs() < tol,
            "layer {k}: {} vs {exact}",
            out.dtdt_lw[k]
        );
        assert!(out.dtdt_sw[k] == 0.0, "no sun");
    }
}

/// A purely absorbing grey shortwave atmosphere over a black surface: the
/// beam decays as e^{−τ/μ₀} and layer k absorbs S μ₀ (e^{−τ_k/μ₀} − e^{−τ_k+1/μ₀}).
#[test]
fn absorbing_shortwave_column_is_beer_lambert() {
    let p = profile();
    let nk = p.t_layer.len();
    let mut col = column(&p, 0.35);
    col.surface.albedo_direct = 0.0;
    col.surface.albedo_diffuse = 0.0;
    let kappa = 3e-5;
    let rad = ColumnRadiation::new(
        GreyLongwave {
            mass_absorption: 0.0,
        },
        GreyShortwave {
            mass_extinction: kappa,
            ssa: 0.0,
            asymmetry: 0.0,
        },
    );
    let mut ws = Workspace::new(nk);
    let mut out = ColumnOutput::new(nk);
    rad.compute(&col, &mut ws, &mut out);
    let s0 = 1361.0 * 0.35;
    for k in 0..nk {
        let (ta, tb) = (
            kappa * p.p_half[k] / col.gravity,
            kappa * p.p_half[k + 1] / col.gravity,
        );
        let absorbed = s0 * ((-ta / 0.35).exp() - (-tb / 0.35).exp());
        let exact = col.gravity / p.cp[k] * absorbed / (p.p_half[k + 1] - p.p_half[k]);
        assert!((out.dtdt_sw[k] - exact).abs() < 1e-12 * exact.abs().max(1e-6));
    }
    assert!(out.sw_up.iter().all(|u| *u == 0.0));
}

/// Night: no shortwave fluxes or heating.
#[test]
fn no_sun_no_shortwave() {
    let p = profile();
    let nk = p.t_layer.len();
    let col = column(&p, -0.2);
    let rad = ColumnRadiation::new(
        GreyLongwave {
            mass_absorption: 1e-4,
        },
        GreyShortwave {
            mass_extinction: 1e-5,
            ssa: 0.5,
            asymmetry: 0.0,
        },
    );
    let mut ws = Workspace::new(nk);
    let mut out = ColumnOutput::new(nk);
    rad.compute(&col, &mut ws, &mut out);
    assert!(out.dtdt_sw.iter().all(|x| *x == 0.0));
    assert!(out.sw_down.iter().all(|x| *x == 0.0));
}

/// Half-level temperatures: a profile linear in ln p is reproduced exactly
/// at interior half levels, the bottom half level is the surface.
#[test]
fn half_level_temperatures_interpolate_in_log_pressure() {
    let p = profile();
    let nk = p.t_layer.len();
    let t_of = |pr: f64| 200.0 + 10.0 * pr.ln();
    let t_layer: Vec<f64> = (0..nk)
        .map(|k| t_of(0.5 * (p.p_half[k] + p.p_half[k + 1])))
        .collect();
    let prof = Profile {
        p_half: p.p_half.clone(),
        t_layer,
        cp: p.cp.clone(),
        q: p.q.clone(),
    };
    let col = column(&prof, 0.5);
    let mut th = vec![0.0; nk + 1];
    resolve_half_temperatures(&col, &mut th);
    for k in 1..nk {
        assert!((th[k] - t_of(p.p_half[k])).abs() < 1e-10, "{k}");
    }
    assert_eq!(th[nk], col.t_surface);
    assert_eq!(th[0], prof.t_layer[0]);
}

/// The driver can be shared across threads (rayon over columns).
#[test]
fn driver_is_send_and_sync() {
    fn assert_send_sync<T: Send + Sync>() {}
    assert_send_sync::<ColumnRadiation<GreyLongwave, GreyShortwave>>();
    assert_send_sync::<Workspace>();
    assert_send_sync::<ColumnOutput>();
    let _ = PI;
}

/// Long run: a grey column and a surface slab relax to radiative
/// equilibrium. Every step the column-plus-surface energy changes by exactly
/// the net top-of-atmosphere flux times the step (forward Euler with the
/// driver's fluxes), so the cumulative budget closes to rounding over 4000
/// days (32 000 steps); at the end outgoing longwave balances absorbed sunlight.
#[test]
fn long_run_relaxation_conserves_energy_and_balances_at_top() {
    let mut p = profile();
    let nk = p.t_layer.len();
    p.t_layer.iter_mut().for_each(|t| *t = 200.0);
    let rad = ColumnRadiation::new(
        GreyLongwave {
            mass_absorption: 1e-4,
        },
        GreyShortwave {
            mass_extinction: 2e-6,
            ssa: 0.3,
            asymmetry: 0.5,
        },
    );
    let mut ws = Workspace::new(nk);
    let mut out = ColumnOutput::new(nk);
    let c_surface = 4.0e6; // J m⁻² K⁻¹: about 1 m of water
    let dt = 3.0 * 3600.0;
    let mut ts = 200.0;
    let energy = |t: &[f64], ts: f64| -> f64 {
        (0..nk)
            .map(|k| p.cp[k] * t[k] * (p.p_half[k + 1] - p.p_half[k]) / 9.80665)
            .sum::<f64>()
            + c_surface * ts
    };
    let mut t = p.t_layer.clone();
    let e0 = energy(&t, ts);
    let mut inflow = 0.0;
    let mut samples = Vec::new();
    let steps = 4000 * 8;
    for step in 0..steps {
        let col = Column {
            p_half: &p.p_half,
            t_layer: &t,
            t_half: None,
            t_surface: ts,
            cp: &p.cp,
            gravity: 9.80665,
            q_vapour: &p.q,
            gases: Gases::default(),
            surface: Surface {
                albedo_direct: 0.1,
                albedo_diffuse: 0.1,
                emissivity: 1.0,
            },
            cos_zenith: 0.5,
            toa_solar_flux: 1361.0 / 2.0, // mean flux on a horizontal plane = 340 W m⁻²
        };
        rad.compute(&col, &mut ws, &mut out);
        let net_top = (out.sw_up[0] - out.sw_down[0]) + (out.lw_up[0] - out.lw_down[0]);
        let net_sfc = (out.sw_up[nk] - out.sw_down[nk]) + (out.lw_up[nk] - out.lw_down[nk]);
        for k in 0..nk {
            t[k] += dt * (out.dtdt_sw[k] + out.dtdt_lw[k]);
        }
        ts -= dt * net_sfc / c_surface;
        inflow -= dt * net_top;
        if step % 1000 == 0 {
            samples.push(energy(&t, ts) - e0 - inflow);
        }
    }
    let scale = e0.abs();
    let worst = samples.iter().fold(0.0f64, |m, x| m.max(x.abs()));
    // Rounding accumulates at most ~ε·E per step.
    assert!(
        worst < steps as f64 * f64::EPSILON * scale,
        "energy budget residual {worst} J m⁻² of {scale}"
    );
    rad.compute(
        &Column {
            p_half: &p.p_half,
            t_layer: &t,
            t_half: None,
            t_surface: ts,
            cp: &p.cp,
            gravity: 9.80665,
            q_vapour: &p.q,
            gases: Gases::default(),
            surface: Surface {
                albedo_direct: 0.1,
                albedo_diffuse: 0.1,
                emissivity: 1.0,
            },
            cos_zenith: 0.5,
            toa_solar_flux: 1361.0 / 2.0,
        },
        &mut ws,
        &mut out,
    );
    let absorbed = out.sw_down[0] - out.sw_up[0];
    let olr = out.lw_up[0];
    assert!(
        (olr - absorbed).abs() < 1e-6 * absorbed,
        "OLR {olr} vs absorbed {absorbed}"
    );
    // Greenhouse effect of the grey absorber: the surface is warmer than the
    // effective emission temperature (OLR/σ)^{1/4}.
    assert!(ts > (olr / SIGMA()).powf(0.25) + 10.0);
}
