//! Surface energy balance of land and slab ocean. Model card:
//! `docs/models/surface-energy-balance.md` (tolerances pre-registered
//! there).

use std::f64::consts::PI;

use worldsim_constants::exact;
use worldsim_coupling::conduction::ConductionMaterial;
use worldsim_coupling::surface::{
    latent_heat_fusion_triple_point, seawater_water_activity, LandColumn, SlabOcean, SoilLayer,
    SurfaceForcing,
};
use worldsim_thermo::seawater::{temperature_from_conservative_si, CP0, STANDARD_PRESSURE};

const DAY: f64 = 86_400.0;
const OMEGA: f64 = 2.0 * PI / DAY;

fn fixture(kind: &str) -> Vec<Vec<f64>> {
    include_str!("data/surface_gsw.txt")
        .lines()
        .filter(|l| l.starts_with(kind))
        .map(|l| {
            l.split_whitespace()
                .skip(1)
                .map(|s| s.parse().unwrap())
                .collect()
        })
        .collect()
}

#[test]
fn water_activity_matches_gsw() {
    let mut worst = 0.0f64;
    for row in fixture("activity ") {
        let a = seawater_water_activity(row[0], row[1], STANDARD_PRESSURE);
        worst = worst.max(((a - row[2]) / row[2]).abs());
    }
    eprintln!("water activity worst relative error {worst:.1e}");
    assert!(worst < 1e-10);
    for row in fixture("t_from_ct ") {
        let t = temperature_from_conservative_si(row[0], row[1], STANDARD_PRESSURE).unwrap();
        assert!((t - row[2]).abs() < 1e-8, "{t} vs {}", row[2]);
    }
}

/// L_f at the triple point (IAPWS-95 liquid − IAPWS-06 ice) against the
/// ≈ 333.4 kJ/kg (±0.1) checked in the water thread's `ice-ih.md`.
#[test]
fn fusion_heat_at_triple_point() {
    let lf = latent_heat_fusion_triple_point();
    eprintln!("L_f = {lf} J/kg");
    assert!((lf - 333_400.0).abs() < 100.0);
}

/// A moist soil with κ = k/C = 0.8e-6 m² s⁻¹ (Bretherton, Atm S 547
/// lecture 10): k = 1 W m⁻¹ K⁻¹, C = 1.25 MJ m⁻³ K⁻¹.
fn moist_soil() -> ConductionMaterial {
    ConductionMaterial {
        conductivity: 1.0,
        density: 1250.0,
        specific_heat: 1000.0,
    }
}

/// Linear periodic problem with an exact solution: absorbed short-wave
/// F̄ + F₁ cos ωt, no long-wave (ε = 0), H = h (T_s − T_a), no
/// evaporation, on a semi-infinite homogeneous soil. Then
/// T_s = T_a + F̄/h + Re[Θ e^{iωt}], Θ = F₁/(h + k(1 + i)/D), D = √(2κ/ω),
/// and T(z) = T̄ + Re[Θ e^{−(1+i)z/D} e^{iωt}].
struct Periodic {
    f_mean: f64,
    f_amp: f64,
    h: f64,
    t_air: f64,
}

impl Periodic {
    fn mean(&self) -> f64 {
        self.t_air + self.f_mean / self.h
    }
    /// Complex amplitude (re, im) of the surface temperature for a
    /// surface admittance y = y_re + i y_im (W m⁻² K⁻¹).
    fn theta(&self, y_re: f64, y_im: f64) -> (f64, f64) {
        let (a, b) = (self.h + y_re, y_im);
        let d = a * a + b * b;
        (self.f_amp * a / d, -self.f_amp * b / d)
    }
    /// Mean absorbed short-wave over [t0, t1].
    fn shortwave(&self, t0: f64, t1: f64) -> f64 {
        self.f_mean + self.f_amp * ((OMEGA * t1).sin() - (OMEGA * t0).sin()) / (OMEGA * (t1 - t0))
    }
    fn forcing(&self, t0: f64, t1: f64, t_skin: f64) -> SurfaceForcing {
        SurfaceForcing {
            pressure: STANDARD_PRESSURE,
            shortwave_down: self.shortwave(t0, t1),
            longwave_down: 0.0,
            sensible: self.h * (t_skin - self.t_air),
            evaporation: 0.0,
            dsensible_dts: self.h,
            devaporation_dqs: 0.0,
            rain: 0.0,
            snow: 0.0,
            air_temperature: 288.15,
            wind_speed: 0.0,
        }
    }
}

const LAND: Periodic = Periodic {
    f_mean: 200.0,
    f_amp: 200.0,
    h: 20.0,
    t_air: 290.0,
};

/// Max error of the land skin temperature over the second day, as a
/// fraction of the analytic amplitude, and the worst per-step energy
/// residual (W m⁻²).
fn land_periodic(dt: f64, top_cells: usize) -> (f64, f64, f64) {
    let m = moist_soil();
    let kappa = m.diffusivity();
    let d = (2.0 * kappa / OMEGA).sqrt();
    let k = m.conductivity;
    let (re, im) = LAND.theta(k / d, k / d);
    let amp = re.hypot(im);
    let mean = LAND.mean();
    let exact_t = |z: f64, t: f64| {
        let decay = (-z / d).exp();
        mean + decay * (re * (OMEGA * t - z / d).cos() - im * (OMEGA * t - z / d).sin())
    };
    let layers = [
        SoilLayer {
            material: m,
            thickness: 0.5,
            cells: top_cells,
        },
        SoilLayer {
            material: m,
            thickness: 2.5,
            cells: top_cells / 2,
        },
    ];
    let mut land = LandColumn::new(&layers, |z| exact_t(z, 0.0), 0.0, 0.0, 0.0);
    let steps = (2.0 * DAY / dt).round() as usize;
    let mut worst = 0.0f64;
    let mut worst_residual = 0.0f64;
    let h0 = land.heat_content();
    let mut stored = 0.0;
    for n in 0..steps {
        let (t0, t1) = (n as f64 * dt, (n + 1) as f64 * dt);
        let f = LAND.forcing(t0, t1, land.t_skin());
        let x = land.step(dt, &f).unwrap();
        let residual = x.shortwave_absorbed - x.sensible - x.latent - x.storage;
        worst_residual = worst_residual.max(residual.abs());
        stored += x.storage * dt;
        if t1 > DAY {
            worst = worst.max((x.t_skin - exact_t(0.0, t1)).abs() / amp);
        }
    }
    let budget = (land.heat_content() - h0 - stored).abs() / h0;
    (worst, worst_residual, budget)
}

#[test]
fn land_skin_follows_the_analytic_periodic_balance() {
    // Pre-registered: error below ωΔt of the amplitude (twice backward
    // Euler's leading phase error ωΔt/2); first order in time; skin
    // balance closed to 1e-9 W m⁻²; soil budget to 1e-12.
    let mut errs = Vec::new();
    for dt in [1800.0, 900.0, 450.0] {
        let (e, r, b) = land_periodic(dt, 200);
        eprintln!(
            "dt {dt}: skin error {:.3}% of amplitude, residual {r:.1e} W/m2, budget {b:.1e}",
            100.0 * e
        );
        assert!(r < 1e-9 && b < 1e-12, "residual {r:e} budget {b:e}");
        assert!(e < OMEGA * dt, "error {e} at dt {dt}");
        errs.push(e);
    }
    for w in errs.windows(2) {
        let order = (w[0] / w[1]).log2();
        eprintln!("order {order:.3}");
        assert!((0.85..1.15).contains(&order), "order {order}");
    }
}

/// A realistic day on wet land: sinusoidal sun, long-wave from the sky,
/// sensible and latent fluxes from a fixed-coefficient bulk formula as a
/// stand-in for the atmosphere's. Checks the exact energy bookkeeping and
/// the consistency of the implicit correction.
#[test]
fn land_energy_and_water_bookkeeping_is_exact() {
    let m = moist_soil();
    let layers = [SoilLayer {
        material: m,
        thickness: 2.0,
        cells: 80,
    }];
    let mut land = LandColumn::new(&layers, |_| 288.0, 0.2, 0.95, 0.6);
    let rho_cu = 1.2 * 1.5e-3 * 5.0; // ρ C U, kg m⁻² s⁻¹
    let (t_air, q_air) = (287.0, 0.007);
    let dt = 600.0;
    let h0 = land.heat_content();
    let (mut stored, mut net_in) = (0.0, 0.0);
    for n in 0..(2.0 * DAY / dt) as usize {
        let t = (n as f64 + 0.5) * dt;
        let sw = (800.0 * (OMEGA * (t - DAY / 4.0)).sin()).max(0.0);
        let v = land.view(STANDARD_PRESSURE);
        let cp_air = 1005.0;
        let f = SurfaceForcing {
            pressure: STANDARD_PRESSURE,
            shortwave_down: sw,
            longwave_down: 330.0,
            sensible: rho_cu * cp_air * (v.t_skin - t_air),
            evaporation: rho_cu * (v.q_surface - q_air),
            dsensible_dts: rho_cu * cp_air,
            devaporation_dqs: rho_cu,
            rain: 0.0,
            snow: 0.0,
            air_temperature: 288.15,
            wind_speed: 0.0,
        };
        let x = land.step(dt, &f).unwrap();
        // The returned fluxes are the linearisation at the new skin state.
        let dts = x.t_skin - v.t_skin;
        assert!((x.correction[0] - f.dsensible_dts * dts).abs() < 1e-9);
        assert!((x.correction[1] - rho_cu * v.dqs_dts * dts).abs() < 1e-15);
        let sigma = exact::stefan_boltzmann();
        let lw_net = 330.0 - x.longwave_up;
        assert!((x.longwave_up - (0.95 * sigma * x.t_skin.powi(4) + 0.05 * 330.0)).abs() < 1e-9);
        let net = x.shortwave_absorbed + lw_net - x.sensible - x.latent;
        assert!(
            (net - x.storage).abs() < 1e-9,
            "skin residual {}",
            net - x.storage
        );
        stored += x.storage * dt;
        net_in += net * dt;
    }
    let change = land.heat_content() - h0;
    eprintln!(
        "soil heat change {change:.6e} J/m2, net surface input {net_in:.6e}, T_s {}",
        land.t_skin()
    );
    assert!((change - stored).abs() < 1e-12 * h0);
    assert!((change - net_in).abs() < 1e-9 * 1e7);
}

/// Annual cycle of a 50 m slab under linear periodic forcing: the in-situ
/// surface temperature is nearly affine in Θ (slope s = dT/dΘ), so
/// T_s ≈ T̄ + Re[F₁ e^{iωt}/(h + iω M c_p0/s)].
#[test]
fn slab_follows_the_analytic_annual_cycle() {
    let year = 365.0 * DAY;
    let omega = 2.0 * PI / year;
    let sa = 0.035;
    let (f_amp, h, t_air) = (100.0, 20.0, 293.15);
    let depth = 50.0;
    let t_of = |ct: f64| temperature_from_conservative_si(sa, ct, STANDARD_PRESSURE).unwrap();
    // Θ with T(Θ) = T_air (Newton; T − Θ is nearly constant).
    let theta_for = |target: f64| {
        let mut ct = target;
        for _ in 0..20 {
            ct -= t_of(ct) - target;
        }
        ct
    };
    let ct_mean = theta_for(t_air);
    let s = (t_of(ct_mean + 1e-3) - t_of(ct_mean - 1e-3)) / 2e-3;
    let mc = SlabOcean::new(depth, sa, ct_mean, 0.0, 0.0).mass() * CP0;
    // Θ̂ = F₁/(h + iωMc/s)
    let (a, b) = (h, omega * mc / s);
    let (re, im) = (f_amp * a / (a * a + b * b), -f_amp * b / (a * a + b * b));
    let amp = re.hypot(im);
    let exact_t = |t: f64| t_air + re * (omega * t).cos() - im * (omega * t).sin();
    let mut slab = SlabOcean::new(depth, sa, theta_for(exact_t(0.0)), 0.0, 0.0);
    let dt = DAY;
    let mut worst = 0.0f64;
    let h0 = slab.heat_content();
    let mut stored = 0.0;
    for n in 0..730 {
        let (t0, t1) = (n as f64 * dt, (n + 1) as f64 * dt);
        let ts = slab.surface_temperature().unwrap();
        let f = SurfaceForcing {
            pressure: STANDARD_PRESSURE,
            shortwave_down: f_amp * ((omega * t1).sin() - (omega * t0).sin()) / (omega * dt),
            longwave_down: 0.0,
            sensible: h * (ts - t_air),
            evaporation: 0.0,
            dsensible_dts: h,
            devaporation_dqs: 0.0,
            rain: 0.0,
            snow: 0.0,
            air_temperature: 288.15,
            wind_speed: 0.0,
        };
        // A negative "short-wave" stands for any net cooling here.
        let x = slab.step(dt, &f).unwrap();
        assert!((x.shortwave_absorbed - x.sensible - x.storage).abs() < 1e-9);
        stored += x.storage * dt;
        if t1 > year {
            worst = worst.max((x.t_skin - exact_t(t1)).abs() / amp);
        }
    }
    eprintln!(
        "slab amplitude {amp:.4} K, worst error {:.3}% of amplitude",
        100.0 * worst
    );
    // Pre-registered: below ωΔt of the amplitude (twice backward Euler's
    // leading phase error), as for the land column.
    assert!(worst < omega * dt);
    assert!((slab.heat_content() - h0 - stored).abs() < 1e-12 * h0);
}

/// Rain and evaporation change the slab's mass and salinity but not its
/// salt; the heat budget M c_p0 ΔΘ = Δt × net flux holds every step.
#[test]
fn slab_conserves_salt_and_closes_water_and_heat_budgets() {
    let mut slab = SlabOcean::new(30.0, 0.035, 300.0, 0.06, 0.97);
    let salt = slab.salt();
    let m0 = slab.mass();
    let rho_cu = 1.2 * 1.3e-3 * 8.0;
    let (t_air, q_air, rain) = (298.0, 0.016, 2e-4);
    let dt = 900.0;
    let mut water = 0.0;
    let mut heat = 0.0;
    let h0 = slab.heat_content();
    for n in 0..(5.0 * DAY / dt) as usize {
        let t = (n as f64 + 0.5) * dt;
        let v = slab.view(STANDARD_PRESSURE).unwrap();
        let f = SurfaceForcing {
            pressure: STANDARD_PRESSURE,
            shortwave_down: (1000.0 * (OMEGA * (t - DAY / 4.0)).sin()).max(0.0),
            longwave_down: 400.0,
            sensible: rho_cu * 1005.0 * (v.t_skin - t_air),
            evaporation: rho_cu * (v.q_surface - q_air),
            dsensible_dts: rho_cu * 1005.0,
            devaporation_dqs: rho_cu,
            rain,
            snow: 1e-5,
            air_temperature: t_air,
            wind_speed: 0.0,
        };
        let m_before = slab.mass();
        let ct_before = slab.conservative_temperature();
        let x = slab.step(dt, &f).unwrap();
        let net = x.shortwave_absorbed + f.longwave_down
            - x.longwave_up
            - x.sensible
            - x.latent
            - x.snowmelt;
        assert!(
            (net - x.storage).abs() < 1e-9,
            "slab residual {}",
            net - x.storage
        );
        assert!((x.snowmelt - latent_heat_fusion_triple_point() * f.snow).abs() < 1e-12);
        let fresh = rain + f.snow - x.evaporation;
        assert!((slab.mass() - m_before - dt * fresh).abs() < 1e-10);
        water += dt * fresh;
        // Fresh water arrives or leaves at the slab's own Θ.
        heat += x.storage * dt + CP0 * (ct_before - 273.15) * (slab.mass() - m_before);
    }
    eprintln!(
        "mass change {:.4} kg/m2, S_A {:.6} g/kg, SST {:.3} K",
        slab.mass() - m0,
        1e3 * slab.absolute_salinity(),
        slab.surface_temperature().unwrap()
    );
    assert_eq!(slab.salt(), salt);
    assert!((slab.mass() - m0 - water).abs() < 1e-9);
    let change = slab.heat_content() - h0;
    assert!(
        (change - heat).abs() < 1e-12 * h0,
        "heat {change} vs {heat}"
    );
}
