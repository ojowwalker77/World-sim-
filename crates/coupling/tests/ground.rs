//! Frozen ground. Model card: `docs/models/frozen-ground.md` (tolerances
//! registered there).

use worldsim_coupling::analytic::{NeumannMelting, NeumannPhase};
use worldsim_coupling::ground::{Ground, GroundLayer, HeatTop};
use worldsim_coupling::soil::{SoilTexture, SoilThermal};
use worldsim_coupling::soil_water::{
    BottomBoundary, FaceMean, Retention, SoilWaterColumn, SurfaceMean, TopBoundary,
};
use worldsim_thermo::seawater::{gibbs_si, STANDARD_PRESSURE as P0};

const NO_WATER: TopBoundary = TopBoundary::Supply {
    rate: 0.0,
    dry_head: -1000.0,
};

fn matrix() -> SoilThermal {
    SoilThermal {
        porosity: 0.4,
        solid_conductivity: 3.0,
        dry_conductivity: 0.25,
        solid_heat_capacity: 2.0e6,
        dry_density: 1590.0,
    }
}

/// A soil whose pores all freeze within ~10⁻³ K (Gardner, α = 100 m⁻¹).
const SHARP: Retention = Retention::Gardner {
    theta_r: 0.0,
    theta_s: 0.4,
    alpha: 100.0,
    k_sat: 1e-6,
};

#[test]
fn thaw_front_follows_neumann_solution() {
    let tm = Ground::melting_temperature().unwrap();
    let (tw, ti) = (tm + 5.0, tm - 5.0);
    let layer = GroundLayer {
        thickness: 4.0,
        cells: 800,
        retention: SHARP,
        thermal: matrix(),
    };
    let mut g = Ground::new(&[layer], |_| 0.0, |_| ti).unwrap();
    let (liq, ice) = g.phases().unwrap();
    assert!(liq[0] < 1e-30 && (ice[0] - 0.4).abs() < 1e-15);
    let dt = 600.0;
    let days = 10.0;
    for _ in 0..(days * 86400.0 / dt) as usize {
        g.step(
            dt,
            HeatTop::Temperature(tw),
            0.0,
            NO_WATER,
            tw,
            BottomBoundary::NoFlow,
            &[],
        )
        .unwrap();
    }
    let (liq, _) = g.phases().unwrap();
    let dz = 4.0 / 800.0;
    let front: f64 = liq.iter().map(|l| l * dz / 0.4).sum();

    // Neumann with the soil's thawed and frozen properties at the middle of
    // each phase's temperature range.
    let rho = Ground::water_density().unwrap();
    let lat = Ground::latent_heat().unwrap();
    let m = matrix();
    let (t_thaw, t_frozen) = (tm + 2.5, tm - 2.5);
    let cw = -t_thaw * gibbs_si(0.0, t_thaw, P0).g_tt;
    let ci = {
        let h = |t: f64| {
            worldsim_thermo::ice::ice_ih(
                worldsim_units::si::f64::ThermodynamicTemperature::new::<
                    worldsim_units::si::thermodynamic_temperature::kelvin,
                >(t),
                worldsim_units::si::f64::Pressure::new::<worldsim_units::si::pressure::pascal>(P0),
            )
            .unwrap()
            .isobaric_heat_capacity()
            .get::<worldsim_units::si::specific_heat_capacity::joule_per_kilogram_kelvin>()
        };
        h(t_frozen)
    };
    let ice_density = 1.0
        / worldsim_thermo::ice::ice_ih(
            worldsim_units::si::f64::ThermodynamicTemperature::new::<
                worldsim_units::si::thermodynamic_temperature::kelvin,
            >(t_frozen),
            worldsim_units::si::f64::Pressure::new::<worldsim_units::si::pressure::pascal>(P0),
        )
        .unwrap()
        .specific_volume()
        .get::<worldsim_units::si::specific_volume::cubic_meter_per_kilogram>();
    let thawed = NeumannPhase {
        k: m.conductivity(0.4, 0.0, t_thaw),
        c: m.solid_heat_capacity * 0.6 + rho * 0.4 * cw,
    };
    let frozen = NeumannPhase {
        k: m.conductivity(0.0, 0.4 * rho / ice_density, t_frozen),
        c: m.solid_heat_capacity * 0.6 + rho * 0.4 * ci,
    };
    let exact = NeumannMelting::new(thawed, frozen, rho * 0.4 * lat, tw, tm, ti);
    let z = exact.front(days * 86400.0);
    eprintln!(
        "thaw depth {front:.5} m vs Neumann {z:.5} m ({:+.3} %); λ thawed {:.4}, frozen {:.4}",
        100.0 * (front - z) / z,
        thawed.k,
        frozen.k
    );
    assert!(((front - z) / z).abs() < 0.01);
}

#[test]
fn frozen_liquid_follows_clapeyron_freezing_curve() {
    let loam = SoilTexture::new(40.0, 20.0, 0.0);
    let h = loam.hydraulics(0.0);
    let soil: Retention = h.into();
    let tm = Ground::melting_temperature().unwrap();
    for dtm in [-0.5, -2.0, -10.0] {
        let layer = GroundLayer {
            thickness: 0.1,
            cells: 1,
            retention: soil,
            thermal: loam.thermal(0.0),
        };
        let g = Ground::new(&[layer], |_| -0.5, |_| tm + dtm).unwrap();
        let (liq, ice) = g.phases().unwrap();
        let psi_t = Ground::latent_heat().unwrap() * dtm / (9.80665 * tm);
        let expected = h.porosity * (psi_t / h.psi_sat).powf(-1.0 / h.b);
        let total = soil.theta(-0.5).0;
        eprintln!("T − T_m = {dtm} K: liquid {:.5}, ice {:.5}", liq[0], ice[0]);
        assert!(((liq[0] - expected) / expected).abs() < 1e-12);
        assert!((liq[0] + ice[0] - total).abs() < 1e-15);
    }
}

#[test]
fn unfrozen_ground_moves_water_like_the_water_solver() {
    let loam = SoilTexture::new(40.0, 20.0, 0.0);
    let soil: Retention = loam.hydraulics(0.0).into();
    let layer = GroundLayer {
        thickness: 1.0,
        cells: 20,
        retention: soil,
        thermal: loam.thermal(0.0),
    };
    let mut g = Ground::new(&[layer], |_| -1.0, |_| 285.0).unwrap();
    let mut w = SoilWaterColumn::uniform(soil, 1.0, 20, -1.0).unwrap();
    w.face_mean = FaceMean::Harmonic;
    w.surface_mean = SurfaceMean::Integral;
    let top = TopBoundary::Supply {
        rate: 5e-3 / 3600.0,
        dry_head: -1000.0,
    };
    for _ in 0..24 {
        g.step(
            3600.0,
            HeatTop::Temperature(285.0),
            0.0,
            top,
            285.0,
            BottomBoundary::FreeDrainage,
            &[],
        )
        .unwrap();
        w.step(3600.0, top, BottomBoundary::FreeDrainage, &[])
            .unwrap();
    }
    for (a, b) in g.water().heads().iter().zip(w.heads()) {
        assert!((a - b).abs() <= 1e-15, "{a} vs {b}");
    }
}

#[test]
fn year_of_freeze_and_thaw_conserves_water_and_energy() {
    let loam = SoilTexture::new(40.0, 20.0, 0.0);
    let layers: Vec<GroundLayer> = [(0.3, 6), (0.7, 7), (2.0, 10)]
        .iter()
        .map(|&(th, n)| GroundLayer {
            thickness: th,
            cells: n,
            retention: loam.hydraulics(0.0).into(),
            thermal: loam.thermal(0.0),
        })
        .collect();
    let tm = Ground::melting_temperature().unwrap();
    let mut g = Ground::new(&layers, |_| -1.0, |_| tm + 2.0).unwrap();
    let e0 = g.energy();
    let w0 = g.water().storage();
    let (mut heat, mut infil, mut drain, mut runoff) = (0.0, 0.0, 0.0, 0.0);
    let dt = 6.0 * 3600.0;
    let steps = 4 * 365;
    let mut min_t: f64 = 400.0;
    let mut max_ice: f64 = 0.0;
    for k in 0..steps {
        let day = k as f64 * dt / 86400.0;
        let ts = tm + 2.0 - 15.0 * (2.0 * std::f64::consts::PI * day / 365.0).cos();
        // Rain every 5th day in the warm half, 10 mm/h for 6 h.
        let rate = if ts > tm && k % 20 == 0 {
            10e-3 / 3600.0
        } else {
            0.0
        };
        let out = g
            .step(
                dt,
                HeatTop::Temperature(ts),
                0.06,
                TopBoundary::Supply {
                    rate,
                    dry_head: -1000.0,
                },
                ts.max(tm + 0.5),
                BottomBoundary::FreeDrainage,
                &[],
            )
            .unwrap();
        heat += out.heat_in_top + out.heat_in_bottom + out.advected;
        infil += out.water.infiltration;
        drain += out.water.drainage;
        runoff += out.water.runoff;
        min_t = min_t.min(g.temperatures()[0]);
        let (_, ice) = g.phases().unwrap();
        max_ice = max_ice.max(ice.iter().cloned().fold(0.0, f64::max));
    }
    let de = g.energy() - e0;
    let water_err = g.water().storage() - w0 - (infil - drain);
    eprintln!(
        "infiltrated {:.1} mm, runoff {:.1} mm, drained {:.1} mm; min T {:.2} K, max ice {:.3}; \
         energy imbalance {:.3e} J/m² of ΔE {:.3e}, water {:.2e} m",
        infil * 1e3,
        runoff * 1e3,
        drain * 1e3,
        min_t,
        max_ice,
        de - heat,
        de,
        water_err
    );
    assert!(max_ice > 0.05, "the ground froze");
    assert!(water_err.abs() < 1e-12);
    assert!((de - heat).abs() < 1e-3);
}

#[test]
fn freezing_front_draws_water_up() {
    let loam = SoilTexture::new(40.0, 20.0, 0.0);
    let layer = GroundLayer {
        thickness: 1.0,
        cells: 50,
        retention: loam.hydraulics(0.0).into(),
        thermal: loam.thermal(0.0),
    };
    let tm = Ground::melting_temperature().unwrap();
    let mut g = Ground::new(&[layer], |_| -2.0, |_| tm + 3.0).unwrap();
    let top_water =
        |g: &Ground| -> f64 { g.water().water_fractions()[..10].iter().sum::<f64>() * 0.02 };
    let (w0, total0) = (top_water(&g), g.water().storage());
    for _ in 0..30 * 24 {
        g.step(
            3600.0,
            HeatTop::Temperature(tm - 5.0),
            0.0,
            NO_WATER,
            tm,
            BottomBoundary::NoFlow,
            &[],
        )
        .unwrap();
    }
    let (_, ice) = g.phases().unwrap();
    let w1 = top_water(&g);
    eprintln!(
        "water in top 0.2 m: {:.2} → {:.2} mm; ice at surface {:.3}",
        w0 * 1e3,
        w1 * 1e3,
        ice[0]
    );
    assert!((g.water().storage() - total0).abs() < 1e-13);
    assert!(ice[0] > 0.0 && w1 > w0);
}

#[test]
fn frozen_ground_takes_less_rain() {
    let loam = SoilTexture::new(40.0, 20.0, 0.0);
    let layer = GroundLayer {
        thickness: 1.0,
        cells: 25,
        retention: loam.hydraulics(0.0).into(),
        thermal: loam.thermal(0.0),
    };
    let tm = Ground::melting_temperature().unwrap();
    let rain = |t0: f64| {
        let mut g = Ground::new(&[layer], |_| -0.5, |_| t0).unwrap();
        let mut infil = 0.0;
        let mut runoff = 0.0;
        for _ in 0..6 {
            let out = g
                .step(
                    3600.0,
                    HeatTop::Temperature(t0),
                    0.0,
                    TopBoundary::Supply {
                        rate: 20e-3 / 3600.0,
                        dry_head: -1000.0,
                    },
                    tm + 0.5,
                    BottomBoundary::FreeDrainage,
                    &[],
                )
                .unwrap();
            infil += out.water.infiltration;
            runoff += out.water.runoff;
        }
        (infil, runoff)
    };
    let (i_thawed, r_thawed) = rain(tm + 5.0);
    let (i_frozen, r_frozen) = rain(tm - 5.0);
    eprintln!(
        "thawed: infiltration {:.2} mm, runoff {:.2} mm; frozen: {:.2} mm, {:.2} mm",
        i_thawed * 1e3,
        r_thawed * 1e3,
        i_frozen * 1e3,
        r_frozen * 1e3
    );
    assert!(i_frozen < i_thawed && r_frozen > r_thawed);
}
