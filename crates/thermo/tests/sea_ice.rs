//! Freeze/thaw equilibrium of seawater and ice Ih at (S_bulk, h, p),
//! verified against the official GSW check values and GSW-C
//! (`gsw_frazil_properties`), the IAPWS-95 (p, h) equilibrium for pure
//! water, conservation identities and finite differences of every
//! derivative. Tolerances are those pre-registered in
//! `docs/models/sea-ice-equilibrium.md`.

use worldsim_thermo::phase::{equilibrium_ph, PhEquilibrium};
use worldsim_thermo::sea_ice::{
    brine_salinity_si, bulk_enthalpy_si, sea_ice_equilibrium, sea_ice_equilibrium_si,
    SeaIceEquilibrium, SeaIceRegime,
};
use worldsim_thermo::seawater::{self, STANDARD_PRESSURE};
use worldsim_units::prelude::*;
use worldsim_units::si::{
    available_energy::joule_per_kilogram, pressure::pascal, ratio::ratio,
    thermodynamic_temperature::kelvin,
};

const DBAR: f64 = 1.0e4;

/// (kind, S_bulk g/kg, h J/kg, p dbar, S_final g/kg, CT_final °C, t_final °C, w_Ih)
fn frazil_rows() -> Vec<(String, [f64; 7])> {
    include_str!("data/teos10_gsw_frazil.csv")
        .lines()
        .filter(|l| !l.starts_with('#'))
        .skip(1)
        .filter(|l| !l.trim().is_empty())
        .map(|l| {
            let mut it = l.split(',');
            let kind = it.next().unwrap().to_string();
            let mut v = [0.0; 7];
            for x in v.iter_mut() {
                *x = it.next().unwrap().parse().unwrap();
            }
            (kind, v)
        })
        .collect()
}

fn abs_p(p_dbar: f64) -> f64 {
    STANDARD_PRESSURE + p_dbar * DBAR
}

/// Official GSW check values (Arctic cast) and a GSW-C grid reaching 60 %
/// ice, 103 g/kg brine and 5000 dbar.
#[test]
fn matches_gsw_frazil_properties() {
    let (mut ws, mut wt, mut ww) = (0.0f64, 0.0f64, 0.0f64);
    let mut n = [0usize; 2];
    for (kind, r) in frazil_rows() {
        let [s0, h, pd, sf, _ctf, tf, wi] = r;
        let e = sea_ice_equilibrium_si(s0 * 1e-3, h, abs_p(pd)).unwrap();
        let ds = (e.brine_salinity * 1e3 - sf).abs();
        let dt = (e.temperature - seawater::CELSIUS_ZERO - tf).abs();
        let dw = ((1.0 - e.brine_fraction) - wi).abs();
        ws = ws.max(ds);
        wt = wt.max(dt);
        ww = ww.max(dw);
        n[usize::from(kind == "grid")] += 1;
        assert_eq!(e.regime, SeaIceRegime::Mushy, "{kind} {r:?}");
        assert!(ds <= 1e-8, "{kind} S_b: {ds:e} g/kg at {r:?}");
        assert!(dt <= 1e-7, "{kind} T: {dt:e} K at {r:?}");
        assert!(dw <= 1e-9, "{kind} w_Ih: {dw:e} at {r:?}");
    }
    eprintln!(
        "frazil vs GSW ({} check, {} grid): |dS_b| {ws:.1e} g/kg, |dT| {wt:.1e} K, |dw_Ih| {ww:.1e}",
        n[0], n[1]
    );
    assert!(n[0] >= 100 && n[1] >= 50);
}

/// Salt and enthalpy are conserved exactly by the solution, and T sits on
/// the brine's freezing curve.
#[test]
fn conserves_salt_and_enthalpy() {
    let mut worst: f64 = 0.0;
    for &s0 in &[0.005, 0.02, 0.035, 0.06] {
        for &pd in &[0.0, 2000.0] {
            let p = abs_p(pd);
            let tf = seawater::freezing_temperature_si(s0, p).unwrap();
            for &dt in &[0.01, 0.5, 2.0] {
                let t = tf - dt;
                if t < seawater::freezing_temperature_si(0.119, p).unwrap() {
                    continue;
                }
                let h = bulk_enthalpy_si(s0, t, p).unwrap();
                let e = sea_ice_equilibrium_si(s0, h, p).unwrap();
                assert!((e.temperature - t).abs() < 1e-9, "T round trip {s0} {t}");
                assert!((e.brine_fraction * e.brine_salinity - s0).abs() < 1e-15);
                let tfb = seawater::freezing_temperature_si(e.brine_salinity, p).unwrap();
                assert!((tfb - e.temperature).abs() < 1e-10);
                let sw = seawater::state_si(e.brine_salinity, e.temperature, p);
                let hb = sw.enthalpy().get::<joule_per_kilogram>();
                let ice = worldsim_thermo::ice::ice_ih(
                    ThermodynamicTemperature::new::<kelvin>(e.temperature),
                    Pressure::new::<pascal>(p),
                )
                .unwrap();
                let hi = ice.enthalpy().get::<joule_per_kilogram>();
                let hb_total = e.brine_fraction * hb + (1.0 - e.brine_fraction) * hi;
                worst = worst.max((hb_total - h).abs());
                // Brine salinity from T inverts the freezing curve.
                let sb = brine_salinity_si(e.temperature, p).unwrap();
                assert!((sb - e.brine_salinity).abs() < 1e-12);
            }
        }
    }
    eprintln!("enthalpy closure: {worst:.1e} J/kg");
    assert!(worst < 1e-6);
}

/// Central difference. Steps are chosen so truncation (O(dx²)) and the
/// solvers' 1e-14 relative tolerance both stay below 1e-7 relative.
fn fd<F: Fn(f64) -> f64>(f: F, x: f64, dx: f64) -> f64 {
    (f(x + dx) - f(x - dx)) / (2.0 * dx)
}

#[track_caller]
fn close(what: &str, analytic: f64, numeric: f64, rel: f64) {
    let scale = analytic.abs().max(numeric.abs());
    assert!(
        (analytic - numeric).abs() <= rel * scale + 1e-300,
        "{what}: analytic {analytic:e}, finite difference {numeric:e}"
    );
}

/// (name, getter, ∂/∂h, ∂/∂S_bulk)
type Field = (&'static str, fn(&SeaIceEquilibrium) -> f64, f64, f64);

fn check_derivs(s0: f64, h: f64, p: f64, regime: SeaIceRegime) -> f64 {
    let e = sea_ice_equilibrium_si(s0, h, p).unwrap();
    assert_eq!(e.regime, regime, "{s0} {h} {p}");
    let at = |s: f64, h: f64| sea_ice_equilibrium_si(s, h, p).unwrap();
    let dh = 10.0;
    let fields: [Field; 3] = [
        ("T", |e| e.temperature, e.dt_dh, e.dt_dsbulk),
        (
            "w_b",
            |e| e.brine_fraction,
            e.dbrine_fraction_dh,
            e.dbrine_fraction_dsbulk,
        ),
        (
            "S_b",
            |e| e.brine_salinity,
            e.dbrine_salinity_dh,
            e.dbrine_salinity_dsbulk,
        ),
    ];
    let mut worst: f64 = 0.0;
    for (name, get, ddh, dds) in fields {
        let nh = fd(|x| get(&at(s0, x)), h, dh);
        close(&format!("d{name}/dh at {s0} {h}"), ddh, nh, 1e-6);
        if ddh != 0.0 {
            worst = worst.max((ddh - nh).abs() / ddh.abs());
        }
        if s0 > 0.0 {
            let ds = 1e-4 * s0;
            let ns = fd(|x| get(&at(x, h)), s0, ds);
            close(&format!("d{name}/dS_bulk at {s0} {h}"), dds, ns, 1e-6);
            if dds != 0.0 {
                worst = worst.max((dds - ns).abs() / dds.abs());
            }
        }
    }
    worst
}

/// Every analytic derivative against central finite differences.
#[test]
fn derivatives_match_finite_differences() {
    let mut worst: f64 = 0.0;
    for &s0 in &[0.005, 0.035, 0.05] {
        for &pd in &[0.0, 3000.0] {
            let p = abs_p(pd);
            let tf = seawater::freezing_temperature_si(s0, p).unwrap();
            // Liquid, then mush at three ice fractions.
            worst = worst.max(check_derivs(
                s0,
                bulk_enthalpy_si(s0, tf + 5.0, p).unwrap(),
                p,
                SeaIceRegime::Liquid,
            ));
            let hf = bulk_enthalpy_si(s0, tf, p).unwrap();
            for &dh in &[-2e3, -5e4, -1.2e5] {
                worst = worst.max(check_derivs(s0, hf + dh, p, SeaIceRegime::Mushy));
            }
        }
    }
    // Pure water: liquid, mush, ice (S_bulk derivatives checked below).
    let p = STANDARD_PRESSURE;
    let tf = seawater::freezing_temperature_si(0.0, p).unwrap();
    let hf = bulk_enthalpy_si(0.0, tf, p).unwrap();
    check_derivs(0.0, hf + 1e4, p, SeaIceRegime::Liquid);
    check_derivs(0.0, hf - 1e5, p, SeaIceRegime::Mushy);
    check_derivs(
        0.0,
        bulk_enthalpy_si(0.0, 250.0, p).unwrap(),
        p,
        SeaIceRegime::Ice,
    );
    eprintln!("worst relative derivative error: {worst:.1e}");
}

/// The pure-water mush's S_bulk derivatives are the S_bulk → 0⁺ limit of
/// the saline mush (one-sided finite difference from S_bulk = 0).
#[test]
fn pure_water_mush_salt_derivatives_are_the_saline_limit() {
    let p = STANDARD_PRESSURE;
    let tf = seawater::freezing_temperature_si(0.0, p).unwrap();
    let hf = bulk_enthalpy_si(0.0, tf, p).unwrap();
    let h = hf - 1e5; // about 30 % ice
    let e0 = sea_ice_equilibrium_si(0.0, h, p).unwrap();
    let ds = 1e-9;
    let e1 = sea_ice_equilibrium_si(ds, h, p).unwrap();
    close(
        "dT/dS_bulk",
        e0.dt_dsbulk,
        (e1.temperature - e0.temperature) / ds,
        1e-4,
    );
    close(
        "dw_b/dS_bulk",
        e0.dbrine_fraction_dsbulk,
        (e1.brine_fraction - e0.brine_fraction) / ds,
        1e-4,
    );
    close(
        "dS_b/dS_bulk",
        e0.dbrine_salinity_dsbulk,
        (e1.brine_salinity - e0.brine_salinity) / ds,
        1e-4,
    );
    assert!(sea_ice_equilibrium_si(0.0, hf - 4e5, p)
        .unwrap()
        .dt_dsbulk
        .is_nan());
}

/// Pure water through TEOS-10 (IAPWS-09 liquid) against the IAPWS-95
/// (p, h) equilibrium: liquid, the ice–liquid plateau and ice.
#[test]
fn pure_water_agrees_with_iapws95() {
    let (mut wt, mut wf) = (0.0f64, 0.0f64);
    for &pd in &[0.0, 1000.0, 5000.0] {
        let p = abs_p(pd);
        let tf = seawater::freezing_temperature_si(0.0, p).unwrap();
        let hf = bulk_enthalpy_si(0.0, tf, p).unwrap();
        for &dh in &[8e4, 1e4, -1e3, -1e5, -3e5, -3.4e5, -3.6e5, -4e5] {
            let h = hf + dh;
            let e = sea_ice_equilibrium_si(0.0, h, p).unwrap();
            let r = equilibrium_ph(
                Pressure::new::<pascal>(p),
                AvailableEnergy::new::<joule_per_kilogram>(h),
            )
            .unwrap();
            let dt = (e.temperature - r.temperature().get::<kelvin>()).abs();
            let df = ((1.0 - e.brine_fraction) - r.ice_fraction()).abs();
            let same = matches!(
                (e.regime, &r),
                (SeaIceRegime::Liquid, PhEquilibrium::Fluid(_))
                    | (SeaIceRegime::Mushy, PhEquilibrium::IceLiquid { .. })
                    | (SeaIceRegime::Ice, PhEquilibrium::IceIh(_))
            );
            // Within a few J/kg of a boundary the two formulations may
            // disagree on the regime; none of these points is that close.
            assert!(
                same,
                "regime at p={pd} dbar, dh={dh}: {:?} vs {r:?}",
                e.regime
            );
            wt = wt.max(dt);
            wf = wf.max(df);
            assert!(dt <= 2e-3, "T at p={pd} dbar dh={dh}: {dt:e} K");
            assert!(df <= 1e-3, "ice fraction at p={pd} dbar dh={dh}: {df:e}");
        }
    }
    eprintln!("pure water TEOS-10 vs IAPWS-95: |dT| {wt:.1e} K, |d ice fraction| {wf:.1e}");
}

/// The IAPWS-95 (p, h) equilibrium's derivative accessors against finite
/// differences.
#[test]
fn ph_equilibrium_derivatives() {
    let p = Pressure::new::<pascal>(STANDARD_PRESSURE);
    let at = |h: f64| equilibrium_ph(p, AvailableEnergy::new::<joule_per_kilogram>(h)).unwrap();
    // Ice, ice-liquid plateau, liquid, liquid-vapour, vapour.
    for &h in &[-4.0e5, -1.5e5, 2.0e5, 1.5e6, 2.8e6] {
        let e = at(h);
        let dh = 10.0;
        let nt = (at(h + dh).temperature().get::<kelvin>()
            - at(h - dh).temperature().get::<kelvin>())
            / (2.0 * dh);
        close(&format!("dT/dh at {h}"), e.dt_dh_si(), nt, 1e-5);
        let ni = (at(h + dh).ice_fraction() - at(h - dh).ice_fraction()) / (2.0 * dh);
        close(
            &format!("d ice/dh at {h}"),
            e.dice_fraction_dh_si(),
            ni,
            1e-6,
        );
    }
    let lv = at(1.5e6);
    let x = |e: &PhEquilibrium| match e {
        PhEquilibrium::LiquidVapor(tp) => tp.quality,
        _ => panic!("not two-phase"),
    };
    close(
        "dx/dh",
        lv.dvapor_fraction_dh_si(),
        (x(&at(1.5e6 + 10.0)) - x(&at(1.5e6 - 10.0))) / 20.0,
        1e-6,
    );
}

/// Typed interface, regimes and refusals.
#[test]
fn typed_interface_and_limits() {
    let p = Pressure::new::<pascal>(STANDARD_PRESSURE);
    let s = Ratio::new::<ratio>(0.035);
    let tf = seawater::freezing_temperature_si(0.035, STANDARD_PRESSURE).unwrap();
    let h = bulk_enthalpy_si(0.035, tf - 1.0, STANDARD_PRESSURE).unwrap();
    let e = sea_ice_equilibrium(s, AvailableEnergy::new::<joule_per_kilogram>(h), p).unwrap();
    assert!((e.temperature().get::<kelvin>() - (tf - 1.0)).abs() < 1e-9);
    // One kelvin below the freezing point about half the mass is ice
    // (brine near 2× the bulk salinity).
    let wi = e.ice_fraction().get::<ratio>();
    assert!(wi > 0.3 && wi < 0.7, "{wi}");
    assert!(
        (e.brine_salinity().get::<ratio>() * e.brine_fraction().get::<ratio>() - 0.035).abs()
            < 1e-15
    );
    // A saline mush releases latent heat as it cools: the apparent heat
    // capacity is far above c_p of either phase.
    let c_app = e.apparent_heat_capacity_si();
    assert!(c_app > 5e4 && c_app < 1e5, "{c_app}");
    // Colder than brine at 120 g/kg: refused.
    let hc = bulk_enthalpy_si(0.035, tf - 5.0, STANDARD_PRESSURE).unwrap() - 2e5;
    assert!(sea_ice_equilibrium_si(0.035, hc, STANDARD_PRESSURE).is_err());
    assert!(sea_ice_equilibrium_si(-0.01, 0.0, STANDARD_PRESSURE).is_err());
    assert!(sea_ice_equilibrium_si(0.035, 0.0, 2.0e8).is_err());
    assert!(sea_ice_equilibrium_si(0.035, f64::NAN, STANDARD_PRESSURE).is_err());
}
