//! TEOS-10 seawater: the IAPWS-08 Gibbs function, the IAPWS-09 pure-water
//! part, Conservative Temperature, freezing against ice Ih, and the
//! 75-term density, verified against the IAPWS verification tables, the
//! official GSW check values, IAPWS-95 at zero salinity, and
//! thermodynamic identities.

use worldsim_thermo::iapws95::WATER;
use worldsim_thermo::phase::ice_liquid_equilibrium;
use worldsim_thermo::seawater::{
    self, gibbs_si, roquet, saline_part_si, water_part_si, GibbsDerivatives, CELSIUS_ZERO,
    STANDARD_PRESSURE,
};
use worldsim_thermo::ThermoError;
use worldsim_units::prelude::*;
use worldsim_units::si::{
    acceleration::meter_per_second_squared, available_energy::joule_per_kilogram,
    compressibility_coefficient::per_pascal, mass_density::kilogram_per_cubic_meter,
    pressure::pascal, ratio::ratio, specific_heat_capacity::joule_per_kilogram_kelvin,
    temperature_coefficient::per_kelvin, thermodynamic_temperature::kelvin,
    velocity::meter_per_second,
};

fn tk(t: f64) -> ThermodynamicTemperature {
    ThermodynamicTemperature::new::<kelvin>(t)
}
fn pa(p: f64) -> Pressure {
    Pressure::new::<pascal>(p)
}
fn mf(s: f64) -> Ratio {
    Ratio::new::<ratio>(s)
}

/// |got − table| ≤ one unit in the `n`-th significant digit of `table`.
#[track_caller]
fn digits(n: i32, what: &str, got: f64, table: f64) {
    let ulp = 10f64.powi(table.abs().log10().floor() as i32 - (n - 1));
    assert!(
        (got - table).abs() <= ulp,
        "{what}: got {got:.14e}, table {table:.12e} (allowed {ulp:.1e})"
    );
}

fn rows(text: &str) -> Vec<Vec<f64>> {
    text.lines()
        .filter(|l| !l.starts_with('#'))
        .skip(1)
        .filter(|l| !l.trim().is_empty())
        .map(|l| l.split(',').map(|x| x.parse().unwrap()).collect())
        .collect()
}

/// (g, g_s, g_t, g_p, g_sp, g_tt, g_tp, g_pp) in SI.
type Derivs8 = [f64; 8];

fn eight(d: &GibbsDerivatives) -> Derivs8 {
    [d.g, d.g_s, d.g_t, d.g_p, d.g_sp, d.g_tt, d.g_tp, d.g_pp]
}

const NAMES: [&str; 8] = ["g", "g_S", "g_T", "g_p", "g_Sp", "g_TT", "g_Tp", "g_pp"];

/// IAPWS R13-08 Table 8 (a, b, c), saline part g^S, SI units, 9 digits.
/// (S_A kg/kg, T K, p Pa) and the table column for g^S.
const TABLE8_SALINE: [((f64, f64, f64), Derivs8); 3] = [
    (
        (0.035_165_04, 273.15, 101_325.0),
        [
            -0.101342742e3,
            0.639974067e5,
            -0.147643376,
            -0.274957224e-4,
            -0.759615412e-3,
            0.852861151,
            0.119286787e-6,
            0.581535172e-13,
        ],
    ),
    (
        (0.1, 353.0, 101_325.0),
        [
            0.150871740e5,
            0.251957276e6,
            0.156230907e3,
            -0.579227286e-4,
            -0.305957802e-3,
            0.127922649e1,
            0.803061596e-6,
            0.213086154e-12,
        ],
    ),
    (
        (0.035_165_04, 273.15, 1.0e8),
        [
            -0.260093051e4,
            -0.545861581e4,
            0.754045685e1,
            -0.229123842e-4,
            -0.640757619e-3,
            0.488076974,
            0.466284412e-7,
            0.357345736e-13,
        ],
    ),
];

#[test]
fn iapws08_table8_saline_part() {
    for ((s, t, p), table) in TABLE8_SALINE {
        let got = eight(&saline_part_si(s, t, p));
        for i in 0..8 {
            digits(
                9,
                &format!("{} at ({s}, {t}, {p})", NAMES[i]),
                got[i],
                table[i],
            );
        }
    }
}

/// IAPWS SR7-09 Table 6: the pure-water polynomial g^W at three points.
/// (T, p) → (g, g_T, g_p, g_TT, g_Tp, g_pp), (h, f, u, s, ρ, c_p, w).
#[allow(clippy::type_complexity)]
const SR709_TABLE6: [((f64, f64), [f64; 6], [f64; 7]); 3] = [
    (
        (273.15, 101_325.0),
        [
            0.101342743e3,
            0.147644587,
            0.100015695e-2,
            -0.154472324e2,
            -0.677459513e-7,
            -0.508915308e-12,
        ],
        [
            0.610136242e2,
            0.183980891e-2,
            -0.403272791e2,
            -0.147644587,
            0.999843071e3,
            0.421941153e4,
            0.140240099e4,
        ],
    ),
    (
        (273.15, 1.0e8),
        [
            0.977303868e5,
            0.851506346e1,
            0.956683354e-3,
            -0.142970174e2,
            0.199088060e-6,
            -0.371527164e-12,
        ],
        [
            0.954044973e5,
            0.206205140e4,
            -0.263838183e3,
            -0.851506346e1,
            0.104527793e4,
            0.390523030e4,
            0.157543089e4,
        ],
    ),
    (
        (313.15, 101_325.0),
        [
            -0.116198898e5,
            -0.572365181e3,
            0.100784471e-2,
            -0.133463968e2,
            0.388499694e-6,
            -0.445841077e-12,
        ],
        [
            0.167616267e6,
            -0.117220097e5,
            0.167514147e6,
            0.572365181e3,
            0.992216354e3,
            0.417942416e4,
            0.152891242e4,
        ],
    ),
];

#[test]
fn sr7_09_table6_pure_water_polynomial() {
    for ((t, p), g, props) in SR709_TABLE6 {
        let d = water_part_si(t, p);
        let got = [d.g, d.g_t, d.g_p, d.g_tt, d.g_tp, d.g_pp];
        let names = ["g", "g_T", "g_p", "g_TT", "g_Tp", "g_pp"];
        for i in 0..6 {
            digits(9, &format!("{} at ({t}, {p})", names[i]), got[i], g[i]);
        }
        let st = seawater::state(mf(0.0), tk(t), pa(p)).unwrap();
        let got = [
            st.enthalpy().get::<joule_per_kilogram>(),
            st.helmholtz_energy().get::<joule_per_kilogram>(),
            st.internal_energy().get::<joule_per_kilogram>(),
            st.entropy().get::<joule_per_kilogram_kelvin>(),
            st.density().get::<kilogram_per_cubic_meter>(),
            st.isobaric_heat_capacity()
                .get::<joule_per_kilogram_kelvin>(),
            st.sound_speed().get::<meter_per_second>(),
        ];
        let names = ["h", "f", "u", "s", "rho", "cp", "w"];
        for i in 0..7 {
            digits(9, &format!("{} at ({t}, {p})", names[i]), got[i], props[i]);
        }
    }
}

/// IAPWS-95 water part at (T, p) as Gibbs derivatives (S-derivatives zero).
fn iapws95_water_part(t: f64, p: f64) -> GibbsDerivatives {
    let st = WATER.state_tp(tk(t), pa(p)).unwrap();
    let rho = st.density().get::<kilogram_per_cubic_meter>();
    let h = st.enthalpy().get::<joule_per_kilogram>();
    let s = st.entropy().get::<joule_per_kilogram_kelvin>();
    let cp = st
        .isobaric_heat_capacity()
        .get::<joule_per_kilogram_kelvin>();
    let alpha = st.thermal_expansion_coefficient().get::<per_kelvin>();
    let kappa = st.isothermal_compressibility().get::<per_pascal>();
    GibbsDerivatives {
        g: h - t * s,
        g_t: -s,
        g_p: 1.0 / rho,
        g_tt: -cp / t,
        g_tp: alpha / rho,
        g_pp: -kappa / rho,
        ..Default::default()
    }
}

/// IAPWS R13-08 Table 8 uses IAPWS-95 for the water part. Adding our
/// IAPWS-95 to our g^S must reproduce the seawater columns: this checks
/// that the saline part and IAPWS-95 share one reference state.
#[test]
fn iapws08_table8_totals_with_iapws95_water() {
    // (S, T, p) → (ρ, c_p, w, μ_W, g_p, g_TT, g_Tp)
    let cases: [((f64, f64, f64), [f64; 7]); 3] = [
        (
            (0.035_165_04, 273.15, 101_325.0),
            [
                0.102810720e4,
                0.398648579e4,
                0.144900246e4,
                -0.225047137e4,
                0.972661217e-3,
                -0.145944931e2,
                0.515167556e-7,
            ],
        ),
        (
            (0.1, 353.0, 101_325.0),
            [
                0.102985888e4,
                0.374507355e4,
                0.396127835e4,
                -0.547200505e5,
                0.971006828e-3,
                -0.106092735e2,
                0.146211315e-5,
            ],
        ),
        (
            (0.035_165_04, 273.15, 1.0e8),
            [
                0.107092645e4,
                0.377190387e4,
                0.162198998e4,
                0.953214082e5,
                0.933770945e-3,
                -0.138089104e2,
                0.245708012e-6,
            ],
        ),
    ];
    for ((s, t, p), table) in cases {
        let d = iapws95_water_part(t, p) + saline_part_si(s, t, p);
        let rho = 1.0 / d.g_p;
        let cp = -t * d.g_tt;
        let w = d.g_p * (d.g_tt / (d.g_tp * d.g_tp - d.g_tt * d.g_pp)).sqrt();
        let mu_w = d.g - s * d.g_s;
        let got = [rho, cp, w, mu_w, d.g_p, d.g_tt, d.g_tp];
        let names = ["rho", "cp", "w", "mu_W", "g_p", "g_TT", "g_Tp"];
        for i in 0..7 {
            digits(
                9,
                &format!("{} at ({s}, {t}, {p})", names[i]),
                got[i],
                table[i],
            );
        }
    }
}

fn accuracy(name: &str) -> f64 {
    rows_named(include_str!("data/teos10_gsw_check_accuracy.csv"))
        .into_iter()
        .find(|(n, _)| n == name)
        .unwrap()
        .1
}

fn rows_named(text: &str) -> Vec<(String, f64)> {
    text.lines()
        .filter(|l| !l.starts_with('#'))
        .skip(1)
        .map(|l| {
            let (n, v) = l.split_once(',').unwrap();
            (n.to_string(), v.parse().unwrap())
        })
        .collect()
}

/// The official GSW check values (gsw_cv_v3_0): three ocean casts, every
/// output within the accuracy a TEOS-10 implementation must meet.
#[test]
fn gsw_check_values() {
    let text = include_str!("data/teos10_gsw_check_casts.csv");
    let header: Vec<&str> = text
        .lines()
        .find(|l| !l.starts_with('#'))
        .unwrap()
        .split(',')
        .collect();
    let col = |name: &str| header.iter().position(|h| *h == name).unwrap();
    let data = rows(text);
    assert_eq!(data.len(), 98);
    let mut worst: Vec<(String, f64)> = Vec::new();
    for r in &data {
        let sa = r[col("SA_chck_cast")] * 1e-3;
        let t = r[col("t_chck_cast")] + CELSIUS_ZERO;
        let p = r[col("p_chck_cast")] * 1e4 + STANDARD_PRESSURE;
        let ct = r[col("CT_chck_cast")] + CELSIUS_ZERO;
        let st = seawater::state(mf(sa), tk(t), pa(p)).unwrap();
        let rb = roquet::specvol_si(sa, ct, p);
        let c = |v: Result<ThermodynamicTemperature, ThermoError>| {
            v.unwrap().get::<kelvin>() - CELSIUS_ZERO
        };
        let ours: Vec<(&str, f64)> = vec![
            (
                "rho_t_exact",
                st.density().get::<kilogram_per_cubic_meter>(),
            ),
            (
                "cp_t_exact",
                st.isobaric_heat_capacity()
                    .get::<joule_per_kilogram_kelvin>(),
            ),
            (
                "sound_speed_t_exact",
                st.sound_speed().get::<meter_per_second>(),
            ),
            (
                "entropy_from_t",
                st.entropy().get::<joule_per_kilogram_kelvin>(),
            ),
            (
                "enthalpy_t_exact",
                st.enthalpy().get::<joule_per_kilogram>(),
            ),
            (
                "internal_energy_t_exact",
                st.internal_energy().get::<joule_per_kilogram>(),
            ),
            ("CT_from_t", c(st.conservative_temperature())),
            (
                "pt0_from_t",
                c(st.potential_temperature(pa(STANDARD_PRESSURE))),
            ),
            (
                "t_from_CT",
                c(seawater::temperature_from_conservative(
                    mf(sa),
                    tk(r[col("CT_from_t")] + CELSIUS_ZERO),
                    pa(p),
                )),
            ),
            (
                // GSW's kappa is the isentropic compressibility.
                "kappa_t_exact",
                st.isentropic_compressibility().get::<per_pascal>(),
            ),
            (
                "alpha_wrt_t_exact",
                st.thermal_expansion_coefficient().get::<per_kelvin>(),
            ),
            (
                "beta_const_t_exact",
                st.haline_contraction_coefficient().get::<ratio>() * 1e-3,
            ),
            (
                "chem_potential_water_t_exact",
                st.chemical_potential_water().get::<joule_per_kilogram>() * 1e-3,
            ),
            (
                "chem_potential_relative_t_exact",
                st.relative_chemical_potential().get::<joule_per_kilogram>() * 1e-3,
            ),
            (
                "specvol_t_exact",
                1.0 / st.density().get::<kilogram_per_cubic_meter>(),
            ),
            ("rho", rb.density()),
            ("alpha", rb.alpha()),
            ("beta", rb.beta() * 1e-3),
            ("specvol", rb.v),
        ];
        for (name, got) in ours {
            let want = r[col(name)];
            let ca = accuracy(name);
            let err = (got - want).abs();
            assert!(
                err <= ca,
                "{name} at SA={} t={} p={}: got {got:.15e}, check value {want:.15e}, |diff| {err:.2e} > {ca:.2e}",
                r[0],
                r[1],
                r[2]
            );
            match worst.iter_mut().find(|(n, _)| n == name) {
                Some(w) => w.1 = w.1.max(err / ca),
                None => worst.push((name.to_string(), err / ca)),
            }
        }
    }
    for (n, w) in worst {
        eprintln!("{n}: worst |diff|/accuracy = {w:.3}");
    }
}

/// Grid points spanning the oceanographic range at a set of pressures.
fn ocean_grid() -> Vec<(f64, f64, f64)> {
    let mut v = Vec::new();
    for sg in [0.0, 5.0, 20.0, 35.16504, 42.0] {
        for tc in [-2.0, 0.0, 5.0, 15.0, 25.0, 40.0] {
            for db in [0.0, 100.0, 1000.0, 4000.0, 10000.0] {
                let p = STANDARD_PRESSURE + db * 1e4;
                let tf = seawater::freezing_temperature_si(sg * 1e-3, p).unwrap();
                let t = tc + CELSIUS_ZERO;
                if t >= tf {
                    v.push((sg * 1e-3, t, p));
                }
            }
        }
    }
    v
}

/// At S_A = 0 the IAPWS-09 polynomial is a fit to IAPWS-95. SR7-09 states
/// it reproduces IAPWS-95 within IAPWS-95's own uncertainty in the
/// oceanographic range (0–40 °C, p to 100 MPa); the bounds below are the
/// pre-registered acceptance thresholds (ρ: 1e-6 relative, c_p: 1e-4
/// relative, w: 5e-5 relative), well inside IAPWS-95's uncertainty there
/// (ρ ~1e-6..1e-5, c_p ~1e-3, w ~5e-4).
#[test]
fn pure_water_matches_iapws95() {
    let (mut drho, mut dcp, mut dw) = (0.0f64, 0.0f64, 0.0f64);
    for tc in [0.0, 5.0, 10.0, 20.0, 30.0, 40.0] {
        for pm in [0.101325, 1.0, 10.0, 50.0, 100.0] {
            let (t, p) = (tc + CELSIUS_ZERO, pm * 1e6);
            let a = seawater::state_si(0.0, t, p);
            let b = WATER.state_tp(tk(t), pa(p)).unwrap();
            let rel = |x: f64, y: f64| ((x - y) / y).abs();
            drho = drho.max(rel(
                a.density().get::<kilogram_per_cubic_meter>(),
                b.density().get::<kilogram_per_cubic_meter>(),
            ));
            dcp = dcp.max(rel(
                a.isobaric_heat_capacity()
                    .get::<joule_per_kilogram_kelvin>(),
                b.isobaric_heat_capacity()
                    .get::<joule_per_kilogram_kelvin>(),
            ));
            dw = dw.max(rel(
                a.sound_speed().get::<meter_per_second>(),
                b.speed_of_sound().get::<meter_per_second>(),
            ));
        }
    }
    eprintln!("IAPWS-09 vs IAPWS-95: rho {drho:.2e}, cp {dcp:.2e}, w {dw:.2e}");
    assert!(drho < 1e-6, "rho {drho:e}");
    assert!(dcp < 1e-4, "cp {dcp:e}");
    assert!(dw < 5e-5, "w {dw:e}");
}

/// Every analytic derivative against a central difference of the one
/// below it (second-order, relative steps), across the ocean grid.
#[test]
fn derivatives_match_finite_differences() {
    let mut worst = 0.0f64;
    let mut check = |what: &str, analytic: f64, fd: f64, scale: f64| {
        let e = (analytic - fd).abs() / scale.max(analytic.abs());
        worst = worst.max(e);
        assert!(e < 1e-6, "{what}: analytic {analytic:e}, fd {fd:e}");
    };
    for (s, t, p) in ocean_grid() {
        if s == 0.0 {
            continue; // g_S diverges at S_A = 0
        }
        let d = gibbs_si(s, t, p);
        let (hs, ht, hp) = (s * 1e-4, 1e-3, 1e3);
        let ds = |f: fn(&GibbsDerivatives) -> f64| {
            (f(&gibbs_si(s + hs, t, p)) - f(&gibbs_si(s - hs, t, p))) / (2.0 * hs)
        };
        let dt = |f: fn(&GibbsDerivatives) -> f64| {
            (f(&gibbs_si(s, t + ht, p)) - f(&gibbs_si(s, t - ht, p))) / (2.0 * ht)
        };
        let dp = |f: fn(&GibbsDerivatives) -> f64| {
            (f(&gibbs_si(s, t, p + hp)) - f(&gibbs_si(s, t, p - hp))) / (2.0 * hp)
        };
        check("g_s", d.g_s, ds(|d| d.g), 1.0);
        check("g_t", d.g_t, dt(|d| d.g), 1.0);
        check("g_p", d.g_p, dp(|d| d.g), 1e-3);
        check("g_ss", d.g_ss, ds(|d| d.g_s), 1.0);
        check("g_st", d.g_st, dt(|d| d.g_s), 1.0);
        check("g_sp", d.g_sp, dp(|d| d.g_s), 1e-6);
        check("g_tt", d.g_tt, dt(|d| d.g_t), 1.0);
        check("g_tp", d.g_tp, dp(|d| d.g_t), 1e-9);
        check("g_pp", d.g_pp, dp(|d| d.g_p), 1e-15);
        // 75-term: α^Θ, β^Θ and ∂v/∂p against differences of v.
        let ct = seawater::conservative_temperature_si(s, t, p).unwrap();
        let r = roquet::specvol_si(s, ct, p);
        let v = |s: f64, c: f64, p: f64| roquet::specvol_si(s, c, p).v;
        check(
            "v_s",
            r.v_s,
            (v(s + hs, ct, p) - v(s - hs, ct, p)) / (2.0 * hs),
            1e-6,
        );
        check(
            "v_ct",
            r.v_ct,
            (v(s, ct + ht, p) - v(s, ct - ht, p)) / (2.0 * ht),
            1e-9,
        );
        check(
            "v_p",
            r.v_p,
            (v(s, ct, p + hp) - v(s, ct, p - hp)) / (2.0 * hp),
            1e-15,
        );
    }
    eprintln!("worst relative FD mismatch {worst:.2e}");
}

/// The exact Gibbs-function properties against the GSW toolbox on the
/// outer IAPWS-08 range (S_A to 120 g/kg, t to 79 °C at the surface),
/// which the check casts do not reach. Same formulation, so agreement is
/// to rounding.
#[test]
fn extended_range_matches_gsw() {
    let data = rows(include_str!("data/teos10_gsw_extended.csv"));
    assert!(data.len() >= 30);
    for r in data {
        let (s, t, p) = (
            r[0] * 1e-3,
            r[1] + CELSIUS_ZERO,
            r[2] * 1e4 + STANDARD_PRESSURE,
        );
        let st = seawater::state(mf(s), tk(t), pa(p)).unwrap();
        let rel = |x: f64, y: f64| ((x - y) / y).abs();
        assert!(rel(st.density().get::<kilogram_per_cubic_meter>(), r[3]) < 1e-12);
        assert!(
            rel(
                st.isobaric_heat_capacity()
                    .get::<joule_per_kilogram_kelvin>(),
                r[4]
            ) < 1e-11
        );
        assert!(rel(st.sound_speed().get::<meter_per_second>(), r[5]) < 1e-11);
        assert!((st.enthalpy().get::<joule_per_kilogram>() - r[6]).abs() < 1e-7);
        assert!((st.entropy().get::<joule_per_kilogram_kelvin>() - r[7]).abs() < 1e-9);
        let ct = st.conservative_temperature().unwrap().get::<kelvin>() - CELSIUS_ZERO;
        assert!((ct - r[8]).abs() < 1e-9, "CT {ct} vs {}", r[8]);
    }
}

/// Air-free freezing temperature against GSW (`gsw_t_freezing` with
/// saturation_fraction = 0), which solves the same equal-chemical-
/// potential condition with the same ice and seawater Gibbs functions.
#[test]
fn freezing_temperature_matches_gsw() {
    let mut worst = 0.0f64;
    for r in rows(include_str!("data/teos10_gsw_freezing.csv")) {
        let (s, p) = (r[0] * 1e-3, r[1] * 1e4 + STANDARD_PRESSURE);
        let t = seawater::freezing_temperature(mf(s), pa(p))
            .unwrap()
            .get::<kelvin>()
            - CELSIUS_ZERO;
        worst = worst.max((t - r[2]).abs());
    }
    eprintln!("freezing: worst |t - gsw| = {worst:.2e} K");
    // GSW's own check-value accuracy for t_freezing is 2.7e-11..1e-10 K;
    // pre-registered bound 1e-9 K.
    assert!(worst < 1e-9);
}

/// At S_A = 0 seawater freezing is the ice Ih–liquid equilibrium. With
/// IAPWS-95 (phase module) and with IAPWS-09 (here) the melting points at
/// one atmosphere must agree within the IAPWS-09 fit error (~1e-5 K in
/// temperature terms; bound 2e-5 K). Both are ≈ 273.1525 K.
#[test]
fn freezing_at_zero_salinity_is_ice_melting() {
    let sea = seawater::freezing_temperature(mf(0.0), pa(STANDARD_PRESSURE))
        .unwrap()
        .get::<kelvin>();
    let ice95 = ice_liquid_equilibrium(pa(STANDARD_PRESSURE))
        .unwrap()
        .temperature()
        .get::<kelvin>();
    eprintln!("freezing S=0: IAPWS-09 {sea:.9} K, IAPWS-95 {ice95:.9} K");
    assert!((sea - ice95).abs() < 2e-5);
    // Air-free standard seawater at the surface freezes at −1.919 °C.
    let tf = seawater::freezing_temperature(mf(0.035_165_04), pa(STANDARD_PRESSURE))
        .unwrap()
        .get::<kelvin>()
        - CELSIUS_ZERO;
    assert!((tf + 1.919).abs() < 1e-3, "{tf}");
}

/// The 75-term density against the exact Gibbs-function density inside
/// the funnel. Roquet et al. (2015) built the fit to stay within the
/// uncertainty of the density data behind TEOS-10 (≈ 4 ppm, i.e. about
/// 0.004 kg/m³); that is the pre-registered bound.
#[test]
fn roquet_density_matches_gibbs_function_in_funnel() {
    let mut worst = 0.0f64;
    let mut n = 0;
    for sg in [0.0, 10.0, 20.0, 30.0, 33.0, 35.0, 37.0, 40.0, 42.0] {
        for ctc in [
            -2.0, 0.0, 2.0, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0, 35.0, 40.0,
        ] {
            for db in [
                0.0, 50.0, 200.0, 500.0, 1000.0, 2000.0, 4000.0, 6000.0, 8000.0,
            ] {
                let (s, ct, p) = (sg * 1e-3, ctc + CELSIUS_ZERO, STANDARD_PRESSURE + db * 1e4);
                if !roquet::in_funnel(s, ct, p) {
                    continue;
                }
                let t = seawater::temperature_from_conservative_si(s, ct, p).unwrap();
                let exact = seawater::state_si(s, t, p)
                    .density()
                    .get::<kilogram_per_cubic_meter>();
                worst = worst.max((roquet::density_si(s, ct, p) - exact).abs());
                n += 1;
            }
        }
    }
    eprintln!("75-term vs exact over {n} funnel points: max |drho| = {worst:.2e} kg/m3");
    assert!(n > 200);
    assert!(worst < 4e-3);
}

/// t → Θ → t and t → θ → t round trips.
#[test]
fn temperature_conversions_round_trip() {
    for (s, t, p) in ocean_grid() {
        let ct = seawater::conservative_temperature_si(s, t, p).unwrap();
        let back = seawater::temperature_from_conservative_si(s, ct, p).unwrap();
        assert!((back - t).abs() < 1e-10, "{s} {t} {p}: {back}");
        let th = seawater::potential_temperature_si(s, t, p, STANDARD_PRESSURE).unwrap();
        let back = seawater::potential_temperature_si(s, th, STANDARD_PRESSURE, p).unwrap();
        assert!((back - t).abs() < 1e-10);
        // At the surface θ = t. Θ − θ stays within a few kelvin (largest,
        // about 2 K, for warm fresh water).
        if p == STANDARD_PRESSURE {
            assert!((th - t).abs() < 1e-12);
        }
        assert!((ct - th).abs() < 2.5, "{s} {t} {p}: CT-theta {}", ct - th);
    }
    // IAPWS-08 fixes h = s = 0 for standard seawater (S_SO, 0 °C, p₀)
    // with the IAPWS-95 water part (Table 8a), so Θ = 0 °C there. With the
    // IAPWS-09 polynomial h differs by its fit error (≈ 3e-4 J/kg here),
    // i.e. Θ by ≈ 1e-7 K; bound 1e-6 K.
    let ct = seawater::conservative_temperature_si(0.035_165_04, CELSIUS_ZERO, STANDARD_PRESSURE)
        .unwrap();
    assert!((ct - CELSIUS_ZERO).abs() < 1e-6, "{ct}");
}

#[test]
fn buoyancy_sign_and_scale() {
    let g = Acceleration::new::<meter_per_second_squared>(9.81);
    let s = mf(0.035);
    let p = pa(STANDARD_PRESSURE);
    let rho0 = roquet::density(s, tk(CELSIUS_ZERO + 10.0), p).unwrap();
    // Warmer water is lighter: positive buoyancy, b ≈ g α ΔΘ.
    let b = seawater::buoyancy(s, tk(CELSIUS_ZERO + 11.0), p, rho0, g)
        .unwrap()
        .get::<meter_per_second_squared>();
    let (_, alpha, _) = roquet::density_alpha_beta(s, tk(CELSIUS_ZERO + 10.5), p).unwrap();
    let approx = 9.81 * alpha.get::<per_kelvin>();
    assert!(
        b > 0.0 && ((b - approx) / approx).abs() < 1e-2,
        "{b} {approx}"
    );
    // Saltier water is heavier.
    let b = seawater::buoyancy(mf(0.036), tk(CELSIUS_ZERO + 10.0), p, rho0, g)
        .unwrap()
        .get::<meter_per_second_squared>();
    assert!(b < 0.0);
}

#[test]
fn validity_is_enforced() {
    let p = pa(STANDARD_PRESSURE);
    assert!(seawater::state(mf(0.2), tk(280.0), p).is_err());
    assert!(seawater::state(mf(0.035), tk(250.0), p).is_err());
    assert!(seawater::state(mf(0.035), tk(280.0), pa(2.0e8)).is_err());
    assert!(roquet::density(mf(0.05), tk(280.0), p).is_err());
    assert!(roquet::density(mf(0.035), tk(330.0), p).is_err());
    assert!(!roquet::in_funnel(
        0.035,
        280.0,
        STANDARD_PRESSURE + 9000.0e4
    ));
    assert!(roquet::in_funnel(
        0.035,
        280.0,
        STANDARD_PRESSURE + 1000.0e4
    ));
}

#[test]
fn reference_salinity_from_practical() {
    // S_P = 35 ↔ S_R = S_SO = 35.165 04 g/kg by definition.
    let sr = seawater::reference_salinity_from_practical(35.0).get::<ratio>();
    assert!((sr - 0.035_165_04).abs() < 1e-17);
}
