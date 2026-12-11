//! M0 gate: the generated table matches the NIST file digit for digit, the
//! SI defining constants are exact, and the table is physically consistent.

use std::f64::consts::PI;
use worldsim_constants::{exact, get, si, Constant, CODATA_2022, CODATA_2022_LEN};

const RAW: &str = include_str!("../data/codata-2022-allascii.txt");

fn c(name: &str) -> &'static Constant {
    get(name).unwrap_or_else(|| panic!("missing {name:?}"))
}

/// Independent second parser: splits each data line on runs of 2+ spaces
/// instead of using fixed columns, and strips digit-group spaces and "...".
fn independent_parse() -> Vec<(String, String, String, String)> {
    let body = RAW.split_once("-----\n").map(|(_, b)| b).unwrap();
    let body = body.trim_start_matches('-').trim_start_matches('\n');
    body.lines()
        .filter(|l| !l.trim().is_empty())
        .map(|l| {
            let cols: Vec<&str> = l
                .split("  ")
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .collect();
            let clean = |s: &str| s.replace("...", "").replace(" e", "e").replace(' ', "");
            let name = cols[0].to_string();
            let value = clean(cols[1]);
            let unc = cols.get(2).map_or(String::new(), |s| s.to_string());
            let unit = cols.get(3).map_or(String::new(), |s| s.to_string());
            (name, value, unc, unit)
        })
        .collect()
}

#[test]
fn table_has_every_nist_entry() {
    let rows = independent_parse();
    assert_eq!(rows.len(), CODATA_2022_LEN);
    assert_eq!(CODATA_2022.len(), CODATA_2022_LEN);
    assert_eq!(CODATA_2022_LEN, 355);
}

#[test]
fn every_value_matches_the_nist_digits() {
    for ((name, value, unc, unit), k) in independent_parse().iter().zip(CODATA_2022) {
        assert_eq!(name, k.name);
        assert_eq!(value, k.value_text, "{name}");
        assert_eq!(unit, k.unit, "{name}");
        assert_eq!(k.value, value.parse::<f64>().unwrap(), "{name}");
        if unc == "(exact)" {
            assert!(k.exact && k.uncertainty == 0.0, "{name}");
        } else {
            let u: f64 = unc.replace(" e", "e").replace(' ', "").parse().unwrap();
            assert!(!k.exact && k.uncertainty == u && u > 0.0, "{name}");
        }
    }
}

#[test]
fn defining_constants_are_exact_and_match_the_table() {
    let defining = [
        ("hyperfine transition frequency of Cs-133", si::DELTA_NU_CS),
        ("speed of light in vacuum", si::C),
        ("Planck constant", si::H),
        ("elementary charge", si::E),
        ("Boltzmann constant", si::K),
        ("Avogadro constant", si::N_A),
        ("luminous efficacy", si::K_CD),
    ];
    for (name, v) in defining {
        let k = c(name);
        assert!(k.exact && !k.truncated, "{name}");
        assert_eq!(k.value, v, "{name}");
    }
}

/// Exact constants that NIST prints truncated must agree with our full
/// computation to within the last printed digit.
#[test]
fn exact_derived_constants_agree_with_truncated_listing() {
    let cases = [
        ("reduced Planck constant", exact::hbar()),
        ("molar gas constant", exact::molar_gas_constant()),
        ("Faraday constant", exact::faraday()),
        ("Stefan-Boltzmann constant", exact::stefan_boltzmann()),
        ("Josephson constant", exact::josephson()),
        ("von Klitzing constant", exact::von_klitzing()),
        (
            "second radiation constant",
            exact::second_radiation_constant(),
        ),
        ("mag. flux quantum", exact::flux_quantum()),
    ];
    for (name, full) in cases {
        let k = c(name);
        assert!(k.exact && k.truncated, "{name}");
        // NIST truncates (does not round) these, so full - printed is in [0, 1) digit.
        let diff = (full - k.value) / k.resolution;
        assert!(
            (-1e-6..1.0 + 1e-6).contains(&diff),
            "{name}: full {full:e}, listed {}, diff {diff} digits",
            k.value_text
        );
    }
}

/// Check that `computed` matches the listed value of `name`, allowing k = 3
/// times the propagated relative standard uncertainty of the inputs.
fn assert_consistent(name: &str, computed: f64, input_rel_u: f64) {
    let k = c(name);
    let rel = (computed - k.value).abs() / k.value.abs();
    let tol = 3.0 * input_rel_u.hypot(k.relative_uncertainty()) + 1e-15;
    assert!(
        rel <= tol,
        "{name}: computed {computed:e}, listed {:e}, rel diff {rel:e} > tol {tol:e}",
        k.value
    );
}

#[test]
fn electromagnetic_constants_are_consistent() {
    let alpha = c("fine-structure constant");
    let ua = alpha.relative_uncertainty();
    // mu0 = 2 alpha h / (e^2 c)  (SI 2019: mu0 is measured through alpha).
    let mu0 = 2.0 * alpha.value * si::H / (si::E * si::E * si::C);
    assert_consistent("vacuum mag. permeability", mu0, ua);
    // eps0 = 1 / (mu0 c^2)
    let eps0 = 1.0 / (c("vacuum mag. permeability").value * si::C * si::C);
    assert_consistent(
        "vacuum electric permittivity",
        eps0,
        c("vacuum mag. permeability").relative_uncertainty(),
    );
    // alpha = e^2 / (4 pi eps0 hbar c)
    let alpha_calc = si::E * si::E
        / (4.0 * PI * c("vacuum electric permittivity").value * exact::hbar() * si::C);
    assert_consistent(
        "fine-structure constant",
        alpha_calc,
        c("vacuum electric permittivity").relative_uncertainty(),
    );
    // inverse fine-structure constant
    assert_consistent("inverse fine-structure constant", 1.0 / alpha.value, ua);
}

#[test]
fn atomic_constants_are_consistent() {
    let alpha = c("fine-structure constant");
    let me = c("electron mass");
    let (ua, ume) = (alpha.relative_uncertainty(), me.relative_uncertainty());
    // R_inf = alpha^2 m_e c / (2 h)
    let r_inf = alpha.value.powi(2) * me.value * si::C / (2.0 * si::H);
    assert_consistent("Rydberg constant", r_inf, (2.0 * ua).hypot(ume));
    // a0 = hbar / (alpha m_e c)
    let a0 = exact::hbar() / (alpha.value * me.value * si::C);
    assert_consistent("Bohr radius", a0, ua.hypot(ume));
    // E_h = alpha^2 m_e c^2
    let eh = alpha.value.powi(2) * me.value * si::C * si::C;
    assert_consistent("Hartree energy", eh, (2.0 * ua).hypot(ume));
    // m_e c^2
    assert_consistent(
        "electron mass energy equivalent",
        me.value * si::C * si::C,
        ume,
    );
    // m_p / m_e
    let mp = c("proton mass");
    assert_consistent(
        "proton-electron mass ratio",
        mp.value / me.value,
        mp.relative_uncertainty().hypot(ume),
    );
}

#[test]
fn molar_constants_are_consistent() {
    // M_u = N_A m_u
    let mu = c("atomic mass constant");
    assert_consistent(
        "molar mass constant",
        si::N_A * mu.value,
        mu.relative_uncertainty(),
    );
    // Ideal-gas molar volume at 273.15 K, 100 kPa: V = R T / p (exact)
    let v = exact::molar_gas_constant() * 273.15 / 100_000.0;
    let k = c("molar volume of ideal gas (273.15 K, 100 kPa)");
    let diff = (v - k.value) / k.resolution;
    assert!((-1e-6..1.0 + 1e-6).contains(&diff), "diff {diff}");
}

#[test]
fn typed_constants_have_the_right_values() {
    use worldsim_constants::typed;
    assert_eq!(typed::speed_of_light().value, si::C);
    assert_eq!(typed::boltzmann().value, si::K);
    assert_eq!(typed::gravitation().value, 6.674_30e-11);
    assert_eq!(typed::electron_mass().value, 9.109_383_713_9e-31);
    assert_eq!(typed::standard_gravity().value, 9.806_65);
    assert_eq!(typed::standard_atmosphere().value, 101_325.0);
    assert_eq!(typed::standard_state_pressure().value, 100_000.0);
    let _ = (
        typed::planck(),
        typed::reduced_planck(),
        typed::elementary_charge(),
        typed::avogadro(),
        typed::molar_gas_constant(),
        typed::faraday(),
        typed::stefan_boltzmann(),
        typed::vacuum_permittivity(),
        typed::vacuum_permeability(),
        typed::proton_mass(),
        typed::neutron_mass(),
        typed::atomic_mass_constant(),
        typed::bohr_radius(),
        typed::rydberg(),
    );
}

#[test]
fn typed_constants_combine_dimensionally() {
    use worldsim_constants::typed;
    use worldsim_units::prelude::*;
    use worldsim_units::si::energy::joule;
    // E = m c^2 type-checks as an energy and matches the listed value.
    let e: Energy = typed::electron_mass() * typed::speed_of_light() * typed::speed_of_light();
    assert_consistent(
        "electron mass energy equivalent",
        e.get::<joule>(),
        c("electron mass").relative_uncertainty(),
    );
}
