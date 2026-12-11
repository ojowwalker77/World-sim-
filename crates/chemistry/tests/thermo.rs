//! Thermochemistry verification: the polynomials against Cantera reading
//! the same data, and against the NIST-JANAF tables (independent data).

use worldsim_chemistry::Mechanism;
use worldsim_units::prelude::ThermodynamicTemperature;
use worldsim_units::si::{
    molar_energy::kilojoule_per_mole, molar_heat_capacity::joule_per_kelvin_mole,
    thermodynamic_temperature::kelvin,
};

#[test]
fn polynomials_match_cantera_for_all_gri30_species() {
    let m = Mechanism::gri30();
    let text = include_str!("data/thermo_cantera.txt");
    let mut n = 0;
    for line in text.lines().filter(|l| !l.starts_with('#')) {
        let w: Vec<&str> = line.split_whitespace().collect();
        let k = m.species_index(w[0]).unwrap();
        let v: Vec<f64> = w[1..].iter().map(|s| s.parse().unwrap()).collect();
        let (t, cp, h, s) = (v[0], v[1], v[2], v[3]);
        let th = &m.species[k].thermo;
        // Same coefficients, same formulas: agreement to rounding.
        assert!(
            (th.cp_r(t) - cp).abs() < 1e-12 * cp.abs().max(1.0),
            "{} cp at {t}",
            w[0]
        );
        assert!(
            (th.h_rt(t) - h).abs() < 1e-12 * h.abs().max(1.0),
            "{} h at {t}",
            w[0]
        );
        assert!(
            (th.s_r(t) - s).abs() < 1e-12 * s.abs().max(1.0),
            "{} s at {t}",
            w[0]
        );
        n += 1;
    }
    assert_eq!(n, 53 * 11);
}

/// Selected rows of the NIST-JANAF Thermochemical Tables, 4th ed.
/// (M. W. Chase Jr., J. Phys. Chem. Ref. Data Monograph 9, 1998), from
/// <https://janaf.nist.gov/tables/>, retrieved 2026-12-11. Columns: T (K),
/// c°ₚ (J/K/mol), S° (J/K/mol), H° − H°(298.15 K) (kJ/mol).
/// JANAF's standard state is p° = 1 bar.
const JANAF: &[(&str, &str, [[f64; 4]; 6])] = &[
    (
        "H2O",
        "H-064",
        [
            [300.0, 33.596, 189.042, 0.062],
            [500.0, 35.226, 206.534, 6.925],
            [1000.0, 41.268, 232.738, 26.000],
            [1500.0, 47.090, 250.620, 48.151],
            [2000.0, 51.180, 264.769, 72.790],
            [3000.0, 55.748, 286.504, 126.549],
        ],
    ),
    (
        "O2",
        "O-029",
        [
            [300.0, 29.385, 205.329, 0.054],
            [500.0, 31.091, 220.693, 6.084],
            [1000.0, 34.870, 243.578, 22.703],
            [1500.0, 36.544, 258.068, 40.599],
            [2000.0, 37.741, 268.748, 59.175],
            [3000.0, 39.864, 284.466, 98.013],
        ],
    ),
    (
        "H2",
        "H-050",
        [
            [300.0, 28.849, 130.858, 0.053],
            [500.0, 29.260, 145.737, 5.882],
            [1000.0, 30.205, 166.216, 20.680],
            [1500.0, 32.298, 178.846, 36.290],
            [2000.0, 34.280, 188.418, 52.951],
            [3000.0, 37.087, 202.891, 88.740],
        ],
    ),
    (
        "CO2",
        "C-095",
        [
            [300.0, 37.221, 214.025, 0.069],
            [500.0, 44.627, 234.901, 8.305],
            [1000.0, 54.308, 269.299, 33.397],
            [1500.0, 58.379, 292.199, 61.705],
            [2000.0, 60.350, 309.293, 91.439],
            [3000.0, 62.229, 334.169, 152.852],
        ],
    ),
    (
        "N2",
        "N-023",
        [
            [300.0, 29.125, 191.789, 0.054],
            [500.0, 29.580, 206.739, 5.911],
            [1000.0, 32.697, 228.170, 21.463],
            [1500.0, 34.843, 241.880, 38.405],
            [2000.0, 35.971, 252.074, 56.137],
            [3000.0, 37.030, 266.891, 92.715],
        ],
    ),
    (
        "CO",
        "C-093",
        [
            [300.0, 29.142, 197.833, 0.054],
            [500.0, 29.794, 212.831, 5.931],
            [1000.0, 33.183, 234.538, 21.690],
            [1500.0, 35.217, 248.426, 38.850],
            [2000.0, 36.250, 258.714, 56.744],
            [3000.0, 37.217, 273.623, 93.546],
        ],
    ),
    (
        "O",
        "O-001",
        [
            [300.0, 21.901, 161.194, 0.041],
            [500.0, 21.257, 172.197, 4.343],
            [1000.0, 20.915, 186.790, 14.860],
            [1500.0, 20.845, 195.254, 25.296],
            [2000.0, 20.826, 201.247, 35.713],
            [3000.0, 20.937, 209.704, 56.574],
        ],
    ),
];

/// JANAF standard enthalpies of formation at 298.15 K (kJ/mol), same tables.
const JANAF_HF298: &[(&str, f64)] = &[
    ("H2O", -241.826),
    ("O2", 0.0),
    ("H2", 0.0),
    ("CO2", -393.522),
    ("N2", 0.0),
    ("CO", -110.527),
    ("O", 249.173),
];

#[test]
fn polynomials_agree_with_nist_janaf_tables() {
    let m = Mechanism::gri30();
    let t298 = ThermodynamicTemperature::new::<kelvin>(298.15);
    let mut worst = [0.0f64; 3];
    for (name, table, rows) in JANAF {
        let th = &m.species[m.species_index(name).unwrap()].thermo;
        let h298 = th.enthalpy(t298).get::<kilojoule_per_mole>();
        let hf = JANAF_HF298.iter().find(|x| x.0 == *name).unwrap().1;
        assert!(
            (h298 - hf).abs() < 0.1,
            "{name} ΔfH°(298) {h298} vs JANAF {hf}"
        );
        for row in rows {
            let t = ThermodynamicTemperature::new::<kelvin>(row[0]);
            let cp = th.cp(t).get::<joule_per_kelvin_mole>();
            let s = th.entropy(t).get::<joule_per_kelvin_mole>();
            let dh = th.enthalpy(t).get::<kilojoule_per_mole>() - h298;
            let e = [
                (cp - row[1]).abs() / row[1],
                (s - row[2]).abs() / row[2],
                (dh - row[3]).abs(),
            ];
            for i in 0..3 {
                worst[i] = worst[i].max(e[i]);
            }
            // The GRI-Mech fits and JANAF are independent evaluations of the
            // spectroscopic data. Measured disagreement over these rows: up
            // to 1000 K at most 0.17 % in c_p, 0.05 % in S and 0.013 kJ/mol
            // in H − H(298); above 1000 K at most 0.33 % in c_p (O₂ at
            // 3000 K), except H₂O, whose 1989 fit departs from JANAF by
            // 1.9 % in c_p, 0.17 % in S and 1.1 kJ/mol at 3000 K. The
            // bounds cover these with a small margin; an error in reading
            // or evaluating the polynomials would exceed them.
            let (tol_cp, tol_s, tol_h) = if row[0] <= 1000.0 {
                (2.5e-3, 6e-4, 0.02)
            } else {
                (2.0e-2, 2e-3, 1.2)
            };
            assert!(
                e[0] < tol_cp,
                "{name} ({table}) c_p at {}: {cp} vs {}",
                row[0],
                row[1]
            );
            assert!(
                e[1] < tol_s,
                "{name} ({table}) S at {}: {s} vs {}",
                row[0],
                row[2]
            );
            assert!(
                e[2] < tol_h,
                "{name} ({table}) ΔH at {}: {dh} vs {}",
                row[0],
                row[3]
            );
        }
    }
    eprintln!(
        "worst: rel c_p {:.2e}, rel S {:.2e}, ΔH {:.3} kJ/mol",
        worst[0], worst[1], worst[2]
    );
}

/// Evidence for the 1 bar standard state of the GRI-Mech 3.0 data: the
/// entropies match JANAF's 1 bar values much better than the 1 atm values
/// (S°(1 atm) = S°(1 bar) − R ln(1.01325 bar / 1 bar)).
#[test]
fn gri30_entropies_are_on_the_one_bar_standard_state() {
    let m = Mechanism::gri30();
    let shift = worldsim_constants::exact::molar_gas_constant() * (101_325.0f64 / 1e5).ln();
    let (mut d_bar, mut d_atm, mut n) = (0.0, 0.0, 0.0);
    // Species whose GRI fits come from 1989-or-later tables (N₂ "121286"
    // is an older fit and is left out of this check).
    for (name, _, rows) in JANAF.iter().filter(|j| j.0 != "N2") {
        let th = &m.species[m.species_index(name).unwrap()].thermo;
        for row in rows.iter().filter(|r| r[0] <= 2000.0) {
            let t = ThermodynamicTemperature::new::<kelvin>(row[0]);
            let s = th.entropy(t).get::<joule_per_kelvin_mole>();
            d_bar += (s - row[2]).abs();
            d_atm += (s - shift - row[2]).abs();
            n += 1.0;
        }
    }
    let (d_bar, d_atm) = (d_bar / n, d_atm / n);
    eprintln!("mean |ΔS|: 1 bar {d_bar:.4}, 1 atm {d_atm:.4} J/K/mol");
    assert!(d_bar < 0.02 && d_atm > 0.09, "1 bar {d_bar}, 1 atm {d_atm}");
    assert_eq!(m.reference_pressure, 1e5);
}
