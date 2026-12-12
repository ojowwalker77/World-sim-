//! HITRAN line data, partition sums and line-by-line cross sections against
//! HAPI (the HITRAN reference code) and exact identities.

use worldsim_radiation::hitran::*;
use worldsim_radiation::lbl::*;

#[test]
fn partition_sums_match_hapi_tips_2025() {
    for l in include_str!("data/tips_hapi_check.txt")
        .lines()
        .filter(|l| !l.starts_with('#'))
    {
        let f: Vec<&str> = l.split_whitespace().collect();
        let (m, i): (u8, u8) = (f[0].parse().unwrap(), f[1].parse().unwrap());
        let (t, q): (f64, f64) = (f[2].parse().unwrap(), f[3].parse().unwrap());
        let ours = isotopologue(m, i).unwrap().partition_sum(t);
        assert!(
            ((ours - q) / q).abs() < 1e-13,
            "M={m} I={i} T={t}: {ours} vs {q}"
        );
    }
}

/// Molar masses agree with the sum of atomic masses of the isotopes and
/// abundances of each molecule sum to (nearly) one.
#[test]
fn isotopologue_table_is_consistent() {
    // ¹H₂¹⁶O: 2 × 1.00782503207 + 15.99491461956 u (AME2003, as HITRAN).
    let h2o = isotopologue(molecule::H2O, 1).unwrap();
    assert!((h2o.molar_mass * 1e3 - (2.0 * 1.007_825_032_07 + 15.994_914_619_56)).abs() < 1e-5);
    for m in [1u8, 2, 3, 4, 5, 6, 7, 22] {
        let total: f64 = isotopologues()
            .iter()
            .filter(|x| x.molecule == m)
            .map(|x| x.abundance)
            .sum();
        // HITRAN's rounded abundances sum to 1 within 10⁻⁶ (H₂O: 1 + 4.7·10⁻⁷).
        assert!(
            total > 0.999 && total < 1.0 + 1e-6,
            "molecule {m}: Σ abundance = {total}"
        );
    }
}

fn synthetic() -> Vec<Line> {
    parse_par(include_str!("data/synthetic_lines.par")).unwrap()
}

#[test]
fn par_records_parse_in_si() {
    let lines = synthetic();
    assert_eq!(lines.len(), 7);
    let l = lines[1];
    assert_eq!((l.molecule, l.iso), (1, 1));
    assert!((l.nu - 100_321.5).abs() < 1e-9);
    assert!((l.sw - 1.1e-22).abs() < 1e-36);
    assert!((l.gamma_air - 0.082 * 100.0 / 101_325.0).abs() < 1e-18);
    assert!((l.elower - 150_000.0).abs() < 1e-9);
    assert!((l.delta_air + 0.008 * 100.0 / 101_325.0).abs() < 1e-18);
    // Errors are reported with their line number.
    let bad = format!(
        "{}\n{}",
        include_str!("data/synthetic_lines.par")
            .lines()
            .next()
            .unwrap(),
        "short"
    );
    let err = parse_par(&bad).unwrap_err();
    assert_eq!(err.line, 2);
}

/// At the reference temperature the intensity is the catalogue value, and
/// the temperature scaling is the product of its three factors.
#[test]
fn intensity_temperature_dependence() {
    let l = synthetic()[1];
    assert!(((l.intensity(T_REF) - l.sw) / l.sw).abs() < 1e-14);
    let t = 220.0;
    let iso = l.isotopologue();
    let c2 = worldsim_constants::exact::second_radiation_constant();
    let expected = l.sw * iso.partition_sum(296.0) / iso.partition_sum(t)
        * (-c2 * l.elower / t).exp()
        / (-c2 * l.elower / 296.0).exp()
        * (1.0 - (-c2 * l.nu / t).exp())
        / (1.0 - (-c2 * l.nu / 296.0).exp());
    assert!(((l.intensity(t) - expected) / expected).abs() < 1e-13);
}

/// Cross sections agree with HAPI 1.3.0.0 (run with CODATA constants) for
/// four atmospheric states from 1 atm to 1 hPa, with self-broadening.
/// HAPI's Voigt (its pCqSDHC routine, Tran, Ngo & Hartmann, JQSRT 129, 199
/// (2013)) differs from mpmath by up to 2.4·10⁻⁵ relative near line
/// centres (checked for these parameters), while ours matches mpmath to
/// 2·10⁻¹⁴ (lineshape tests); the tolerance is therefore 4·10⁻⁵ of the local
/// value plus 10⁻⁶ of the peak (the latter covers lines that fall in or out
/// at exactly the 25 cm⁻¹ cut, which HAPI measures from the unshifted
/// centre).
#[test]
fn cross_sections_match_hapi() {
    let lines = synthetic();
    let text = include_str!("data/lbl_hapi_reference.txt");
    let mut rows = text.lines().filter(|l| !l.starts_with('#')).peekable();
    let mut cases = 0;
    while let Some(head) = rows.next() {
        let f: Vec<&str> = head.split_whitespace().collect();
        assert_eq!(f[0], "case");
        let t: f64 = f[1].parse().unwrap();
        let p = f[2].parse::<f64>().unwrap() * P_REF;
        let x: f64 = f[3].parse().unwrap();
        let n: usize = f[4].parse().unwrap();
        let mut grid = Vec::with_capacity(n);
        let mut reference = Vec::with_capacity(n);
        for _ in 0..n {
            let v: Vec<f64> = rows
                .next()
                .unwrap()
                .split_whitespace()
                .map(|s| s.parse().unwrap())
                .collect();
            grid.push(v[0] * 100.0);
            reference.push(v[1] * 1e-4);
        }
        let mut ours = vec![0.0; n];
        let cond = Conditions {
            temperature: t,
            pressure: p,
            partial_pressure: x * p,
        };
        add_cross_section(&lines, cond, Wings::cut(25.0), &grid, &mut ours);
        let peak = reference.iter().cloned().fold(0.0, f64::max);
        let mut worst: f64 = 0.0;
        for k in 0..n {
            let err = (ours[k] - reference[k]).abs();
            worst = worst.max(err / (4e-5 * reference[k] + 1e-6 * peak));
        }
        assert!(
            worst <= 1.0,
            "T={t} p={p}: worst error {worst} of tolerance"
        );
        cases += 1;
    }
    assert_eq!(cases, 4);
}

/// The integral of a line's cross section over wavenumber is its intensity
/// (profile normalisation), up to the part beyond the wing cut-off.
#[test]
fn integrated_cross_section_is_line_intensity() {
    let line = synthetic()[3];
    let cond = Conditions {
        temperature: 250.0,
        pressure: 20_000.0,
        partial_pressure: 0.0,
    };
    let center = line.center(cond.pressure, cond.partial_pressure);
    let step = 0.05; // m⁻¹ (5e-4 cm⁻¹), well below the line widths here
    let n = (2.0 * 2500.0 / step) as usize;
    let grid: Vec<f64> = (0..n)
        .map(|i| center - 2500.0 + (i as f64 + 0.5) * step)
        .collect();
    let mut s = vec![0.0; n];
    add_cross_section(&[line], cond, Wings::cut(25.0), &grid, &mut s);
    let integral: f64 = s.iter().sum::<f64>() * step;
    let gamma = line.lorentz_hwhm(cond.temperature, cond.pressure, 0.0);
    // Lorentzian area beyond ±25 cm⁻¹.
    let beyond = 1.0 - 2.0 / std::f64::consts::PI * (2500.0 / gamma).atan();
    let expected = line.intensity(cond.temperature) * (1.0 - beyond);
    assert!(
        ((integral - expected) / expected).abs() < 1e-6,
        "{integral} vs {expected}"
    );
}

/// With the pedestal removed the cross section is continuous (zero) at the
/// cut-off and everywhere below the plain-cut value by exactly the pedestal.
#[test]
fn pedestal_subtraction() {
    let line = synthetic()[0];
    let cond = Conditions {
        temperature: 280.0,
        pressure: 90_000.0,
        partial_pressure: 1_000.0,
    };
    let c = line.center(cond.pressure, cond.partial_pressure);
    let grid = [c - 2499.0, c - 100.0, c, c + 1000.0, c + 2499.999];
    let (mut a, mut b) = ([0.0; 5], [0.0; 5]);
    add_cross_section(&[line], cond, Wings::cut(25.0), &grid, &mut a);
    add_cross_section(&[line], cond, Wings::cut_with_pedestal(), &grid, &mut b);
    let d0 = a[0] - b[0];
    for k in 0..5 {
        assert!(((a[k] - b[k]) - d0).abs() < 1e-12 * a[k].abs() + 1e-9 * d0);
    }
    assert!(b[4].abs() < 1e-3 * d0, "continuous at the cut: {}", b[4]);
}
