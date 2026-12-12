//! Optical data and Fresnel equations against published values.

use worldsim_render::optics::*;
use worldsim_render::spectrum::*;
use worldsim_units::prelude::*;
use worldsim_units::si::{
    mass_density::kilogram_per_cubic_meter, pressure::pascal, thermodynamic_temperature::kelvin,
};

fn close(a: f64, b: f64, tol: f64, what: &str) {
    assert!((a - b).abs() <= tol, "{what}: {a} vs {b} (tol {tol})");
}

#[test]
fn r9_97_check_values() {
    // Check values printed with the IAPWS R9-97 implementation of the
    // `iapws` package 1.5.5 (docstring of iapws._iapws._Refractive).
    let n = water_refractive_index_r9_97(
        MassDensity::new::<kilogram_per_cubic_meter>(997.047435),
        ThermodynamicTemperature::new::<kelvin>(298.15),
        226.5,
    );
    close(n, 1.392_778_24, 1e-8, "liquid, 226.5 nm");
    let n = water_refractive_index_r9_97(
        MassDensity::new::<kilogram_per_cubic_meter>(30.475_853_4),
        ThermodynamicTemperature::new::<kelvin>(773.15),
        589.3,
    );
    close(n, 1.009_493_07, 1e-8, "steam, 589.3 nm");
}

#[test]
fn water_at_one_atmosphere_from_iapws95() {
    // Oracle: tools/oracles/render_optics.py (iapws 1.5.5: IAPWS95 density
    // and _Refractive), 1 atm.
    let cases = [
        (
            283.15,
            999.702_470_19,
            [1.344_303_279_6, 1.334_062_869_8, 1.331_220_238_8],
        ),
        (
            293.15,
            998.207_150_47,
            [1.343_559_786_0, 1.333_349_135_4, 1.330_519_282_9],
        ),
        (
            298.15,
            997.047_636_76,
            [1.343_048_916_2, 1.332_858_258_4, 1.330_036_196_8],
        ),
    ];
    for (t, rho, n) in cases {
        let w = Water::new(
            ThermodynamicTemperature::new::<kelvin>(t),
            Pressure::new::<pascal>(101_325.0),
        );
        close(
            w.density.get::<kilogram_per_cubic_meter>(),
            rho,
            1e-6,
            "IAPWS-95 density",
        );
        for (l, nn) in [400.0, 589.3, 700.0].into_iter().zip(n) {
            let direct = water_refractive_index_r9_97(w.density, w.temperature, l);
            close(direct, nn, 1e-9, "R9-97 on IAPWS-95 density");
            // The 5-nm table interpolates n(λ) to < 2e-6.
            close(w.refractive_index.at(l), nn, 2e-6, "tabulated n(λ)");
        }
    }
}

#[test]
fn pope_fry_values() {
    let a = pure_water_absorption();
    // Rows of the table, converted from cm⁻¹ to m⁻¹.
    close(a.at(450.0), 0.009_22, 1e-12, "450 nm");
    close(a.at(550.0), 0.0565, 1e-12, "550 nm");
    close(a.at(650.0), 0.34, 1e-12, "650 nm");
}

#[test]
fn fresnel_dielectric_identities() {
    let n = 1.333;
    // Normal incidence: ((n − 1)/(n + 1))².
    close(
        fresnel_dielectric(1.0, 1.0, n),
        ((n - 1.0) / (n + 1.0)).powi(2),
        1e-15,
        "normal",
    );
    // Brewster angle: r_p = 0, so R = r_s² / 2.
    let tb = n.atan();
    let ci = tb.cos();
    let ct = (1.0 - (tb.sin() / n).powi(2)).sqrt();
    let rs = (ci - n * ct) / (ci + n * ct);
    close(
        fresnel_dielectric(ci, 1.0, n),
        0.5 * rs * rs,
        1e-15,
        "Brewster",
    );
    // Grazing incidence reflects everything; reciprocity of R for the same ray pair.
    close(fresnel_dielectric(0.0, 1.0, n), 1.0, 1e-15, "grazing");
    let (ci, sin_t) = (0.6_f64, (1.0 - 0.36_f64).sqrt() / n);
    let ct = (1.0 - sin_t * sin_t).sqrt();
    close(
        fresnel_dielectric(ci, 1.0, n),
        fresnel_dielectric(ct, n, 1.0),
        1e-14,
        "reciprocity",
    );
    // Total internal reflection beyond the critical angle.
    let c_crit = (1.0 - 1.0 / (n * n)).sqrt();
    assert_eq!(fresnel_dielectric(c_crit * 0.99, n, 1.0), 1.0);
}

#[test]
fn fresnel_conductor_limits() {
    // k = 0 reduces to the dielectric formula.
    for c in [0.05, 0.3, 0.7, 1.0] {
        close(
            fresnel_conductor(c, 1.5, 0.0),
            fresnel_dielectric(c, 1.0, 1.5),
            1e-14,
            "k=0",
        );
    }
    // Normal incidence: ((n−1)² + k²)/((n+1)² + k²); gold at 659.5 nm (J&C row).
    let (n, k) = gold().at(659.5);
    close(n, 0.14, 1e-12, "J&C n");
    close(k, 3.697, 1e-12, "J&C k");
    let r0 = ((n - 1.0).powi(2) + k * k) / ((n + 1.0).powi(2) + k * k);
    close(
        fresnel_conductor(1.0, n, k),
        r0,
        1e-14,
        "gold normal incidence",
    );
    assert!(r0 > 0.95, "gold reflects red light strongly: {r0}");
    let (nb, kb) = gold().at(450.9);
    let rb = ((nb - 1.0).powi(2) + kb * kb) / ((nb + 1.0).powi(2) + kb * kb);
    assert!(rb < 0.45, "and blue light weakly: {rb}");
}

#[test]
fn bk7_catalogue_indices() {
    // SCHOTT data sheet N-BK7: n_F, n_d, n_C.
    close(bk7_refractive_index(486.1327), 1.52238, 1e-5, "n_F");
    close(bk7_refractive_index(587.5618), 1.51680, 1e-5, "n_d");
    close(bk7_refractive_index(656.2725), 1.51432, 1e-5, "n_C");
}

#[test]
fn cie1931_equal_energy_white() {
    let o = cie1931();
    // ∫x̄ = ∫ȳ = ∫z̄ for the CIE 1931 observer; the full 1-nm table sums
    // (360–830 nm) are 106.865, 106.857, 106.892. The renderer's range
    // 380–720 nm keeps all but 0.1 %.
    let [x, y, z] = o.integrate(|_| 1.0);
    close(y, 106.857, 0.15, "∫ȳ");
    let (cx, cy) = (x / (x + y + z), y / (x + y + z));
    close(cx, 1.0 / 3.0, 1e-3, "x of illuminant E");
    close(cy, 1.0 / 3.0, 1e-3, "y of illuminant E");
    // Peak of V(λ) = 1 at 555 nm.
    close(o.y.at(555.0), 1.0, 1e-3, "V(555)");
}

#[test]
fn srgb_matrix_maps_d65_white_to_equal_rgb() {
    // D65 white point (CIE 015:2018) XYZ = (0.95047, 1, 1.08883) → (1, 1, 1).
    let rgb = xyz_to_linear_srgb([0.950_47, 1.0, 1.088_83]);
    for c in rgb {
        close(c, 1.0, 1e-3, "sRGB white");
    }
    close(srgb_encode(1.0), 1.0, 1e-12, "encode 1");
    close(srgb_encode(0.002), 12.92 * 0.002, 1e-15, "linear toe");
}

#[test]
fn colorchecker_patches_are_measured_rows() {
    let b = colorchecker("black 2 (1.5 D)");
    let w = colorchecker("white 9.5 (.05 D)");
    for l in [450.0, 550.0, 700.0] {
        assert!(b.at(l) < 0.05 && w.at(l) > 0.8);
    }
    close(
        colorchecker("dark skin").at(380.0),
        0.055,
        1e-12,
        "first value",
    );
}

#[test]
fn mie_matches_miepython() {
    use num_complex::Complex64;
    use worldsim_render::mie::mie;
    // Oracle: miepython 3.4.0 efficiencies_mx(m, x) -> (qext, qsca, qback, g)
    // (tools/oracles/render_optics.py), to 1e-9.
    for (m, x, qext, qsca, g) in ORACLE_MIE {
        let r = mie(x, Complex64::new(m.0, m.1), &[1.0, -1.0]);
        close(r.q_ext, qext, 1e-9 * qext, "Qext");
        close(r.q_sca, qsca, 1e-9 * qsca, "Qsca");
        close(r.g, g, 1e-9, "g");
    }
}
/// (m = n − ik as (n, k), size parameter x, Q_ext, Q_sca, g).
type MieCase = ((f64, f64), f64, f64, f64, f64);
const ORACLE_MIE: [MieCase; 6] = [
    (
        (1.55, 0.0),
        3.0,
        3.7022013474601443,
        3.7022013474601443,
        0.7078636530707855,
    ),
    (
        (1.4, 0.009),
        0.5,
        0.02037028156450208,
        0.009700319049051456,
        0.04681250054482687,
    ),
    (
        (1.4, 0.009),
        10.0,
        1.835090513264219,
        1.4723610501786777,
        0.6352696717725052,
    ),
    (
        (1.4, 0.009),
        150.0,
        2.06835026694371,
        1.1160589258563691,
        0.9618137306718066,
    ),
    (
        (1.33, 0.0),
        1000.0,
        2.016578312848162,
        2.016578312848162,
        0.8830931644382335,
    ),
    (
        (1.5, 0.1),
        25.0,
        2.224327902550022,
        1.1536766126328084,
        0.9452347485945003,
    ),
];

#[test]
fn aerosol_mie_reproduces_aeronet_retrievals() {
    use worldsim_render::aerosol::{gsfc, PARIS};
    // Dubovik et al. (2002) Table 1: the retrieved single-scattering albedo
    // and asymmetry parameter at 440 and 670 nm (with their std devs) must
    // follow from the retrieved size distribution and refractive index.
    for (name, model, tau, w, g, sw, sg) in [
        // ω0, n and k are tabulated for τ(440) ≥ 0.4 (table footnote).
        ("Paris", PARIS, 0.5, [0.94, 0.93], [0.68, 0.61], 0.03, 0.07),
        (
            "GSFC",
            gsfc(0.5),
            0.5,
            [0.98, 0.97],
            [0.68, 0.59],
            0.02,
            0.08,
        ),
    ] {
        let mut taus = Vec::new();
        for (j, l) in [440.0, 670.0].into_iter().enumerate() {
            let o = model.optics(tau, l, 160);
            assert!(
                (o.omega0 - w[j]).abs() <= sw,
                "{name} ω0({l}) = {} vs {}",
                o.omega0,
                w[j]
            );
            assert!(
                (o.g - g[j]).abs() <= sg,
                "{name} g({l}) = {} vs {}",
                o.g,
                g[j]
            );
            // Phase function normalised and consistent with g.
            let n = 20000;
            let (mut norm, mut mean) = (0.0, 0.0);
            for i in 0..n {
                let th = std::f64::consts::PI * (i as f64 + 0.5) / n as f64;
                let dw = 2.0 * std::f64::consts::PI * th.sin() * std::f64::consts::PI / n as f64;
                norm += o.phase(th.cos()) * dw;
                mean += o.phase(th.cos()) * th.cos() * dw;
            }
            close(norm, 1.0, 5e-3, "∫P dΩ");
            close(mean, o.g, 5e-3, "⟨cos Θ⟩");
            taus.push(o.tau_ext);
        }
        // The size distribution belongs to τ(440): Mie must give it back
        // (within the spread of the regressions in Table 1, ~30 %), and the
        // Ångström exponent must lie in the site's observed range 1.2–2.5.
        assert!(
            (taus[0] / tau - 1.0).abs() < 0.3,
            "{name} τ(440) = {} vs {tau}",
            taus[0]
        );
        let alpha = -(taus[0] / taus[1]).ln() / (440.0f64 / 670.0).ln();
        assert!((1.2..=2.5).contains(&alpha), "{name} Ångström {alpha}");
    }
}
