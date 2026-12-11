//! IAPWS-95 against the computer-program verification tables of the
//! release IAPWS R6-95(2018): Table 6 (φ° and φʳ derivatives), Table 7
//! (single-phase states) and Table 8 (saturation). The tables print nine
//! significant digits; every value here must reproduce the printed value to
//! within one unit in the ninth digit.

use worldsim_thermo::iapws95::{self, WATER};
use worldsim_units::prelude::*;
use worldsim_units::si::{
    available_energy::joule_per_kilogram, compressibility_coefficient::per_pascal,
    mass_density::kilogram_per_cubic_meter, pressure::pascal,
    specific_heat_capacity::joule_per_kilogram_kelvin, thermodynamic_temperature::kelvin,
    velocity::meter_per_second,
};

fn tk(t: f64) -> ThermodynamicTemperature {
    ThermodynamicTemperature::new::<kelvin>(t)
}
fn rho(r: f64) -> MassDensity {
    MassDensity::new::<kilogram_per_cubic_meter>(r)
}

/// |got − table| ≤ one unit in the ninth significant digit of `table`.
#[track_caller]
fn digits9(what: &str, got: f64, table: f64) {
    let ulp9 = 10f64.powi(table.abs().log10().floor() as i32 - 8);
    assert!(
        (got - table).abs() <= ulp9,
        "{what}: got {got:.12e}, table {table:.9e} (diff {:.2e}, allowed {ulp9:.1e})",
        got - table
    );
}

#[test]
fn table6_helmholtz_derivatives_at_500k() {
    let s = WATER.state(tk(500.0), rho(838.025));
    let i = s.ideal_part();
    let r = s.residual_part();
    digits9("φ°", i.phi, 0.204797733e1);
    digits9("φ°_δ", i.d, 0.384236747);
    digits9("φ°_δδ", i.dd, -0.147637878);
    digits9("φ°_τ", i.t, 0.904611106e1);
    digits9("φ°_ττ", i.tt, -0.193249185e1);
    assert_eq!(i.dt, 0.0);
    digits9("φʳ", r.phi, -0.342693206e1);
    digits9("φʳ_δ", r.d, -0.364366650);
    digits9("φʳ_δδ", r.dd, 0.856063701);
    digits9("φʳ_τ", r.t, -0.581403435e1);
    digits9("φʳ_ττ", r.tt, -0.223440737e1);
    digits9("φʳ_δτ", r.dt, -0.112176915e1);
}

#[test]
fn table7_single_phase_states() {
    // T (K), ρ (kg m⁻³), p (MPa), c_v (kJ kg⁻¹ K⁻¹), w (m s⁻¹), s (kJ kg⁻¹ K⁻¹)
    #[rustfmt::skip]
    let rows: [[f64; 6]; 11] = [
        [300.0, 0.9965560e3, 0.992418352e-1, 0.413018112e1, 0.150151914e4, 0.393062643],
        [300.0, 0.1005308e4, 0.200022515e2, 0.406798347e1, 0.153492501e4, 0.387405401],
        [300.0, 0.1188202e4, 0.700004704e3, 0.346135580e1, 0.244357992e4, 0.132609616],
        [500.0, 0.4350000, 0.999679423e-1, 0.150817541e1, 0.548314253e3, 0.794488271e1],
        [500.0, 0.4532000e1, 0.999938125, 0.166991025e1, 0.535739001e3, 0.682502725e1],
        [500.0, 0.8380250e3, 0.100003858e2, 0.322106219e1, 0.127128441e4, 0.256690919e1],
        [500.0, 0.1084564e4, 0.700000406e3, 0.307437693e1, 0.241200877e4, 0.203237509e1],
        [647.0, 0.3580000e3, 0.220384756e2, 0.618315728e1, 0.252145078e3, 0.432092307e1],
        [900.0, 0.2410000, 0.100062559, 0.175890657e1, 0.724027147e3, 0.916653194e1],
        [900.0, 0.5261500e2, 0.200000690e2, 0.193510526e1, 0.698445674e3, 0.659070225e1],
        [900.0, 0.8707690e3, 0.700000006e3, 0.266422350e1, 0.201933608e4, 0.417223802e1],
    ];
    for [t, r, p, cv, w, s] in rows {
        let st = WATER.state(tk(t), rho(r));
        let tag = format!("T={t} ρ={r}");
        digits9(&format!("{tag} p"), st.pressure().get::<pascal>() / 1e6, p);
        digits9(
            &format!("{tag} cv"),
            st.isochoric_heat_capacity()
                .get::<joule_per_kilogram_kelvin>()
                / 1e3,
            cv,
        );
        digits9(
            &format!("{tag} w"),
            st.speed_of_sound().get::<meter_per_second>(),
            w,
        );
        digits9(
            &format!("{tag} s"),
            st.entropy().get::<joule_per_kilogram_kelvin>() / 1e3,
            s,
        );
    }
}

#[test]
fn table8_saturation() {
    // T (K), p (MPa), ρ′, ρ″ (kg m⁻³), h′, h″ (kJ kg⁻¹), s′, s″ (kJ kg⁻¹ K⁻¹)
    #[rustfmt::skip]
    let rows: [[f64; 8]; 3] = [
        [275.0, 0.698451167e-3, 0.999887406e3, 0.550664919e-2, 0.775972202e1, 0.250428995e4, 0.283094670e-1, 0.910660121e1],
        [450.0, 0.932203564, 0.890341250e3, 0.481200360e1, 0.749161585e3, 0.277441078e4, 0.210865845e1, 0.660921221e1],
        [625.0, 0.169082693e2, 0.567090385e3, 0.118290280e3, 0.168626976e4, 0.255071625e4, 0.380194683e1, 0.518506121e1],
    ];
    for [t, p, rl, rv, hl, hv, sl, sv] in rows {
        let sat = WATER.saturation_at_temperature(tk(t)).unwrap();
        let (l, v) = (sat.liquid, sat.vapor);
        let kj = |e: AvailableEnergy| e.get::<joule_per_kilogram>() / 1e3;
        let kjk = |e: SpecificHeatCapacity| e.get::<joule_per_kilogram_kelvin>() / 1e3;
        digits9(&format!("{t} p"), sat.pressure().get::<pascal>() / 1e6, p);
        digits9(
            &format!("{t} ρ′"),
            l.density().get::<kilogram_per_cubic_meter>(),
            rl,
        );
        digits9(
            &format!("{t} ρ″"),
            v.density().get::<kilogram_per_cubic_meter>(),
            rv,
        );
        digits9(&format!("{t} h′"), kj(l.enthalpy()), hl);
        digits9(&format!("{t} h″"), kj(v.enthalpy()), hv);
        digits9(&format!("{t} s′"), kjk(l.entropy()), sl);
        digits9(&format!("{t} s″"), kjk(v.entropy()), sv);
        // Both phases are at the same pressure and Gibbs energy. The liquid
        // pressure is ill-conditioned in ρ′: a relative density change ε
        // shifts it by ε/κ_T, so allow ε = 1e-12.
        let pl = l.pressure().get::<pascal>();
        let pv = v.pressure().get::<pascal>();
        let bulk = 1.0 / l.isothermal_compressibility().get::<per_pascal>();
        assert!((pl - pv).abs() <= 1e-12 * bulk, "{t}: p′ {pl} p″ {pv}");
        let gl = l.gibbs_energy().get::<joule_per_kilogram>();
        let gv = v.gibbs_energy().get::<joule_per_kilogram>();
        assert!(
            (gl - gv).abs() <= 1e-9 * kj(v.enthalpy()) * 1e3,
            "{t}: g′ {gl} g″ {gv}"
        );
    }
}

#[test]
fn triple_point_liquid_has_zero_internal_energy_and_entropy() {
    // The 2016/2018 n₁°, n₂° are chosen so that u′ = s′ = 0 at the triple
    // point (R6-95(2018), section on the ideal-gas part).
    let sat = WATER
        .saturation_at_temperature(tk(iapws95::TRIPLE_POINT_TEMPERATURE))
        .unwrap();
    let u = sat.liquid.internal_energy().get::<joule_per_kilogram>();
    let s = sat.liquid.entropy().get::<joule_per_kilogram_kelvin>();
    // Last printed digit of n₁°, n₂° is 1e-13; R T_t ≈ 1.26e5 J/kg.
    assert!(u.abs() < 1e-7, "u′(T_t) = {u} J/kg");
    assert!(s.abs() < 1e-9, "s′(T_t) = {s} J/(kg K)");
    // Triple-point pressure from IAPWS-95: 611.655 Pa (R6-95(2018)).
    let p = sat.pressure().get::<pascal>();
    assert!((p - 611.655).abs() < 0.0005, "p_t = {p} Pa");
}

#[test]
fn normal_boiling_point() {
    // IAPWS-95 gives T_b = 373.1243 K at 0.101325 MPa (ITS-90).
    let sat = WATER
        .saturation_at_pressure(Pressure::new::<pascal>(101_325.0))
        .unwrap();
    let t = sat.temperature().get::<kelvin>();
    assert!((t - 373.1243).abs() < 5e-5, "T_b = {t}");
    // And p_sat(T_b) recovers the pressure.
    let back = WATER.saturation_at_temperature(tk(t)).unwrap();
    let p = back.pressure().get::<pascal>();
    assert!((p - 101_325.0).abs() < 1e-7 * 101_325.0, "{p}");
}

#[test]
fn auxiliary_saturation_equations_are_close_to_iapws95() {
    // The SR1-86(1992) correlations are independent fits; the engine uses
    // them only as solver starting values. They must stay close to the
    // IAPWS-95 solution or the Newton iteration loses its starting basin.
    use iapws95::auxiliary;
    for t in [273.16, 300.0, 400.0, 500.0, 600.0, 640.0, 646.0] {
        let sat = WATER.saturation_at_temperature(tk(t)).unwrap();
        let rel = |a: f64, b: f64| (a / b - 1.0).abs();
        let p = rel(
            auxiliary::saturation_pressure(tk(t)).get::<pascal>(),
            sat.pressure().get::<pascal>(),
        );
        let l = rel(
            auxiliary::saturated_liquid_density(tk(t)).get::<kilogram_per_cubic_meter>(),
            sat.liquid.density().get::<kilogram_per_cubic_meter>(),
        );
        let v = rel(
            auxiliary::saturated_vapor_density(tk(t)).get::<kilogram_per_cubic_meter>(),
            sat.vapor.density().get::<kilogram_per_cubic_meter>(),
        );
        // Densities spread more within 10 K of T_c, where ρ′ − ρ″ → 0.
        let dens_tol = if t > 640.0 { 5e-3 } else { 1e-3 };
        assert!(p < 1e-4, "{t}: p {p:e}");
        assert!(l < dens_tol && v < dens_tol, "{t}: ρ′ {l:e} ρ″ {v:e}");
    }
}
