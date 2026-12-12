//! Verification of the Monin–Obukhov surface layer and the surface
//! coupling of the global atmosphere core.

use worldsim_fluids::primitive::{
    DryAir, Moisture, PrimitiveEquations, Roughness, SurfaceColumn, SurfaceExchange,
};
use worldsim_fluids::sphere::{gauss_legendre, Planet};
use worldsim_fluids::surface_layer::{
    bulk_transfer, psi_h, psi_m, BulkInput, SurfaceLayer, VON_KARMAN,
};
use worldsim_thermo::humid_air;
use worldsim_units::prelude::*;
use worldsim_units::si::{
    acceleration::meter_per_second_squared, angular_velocity::radian_per_second, length::meter,
    specific_heat_capacity::joule_per_kilogram_kelvin, time::second,
};

const A: f64 = 6.371_229e6;
const OMEGA: f64 = 7.292_12e-5;
const G: f64 = 9.806_16;
const R: f64 = 287.0;
const CP: f64 = 1004.5;
const P0: f64 = 1.0e5;

/// ∫₀^ζ (1 − φ(s))/s ds by composite Gauss–Legendre (200 panels × 8
/// points), the definition of Ψ from φ.
fn psi_from_phi(phi: impl Fn(f64) -> f64, zeta: f64) -> f64 {
    let (x, w) = gauss_legendre(8);
    let n = 200;
    let h = zeta / n as f64;
    let mut s = 0.0;
    for i in 0..n {
        let c = (i as f64 + 0.5) * h;
        for (xj, wj) in x.iter().zip(&w) {
            let t = c + xj * h / 2.0;
            s += wj * h / 2.0 * (1.0 - phi(t)) / t;
        }
    }
    s
}

#[test]
fn unstable_stability_functions_integrate_businger_dyer_gradients() {
    // Paulson's closed forms must equal the integral of the Businger–Dyer
    // gradient functions φ_M = (1 − 16ζ)^{−1/4}, φ_H = (1 − 16ζ)^{−1/2}.
    for zeta in [-0.01, -0.3, -1.0, -5.0] {
        let m = psi_from_phi(|s| (1.0 - 16.0 * s).powf(-0.25), zeta);
        let h = psi_from_phi(|s| (1.0 - 16.0 * s).powf(-0.5), zeta);
        eprintln!(
            "ζ = {zeta}: Ψ_M {:.12} vs {m:.12}, Ψ_H {:.12} vs {h:.12}",
            psi_m(zeta),
            psi_h(zeta)
        );
        assert!((psi_m(zeta) - m).abs() < 1e-10 && (psi_h(zeta) - h).abs() < 1e-10);
    }
}

#[test]
fn stable_stability_functions_match_the_log_linear_limit() {
    // Beljaars–Holtslag: Ψ(0) = 0 and, for weak stability, Ψ ≈ −5ζ (the
    // log-linear Kansas slope of Businger et al. 1971 / Dyer 1974), so
    // the two branches join continuously at ζ = 0.
    assert!(psi_m(0.0).abs() < 1e-15 && psi_h(0.0).abs() < 1e-15);
    let e = 1e-6;
    let (sm, sh) = (psi_m(e) / e, psi_h(e) / e);
    eprintln!("stable slopes at 0+: Ψ_M/ζ {sm:.6}, Ψ_H/ζ {sh:.6}");
    assert!((sm + 5.0).abs() < 1e-4 && (sh + 5.0).abs() < 1e-4);
    // Unstable side: φ_M ≈ 1 − 4ζ and φ_H ≈ 1 − 8ζ for small |ζ|, so
    // Ψ = ∫(1 − φ)/ζ gives Ψ_M/ζ → 4 and Ψ_H/ζ → 8 (checked as −ζ below).
    assert!((psi_m(-e) / -e + 4.0).abs() < 1e-4 && (psi_h(-e) / -e + 8.0).abs() < 1e-4);
}

fn land(dtheta: f64, wind: f64) -> BulkInput {
    BulkInput {
        z: 30.0,
        wind,
        theta_air: 290.0 + dtheta,
        q_air: 0.008,
        t_skin: 290.0,
        q_surface: 0.008,
        roughness: Roughness::Fixed {
            z0m: 0.1,
            z0h: 0.01,
            z0q: 0.01,
        },
        virtual_factor: 1.0 / humid_air::molar_mass_ratio() - 1.0,
        gravity: G,
        gust_beta: 1.2,
        boundary_layer_depth: 600.0,
    }
}

#[test]
fn neutral_transfer_coefficients_are_the_log_law() {
    let b = bulk_transfer(&land(0.0, 8.0));
    let lm = (30.0_f64 / 0.1).ln();
    let lh = (30.0_f64 / 0.01).ln();
    let k2 = VON_KARMAN * VON_KARMAN;
    eprintln!("neutral: C_M {:.6e}, C_H {:.6e}, ζ {}", b.cm, b.ch, b.zeta);
    assert_eq!(b.zeta, 0.0);
    assert!((b.cm / (k2 / (lm * lm)) - 1.0).abs() < 1e-14);
    assert!((b.ch / (k2 / (lm * lh)) - 1.0).abs() < 1e-14);
    assert!((b.ustar - VON_KARMAN * 8.0 / lm).abs() < 1e-14);
}

#[test]
fn obukhov_iteration_is_self_consistent_and_stability_orders_fluxes() {
    // The returned ζ must equal κ g z θ_v*/(θ_v u*²) from the returned
    // scales; unstable air mixes more than neutral, stable less.
    let c = 1.0 / humid_air::molar_mass_ratio() - 1.0;
    let mut chs = Vec::new();
    for (dth, u) in [
        (-3.0, 2.0),
        (-1.0, 5.0),
        (0.0, 5.0),
        (1.0, 5.0),
        (4.0, 3.0),
        (8.0, 1.0),
    ] {
        let inp = land(dth, u);
        let b = bulk_transfer(&inp);
        let thv = inp.theta_air * (1.0 + c * inp.q_air);
        let tvs = b.theta_star * (1.0 + c * inp.q_air) + c * inp.theta_air * b.q_star;
        let zeta = VON_KARMAN * G * inp.z * tvs / (thv * b.ustar * b.ustar);
        eprintln!(
            "Δθ {dth:+}, U {u}: ζ {:.6}, C_H {:.4e}, S {:.3}, {} iterations",
            b.zeta, b.ch, b.speed, b.iterations
        );
        assert!(b.iterations < 500, "no convergence");
        assert!(
            (zeta - b.zeta).abs() < 1e-9 * (1.0 + b.zeta.abs()),
            "{zeta} {}",
            b.zeta
        );
        chs.push(b.ch);
    }
    // Same wind 5 m/s: unstable > neutral > stable.
    assert!(chs[1] > chs[2] && chs[2] > chs[3]);
    // Free convection (U = 2, strongly unstable) gets gustiness: S > U.
    assert!(bulk_transfer(&land(-3.0, 2.0)).speed > 2.0);
}

#[test]
fn ocean_roughness_follows_coare() {
    // Charnock + smooth flow with α = 0.011 below U₁₀ₙ = 10 m/s, and
    // z₀ₕ = min(1.15e-4, 5.5e-5 R_r^{−0.6}).
    let nu = 1.5e-5;
    for wind in [3.0, 7.0, 15.0, 25.0] {
        let mut inp = land(0.0, wind);
        inp.z = 10.0;
        inp.roughness = Roughness::Ocean {
            air_kinematic_viscosity: nu,
        };
        let b = bulk_transfer(&inp);
        let u10n = b.ustar / VON_KARMAN * (10.0 / b.z0[0]).ln();
        let alpha = 0.011 + 0.007 * ((u10n - 10.0) / 8.0).clamp(0.0, 1.0);
        let z0 = alpha * b.ustar * b.ustar / G + 0.11 * nu / b.ustar;
        let zs = (5.5e-5 * (b.ustar * b.z0[0] / nu).powf(-0.6)).min(1.15e-4);
        eprintln!(
            "ocean U10 {wind}: u* {:.4}, z0 {:.3e}, z0h {:.3e}, 1e3 C_D10N {:.3}",
            b.ustar,
            b.z0[0],
            b.z0[1],
            1e3 * b.cm
        );
        assert!((b.z0[0] / z0 - 1.0).abs() < 1e-6 && (b.z0[1] / zs - 1.0).abs() < 1e-6);
    }
}

fn model(trunc: usize, k: usize) -> PrimitiveEquations {
    PrimitiveEquations::new(
        trunc,
        Planet::new(
            Length::new::<meter>(A),
            AngularVelocity::new::<radian_per_second>(OMEGA),
            Acceleration::new::<meter_per_second_squared>(G),
        ),
        DryAir::new(
            SpecificHeatCapacity::new::<joule_per_kilogram_kelvin>(R),
            SpecificHeatCapacity::new::<joule_per_kilogram_kelvin>(CP),
        ),
        &PrimitiveEquations::uniform_levels(k),
    )
}

/// A moist atmosphere in zonal flow over an ocean warmer in the tropics.
fn coupled() -> PrimitiveEquations {
    let mut m = model(10, 8)
        .with_moisture(Moisture::water_vapour().without_condensation())
        .with_forcing(SurfaceLayer::new());
    m.initialize(
        |_, _| [P0, 0.0],
        |_, lat, s| [15.0 * lat.cos() * s, 0.0, 230.0 + 55.0 * s],
    );
    m.initialize_humidity(|_, lat, s| 0.012 * lat.cos().powi(2) * s.powi(3));
    let nlon = m.transform().nlon();
    let mus = m.transform().sin_latitudes().to_vec();
    let surface = mus
        .iter()
        .flat_map(|&mu| {
            let ts = 270.0 + 30.0 * (1.0 - mu * mu);
            let qs = humid_air::saturation_specific_humidity_si(ts, P0, false);
            std::iter::repeat(SurfaceColumn {
                t_skin: ts,
                q_surface: qs,
                roughness: Roughness::Ocean {
                    air_kinematic_viscosity: 1.5e-5,
                },
                albedo_direct: 0.06,
                albedo_diffuse: 0.06,
                emissivity: 1.0,
            })
            .take(nlon)
        })
        .collect();
    m.set_surface(surface);
    m
}

fn global(m: &PrimitiveEquations, f: impl Fn(&SurfaceExchange) -> f64) -> f64 {
    let v: Vec<f64> = m.surface_exchange().iter().map(f).collect();
    m.transform().integrate(&v) * A * A
}

#[test]
fn coupled_surface_exchange_balances_atmospheric_energy_and_water() {
    // Each step, the atmosphere's energy and water must change by exactly
    // the step-mean exchange it reports: ΔE = Δt ∫ energy_into_atmosphere,
    // ΔW = Δt ∫ E (no condensation here).
    let mut m = coupled();
    let dt = 600.0;
    let (mut worst_e, mut worst_w) = (0.0_f64, 0.0_f64);
    for _ in 0..12 {
        let (_, e0) = m.mass_and_energy();
        let (w0, _, _) = m.water_budget();
        m.step(Time::new::<second>(dt));
        let (_, e1) = m.mass_and_energy();
        let (w1, _, _) = m.water_budget();
        let de = dt * global(&m, |x| x.energy_into_atmosphere);
        let dw = dt * global(&m, |x| x.evaporation);
        worst_e = worst_e.max(((e1 - e0) - de).abs() / de.abs());
        worst_w = worst_w.max(((w1 - w0) - dw).abs() / dw.abs());
    }
    let h = global(&m, |x| x.sensible_heat) / (4.0 * std::f64::consts::PI * A * A);
    let le = global(&m, |x| x.evaporation) * 2.5e6 / (4.0 * std::f64::consts::PI * A * A);
    eprintln!("coupled 2 h: mean H {h:.1} W/m², mean LE ≈ {le:.1} W/m², energy residual {worst_e:.2e}, water residual {worst_w:.2e}");
    assert!(h > 0.0 && le > 0.0);
    assert!(worst_e < 1e-6 && worst_w < 1e-6, "{worst_e} {worst_w}");
}

#[test]
fn surface_corrections_reach_the_atmosphere_exactly() {
    // A lagged correction ΔE adds exactly ΔE·Δt·area of water in the next
    // step, on top of the computed evaporation; it is applied once.
    let dt = 600.0;
    let mut b = coupled();
    let n = b.surface_exchange().len();
    b.add_surface_correction(vec![[10.0, 1e-5]; n]);
    let (w0, _, _) = b.water_budget();
    b.step(Time::new::<second>(dt));
    let (w1, _, _) = b.water_budget();
    let area = 4.0 * std::f64::consts::PI * A * A;
    let expected = dt * (global(&b, |x| x.evaporation) + 1e-5 * area);
    let rel = (w1 - w0) / expected - 1.0;
    eprintln!("correction step: water change rel error {rel:.2e}");
    assert!(rel.abs() < 1e-6, "{rel}");
    let (w1, _, _) = b.water_budget();
    b.step(Time::new::<second>(dt));
    let (w2, _, _) = b.water_budget();
    let rel = (w2 - w1) / (dt * global(&b, |x| x.evaporation)) - 1.0;
    assert!(rel.abs() < 1e-6, "{rel}");
}
