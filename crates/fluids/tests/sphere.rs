//! Verification of the spectral transform and the global shallow-water
//! model on the sphere.

use rustfft::num_complex::Complex;
use std::f64::consts::PI;
use worldsim_fluids::sphere::{gauss_legendre, Planet, ShallowWaterSphere, SphericalHarmonics};
use worldsim_units::prelude::*;
use worldsim_units::si::{
    acceleration::meter_per_second_squared, angular_velocity::radian_per_second, length::meter,
    time::second,
};
use worldsim_verify::observed_orders;

type C64 = Complex<f64>;

/// Constants of the Williamson et al. (1992) test suite (§3): a, Ω, g.
const A: f64 = 6.371_22e6;
const OMEGA: f64 = 7.292e-5;
const G: f64 = 9.806_16;
const DAY: f64 = 86_400.0;

fn earth() -> Planet {
    Planet::new(
        Length::new::<meter>(A),
        AngularVelocity::new::<radian_per_second>(OMEGA),
        Acceleration::new::<meter_per_second_squared>(G),
    )
}

fn secs(v: f64) -> Time {
    Time::new::<second>(v)
}

/// Deterministic pseudo-random numbers in [−1, 1) (64-bit LCG, Knuth).
fn lcg(state: &mut u64) -> f64 {
    *state = state
        .wrapping_mul(6_364_136_223_846_793_005)
        .wrapping_add(1_442_695_040_888_963_407);
    (*state >> 11) as f64 / (1u64 << 52) as f64 - 1.0
}

#[test]
fn gauss_legendre_quadrature_is_exact_to_degree_2n_minus_1() {
    let n = 24;
    let (x, w) = gauss_legendre(n);
    assert!((w.iter().sum::<f64>() - 2.0).abs() < 1e-14);
    for k in 0..2 * n {
        let q: f64 = x.iter().zip(&w).map(|(x, w)| w * x.powi(k as i32)).sum();
        let exact = if k % 2 == 1 {
            0.0
        } else {
            2.0 / (k + 1) as f64
        };
        assert!((q - exact).abs() < 1e-14, "degree {k}: {q} vs {exact}");
    }
}

#[test]
fn transform_round_trip_and_orthonormality() {
    // Analysis ∘ synthesis is the identity on band-limited fields, which
    // also checks that the P̄_n^m are orthonormal under the Gaussian
    // quadrature.
    let sht = SphericalHarmonics::new(42);
    let mut st = 7;
    let spec: Vec<C64> = (0..sht.len())
        .map(|k| {
            let im = if k <= sht.truncation() {
                0.0
            } else {
                lcg(&mut st)
            };
            C64::new(lcg(&mut st), im)
        })
        .collect();
    let back = sht.analysis(&sht.synthesis(&spec));
    let err = spec
        .iter()
        .zip(&back)
        .map(|(a, b)| (a - b).norm())
        .fold(0.0, f64::max);
    eprintln!("T42 round trip: max error {err:.2e}");
    assert!(err < 1e-12, "{err}");
}

#[test]
fn curl_of_a_stream_function_is_its_laplacian() {
    // ζ = k·∇×v for v = k×∇ψ is ∇²ψ = −n(n+1)/a² ψ_n^m: checks the
    // velocity reconstruction (H_n^m) and the divergence-form quadrature
    // together, for ψ and, symmetrically, for χ (δ = ∇²χ).
    let sht = SphericalHarmonics::new(31);
    let mut st = 11;
    let f: Vec<C64> = (0..sht.len())
        .map(|k| {
            let im = if k <= sht.truncation() {
                0.0
            } else {
                lcg(&mut st)
            };
            C64::new(lcg(&mut st), im)
        })
        .collect();
    let zero = vec![C64::new(0.0, 0.0); sht.len()];
    for as_psi in [true, false] {
        let (psi, chi) = if as_psi {
            (f.clone(), zero.clone())
        } else {
            (zero.clone(), f.clone())
        };
        let (u, v) = sht.velocity(&psi, &chi, A);
        let minus_u: Vec<f64> = u.iter().map(|x| -x).collect();
        let zeta = sht.divergence_form(&v, &minus_u, A);
        let delta = sht.divergence_form(&u, &v, A);
        let (rot, div) = if as_psi {
            (&zeta, &delta)
        } else {
            (&delta, &zeta)
        };
        let mut err: f64 = 0.0;
        let mut other: f64 = 0.0;
        for m in 0..=sht.truncation() {
            for n in m..=sht.truncation() {
                let k = sht.index(m, n);
                let lap = -f[k] * ((n * (n + 1)) as f64 / (A * A));
                let scale = f[k].norm() * (n * (n + 1)).max(1) as f64 / (A * A);
                err = err.max((rot[k] - lap).norm() / scale.max(1e-300));
                other = other.max(div[k].norm() / scale.max(1e-300));
            }
        }
        eprintln!("ψ = {as_psi}: Laplacian error {err:.2e}, cross term {other:.2e}");
        assert!(err < 1e-11 && other < 1e-11, "{err} {other}");
    }
}

/// Rossby–Haurwitz wave of wavenumber R (Williamson et al. 1992, case 6;
/// Haurwitz, J. Mar. Res. 3, 254–267 (1940)): ψ = −a²ω sin φ +
/// a²K cos^R φ sin φ cos Rλ. Returns (u, v, ζ).
fn rossby_haurwitz(lon: f64, lat: f64, w: f64, k: f64, r: i32) -> [f64; 3] {
    let rr = r as f64;
    let (s, c) = lat.sin_cos();
    let u = A * w * c + A * k * c.powi(r - 1) * (rr * s * s - c * c) * (rr * lon).cos();
    let v = -A * k * rr * c.powi(r - 1) * s * (rr * lon).sin();
    let zeta = 2.0 * w * s - k * s * c.powi(r) * (rr * rr + 3.0 * rr + 2.0) * (rr * lon).cos();
    [u, v, zeta]
}

/// Case 6 parameters: ω = K = 7.848 × 10⁻⁶ s⁻¹, R = 4.
const RH_W: f64 = 7.848e-6;
const RH_R: i32 = 4;

#[test]
fn rossby_haurwitz_wave_is_exact_for_the_barotropic_vorticity_equation() {
    // For non-divergent flow the wave is an exact solution that moves
    // eastward without change of shape at the angular velocity
    // ν = [R(3 + R)ω − 2Ω] / [(1 + R)(2 + R)] (Haurwitz 1940). The
    // spectral method represents it exactly (degrees 1 and R + 1), so the
    // only error is RK4's, which must fall like Δt⁴.
    let rr = RH_R as f64;
    let nu = (rr * (3.0 + rr) * RH_W - 2.0 * OMEGA) / ((1.0 + rr) * (2.0 + rr));
    let run = |dt: f64| {
        let mut m = ShallowWaterSphere::new(21, earth()).nondivergent();
        m.initialize(|lon, lat| {
            let [u, v, _] = rossby_haurwitz(lon, lat, RH_W, RH_W, RH_R);
            [u, v, 8000.0]
        });
        let t = 2.0 * DAY;
        m.advance_to(secs(t), secs(dt));
        let gr = m.grid();
        let sht = m.transform();
        let mut err: f64 = 0.0;
        let mut scale: f64 = 0.0;
        for j in 0..sht.nlat() {
            let lat = sht.sin_latitudes()[j].asin();
            for i in 0..sht.nlon() {
                let exact = rossby_haurwitz(sht.longitude(i) - nu * t, lat, RH_W, RH_W, RH_R)[2];
                err = err.max((gr.vorticity[j * sht.nlon() + i] - exact).abs());
                scale = scale.max(exact.abs());
            }
        }
        err / scale
    };
    let e = [run(3600.0), run(1800.0), run(900.0)];
    let orders = observed_orders(&[4.0, 2.0, 1.0], &e);
    eprintln!("barotropic Rossby–Haurwitz: rel. errors {e:?}, Δt orders {orders:?}");
    assert!(e[2] < 1e-8, "{e:?}");
    assert!(orders.iter().all(|p| (3.7..4.4).contains(p)), "{orders:?}");
}

/// Williamson case 2: steady zonal geostrophic flow with axis tilted by α.
fn case2(lon: f64, lat: f64, alpha: f64) -> [f64; 3] {
    let u0 = 2.0 * PI * A / (12.0 * DAY);
    let gh0 = 2.94e4;
    let (s, c) = lat.sin_cos();
    let (sa, ca) = alpha.sin_cos();
    let u = u0 * (c * ca + lon.cos() * s * sa);
    let v = -u0 * lon.sin() * sa;
    let q = -lon.cos() * c * sa + s * ca;
    let gh = gh0 - (A * OMEGA * u0 + 0.5 * u0 * u0) * q * q;
    [u, v, gh / G]
}

#[test]
fn williamson_case_2_steady_geostrophic_flow_stays_steady() {
    // An exact steady solution of the nonlinear shallow-water equations
    // when the rotation axis is tilted with the flow, f = 2Ω(−cos λ cos φ
    // sin α + sin φ cos α) (Williamson et al. 1992, eq. 96): the pole of
    // rotation is at latitude π/2 − α, longitude π. The flow over the
    // grid's poles (α near π/2) tests the pole treatment. Its
    // fields are polynomials of degree ≤ 2 in the rotated sin φ, so the
    // spectral model must hold it to rounding and time-stepping error.
    // Error norms as in Williamson et al. (1992), eqs. (82)–(84), after
    // the prescribed five days, T42.
    for alpha in [0.0, 0.05, 0.5 * PI - 0.05, 0.5 * PI] {
        let mut m = ShallowWaterSphere::new(42, earth()).with_rotation_pole(0.5 * PI - alpha, PI);
        m.initialize(|lon, lat| case2(lon, lat, alpha));
        let dt = m.stable_time_step(1.0);
        m.advance_to(secs(5.0 * DAY), dt);
        let gr = m.grid();
        let sht = m.transform();
        let n = sht.nlon();
        let mut d2 = vec![0.0; gr.h.len()];
        let mut h2 = vec![0.0; gr.h.len()];
        let (mut dmax, mut hmax): (f64, f64) = (0.0, 0.0);
        for j in 0..sht.nlat() {
            let lat = sht.sin_latitudes()[j].asin();
            for i in 0..n {
                let k = j * n + i;
                let ht = case2(sht.longitude(i), lat, alpha)[2];
                d2[k] = (gr.h[k] - ht).powi(2);
                h2[k] = ht * ht;
                dmax = dmax.max((gr.h[k] - ht).abs());
                hmax = hmax.max(ht.abs());
            }
        }
        let l2 = (sht.integrate(&d2) / sht.integrate(&h2)).sqrt();
        let linf = dmax / hmax;
        eprintln!(
            "case 2, α = {alpha:.4}: Δt = {:.0} s, l2 {l2:.2e}, l∞ {linf:.2e}",
            dt.value
        );
        assert!(l2 < 1e-12 && linf < 1e-12, "α = {alpha}: {l2} {linf}");
    }
}

/// Williamson case 6 height, gh = gh0 + a²[A + B cos Rλ + C cos 2Rλ].
fn rh_height(lon: f64, lat: f64) -> f64 {
    let (w, k, r) = (RH_W, RH_W, RH_R);
    let rr = r as f64;
    let c = lat.cos();
    let c2 = c * c;
    let cr = c.powi(r);
    let a_ = 0.5 * w * (2.0 * OMEGA + w) * c2
        + 0.25
            * k
            * k
            * cr
            * cr
            * ((rr + 1.0) * c2 + (2.0 * rr * rr - rr - 2.0) - 2.0 * rr * rr / c2);
    let b_ = 2.0 * (OMEGA + w) * k / ((rr + 1.0) * (rr + 2.0))
        * cr
        * ((rr * rr + 2.0 * rr + 2.0) - (rr + 1.0).powi(2) * c2);
    let c_ = 0.25 * k * k * cr * cr * ((rr + 1.0) * c2 - (rr + 2.0));
    let gh = G * 8000.0 + A * A * (a_ + b_ * (rr * lon).cos() + c_ * (2.0 * rr * lon).cos());
    gh / G
}

#[test]
fn rossby_haurwitz_height_is_in_balance_and_invariants_hold() {
    // The case 6 height solves the nonlinear balance equation for the
    // Rossby–Haurwitz flow, so ∂δ/∂t = 0 at t = 0: a check of the
    // published A, B, C. Then: volume is conserved to rounding (the
    // n = 0 tendency of Φ is identically zero), and total energy and
    // potential enstrophy, conserved by the continuous equations, drift
    // only by the time and truncation error over 3 days at T42.
    let mut m = ShallowWaterSphere::new(42, earth());
    m.initialize(|lon, lat| {
        let [u, v, _] = rossby_haurwitz(lon, lat, RH_W, RH_W, RH_R);
        [u, v, rh_height(lon, lat)]
    });
    // Size of the individual terms of ∂δ/∂t: ∇²Φ ~ gh variation (a²...)
    // scaled by the shortest resolved wavenumber.
    let scale = 2.0 * OMEGA * 50.0 / A * 40.0; // f U / L with U ~ 50 m/s
    let dd = m.max_divergence_tendency();
    eprintln!("RH balance: max |∂δ/∂t| = {dd:.2e} s⁻² (term scale {scale:.2e})");
    assert!(dd < 1e-10 * scale, "{dd}");
    let (v0, e0, z0) = m.invariants();
    let dt = m.stable_time_step(1.0);
    m.advance_to(secs(3.0 * DAY), dt);
    let (v1, e1, z1) = m.invariants();
    let (dv, de, dz) = ((v1 - v0) / v0, (e1 - e0) / e0, (z1 - z0) / z0);
    eprintln!(
        "RH 3 days, Δt {:.0} s: volume {dv:.2e}, energy {de:.2e}, enstrophy {dz:.2e}",
        dt.value
    );
    assert!(dv.abs() < 1e-13, "{dv}");
    assert!(de.abs() < 1e-6 && dz.abs() < 1e-5, "{de} {dz}");
}

/// Zonal jet of Galewsky, Scott & Polvani (Tellus 56A, 429–440 (2004)), unperturbed: u = (u_max/e_n)
/// exp[1/((φ − φ₀)(φ − φ₁))] for φ₀ < φ < φ₁, zero elsewhere.
fn jet_u(lat: f64) -> f64 {
    let (p0, p1) = (PI / 7.0, 0.5 * PI - PI / 7.0);
    if lat <= p0 || lat >= p1 {
        return 0.0;
    }
    let en = (-4.0 / (p1 - p0).powi(2)).exp();
    80.0 / en * (1.0 / ((lat - p0) * (lat - p1))).exp()
}

/// Depth in gradient-wind balance with the jet,
/// g dh/dφ = −a u (f + u tan φ / a), from 0 at the south pole, by
/// composite 20-point Gauss–Legendre quadrature.
fn jet_h(lat: f64) -> f64 {
    let (x, w) = gauss_legendre(20);
    let integrand = |p: f64| -A * jet_u(p) * (2.0 * OMEGA * p.sin() + jet_u(p) * p.tan() / A) / G;
    let (lo, n) = (-0.5 * PI, 400);
    let hstep = (lat - lo) / n as f64;
    let mut sum = 0.0;
    for k in 0..n {
        let c = lo + (k as f64 + 0.5) * hstep;
        for (xi, wi) in x.iter().zip(&w) {
            sum += wi * 0.5 * hstep * integrand(c + 0.5 * hstep * xi);
        }
    }
    10_000.0 + sum
}

#[test]
fn balanced_jet_stays_steady_with_spectral_convergence() {
    // The balanced jet is an exact steady solution but, unlike case 2, not
    // band-limited (u is C^∞ but not analytic at the jet's edges), so the
    // truncation error must fall faster than any power of 1/T (spectral
    // convergence).
    let run = |trunc: usize| {
        let mut m = ShallowWaterSphere::new(trunc, earth());
        m.initialize(|_, lat| [jet_u(lat), 0.0, jet_h(lat)]);
        let dt = m.stable_time_step(1.0);
        m.advance_to(secs(0.5 * DAY), dt);
        let gr = m.grid();
        let sht = m.transform();
        let mut err: f64 = 0.0;
        for j in 0..sht.nlat() {
            let lat = sht.sin_latitudes()[j].asin();
            for i in 0..sht.nlon() {
                err = err.max((gr.u[j * sht.nlon() + i] - jet_u(lat)).abs());
            }
        }
        err / 80.0
    };
    let ts = [21, 42, 63];
    let e: Vec<f64> = ts.iter().map(|&t| run(t)).collect();
    let orders = observed_orders(&ts.map(|t| 1.0 / t as f64), &e);
    eprintln!("balanced jet, ½ day: max |u| error / u_max {e:?}, apparent orders {orders:?}");
    assert!(e[2] < 1e-3, "{e:?}");
    assert!(orders[1] > orders[0] && orders[1] > 6.0, "{orders:?}");
}
