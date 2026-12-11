# Model card: shallow water on the rotating sphere (spectral transform)

## Summary
Global flow of a thin fluid layer on a rotating planet
(`worldsim_fluids::sphere::ShallowWaterSphere`), solved with spherical
harmonics. It is the first planet-scale building block for weather and
ocean circulation: it carries gravity waves, Rossby waves, jets and
geostrophic adjustment over the whole globe, poles included. A
non-divergent mode solves the barotropic vorticity equation.

## Governing equations
Vorticity–divergence form (Williamson et al. 1992, §2):
```
∂ζ/∂t = −∇·(η v)
∂δ/∂t = k·∇×(η v) − ∇²(Φ + |v|²/2)
∂Φ/∂t = −∇·(Φ v)
η = ζ + f,  f = 2Ω sin φ  (or 2Ω r̂·ê_axis for a rotated axis)
```
| Symbol | Meaning | SI unit |
| --- | --- | --- |
| v = (u, v) | eastward, northward velocity | m s⁻¹ |
| ζ, δ | relative vorticity, divergence | s⁻¹ |
| Φ = g h | geopotential of the free surface, h fluid depth | m² s⁻² |
| a, Ω, g | planet radius, rotation rate, gravity | m, rad s⁻¹, m s⁻² |

Velocity from stream function and velocity potential: v = k×∇ψ + ∇χ,
ζ = ∇²ψ, δ = ∇²χ. Planet parameters are inputs (no Earth defaults).

## Sources
- Shallow-water equations on the sphere and the standard test set:
  Williamson, Drake, Hack, Jakob & Swarztrauber, *J. Comput. Phys.* 102,
  211–224 (1992), doi:10.1016/S0021-9991(05)80016-6 (read as ORNL/TM-11895,
  OSTI 5232139, retrieved 2026-12-11).
- Spectral transform method: Orszag, *J. Atmos. Sci.* 27, 890–895 (1970);
  Eliasen, Machenhauer & Rasmussen (1970); Hack & Jakob, NCAR Tech. Note
  TN-343+STR (1992); Durran, *Numerical Methods for Fluid Dynamics*, 2nd ed.,
  Springer (2010), §6.6.
- Rossby–Haurwitz wave: Haurwitz, *J. Mar. Res.* 3, 254–267 (1940).
- Balanced zonal jet: Galewsky, Scott & Polvani, *Tellus* 56A, 429–440 (2004).

## Parameters
| Symbol | Meaning | Value | Unit | Uncertainty | Source |
| --- | --- | --- | --- | --- | --- |
| T | triangular truncation | caller's choice | 1 | — | — |
| nlat, nlon | Gaussian grid | ⌈(3T+1)/2⌉, 3T+1 (even) | 1 | — | alias-free (Orszag 1970) |

Test constants a = 6.37122 × 10⁶ m, Ω = 7.292 × 10⁻⁵ s⁻¹,
g = 9.80616 m s⁻² are those of Williamson et al. (1992), not CODATA values.

## Validity range
Hydrostatic, single layer, horizontal scales ≫ depth. Inviscid; no
topography, forcing or dissipation yet. The resolution limit is the
truncation: features smaller than about πa/T are not represented.

## Conserved quantities
Volume exactly (the global mean of Φ has zero tendency by construction;
10⁻¹³ over 3 days in tests). Total energy and potential enstrophy are
conserved by the continuous equations; the spectral model keeps them to
truncation and time error (Rossby–Haurwitz wave, T42, 3 days: energy
5 × 10⁻⁹, enstrophy 2 × 10⁻⁶).

## Numerical method
Spherical-harmonic expansion, triangular truncation T, normalised Legendre
functions by the standard three-term recursion, derivatives via
H_n^m = (1 − μ²) dP̄_n^m/dμ; Gauss–Legendre quadrature (Newton iteration) and
FFT in longitude (RustFFT scalar planner, reproducible). Nonlinear terms on
the alias-free grid; flux-form terms transformed by parts so that only
P̄_n^m and H_n^m appear. Time: classical RK4, Δt from ω Δt ≤ 1 with
ω = (|v| + √Φ) √(T(T+1))/a + 2Ω.

## Verification
| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| Gauss–Legendre quadrature, n = 24 | exact for degree ≤ 2n−1 | 10⁻¹⁴ | pass |
| Transform round trip, T42 | identity | 10⁻¹² | pass (1.7 × 10⁻¹⁴) |
| curl / divergence of v = k×∇ψ, ∇χ | ∇²Y = −n(n+1)/a² Y, zero cross term | 10⁻¹¹ | pass (4 × 10⁻¹⁴) |
| Barotropic Rossby–Haurwitz wave, R = 4, 2 days, T21 | exact, moves at ν = [R(3+R)ω − 2Ω]/[(1+R)(2+R)] | Δt order 3.7–4.4, error < 10⁻⁸ | pass (4.00, 4.00; 8 × 10⁻¹¹) |
| Williamson case 2, α = 0, 0.05, π/2 − 0.05, π/2, T42, 5 days | exact steady state | l2, l∞ < 10⁻¹² | pass (≤ 8 × 10⁻¹⁴) |
| Williamson case 6 height | nonlinear balance: ∂δ/∂t = 0 at t = 0 | 10⁻¹⁰ of term size | pass (10⁻¹⁹ s⁻²) |
| Case 6, T42, 3 days | volume; energy; potential enstrophy | 10⁻¹³; 10⁻⁶; 10⁻⁵ | pass (0; 5 × 10⁻⁹; 2 × 10⁻⁶) |
| Balanced Galewsky jet (no perturbation), T21/42/63, ½ day | exact steady state, not band-limited | fine-grid error < 10⁻³ u_max, accelerating convergence (order > 6) | pass (1.5 × 10⁻⁴; orders 5.4, 6.7) |

## Known limitations
- Single layer: no vertical structure yet (next: hydrostatic primitive
  equations with vertical levels, then moist thermodynamics and radiation).
- No topography, bottom friction, forcing or hyperdiffusion: long runs of
  turbulent flow will pile enstrophy at the truncation.
- Explicit RK4: the gravity-wave speed √(gh) limits Δt; a semi-implicit
  scheme is the standard remedy for long climate runs.
- Cost grows like T³ (Legendre transforms); fine for T ≤ ~200.
