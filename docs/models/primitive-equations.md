# Model card: hydrostatic primitive equations on the sphere (dry dynamical core)

## Summary
Global, three-dimensional, dry atmosphere (`worldsim_fluids::primitive`):
the hydrostatic primitive equations in σ = p/p_s coordinates, spectral
transform in the horizontal (shared with `shallow-water-sphere.md`) and the
Simmons–Burridge discretisation in the vertical. It is the dynamical core
that weather and climate models build on; moisture, radiation, surface
exchange and turbulence are separate physics to be coupled in.

## Governing equations
```
∂v/∂t = −(ζ + f) k×v − σ̇ ∂v/∂σ − R T ∇ln p_s − ∇(Φ + |v|²/2)
∂T/∂t = −v·∇T − σ̇ ∂T/∂σ + κ T ω/p
∂ln p_s/∂t = −∫₀¹ (δ + v·∇ln p_s) dσ
σ̇ = −σ ∂ln p_s/∂t − ∫₀^σ (δ + v·∇ln p_s) dσ′
∂Φ/∂ln σ = −R T,  Φ(σ = 1) = Φ_s
ω/p = v·∇ln p_s − (1/σ) ∫₀^σ (δ + v·∇ln p_s) dσ′
```
| Symbol | Meaning | SI unit |
| --- | --- | --- |
| σ | p/p_s, 0 at the top, 1 at the surface | 1 |
| v, ζ, δ | horizontal wind, vorticity, divergence on σ surfaces | m s⁻¹, s⁻¹, s⁻¹ |
| T | temperature | K |
| p_s, Φ_s | surface pressure, surface geopotential (topography) | Pa, m² s⁻² |
| R, c_p, κ = R/c_p | dry-air gas constant, heat capacity | J kg⁻¹ K⁻¹ |
| ω | vertical pressure velocity Dp/Dt | Pa s⁻¹ |

Gas constants and planet parameters are inputs.

## Sources
- Spectral primitive-equation model: Hoskins & Simmons, *Q. J. R.
  Meteorol. Soc.* 101, 637–655 (1975).
- Vertical discretisation (energy- and angular-momentum-conserving,
  exact isothermal pressure gradient): Simmons & Burridge, *Mon. Weather
  Rev.* 109, 758–766 (1981).
- Test atmosphere: Jablonowski & Williamson, *Q. J. R. Meteorol. Soc.* 132,
  2943–2975 (2006) (read at gfdl.noaa.gov, retrieved 2026-12-11), with
  η → σ and p_s = p₀.
- Equations: Holton & Hakim, *An Introduction to Dynamic Meteorology*,
  5th ed., Academic Press (2013); Durran (2010).
- Benchmark forcing: Held & Suarez, *Bull. Amer. Meteor. Soc.* 75,
  1825–1830 (1994): Rayleigh friction k_f = 1 day⁻¹ below σ_b = 0.7,
  Newtonian cooling to T_eq with k_a = 1/40 day⁻¹, k_s = 1/4 day⁻¹,
  ΔT_y = 60 K, Δθ_z = 10 K, T_eq ≥ 200 K.

## Column physics hook
`ColumnForcing` is the interface for physics that acts column by column
(radiation, Held–Suarez, later moisture and the boundary layer). Given a
column's latitude, longitude, σ levels, p_s, u, v and T it returns du/dt,
dv/dt and dT/dt on the same levels; the core adds them to the momentum
and thermodynamic equations at every RK4 stage. `forcing_power()` returns
∫Σ(c_p Ṫ + u u̇ + v v̇)Δσ p_s dA/g, the rate at which the forcing changes
total energy, so a coupled run can close its energy budget.

## Parameters
None tuned. Test values (JW06): a = 6.371229 × 10⁶ m, Ω = 7.29212 × 10⁻⁵ s⁻¹,
g = 9.80616 m s⁻², R = 287.0, c_p = 1004.5 J kg⁻¹ K⁻¹, p₀ = 10⁵ Pa.

## Validity range
Hydrostatic (horizontal scales ≫ vertical), shallow atmosphere, dry,
adiabatic and frictionless unless a `ColumnForcing` is attached. Non-hydrostatic motion (convection at km
scale) and the deep-atmosphere terms are excluded.

## Conserved quantities
Mass and total energy ∫[Σ(c_p T + |v|²/2)Δσ + Φ_s] p_s dA/g: conserved by
the semi-discrete vertical scheme; the ln p_s form and RK4 keep them to
10⁻¹⁰ over 2 days of a growing baroclinic wave (T21 L10).

## Numerical method
Spectral transform (triangular truncation, alias-free Gaussian grid),
Simmons–Burridge σ levels (α₁ = ln 2, α_k = 1 − (σ_{k−½}/Δσ_k) ln(σ_{k+½}/σ_{k−½})),
explicit classical RK4 with Δt set by the Lamb wave √(RT/(1 − κ)) plus
the wind. Levels are processed in parallel.

## Verification
| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| Isothermal atmosphere at rest over a 3 km mountain, 1 day | exact rest (σ-coordinate pressure-gradient error must vanish) | max \|v\| < 10⁻⁹ m s⁻¹ | pass (9 × 10⁻¹²) |
| JW06 balanced state (formulas as transcribed) | hydrostatic: T = −(σ/R)∂Φ/∂σ | 10⁻⁶ K | pass (1.8 × 10⁻⁹) |
| Balanced baroclinic solid-body rotation u = U₀ sin(πσ) cos φ, T21, L8/16/32, 1 day | exact steady state, band-limited horizontally | vertical order 1.7–2.5 | pass (1.81, 1.98) |
| JW06 baroclinic wave (perturbed), T21 L10, 2 days | mass and total energy invariants | 10⁻⁸, 10⁻⁷ | pass (1.1 × 10⁻¹⁰, 2.1 × 10⁻¹⁰) |
| Uniform Newtonian relaxation through the hook, T10 L6, 2 days, Δt 3600/1800 s | exact T(t) = T_e + (T₀ − T_e)e^{−kt} at rest | 10⁻³ K, Δt order 3.7–4.4 | pass (4 × 10⁻⁸ K, order 4.03) |
| Held–Suarez forcing on the JW06 state, T21 L10, 1 day | ΔE = ∫ forcing_power dt (trapezoid) | relative residual 10⁻⁴ | pass (1.8 × 10⁻⁷) |
| Held–Suarez T_eq | paper values: 315 K equator surface, 255 K pole surface, 200 K floor aloft | 10⁻⁶ K | pass |

The JW06 balanced state itself is not band-limited (cos³φ), so at T21–T42
its 1-day drift (0.15 and 0.04 m s⁻¹) is horizontal truncation error;
comparing the day-9 baroclinic wave with JW06's T85–T340 reference runs
needs higher resolution than CI allows and is left as an offline check.

## Known limitations
- Dry: no moisture yet. Radiation and surface fluxes plug in through
  `ColumnForcing`; Held–Suarez is the only forcing provided so far.
- Pure σ levels (no hybrid σ–p); explicit RK4, so Δt is limited by the
  Lamb wave (~200 s at T42); a semi-implicit scheme is the usual remedy.
- No horizontal diffusion: long turbulent runs need a scale-selective
  dissipation that is justified physically (e.g. a resolved-scale closure).
