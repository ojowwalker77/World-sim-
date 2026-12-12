# Model card: surface layer (Monin–Obukhov bulk fluxes)

## Summary
Turbulent fluxes of momentum, sensible heat and water vapour between the
surface (land, ice or open water) and the lowest level of the global
atmosphere core, from Monin–Obukhov similarity theory; module
`worldsim_fluids::surface_layer`, used as a `ColumnForcing` of
`primitive::PrimitiveEquations` and exchanged with a surface model through
`SurfaceColumn` / `SurfaceExchange`.

## Governing equations
```text
u*  = κ S / [ln(z/z₀ₘ) − Ψ_M(z/L) + Ψ_M(z₀ₘ/L)]
θ*  = κ (θ_a − θ_s) / [ln(z/z₀ₕ) − Ψ_H(z/L) + Ψ_H(z₀ₕ/L)]   (q* likewise with z₀q)
L   = θ_v u*² / (κ g θ_v*),   θ_v* = θ*(1 + c q_a) + c θ_a q*,   c = 1/ε − 1
τ = ρ C_M S v_a,   H = ρ c_p,m C_H S (θ_s − θ_a),   E = ρ C_Q S (q_s − q_a)
C_M = κ²/f_M²,  C_H = κ²/(f_M f_H),  C_Q = κ²/(f_M f_Q)   (f = the brackets above)
S² = |v_a|² + (β w*)²,   w* = (−(g/θ_v) u* θ_v* z_i)^{1/3} if unstable, else 0
θ_a = T_a + g z/c_p,m,   θ_s = T_s,   ρ = p_a/(R T_v,a)
```
| Symbol | Meaning | SI unit |
| --- | --- | --- |
| z | height of the lowest full level (model hydrostatics with T_v) | m |
| v_a, S | lowest-level wind, wind speed with gustiness | m s⁻¹ |
| u*, θ*, q* | friction velocity, temperature and humidity scales | m s⁻¹, K, 1 |
| L, ζ = z/L | Obukhov length, stability parameter | m, 1 |
| z₀ₘ, z₀ₕ, z₀q | roughness lengths for momentum, heat, moisture | m |
| τ, H, E | surface stress, sensible heat flux, evaporation (upward) | N m⁻², W m⁻², kg m⁻² s⁻¹ |

Stability functions, ζ < 0 (Businger–Dyer gradients φ_M = (1 − 16ζ)^{−1/4},
φ_H = (1 − 16ζ)^{−1/2}, integrated by Paulson 1970; x = (1 − 16ζ)^{1/4}):
Ψ_M = 2 ln((1+x)/2) + ln((1+x²)/2) − 2 atan x + π/2, Ψ_H = 2 ln((1+x²)/2).
ζ ≥ 0 (Beljaars & Holtslag 1991, a = 1, b = 2/3, c = 5, d = 0.35):
Ψ_M = −aζ − b(ζ − c/d)e^{−dζ} − bc/d,
Ψ_H = −(1 + 2aζ/3)^{3/2} − b(ζ − c/d)e^{−dζ} − bc/d + 1.

Open water (COARE 3.0): z₀ₘ = α u*²/g + 0.11 ν/u*, α = 0.011 for
U₁₀ₙ ≤ 10 m s⁻¹, rising linearly to 0.018 at 18 m s⁻¹, constant above;
z₀ₕ = z₀q = min(1.15 × 10⁻⁴, 5.5 × 10⁻⁵ R_r^{−0.6}), R_r = u* z₀ₘ/ν.

Applied to the lowest layer (Δp = Δσ p_s): du = −gτ_x/Δp,
dT = gH/(c_p,m Δp) − (u du + v dv)/c_p,m (frictional dissipation as heat),
dq = gE/Δp. Total energy then changes by H + (c_p,vap − c_p,dry)T E.

## Sources
- C. W. Fairall, E. F. Bradley, J. E. Hare, A. A. Grachev, J. B. Edson,
  *J. Climate* 16, 571–591 (2003), COARE 3.0 (κ = 0.40, Charnock α(U₁₀ₙ),
  Beljaars–Holtslag stable functions, Richardson first guess); copy at
  downloads.psl.noaa.gov/BLO/Air-Sea/bulkalg/cor3_0/coare3_0_jclim2003.pdf
  (read 2026-12-12, §2–3d).
- C. W. Fairall, E. F. Bradley, COARE 3.0a readme (2 Sep 2003): verbatim
  "zoq=zot=min(1.15e-4, 5.5e-5/Rr^0.6)".
- C. W. Fairall et al., *J. Geophys. Res.* 101, 3747–3764 (1996):
  z_i = 600 m; smooth-flow term 0.11 ν/u*.
- A. C. M. Beljaars, A. A. M. Holtslag, *J. Appl. Meteor.* 30, 327–341
  (1991): stable functions and constants. The original was not reachable
  from the build environment; the forms and constants are as transcribed
  in S. Basu, arXiv:1712.03862, eqs. (14a, b), and match the weak-stability
  limit Ψ ≈ −5ζ that the tests check.
- J. A. Businger et al., *J. Atmos. Sci.* 28, 181 (1971); A. J. Dyer,
  *Bound.-Layer Meteor.* 7, 363 (1974); C. A. Paulson, *J. Appl. Meteor.*
  9, 857 (1970): unstable gradients and integrated forms (as reproduced in
  Basu, eqs. 13a, b, and Holtslag 1987, appendix A).
- Gustiness β = 1.2: A. C. M. Beljaars (1995), as quoted by Fairall et
  al. (2003), §2c.

## Parameters
| Symbol | Meaning | Value | Unit | Uncertainty | Source |
| --- | --- | --- | --- | --- | --- |
| κ | von Kármán constant | 0.40 | 1 | ±0.01 (0.40–0.41 in the literature) | Fairall et al. 2003 |
| 16 | Businger–Dyer unstable coefficient | 16 | 1 | (15–16 in the literature) | Dyer 1974 |
| a, b, c, d | Beljaars–Holtslag stable constants | 1, 2/3, 5, 0.35 | 1 | see sources | B&H 1991 |
| α | Charnock parameter | 0.011–0.018 | 1 | fit to data | Fairall et al. 2003 |
| β | gustiness factor | 1.2 | 1 | 1.2–1.25 | Beljaars 1995 |
| z_i | convective boundary-layer depth | 600 (parameter) | m | until a boundary-layer scheme supplies it | Fairall et al. 1996 |
| ν | kinematic viscosity of air | supplied by the surface model | m² s⁻¹ | — | caller |

## Validity range
The atmospheric surface layer: the lowest model level should lie within
it (z ≲ 0.1 z_i, tens of metres); with coarse vertical grids the lowest
level is higher and the fluxes are a bulk estimate. Flat, horizontally
homogeneous surfaces; no orographic drag, waves or sea spray. ζ is
limited to |ζ| ≤ 10³.

## Conserved quantities
Energy, water and momentum leave the surface exactly as the atmosphere
receives them: the exchange is reported as the RK4-stage-weighted mean
over each step, and lagged surface corrections are applied once in the
next step.

## Numerical method
Fixed-point iteration on ζ, u* and S with under-relaxation 1/2 from
neutral, to relative change 10⁻¹² (typically 40–80 iterations); the
ocean roughness is solved inside each iteration. Fluxes are evaluated at
every RK4 stage.

## Verification
| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| Unstable Ψ_M, Ψ_H at ζ = −0.01…−5 | numerical integral ∫(1 − φ)/ζ of the Businger–Dyer gradients | 10⁻¹⁰ | pass |
| Stable Ψ near ζ = 0 | log-linear slope −5 (Kansas) | 10⁻⁴ | pass |
| Neutral, land z₀ = 0.1/0.01 m, z = 30 m | log law C_M = κ²/ln²(z/z₀) | 10⁻¹⁴ | pass |
| Obukhov iteration, six stabilities | returned ζ = κ g z θ_v*/(θ_v u*²); C_H unstable > neutral > stable; gustiness in free convection | 10⁻⁹ | pass |
| Ocean roughness, U = 3–25 m s⁻¹ | COARE z₀ₘ (Charnock + smooth) and z₀ₕ relations | 10⁻⁶ | pass (C_D10N 0.98, 1.13, 1.69, 2.38 × 10⁻³) |
| Coupled moist global run, T10 L8, 2 h | ΔE_atm = Δt∫energy_into_atmosphere, ΔW = Δt∫E per step | 10⁻⁶ | pass (1.1 × 10⁻⁷, 9.6 × 10⁻¹⁰) |
| Lagged correction ΔE | water change = Δt∫(E + ΔE), once | 10⁻⁶ | pass (2 × 10⁻¹⁰) |

## Known limitations
- No boundary-layer mixing yet: the fluxes heat, moisten and slow only
  the lowest model layer.
- Ocean scalar roughness and Charnock follow COARE 3.0; the convective
  (free-convection) profile blend of COARE 3.0 is not included (pure
  Businger–Dyer–Paulson on the unstable side).
- Evaporated vapour is added without increasing p_s (as rain is removed
  without decreasing it).
- The Beljaars–Holtslag constants are checked against a secondary
  transcription and the Kansas limit, not yet against the 1991 paper.
