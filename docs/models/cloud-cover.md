# Model card: cloud cover (Xu & Randall 1996)

## Summary
Diagnoses the cloudy fraction of each atmospheric layer from its relative
humidity and cloud condensate, and the layer's liquid and ice water paths,
for the radiation scheme (`worldsim_fluids::cloud_cover::XuRandall`).

## Governing equations
For a layer with grid-mean relative humidity R = q/q* and condensate
l = q_c + q_i (kg kg⁻¹):

```text
C = R^p [1 − exp(−α₀ l / ((1 − R) q*)^γ)],   R < 1
C = 1,                                       R ≥ 1
```

- C: cloud fraction (dimensionless, 0–1).
- q: specific humidity; q*: saturation specific humidity (kg kg⁻¹).
- p, α₀, γ: fitted constants (below).

q* is taken over liquid and over ice in proportion to the liquid and ice
shares of the condensate, q* = (q_c q*_l + q_i q*_i)/(q_c + q_i), as Chen et
al. (2023) do for mixed-phase layers. With no condensate it is over liquid
at and above 273.16 K and over ice below. q*_l and q*_i come from
`worldsim_thermo::humid_air` (IAPWS with enhancement factor), the same
saturation the microphysics uses.

Water paths, per layer k (σ half levels, surface pressure p_s, gravity g):
LWP_k = q_c,k Δσ_k p_s/g, IWP_k = q_i,k Δσ_k p_s/g (kg m⁻², grid mean).

## Sources
- K.-M. Xu & D. A. Randall, "A semiempirical cloudiness parameterization
  for use in climate models", J. Atmos. Sci. 53, 3084–3102 (1996),
  doi:10.1175/1520-0469(1996)053<3084:ASCPFU>2.0.CO;2. Not retrievable from
  this project's environment; constants taken from the three sources below,
  which agree.
- S. M. Lazarus, S. K. Krueger & A. S. Frisch, ARM Science Team Meeting
  1999, extended abstract (arm.gov/publications/proceedings/conf09/
  extended_abs/lazarus1_sm.pdf, read 2026-12-12): "taken to be the same as
  Xu and Randall (1996); namely, [γ, α₀, p =] 0.49, 100, and 0.25".
- G. Chen et al., "A neural network-based scale-adaptive cloud-fraction
  scheme for GCMs", JAMES (2023), arXiv:2304.01879, eqs. 1–2 (read
  2026-12-12): α = 100, β = 0.25, γ = 0.49; C = 1 for R ≥ 1.
- NOAA UFS `ccpp-physics/physics/sgscloud_radpre.F90` (nco.ncep.noaa.gov
  copy, read 2026-12-12): `coef_p = 0.25, coef_gamm = 0.49, coef_alph =
  100.`, condensate and saturation as mixing ratios in kg kg⁻¹.
- Xu & Randall, ARM Science Team Meeting 1994 extended abstract
  (arm.gov/.../conf04/extended_abs/xu_km.pdf): a preliminary fit giving
  p = 0.5 and no α. Superseded by the 1996 paper; not used.

## Parameters
| Symbol | Meaning | Value | Unit | Uncertainty | Source |
| --- | --- | --- | --- | --- | --- |
| p | exponent of R | 0.25 | 1 | fit to CRM data, none quoted | XR96 via sources above |
| α₀ | condensate coefficient | 100 | 1 | fit, none quoted | XR96 |
| γ | exponent of (1 − R) q* | 0.49 | 1 | fit, none quoted | XR96 |

Because γ ≠ 1, α₀ carries the units of the fit: l and q* in kg kg⁻¹, as in
the UFS implementation.

## Validity range
Fitted to cloud-resolving model simulations averaged over GCM-sized
domains (per the sources above; the paper's case list is unverified here). The engine applies it
at all latitudes and levels; outside that data the constants are an
extrapolation (Chen et al. 2023 show the fit depends on grid size).

## Conserved quantities
None (a diagnostic). Water paths are the layer masses of the model's
condensate with negative values set to zero (radiation cannot use negative
water).

## Numerical method
Closed form, evaluated per layer; `1 − e^{−x}` via `exp_m1` for small x.

## Verification
Tolerances pre-registered before comparison.

| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| C at 8 (R, l, q*) points | Python transcription of UFS `sgscloud_radpre.F90` (tools/oracles/cloud_cover_xu_randall.py), clamps inactive | 1e-13 relative | pass |
| R ≥ 1 → 1; l = 0, R < 1 → 0; C → R^p for large l; monotone in l and R | analytic | exact / 1e-15 | pass |
| phase weighting of q* | analytic (liquid-only, ice-only, half-half) | exact / 1e-15 | pass |
| layer water paths = q Δσ p_s/g | analytic | 1e-15 relative | pass |
| condensate seen by column physics, globally integrated = model cloud liquid, ice (icy baroclinic wave, 2 days) | model's own integrals | 1e-12 relative | pass |
| in that run, condensate diagnosed clear only where q ≤ 0 | analytic (R ≤ 0) | exact | pass |

## Known limitations
- The model condenses at grid-scale saturation (saturation adjustment), so
  liquid cloud exists only where R = 1 and is diagnosed overcast. Partial
  cover comes only from layers with ice below ice saturation (sublimating)
  or liquid left by transport before adjustment. A sub-grid condensation
  scheme (Sundqvist 1989; Smith 1990; Tompkins 2002) would make condensate
  and cover consistent at R < 1; not implemented.
- Condensate and vapour are spectral fields; their grid values undershoot
  below zero next to sharp cloud edges. Clipping the negatives makes the
  water paths handed to radiation exceed the model's cloud: by 30 % (liquid)
  and 21 % (ice) in the icy baroclinic wave at T21 after 2 days, whose
  initial humidity is discontinuous. In that run some cloudy layers also
  have q < 0 and are diagnosed clear. With grid-point water transport
  (`with_grid_point_water`, `docs/models/tracer-transport.md`) both go away:
  water paths equal the model's cloud to 1e-15.
- Convective (Betts–Miller) clouds carry no condensate and so get no cover;
  in the radiation (`RadiativeHeating::with_clouds`) only large-scale
  cloud shades and traps heat.
- Rain and snow are diagnostic (they fall out within the step), so they
  are not passed to the radiation's effective-radius diagnosis.
- The UFS code applies a condensate threshold of 10⁻⁶ (p/10⁵ Pa) kg kg⁻¹
  and floors/caps; these are not part of XR96 and are not used.
- Original-paper constants not checked against the paper itself (see
  Sources).
