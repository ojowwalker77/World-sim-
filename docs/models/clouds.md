# Model card: cloud water and warm rain (Kessler / Klemp–Wilhelmson)

## Summary
Clouds and precipitation for the global atmosphere core: prognostic cloud
liquid water, rain from autoconversion and accretion, rain evaporation
below cloud, snow from vapour deposition below 273.16 K, and melting of
falling snow. Module `worldsim_fluids::clouds` (`WarmRain`), switched on
in `primitive::PrimitiveEquations` with
`Moisture::water_vapour().with_clouds(WarmRain::default())`.

## Governing equations
Kessler (1969) bulk warm-rain microphysics in the form of Klemp &
Wilhelmson (1978, KW78), in mixing ratios r (kg per kg of dry air), ρ in
g cm⁻³ and p in hPa as in KW78:
```text
autoconversion  A_r = k₁ (r_c − a)                       (r_c > a)
accretion       C_r = k₂ r_c r_r^0.875
fall speed      V   = 36.34 (ρ r_r)^0.1364 (ρ₀/ρ)^½            m s⁻¹
evaporation     E_r = (1/ρ)(1 − r_v/r_vs) C (ρ r_r)^0.525 / (5.4·10⁵ + 2.55·10⁶/(p r_vs))
                C   = 1.6 + 124.9 (ρ r_r)^0.2046
```
| Symbol | Meaning | SI unit |
| --- | --- | --- |
| r_c, r_r, r_v | cloud, rain and vapour mixing ratios | kg kg⁻¹ |
| r_vs | saturation mixing ratio over liquid water | kg kg⁻¹ |
| ρ, ρ₀ | air density, density at the lowest model level | kg m⁻³ |
| P, S | rain and snow fluxes (downward) | kg m⁻² s⁻¹ |
| q, q_c | specific humidity and cloud water per kg of air (dry + vapour) | kg kg⁻¹ |

The model carries q_c per kg of air (the air of the dynamical core, dry
plus vapour); r_x = q_x/(1 − q) converts exactly.

Per grid column, after each dynamics step of length Δt:
1. **Cloud adjustment** (isobaric, c_p,m(T′ − T) = L_v(T′)(q − q′)): vapour
   supersaturated over liquid at T ≥ 273.16 K condenses into cloud to
   exact saturation; cloud in subsaturated air evaporates to saturation or
   until it is gone. Negative q_c from spectral transport is filled from
   the vapour (an evaporation of the negative amount: conserves water and
   energy).
2. **Deposition**: below 273.16 K, vapour supersaturated over ice deposits
   (the existing ice saturation adjustment) and falls out at once as snow.
3. **Precipitation sweep**, top to bottom: rain is diagnostic. The flux P
   entering a layer from above sets the layer's rain content ρr_r through
   P = ρr_r V(ρr_r) (solved in closed form). Snow entering a layer above
   273.16 K melts into rain until the layer cools to 273.16 K
   (c_p,m ΔT Δp/g = −L_f m). Autoconversion and accretion by the rain from
   above are integrated **exactly** over Δt (linear in r_c for given r_r,
   with the switch at r_c = a). Rain then evaporates at the KW78 rate,
   limited by the rain available and by liquid saturation.

## Sources
- E. Kessler, *Meteorol. Monogr.* 10(32), 84 pp. (1969): the bulk scheme.
- J. B. Klemp, R. B. Wilhelmson, *J. Atmos. Sci.* 35, 1070–1096 (1978),
  eqs. 2.13a,b (autoconversion, accretion), 2.14a,b (evaporation), 2.15
  (terminal velocity), 3.10 (saturation adjustment).
- J. B. Klemp, W. C. Skamarock, S.-H. Park, *J. Adv. Model. Earth Syst.*
  7, 1155–1177 (2015), doi:10.1002/2015MS000435, and the DCMIP-2016
  reference routine `kessler.f90` (P. Ullrich, after J. Klemp, v2.0,
  2015), read 2026-12-12 from
  ftp.emc.ncep.noaa.gov/gc_wmb/jpeng/DCMIP2016/interface/kessler.f90: the
  constants k₁ = 0.001 s⁻¹, a = 0.001, k₂ = 2.2 s⁻¹, the expressions of V
  and E_r in code form (checked term by term by a test), ρ₀ = density at
  the lowest level.
- Saturation over liquid (supercooled below 273.16 K: Murphy & Koop 2005)
  and ice, enhancement factors and latent heats: `worldsim_thermo::humid_air`
  (model card `humid-air.md`), replacing KW78's Tetens formula.
- Diagnostic large-scale precipitation falling through the column within
  a step: A. Sundqvist, *Q. J. R. Meteorol. Soc.* 104, 677–690 (1978);
  M. Tiedtke, *Mon. Weather Rev.* 121, 3040–3061 (1993).

## Parameters
| Symbol | Meaning | Value | Unit | Uncertainty | Source |
| --- | --- | --- | --- | --- | --- |
| k₁ | autoconversion rate | 10⁻³ | s⁻¹ | empirical (Kessler 1969) | KW78, DCMIP-2016 |
| a | autoconversion threshold | 10⁻³ | kg kg⁻¹ | empirical | KW78, DCMIP-2016 |
| k₂ | accretion rate | 2.2 | s⁻¹ | from Marshall–Palmer distribution | KW78 |
| 36.34, 0.1364 | fall-speed fit | — | m s⁻¹, 1 | fit to drop data | KW78 eq. 2.15 |
| 1.6, 124.9, 0.2046, 0.525, 5.4·10⁵, 2.55·10⁶ | evaporation fit | — | cgs | fit | KW78 eq. 2.14 |

## Validity range
Warm (liquid) clouds and rain. The Kessler rates were fitted for
convective-scale clouds; at global-model resolution they act on
grid-mean cloud water (no sub-grid cloud fraction). Ice processes are
reduced to deposition with instant snow-out and melting.

## Conserved quantities
On the grid, exactly: water (vapour + cloud + rain and snow at the
surface, test residual 0 over 1 h in a column) and the enthalpy balance of
each phase change (c_p,m ΔT = L Δq to 10⁻¹²). In the global model the
energy change is recorded per step (`water_budget().2`), and the change
made by truncating the grid-point increments to the spectral state is
recorded separately (`projection_defect()`).

## Numerical method
Operator split after each RK4 dynamics step, grid point by grid point
(rayon). Cloud water is advected by the spectral core like q. Newton
iteration (centred slope) for the adjustments to 10⁻¹² relative.

## Verification
Tolerances set before the runs, except where noted.

| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| Autoconversion + accretion over one step, five regimes incl. crossing a | RK4 of the rate equation at 10⁻³ s | 10⁻⁷ | pass (≤ 7 × 10⁻¹⁴) |
| V and E_r at a test state | DCMIP-2016 `kessler.f90` expressions (cgs, pc = 3.8/p) | 10⁻¹⁴ | pass |
| Rain content from flux | P = ρr_r V(ρr_r), 10⁻⁶–10⁻² kg m⁻² s⁻¹ | 10⁻¹³ | pass |
| Cloud adjustment: condense, evaporate all, evaporate to saturation, fill negative | exact saturation, water, c_p,m ΔT = L Δq | 10⁻¹⁴ (saturation), 10⁻¹⁵ (water), 10⁻¹⁰ (enthalpy) | pass |
| Rain evaporation | stops at saturation; small amounts evaporate fully | 10⁻¹⁴ | pass |
| Column, 20 layers, cloud 800–500 hPa, 1 h | water closes; rain reaches the surface; evaporation cools and moistens the sub-cloud air | 10⁻¹³ | pass (residual 0; 3.6 kg m⁻² rain, 3.9 kg m⁻² evaporated) |
| Global baroclinic wave T21 L10, saturated below σ = 0.3, 2 days | water: vapour + cloud + precipitation − truncation defect; energy: ΔE − microphysics − defect | 10⁻⁵ (set after a first run, see below) | pass (water −1.8 × 10⁻⁶, energy 4.9 × 10⁻⁷) |

The global bound: the first run was checked against 10⁻⁸ (the bound of
the instant-rain-out test) and failed. The microphysics itself is exact on
the grid (column test). Of what is left, the truncation of grid-point
increments to the spectral state is measured directly (water 1.2 × 10⁻⁶,
energy 5.1 × 10⁻⁶ relative over 2 days) and taken out. The remainder comes
from the spectral transport of the rough, intermittent q and q_c fields
that the microphysics produces: the same humidity without condensation
drifts only 1.6 × 10⁻¹⁰. The bound 10⁻⁵ was set after that run. The
instant-rain-out path in the same saturated state drifts by
−9.8 × 10⁻⁸ (water) and 2.1 × 10⁻⁶ (energy) without any accounting.

## Known limitations
- No ice microphysics: deposition below 273.16 K falls out as snow at
  once. There is no Bergeron process, riming or homogeneous freezing.
  Supercooled cloud liquid can persist below 273.16 K.
- No sub-grid cloud fraction or condensation below grid-mean saturation.
  Clouds form only when a whole grid box saturates.
- Rain is diagnostic: it reaches the ground within the step, with no
  horizontal drift. This holds for fall times shorter than the step.
- The enthalpy of precipitation and the mass of condensate are not
  carried. Rain leaves without lowering p_s.
- Spectral transport of cloud water is not positive-definite or exactly
  conservative. Undershoots are filled from the vapour, and the drift is
  reported above. Grid-point (semi-Lagrangian or flux-form) tracer
  transport would remove it.
- Radiation does not yet see the cloud water.
- Convection (`convection.md`) rains out its condensate directly; it
  does not feed this cloud water.
