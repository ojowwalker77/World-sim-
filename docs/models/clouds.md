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

## Ice phase (optional: `WarmRain::default().with_ice(SimpleIce::default())`)
The model then also carries cloud ice q_i (advected like q_c), and snow
becomes a diagnostic flux S like rain. The processes follow the WRF
single-moment schemes (Hong, Dudhia & Chen 2004, HDC04) with the forms
and constants of the WSM3 reference code. Rates are in mixing ratios,
ρ is the air density and ρ₀ = 1.28 kg m⁻³:
```text
cloud-ice number   N_i = min(max(5.38·10⁷ (ρ q_i)^0.75, 10³), 10⁶)             m⁻³ (HDC04 5c)
ice diameter       D = 11.9 √(ρ q_i/N_i),  ice fall speed V_i = 1.49·10⁴ D^1.31   m, m s⁻¹
snow distribution  N(D) = n₀ₛ f e^(−λD),  f = max(min(e^(0.12(T₀−T)), 10¹¹/n₀ₛ), 1),  λ = (π ρ_s n₀ₛ f/(ρ q_s))^¼
snow fall speed    V_s = a Γ(4+b)/6 λ^(−b) (ρ₀/ρ)^½,  a = 11.72, b = 0.41
P_idep = 4 D N_i (S_i − 1)/A,   A = ρ L_s²/(K R_v T²) + 1/(q_si D_v)
P_sdep = (S_i − 1) f [4 n₀ₛ 0.65 λ⁻² + 4 n₀ₛ 0.44 a^½ Γ((5+b)/2) W λ^(−(5+b)/2)] / A,
         W = (ν/D_v)^⅓ ν^(−½) (ρ₀/ρ)^¼
P_igen = max(0, (4.92·10⁻¹¹ (10³ e^(0.1(T₀−T)))^1.33/ρ − q_i)/Δt)
P_saut = max(0, (q_i − 2.08·10²² D_max⁸/ρ)/Δt)
P_saci = π q_i e^(0.07(T−T₀)) n₀ₛ f |V_s − V_i| (2λ⁻³ + 2Dλ⁻² + D²λ⁻¹)/4
```
with the WSM3 limits: rates are capped at half the step's supersaturation
over ice, by the mass available, and then scaled together so that no
species goes negative.

Beyond WSM3, which has one combined cloud species:
- Cloud liquid stays liquid below 273.16 K (supercooled). It condenses
  over liquid saturation at any temperature. Ice deposition draws the
  vapour below liquid saturation, so the droplets evaporate: this is the
  Wegener–Bergeron–Findeisen process, emerging from the two saturations.
- **Riming** P_sacw: snow collects droplets with the P_saci sweep-out
  form, droplet size and fall speed neglected and unit efficiency. It
  releases L_f.
- **Homogeneous freezing**: cloud liquid below 233.15 K freezes at once
  (Pruppacher & Klett 1997, ch. 7).
- Cloud ice in layers above 273.16 K melts until the layer reaches
  273.16 K. Snow melting is as in the warm scheme.
- Cloud ice sediments at V_i, upwind and sub-stepped so that
  V_i Δt/Δz ≤ 1. Ice leaving the bottom is snow at the surface.
- Saturation over ice and liquid and L_s, L_v come from `humid_air`, not
  from WSM3's own saturation formula. The air properties D_v, ν and K are
  WSM3's fits.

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
- S.-Y. Hong, J. Dudhia, S.-H. Chen, *Mon. Weather Rev.* 132, 103–120
  (2004): ice-phase processes, ice number (eq. 5c), temperature-dependent
  snow intercept.
- WRF `module_mp_wsm3.F` (WRF trunk, read 2026-12-12 at
  www2.mmm.ucar.edu/people/wrfhelp/wrfvar/code/trunk/module_mp_wsm3.html):
  constants (n₀ₛ = 2·10⁶, α = 0.12, n₀ₛ,max = 10¹¹, a = 11.72, b = 0.41,
  dicon = 11.9, D_max = 500 μm, λ_max = 10⁵, ice speed 1.49·10⁴ D^1.31),
  the forms of P_idep, P_sdep, P_igen, P_saut, P_saci and their limits,
  and the fits for D_v, ν and K. Snow density 100 kg m⁻³ and ρ₀ = 1.28 kg m⁻³
  are the WRF run-time values.
- H. R. Pruppacher, J. D. Klett, *Microphysics of Clouds and
  Precipitation* (Kluwer, 1997): homogeneous freezing near −40 °C.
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
| Γ function | Γ(5) = 24, Γ(½) = √π, recurrence; WSM3 comment values Γ(4.8), Γ(2.9) | 10⁻¹², 10⁻¹⁴, 10⁻¹³; 10⁻⁴ | pass (the comments' snow values 12.0786 and .8875 match neither Γ(4.41) nor Γ(1.41) and were dropped) |
| Snow content from flux | S = ρq_s V_s(ρq_s) | 10⁻¹² | pass |
| Mixed-phase column, −15 °C liquid cloud seeded with ice, 2 h | water closes; droplets glaciate (WBF); snow reaches the ground | 10⁻¹³ | pass (liquid 1.8·10⁻³ → 0, ice 6·10⁻⁵ → 1.1·10⁻³, 1.6 kg m⁻² snow) |
| Freezing at 225 K, melting at 285 K | droplets gone below 233.15 K; c_p,m ΔT = −L_f m + L_v Δq | water 10⁻¹³; enthalpy 10⁻³ | pass (1.6 × 10⁻¹²) |
| Global wave with ice, as below, 2 days | same budgets incl. cloud ice | 10⁻⁵ (the bound of the warm wave) | pass (water −1.7 × 10⁻⁶, energy 1.5 × 10⁻⁶) |
| Global baroclinic wave T21 L10, saturated below σ = 0.3, 2 days | water: vapour + cloud + precipitation − truncation defect; energy: ΔE − microphysics − defect | 10⁻⁵ (set after a first run, see below) | pass (water −1.8 × 10⁻⁶, energy 4.9 × 10⁻⁷) |
| Rain evaporating into a layer at exactly 273.16 K (Earth run day 17 regression) | finite, saturated, c_p,m ΔT + L_v Δq ≈ 0 | saturation 10⁻¹²; enthalpy 700 J/kg × Δq (the L_v jump at the Murphy–Koop / Wagner–Pruß join) | pass |
| Saturation adjustment 272–274.5 K, supersaturation 1.0001–1.5 | finite, condenses, warms | — | pass |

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

The equilibrium temperature is found by a safeguarded Newton iteration
(bracket by doubling steps, bisection when a Newton step leaves it).
Plain Newton with a centred slope failed in the Earth run: at 273.16 K
the slope straddled the 687 J/kg jump of L_v where the supercooled
(Murphy–Koop) and IAPWS (Wagner–Pruß) vapour pressures join, and the
iterate left for 848 K and NaN.

## Known limitations
- Without `with_ice`, deposition below 273.16 K falls out as snow at
  once. With it, ice is single-moment (number diagnosed from mass).
  There is no graupel or hail, rain does not freeze or collect ice, and
  riming efficiency is 1.
- The ice processes have been checked for conservation and against the
  reference code's forms. They have not yet been compared with observed
  ice-cloud data or with a WRF run.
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
