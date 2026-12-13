# Model card: surface energy balance (land column and slab ocean)

## Summary
The lower boundary of the atmosphere (`worldsim_coupling::surface`): for
each surface column, the skin temperature that balances absorbed
radiation, emitted long-wave, the turbulent sensible and latent heat
fluxes and the heat taken up below, over land (a massless skin on a soil
heat-conduction column) and over ocean (a well-mixed TEOS-10 seawater
mixed layer, the "slab ocean"). It hands the atmosphere the skin state
before its step and takes back the fluxes after it, so energy and water
balance exactly across the interface.

## Governing equations
Fluxes positive upward, radiation positive downward, SI units.

Land skin (no heat capacity) on a soil column, Fourier conduction
(Carslaw & Jaeger §1.6; as in `conduction.rs`):

```
(1 − α) SW↓ + ε (LW↓ − σ T_s⁴) − H(T_s) − L E(T_s) − G = 0
C(z) ∂T/∂t = ∂/∂z (k(z) ∂T/∂z),   T(0, t) = T_s,   −k ∂T/∂z |bottom = Q_geo
```

Slab ocean of mass M per unit area, Absolute Salinity S_A, Conservative
Temperature Θ (TEOS-10: potential enthalpy h⁰ = c_p0 Θ, so M c_p0 Θ is the
conserved heat content):

```
M c_p0 dΘ/dt = (1 − α) SW↓ + ε (LW↓ − σ T_s⁴) − H − L E − L_f S + Q
dM/dt = P − E,   d(M S_A)/dt = 0,   T_s = t(S_A, Θ, p = 101 325 Pa)
```

Turbulent fluxes come from the atmosphere (its Monin–Obukhov scheme),
evaluated at the skin state it was shown (H⁰, E⁰), with derivatives at
frozen transfer coefficients:

```
H(T_s) = H⁰ + ∂H/∂T_s (T_s − T_s⁰)
E(T_s) = E⁰ + ∂E/∂q_s ∂q_s/∂T_s (T_s − T_s⁰)
```

Surface humidity: land q_s = β q_sat(T_s, p) (wetness β ∈ [0, 1]), q_sat
over liquid above the triple point and over ice below, with the
enhancement factor (`worldsim_thermo::humid_air`). Ocean: vapour pressure
over seawater e = a_W f e_s(T_s), with the activity of water

```
a_W = exp[(μ_W(S_A, T, p) − μ_W(0, T, p)) / (R_W T)] = exp[(g^S − S_A g^S_S) / (R_W T)],   R_W = R/M_W,
```

from the TEOS-10 Gibbs function (μ_W = g − S_A g_S; equal chemical
potential of water in seawater and in its ideal vapour). a_W ≈ 0.9815 at
S_A = 35 g/kg. L is the latent heat of vaporisation (sublimation below
the triple point) by Clausius–Clapeyron at the skin temperature
(`humid_air::latent_heat_*`).

Exchange: the atmosphere already took H⁰ and E⁰; the surface returns
(H − H⁰, E − E⁰), which the atmosphere applies in its next step.

## Sources
- H. S. Carslaw, J. C. Jaeger, *Conduction of Heat in Solids*, 2nd ed.,
  OUP 1959 (Fourier conduction, as in `conduction.rs`).
- C. S. Bretherton, Atm S 547 Boundary Layer Meteorology, lecture 10,
  "Surface energy balance (Garratt 5.1–5.2)",
  https://atmos.uw.edu/academics/classes/2013Q2/547/lect10.pdf (read
  2026-12-12): surface energy balance; periodic soil temperature
  T = T̄ + Re[A e^{−(1+i)z/D} e^{iωt}], D = (2κ/ω)^½, ground flux leading
  the surface temperature by one-eighth of a cycle; moist soil
  κ ≈ 0.8 × 10⁻⁶ m² s⁻¹.
- IOC, SCOR and IAPSO, *The international thermodynamic equation of
  seawater – 2010*, Manuals and Guides No. 56 (TEOS-10; as cited by
  GSW-Python 3.6.23): Gibbs function, Conservative Temperature, μ_W.
  Implemented in `worldsim_thermo::seawater` (model card
  `seawater-teos10.md`).
- Oracle: GSW-Python 3.6.23 (`gsw.chem_potential_water_t_exact`,
  `gsw.t_from_CT`), `tools/oracles/surface_gsw.py`, fixture
  `crates/coupling/tests/data/surface_gsw.txt`.

## Parameters
| Symbol | Meaning | Value | Unit | Uncertainty | Source |
| --- | --- | --- | --- | --- | --- |
| σ | Stefan–Boltzmann constant | 2π⁵k⁴/(15h³c²) | W m⁻² K⁻⁴ | exact | CODATA 2022 (`worldsim-constants`) |
| c_p0 | TEOS-10 heat capacity of potential enthalpy | 3991.86795711963 | J kg⁻¹ K⁻¹ | exact by definition | TEOS-10 |
| R, M_W | molar gas constant, molar mass of water | N_A k; 0.018015268 | J mol⁻¹ K⁻¹; kg mol⁻¹ | exact; IAPWS | CODATA 2022; IAPWS-95 |
| α, ε, β, depth, k, C | albedo, emissivity, wetness, slab depth, soil properties | inputs | – | – | supplied per column by the caller |

The model has no tuned constants. Albedo, emissivity, wetness, slab depth
and soil properties are inputs describing the surface.

## Validity range
Skin temperatures within the ranges of the thermodynamic functions (humid
air 123 K–critical for liquid, ice down to 50 K; TEOS-10 seawater
261–353 K, S_A ≤ 0.12). The slab stops with `SurfaceError::Freezing` at
the TEOS-10 freezing point, because sea ice is not modelled yet. Soil does
not freeze (no latent heat of soil water) and holds a fixed water content.

## Conserved quantities
- Every step the skin balance closes: absorbed SW + net LW − H − L E =
  heat into soil or slab, to ~1e-10 W m⁻².
- Soil: Σ C_i T_i changes by exactly the heat that crossed the skin and the
  bottom (finite-volume telescoping), to round-off of the heat content.
- Slab: M¹ c_p0 (Θ¹ − Θ⁰) = Δt × net flux exactly (the increment is the
  unknown, so no cancellation); salt M S_A is constant bit for bit; mass
  changes by exactly Δt (P − E). Fresh water arrives or leaves at the
  slab's own Θ, so it carries no sensible heat of its own; snow melts first
  (L_f S taken from the slab).
- With the returned correction, the atmosphere's totals of H and E equal
  the surface's.

## Numerical method
Backward Euler for the whole surface step (L-stable: the massless skin
makes the land system stiff). Land: the soil step is linear in T_s, so the
heat into the soil is affine in T_s; Newton on the scalar skin balance
(with σT_s⁴ exact), re-linearised about each iterate, then one final soil
solve (tridiagonal). Slab: Newton on the Θ increment with the in-situ
temperature evaluated exactly, iterated with the mass change from the
corrected evaporation to a fixed point. First order in time, second order
in space for the soil column.

## Verification
Tolerances fixed before the comparison runs.

| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| Water activity a_W, S_A 5–40 g/kg, −1.5–32 °C | GSW-Python μ_W | 1e-10 relative | pass (1e-16) |
| In-situ T from Θ | GSW-Python `t_from_CT` | 1e-8 K | pass |
| Land skin, linear periodic balance on semi-infinite soil (ε = 0, H = h ΔT, F̄ = F₁ = 200 W m⁻², h = 20 W m⁻² K⁻¹, κ = 0.8e-6 m² s⁻¹) | exact T_s = T̄ + Re[F₁ e^{iωt}/(h + k(1+i)/D)] | error < ωΔt of the amplitude; order 1 in Δt | pass (5.58, 2.80, 1.40 % at Δt = 1800, 900, 450 s; order 0.998, 0.999) |
| Land skin balance and soil heat budget | exact bookkeeping | 1e-9 W m⁻²; 1e-12 of heat content | pass (1e-10; 4e-13) |
| Wet land, two days with radiation and bulk fluxes | implicit correction = derivative × ΔT_s; budget closed | 1e-9 W m⁻² | pass |
| 50 m slab, annual linear periodic cycle | exact T_s = T̄ + Re[F₁ e^{iωt}/(h + iωMc_p0/s)] | error < ωΔt of the amplitude | pass (0.35 %, ωΔt = 1.7 %) |
| L_f at the triple point | 333.4 kJ/kg (`ice-ih.md`) | 0.1 kJ/kg | pass (333.44) |
| Slab with rain, snow and evaporation, five days | salt, mass, heat budgets | salt exact; mass 1e-9 kg m⁻²; heat 1e-12 | pass |

## Land over ground (soil water, ice and heat)
`LandColumn::with_ground` puts the skin on a `Ground` column
(`frozen-ground.md`: mixed-form Richards equation with freezing = drying,
enthalpy heat equation) instead of the dry conduction column. The skin
balance is unchanged; what changes is G and the water below the skin.

Bare-soil surface humidity (Philip 1957, as written in the CLM5 Technical
Note, eq. 5.73, `doc/source/tech_note/Fluxes/CLM50_Tech_Note_Fluxes.rst`
in the CTSM repository): equilibrium of soil water at matric head ψ (m)
with vapour,

```
q_s = β q_sat(T_s, p),   β = exp(g ψ₁ / (R_v T_s)),   R_v = R/M_W,
```

ψ₁ the head of the top cell (β = 1 for ψ₁ ≥ 0). In frozen soil ψ₁ is the
liquid head, which is on the freezing curve, so β q_sat(liquid) is the
vapour in equilibrium with the ice (the same Clapeyron equilibrium the
ground uses). ∂β/∂T_s is neglected in ∂q_s/∂T_s.

Water through the skin: rain − E reaches the soil surface as a supply
(`TopBoundary::Supply`, the soil water solver limits infiltration by
ponding at ψ = 0 and evaporation at `dry_head`, default −10⁵ m where
β < 10⁻³). Water crosses the skin at T_s (meltwater under snow at the
melting point). The evaporation the soil could not deliver is taken off
the returned E, and its latent heat, already spent by the skin, goes to
the air as sensible heat, so the energy handed to the atmosphere is the
same. Infiltration excess is booked as runoff (for surface flow to
route), base drainage as drainage.

Coupling within the step: the water half of the ground step needs E,
which needs T_s, which needs G after the water half. They are iterated to
a fixed point (|ΔT_s| ≤ 10⁻¹⁰ K, at most 8 passes); any remaining gap
between the skin's E and the one the water half used goes to sensible
heat, as above. Within a pass the skin balance is solved by Newton with
G re-linearised (±1 mK centred difference) about each iterate until the
skin moves less than 10⁻⁸ K (an exact-equality stop made most passes run
all 12 re-linearisations, 8× the cost, for no change in the result
beyond round-off). Under snow, the pack's runoff (less the evaporation it
could not supply) and the interface temperature are iterated the same way
(secant on the water, at most 40 passes, to 10⁻¹³ kg m⁻²; G is
re-linearised about each iterate with a ±1 mK centred difference, since
latent heat makes it nonlinear in frozen ground). The pack's percolation
has thresholds, so that iteration can fail to settle; the remainder is
held between pack and soil as liquid at the melting point (`held_melt()`,
counted in `water()`) and given to the ground the next step. Found by
the snow-season test below: with a plain fixed point 3 of its 7200 steps
did not settle (water off by up to 2×10⁻⁷ kg m⁻², failing the budget
gate); with the secant 1 step still did not, and the held water closes
the budget.

Budgets: `water()` (snow + held meltwater + ground water + runoff +
drainage) changes by
exactly Δt (rain + snow − E); the column's heat (ground `energy()` + snow
enthalpy) changes by the heat the skin passed down (storage) plus the
enthalpy water carried into and out of them (`water_enthalpy()`).

Verification (tolerances fixed before the runs):

| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| Snow season on loam ground (as the conduction-column season in `snow.md`, 150 days) | skin balance; water and heat budgets | skin 1e-6 W m⁻²; water 1e-9 of precipitation; heat 1e-3 J m⁻² | pass: 2e-10 W m⁻²; 4e-12 kg m⁻²; 4e-6 J m⁻² |
| Same season: meltwater soaks in | gain in ground water + drainage from peak SWE to the end ≥ half the peak SWE | ≥ 0.5 | pass: 105 of 133 kg m⁻² |
| Drying of bare sand under clear-sky days, no rain | β from the Kelvin equation; E falls as the top dries | E on day 10 < 0.5 × E on day 1; budgets as above | pass: 5.0 → 0.67 kg m⁻² d⁻¹; 3e-14 kg m⁻², 3e-6 J m⁻² |
| Rain on frozen versus thawed loam, cold air | ground infiltration-excess | frozen runoff > thawed runoff and > half of the rain | pass: 119.6 vs 25.2 of 120 kg m⁻² |

## Coupling to the global atmosphere
`worldsim_coupling::atmosphere_surface::PlanetSurface` holds one tile
(land column or sea-ice slab) per atmosphere grid column and runs the
exchange with `worldsim_fluids::primitive::PrimitiveEquations`: skin
states in (`set_surface`), the atmosphere's step-mean fluxes and
derivatives out (`surface_exchange`), the surface step, and the
corrections back (`add_surface_correction`, applied in the atmosphere's
next step). Open-water roughness needs the kinematic viscosity of air,
ν = μ/ρ: μ from Chapman–Enskog mixture-averaged transport (`gas-transport.md`)
of dry air of the CIPM-2007 reference composition (A. Picard, R. S.
Davis, M. Gläser, K. Fujii, *Metrologia* 45, 149 (2008), Table 1: N₂
0.780848, O₂ 0.209390, Ar 0.009332, CO₂ 0.00040, renormalised; the
remaining constituents are 2.9 × 10⁻⁵), ρ = p M_a/(RT) with M_a =
28.96546 g/mol. Humidity's effect on ν is neglected.

| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| Air viscosity 220–320 K | CoolProp 8.1.0 `Air` (Lemmon et al. 2004) | 3 % | pass (+0.65 to +1.06 %) |
| T10 aquaplanet, 50 m slab with polar ice, boundary-layer fluxes, 2 h | water lost by the ocean = water gained by the atmosphere + the queued correction | 1e-6 of the exchange | pass (2.8e-10) |

## Known limitations
- The conduction column keeps a fixed wetness and has no hydrology; use
  `with_ground` for soil water, ice and Kelvin surface humidity. No
  vegetation (transpiration, interception, canopy), no dry-surface-layer
  vapour resistance, no surface water storage beyond the runoff ledger.
- No ocean cool skin or diurnal warm layer: the slab's surface is its bulk
  temperature. No ocean dynamics beyond a prescribed Q flux.
- Rain and snow carry no sensible heat of their own; snowfall on the
  ocean melts with L_f at the triple point (IAPWS-95 liquid minus IAPWS-06
  ice enthalpy, 333.44 kJ/kg), not at its own temperature. Over ground,
  rain enters at the skin temperature, not its own (its enthalpy is
  booked in `water_enthalpy()`, not in the skin balance).
- First order in time (backward Euler), the price of stability for a
  massless skin.
