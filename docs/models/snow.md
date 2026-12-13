# Model card: layered snowpack

## Summary
A multi-layer snowpack on the ground (`worldsim_coupling::snow::SnowPack`):
heat conduction with melt and refreezing, liquid water retention and
percolation, settling under its own weight, penetration of sunlight, and
wet-snow grain growth that lowers the albedo. `LandColumn` carries one and
solves it together with the soil whenever snow lies or falls, so land under
the global atmosphere now accumulates, ripens and melts snow and hands its
melt water to the ground.

## Governing equations
State per layer (top first): mass μ (ice + liquid, kg m⁻²), enthalpy μh
(J m⁻²), thickness D (m), optical diameter d_opt (m). Bulk density ρ = μ/D.
T and liquid mass fraction w_l from h by the water–ice equilibrium at zero
salinity (`worldsim_thermo::sea_ice`: IAPWS-06 ice, IAPWS-09 water).

Heat (mass coordinates, as in `sea-ice.md`, solver shared with sea ice):

```
μᵢ (hᵢ − hᵢ⁰)/Δt = G_{i−½}(T_{i−1} − Tᵢ) − G_{i+½}(Tᵢ − T_{i+1}) + Sᵢ
ε (LW↓ − σ T_s⁴) − H(T_s) − L E(T_s) = G_top (T_s − T₁),   T_s ≤ T_m
```

with G from half-layer resistances ½D/k. The ground below takes
G(T_i) = g₀ + g₁ T_i through its top at the interface temperature T_i
(exact for the linear soil column: two soil solves give g₀, g₁; the pack is
re-solved about the new T_i until it moves less than 10⁻⁹ K), plus the
short-wave transmitted through the pack.

Effective conductivity (Sturm et al. 1997, eq. 4; ρ in g cm⁻³):

```
k = 0.138 − 1.01 ρ + 3.233 ρ²    0.156 ≤ ρ ≤ 0.6
k = 0.023 + 0.234 ρ              ρ < 0.156
```

Fresh snow (Vionnet et al. 2012, eq. 1, after Pahaut 1976), T_a and U the
air temperature and wind speed at the lowest atmosphere level:

```
ρ_new = max(50, 109 + 6 (T_a − 273.15) + 26 U^½) kg m⁻³,   d_opt,new = 10⁻⁴ m
```

Settling (Vionnet et al. 2012, eqs. 5–8, grain-type factor f₂ = 1):

```
dD/D = −σ/η dt,   σᵢ = g (Σ_{j<i} μⱼ + ½ μᵢ)
η = f₁ η₀ (ρ/c_η) exp[a_η (T_fus − T) + b_η ρ],   f₁ = 1/(1 + 60 W_liq/(ρ_w D))
```

At fixed σ, T and f₁ this is dρ/dt = K e^(−b_η ρ), K = σ c_η e^(−a_η(T_fus − T))/(f₁ η₀),
integrated exactly over each step: ρ(t + Δt) = ln(e^(b_η ρ) + b_η K Δt)/b_η,
capped at the pore-free density.

Liquid water (Vionnet et al. 2012, eq. 19): W_max = 0.05 ρ_w D (1 − ρ/ρ_i);
the excess drains to the layer below at its own enthalpy (refreezing there
if the layer is cold) and leaves the bottom as runoff. Rain joins the top
layer. Melting removes ice matrix: a layer that lost ice shrinks in
proportion; refreezing fills pores (no change of D).

Short-wave (Vionnet et al. 2012, eq. 14 and Table 4, clean snow):

```
bands 0.3–0.8, 0.8–1.5, 1.5–2.8 µm, weights 0.71, 0.21, 0.08
α₁ = max(0.6, min(0.92, 0.96 − 1.58 √d)),  β₁ = max(40, 0.00192 ρ/√d) m⁻¹
α₂ = max(0.3, 0.9 − 15.4 √d),              β₂ = max(100, 0.01098 ρ/√d) m⁻¹
α₃ = 346.3 d′ − 32.31 √d′ + 0.88, d′ = min(d, 0.0023),  β₃ = ∞ (top layer)
```

with d the surface layer's d_opt for the albedo and each layer's own ρ and
d_opt for its absorption; what passes the bottom heats the ground.

Wet-snow grain growth (Brun 1989), θ = 100 w_l (% by mass), v = π d_opt³/6:

```
dv/dt = v₀′ + v₁′ θ³   (θ > 0)
```

Sublimation takes mass from the top at its own enthalpy; deposition adds
ice at the skin temperature.

On sea ice (`SeaIceSlab::snow`) the snow layers are stacked on the ice
cells in one implicit column with the ice base at the sea's freezing
point; the light through the snow heats the top ice cell and the runoff
drains to the slab (`sea-ice.md`).

## Sources
- V. Vionnet, E. Brun, S. Morin et al., "The detailed snowpack scheme
  Crocus and its implementation in SURFEX v7.2", Geosci. Model Dev. 5,
  773–791 (2012), doi:10.5194/gmd-5-773-2012, read at
  https://gmd.copernicus.org/articles/5/773/2012/gmd-5-773-2012.pdf
  (2026-12-12). Eqs. 1, 5–8, 14, 19 and Table 4.
- M. Sturm, J. Holmgren, M. König, K. Morris, "The thermal conductivity of
  seasonal snow", J. Glaciol. 43(143), 26–41 (1997),
  doi:10.3189/S0022143000002781 (488 measurements; R² = 0.79 for eq. 4),
  read at the Cambridge Core page (2026-12-12).
- E. Brun, P. David, M. Sudul, G. Brunot, "A numerical model to simulate
  snow-cover stratigraphy for operational avalanche forecasting",
  J. Glaciol. 38(128), 13–22 (1992), doi:10.3189/S0022143000009552:
  confirms the √d form of the albedo and β laws and the wet growth law
  dv/dt = v₀′ + v₁′θ³ of Brun (1989); its scan does not show v₀′, v₁′
  legibly.
- v₀′, v₁′ of Brun (1989): CTSM source `src/biogeophys/SnowSnicarMod.F90`
  (github.com/ESCOMP/CTSM, master, read 2026-12-12) gives
  C1_liq_Brun89 = 1.28 × 10⁻¹⁷ m³ s⁻¹ ("from Brun89") and the CLM5.0
  Technical Note §3.2.3 gives C₁ = 4.22 × 10⁻¹³ for the θ³ term with w_l
  as a fraction, i.e. v₁′ = 4.22 × 10⁻¹⁹ m³ s⁻¹ per %³.
- C. M. Carmagnola et al., The Cryosphere 8, 417–437 (2014),
  doi:10.5194/tc-8-417-2014: fresh-snow d_opt = 10⁻⁴ m in Crocus;
  SSA = 6/(ρ_ice d_opt).

## Parameters
| Symbol | Meaning | Value | Unit | Uncertainty | Source |
| --- | --- | --- | --- | --- | --- |
| a_ρ, b_ρ, c_ρ | fresh density | 109, 6, 26 | kg m⁻³, kg m⁻³ K⁻¹, kg m⁻⁷ᐟ² s¹ᐟ² | fit (Col de Porte) | Vionnet eq. 1 |
| η₀ | viscosity scale | 7.62237 × 10⁶ | Pa s | fit | Vionnet eq. 7 |
| a_η, b_η, c_η | viscosity | 0.1, 0.023, 250 | K⁻¹, m³ kg⁻¹, kg m⁻³ | fit | Vionnet eq. 7 |
| — | liquid holding | 5 % of pores | — | — | Vionnet eq. 19 (Pahaut 1976) |
| — | conductivity fit | eq. 4 | W m⁻¹ K⁻¹ | ±0.1 (95 %) | Sturm 1997 |
| v₀′, v₁′ | wet growth | 1.28 × 10⁻¹⁷, 4.22 × 10⁻¹⁹ | m³ s⁻¹, m³ s⁻¹ %⁻³ | — | Brun 1989 via CTSM |
| ε | emissivity | 1 | — | — | Vionnet §3.8 |
| ρ_i, ρ_w, h, L_f | ice, water | IAPWS-06, IAPWS-09 | | | `worldsim_thermo` |

## Validity range
Seasonal snow, ρ ≤ 600 kg m⁻³ for the conductivity fit (extrapolated above,
reaching 1.9 W m⁻¹ K⁻¹ at ice density). Flat ground (no slope term in σ).
Layers aim at a target mass (10 kg m⁻² by default) and split/merge.
New snow joins the top layer while that is below the target, and always
when the fall itself is below a hundredth of the target (the merge
threshold): the first Earth run had the atmosphere's microphysics
deliver 10⁻⁴⁶ kg m⁻² s⁻¹ of snow onto a full top layer, which then
became a layer of 5×10⁻⁴³ kg m⁻² whose enthalpy per mass was not finite.
A fall of less than the minimum pack (10⁻³ kg m⁻², the mass below which
a pack is handed to the ground) on bare ground or bare sea ice does not
start a pack: it melts on arrival, its latent heat of fusion taken from
the skin (reported as `snowmelt`), as snow falling on open water already
did. The same run started a pack of 10⁻¹⁰ kg m⁻² that then took
0.1 kg m⁻² of rain and had no finite temperature.

## Conserved quantities
Water: snow + runoff + sublimation exactly (extensive sums). Energy: every
mass transfer carries its own specific enthalpy; per step the net surface
flux equals the heat taken by snow and soil to the solver tolerance.

## Numerical method
Backward Euler for conduction with the skin and the ground closure (Newton,
tridiagonal); exact integration of settling over each step; explicit
percolation, sublimation and grain growth after the heat solve.

## Verification
Tolerances fixed before the tests were run.

| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| Settling of one isothermal layer | independent RK4 of dD/dt = −σD/η (10⁵ steps) | 1e-6 relative in ρ | pass: 190.786717 both (from 150) |
| Settling step independence | 1 step vs 100 steps | 1e-12 relative | pass |
| Steady conduction through layers of different density over fixed-temperature ground | ΔT / Σ(D/k_Sturm) | 1e-6 relative in flux | pass: 3.874546624 W m⁻² both |
| Rain refreezing in cold snow (insulated) | final uniform T from ∑ enthalpy (IAPWS-06) | 1e-6 K, no runoff | pass: 269.956483 K, no runoff |
| Rain exceeding the holding capacity | retained = Σ W_max, runoff = rest | 1e-9 relative | pass: 2.7e-15 |
| Melt at a constant 100 W m⁻² surface flux | melted mass = Q t / L_f (IAPWS) | 1e-9 relative | pass: 51.825512202 kg m⁻² both |
| Short-wave partition | absorbed + transmitted = (1 − α) SW; exponential profile | 1e-12 relative | pass |
| Wet grain growth | (d₀³ + 6t(v₀′ + v₁′θ³)/π)^⅓ | 1e-12 relative | pass (4.78 × 10⁻⁴ m after 10 days at 5 %) |
| Snow season on a soil column | per-step net flux = storage; water Δ = Σ(P − E) | 1e-6 W m⁻²; 1e-9 relative | pass: 2.5e-11 W m⁻²; 2e-13 kg m⁻² (pack peaks at 162 kg m⁻², 0.59 m, densities 76–430 kg m⁻³, melts out by day 120) |

## Known limitations
- No dry-snow metamorphism (temperature-gradient and isothermal grain
  growth, depth hoar): the Flanner & Zender (2006) look-up tables and the
  Taillandier et al. (2007) coefficients could not be read from here. Dry
  snow keeps its fresh d_opt, so cold-season albedo is that of fresh snow.
- No impurities: the Crocus age term (an empirical stand-in for deposited
  dust and soot) is left out until aerosol deposition is modelled, so
  melting snow is brighter than observed (≈ 0.8 broadband after ten wet
  days, against 0.5–0.7 in the field).
- Band-2 albedo: Vionnet et al. print 0.9 − 15.4√d; Carmagnola et al.
  (2014) quote values (0.79 at d = 1.09 × 10⁻⁴ m) that fit 0.95. We follow
  the printed equation.
- Full snow cover as soon as any snow lies (no fractional cover); no wind
  drift or wind packing; no slope; no grain-type factor in the viscosity.
- Sturm's fit applies to dry snow; wet layers use it with their bulk
  density.
- Snow lighter than 1 g m⁻² is handed to the ground as runoff with its
  enthalpy.
- The ground water total is a running ledger until soil water is modelled.
- On sea ice, no flooding and snow-ice formation (see `sea-ice.md`).
