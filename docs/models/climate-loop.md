# Model card: coupled climate loop (atmosphere over the surface)

## Summary
`worldsim_coupling::climate::Climate` steps the global atmosphere
(`worldsim_fluids::primitive::PrimitiveEquations`, normally the Earth preset
`worldsim_fluids::earth::atmosphere` with radiation added) together with the
planet's surface (`atmosphere_surface::PlanetSurface`: land columns on
frozen ground with snow, and slab ocean with sea ice) and keeps the global
water budget of the whole system.

## Governing equations
No new physics: each step is the exchange of `surface-energy-balance.md`
("Coupling to the global atmosphere"): skin states to the atmosphere; the
atmosphere's step with the surface fluxes it computes (Monin–Obukhov, its
boundary layer) and its precipitation; the surface's implicit step against
those fluxes; the surface's corrections (ΔH, ΔE) queued for the atmosphere's
next step.

Global water, kg:

```
W = ∫ Σ_k (q_v + q_c + q_i)_k Δσ_k p_s dA / g          (atmosphere)
  + ∫ w_s dA                                           (surface: ocean and ice fresh water, snow,
                                                        soil water, runoff and drainage ledgers)
  + Δt ∫ ΔE dA                                         (evaporation correction queued)
  − D                                                  (water added by spectral truncation of
                                                        microphysics increments; 0 with grid water)
```

dW/dt = 0: precipitation leaves the atmosphere exactly as it reaches the
surface, and the surface's evaporation reaches the atmosphere either in the
same step (the atmosphere's own flux) or in the next (the correction).

## Sources
- Surface exchange and corrections: `surface-energy-balance.md`.
- Atmosphere water budget: `primitive-equations.md` (grid-point water,
  stage-weighted exchange).

## Parameters
None of its own.

## Validity range
Surface tiles are stable and accurate (first order) up to 1 h steps; the
atmosphere sets its own limit (semi-implicit, ~6900 s at T21 L10 from rest).

## Conserved quantities
Water, to round-off of the ledgers. Surface heat, tile by tile: the
change of each tile's enthalpy is the heat its skin passed down plus the
enthalpy fresh water carried in. At the interface the atmosphere radiated
with the skin it was shown while the surface emitted from its new skin;
the difference ε σ (T_s¹⁴ − T_s⁰⁴) is added to the sensible-heat correction,
so the energy that crossed the interface is the same on both sides.
Energy is booked on both sides (`Climate::energy_budget`, see the module
documentation for the terms): the surface side closes to round-off, the
atmosphere side to its own numerical residual (time splitting), and the
exchange term — the energy the air and the surface book differently
because they hold water in different reference states — is reported.

## Present-day Earth
`worldsim_coupling::earth` sets up the first run of the planet as it is
today; `examples/earth_climate.rs` runs it and writes daily global
diagnostics and final zonal means.

Inputs and their sources:

| Input | Value | Source |
| --- | --- | --- |
| Land and ice sheets | 1° land and glaciated fractions, averaged over each model cell; a column is land where its land fraction ≥ ½, an ice sheet where the glaciated fraction is at least half its land | Natural Earth 1:110m `ne_110m_land` and `ne_110m_glaciated_areas` (public domain; raw.githubusercontent.com/nvkelso/natural-earth-vector, SHA-256 in `data/land_fraction_1deg.txt`), rasterised by `tools/coupling/gen_land_fraction.py` (20 × 20 sub-points per 1° cell). Global land 28.9 %, glaciated 2.7 %. |
| CO₂, CH₄, N₂O | 397.5 ppm, 1831 ppb, 327.0 ppb | RFMIP-IRF experiment 0, "present day" (Pincus, Forster & Stevens 2016, GMD 9, 3447), the file the radiation crate vendors |
| O₃ | zonal mean in 10° bands, linear in latitude and ln p | the 100 RFMIP present-day profiles, weighted by their RFMIP site weights (`tools/coupling/gen_ozone.py`). Columns 255–400 DU (tropics ~260, northern high latitudes ~350–400) |
| Gas optics | ecCKD long-wave and short-wave, clear sky | radiation crate (`radiation.md` card) |
| Snow-free land albedo | 0.265 | CLM5 Technical Note, Table "Dry and saturated soil albedos": colour class 10, mean of dry and saturated, visible and near-infrared weighted equally (no vegetation yet) |
| Land roughness | bare soil z₀ₘ = 0.00085 m, glacier 0.0023 m; z₀ₕ = z₀q = z₀ₘ | CLM5 Technical Note §5 (Meier et al. 2022) for z₀ₘ; CLM5 makes z₀ₕ, z₀q depend on u* (its eq. 5.82), which the fixed-length interface cannot express |
| Soil | loam (40 % sand, 20 % clay), 2 m of ground in 8 cells, head −1 m | as the climate-loop test; no soil map yet |
| Ice sheets | 1000 kg m⁻² of fresh snow (Crocus fresh density and optical diameter) on frozen ground | a stand-in: there is no ice-sheet model and no orography yet |
| Ocean | 50 m slab, S_A = 35 g kg⁻¹, no ocean heat transport | — |
| Start (first runs; `EARTH_START=formula`) | sea and land skin at the aqua-planet control SST, 27 °C (1 − sin²(3φ/2)) within 60°, 0 °C poleward (Zappa, Lucarini & Navarra 2011, arXiv:1110.2522 §2); air at rest, T = (300 − 40 sin²φ) σ^0.19 K, 80 % relative humidity below σ = 0.3; 20 March 2000 | idealised start, so the first days are spin-up |
| Start (default since the first runs) | air at rest on 1000 hPa; air temperature, water vapour (mole fraction, converted with the IAPWS-95 and CIPM-2007 molar masses) and sea and land skin from zonal means of the 100 RFMIP-IRF present-day profiles in 10° bands, linear in latitude and ln p (`PresentDayAir`, `tools/coupling/gen_present_day_air.py`; the same table and weighting as the ozone) | Pincus, Forster & Stevens 2016, GMD 9, 3447. About six reanalysis snapshots per band, so a sample of today's climate rather than a climatology; 90–80° S takes 80–70° S. Tropical column: surface 300.9 K, tropopause 195 K at 100 hPa, surface vapour 0.025 mol mol⁻¹ |

Pre-registered checks (written before the first full run):

| Check | Reference | Tolerance |
| --- | --- | --- |
| Water | W constant | \|ΔW\| < 1e-9 of the atmosphere's vapour, every day |
| Surface energy | r_s | < 1e-6 W m⁻² global, every day |
| Atmosphere energy | r_a | \|r_a\| < 1 W m⁻² daily mean |
| Exchange term | reported | \|exchange\| < 5 W m⁻² daily mean |
| Stability | every skin temperature | 180–340 K |
| Clear-sky top of atmosphere, mean of the last 10 days of a run of at least 20 days | CERES EBAF Ed4.0: clear-sky OLR 268 W m⁻², clear-sky absorbed solar 287 W m⁻² (Wild et al. 2019, Clim. Dyn. 52, doi:10.1007/s00382-018-4413-y, quoting CERES) | each within ±15 W m⁻² (the surface albedo has no vegetation and the slab has not reached equilibrium; a looser match would point at the radiation or the surface) |

First results (2026-12-13, T21 L20, 1 h steps, from main at 1a85336):

| Check | Run with clouds, 30 days | Clear-sky radiation, 16 days |
| --- | --- | --- |
| Water | pass, ≤ 1.0 × 10⁻¹³ | pass, ≤ 2.8 × 10⁻¹⁴ |
| r_s | pass, ≤ 1.7 × 10⁻¹¹ W m⁻² | pass, ≤ 1.1 × 10⁻¹¹ W m⁻² |
| r_a | pass, \|r_a\| ≤ 0.39 W m⁻² | pass, ≤ 0.53 W m⁻² |
| Exchange as registered (E books) | **fail**: 92 W m⁻² on day 1, then up to 22; ≈ L_v (P − E) | **fail**, same cause |
| Exchange in the shared water reference† | day 1 **fail** (12.8), days 2–30 ≤ 4.7 W m⁻² | days 1–2 **fail** (13.1, 5.5), then ≤ 4.0 |
| Skins | pass, 203–320 K | pass, 205–312 K |
| Clear-sky OLR, last 10 days‡ | — | **fail**: 237.9 W m⁻² (days 7–16) vs 268 ± 15 |
| Clear-sky ASR, same days‡ | — | pass: 285.3 vs 287 ± 15 |

All-sky, last 10 days: OLR 218.0, ASR 245.8, net +27.8 W m⁻² (from +56
on day 5), T_s 284.5 K, P 2.95 and E 3.31 mm d⁻¹, Antarctic sea ice
2.8 × 10⁶ km² by day 30. The run is far from equilibrium: the idealised
start's stratosphere (150–180 K at σ = 0.025–0.075, still 180–210 K at
day 30) and the 50 m slab need months to years; the clear-sky OLR failure
is read against that, not yet against the radiation.

† Amended after the first runs: the exchange as registered is dominated by
L_v (P − E), the air holding vapour without its latent heat, which is a
difference of references, not of physics. The shared-reference
exchange (`reference_exchange`, from #80's fields) is the measure kept.
‡ The registered window needs ≥ 20 days; the clear-sky run stopped at
step 388 (day 17) with NaN rain in one column (30.5° S, 0° E; the
start-of-step air was handed to the weather thread), so the numbers are
days 7–16 and the check is to be repeated.

## Numerical method
Sequential coupling, first order in time (the surface answers the
atmosphere's step; its correction is applied one step late, which keeps
each step's totals exact).

## Verification
Tolerances fixed before the runs.

| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| Earth preset T10 L8, grey radiation, 1 day in 1 h steps, land on loam ground in one sector, slab ocean with polar ice elsewhere | W constant | 1e-9 of the gross water exchanged (∫∫ (\|E\| + P) dA dt); changes summed part by part, the surface tile by tile* | pass: 9.3e-14 (−518 kg of 5.6×10¹⁵ kg) |
| Same run, surface heat: land (soil + snow) and ocean (slab + ice + snow), tile by tile | ΔH = Σ storage Δt + water enthalpy | 1e-9 of Σ \|storage\| Δt | pass (6.7e-16) |
| Same run: energy, atmosphere side | r_a = ΔE_a − (F_top − R_s + T + ΔL + ΔC + ΔD) | \|r_a\| < 1 W m⁻² global mean (the weather thread measured −0.45 W m⁻² for this preset at 1 h steps from rest; it is the time scheme damping gravity waves near 1/Δt without returning the energy as heat, −0.05 W m⁻² at 30 min steps) | pass: −0.038 W m⁻² |
| Same run: energy, surface side | r_s = ΔH_s − (S + ΔW_h) | 1e-9 of Σ \|storage\| Δt | pass (8.4e-15) |
| Same run: exchange term | estimate before the run: rain reaching the surface carries its liquid enthalpy (~4×10⁴–7×10⁴ J kg⁻¹ above the TEOS-10 reference at 10–17 °C, times ~3×10⁻⁵ kg m⁻² s⁻¹ ≈ 1–2 W m⁻²) that the air never held; evaporation leaves the surface as h_v(T_s) and enters the air as c_pv T | \|exchange\| < 5 W m⁻² global mean (sanity bound; it is reported, not closed) | pass: 4.04 W m⁻², more than the 1–2 W m⁻² estimated from rain alone: the vapour terms (L E taken from the surface vs the air's condensation heating net of c_pv T leaving with the precipitation) make up the rest. Planet residual 4.00 W m⁻² against 44.5 W m⁻² absorbed at the top. |
| Same run, books in the shared water reference (`atmosphere_reference_residual`, `reference_exchange`): the air's energy E_R = E_a + ∫ `water_reference_energy` (liquid water at its triple point, as the surface), its sources the weather thread's `sensible_heating`, `evaporation_enthalpy`, `precipitation_enthalpy`, `water_mass_energy` | r_a,R = ΔE_R − (F_top − R_s + sensible + h_E − h_P + dry-air term + ΔD) | \|r_a,R\| < 1 W m⁻², \|exchange_R\| < 5 W m⁻² (bounds written before the first run) | pass: r_a,R −0.038 W m⁻² (as r_a), exchange 4.04 → 1.45 W m⁻², planet residual 4.00 → 1.41 W m⁻². What remains is what the two sides book differently for the same crossing: precipitation leaves the air at the temperature where it formed but enters the surface at the skin's, and the boundary layer's sensible heating of E is not the surface-layer flux the surface lost |
| Same run | runs without error; every skin temperature within 180–340 K | — | pass: 256.5–301.3 K |

\* Amended before the gate was applied: the first run (2 days, 30 min
steps; 18 min of test time) showed the total itself is useless as a
check, since the ocean's 2×10¹⁹ kg rounds to ~4×10³ kg; it also showed the
run is too slow for CI, so it was shortened to 1 day in 1 h steps.

## Known limitations
- The planet's energy does not close exactly. In E the atmosphere counts
  vapour as c_pv T (zero at 0 K) and its condensate and precipitation as
  carrying nothing, while the surface uses TEOS-10/IAPWS-06 enthalpies, so
  water crossing the interface changes energy by the difference of the two
  references (`exchange`, ~L_v (P − E) on a day that rains out more than it
  evaporates). In the shared reference (`reference_exchange`) that term is
  gone; ~1.4 W m⁻² remains, because precipitation is not warmed or cooled
  to the skin on its way down and the boundary layer's heating of E
  differs from the surface-layer flux. The ocean Q flux, when set, is
  outside the surface ledger.
- Runoff is held in a ledger on each land tile until rivers route it.
- Test radiation is grey (an idealisation for verification); real gas
  optics come from the radiation crate.
