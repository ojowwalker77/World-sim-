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
Closure through the atmosphere (its condensation heating and the
reference state of water in it) is not yet booked (see limitations).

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
| Same run | runs without error; every skin temperature within 180–340 K | — | pass: 256.5–301.3 K |

\* Amended before the gate was applied: the first run (2 days, 30 min
steps; 18 min of test time) showed the total itself is useless as a
check, since the ocean's 2×10¹⁹ kg rounds to ~4×10³ kg; it also showed the
run is too slow for CI, so it was shortened to 1 day in 1 h steps.

## Known limitations
- No global energy budget yet: the atmosphere's total energy, the surface
  heat contents and the radiation at the top still need one bookkeeping
  (including the enthalpy of precipitation and evaporation, which the
  atmosphere and the surface reference differently).
- Runoff is held in a ledger on each land tile until rivers route it.
- Test radiation is grey (an idealisation for verification); real gas
  optics come from the radiation crate.
