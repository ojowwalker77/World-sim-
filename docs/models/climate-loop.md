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
| Same run | runs without error; every skin temperature within 180–340 K | — | pass: 256.5–301.3 K |

\* Amended before the gate was applied: the first run (2 days, 30 min
steps; 18 min of test time) showed the total itself is useless as a
check, since the ocean's 2×10¹⁹ kg rounds to ~4×10³ kg; it also showed the
run is too slow for CI, so it was shortened to 1 day in 1 h steps.

## Known limitations
- The planet's energy does not close exactly: the atmosphere counts
  vapour as c_pv T (zero at 0 K) and its condensate and precipitation as
  carrying nothing, while the surface uses TEOS-10/IAPWS-06 enthalpies, so
  water crossing the interface changes energy by the difference of the two
  references (the exchange term). Closing it needs one water reference in
  the atmosphere (precipitation leaving with its enthalpy). The ocean Q
  flux, when set, is outside the surface ledger.
- Runoff is held in a ledger on each land tile until rivers route it.
- Test radiation is grey (an idealisation for verification); real gas
  optics come from the radiation crate.
