# Model card: surface runoff over soil (rain, infiltration, run-on)

## Summary
Rain falling on terrain soaks into the soil until the soil cannot take it,
and the rest flows over the ground as a thin sheet that gathers into
streams; water that flows from rock or pavement onto soil soaks in there
(run-on). `worldsim_coupling::surface_runoff::SurfaceRunoff` couples the
planar shallow-water model (`shallow-water-planar.md`) to one Richards soil
column per cell (`soil-water.md`).

## Governing equations
Surface (per unit area, x, y horizontal):

```
∂h/∂t + ∇·(h u) = R − i
∂(h u)/∂t + ∇·(h u ⊗ u + ½ g h² I) = −g h ∇z_b − g n² |u| u / h^{1/3}
```

Soil column under each pervious cell (depth d down):

```
∂θ/∂t = −∂q/∂d,   q = K(ψ)(1 − ∂ψ/∂d),   q(0) = i
```

R rain rate, i infiltration rate (m s⁻¹), other symbols as in the two
cards above. At the surface the soil takes everything it is offered (rain
plus standing water) up to its infiltration capacity, the flux it takes
with the surface held at ψ = 0; when the offer exceeds the capacity the
surface sits at ψ = 0 and the rest stays on (or runs over) the ground.
This is infiltration-excess (Hortonian) runoff (Horton 1933). The ponded
water's own head is neglected in the soil boundary (ψ = 0, not ψ = h).

## Sources
- Horton, R. E. (1933), "The role of infiltration in the hydrologic
  cycle", Trans. AGU 14:446–460: infiltration capacity and
  infiltration-excess runoff.
- Surface flow: `shallow-water-planar.md` (Audusse et al. 2004
  hydrostatic reconstruction, Xia et al. 2017 implicit friction,
  kinematic-wave check of rain on a plane after Woolhiser & Liggett 1967).
- Soil: `soil-water.md` (Celia et al. 1990 mixed-form Richards) and
  `soil-properties.md` (Cosby et al. 1984 / Clapp & Hornberger 1978
  through the CLM5 Technical Note).

## Parameters
None of its own. Rain, Manning n and the bed come from the surface model;
soil hydraulic functions from the soil type of each cell. The coupling
step Δt_c is a numerical choice (see Numerical method).

## Validity range
That of the two parts: hydrostatic sheet and channel flow; Darcy flow in
rigid, unfrozen, isothermal soil; vertical soil flow only (no lateral
subsurface flow between columns, no groundwater); no evaporation from
the surface water yet.

## Conserved quantities
Water, exactly: surface volume + soil storage − initial = rain + boundary
inflow − drainage through the column bases. The surface solver keeps its
own ledger to round-off; each soil column closes its balance to round-off
(soil-water card); the hand-over moves the same numbers between them.

## Numerical method
Lie splitting per coupling step Δt_c, cell by cell: (1) the soil column
steps Δt_c with supply P = h/Δt_c + R (its own choice of flux or ψ = 0
boundary, backward Euler); (2) e = RΔt_c − I goes to the surface, as rain
of rate e/Δt_c over the step if e ≥ 0, or as an immediate removal of
standing water (with its momentum) if e < 0 — never more than h; (3) the
surface advances Δt_c with its own CFL-limited steps. First order in
Δt_c: water ponds and runs on for up to one coupling step before the soil
sees it. Rain below the capacity never reaches the surface solver at all.

## Verification
Tolerances fixed before running the comparisons. Soil: loam (sand 40 %,
clay 20 %, no organic matter; Clapp–Hornberger via `SoilTexture`,
K_s = 3.77 × 10⁻⁶ m s⁻¹ = 13.6 mm h⁻¹), columns 0.5 m in 20 cells,
initial ψ = −0.5 m, free drainage. Test file
`crates/coupling/tests/surface_runoff.rs`.

1. **Flat field, heavy rain.** 2 × 2 cells, walls, flat bed, rain
   50 mm h⁻¹ for 3 h, Δt_c = 60 s. On a flat field the surface water only
   stores what the soil refuses, so the pond depth must equal the
   cumulative runoff of a standalone column under the same supply and
   steps (time to ponding included). Tolerance 10⁻¹² m.
2. **Light rain on a sloping soil plane.** L = 100 m, S = 0.01,
   n = 0.03, Δx = 1 m, open outlet, rain 5 mm h⁻¹ (below K_s) for 3 h.
   No water may reach the surface or the outlet: outflow exactly 0, all
   rain in the soil.
3. **Run-on and infiltration-excess on a plane.** Same plane, upper half
   (x < 50 m) impervious, lower half soil, rain 50 mm h⁻¹ for 12 h,
   Δt_c = 10 s. At steady state each soil column is saturated with unit
   gradient and takes exactly K_s, so continuity gives the outlet
   discharge q = R L − K_s L/2 = 1.2003 × 10⁻³ m² s⁻¹ (first written as
   1.2017 × 10⁻³, an arithmetic slip corrected before the run). Tolerance: outflow
   averaged over the last 10 min within 0.5 %; volume ledger closed to
   10⁻¹⁰ relative to the rain volume. Coupling-step convergence: outlet
   hydrographs (1 min means) with Δt_c = 20 s and 5 s differ by ≤ 2 % L1.

| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| Flat field, heavy rain | standalone column | 10⁻¹² m | pass (5.4 × 10⁻¹⁶ m; ponding after 9 min, 9.3 cm pond at 3 h) |
| Light rain on a soil plane | no runoff | outflow 0 exactly | pass (0; 1.5 m³ rain all in the soil) |
| Run-on plane, steady outflow | continuity: R L − K_s L/2 | 0.5 % | pass (0.000 %; steady from about 2 h) |
| Run-on plane, ledger | exact | 10⁻¹⁰ relative | pass (3.3 × 10⁻¹³) |
| Run-on plane, Δt_c 20 s vs 5 s | self | ≤ 2 % L1 | pass (0.003 %) |

## Known limitations
- The ponded depth does not push water into the soil (surface held at
  ψ = 0, not ψ = h); for ponds of a few cm over a metre of soil this
  understates infiltration by a few per cent. A ponded-head soil boundary
  is planned in the soil-water model.
- First-order splitting in Δt_c.
- No lateral subsurface flow, groundwater or return flow (saturation
  excess from a rising water table); no surface evaporation, depression
  storage below the grid scale, or vegetation interception.
- Soil heat and freezing are not coupled here (frozen ground blocks
  infiltration in reality).
