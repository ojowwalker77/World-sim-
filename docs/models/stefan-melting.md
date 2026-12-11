# Model card: melting and freezing (Stefan problem) with real water

## Summary
Heat conduction coupled to solid–liquid phase equilibrium through the
enthalpy, for a pure substance at fixed pressure, in 1-D
(`worldsim_coupling::phase_change`). Uses the engine's real equations of
state for water: IAPWS-06 (ice Ih) and IAPWS-95 (liquid), with the melting
point from equal Gibbs energies. First case: ice at −10 °C melted from
below by a plate at +4 °C.

## Governing equations
Mass coordinate m = ∫₀ˣ ρ dx' (kg m⁻²), from a fixed wall. Isobaric energy
balance per unit mass, kinetic energy and viscous heating neglected:

```
∂h/∂t |_m = −∂q/∂m,     q = −k ∂T/∂x = −ρk ∂T/∂m
front m = M(t):   T = T_m,   [h_l(T_m) − h_s(T_m)] dM/dt = q_l − q_s
```

Why the mass coordinate: in 1-D the only motion is the uniform expansion
or contraction of the material (ice shrinks 8.3 % on melting). A material
element keeps its m, so there is no advection term, and with K = ρk as
"conductivity" and c_p as "capacity" these are exactly the classical Stefan
equations. Derivation: Eulerian energy balance ρ Dh/Dt = −∂q/∂x (isobaric),
with D/Dt = ∂/∂t at fixed m and ∂/∂x = ρ ∂/∂m. (In Eulerian coordinates
the density change needs an advection term; Alexiades & Solomon 1993,
§2.3.) Hence the two-phase Neumann solution is exact here:
M(t) = 2λ√(D_l t), D = ρk/c_p, λ from the Stefan condition
(`analytic::NeumannMelting`; Carslaw & Jaeger 1959, ch. XI).

| Symbol | Meaning | SI unit |
| --- | --- | --- |
| m, M | mass coordinate, melt front | kg m⁻² |
| h | specific enthalpy (IAPWS reference: liquid triple point) | J kg⁻¹ |
| q | heat flux | W m⁻² |
| T_m | melting temperature at p | K |
| f | liquid mass fraction | 1 |

## Sources
- W. Wagner, A. Pruß, *J. Phys. Chem. Ref. Data* 31 (2002) 387 (IAPWS-95)
  and R. Feistel, W. Wagner, *J. Phys. Chem. Ref. Data* 35 (2006) 1021
  (IAPWS-06), as implemented in `worldsim-thermo` (model cards
  `iapws95-water.md`, `ice-ih.md`, `water-phases.md`).
- H. S. Carslaw, J. C. Jaeger, *Conduction of Heat in Solids*, 2nd ed.,
  Oxford (1959), ch. XI (Neumann's solution).
- V. Alexiades, A. D. Solomon, *Mathematical Modeling of Melting and
  Freezing Processes*, Hemisphere (1993), ch. 2 and 4.
- V. R. Voller, M. Cross, "Accurate solutions of moving boundary problems
  using the enthalpy method", *Int. J. Heat Mass Transfer* 24 (1981)
  545–556.
- Ice conductivity: E. Carnahan, N. S. Wolfenbarger, J. S. Jordan,
  M. A. Hesse, arXiv:2011.12502, Supporting Information eq. 1d,
  k = 612/T W m⁻¹ K⁻¹, fitted 30–273 K to the data set of Wolfenbarger et
  al., *Data in Brief* 36 (2021) 107079, doi:10.1016/j.dib.2021.107079
  (deviations mostly within 10 %). Read 2026-12-11.
- Liquid conductivity: IAPWS R15-11 (M. L. Huber et al., *J. Phys. Chem.
  Ref. Data* 41 (2012) 033102) evaluated by CoolProp 8.1.0 at the
  101 325 Pa melting point: 0.555 656 W m⁻¹ K⁻¹. CoolProp's R15-11
  reproduces the release's check values (298.15 K, 998 kg m⁻³:
  0.607 712 868; 298.15 K, 1200 kg m⁻³: 0.799 038 144; 873.15 K,
  ρ → 0: 0.079 103 466 W m⁻¹ K⁻¹) to 9 digits.

## Parameters
Values the engine computes at 101 325 Pa (printed by the tests):

| Symbol | Meaning | Value | Unit | Source |
| --- | --- | --- | --- | --- |
| T_m | melting temperature | 273.152 519 | K | IAPWS-06 + IAPWS-95 |
| L | enthalpy of fusion | 333 426.5 | J kg⁻¹ | same |
| ρ_s, ρ_l | at T_m | 916.721, 999.843 | kg m⁻³ | same |
| c_s, c_l | at T_m | 2096.7, 4219.4 | J kg⁻¹ K⁻¹ | same |
| k_s | at T_m | 2.2405 | W m⁻¹ K⁻¹ | 612/T |
| k_l | at T_m, held constant | 0.555 656 | W m⁻¹ K⁻¹ | R15-11 |

## Validity range
- 1-D, fixed pressure, conduction only. For water melted from below this
  is the physics only while the melt is stably stratified, i.e. the wall is
  at or below the density maximum (≈ 4 °C at 1 atm). The test checks with
  IAPWS-95 that ρ_l rises monotonically from T_m to the wall temperature.
  Above it the melt convects and a coupled fluid model is required.
- `IceWater` is limited to 101 325 Pa until liquid conductivity (R15-11)
  lands in `worldsim-thermo`; liquid k is held at its T_m value (R15-11
  rises 1.4 % from 0 to 4 °C).
- Pure substance (no salt: sea ice needs TEOS-10 and a mushy-layer model).
- No supercooling or nucleation kinetics: phase is set by equilibrium.

## Conserved quantities
Energy: Σ μᵢhᵢ changes by exactly the wall heat each step (forward Euler
with face fluxes shared by neighbours). Checked to 1e-12 of the inventory
(the inventory is ~7e8 J m⁻² from the IAPWS reference, so this is
~1e-4 J m⁻², far below the ~5e6 J m⁻² that flows in). Mass: cells keep their mass exactly.

## Numerical method
Enthalpy method on cells of fixed mass: state (T, f) from h by Newton
inversion of the equation of state; face fluxes with half-cell resistances
½μ[f/(ρ_l k_l) + (1−f)/(ρ_s k_s)] in series; forward Euler, stable for
Δt ≤ min μc_p/ΣG (Gershgorin), run at 0.9 of the limit. Front position is
the liquid mass Σμᵢfᵢ, an integral, so it has no staircase artefact;
cell temperatures near the front have the usual O(Δm) enthalpy-method
error.

## Verification
Pre-registered tolerances (set before the runs; see the note below).

| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| Melt layer stably stratified, T_m → 277.15 K | IAPWS-95 density | monotone increasing | pass |
| Ice −10 °C, wall +4 °C, 1 h → 6 h, linearised IAPWS properties, 4 grids (2 → 0.25 kg m⁻²) | Neumann solution in mass coordinates, M(6 h) = 12.322 kg m⁻² (λ = 0.11553) | front order 1 ± 0.3; finest grid front < 0.5 %, temperature < 0.01 K | pass (front errors 0.270, 0.139, 0.078, 0.037 kg m⁻²; 0.30 % at finest) |
| Energy, every grid | exact conservation | 1e-12 of inventory | pass |
| Full IAPWS properties (T-dependent ice c_p, k, ρ; liquid c_p, ρ) vs linearised, same grid | linearised result | 2 % | pass (−0.04 %) |
| Column thickness shrinks on melting | ρ_l > ρ_s | qualitative | pass |
| Melting point, enthalpy of fusion, densities at 101 325 Pa | IAPWS-06 check values (T_m 273.152 519 K, ρ_ice 916.72) | 1e-5 K, 0.05 kg m⁻³ | pass |

Note on the full-IAPWS comparison: it was first written against the exact
Neumann value on the coarse grid and failed at 2.15 %, because that grid's
own discretisation error is 2.2 % (measured by the convergence test). The
comparison was corrected to isolate the property effect (same grid,
linearised vs full properties); the 2 % tolerance was not changed.

## Known limitations
- Explicit time stepping: Δt ∝ Δm²; an implicit enthalpy solver (Newton on
  h) is the follow-up for fine grids and long runs.
- 1-D only; multi-dimensional phase change will couple to the FEM solids
  and the Boussinesq fluid (melt convection above 4 °C).
- Liquid conductivity constant until `worldsim_thermo::transport` (IAPWS
  R15-11) lands; ice conductivity from an empirical fit (~10 %).
