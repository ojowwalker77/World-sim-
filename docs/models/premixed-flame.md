# Model card: freely propagating laminar premixed flame

## Summary
Steady, one-dimensional, adiabatic premixed flame propagating into a fresh
gas mixture at constant pressure (`worldsim_coupling::flame::FreeFlame`).
It couples three domains: detailed gas-phase kinetics and NASA-7
thermochemistry (`worldsim-chemistry`), mixture-averaged molecular
transport (`worldsim_chemistry::transport`) and low-Mach-number flow with
an ideal-gas equation of state. Its eigenvalue, the laminar burning
velocity S_L, is the basic number of premixed combustion: flame speeds,
flammability, flashback, and the input of every flamelet model.

## Governing equations
In the frame of the flame, steady, constant pressure p (PREMIX eqs. 1–4,
the same model as Cantera's `FreeFlame`):

```
ṁ = ρ u = const                                                  (continuity)
ṁ dY_k/dx + d j_k/dx − W_k ω̇_k = 0                               (species k)
ṁ c_p dT/dx − d/dx(λ dT/dx) + Σ_k j_k c_p,k dT/dx + Σ_k h_k W_k ω̇_k = 0   (energy)
ρ = p W̄ / (R T)                                                  (ideal gas)
j_k = −ρ (W_k/W̄) D_km dX_k/dx + Y_k Σ_i ρ (W_i/W̄) D_im dX_i/dx  (mixture-averaged,
                                                                  zero net mass flux)
```

ṁ mass flux (kg m⁻² s⁻¹), Y_k mass fraction, X_k mole fraction, W_k molar
mass (kg mol⁻¹), W̄ mean molar mass, ω̇_k molar production rate
(mol m⁻³ s⁻¹), h_k and c_p,k specific enthalpy (J kg⁻¹) and heat capacity
(J kg⁻¹ K⁻¹), λ conductivity (W m⁻¹ K⁻¹), D_km mixture-averaged diffusion
coefficient (m² s⁻¹), R the molar gas constant (CODATA 2022).

Boundary conditions: fresh mixture (T_u, Y_u) at x = 0 (ṁY_k + j_k =
ṁY_k,u, T = T_u), zero gradients at x = L. The mass flux is an eigenvalue,
fixed by pinning T = T_fix at one interior point (T_fix = T_u + 0.25
(T_ad − T_u)); then S_L = ṁ/ρ_u.

## Sources
- R. J. Kee, J. F. Grcar, M. D. Smooke, J. A. Miller, *A Fortran Program
  for Modeling Steady Laminar One-Dimensional Premixed Flames*, Sandia
  National Laboratories report SAND85-8240, December 1985 (NIST FireDOC
  record https://firedoc.nist.gov/article/6ncyXYQBWEcjUZEY8OLq, read
  2026-12-11). The PREMIX model; the report itself was not read here.
- Cantera 3.2.0, `src/oneD/Flow1D.cpp` and `include/cantera/oneD/Flow1D.h`
  (https://github.com/Cantera/cantera/tree/v3.2.0, read 2026-12-11): the
  same equations, upwind `dYdz` divided by the upstream interval, the
  fixed-temperature point, and the ratio/slope/curve refinement criteria.
- Mechanism, thermo and transport data: GRI-Mech 3.0 as vendored in
  `crates/chemistry/data` (see `gas-transport.md`, `gas-kinetics.md`).
- Oracle: Cantera 3.2.0 `FreeFlame`, `tools/oracles/flame_cantera.py`,
  fixture `crates/coupling/tests/data/flame_cantera.txt`.

## Parameters
None of its own. Every property comes from the mechanism, thermo and
transport data. The numerical controls (refinement criteria, tolerances
Newton rtol 1e-9 / atol 1e-12, T_fix) do not
change the converged continuum solution.

## Validity range
Laminar, adiabatic, unstretched, planar flames at constant pressure
(low Mach number: pressure variation through the flame ~ρ_u S_L² is
neglected). Mixture-averaged transport: no thermal diffusion (Soret), no
multicomponent diffusion; radiation neglected. Limited by the mechanism's
validity (GRI-Mech 3.0: natural gas and hydrogen, 1–10 atm, 1000–2500 K
ignition data).

## Conserved quantities
- Elements: the convective term is written in finite-volume form,
  ṁ(Y_k,j − Y_k,j−1)/Δ_c with Δ_c = (x_j+1 − x_j−1)/2, so with the
  diffusive fluxes at the same faces the species fluxes telescope and
  reactions conserve atoms: the element fluxes are constant through the
  flame to round-off on any grid.
- Enthalpy: the energy equation is in PREMIX's non-conservative
  (temperature) form, so the total enthalpy flux ṁh + Σ j_k h_k − λ dT/dx
  is constant only to the truncation error of first-order upwinding.

## Numerical method
Non-uniform grid; first-order upwind convection, centred diffusion with
midpoint properties. Damped Newton on all unknowns (ṁ, T, Y_k per point)
with a block-tridiagonal Jacobian built by finite differences (every third
point perturbed at once) and solved by block Thomas elimination with LU
blocks; when Newton fails, backward-Euler pseudo-time steps (Smooke's
hybrid method) until Newton converges. Adaptive refinement adds midpoints
where the change of any variable across an interval exceeds `slope` times
its range, or the change of its slope exceeds `curve` times the slope
range, or neighbouring intervals differ by more than `ratio`. First order
in the grid spacing.

Difference from PREMIX/Cantera: they divide the upwind difference by the
upstream interval; we divide by Δ_c (finite volume). Both are first-order
consistent and converge to the same solution, so on equal criteria the
two codes differ by an amount that shrinks with refinement.

## Verification
Case: stoichiometric H₂/air (H₂ : O₂ : N₂ = 2 : 1 : 3.76), 300 K,
101 325 Pa, 0.03 m domain, GRI-Mech 3.0 restricted to H/O/N/Ar
(19 species, 70 reactions). Tolerances pre-registered before the final
comparison.

| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| HP adiabatic temperature | Cantera `equilibrate('HP')`, 2381.22 K | 1e-4 relative | pass (1e-15) |
| S_L, criteria (3, 0.06, 0.12) | Cantera 2.3392 m/s | 2 % | pass (+1.20 %, 115 points) |
| S_L, criteria (2, 0.02, 0.04) | Cantera 2.3321 m/s | 1 % | pass (+0.45 %, 315 points) |
| S_L, criteria (2, 0.01, 0.02) (ignored test) | Cantera 2.3304 m/s | 0.5 %, gap shrinking with each level | pass (+0.28 %, 593 points; gaps 1.20 → 0.45 → 0.28 %) |
| Element fluxes through the flame | constant | 1e-10 relative | pass (4e-14) |
| Enthalpy flux through the flame | constant | < `slope` × ṁ(h(T_ad) − h(T_u)) (upwind truncation bound); shrinking with refinement | pass (8.6e-3, 3.0e-3, 1.6e-3 at slope 0.06, 0.02, 0.01) |
| Outlet temperature | T_ad | between 0.99 T_ad and T_ad | pass |

## Known limitations
- No Soret effect or multicomponent diffusion (both matter for H₂ at the
  percent level of S_L); no radiation.
- Dense finite-difference Jacobian blocks: cost grows as K³ per point,
  fine for H₂ (19 species), slow for full GRI (53).
- The energy equation is non-conservative (as in PREMIX), so total
  enthalpy is conserved only to truncation error.
- Freely propagating flames only: no burner-stabilised, counterflow or
  stretched flames yet.
