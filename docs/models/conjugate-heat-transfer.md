# Model card: conjugate heat transfer between two bodies

## Summary
Couples two heat-conducting bodies, each advanced by its own solver,
through a shared interface with exact energy conservation
(`worldsim_coupling::interface`, `worldsim_coupling::conduction`). First
case: the base of a glacier (ice Ih) resting on quartz bedrock.

## Governing equations
In each body ρc_p ∂T/∂t = ∂/∂x (k ∂T/∂x). At a perfect-contact interface Γ:
T_a = T_b and k_a ∂T_a/∂n = k_b ∂T_b/∂n (Carslaw & Jaeger 1959, §1.9).

Exact reference: two semi-infinite bodies at T_L and T_R brought into
contact meet at T_c = (e_L T_L + e_R T_R)/(e_L + e_R), e = √(kρc_p); then
T = T_c + (T_side − T_c) erf(|x|/2√(κ_side t)), and the heat that crosses Γ
by time t is (T_L − T_c) · 2e_L √(t/π) (Carslaw & Jaeger 1959, ch. II).

| Symbol | Meaning | SI unit |
| --- | --- | --- |
| T | temperature | K |
| k | thermal conductivity | W m⁻¹ K⁻¹ |
| ρ, c_p | density, specific isobaric heat capacity | kg m⁻³, J kg⁻¹ K⁻¹ |
| κ = k/ρc_p | thermal diffusivity | m² s⁻¹ |
| e = √(kρc_p) | thermal effusivity | J m⁻² K⁻¹ s⁻½ |

## Sources
- H. S. Carslaw, J. C. Jaeger, *Conduction of Heat in Solids*, 2nd ed.,
  Oxford (1959).
- M. B. Giles, "Stability analysis of numerical interface boundary
  conditions for parabolic equations", Oxford NA report 95/12 (1997),
  <https://people.maths.ox.ac.uk/~gilesm/files/NA-95-12.pdf>, read
  2026-12-11.
- B. M. Irons, R. C. Tuck, *Int. J. Numer. Meth. Eng.* 1 (1969) 275–277;
  U. Küttler, W. A. Wall, *Comput. Mech.* 43 (2008) 61–72,
  doi:10.1007/s00466-008-0255-5 (Aitken relaxation).

## Parameters
| Symbol | Meaning | Value | Unit | Uncertainty | Source |
| --- | --- | --- | --- | --- | --- |
| ρ (quartz) | density | 2644.67 | kg m⁻³ | 0.05 % | Ogi et al. 2006 (`worldsim_solids::materials`) |
| k (quartz ∥c) | conductivity near room T | 10.19 | W m⁻¹ K⁻¹ | n/a | Birch & Clark 1940 via Robertson 1988 (same) |
| c_p (quartz) | 44.589 J K⁻¹ mol⁻¹ / 60.084 g mol⁻¹ at 298.15 K | 742.1 | J kg⁻¹ K⁻¹ | n/a | NIST-JANAF table O-037 (rev. June 1967), <https://janaf.nist.gov/tables/O-037.txt>, read 2026-12-11 |
| ρ, c_p (ice) | at 260 K, 101 325 Pa | 917.9, 2.05e3 | kg m⁻³, J kg⁻¹ K⁻¹ | IAPWS-06 | `worldsim_thermo::ice` |
| k (ice) | 612/T | 2.354 at 260 K | W m⁻¹ K⁻¹ | ~10 % | Carnahan et al., arXiv:2011.12502, SI eq. 1d |

Properties are held at the values above (constant-property model, as the
exact solution requires). The quartz values are for room temperature and
are used at −5 °C without a temperature correction; this sets the realism
of the case, not the verification, which compares like with like.

## Validity range
Conduction only (solids, or fluids that do not move). Perfect thermal
contact (no contact resistance). Constant properties per body. 1-D slabs.

## Conserved quantities
Energy, exactly per step for every coupling scheme: each slab's θ-method
reports the heat through each boundary from the same θ-weighted flux it
used, and the partitioned schemes hand the Dirichlet body's interface heat
to the Neumann body as one number. Checked to 1e-14 relative.

## Numerical method
- Cell-centred finite volumes; face conductance = half-cell resistances in
  series; θ-method in time (Crank–Nicolson or backward Euler), Thomas
  tridiagonal solver.
- Monolithic: both bodies in one tridiagonal system.
- Staggered Dirichlet–Neumann: the Dirichlet body gets the interface
  temperature implied by the Neumann body at the previous step, computes
  its interface heat; the Neumann body receives that heat. First order in
  Δt in the coupling. Stability (Giles §4.3, both sides implicit, d =
  κΔt/Δx² ≫ 1): stable iff r = C_D Δx_D/(C_N Δx_N) < √(d_N/d_D). Rule:
  give the temperature to the body with the smaller interface heat
  capacity.
- Iterated Dirichlet–Neumann: secant (Aitken) iterations on the interface
  temperature until |ΔT_Γ| < tolerance; converged it equals the monolithic
  solution and is stable for either assignment.

## Verification
| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| Ice on quartz, monolithic CN, Δx and Δt refined together | exact two-body solution, from 1 h to 1 day | order 2 ± 0.15; error < 2 mK on 480 cells | pass |
| Heat through Γ, 1 h → 1 day | (T_L − T_c) 2e_L √(t/π) | 0.1 % | pass |
| Interface temperature | T_c (constant in time) | 1 mK | pass |
| Iterated DN, either assignment | monolithic | < 1e-8 K, ≤ 3 passes per step | pass |
| Energy, every stable scheme, 500 steps | exact conservation | 1e-14 relative | pass |
| Staggered DN coupling error | monolithic, fixed grid | order 1 ± 0.15 in Δt | pass |
| Staggered DN stability | Giles §4.3 criterion | ice as Dirichlet body stable; quartz as Dirichlet body unstable with growth per step within 3 % of r√(d_D/d_N) = 2.2 | pass |
| Steady wall, conduction kernel | linear profile, q = kΔT/L | 1e-9 | pass |

## Known limitations
- 1-D slabs only; the 2-D/3-D interfaces with the FEM solids and the
  Boussinesq fluid solver are the next coupling cases.
- No contact resistance, no radiation across gaps.
- Constant properties per body.
