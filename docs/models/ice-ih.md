# Model card: ice Ih (IAPWS-06 Gibbs function)

## Summary
Equilibrium thermodynamic properties of ordinary hexagonal ice from the
IAPWS-06 equation of state. Crate `worldsim-thermo`, `ice::ice_ih`. Used for
frozen lakes, sea ice, snow and glaciers, and for every phase decision
between ice and water (`phase` module, `docs/models/water-phases.md`).

## Governing equations
Specific Gibbs energy, τ = T/T_t, π = p/p_t, π₀ = p₀/p_t:

g(T, p) = g₀(p) − s₀T_tτ + T_t Re Σ_{k=1,2} r_k[(t_k − τ)ln(t_k − τ) + (t_k + τ)ln(t_k + τ) − 2t_k ln t_k − τ²/t_k],

g₀(p) = Σ_{k=0}^{4} g₀ₖ(π − π₀)ᵏ, r₂(p) = Σ_{k=0}^{2} r₂ₖ(π − π₀)ᵏ, r₁ constant;
t₁, t₂, r₁, r₂ₖ are complex. Logarithms use the principal branch; Im(t_k) > 0
keeps every argument off the branch cut for real τ ≥ 0.

| Property | Relation | SI unit |
| --- | --- | --- |
| v, ρ | g_p, 1/g_p | m³ kg⁻¹, kg m⁻³ |
| s | −g_T | J kg⁻¹ K⁻¹ |
| h, u, f | g − Tg_T, g − Tg_T − pg_p, g − pg_p | J kg⁻¹ |
| c_p | −Tg_TT | J kg⁻¹ K⁻¹ |
| α, κ_T, κ_s | g_Tp/g_p, −g_pp/g_p, (g_Tp² − g_TTg_pp)/(g_pg_TT) | K⁻¹, Pa⁻¹, Pa⁻¹ |
| β | −g_Tp/g_pp | Pa K⁻¹ |
| bulk sound speed | 1/√(ρκ_s) | m s⁻¹ |

All derivatives are closed form.

## Sources
- IAPWS R10-06(2009), *Revised Release on the Equation of State 2006 for H₂O
  Ice Ih*, https://www.iapws.org/relguide/Ice-2009.html.
- R. Feistel, W. Wagner, *J. Phys. Chem. Ref. Data* 35, 1021 (2006),
  doi:10.1063/1.2183324.

**Coefficient provenance (2026-12-11).** iapws.org is blocked from the build
sandbox. The coefficients were read from two independent implementations,
the `iapws` Python package 1.5.5 and the TEOS-10 GSW C library (gsw 3.6.23,
`gsw_internal_const.h`). They agree digit for digit (GSW prints g₀₃, g₀₄
with extra digits; same values). The implementation then reproduces the
release's Table 6 to its last printed digit at all three points.

## Parameters
| Symbol | Meaning | Value | Unit | Uncertainty | Source |
| --- | --- | --- | --- | --- | --- |
| T_t | triple-point temperature | 273.16 | K | exact (ITS-90) | R10-06 |
| p_t | triple-point pressure | 611.657 | Pa | experimental | R10-06 |
| p₀ | normal pressure | 101 325 | Pa | defined | R10-06 |
| s₀ | entropy constant, IAPWS-95 consistent | −3327.337 564 921 68 | J kg⁻¹ K⁻¹ | fixed | R10-06 Table 2 |
| g₀₀…g₀₄, t₁, t₂, r₁, r₂₀…r₂₂ | fitted coefficients | see `ice.rs` | J kg⁻¹, 1, J kg⁻¹ K⁻¹ | fitted | R10-06 Table 2 |

s₀ is the value that puts ice on the IAPWS-95 reference state (u = s = 0
for saturated liquid at the triple point), so ice and fluid Gibbs energies
can be compared directly. R10-06 also gives an "absolute" s₀ (189.13 J kg⁻¹
K⁻¹, residual entropy of ice) for third-law work; it is not used here.

## Validity range
0 K < T ≤ 273.16 K and 0 < p ≤ 210 MPa (R10-06). `ice_ih` returns
`OutsideValidity` outside this box. Inside it, states outside the ice Ih
stability field are metastable ice; `phase::stable_phase` decides stability.
Real ice is elastically anisotropic; IAPWS-06 gives only bulk (isotropic)
thermodynamics, so the "bulk sound speed" is not an elastic wave speed.

## Conserved quantities
Equilibrium model. Thermodynamic identities are tested instead: s = −g_T,
v = g_p, c_p = T(∂s/∂T)_p, αv = (∂v/∂T)_p by Richardson-extrapolated
differences.

## Numerical method
Closed-form evaluation with a minimal complex type (principal-branch ln).

## Verification
| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| g, ρ, h, s, c_p, u, f, α, β, κ_T, κ_s at (273.16 K, 611.657 Pa); 9 properties at (273.152519 K, 101 325 Pa) and (100 K, 100 MPa) | R10-06 Table 6 | ±1 in last printed digit (8–12 digits) | pass |
| 100-state grid, 50–273.16 K, 100 Pa–200 MPa, 9 properties | `iapws` 1.5.5 `_Ice` | 10⁻¹¹ rel | pass |
| Derivatives of g vs Richardson differences | identity | 10⁻⁶–10⁻⁸ rel | pass |
| Equal g of ice, liquid, vapour at the triple point | IAPWS-95 consistency | 1 mJ kg⁻¹ | pass |
| Normal melting point 273.152519 K, L_f ≈ 333.4 kJ kg⁻¹ | R10-06, Feistel & Wagner 2006 | 1 µK, 0.1 kJ kg⁻¹ | pass |
| Validity box enforced | R10-06 | — | pass |

## Known limitations
- Ice Ih only. High-pressure ices (II, III, V, VI, VII, …) have IAPWS
  melting curves but no IAPWS property formulation.
- No mechanical (elastic, creep) properties; those belong to a solid
  mechanics model of ice.
- Coefficients checked against two independent implementations and the
  release's table, not yet against the PDF (network policy).
