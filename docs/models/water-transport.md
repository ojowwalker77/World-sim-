# Model card: water and ice transport properties

## Summary
Viscosity (IAPWS R12-08) and thermal conductivity (IAPWS R15-11) of fluid
water as functions of (T, ρ), with their critical enhancements, and the
thermal conductivity of ice Ih. Crate `worldsim-thermo`, module
`transport`. Used by flow solvers (Navier–Stokes viscosity, Fourier
conduction) and by the coupling crate (Stefan melting).

## Governing equations
T̄ = T/T_c, ρ̄ = ρ/ρ_c, T_c = 647.096 K, ρ_c = 322 kg/m³, p_c = 22.064 MPa.

Viscosity, μ* = 1 µPa s: μ/μ* = μ̄₀(T̄) μ̄₁(T̄, ρ̄) μ̄₂(T̄, ρ̄),
μ̄₀ = 100√T̄ / Σ_{i=0}^{3} H_i T̄^{−i},
μ̄₁ = exp[ρ̄ Σ H_ij (1/T̄ − 1)^i (ρ̄ − 1)^j] (21 terms),
μ̄₂ = exp(x_μ Y(ξ)), with Y from R12-08 eqs. 15–19.

Thermal conductivity, λ* = 1 mW/(m K): λ/λ* = λ̄₀(T̄) λ̄₁(T̄, ρ̄) + λ̄₂,
λ̄₀ = √T̄ / Σ_{k=0}^{4} L_k T̄^{−k},
λ̄₁ = exp[ρ̄ Σ L_ij (1/T̄ − 1)^i (ρ̄ − 1)^j] (28 terms),
λ̄₂ = Λ ρ̄ c̄_p T̄ / μ̄ · Z(y), c̄_p = c_p/R, y = q̄_D ξ,
Z = 2/(πy) [(1 − κ⁻¹) arctan y + κ⁻¹ y − (1 − exp(−1/(y⁻¹ + y²/(3ρ̄²))))],
κ = c_p/c_v; Z = 0 for y < 1.2e-7.

Correlation length: ξ = ξ₀(Δχ̄/Γ₀)^{ν/γ},
Δχ̄ = ρ̄[ζ̄(T̄, ρ̄) − ζ̄(T̄_R, ρ̄) T̄_R/T̄], ζ̄ = (p_c/ρ_c)(∂ρ/∂p)_T, from IAPWS-95.

Ice Ih: k(T) = 612/T W m⁻¹ K⁻¹ (T in K).

## Sources
- IAPWS R12-08 (2008); M. L. Huber et al., J. Phys. Chem. Ref. Data 38, 101
  (2009), doi:10.1063/1.3088050.
- IAPWS R15-11 (2011); M. L. Huber et al., J. Phys. Chem. Ref. Data 41,
  033102 (2012), doi:10.1063/1.4738955.
- E. Carnahan, N. S. Wolfenbarger, J. S. Jordan, M. A. Hesse, Earth Planet.
  Sci. Lett. 563, 116886 (2021), doi:10.1016/j.epsl.2021.116886 (arXiv
  2011.12502); data compiled in N. S. Wolfenbarger et al., Data in Brief 36,
  107079 (2021), doi:10.1016/j.dib.2021.107079.

**Provenance (2026-12-11).** iapws.org is blocked from the build sandbox.
The coefficients were taken from the `iapws` 1.5.5 Python package and
verified by reproducing every check value of R12-08 Tables 4 and 5 and
R15-11 Tables 4 and 5 (as printed in Huber et al. 2009 and as copied in
the `iapws` test suite). The validity range was read from Huber et al.
(2009), Sec. 4.2, via a fetched copy of the paper.

## Parameters
| Symbol | Meaning | Value | Unit | Uncertainty | Source |
| --- | --- | --- | --- | --- | --- |
| H_i, H_ij | viscosity coefficients | tables | – | – | R12-08 Tables 1–2 |
| L_k, L_ij | conductivity coefficients | tables | – | – | R15-11 Tables 1–2 |
| x_μ | viscosity critical exponent | 0.068 | – | – | R12-08 |
| q_C⁻¹, q_D⁻¹ | viscosity cutoffs | 1.9, 1.1 | nm | – | R12-08 |
| q̄_D⁻¹ | conductivity cutoff | 0.40 | nm | – | R15-11 |
| ν, γ, ξ₀, Γ₀, T̄_R | critical-region constants | 0.630, 1.239, 0.13 nm, 0.06, 1.5 | – | – | both |
| Λ | conductivity amplitude | 177.8514 | – | – | R15-11 |
| R | gas constant in c̄_p | 0.46151805 | kJ kg⁻¹ K⁻¹ | – | R15-11 |
| 612 | ice Ih k·T | 612 | W m⁻¹ | ~10 % (data scatter) | Carnahan et al. 2021 |

## Validity range
Checked functions (`water_viscosity`, `water_thermal_conductivity`) accept
fluid states inside the R12-08 range (Huber et al. 2009 eq. 39):
0 < p ≤ p_t with 273.16 K ≤ T ≤ 1173.15 K; p_t ≤ p ≤ 300 MPa with
T_m(p) ≤ T ≤ 1173.15 K; ≤ 350 MPa to 873.15 K; ≤ 500 MPa to 433.15 K;
≤ 1000 MPa to 373.15 K (T_m from R14-08). The same range is applied to
conductivity. Expanded uncertainties (k = 2) of the viscosity: 1 % in the
liquid to 573 K and 100 MPa, 2 % near the critical point, up to 3–7 % at
the highest pressures. The `_si` kernels do not check. Ice Ih: 30 K to
273.16 K.

## Conserved quantities
None (constitutive properties).

## Numerical method
Closed-form evaluation; the critical terms call IAPWS-95 at (T, ρ) and
(1.5 T_c, ρ).

## Verification
| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| μ, 11 states, μ̄₂ = 1 | R12-08 Table 4 | ½ unit of the printed 6th decimal (µPa s) | pass |
| μ at 647.35 K, 6 densities, with μ̄₂ | R12-08 Table 5 | same | pass |
| λ, 4 states, λ̄₂ = 0 | R15-11 Table 4 | ½ unit of the last printed decimal | pass |
| λ at 647.35 K, 8 densities, with λ̄₂ | R15-11 Table 5 | same | pass |
| μ̄₂ − 1 < 0.0051 % away from the critical region | R12-08 statement | 5.1e-5 | pass |
| Ambient liquid μ, λ | handbook values | 1e-6 Pa s, 1e-3 W/(m K) | pass |

## Known limitations
- Ice Ih conductivity is a one-parameter fit with ~10 % scatter in the
  underlying data; no pressure or grain-size dependence.
- No transport properties of seawater or humid air yet.
