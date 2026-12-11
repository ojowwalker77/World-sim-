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

Seawater (S = Absolute Salinity as kg/kg, t in °C, P in MPa):
- λ_sw = λ_w(T, p) + Δλ, Δλ = a·(1000 S)^{1+b} W m⁻¹ K⁻¹,
  a = a₁ exp(a₂ t), b = b₁ exp(b₂ t), a_n = a_n⁽¹⁾ + a_n⁽²⁾P,
  b_n = b_n⁽¹⁾ + b_n⁽²⁾P (IAPWS G10-15).
- μ_sw = μ_w(T, p)·(1 + A S + B S²), A = 1.540 913 604 + 1.998 111 720 8e-2 t
  − 9.520 386 586 4e-5 t², B = 7.973 931 822 3 − 7.561 456 888 1e-2 t
  + 4.723 701 107 4e-4 t² (Sharqawy et al. 2010, eq. 22).
- λ_w, μ_w from R15-11/R12-08 at the pure-water density ρ_w(T, p): IAPWS-95
  in the checked functions, IAPWS-09 in the fast `_si` ocean kernels (as
  G10-15 sec. 7 prescribes; λ̄₂ = 0 there).

## Sources
- IAPWS R12-08 (2008); M. L. Huber et al., J. Phys. Chem. Ref. Data 38, 101
  (2009), doi:10.1063/1.3088050.
- IAPWS R15-11 (2011); M. L. Huber et al., J. Phys. Chem. Ref. Data 41,
  033102 (2012), doi:10.1063/1.4738955.
- IAPWS G10-15, Guideline on the Thermal Conductivity of Seawater (2015)
  (coefficients and Table 2 read from the guideline PDF).
- M. H. Sharqawy, J. H. Lienhard V, S. M. Zubair, Desalin. Water Treat. 16,
  354 (2010), eq. 22 (coefficients as in the OpenPNM implementation; the
  °C reading of t is confirmed by agreement with CoolProp's MITSW fluid).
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
273.16 K. Seawater conductivity: 273.15–523.15 K, p ≤ 140 MPa,
S ≤ 0.17 kg/kg, liquid (G10-15; standard uncertainty 0.44 %). Seawater
viscosity: 273.15–453.15 K, S ≤ 150 g/kg, p ≤ 100 MPa; the salinity ratio
was fitted at 0.1 MPa (±1.5 %), so at depth only μ_w carries the pressure
dependence.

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
| Seawater λ_w, λ, Δλ, 9 states | IAPWS G10-15 Table 2 | ½ unit of the 9th decimal | pass |
| Seawater μ, 0–80 °C, 0–150 g/kg, 0.1 MPa | Sharqawy et al. 2010 eq. 22 (own μ_w fit) | 0.5 % | pass (0.11 %) |
| Ocean `_si` kernels (IAPWS-09 ρ_w) vs checked (IAPWS-95 ρ_w) | self | 1e-6 | pass (1.5e-7) |

## Known limitations
- Ice Ih conductivity is a one-parameter fit with ~10 % scatter in the
  underlying data; no pressure or grain-size dependence.
- Seawater viscosity's salinity ratio has no pressure dependence.
- No transport properties of humid air yet.
