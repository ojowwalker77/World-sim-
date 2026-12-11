# Model card: IAPWS-95 water (Helmholtz equation of state)

## Summary
Equilibrium thermodynamic properties of ordinary water (liquid, vapour,
supercritical fluid, vapour–liquid saturation) from the IAPWS-95 reference
equation of state. Crate `worldsim-thermo`, `iapws95::WATER`. It is the
property source for every model that heats, boils, condenses, compresses or
expands water (M5 fluids, weather, oceans).

## Governing equations
The specific Helmholtz free energy f(ρ, T) is written in reduced form

f/(RT) = φ(δ, τ) = φ°(δ, τ) + φʳ(δ, τ),  δ = ρ/ρ_c, τ = T_c/T.

- Ideal part: φ° = ln δ + n₁° + n₂°τ + n₃° ln τ + Σᵢ₌₄⁸ nᵢ° ln(1 − e^{−γᵢ°τ}).
- Residual part, 56 terms: 7 polynomial terms nᵢδ^{dᵢ}τ^{tᵢ}; 44 terms
  nᵢδ^{dᵢ}τ^{tᵢ}e^{−δ^{cᵢ}}; 3 Gaussian terms nᵢδ^{dᵢ}τ^{tᵢ}e^{−αᵢ(δ−εᵢ)²−βᵢ(τ−γᵢ)²};
  2 non-analytic terms nᵢΔ^{bᵢ}δψ with θ = (1−τ) + Aᵢ((δ−1)²)^{1/(2βᵢ)},
  Δ = θ² + Bᵢ((δ−1)²)^{aᵢ}, ψ = e^{−Cᵢ(δ−1)²−Dᵢ(τ−1)²}.

Properties (R6-95 Table 3), with φ_δ = ∂φ/∂δ etc.:

| Property | Relation | SI unit |
| --- | --- | --- |
| p | ρRT(1 + δφʳ_δ) | Pa |
| u | RTτ(φ°_τ + φʳ_τ) | J kg⁻¹ |
| h | RT(1 + τ(φ°_τ + φʳ_τ) + δφʳ_δ) | J kg⁻¹ |
| s | R(τ(φ°_τ + φʳ_τ) − φ° − φʳ) | J kg⁻¹ K⁻¹ |
| g | RT(1 + φ° + φʳ + δφʳ_δ) | J kg⁻¹ |
| c_v | −Rτ²(φ°_ττ + φʳ_ττ) | J kg⁻¹ K⁻¹ |
| c_p | c_v + R(1 + δφʳ_δ − δτφʳ_δτ)²/(1 + 2δφʳ_δ + δ²φʳ_δδ) | J kg⁻¹ K⁻¹ |
| w² | RT[(1 + 2δφʳ_δ + δ²φʳ_δδ) − (1 + δφʳ_δ − δτφʳ_δτ)²/(τ²(φ°_ττ + φʳ_ττ))] | m² s⁻² |
| μ_JT | −(δφʳ_δ + δ²φʳ_δδ + δτφʳ_δτ)/{[(1 + δφʳ_δ − δτφʳ_δτ)² − τ²(φ°_ττ + φʳ_ττ)(1 + 2δφʳ_δ + δ²φʳ_δδ)] Rρ} | K Pa⁻¹ |
| κ_T, α_v | 1/(ρ(∂p/∂ρ)_T), (∂p/∂T)_ρ/(ρ(∂p/∂ρ)_T) | Pa⁻¹, K⁻¹ |
| B(T) | lim_{δ→0} φʳ_δ / ρ_c | m³ kg⁻¹ |

Phase equilibrium (Maxwell criterion): at fixed T, find ρ′ > ρ″ with
p(ρ′) = p(ρ″) and g(ρ′) = g(ρ″). Solved by Newton's method in (δ′, δ″) on
J(δ) = δ(1 + δφʳ_δ) and K(δ) = δφʳ_δ + φʳ + ln δ (Akasaka 2008), started
from the IAPWS auxiliary saturation equations. Saturation at given p: Newton
on T with the exact Clausius–Clapeyron slope dp/dT = Δs/Δv.

## Sources
- IAPWS R6-95(2018), *Revised Release on the IAPWS Formulation 1995 for the
  Thermodynamic Properties of Ordinary Water Substance for General and
  Scientific Use*, https://www.iapws.org/relguide/IAPWS95-2018.pdf.
- W. Wagner, A. Pruß, *J. Phys. Chem. Ref. Data* 31, 387 (2002),
  doi:10.1063/1.1461829.
- IAPWS SR1-86(1992) and W. Wagner, A. Pruß, *J. Phys. Chem. Ref. Data* 22,
  783 (1993): auxiliary saturation equations (solver starting values only).
- Y. Akasaka, *J. Thermal Sci. Tech.* 3, 442 (2008): saturation algorithm.
- R. Span, *Multiparameter Equations of State*, Springer (2000), ch. 3.

**How the coefficients were transcribed (2026-12-11).** The sandbox that
wrote this code cannot reach iapws.org. The 56 residual terms, the ideal
part and the auxiliary equations were taken from two independent
open-source transcriptions of the release, CoolProp 8.1.0 (`HEOS::Water`
JSON) and the `iapws` Python package 1.5.5, which agree bit for bit. The
implementation then reproduces every value of the release's verification
Tables 6, 7 and 8 to all nine printed digits, which a transcription error
in any coefficient would break. A follow-up check against the PDF itself
is listed under limitations.

## Parameters
| Symbol | Meaning | Value | Unit | Uncertainty | Source |
| --- | --- | --- | --- | --- | --- |
| T_c | critical temperature (reducing) | 647.096 | K | defined | R6-95(2018) |
| ρ_c | critical density (reducing) | 322 | kg m⁻³ | defined | R6-95(2018) |
| p_c | critical pressure | 22.064 | MPa | defined | R6-95(2018) |
| R | specific gas constant of the fit | 461.518 05 | J kg⁻¹ K⁻¹ | fixed | R6-95(2018) |
| M | molar mass (VSMOW) | 18.015 268 | g mol⁻¹ | fixed | R6-95(2018) |
| T_t | triple-point temperature | 273.16 | K | exact (ITS-90) | R6-95(2018) |
| nᵢ°, γᵢ°, nᵢ, dᵢ, tᵢ, … | 8 + 56 term coefficients | see `iapws95.rs` | 1 | fitted | R6-95(2018) Tables 1–2 |

R is deliberately **not** R_m/M with the CODATA 2022 R_m (8.314 462 618 J
mol⁻¹ K⁻¹, which would give 461.523 1 J kg⁻¹ K⁻¹, 1.1 × 10⁻⁵ higher). The
equation was fitted with R_m = 8.314 371 J mol⁻¹ K⁻¹ and the release says to
use its R with its coefficients; mixing them would break agreement with the
data the fit reproduces. n₁°, n₂° are the 2018 values, which make u′ = s′ = 0
for the saturated liquid at the triple point.

## Validity range
- Validated: the stable fluid region from the melting curve to 1273 K, for
  p ≤ 1000 MPa. The lowest temperature on the melting curve is 251.165 K.
  `region()` returns `Region::Validated`.
- Extrapolated: the release states reasonable behaviour up to 5000 K and
  100 GPa. `region()` returns `Region::Extrapolated`; uncertainty is larger
  and unquantified there.
- Outside: T < 251.165 K, T > 5000 K or p > 100 GPa. `state_tp` returns
  `ThermoError::OutsideValidity`.
- Saturation: 273.16 K ≤ T < T_c (else `NotOnSaturationCurve`).
- `state(T, ρ)` evaluates the bare equation without checks (callers that
  need checks use `state_tp`, `equilibrium` or `region`).
- At exactly (T_c, ρ_c), Δ = 0 and Δ^{b−1} is infinite: c_v, c_p, κ_T
  diverge, as in real water. The engine returns non-finite values there.

## Conserved quantities
This is an equilibrium (time-independent) model, so no quantity is
integrated in time. Its invariants are thermodynamic identities, all tested:
h = u + p/ρ, g = h − Ts, f = u − Ts, the Mayer relation
c_p − c_v = Tα_v²/(ρκ_T), w² = (c_p/c_v)/(ρκ_T), equal p and g in coexisting
phases, the Clausius–Clapeyron equation, and the first law around a closed
cycle (∮T ds = ∮p dv).

## Numerical method
Closed-form derivatives of every term (no numerical differentiation). The
non-analytic term's ∂Δ/∂δ and ∂²Δ/∂δ² are rewritten so they stay finite at
δ = 1 (the release's form divides 0 by 0 there). Density from (T, p):
safeguarded Newton inside a bracket on the correct branch (vapour:
[ρ_ideal/1000, ρ″]; liquid: [ρ′, expanding]; supercritical: [ρ_ideal/1000,
expanding]). Saturation: Newton, converged when the step is below 10⁻¹⁴
relative or both residuals are at the rounding floor (near T_c the problem
is ill-conditioned and steps stall at ~10⁻¹² noise).

## Verification
| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| φ°, φʳ and 11 derivatives at 500 K, 838.025 kg m⁻³ | R6-95(2018) Table 6 | ±1 in 9th digit | pass |
| p, c_v, w, s at 11 single-phase states | R6-95(2018) Table 7 | ±1 in 9th digit | pass |
| p, ρ′, ρ″, h′, h″, s′, s″ at 275, 450, 625 K | R6-95(2018) Table 8 | ±1 in 9th digit | pass |
| u′ = s′ = 0 and p_t = 611.655 Pa at the triple point | R6-95(2018) | 10⁻⁷ J kg⁻¹, 5 × 10⁻⁴ Pa | pass |
| Normal boiling point 373.1243 K at 101 325 Pa | R6-95(2018) | 5 × 10⁻⁵ K | pass |
| 265 single-phase states, 255–1273 K, 100 Pa–1 GPa: p, u, h, s, c_v, c_p, w | CoolProp 8.1.0 | 10⁻¹⁰ rel (measured worst 6 × 10⁻¹³) | pass |
| 16 saturation states, 273.16–647.09 K | CoolProp 8.1.0 | 10⁻⁹ rel; 10⁻⁷ above 646 K | pass |
| Second virial coefficient at 300, 500, 1000 K | CoolProp 8.1.0 | 10⁻⁹ rel | pass |
| ρ(T, p(T, ρ)) round trip on all 265 grid states | identity | 10⁻¹² rel | pass |
| Analytic φ derivatives vs central differences at 6 (δ, τ) incl. near-critical | convergence order 2, Richardson | order 2 ± 0.25; 10⁻⁶ | pass |
| First law around a cycle, Simpson in (T, v) | ∮ du = 0, order 4 | order 4 ± 0.3; 10⁻⁶ of the work | pass |
| (Z − 1)/ρ → B, order 1 in ρ | virial expansion | order 1 ± 0.05 | pass |
| Exact identities (h, g, f, Mayer, w²) | thermodynamics | 10⁻¹⁰–10⁻¹² rel | pass |
| c_p = (∂h/∂T)_p, μ_JT = −(∂h/∂p)_T/c_p on (T, p) states | thermodynamics | 10⁻⁶ rel | pass |
| Clausius–Clapeyron on the saturation curve, 280–640 K | thermodynamics | 10⁻⁷ rel | pass |
| Auxiliary equations vs IAPWS-95 saturation | SR1-86 | p 10⁻⁴, ρ 10⁻³ (5 × 10⁻³ near T_c) | pass |
| Bitwise determinism | repeat run | identical bits | pass |

The CoolProp grid is in `crates/thermo/tests/data/`, generated by
`tools/thermo/gen_coolprop_water_reference.py`. CoolProp is a test oracle
only; it is not a dependency of the engine.

## Known limitations
- The melting and sublimation curves are not checked: a (T, p) that is ice
  in nature returns the metastable fluid. Ice needs IAPWS R10-06 (Gibbs
  function of ice Ih) and R14-08 (melting/sublimation curves); planned.
- No (ρ, u) or (p, h) flash yet. Fluid solvers that carry conserved
  variables will need (ρ, u) → T, including inside the dome; planned for M5.
- Below 251.165 K (supercooled liquid, cold vapour) the engine refuses
  states, although IAPWS publishes extensions for both; add them when needed.
- Transport properties (viscosity IAPWS R12-08, thermal conductivity
  R15-11), surface tension (R1-76) and dielectric constant are separate
  IAPWS formulations, not part of this model.
- Coefficients were checked against two independent transcriptions and the
  release's own verification tables, not yet against the PDF directly
  (network policy). A diff against the PDF is a one-off follow-up.
- IAPWS-95 is slow for large CFD grids (56 terms with `powf`/`exp`). IAPWS
  provides tabular/backward formulations (IF97, SBTL) for speed; if
  performance requires it, those are the physically valid substitutes.
