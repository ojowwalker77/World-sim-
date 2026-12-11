# Model card: seawater (TEOS-10)

## Summary
Equilibrium thermodynamic properties of seawater from the TEOS-10 Gibbs
function (IAPWS-08 saline part + IAPWS-09 pure-water part), Conservative
Temperature, the air-free freezing temperature against ice Ih, and the
75-term density of Roquet et al. (2015) used by ocean models for
buoyancy. Crate `worldsim-thermo`, module `seawater` (exact) and
`seawater::roquet` (75-term). Consumed by the Boussinesq ocean in
`worldsim-fluids` and, later, sea ice.

## Governing equations
Absolute Salinity S_A (mass fraction, kg/kg), in-situ temperature T (K),
absolute pressure p (Pa). Reduced variables, with S_g = 1000 S_A in g/kg:

x² = S_g/S_u, S_u = 40 u_PS, u_PS = 35.165 04/35 g/kg;
y = (T − 273.15 K)/40 K; z = (p − 101 325 Pa)/10⁸ Pa.

g(S_A, T, p) = g^W(T, p) + g^S(S_A, T, p) [J/kg],

g^W = Σ_{j,k} g_jk y^j z^k (IAPWS-09, 41 terms),

g^S = Σ_{j∈{0,1}} g_1j0 x² ln x · y^j + Σ_{i=2..7, j, k} g_ijk x^i y^j z^k
(IAPWS-08, 2 + 62 = 64 terms).

| Property | Relation | SI unit |
| --- | --- | --- |
| v, ρ | g_p, 1/g_p | m³ kg⁻¹, kg m⁻³ |
| s | −g_T | J kg⁻¹ K⁻¹ |
| h, u, f | g − Tg_T, g − Tg_T − pg_p, g − pg_p | J kg⁻¹ |
| c_p | −Tg_TT | J kg⁻¹ K⁻¹ |
| w | g_p √(g_TT/(g_Tp² − g_TTg_pp)) | m s⁻¹ |
| α^t, β^t | g_Tp/g_p, −g_Sp/g_p | K⁻¹, (kg/kg)⁻¹ |
| κ_T, κ_s | −g_pp/g_p, (g_Tp² − g_TTg_pp)/(g_pg_TT) | Pa⁻¹ |
| μ_W, μ | g − S_A g_S, g_S | J kg⁻¹ |

Potential temperature θ(S_A, T, p, p_r): s(S_A, θ, p_r) = s(S_A, T, p).
Conservative Temperature: Θ = h(S_A, θ(p₀), p₀)/c_p⁰ with
c_p⁰ = 3991.867 957 119 63 J kg⁻¹ K⁻¹ (exact by definition). The engine
carries Θ as 273.15 K + Θ.

Freezing (air-free): g^Ih(T_f, p) = μ_W(S_A, T_f, p), with g^Ih from
IAPWS-06 (`ice` module, `docs/models/ice-ih.md`).

75-term specific volume: v(S_A, Θ, p) = Σ v_ijk ξ^i y^j z^k with
ξ = √((S_g + 24)/S_u), y = Θ/(40 °C), z as above; ρ = 1/v,
α^Θ = v_Θ/v, β^Θ = −v_SA/v.

Buoyancy: b = −g(ρ − ρ_ref)/ρ_ref.

Reference Salinity from Practical Salinity: S_R = u_PS S_P.

## Sources
- IAPWS R13-08, *Release on the IAPWS Formulation 2008 for the
  Thermodynamic Properties of Seawater* (2008); R. Feistel, *Deep-Sea Res. I*
  55, 1639 (2008), doi:10.1016/j.dsr.2008.07.004.
- IAPWS SR7-09, *Supplementary Release on a Computationally Efficient
  Thermodynamic Formulation for Liquid Water for Oceanographic Use* (2009).
- IOC, SCOR, IAPSO (2010), *The international thermodynamic equation of
  seawater – 2010*, Manuals and Guides 56, UNESCO (TEOS-10 manual).
- T. J. McDougall, *J. Phys. Oceanogr.* 33, 945 (2003) (Conservative
  Temperature); McDougall et al. (2003) for the funnel.
- F. Roquet, G. Madec, T. J. McDougall, P. M. Barker, *Ocean Modelling* 90,
  29 (2015), doi:10.1016/j.ocemod.2015.04.002 (75-term expression).
- GSW Oceanographic Toolbox, GSW-C 3.06 as shipped in the `gsw` Python
  package 3.6.23 (BSD-3), source of the check values file `gsw_cv_v3_0`.

**Coefficient provenance (2026-12-11).** iapws.org and teos-10.org are not
reachable from the build sandbox. The 103 Gibbs coefficients were taken from
the GSW-C `gsw_gibbs` Horner form, expanded exactly (rational arithmetic in
SymPy), and compared term by term with the independent `iapws` 1.5.5 tables:
all identical. The 75 specific-volume coefficients come from GSW-C
`gsw_internal_const.h` (`v000`…`v006`) with the monomial structure taken
from `gsw_specvol`. Correctness is then established by the published
verification tables below, which the code reproduces to every printed
digit. The IAPWS-08 Table 8 and SR7-09 Table 6 values were transcribed from
the `iapws` package test suite (github.com/jjgomera/iapws, `test.py`),
which copies them from the releases.

## Parameters
| Symbol | Meaning | Value | Unit | Uncertainty | Source |
| --- | --- | --- | --- | --- | --- |
| S_SO | Standard Ocean Reference Salinity | 35.165 04 | g/kg | exact (definition) | TEOS-10 |
| u_PS | S_R per unit S_P | 35.165 04/35 | g/kg | exact | TEOS-10 |
| c_p⁰ | Θ scale | 3991.867 957 119 63 | J kg⁻¹ K⁻¹ | exact | TEOS-10 |
| p₀ | standard pressure | 101 325 | Pa | exact | TEOS-10 |
| g_jk, g_ijk | Gibbs coefficients | tables | J/kg | see releases | IAPWS-09, IAPWS-08 |
| v_ijk | 75-term coefficients | table | m³/kg | fit | Roquet et al. 2015 |

## Validity range
- Exact Gibbs function (`seawater::state`): checked envelope
  0 ≤ S_A ≤ 120 g/kg, 261 K ≤ T ≤ 353 K, 0 < p, sea pressure ≤ 100 MPa.
  IAPWS-08 is fully validated in the oceanographic range (S_A ≤ 42 g/kg,
  T_f ≤ t ≤ 40 °C, sea pressure ≤ 100 MPa); outside it, only parts of the
  envelope are backed by data (S_A to 120 g/kg and t to 80 °C near the
  surface). Outside the envelope the functions return
  `ThermoError::OutsideValidity` / `InvalidInput`; the `_si` kernels do not
  check.
- 75-term (`roquet::*`): checked box 0 ≤ S_A ≤ 42 g/kg, −5 °C ≤ Θ ≤ 40 °C,
  0 ≤ sea pressure ≤ 100 MPa. Its accuracy is quoted for the "funnel"
  (`roquet::in_funnel`: sea pressure ≤ 8000 dbar and the deep-water
  bounds of McDougall et al. 2003).
- Salinity is Absolute Salinity of Reference Composition. Real ocean water
  differs by δS_A (≲ 0.03 g/kg, nutrients/silicate), which needs the
  McDougall et al. (2012) atlas; not applied.
- Freezing temperature is for air-free seawater. Air saturation lowers it
  by a few mK (GSW uses an empirical correction); not modelled.

## Conserved quantities
Not a dynamical model. Thermodynamic consistency is exact by construction:
every property is a derivative of one Gibbs function, so Maxwell relations
hold identically. Θ is the conservative heat variable flow solvers should
advect.

## Numerical method
- Polynomials evaluated term by term with closed-form derivatives.
- θ: Newton on entropy (ds/dθ = c_p/θ), stop at |Δθ| ≤ 1e-12 θ.
- θ from Θ: Newton on potential enthalpy (dh/dθ = c_p), same stop.
- Freezing: bracketed Newton/Illinois on μ_W − g^Ih over [240, 275] K
  (crate `solve::bracketed`), relative tolerance 1e-14.
- 75-term: allocation-free `_si` kernels (`specvol_si`,
  `specvol_alpha_beta_si`, `density_si`) for per-cell use.

## Verification
Tolerances were fixed before comparing.

| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| Saline part g^S and 7 derivatives, 3 states | IAPWS R13-08 Table 8 a–c | 1 unit in 9th digit | pass |
| g^W, 5 derivatives and h, f, u, s, ρ, c_p, w, 3 states | IAPWS SR7-09 Table 6 | 1 unit in 9th digit | pass |
| Seawater totals ρ, c_p, w, μ_W, g_p, g_TT, g_Tp with IAPWS-95 water part | R13-08 Table 8 a–c | 1 unit in 9th digit | pass |
| 19 functions on 98 cast levels (ρ, c_p, w, s, h, u, Θ, θ, t(Θ), κ_s, α^t, β^t, μ_W, μ, v; 75-term ρ, α, β, v) | GSW check values gsw_cv_v3_0 | GSW `_ca` accuracy per function | pass (worst 0.9 % of allowance) |
| S_A = 0 vs IAPWS-95, 0–40 °C, 0.1–100 MPa | `iapws95::WATER` | ρ 1e-6, c_p 1e-4, w 5e-5 rel | pass (5.6e-8, 1.5e-5, 1.3e-5) |
| Outer range S_A ≤ 120 g/kg, t ≤ 79 °C | GSW 3.6.23 | ρ 1e-12, c_p, w 1e-11 rel; Θ 1e-9 K | pass |
| Air-free freezing T, S_A 0–42 g/kg, 0–10 000 dbar | GSW `t_freezing(…, 0)` | 1e-9 K | pass (2e-12 K) |
| Freezing at S_A = 0 vs ice–liquid equilibrium with IAPWS-95 | `phase::ice_liquid_equilibrium` | 2e-5 K | pass (2e-9 K) |
| 75-term ρ vs exact ρ, 582 funnel points | Gibbs function | 4e-3 kg/m³ (density data uncertainty) | pass (1.4e-3) |
| All analytic derivatives (g and 75-term) | central differences | 1e-6 rel | pass (1.2e-7) |
| t → Θ → t, t → θ → t round trips | identity | 1e-10 K | pass |
| Θ(S_SO, 0 °C, p₀) = 0 | definition with IAPWS-95 water | 1e-6 K | pass (8e-8 K, the IAPWS-09 fit error) |
| Buoyancy sign and b ≈ gα^ΘΔΘ | first-order expansion | 1 % | pass |

## Known limitations
- No Absolute Salinity Anomaly atlas (S_A = S_R).
- No air-saturation correction to freezing.
- No seawater transport properties (viscosity, conductivity, diffusivity),
  and no sea-ice (brine pocket) thermodynamics yet; the ice Ih and
  freezing pieces they need are in place.
- At S_A = 0, g_S = −∞ and μ is undefined (ideal-solution limit); μ_W is
  returned as g.
