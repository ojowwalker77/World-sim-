# Model card: freeze/thaw equilibrium of water, seawater and ice (sea ice, frazil)

## Summary
Given a cell's pressure p, bulk specific enthalpy h and bulk Absolute
Salinity S_bulk, returns the equilibrium temperature, the liquid (brine)
mass fraction and the brine salinity, with analytic derivatives in h and
S_bulk at fixed p. It is the phase-change closure for flow solvers that
carry (h, S) as conserved variables (Boussinesq/ocean cells, coupled
freeze/thaw). Crate `worldsim-thermo`, module `sea_ice`. The IAPWS-95
(p, h) equilibrium `phase::equilibrium_ph` gained the same derivative
accessors for pure water across ice, liquid and vapour.

## Governing equations
Mass fractions: ice Ih w_i, brine w_b = 1 − w_i. Ice is pure H₂O.

- Salt: S_bulk = w_b S_b.
- Enthalpy: h = w_b h_sw(S_b, T, p) + (1 − w_b) h_Ih(T, p).
- Equilibrium (ice present): μ_W(S_b, T, p) = g_Ih(T, p), with
  μ_W = g − S_A ∂g/∂S_A, so T = T_f(S_b, p).

g is the TEOS-10 Gibbs function of seawater (IAPWS-08 saline part +
IAPWS-09 water part), g_Ih the IAPWS-06 Gibbs function, h = g − T ∂g/∂T.

Regimes: liquid if h ≥ h_sw(S_bulk, T_f(S_bulk), p); otherwise a mush with
S_b ∈ (S_bulk, 120 g/kg]. For S_bulk = 0 the mush is at T_f(0, p) with
w_b = (h − h_Ih)/(h_w − h_Ih), and below h_Ih(T_f) the cell is all ice.

Derivatives (implicit differentiation, no finite differences), with
T′ = dT_f/dS_b = S_b g_SS/(g_T − S_b g_ST + s_Ih):

    dh/dS_b = −(S_bulk/S_b²)(h_sw − h_Ih) + w_b(h_sw,S + c_p,sw T′) + w_i c_p,Ih T′
    ∂T/∂h = T′/(dh/dS_b),  ∂S_b/∂h = 1/(dh/dS_b),  ∂w_b/∂h = −(S_bulk/S_b²) ∂S_b/∂h
    ∂S_b/∂S_bulk|_h = −[(h_sw − h_Ih)/S_b]/(dh/dS_b)

Liquid: ∂T/∂h = 1/c_p, ∂T/∂S_bulk|_h = −h_S/c_p. Pure-water mush: ∂T/∂h = 0,
S_bulk derivatives are the S_bulk → 0⁺ limit; pure ice: S_bulk derivatives
undefined (NaN; any salt makes brine).

## Sources
- IOC, SCOR, IAPSO (2010), *The international thermodynamic equation of
  seawater – 2010* (TEOS-10 manual), UNESCO Manuals and Guides 56: sec. 3.33
  (freezing temperature) and the sea-ice sections.
- T. J. McDougall, P. M. Barker, R. Feistel, B. K. Galton-Fenzi, *J. Phys.
  Oceanogr.* 44, 1751 (2014), doi:10.1175/JPO-D-13-0253.1 (melting of ice
  and sea ice into seawater, frazil ice formation; the algorithm behind
  `gsw_frazil_properties`).
- R. Feistel, E. Hagen, *Cold Reg. Sci. Technol.* 28, 83 (1998) (Gibbs
  potential of sea ice).
- IAPWS R10-06(2009) ice Ih; R13-08 seawater; SR7-09 IAPWS-09 water.
- Reference data: GSW check values `gsw_cv_v3_0` (Arctic cast, 108 points)
  and GSW-C 3.06 via `gsw` 3.6.23 (`frazil_properties`, `t_from_CT`),
  retrieved 2026-12-11; regenerate with
  `tools/thermo/gen_teos10_frazil_reference.py`.

## Parameters
None beyond the TEOS-10 and IAPWS-06 coefficient tables already in
`seawater` and `ice` (see their model cards).

## Validity range
- 0 ≤ S_bulk < 120 g/kg; brine S_b ≤ 120 g/kg (IAPWS-08). Colder mushes
  are refused (error), not extrapolated: in real sea ice mirabilite
  precipitates below about −8.2 °C and other salts later, which TEOS-10
  does not describe.
- Sea pressure 0–100 MPa; liquid up to 353 K.
- Seawater is air-free (dissolved air lowers T_f by a few mK).
- Pure water uses the IAPWS-09 liquid (fit to IAPWS-95 for the ocean
  range). For other liquid-water states (vapour, high T) use
  `phase::equilibrium_ph` (IAPWS-95).

## Conserved quantities
Salt and enthalpy are satisfied by construction: w_b S_b = S_bulk to
10⁻¹⁵, and the recomputed bulk enthalpy matches h to 10⁻⁹ J/kg.

## Numerical method
- Liquid: Newton on h_sw(S_bulk, T) = h from T_f + (h − h_f)/c_p, bracketed
  fallback. States warmer than 273.17 K skip the freezing-point solve.
- Mush: 2-D Newton on (S_b, T) for the equilibrium and enthalpy equations,
  starting from the latent-heat estimate of the ice fraction; fallback to
  a bracketed 1-D solve in S_b with T = T_f(S_b).
- Solver tolerance 10⁻¹⁴ relative. Cost on the CI container (release):
  about 2 µs warm liquid, 5 µs near freezing, 5 µs pure water, 9–11 µs
  saline mush. The TEOS-10 Gibbs evaluation was rewritten to use power
  tables (0.42 µs per call).

## Verification
Tolerances pre-registered before comparison.

| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| Brine salinity, T, ice fraction | GSW check values (108) + GSW-C grid (60; to 60 % ice, 103 g/kg, 5000 dbar) | S_b 1e-8 g/kg, T 1e-7 K, w_Ih 1e-9 | pass: 1.8e-12 g/kg, 2.0e-12 K, 7e-15 |
| Salt and enthalpy closure, T round trip, brine on freezing curve | identities | h 1e-6 J/kg, T 1e-9 K | pass: 8.6e-10 J/kg |
| All derivatives (h and S_bulk; liquid, mush, pure ice) | central finite differences | 1e-6 relative | pass: worst 2.6e-8 |
| Pure-water mush S_bulk derivatives | one-sided difference from S_bulk = 0 | 1e-4 relative | pass |
| Pure water vs IAPWS-95 `equilibrium_ph` (0, 1000, 5000 dbar; liquid, mush, ice) | IAPWS-95 + IAPWS-06 | T 2 mK, ice fraction 1e-3 | pass: 1.3e-5 K, 4.8e-7 |
| `PhEquilibrium` derivative accessors (ice, ice–liquid, liquid, liquid–vapour, vapour) | finite differences | 1e-5 (T), 1e-6 (fractions) | pass |
| Refusals: brine above 120 g/kg, bad inputs, p beyond range | — | error returned | pass |

## Known limitations
- No salt precipitation (mirabilite, hydrohalite), no air, no gas bubbles in
  ice; brine is in local equilibrium (no brine drainage or kinetics, which
  belong to the transport model).
- Ice is Ih only (sea pressure ≤ 100 MPa is well inside its field).
- Only (p, h, S_bulk) input. An ice-aware (ρ, u) flash for compressible
  cells is a follow-up.
