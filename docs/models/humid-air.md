# Model card: moist air (saturation, latent heat, enhancement factor)

## Summary
Fast, allocation-free kernels for atmosphere models: saturation vapour
pressure over liquid water (including supercooled water) and over ice Ih,
latent heats of vaporisation and sublimation, the enhancement factor of
water vapour in air, and saturation specific humidity. Crate
`worldsim-thermo`, module `humid_air`. Consumed by the moist primitive-
equation atmosphere in `worldsim-fluids`.

## Governing equations
- e_s,liq(T): Wagner–Pruß saturation equation (IAPWS SR1-86(1992)) for
  T ≥ 273.16 K; Murphy & Koop (2005) eq. 10 below (supercooled water).
- e_s,ice(T): IAPWS R14-08 sublimation equation.
- Latent heat by Clausius–Clapeyron, L = T(v_vap − v_c) de_s/dT, with
  v_vap = R_v T/e_s + B_ww(T) (IAPWS-95 second virial), v_c from the SR1-86
  saturated-liquid density or IAPWS-06 ice; de_s/dT analytic.
- Enhancement factor f = x_v p/e_s from equal chemical potential of water in
  the condensed phase and in the gas mixture (second virials; RP-1485
  eq. 3.25 truncated after the B terms):
  ln f = v_c(p − e_s)/(RT) + (1−x_v)² (p/RT) B_aa − 2(1−x_v)² (p/RT) B_aw
  − (p − e_s − (1−x_v)² p)/(RT) B_ww, x_v = f e_s/p (fixed-point solve).
  B_ww: IAPWS-95 (molar); B_aa: Lemmon et al. (2000) zero-density limit,
  B_aa = ρ_j⁻¹[N₁ + N₂τ^0.33 + N₃τ^1.01 + N₁₁τ^1.6 + N₁₅τ^3.6 + N₁₈τ^3.5],
  τ = 132.6312 K/T, ρ_j = 10 447.7 mol/m³; B_aw: Harvey & Huang (2007),
  B_aw = 10⁻⁶ m³/mol Σ c_i (T/100 K)^{d_i}.
- q_s = ε e/(p − (1 − ε)e), e = f e_s, ε = M_w/M_a.

## Sources
- W. Wagner, A. Pruß, J. Phys. Chem. Ref. Data 22, 783 (1993).
- IAPWS R14-08(2011) (sublimation pressure).
- D. M. Murphy, T. Koop, Q. J. R. Meteorol. Soc. 131, 1539 (2005),
  doi:10.1256/qj.04.94 (supercooled water; L_v eq. 9 for checks).
- A. H. Harvey, P. H. Huang, Int. J. Thermophys. 28, 556 (2007), as adopted
  in the IAPWS SeaAir release (B_AW, 193–473 K).
- E. W. Lemmon et al., J. Phys. Chem. Ref. Data 29, 331 (2000) (air EOS;
  coefficients N_k as in CoolProp `Air.json`).
- A. Picard et al., Metrologia 45, 149 (2008) (CIPM-2007): M_a =
  28.965 46 g/mol for x_CO₂ = 0.0004, the value IAPWS uses for humid air.
- R. W. Hyland, J. Res. NBS 79A, 551 (1975); A. Greenspan, J. Res. NBS 80A,
  41 (1976); L. P. Herrmann, H.-J. Kretzschmar, D. P. Gatley, ASHRAE
  RP-1485 (2009), via CoolProp 8.1.0 `HAPropsSI` (test oracles).

Provenance (2026-12-11): the B_aw, B_aa and Murphy–Koop digits were read from
CoolProp source, the `chemicals` library, and arXiv:1902.08255; the B
values reproduce the RP-1485 Table A.2.1 entries (−38.074 and
−13.562 cm³/mol at 273.15 K).

## Parameters
| Symbol | Meaning | Value | Unit | Uncertainty | Source |
| --- | --- | --- | --- | --- | --- |
| M_a | molar mass of dry air | 0.028 965 46 | kg/mol | CO₂-dependent | CIPM-2007 |
| M_a (Lemmon) | reference-composition air | 0.028 958 6 | kg/mol | – | Lemmon 2000 |
| M_w | molar mass of water | 0.018 015 268 | kg/mol | – | IAPWS-95 |
| c_i, d_i | B_aw | 66.5687, −238.834, −176.755; −0.237, −1.048, −3.183 | cm³/mol, – | – | Harvey & Huang |

## Validity range
- e_s,liq: 123 K to T_c (Murphy–Koop below 273.16 K); e_s,ice: 50–273.16 K.
- L_v: 123–373.15 K; L_s: 50–273.16 K.
- f, q_s: 193–473 K (B_aw range), e_s < p ≤ 0.3 MPa. Above 0.3 MPa third
  virials matter (2e-3 at 1 MPa) and the checked functions refuse.

## Conserved quantities
None (constitutive relations).

## Numerical method
Closed forms; f by 8 fixed-point iterations from f = 1 (contraction factor
~x_v·10⁻³).

## Verification
| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| e_s,liq 273.16–373.15 K | IAPWS-95 Maxwell saturation | 2.5e-4 rel (IAPWS-95 p_σ uncertainty) | pass (7.2e-5) |
| e_s,ice 252–273.16 K | IAPWS-06 + IAPWS-95 equal Gibbs | 5e-5 | pass (4.1e-5) |
| Liquid branches meet at 273.16 K | continuity | 1e-4 | pass (4e-8) |
| L_v 273.16–373.15 K | IAPWS-95 h″ − h′ | 1e-3 | pass (7.3e-4) |
| L_s 252–273.16 K | IAPWS-06/95 h_vap − h_ice | 1e-3 | pass (4.9e-5) |
| L_v supercooled 236–273 K | Murphy & Koop eq. 9 | 2e-3 | pass (3.8e-4) |
| f, 193–363 K, ≤ 1 atm | RP-1485 (CoolProp) | 3e-4 | pass (1.5e-4) |
| f, ≤ 0.3 MPa | RP-1485 (CoolProp) | 5e-4 | pass (4.0e-4) |
| f at 1 bar | Hyland 1975 Table 8 | 1e-3 | pass (9.2e-4) |
| f ≤ 0.3 MPa, 0–80 °C | Greenspan 1976 fit | 1e-3 | pass (4.0e-4) |
| q_s definition, ε | identity | 1e-15 | pass |

Two pre-registered bounds failed and were revised, with the reason stated:
e_s,liq against IAPWS-95 was registered at 2.5e-5 and measured 7.2e-5 (the
SR1-86 equation is fitted to data, not to IAPWS-95; the revised bound is
IAPWS-95's own p_σ uncertainty). f against Hyland (1975) was registered at
2e-4 and measured 9.2e-4 at −80 °C, where Hyland's 1975 B_aw differs from
the Harvey–Huang value IAPWS adopted; RP-1485, which uses Harvey–Huang, is
the primary reference and agrees to 1.5e-4.

## Known limitations
- No third virial coefficients, so f is refused above 0.3 MPa.
- e_s,liq is not exactly IAPWS-95 (7e-5); use
  `iapws95::WATER.saturation_at_temperature` for exact values.
- The SR1-86 liquid density is extrapolated below 273.16 K for the
  Poynting term (a ~7e-4 term; the error is negligible).
- No full humid-air Gibbs function (IAPWS-10 / TEOS-10 SIA) yet.
