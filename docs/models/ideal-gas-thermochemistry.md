# Model card: ideal-gas thermochemistry (NASA 7-coefficient polynomials)

## Summary
Standard-state heat capacity, enthalpy (including the enthalpy of
formation), entropy and Gibbs energy of gas-phase species, and the
ideal-gas mixture properties built from them. Every other chemistry model
(equilibrium, kinetics, reactors) takes its thermodynamics from here.
Code: `crates/chemistry/src/thermo.rs`, `ideal_gas.rs`, `elements.rs`.

## Governing equations
On each of two temperature intervals [T_min, T_mid] and (T_mid, T_max],
with T in K and R = N_A k (exact) in J mol⁻¹ K⁻¹:

- c°ₚ/R = a₁ + a₂T + a₃T² + a₄T³ + a₅T⁴
- H°/(RT) = a₁ + a₂T/2 + a₃T²/3 + a₄T³/4 + a₅T⁴/5 + a₆/T
- S°/R = a₁ ln T + a₂T + a₃T²/2 + a₄T³/3 + a₅T⁴/4 + a₇
- G° = H° − T S°

H° is referred to the elements in their standard states at 298.15 K, so it
contains ΔfH°. The standard state is the ideal gas at p°.

Ideal mixture: p = ρRT/W̄, W̄ = Σ xₖWₖ; h = Σ Yₖ H°ₖ/Wₖ; c_p = Σ Yₖ c°ₚ,ₖ/Wₖ;
μₖ = G°ₖ + RT ln(xₖ p/p°). Molar masses Wₖ = Σ (atoms × Aᵣ) × M_u.

## Sources
- B. J. McBride, S. Gordon & M. A. Reno, *Coefficients for Calculating
  Thermodynamic and Transport Properties of Individual Species*, NASA
  TM-4513 (1993) — the polynomial form.
- R. J. Kee, F. M. Rupley & J. A. Miller, *CHEMKIN-II*, Sandia report
  SAND89-8009 (1989), Table II — the file format.
- GRI-Mech 3.0 `thermo30.dat`, G. P. Smith et al. (1999),
  <http://combustion.berkeley.edu/gri-mech/>, retrieved 2026-12-11 —
  coefficients of the 53 species (vendored, SHA-256 pinned).
- IUPAC CIAAW, *Abridged Standard Atomic Weights 2024*,
  <https://www.ciaaw.org/abridged-atomic-weights.htm>, retrieved 2026-12-11.
- CODATA 2022 (`worldsim-constants`): R = N_A k, M_u, 1 bar, 1 atm.
- Validation: NIST-JANAF Thermochemical Tables, 4th ed., M. W. Chase Jr.,
  J. Phys. Chem. Ref. Data Monograph 9 (1998), <https://janaf.nist.gov/>,
  tables H-064, O-029, H-050, C-095, N-023, C-093, O-001, retrieved
  2026-12-11.

## Parameters
| Symbol | Meaning | Value | Unit | Uncertainty | Source |
| --- | --- | --- | --- | --- | --- |
| a₁…a₇ (×2) | polynomial coefficients | per species | – | fit error, see below | GRI-Mech 3.0 |
| p° | standard-state pressure of the GRI data | 100 000 | Pa | exact | see below |
| Aᵣ | atomic weights H, C, N, O, Ar | 1.0080, 12.011, 14.007, 15.999, 39.95 | – | 0.0002, 0.002, 0.001, 0.001, 0.16 | CIAAW 2024 |
| M_u | molar mass constant | 1.000 000 001 05 × 10⁻³ | kg mol⁻¹ | 3.1 × 10⁻¹³ | CODATA 2022 |

**Standard-state pressure.** CHEMKIN files do not record p° and CHEMKIN-II
(and Cantera's converter) assume 1 atm. The GRI-Mech 3.0 polynomials are
fits to 1 bar tables: their entropies match JANAF's 1 bar values to a mean
of 0.015 J K⁻¹ mol⁻¹, against 0.104 for the 1 atm reading
(`gri30_entropies_are_on_the_one_bar_standard_state`). The engine uses
1 bar. The difference changes equilibrium constants by (1.01325)^Δν.

## Validity range
Ideal gas (no virial or real-gas corrections: good to well under 1 % for
combustion gases at a few atm and T > 300 K). Each species within its fitted
range, 200 or 300 K up to 3500, 4000, 5000 or 6000 K (GRI data). The
polynomials are evaluated outside the range on request, but the equilibrium
solver refuses temperatures outside the range of any species present.

## Conserved quantities
Not a dynamical model. The functions are mutually consistent: dH/dT = c_p
and dS/dT = c_p/T hold exactly (tested by differencing).

## Numerical method
Horner evaluation; no discretisation.

## Verification
| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| c_p/R, H/RT, S/R of all 53 species at 11 temperatures (200–3500 K, both sides of T_mid) | Cantera 3.2 on the same files | 10⁻¹² relative | pass |
| c_p, S°, H − H(298) of H₂O, O₂, H₂, CO₂, N₂, CO, O, 300–3000 K | NIST-JANAF | ≤ 1000 K: 0.25 %, 0.06 %, 0.02 kJ/mol; above: 2 %, 0.2 %, 1.2 kJ/mol | pass |
| ΔfH°(298.15 K) of the same species | NIST-JANAF | 0.1 kJ/mol | pass |
| p° = 1 bar for the GRI data | NIST-JANAF entropies | mean ΔS < 0.02 vs > 0.09 J K⁻¹ mol⁻¹ | pass |
| SHA-256 of vendored files | published files | exact | pass |

## Known limitations
- The GRI-Mech 3.0 water fit (1989) departs from JANAF above 1500 K: +1.1 %
  in c_p at 2000 K, +1.9 % at 3000 K. This is the dominant source of the
  1–2 K difference in adiabatic flame temperature against NASA CEA, which
  uses the newer NASA Glenn database (McBride, Zehe & Gordon,
  NASA/TP-2002-211556). Adding NASA 9-coefficient data is a natural next
  step.
- Gas phase only; no condensed species, ions or electrons.
