# Model card: chemical equilibrium by Gibbs-energy minimisation

## Summary
The equilibrium composition of an ideal-gas mixture at fixed temperature
and pressure (TP), or at fixed enthalpy and pressure (HP: adiabatic,
isobaric end state, e.g. adiabatic flame temperature). Code:
`crates/chemistry/src/equilibrium.rs`.

## Governing equations
Minimise G = Σⱼ nⱼ μⱼ, μⱼ/RT = G°ⱼ/RT + ln(nⱼ/n) + ln(p/p°), subject to the
element balances Σⱼ aᵢⱼ nⱼ = bᵢ° (nⱼ in mol per mole of initial mixture,
aᵢⱼ atoms of element i in species j). The Lagrange conditions are
μⱼ = Σᵢ aᵢⱼ λᵢ (element potentials λᵢ, J mol⁻¹). Newton's method in
ln nⱼ, ln n and πᵢ = λᵢ/RT reduces to the (l+1)-square system of
RP-1311 eqs. (2.24), (2.26):

- Σᵢ (Σⱼ aₖⱼ aᵢⱼ nⱼ) πᵢ + bₖ Δln n = bₖ° − bₖ + Σⱼ aₖⱼ nⱼ μⱼ/RT
- Σᵢ bᵢ πᵢ + (Σⱼ nⱼ − n) Δln n = n − Σⱼ nⱼ + Σⱼ nⱼ μⱼ/RT
- Δln nⱼ = −μⱼ/RT + Σᵢ aᵢⱼ πᵢ + Δln n

with the damping of RP-1311 eqs. (3.1)–(3.2). HP: solve H(T) = H₀ for T by
Newton's method on the equilibrium enthalpy (derivative by a forward
difference of two warm-started TP solves), safeguarded by bisection.

## Sources
- S. Gordon & B. J. McBride, *Computer Program for Calculation of Complex
  Chemical Equilibrium Compositions and Applications. I. Analysis*, NASA
  RP-1311 (1994), §§2–3 (the method of NASA CEA).
- Thermochemistry: `ideal-gas-thermochemistry.md`.
- Validation: Cantera 3.2 (D. G. Goodwin et al., <https://cantera.org>);
  O. A. Marzouk, Eng. Technol. Appl. Sci. Res. 13 (2023),
  doi:10.48084/etasr.6132 (NASA CEA adiabatic flame temperatures).

## Parameters
None beyond the thermochemical data. Numerical settings
(`EquilibriumOptions`): tolerance 10⁻¹³ on nⱼ|Δln nⱼ|/Σn and on element
balances (RP-1311 uses 5·10⁻⁶), 10⁻⁷ on |Δln nⱼ| for species above
10⁻²⁵, 10⁻¹² relative on T.

## Validity range
Ideal-gas mixtures (no condensed phases, no ions), T within the data range
of every species containing an element present. Species containing an
element absent from the system are excluded (their amount is exactly 0).
G is strictly convex here, so the solution is the unique global minimum.

## Conserved quantities
Element amounts (to 10⁻¹³ relative); enthalpy for HP (to the T tolerance).

## Numerical method
Damped Newton iteration (typically 8–30 iterations), dense LU with partial
pivoting (`worldsim_integrate::linalg`).

## Verification
| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| H₂/O₂/N₂/Ar, 6 TP cases 1000–3500 K, 0.01–10 atm, and 2 HP cases | Cantera (two of its solvers agreeing to 5·10⁻⁸) | T 10⁻⁸, x 10⁻⁷ relative for x > 10⁻¹⁵ | pass |
| CH₄/air with all 53 GRI species, TP 2000 K and HP (φ = 1, 1.3) | Cantera | same | pass |
| Element conservation, μⱼ = Σᵢ aᵢⱼ λᵢ | definition | 10⁻¹³, 10⁻⁸ RT | pass |
| G increases along every reaction direction away from the solution | definition | strict | pass |
| Detailed balance: q_f = q_r for every reversible GRI reaction at the HP state | kinetics module | 10⁻⁸ relative | pass |
| Kinetic H₂/O₂/Ar reactor run to 1 s ends at the HP equilibrium | this solver | T 10⁻⁴ K, x 10⁻⁶ | pass |
| Adiabatic flame T, stoichiometric H₂-air and CH₄-air, 298.15 K, 1 atm | NASA CEA (Marzouk 2023): 2378.62 K, 2224.25 K | 3 K (measured +1.9, +1.0 K) | pass |
| Outside the data range | – | returns an error | pass |

## Known limitations
- No condensed phases (soot, liquid water, ice) and no ionised species.
- Trace-species accuracy is limited to ~10⁻⁸ relative when the element
  matrix is nearly rank-deficient (e.g. stoichiometric H₂/O₂ at 1000 K).
- Fixed (T, p) and (H, p) only; (U, V), (S, p), (S, V) are not yet
  implemented.
