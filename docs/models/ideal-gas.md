# Model card: ideal gas

## Summary
The thermal equation of state of an ideal gas and Dalton's law of partial
pressures. Crate `worldsim-thermo`, module `ideal_gas`. Used for dilute
gases (Z ≈ 1) and as the low-density limit every real-fluid model must reach.

## Governing equations
- p V = n R_m T, equivalently p = ρ (R_m/M) T and p = n_N k T, where n is
  amount (mol), n_N number density (m⁻³), M molar mass (kg mol⁻¹).
- Molar volume V_m = R_m T / p.
- Dalton: pᵢ = xᵢ p for mole fractions xᵢ summing to 1.

## Sources
- R_m = N_A k and k: CODATA 2022, exact in the 2019 SI (`worldsim-constants`).
- P. Atkins, J. de Paula, J. Keeler, *Atkins' Physical Chemistry*, 11th ed.,
  Oxford University Press (2018), Topics 1A–1B.

## Parameters
| Symbol | Meaning | Value | Unit | Uncertainty | Source |
| --- | --- | --- | --- | --- | --- |
| R_m | molar gas constant | 8.314 462 618… | J mol⁻¹ K⁻¹ | exact | CODATA 2022 |
| k | Boltzmann constant | 1.380 649 × 10⁻²³ | J K⁻¹ | exact | CODATA 2022 |
| M | molar mass of the species | caller | kg mol⁻¹ | caller | caller |

## Validity range
Exact as ρ → 0. For a real gas the relative error in p is about |Bρ|, with B
the second virial coefficient (for water vapour at 500 K and 0.1 MPa,
|Bρ| ≈ 0.4 %). Use a Helmholtz equation of state where that matters. The
caloric properties (c_p°(T), h, s) are species-specific and come from each
species' ideal-gas part φ°, not from this module.

## Conserved quantities
None (algebraic relations).

## Numerical method
Closed form.

## Verification
| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| V_m at 273.15 K, 101.325 kPa | CODATA 2022 listed value | 10⁻⁹ (CODATA prints it truncated) | pass |
| Number density at 273.15 K, 101.325 kPa | CODATA 2022 Loschmidt constant | 10⁻⁹ | pass |
| p, ρ, R round trip | p V = n R_m T | 10⁻¹⁵ | pass |
| Dalton partial pressures sum to total; invalid fractions rejected | definition | 10⁻⁹ Pa | pass |
| IAPWS-95 water reaches Z → 1 + Bρ as ρ → 0 | virial expansion | order 1 | pass |

## Known limitations
Ideal mixtures only (no mixing rules); real-gas mixtures (GERG-2008) are a
later model.
