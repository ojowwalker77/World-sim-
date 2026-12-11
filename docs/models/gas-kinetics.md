# Model card: elementary gas-phase kinetics and adiabatic homogeneous reactor

## Summary
Rates of elementary gas-phase reactions from a mechanism (law of mass
action, modified Arrhenius, third-body, Lindemann and Troe falloff, reverse
rates by detailed balance), and the well-mixed adiabatic reactor at constant
pressure or volume that turns them into ignition and combustion histories.
Code: `crates/chemistry/src/kinetics.rs`, `reactor.rs`, `chemkin.rs`,
`crates/integrate/src/rodas.rs`.

## Governing equations
Concentrations Cₖ (mol m⁻³), T (K). For reaction i:

- k(T) = A Tᵇ exp(−Eₐ/RT)
- third body: k_f = k(T)[M], [M] = Σₖ εₖ Cₖ
- falloff: k_f = k∞ Pᵣ/(1 + Pᵣ) F, Pᵣ = k₀[M]/k∞; F = 1 (Lindemann) or
  Troe: F_cent = (1−α)e^(−T/T***) + αe^(−T/T*) + e^(−T**/T),
  log F = log F_cent / (1 + ((log Pᵣ + c)/(n − 0.14(log Pᵣ + c)))²),
  c = −0.4 − 0.67 log F_cent, n = 0.75 − 1.27 log F_cent
- K_c = exp(−ΔG°/RT)(p°/RT)^Δν, k_r = k_f/K_c (or explicit REV)
- qᵢ = k_f Π Cₖ^ν′ − k_r Π Cₖ^ν″, ω̇ₖ = Σᵢ (ν″ᵢₖ − ν′ᵢₖ) qᵢ

Reactor, state (T, Y₁…Y_K): dYₖ/dt = ω̇ₖWₖ/ρ;
constant p: dT/dt = −Σ Hₖω̇ₖ/(ρc_p), ρ = pW̄/RT;
constant V: dT/dt = −Σ Uₖω̇ₖ/(ρc_v), Uₖ = Hₖ − RT, c_v = c_p − R/W̄.
Ignition delay: first time T = T₀ + 400 K.

## Sources
- R. J. Kee, F. M. Rupley & J. A. Miller, *CHEMKIN-II*, SAND89-8009 (1989),
  eqs. (49)–(73) and ch. IV.
- R. G. Gilbert, K. Luther & J. Troe, Ber. Bunsenges. Phys. Chem. 87 (1983)
  169–177 (falloff broadening); F. A. Lindemann, Trans. Faraday Soc. 17
  (1922) 598.
- R. J. Kee, M. E. Coltrin & P. Glarborg, *Chemically Reacting Flow*,
  Wiley (2003), §9.2 (reactor equations).
- GRI-Mech 3.0, G. P. Smith et al. (1999), <http://combustion.berkeley.edu/gri-mech/>
  (vendored mechanism, SHA-256 pinned).
- Thermochemical calorie = 4.184 J exactly (NIST SP 811, 2008, App. B.8).
- E. Hairer & G. Wanner, *Solving ODEs II*, 2nd ed., Springer (1996), §VI.4,
  and Hairer's `rodas.f` (coefficients), <https://www.unige.ch/~hairer/prog/stiff/rodas.f>,
  retrieved 2026-12-11.
- Validation: Cantera 3.2 (CVODES, `IdealGasConstPressureReactor`).

## Parameters
| Symbol | Meaning | Value | Unit | Uncertainty | Source |
| --- | --- | --- | --- | --- | --- |
| A, b, Eₐ | Arrhenius parameters, 325 reactions | per reaction | SI | GRI-Mech optimisation; typically factor 1.5–3 in k | GRI-Mech 3.0 |
| εₖ | collision efficiencies | per reaction | – | as above | GRI-Mech 3.0 |
| α, T***, T*, T** | Troe parameters | per reaction | –, K | as above | GRI-Mech 3.0 |

## Validity range
Well-mixed (0-D), closed, adiabatic ideal gas; no transport, radiation or
walls. GRI-Mech 3.0 was optimised for natural-gas flames and ignition at
1000–2500 K, 10 Torr–10 atm, φ = 0.1–5; it is not validated for
low-temperature (< 1000 K) chemistry or for fuels beyond C₃. The engine
runs it outside that range (the equations are physical) but the predictions
there carry the mechanism's unvalidated uncertainty.

## Conserved quantities
Exactly, in the equations: element amounts, mass (Σ Yₖ = 1), enthalpy
(constant p) or internal energy (constant V). Numerically: elements and
mass to 10⁻¹² (linear invariants, preserved by the Rosenbrock stages up to
the finite-difference Jacobian); enthalpy to the integration tolerance.

## Numerical method
RODAS 4(3): 6-stage, L-stable, stiffly accurate Rosenbrock method with
embedded error estimate; Jacobian by one-sided differences (Hairer's
increment); step control h_new = h·0.9·err^(−1/4), factor within [0.2, 6].

## Verification
| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| K_c, forward and reverse rates of progress of all 325 reactions, ω̇ of 53 species, 6 random states 300–3200 K, 0.1–20 atm | Cantera 3.2 | 10⁻¹⁰ relative | pass |
| Σₖ aᵢₖ ω̇ₖ = 0 | element balance | 10⁻¹² of max rate | pass |
| Ignition delay at constant p: H₂/O₂/Ar 1200 K 1 atm; H₂-air 1000 K 1 atm and 1100 K 10 atm; CH₄-air 1400 K 1 atm (full GRI); at constant V: H₂/O₂/Ar 1200 K | Cantera CVODES, rtol 10⁻¹² | 10⁻⁵ (measured ≤ 10⁻⁸) | pass |
| Elements, mass and enthalpy over a 1 s run (constant p); internal energy (constant V) | exact invariants | 10⁻¹², 10⁻¹², 10⁻⁴ K | pass |
| Kinetic end state = HP Gibbs minimum | equilibrium solver | 10⁻⁶ relative | pass |
| Observed order of RODAS on the H₂/O₂ reactor | adaptive rtol 10⁻¹² | 4 ± 0.5 (measured 3.84–3.97) | pass |
| RODAS order on y′ = cos(t) y; Robertson to t = 4·10⁵; Prothero–Robinson λ = −10⁸ | exact; SciPy Radau rtol 10⁻¹³ (Hairer & Wanner IV.10 value) | 4 ± 0.3; 10⁻⁷; 10⁻⁷ | pass |
| Mechanism parser: unit conversion, all reaction types, unbalanced/unknown/unsupported input rejected | hand-computed | exact | pass |

## Known limitations
- Rate parameters are only as good as the mechanism: GRI-Mech 3.0 targets
  natural gas. Hydrogen-specific mechanisms (e.g. Burke et al., Int. J.
  Chem. Kinet. 44 (2012) 444) can be read by the same parser.
- Unsupported CHEMKIN features (PLOG, SRI, Chebyshev, FORD/RORD) are
  rejected with an error rather than approximated.
- Finite-difference Jacobian: ~K+1 rate evaluations per step; an analytic
  Jacobian would make large mechanisms much faster.
- No transport: flames (1-D) and turbulent mixing need the fluids layer (M5).
