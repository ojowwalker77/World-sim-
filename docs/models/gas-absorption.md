# Model card: gas absorption, line by line (part 2a: machinery)

## Summary
Absorption of radiation by atmospheric gases computed line by line from
spectroscopic line parameters in the HITRAN conventions
(`worldsim_radiation::{hitran, lineshape, lbl}`). This is the reference
calculation: fast gas optics (a k-distribution) are built from it and
verified against it. Part 2a provides the machinery and its verification.
The HITRAN line lists, the water-vapour continuum (MT_CKD) and
collision-induced absorption come in part 2b, once the data sources are
reachable.

## Governing equations
Cross section per molecule of a gas, at wavenumber ν:
σ(ν) = Σᵢ Sᵢ(T) g_V(ν − ν*ᵢ; α_D,i, γ_L,i)

- Line intensity:
  S(T) = S(T_ref) · Q(T_ref)/Q(T) · e^{−c₂E″/T}/e^{−c₂E″/T_ref} · (1 − e^{−c₂ν/T})/(1 − e^{−c₂ν/T_ref}),
  with T_ref = 296 K.
- Lorentz half width: γ_L = (T_ref/T)^{n_air} [γ_air (p − p_s) + γ_self p_s].
- Line centre: ν* = ν + δ_air (p − p_s).
- Doppler half width: α_D = (ν/c) √(2RT ln 2 / M).
- Voigt profile: g_V(Δ) = √(ln2/π)/α_D · Re w(z), with
  z = √(ln2)(Δ + iγ_L)/α_D and w the Faddeeva function.
- Wings: each line is evaluated within ±25 cm⁻¹ of its centre. For water
  vapour the profile value at 25 cm⁻¹ is subtracted inside the cut (the
  "pedestal"), the convention that defines the MT_CKD continuum.

| Symbol | Meaning | SI unit |
| --- | --- | --- |
| ν, ν* | line position, pressure-shifted position | m⁻¹ |
| S | line intensity per molecule of the gas (natural isotopic mix) | m |
| E″ | lower-state energy | m⁻¹ |
| γ_air, γ_self, δ_air | broadening and shift coefficients at 296 K | m⁻¹ Pa⁻¹ |
| n_air | temperature exponent of γ | 1 |
| Q | total internal partition sum | 1 |
| p, p_s | total pressure, partial pressure of the absorber | Pa |
| M | molar mass of the isotopologue | kg mol⁻¹ |
| σ | absorption cross section | m² |

## Sources
- HITRAN definitions and units, hitran.org/docs/definitions-and-units
  (read 2026-12-11); Rothman et al., JQSRT 60, 665 (1998).
- `.par` record layout and isotopologue table: HAPI 1.3.0.0 (hitran-api,
  MIT licence; Kochanov et al., JQSRT 177, 15 (2016)).
- Partition sums: TIPS-2025, Gamache et al., JQSRT 345, 109568 (2025),
  doi:10.1016/j.jqsrt.2025.109568, as distributed in HAPI 1.3.0.0
  (vendored to `crates/radiation/data/hitran_isotopologues.txt` by
  `tools/radiation/gen_hitran_metadata.py`). Lagrange interpolation as in
  the TIPS code.
- Faddeeva function: Weideman, SIAM J. Numer. Anal. 31, 1497 (1994);
  Laplace continued fraction for the wings, Gautschi, SIAM J. Numer. Anal.
  7, 187 (1970).
- Line wing convention: Clough, Kneizys & Davies, Atmos. Res. 23, 229
  (1989); Mlawer et al., Phil. Trans. R. Soc. A 370, 2520 (2012).
- Constants: CODATA 2022 via `worldsim-constants`.

## Parameters
| Symbol | Meaning | Value | Unit | Uncertainty | Source |
| --- | --- | --- | --- | --- | --- |
| T_ref | HITRAN reference temperature | 296 | K | defined | HITRAN |
| p_ref | HITRAN reference pressure | 101 325 | Pa | defined | HITRAN |
| — | wing cut-off | 25 | cm⁻¹ | convention | Clough et al. 1989 |
| Q(T) | partition sums, 1–1500 K on a 10 K grid | table | 1 | ≲ 10⁻³ (TIPS-2025) | Gamache et al. 2025 |

## Validity range
- Temperatures 1 K to 1500 K (O₃: to 1000 K), any pressure where the
  Voigt profile holds. Line mixing, speed dependence and Dicke narrowing are
  not included. These matter for the CO₂ band wings and some H₂O lines at
  the 1 % level; the CO₂ wing treatment comes with the continuum in part 2b.
- Natural terrestrial isotopic abundances (HITRAN's S already includes
  them).

## Conserved quantities
The integral of a line's cross section over wavenumber is its intensity,
apart from the profile area beyond the cut-off.

## Numerical method
- Faddeeva function: Weideman's 36-term rational expansion with
  coefficients from a discrete cosine sum, computed once. In the line wings
  (|x| ≥ 6, y ≤ 1) the split w = e^{−z²} + (2i/√π)D(z) is used, with
  the Dawson part from a 40-level continued fraction. There Re w is tiny
  next to |w|, and this keeps it at full relative precision.
- Cross sections: direct summation over lines on a caller-supplied
  ascending grid, with each line's range found by binary search.

## Verification
| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| Faddeeva w(z), 1992 points, x ∈ ±[10⁻⁶, 10⁴], y ∈ [0, 10³] | mpmath 1.4.1, 40 digits | 2·10⁻¹⁴ in |w|; Re w 10⁻¹⁴ abs, 2·10⁻⁹ rel where y ≥ 10⁻⁵ or |x| ≥ 6 | pass |
| Voigt normalisation; Gaussian and Lorentz limits; far-wing expansion | analytic | 10⁻⁹–10⁻¹¹ | pass |
| Doppler width two ways | identity | 10⁻¹⁴ | pass |
| TIPS-2025 Q(T), 10 isotopologues × off-grid T | HAPI `partitionSum` | 10⁻¹³ | pass |
| Isotopologue masses and abundance sums | atomic masses; Σ = 1 | 10⁻⁵; 10⁻⁶ | pass |
| `.par` parsing, SI conversion, error reporting | hand values | exact | pass |
| S(T) scaling | formula | 10⁻¹³ | pass |
| Cross sections, 7 lines, 4 states (1 atm to 1 hPa, self-broadening) | HAPI 1.3.0.0 with CODATA constants | 4·10⁻⁵ local + 10⁻⁶ peak | pass |
| ∫σ dν = S (inside the cut-off) | exact | 10⁻⁶ | pass |
| Pedestal subtraction: constant offset, continuous at the cut | exact | 10⁻¹² | pass |

The HAPI tolerance is set by HAPI's own Voigt routine, which is 2.4·10⁻⁵
from mpmath near line centres for these parameters. HAPI's built-in second
radiation constant (1.4388028 cm K) is 1.8·10⁻⁵ above CODATA. The oracle
script swaps it, and HAPI's pre-2018 Doppler constants, for CODATA values.

Pending (part 2b): real HITRAN lines, MT_CKD continuum, CO₂ wings,
collision-induced absorption, solar spectrum; validation of column fluxes
against line-by-line benchmarks.

## Known limitations
- Voigt profile only (no line mixing, speed dependence, Dicke narrowing).
- Direct summation is O(lines × grid points in their wings). It is fast
  enough for the reference calculations; the fast k-distribution handles
  the per-step cost.
