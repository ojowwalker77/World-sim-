# Model card: wind waves on water (Elfouhaily spectrum, linear waves)

## Summary
`worldsim_render::waves` gives a water surface its wind-driven waves: the
unified directional wave spectrum of Elfouhaily et al. (1997) for a given
10-m wind speed and fetch, realised as a field of random-phase linear
capillary–gravity waves that evolve in time with their dispersion relation.
The renderer uses the surface slopes to reflect and refract light.

## Governing equations
- Directional elevation spectrum (eqs. 30–32, 40, 41, 45, 49, 57):
  Ψ(k, φ) = k⁻⁴ (B_l + B_h) [1 + Δ(k) cos 2φ] / (2π), with
  B_l = ½ α_p (c_p/c) F_p, F_p = L_PM J_p exp[−Ω/√10 (√(k/k_p) − 1)],
  B_h = ½ α_m (c_m/c) F_m, F_m = L_PM J_p exp[−¼ (k/k_m − 1)²],
  L_PM = exp[−5/4 (k_p/k)²], J_p = γ^Γ, Γ = exp[−(√(k/k_p) − 1)² / (2σ²)],
  γ = 1.7 (Ω ≤ 1) or 1.7 + 6 log₁₀ Ω (1 < Ω < 5), σ = 0.08 (1 + 4 Ω⁻³),
  α_p = 6 × 10⁻³ √Ω, α_m = 10⁻²[1 + ln(u*/c_m)] (u* < c_m) or
  10⁻²[1 + 3 ln(u*/c_m)], Δ = tanh[ln2/4 + 4 (c/c_p)^2.5 + 0.13 (u*/c_m)(c_m/c)^2.5].
- Inverse wave age from fetch x (eq. 37): Ω = 0.84 tanh[(X/2.2 × 10⁴)^0.4]^(−0.75),
  X = g x / U₁₀²; k_p = g Ω² / U₁₀².
- Friction velocity: U₁₀ = (u*/κ) ln(10 m / z₀), κ = 0.40 (eq. 60), with
  z₀ = 3.7 × 10⁻⁵ (U₁₀²/g)(U₁₀/c_p)^0.9 (Donelan et al. 1993; eq. 66).
- Phase speed c(k) = √((g/k)(1 + (k/k_m)²)), k_m = √(ρ g / σ_s), c_m = √(2g/k_m) (eqs. 24, 59).
- Time evolution: each component moves with ω² = (g k + σ_s k³/ρ) tanh(k h)
  (Lamb, *Hydrodynamics*, §267), h the water depth.
- Realisation: on a periodic L × L patch, N × N modes; mode k (downwind
  half-plane) has a complex Gaussian amplitude with E|H|² = Ψ Δk²; the slope
  field ∇h = Σ i k H e^{i(k·x − ωt)} + c.c. comes from one 2-D FFT.
  Waves the grid cannot hold (k beyond Nyquist, or outside the square) are
  added as independent Gaussian slopes with the spectrum's remaining
  mean-square slope (along and across the wind), so the total slope variance
  equals the spectrum's.
- Water density from IAPWS-95; surface tension σ_s = B τ^μ (1 + b τ),
  τ = 1 − T/647.096 K, B = 235.8 mN m⁻¹, b = −0.625, μ = 1.256 (IAPWS R1-76(2014)).

## Sources
- T. Elfouhaily, B. Chapron, K. Katsaros, D. Vandemark, "A unified directional
  spectrum for long and short wind-driven waves", J. Geophys. Res. 102(C7),
  15781–15796 (1997), doi:10.1029/97JC00467 (read from archimer.ifremer.fr,
  doc 00091/20226, 2026-12-12).
- Eq. 41 erratum (factor L_PM J_p in F_m): C. D. Mobley, Ocean Optics Web
  Book, "Wave variance spectra: examples". Without it S(k) diverges as k → 0.
- M. A. Donelan, F. W. Dobson, S. D. Smith, R. J. Anderson, "On the
  dependence of sea surface roughness on wave development", J. Phys.
  Oceanogr. 23, 2143 (1993).
- C. Cox & W. Munk, "Measurement of the roughness of the sea surface from
  photographs of the sun's glitter", J. Opt. Soc. Am. 44, 838 (1954).
- IAPWS R1-76(2014), surface tension of ordinary water substance.
- H. Lamb, *Hydrodynamics*, 6th ed. (1932), §267.
- J. Tessendorf, "Simulating ocean water", SIGGRAPH course notes (2001).

## Parameters
| Symbol | Meaning | Value | Unit | Source |
| --- | --- | --- | --- | --- |
| κ | von Kármán constant | 0.40 | — | Elfouhaily eq. 60 |
| X₀ | fetch scale | 2.2 × 10⁴ | — | eq. 37 |
| a_p | long-wave spreading | 4 | — | eq. 59 |
| U₁₀, x | wind and fetch | scene inputs | m s⁻¹, m | scene (until the atmosphere supplies wind) |

## Validity range
Wind-driven seas 0.84 ≤ Ω ≤ 5 (the spectrum's range), U₁₀ ≳ 2 m s⁻¹,
clean surfaces (no surfactant slicks), linear waves (small slopes), deep
water for the spectrum's shape (k h ≳ 1; the dispersion relation itself holds
at any depth). No breaking, no whitecaps.

## Conserved quantities
Linear waves conserve energy exactly: amplitudes are fixed and only phases
advance, so the elevation and slope variances are constant in time.

## Numerical method
Radix-2 FFT on an N × N grid (L = 16 m, N = 1024 in the diorama: 1.6-cm
cells, k up to 201 rad m⁻¹). Spectral moments by the midpoint rule on 4000
log-spaced wavenumbers from 10⁻⁴ to 2 × 10⁴ rad m⁻¹.

## Verification
| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| Surface tension | iapws 1.5.5 (R1-76) | 1e-12 rel | pass |
| k_m, c_m, minimum phase speed | paper: 370 rad/m, 0.23 m/s | 1 % | pass |
| Deep and shallow dispersion limits | √(gk), k√(gh) | 1e-4 | pass |
| u* at U₁₀ = 10 m/s, Ω = 0.84 | paper Fig. 11: 0.38 m/s | 3 % | pass |
| H_s vs fetch law (4 sea states) | paper eq. 38 | 10 % | pass |
| Total mss at 8–12 m/s | Cox & Munk (1954) clean surface | 15 % | pass |
| Up/crosswind mss difference, 8–12 m/s | eq. 58 | 30 % | pass |
| Realised + unresolved slope variance | spectrum mss | exact budget; 10 % one realisation; 3 % sampled | pass |
| Time evolution | correlation drops then recovers over a peak period; deterministic | — | pass |

## Known limitations
- **No current**: waves do not feel the river's flow (no Doppler shift, no
  wave–current refraction) until the planar shallow-water solver is
  connected. The wind is a scene input until the atmosphere supplies it.
- The spectrum was built for the open ocean; a river's narrow, sheltered
  channel is represented only through the fetch.
- Mean-square slopes are 10–15 % above Cox & Munk's clean-surface fit, and
  the up/crosswind asymmetry is up to 2× eq. 58's linear fit at light wind
  (5 m/s).
- Unresolved waves are drawn as independent Gaussian slopes per sample
  (area-weighted facets, no masking); a facet hidden from the ray falls back
  to the mean surface, and a ray sent into the surface is mirrored in the
  mean plane.
- The patch repeats every 16 m (≈ 50 pixels in the diorama views).
- Underwater sunlight still enters through the mean (flat) surface: no
  wave caustics on the river bed.
