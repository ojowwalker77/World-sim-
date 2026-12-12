# Model card: atmospheric radiative transfer (column solvers, part 1)

## Summary
Sunlight and heat radiation in a plane-parallel atmospheric column
(`worldsim-radiation`): black-body emission, Rayleigh scattering by air,
the Sun's position and top-of-atmosphere insolation, a longwave solver for
emission and absorption, a two-stream shortwave solver for multiple
scattering, and the per-column driver that returns heating rates to the
atmosphere core. Gas absorption (HITRAN line-by-line reference and a fast
k-distribution) plugs into the driver's optics traits in part 2; clouds and
aerosols come later.

## Governing equations
**Planck's law** per wavenumber ν̃ (m⁻¹):
B_ν̃(T) = 2hc²ν̃³ / (exp(c₂ν̃/T) − 1), c₂ = hc/k. Band integrals
∫B dν̃ = (2k⁴T⁴/h³c²)[G(x₁) − G(x₂)], G(x) = ∫ₓ^∞ t³/(eᵗ−1) dt, G(0) = π⁴/15,
so π∫B dν̃ = σT⁴.

**Radiative transfer equation** for a plane-parallel, non-scattering
atmosphere (thermal infrared, clear sky), τ the vertical optical depth
increasing downward and μ the zenith cosine:
μ dI/dτ = I − B (upward), −μ dI/dτ = I − B (downward);
F = 2π∫₀¹ Iμ dμ.

**Two-stream equations** for diffuse fluxes with a direct beam
S(τ) = S₀ e^{−τ/μ₀} (horizontal-plane flux):
dF↑/dτ = γ₁F↑ − γ₂F↓ − ωγ₃S/μ₀, dF↓/dτ = γ₂F↑ − γ₁F↓ + ωγ₄S/μ₀,
with γ₁ = 2 − ω(5 + 3g)/4, γ₂ = 3ω(1 − g)/4, γ₃ = (2 − 3gμ₀)/4,
γ₄ = 1 − γ₃ (Zdunkowski PIFM).

**Rayleigh scattering**: σ = 24π³(n² − 1)² / (λ⁴N_s²(n² + 2)²) · F_air,
τ = σ Δp N_A / (m_a g).

**Heating rate** of layer k between half levels k (top) and k+1:
(∂T/∂t)_k = (g/c_p,k)(F_net,k+1 − F_net,k)/(p_k+1 − p_k), F_net = F↑ − F↓.

| Symbol | Meaning | SI unit |
| --- | --- | --- |
| B, I | Planck radiance, radiance (band-integrated) | W m⁻² sr⁻¹ |
| F, S | flux through a horizontal plane | W m⁻² |
| τ | optical depth (vertical) | 1 |
| ω, g | single-scattering albedo, asymmetry parameter | 1 |
| μ, μ₀ | zenith cosine of a stream, of the Sun | 1 |
| n | refractive index of air | 1 |
| N_s | number density of standard air (288.15 K, 1013.25 hPa) | m⁻³ |
| m_a | molar mass of dry air | kg mol⁻¹ |
| p, g, c_p | pressure, gravity, specific heat at constant pressure | Pa, m s⁻², J kg⁻¹ K⁻¹ |

## Sources
- Constants h, c, k, N_A and derived σ, c₂: CODATA 2022 via
  `worldsim-constants`.
- Band integral series: Widger & Woodall, *Bull. Am. Meteorol. Soc.* 57,
  1217–1219 (1976); Bernoulli numbers from Abramowitz & Stegun Table 23.2.
- Rayleigh scattering: Bodhaine, Wood, Dutton & Slusser, *J. Atmos.
  Oceanic Technol.* 16, 1854–1861 (1999), doi:10.1175/1520-0426(1999)016<1854:ORODC>2.0.CO;2
  (PDF read 2026-12-11 from reef.atmos.colostate.edu); refractive index of
  Peck & Reeder, *J. Opt. Soc. Am.* 62, 958 (1972); King factors of Bates,
  *Planet. Space Sci.* 32, 785 (1984).
- Solar position: *The Astronomical Almanac*, p. C5 low-precision formulas,
  as published by USNO at aa.usno.navy.mil/faq/sun_approx (read 2026-12-11).
  Total solar irradiance: IAU 2015 Resolution B3 nominal 1361 W m⁻² (Prša
  et al., *Astron. J.* 152, 41 (2016)); Kopp & Lean, *Geophys. Res. Lett.*
  38, L01706 (2011). Daily insolation: Berger, *J. Atmos. Sci.* 35,
  2362–2367 (1978).
- Linear-in-τ source: Wiscombe, *JQSRT* 16, 637 (1976); Clough, Iacono &
  Moncet, *J. Geophys. Res.* 97, 15761 (1992).
- Two-stream: Meador & Weaver, *J. Atmos. Sci.* 37, 630–643 (1980);
  Zdunkowski, Welch & Korb, *Beitr. Phys. Atmos.* 53, 147–166 (1980); King &
  Harshvardhan, *J. Atmos. Sci.* 43, 784–801 (1986). Implementation choices
  cross-checked against ECMWF ecRad `radiation_two_stream.F90` (Hogan &
  Bozzo, *JAMES* 10, 1990 (2018); Apache-2.0 source read 2026-12-11).
- Delta scaling: Joseph, Wiscombe & Weinman, *J. Atmos. Sci.* 33,
  2452–2459 (1976). Adding: Shonk & Hogan, *J. Climate* 21, 2352 (2008).
- U.S. Standard Atmosphere, 1976, NOAA-S/T 76-1562, Tables 2 and 4.
- Seasons 2024: USNO Earth's Seasons API (aa.usno.navy.mil/api/seasons,
  read 2026-12-11); perihelion/aphelion distances 147 100 632 km and
  152 099 969 km from NASA's thesuntoday.org.

## Parameters
| Symbol | Meaning | Value | Unit | Uncertainty | Source |
| --- | --- | --- | --- | --- | --- |
| S₀ | total solar irradiance at 1 au | 1361 | W m⁻² | ±0.5 measured, ~0.1 % solar cycle | IAU 2015 B3 |
| — | Peck & Reeder dispersion coefficients | 8060.51, 2480990, 132.274, 17455.7, 39.32957 | µm⁻² based | — | Bodhaine eq. 18 |
| — | CO₂ refractivity scaling | 0.54 | 1 | — | Bodhaine eq. 19 |
| F(N₂), F(O₂), F(Ar), F(CO₂) | King factors | 1.034 + 3.17e-4 λ⁻², 1.096 + 1.385e-3 λ⁻² + 1.448e-4 λ⁻⁴, 1.00, 1.15 | 1 | — | Bates 1984 |
| — | dry-air composition | N₂ 78.084, O₂ 20.946, Ar 0.934 | % vol | — | Bodhaine eq. 23 |
| m_a | dry-air molar mass | 15.0556 C + 28.9595 | g mol⁻¹ | — | Bodhaine §4 |
| g₀′, r₀, M₀, R* | 1976 standard's constants | 9.80665, 6356766, 28.9644e-3, 8.31432 | SI | defined | US Std 1976 Table 2 |

## Validity range
- Planck functions: any T > 0 and wavenumber; band integrals to ~10⁻¹⁵.
- Rayleigh: 0.25–1 µm verified against Bodhaine Table 3; the formula of
  Peck & Reeder holds 0.23–1.69 µm. Dry air only; water vapour's (≤ 0.3 %)
  effect on Rayleigh τ is not included.
- Solar position: about 1′ (≈ 25 min of time at equinox) within two
  centuries of 2000; degrades gradually outside 1800–2200.
- Longwave solver: no scattering (clear-sky thermal infrared). Clouds need
  the two-stream longwave path (later).
- Shortwave solver: two-stream approximation; its reflectance and
  absorptance errors relative to exact multiple scattering reach several per
  cent in some regimes (thin, strongly forward-scattering layers, low Sun),
  as tabulated by King & Harshvardhan (1986).
  Gas, cloud and aerosol optics come from the optics traits.
- U.S. Standard Atmosphere: 0–86 km; returns molecular-scale temperature,
  equal to kinetic temperature below 80 km and high by ≤ 0.042 % above.

## Conserved quantities
- Column energy: Σ c_p,k (∂T/∂t)_k Δp_k/g = F_net(surface) − F_net(top) to
  rounding, by construction.
- Shortwave: with ω = 1 the two-stream layer conserves energy exactly
  (R + T = 1); adding preserves it for any column.
- Longwave: isothermal radiation in equilibrium with its surroundings stays
  πB everywhere for any optical depth and surface emissivity.

## Numerical method
- Longwave: per Gauss–Legendre angle μᵢ on (0, 1), exact transfer through
  each half layer with the source linear in τ between the half-level
  source, the layer-temperature source at the optical midpoint, and the
  next half-level source. Using the layer temperature avoids a weakly
  damped two-grid mode (found here in a long relaxation test). Second
  order in layer thickness; default 3 angles (isothermal-slab flux error
  ≤ 2.5·10⁻³ πB; the 1.66 diffusivity angle errs by up to 2.9·10⁻²).
- Shortwave: Meador–Weaver closed forms for each homogeneous layer with the
  denominator rewritten k(1 + e²) + γ₁(1 − e²) and k² = 2(1 − ω)(γ₁ + γ₂)
  so conservative scattering has no cancellation; the direct-beam response
  is built from the particular solution and the diffuse R, T; resonance
  kμ₀ = 1 is avoided with a 10⁻⁹ relative nudge in μ₀. Delta-Eddington
  scaling on by default. Adding method from the surface up, then fluxes
  down.
- Time-mean insolation: exact integral of max(0, cos θ₀) in hour angle with
  declination at mid-interval.
- Column driver: allocation-free with a per-thread `Workspace`;
  `Send + Sync`.

## Verification
| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| π∫B = σT⁴, 3–5772 K | CODATA σ (exact) | 10⁻¹⁴ | pass |
| Band integrals vs Gauss quadrature of B_ν̃ | numerical | 10⁻¹² | pass |
| Peak of B_λ and B_ν | CODATA Wien constants | last printed digit + 10⁻¹⁰ | pass |
| B_λ prefactor | CODATA c₁L | 10⁻⁹ | pass |
| Rayleigh σ, τ (sea level 45° N), King factor at 13 wavelengths | Bodhaine Table 3 | 1.2·10⁻⁴ (5 printed digits) | pass |
| Molar mass of dry air (360 ppm) | Bodhaine Table 1, 28.96491 | 2·10⁻⁵ g mol⁻¹ | pass |
| Equinoxes and solstices 2024 | USNO | 1 h | pass |
| Perihelion/aphelion 2024 distance, date | USNO, NASA | 1.5·10⁻⁴ au, 3 days | pass |
| Time-mean cos θ₀ (sunrise, polar day/night, multi-day) | brute force | 10⁻⁴ fraction, 10⁻⁶ flux | pass |
| Daily mean = Berger 1978; global annual mean = S₀/(4√(1−e²)) | analytic | 10⁻⁹ S₀; 0.05 W m⁻² | pass |
| Isothermal slab emission vs πB(1 − 2E₃(τ)) | exact | 3·10⁻³ (3 angles), 5·10⁻⁷ (32) | pass |
| Source linear in τ, semi-infinite: F = π(a + 2b/3) | exact (Eddington–Barbier) | 10⁻¹³ | pass |
| Quadratic source: convergence in layer thickness | exact integral | order 2 ± 0.1 | pass |
| Isothermal equilibrium preserved, any ε | exact | 10⁻¹⁴ | pass |
| Two-stream closed forms vs RK4 shooting of the ODEs | numerical | 10⁻¹⁰ | pass |
| ω = 1 energy conservation, τ from 10⁻⁶ to 300 | exact | 10⁻¹² | pass |
| Adding N sublayers = one layer | two-stream identity | 10⁻¹³ | pass |
| Pure absorption: Beer–Lambert | exact | 10⁻¹² | pass |
| Grey isothermal column heating vs E₃ formula | exact | 5·10⁻⁷ σT⁴ over layer mass | pass |
| Absorbing shortwave column heating | exact | 10⁻¹² | pass |
| Column energy closure, SW and LW | identity | 10⁻¹² of flux | pass |
| 4000-day radiative relaxation: energy budget; OLR = absorbed SW | identity; equilibrium | steps·ε·E; 10⁻⁶ | pass |
| U.S. Std 1976 base T and p | Table 4 | 10⁻³ K, 2·10⁻⁶ | pass |

Pending (part 2 and 3): clear-sky OLR of the U.S. Standard Atmosphere and
the CO₂-doubling forcing (≈ 3.7 W m⁻²) against line-by-line results, RFMIP
and CIRC benchmark cases.

## Known limitations
- No gas absorption yet: only grey test optics. Real spectra need HITRAN
  line data and a reference solar spectrum (blocked from the cloud network
  until the hosts are allowed).
- Longwave scattering (clouds) not yet supported.
- Broadband surface albedo and emissivity; spectral surface properties later.
- Plane-parallel: no Earth curvature correction for very low Sun (μ₀ ≲ 0.05)
  and no 3-D effects.
- Solar irradiance constant in time (no solar cycle).
