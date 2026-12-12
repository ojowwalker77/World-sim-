# Model card: spectral rendering and the miniature camera

## Summary
`worldsim-render` turns a world-sim scene into a photograph by solving the
light transport equation spectrally with Monte Carlo path tracing, lit by
the engine's Sun and atmosphere, with materials defined by measured optical
data, through a real thin-lens camera that can photograph the world as a
1:N scale model (the "miniature" or tilt-shift look). It is the visual
layer's reference renderer: offline, CPU, deterministic.

## Governing equations
- **Light transport** (Kajiya 1986): L_o(x, ω_o, λ) = L_e + ∫ f_r(x, ω_i, ω_o, λ) L_i(x, ω_i, λ) cos θ_i dω_i,
  with radiance L in W m⁻² sr⁻¹ nm⁻¹. Solved by path tracing with
  next-event estimation toward the Sun and Russian roulette (unbiased).
- **Spectral sampling**: hero wavelength (Wilkie et al. 2014), four
  wavelengths per path over 380–720 nm. Pixel tristimulus
  (X, Y, Z) = ∫ L(λ) (x̄, ȳ, z̄)(λ) dλ with the CIE 1931 2° observer;
  luminance = K_m Y, K_m = 683 lm W⁻¹ (SI candela definition).
- **Sun**: direction from the USNO low-precision solar position and the
  hour angle (`worldsim_radiation::solar`). Top-of-atmosphere spectrum
  TSIS-1 HSRS × (1 au / R)². Disk of angular radius asin(R_☉ / (R·au)),
  R_☉ = 6.957 × 10⁸ m (IAU 2015 B3), uniform radiance E / Ω.
- **Air**: n(z) = p / (k T) from the U.S. Standard Atmosphere 1976 on a
  sphere of radius 6 371 008.8 m (IUGG mean radius), Rayleigh cross
  section σ(λ) of Bodhaine et al. (1999) at 422.8 ppm CO₂.
  Direct beam T(λ) = exp(−σ(λ) ∫ n ds) along the spherical slant path.
- **Skylight**: single scattering,
  L(ω, λ) = ∫₀^s_top n(s) σ(λ) P(Θ) E₀(λ) exp(−σ(λ)[N_view(s) + N_sun(s)]) ds,
  with the depolarisation-corrected Rayleigh phase function
  P(Θ) = 3[(1 + 3γ) + (1 − γ) cos²Θ] / (16π (1 + 2γ)), γ = ρ / (2 − ρ),
  ρ = 6(F − 1)/(3 + 7F) from the King factor F (Chandrasekhar 1960).
- **Aerosol (haze and dust)**: an AERONET aerosol model, Dubovik et al.
  (2002) Table 1: bimodal lognormal volume size distribution
  dV/d ln r = Σᵢ Cᵢ/(√(2π) σᵢ) exp(−(ln r − ln rᵢ)²/(2σᵢ²)), with rᵢ, Cᵢ
  linear in τ(440) as tabulated, and a complex refractive index n − ik.
  Mie theory (Bohren & Huffman 1983, BHMIE; Wiscombe 1980 term count)
  gives Q_ext, Q_sca and S₁, S₂ per particle; integrating over the size
  distribution gives the column τ_a(λ), single-scattering albedo ω₀(λ) and
  phase function P_a(Θ, λ). Vertical profile exponential with scale height
  H. The direct beam becomes T = exp(−σN − τ_a A), A the aerosol slant
  fraction, and the skylight integrand adds the aerosol term
  ω₀(λ) τ_a(λ) p(z) P_a(Θ, λ), p(z) = e^(−z/H)/H, to the Rayleigh term (both single scattering).
- **Lambertian paints**: f_r = ρ(λ) / π, ρ(λ) a measured ColorChecker patch.
- **Metals**: Cook–Torrance microfacet BRDF with the GGX distribution and
  separable Smith masking (Walter et al. 2007), exact complex Fresnel
  reflectance from n + i k (Johnson & Christy 1972 for gold).
- **Water**: free surface whose facet normals come from the river's
  surface slope ∇η (the fluids crate's shallow-water solver,
  `docs/models/shallow-water-planar.md`, run to steady state through the
  channel and around the bridge piers) plus the wind-wave slopes
  (`docs/models/wind-waves.md`): n ∝ (−∂(η+ζ)/∂x, 1, −∂(η+ζ)/∂z), with unpolarised Fresnel reflectance and
  Snell refraction; radiance scales by (n₁/n₂)² across it; index from
  IAPWS R9-97 evaluated at the IAPWS-95 density at (T, p); Beer–Lambert
  absorption a(λ) of pure water (Pope & Fry 1997) in the volume.
  Sunlight reaching an underwater surface is computed through the flat
  interface: E_beam,water = E_beam,air cos θ_i (1 − R(θ_i)) / cos θ_t, times
  exp(−a ℓ) along the refracted path.
- **Glass panes**: Fresnel reflection with N-BK7 Sellmeier index; the
  transmitted light is absorbed by the (unmodelled) interior.
- **Thin lens**: 1/f = 1/s + 1/v; ray from a point on the aperture disk
  (radius f / 2N) through the image point's position on the focus plane.
  A point at distance z is blurred to c = A f |z − s| / (z (s − f)) on the
  sensor. A camera in front of a 1:N model is simulated by multiplying all
  its lengths by N, which gives the same rays as photographing the model.
- **Exposure** (display): photographic EV₁₀₀, saturation luminance
  1.2 · 2^EV₁₀₀ cd m⁻² (ISO 12232 with q = 0.65), metered so the
  log-average luminance is 18 % grey; Reinhard et al. (2002) extended tone
  curve on luminance; sRGB (IEC 61966-2-1). These map a physical image to
  a screen and do not feed back into any physics.

## Sources
- J. T. Kajiya, "The rendering equation", SIGGRAPH 1986.
- A. Wilkie et al., "Hero wavelength spectral sampling", Comput. Graph. Forum 33(4), 123 (2014).
- CIE 018:2019 / ISO/CIE 11664-1:2019, CIE 1931 standard colorimetric observer (via colour-science 0.4.7).
- IEC 61966-2-1:1999, sRGB.
- USNO, "Approximate solar coordinates", aa.usno.navy.mil/faq/sun_approx (via `worldsim-radiation`).
- Coddington et al., TSIS-1 HSRS, GRL 48 (2021), ESS 10 (2023) (via `worldsim-radiation`).
- Bodhaine, Wood, Dutton & Slusser, J. Atmos. Oceanic Technol. 16, 1854 (1999) (via `worldsim-radiation`).
- U.S. Standard Atmosphere, 1976 (via `worldsim-radiation`).
- S. Chandrasekhar, *Radiative Transfer*, Dover (1960), §I.18.
- H. Moritz, "Geodetic Reference System 1980", J. Geodesy 74, 128 (2000).
- IAU 2015 Resolution B3 (nominal solar radius); IAU 2012 Resolution B2 (au).
- NOAA GML, global annual mean CO₂ 2024 (422.8 ppm).
- IAPWS R9-97, refractive index of water; Harvey et al., J. Phys. Chem. Ref. Data 27, 761 (1998).
- IAPWS-95 via `worldsim-thermo`.
- R. M. Pope & E. S. Fry, Appl. Opt. 36, 8710 (1997), omlc.org table.
- P. B. Johnson & R. W. Christy, Phys. Rev. B 6, 4370 (1972), refractiveindex.info (CC0).
- D. Pascale, BabelColor ColorChecker spectral data (2006).
- SCHOTT N-BK7 data sheet (Sellmeier coefficients).
- B. Walter, S. Marschner, H. Li, K. Torrance, "Microfacet models for refraction through rough surfaces", EGSR 2007.
- M. Born & E. Wolf, *Principles of Optics*, 7th ed., §1.5, §14.2.
- R. T. Held, E. A. Cooper, J. F. O'Brien, M. S. Banks, "Using blur to affect perceived distance and size", ACM TOG 29(2), 19 (2010).
- S. Lagarde & C. de Rousiers, "Moving Frostbite to PBR", SIGGRAPH 2014 course.
- E. Reinhard, M. Stark, P. Shirley, J. Ferwerda, "Photographic tone reproduction for digital images", SIGGRAPH 2002.
- I. Wald, "On fast construction of SAH-based bounding volume hierarchies", IEEE RT 2007.
- O. Dubovik et al., "Variability of absorption and optical properties of key aerosol types observed in worldwide locations", J. Atmos. Sci. 59, 590 (2002), Table 1.
- C. F. Bohren & D. R. Huffman, *Absorption and Scattering of Light by Small Particles*, Wiley (1983), Appendix A (BHMIE).
- W. J. Wiscombe, "Improved Mie scattering algorithms", Appl. Opt. 19, 1505 (1980).
- S. Prahl, miepython 3.4.0 (oracle only, `tools/oracles/render_optics.py`).
- V. T. Chow, *Open-Channel Hydraulics*, McGraw-Hill (1959), Table 5-6 (Manning n), §17-6 (bridge piers).
- O. M. Phillips, *The Dynamics of the Upper Ocean*, 2nd ed., CUP (1977), §3.6 (waves on a current).
- M. O'Neill, PCG random number generators, HMC-CS-2014-0905.

## Parameters
| Symbol | Meaning | Value | Unit | Uncertainty | Source |
| --- | --- | --- | --- | --- | --- |
| R_E | Earth mean radius | 6 371 008.8 | m | — | IUGG / Moritz 2000 |
| z_top | top of model atmosphere | 86 000 | m | — | US Std. Atm. 1976 |
| R_☉ | nominal solar radius | 6.957e8 | m | exact (nominal) | IAU 2015 B3 |
| x_CO₂ | CO₂ mixing ratio | 422.8e-6 | mol/mol | 0.1 ppm | NOAA GML 2024 |
| a(λ) | pure water absorption | table | m⁻¹ | 5–15 % (paper) | Pope & Fry 1997 |
| n + ik | gold optical constants | table | — | ~ few % | Johnson & Christy 1972 |
| ρ(λ) | paint reflectances | ColorChecker | — | chart-to-chart ~1 % | BabelColor 2006 |
| model | aerosol type | Paris urban (default) or GSFC | — | Table 1 std devs | Dubovik 2002 |
| τ(440) | aerosol optical depth | 0.26 (Paris mean) | — | scene/weather input | Dubovik 2002 |
| H | aerosol scale height | 1500 | m | scene input (≈1–2 km boundary layer) | scene definition |
| α | GGX roughness of gilded surfaces | 0.2 | — | material choice | scene definition |

The paints, the gold finish roughness and the geometry are **scene
choices** (what the model is made of), not tuned constants of the physics.

## Validity range
Visible light 380–720 nm. Geometric optics (features ≫ wavelength).
Air with one AERONET aerosol type (or clear) at sea level, Sun above the horizon. Liquid water
0–40 °C at ~1 atm (IAPWS-95 liquid; R9-97 range 261–773 K). Surfaces opaque
except water. Static scenes (one instant).

## Conserved quantities
Energy: no material reflects more than it receives (Fresnel ≤ 1, ρ ≤ 1,
GGX with Smith masking loses energy, never gains). The white-furnace tests
check that closed and open white scenes in a uniform field return exactly
the field's radiance in expectation.

## Numerical method
Monte Carlo integration, error ∝ N^(−1/2) (verified). Slant-path column
densities by the trapezoidal rule on 96 quadratically clustered nodes; sky
radiance tabulated on 48 × 48 (elevation, relative azimuth) × 69
wavelengths, multilinearly interpolated. Pixel filter: box. Random numbers:
PCG32 seeded by pixel index, so images do not depend on the thread count.

## Verification
| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| R9-97 check values | iapws 1.5.5 / release examples | 1e-8 | pass |
| n(λ) of water on IAPWS-95 density, 10–25 °C | iapws 1.5.5 oracle (`tools/oracles/render_optics.py`) | 1e-9 (table 2e-6) | pass |
| Fresnel: normal incidence, Brewster, reciprocity, TIR | Born & Wolf closed forms | 1e-14 | pass |
| Conductor Fresnel: k → 0, gold normal incidence | closed forms | 1e-14 | pass |
| N-BK7 n_F, n_d, n_C | SCHOTT data sheet | 1e-5 | pass |
| CIE 1931: equal-energy white at (1/3, 1/3), ∫ȳ | CIE table property | 1e-3 | pass |
| sRGB matrix maps D65 to white | IEC 61966-2-1 | 1e-3 | pass |
| Vertical air column | hydrostatic p₀ N_A / (M₀ g₀) | 0.5 % | pass |
| Sun direction | `solar::cos_zenith`, hour-angle sign | 1e-12 | pass |
| Direct-beam transmittance, μ = 0.8 | Beer–Lambert, plane-parallel air mass | 4e-4 | pass |
| Zenith sky, Sun at zenith | single scattering closed form E₀ P(0) τ e^(−τ) | 0.2 % | pass |
| Mie Q_ext, Q_sca, g, S₁/S₂ (6 cases, x 0.1–150, absorbing) | miepython 3.4.0 | 1e-9 | pass |
| Paris and GSFC ω₀, g at 440/670 nm | Dubovik 2002 Table 1 retrievals | table std dev | pass |
| Aerosol τ(440) from size distribution, Ångström 440–870 | Table 1 τ(440); 1.2–2.5 | 30 %; range | pass |
| Overhead Sun with haze | exp(−τ_a(λ)) of the Mie optics | 2e-3 | pass |
| Haze reddens low Sun, brightens aureole | qualitative (g ≈ 0.7) | ratios | pass |
| Rayleigh phase normalisation | ∫P dΩ = 1 | 1e-6 | pass |
| Thin lens: sharp at focus, blur diameter, CoC formula | Gaussian optics | 1e-9 | pass |
| Furnace: convex Lambertian ρ = 1, 0.5, 0.18 | ρ L | 4 σ | pass |
| Furnace: lossless water slab over white floor | L | 3 % (finite floor) | pass |
| Monte Carlo convergence | order 0.5 | ± 0.12 | pass |
| River flow: discharge through 4 sections | Q (mass conservation) | 1 % | pass |
| River flow settled after 900 s | surface change 600→900 s | 2 mm | pass |
| Bridge afflux | d'Aubuisson (K = 0.9, Chow 1959 §17-6) | 1–3× | pass (1.5×) |
| Determinism across thread counts | bitwise | exact | pass |

## Known limitations
- **No ozone or multiple scattering in the sky**: skies are too dark near
  the horizon (strongly so with haze, which scatters many times) and
  twilight lacks the ozone blue. Next: O₃ Chappuis band and multiple
  scattering (e.g. precomputed transport).
- **No aerial perspective**: haze acts on the sky and the sunlight but not
  along camera rays inside the scene. At 1:1000 the scene spans ≈1 km, so
  real haze there would add a few % veil; real miniatures sit in clean air.
- **Aerosol is not yet driven by the engine**: τ(440), type and scale
  height are scene inputs; they should come from the atmosphere model's
  boundary-layer height and an aerosol tracer when one exists.
- **River surface height is drawn level**: the flow's surface slope tilts
  the normals, but the water mesh stays at the layout's level (the solver's
  surface differs from it by a few cm, sub-pixel at 1:1000). The flow
  solver has no turbulence closure, so pier wakes come from numerical
  viscosity; its afflux at the bridge is 1.5× d'Aubuisson's estimate.
  Discharge (170 m³/s) and Manning n (0.03) are scene inputs, as is the
  flow direction (west to east).
- **Waves feel only the mean current**: one wave field for the river,
  Doppler-shifted by and grown under the wind relative to the reach-mean
  current; no wave–current refraction or blocking near the piers.
- **Pure water only**: real rivers carry sediment and phytoplankton that
  scatter and absorb; no scattering in the water volume.
- **Caustics through specular chains** after a diffuse bounce (sunlight
  reflected off water onto walls) are not sampled; this loses a little
  light, it never adds any.
- **Single-scattering GGX** loses energy at high roughness (no multiple
  microfacet scattering).
- **No limb darkening** on the solar disk.
- **Hero refraction**: at the water surface only the hero wavelength
  continues (dispersion is real but tiny for water); this adds colour noise,
  not bias.
- **Interiors and artificial lights** are not modelled; windows reflect
  only.
- Geometry is procedural (an invented town), meant as a stand-in until the
  engine's terrain and structures exist.
