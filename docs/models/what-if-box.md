# Model card: the What If box (live dam-break miniature)

## Summary
An interactive page (`crates/demo/web/`, engine in `crates/demo`, compiled
to WebAssembly) in which a person breaks a dam above the riverside town of
the reference renders, changes the wind, the haze and the time of day, and
watches the engine's flood, light and waves live. It adds no new physics:
it couples models that already have cards and reduces the reference
renderer's light to what a real-time picture can draw, and says where that
reduction is approximate.

## Governing equations
- **Flood**: the planar shallow-water equations with bed slope and Manning
  friction (`shallow-water-planar.md`), on the whole valley.
- **Dam outlet** (dam standing): a sink of Q = 170 m³ s⁻¹ spread over the
  river channel's cells within 16 m upstream of the dam and an equal
  source over those within 16 m downstream, applied by Lie splitting every
  ≤ 0.5 s. Added water carries no momentum.
- **Dam break**: instantaneous removal of the whole dam (bed reset to the
  natural ground), the idealised "instantaneous total failure" of
  dam-break analysis (e.g. Ritter 1892; Stoker 1957, *Water Waves*, §10.8).
- **Light** (`spectral-rendering.md`, `aerosol-optics.md`): per material,
  L_sun = (1/π) ∫ ρ(λ) E_sun(λ) and L_sky = (1/π) ∫ ρ(λ) E_sky(λ) turned to
  linear sRGB through CIE 1931; a lit Lambertian surface shows
  L = L_sun max(0, n·s) V + L_sky E(n)/E(up), with V the Sun's visibility
  (shadow map) and E(n) = ∫ L(ω) max(0, n·ω) dω the irradiance from sky
  and ground (lower hemisphere: the streets, Lambertian, lit by Sun and
  sky), tabulated on a 32 × 16 grid of normals.
- **Exposure**: incident-light meter, EV₁₀₀ = log₂(E_v / C), C = 250 lx s
  (ISO 2720:1974), E_v the horizontal illuminance; display mapping as the
  reference renderer (L_max = 1.2 · 2^EV₁₀₀, Reinhard extended, white 4,
  sRGB).
- **Water surface**: Fresnel reflectance of water (n from IAPWS R9-97 at
  550 nm, 15 °C) of the sky map; sun glint by the Cox & Munk (1954)
  facet model, L = E_sun F p(ζ) / (4 μ_v cos⁴β), with p Gaussian in the
  slopes not resolved by the wave texture (the wind sea's unresolved mean
  square slope plus the variance each mip level averages away); the bed
  seen through the water, lit by the refracted Sun and sky, attenuated by
  Beer–Lambert absorption of pure water (Pope & Fry 1997) along both
  paths, divided by n² on the way out.
- **Wind sea**: the Elfouhaily et al. (1997) spectrum synthesised on a
  16 m periodic patch (`wind-waves.md`), each wave turning at its
  Doppler-shifted frequency on the river's mean current, at the
  simulation's clock.
- **Lens**: a thin lens of focal length f = 50 mm, f/4, on a 36 mm sensor,
  photographing a 1:1000 model: circle of confusion
  c = (f/N) f |d − S| / (d (S − f)) at model-scale distances d, focus S on
  the orbit target, gathered per pixel (scatter as gather).

## Sources
- Chow, *Open-Channel Hydraulics* (1959), Table 5-6 (Manning n).
- ISO 2720:1974, *General purpose photographic exposure meters*.
- Cox & Munk, J. Opt. Soc. Am. 44, 838 (1954).
- Pope & Fry, Appl. Opt. 36, 8710 (1997); IAPWS R9-97; Johnson & Christy,
  Phys. Rev. B 6, 4370 (1972); BabelColor ColorChecker averages; all as
  vendored in `worldsim-render`.
- Elfouhaily, Chapron, Katsaros & Vandemark, JGR 102, 15781 (1997).

## Parameters
| Symbol | Meaning | Value | Unit | Uncertainty | Source |
| --- | --- | --- | --- | --- | --- |
| Q | River discharge | 170 | m³ s⁻¹ | scene choice | reference renders |
| Δx | Solver cell | 4 | m | — | cost (2.5–4× real time in a browser) |
| n | Manning: channel / streets / grass | 0.030 / 0.016 / 0.035 | s m⁻¹ᐟ³ | ±30 % | Chow 1959 |
| η_r | Reservoir level | 12 | m | scene choice | — |
| — | Dam crest | 14 | m | scene choice | — |
| C | Meter calibration | 250 | lx s | — | ISO 2720 |
| τ₄₄₀ | Aerosol optical depth (default) | 0.26 | — | user control | reference renders |

## Validity range
Hydrostatic, depth-averaged flow (wavelength ≫ depth). Near the dam just
after the break and wherever water falls over walls the real flow is not
hydrostatic; the solver keeps mass and momentum but not the vertical
structure. Lighting holds while the Sun is above the horizon; below it the
engine's single-scattering sky fades out and the view goes dark.

## Conserved quantities
Water volume: the valley's volume changes by the boundary inflow alone to
round-off (the outlet moves water within it), tested after the break.

## Numerical method
The solver's own (hydrostatic reconstruction, HLLC, SSP-RK2, implicit
friction); its line sweeps now skip the dry stretches of each grid line,
which changes no result bit (checked on the flood) and makes the valley
run 2.5–4× faster than real time in a browser. The page drives it from a
worker in chunks of about 8 ms and draws every state it reaches.

## Verification
| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| Sunlit white ground, 09:00 and 18:30 | reference path tracer, same sky | 3 % per channel | pass |
| Irradiance map between texels, 7 orientations | direct integration | 2 % | pass |
| Exposure | log₂(E_v/2.5) | 1e-12 | pass |
| Water volume through the break | boundary inflow | 1e-9 relative | pass |
| Shipped settled river | Q under the bridge = 170 m³ s⁻¹; levels over 60 s | 5 %; river 5 cm, reservoir 10 cm (seiche) | pass |
| Solver dry-stretch skipping | previous solver, dam break, 20 s | bit-identical | checked once (not a CI test) |

## Known limitations
- The spillway was dropped: the solver's hydrostatic reconstruction lets
  far too little water over a 16 m vertical drop (a 6 cm film at the
  brink instead of critical depth; a known weakness of the method for
  steps much higher than the depth, Delestre et al. 2012). The outlet
  replaces it before the break.
- The dam fails whole and at once; real breaches grow over minutes.
- Wind raises waves but does not push the water (no wind stress yet).
- The waves use one spectrum (river depth, 800 m fetch) and the mean
  current everywhere, also on the reservoir and the flood.
- Floodwater is clear: no sediment, no foam; water reflects the sky only,
  not the houses; no light bounces between walls (only the ground's
  bounce into the irradiance); no Moon, stars or lamps.
- Trees and the bridge deck do not touch the flow; obstacles are resolved
  on 4 m cells.
- The box's edges are the simulation's: water enters through the west
  wall at the river's discharge and leaves through the east wall at the
  town's normal level.
- The depth-of-field blur is capped at 2 % of the image width.
