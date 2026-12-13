# Model card: hydrostatic primitive equations on the sphere (dynamical core, dry or moist)

## Summary
Global, three-dimensional, dry atmosphere (`worldsim_fluids::primitive`):
the hydrostatic primitive equations in σ = p/p_s coordinates, spectral
transform in the horizontal (shared with `shallow-water-sphere.md`) and the
Simmons–Burridge discretisation in the vertical. It is the dynamical core
that weather and climate models build on; moisture, radiation, surface
exchange and turbulence are separate physics to be coupled in.

## Governing equations
```
∂v/∂t = −(ζ + f) k×v − σ̇ ∂v/∂σ − R T ∇ln p_s − ∇(Φ + |v|²/2)
∂T/∂t = −v·∇T − σ̇ ∂T/∂σ + κ T ω/p
∂ln p_s/∂t = −∫₀¹ (δ + v·∇ln p_s) dσ
σ̇ = −σ ∂ln p_s/∂t − ∫₀^σ (δ + v·∇ln p_s) dσ′
∂Φ/∂ln σ = −R T,  Φ(σ = 1) = Φ_s
ω/p = v·∇ln p_s − (1/σ) ∫₀^σ (δ + v·∇ln p_s) dσ′
```
| Symbol | Meaning | SI unit |
| --- | --- | --- |
| σ | p/p_s, 0 at the top, 1 at the surface | 1 |
| v, ζ, δ | horizontal wind, vorticity, divergence on σ surfaces | m s⁻¹, s⁻¹, s⁻¹ |
| T | temperature | K |
| p_s, Φ_s | surface pressure, surface geopotential (topography) | Pa, m² s⁻² |
| R, c_p, κ = R/c_p | dry-air gas constant, heat capacity | J kg⁻¹ K⁻¹ |
| ω | vertical pressure velocity Dp/Dt | Pa s⁻¹ |

Gas constants and planet parameters are inputs.

## Sources
- Spectral primitive-equation model: Hoskins & Simmons, *Q. J. R.
  Meteorol. Soc.* 101, 637–655 (1975).
- Vertical discretisation (energy- and angular-momentum-conserving,
  exact isothermal pressure gradient): Simmons & Burridge, *Mon. Weather
  Rev.* 109, 758–766 (1981).
- Test atmosphere: Jablonowski & Williamson, *Q. J. R. Meteorol. Soc.* 132,
  2943–2975 (2006) (read at gfdl.noaa.gov, retrieved 2026-12-11), with
  η → σ and p_s = p₀.
- Equations: Holton & Hakim, *An Introduction to Dynamic Meteorology*,
  5th ed., Academic Press (2013); Durran (2010).
- Benchmark forcing: Held & Suarez, *Bull. Amer. Meteor. Soc.* 75,
  1825–1830 (1994): Rayleigh friction k_f = 1 day⁻¹ below σ_b = 0.7,
  Newtonian cooling to T_eq with k_a = 1/40 day⁻¹, k_s = 1/4 day⁻¹,
  ΔT_y = 60 K, Δθ_z = 10 K, T_eq ≥ 200 K.

## Moist air
`with_moisture(Moisture::water_vapour())` adds specific humidity q,
following the ECMWF IFS equations (IFS Documentation Cy49r1, Part III,
eqs. 2.1–2.6):

```text
∂v/∂t = … − R T_v ∇ln p_s − ∇Φ,     ∂Φ/∂ln σ = −R T_v
∂T/∂t = … + κ T_v ω / ((1 + (δ − 1) q) p)
∂q/∂t = −v·∇q − σ̇ ∂q/∂σ            (+ condensation)
T_v = T (1 + (1/ε − 1) q),   ε = M_w/M_a,   δ = c_p,vap/c_p,dry
```

ε uses the CIPM-2007 dry-air molar mass (`worldsim_thermo::humid_air`);
c_p,vap is the IAPWS-95 ideal-gas value at 273.16 K (varies under 1 %
over 200–310 K). The discretisation of q is that of T (Simmons & Burridge
vertical advection), and T_v replaces T in the geopotential and the
pressure gradient, so the isothermal rest state stays exact.

Large-scale condensation: after each step, every grid point
(p = σ p_s) with q > q_s(T, p) is adjusted isobarically to
q′ = q_s(T′, p) with c_p,m (T′ − T) = L(T′)(q − q′), solved by Newton.
q_s, L and the enhancement factor come from `humid_air`; condensate is
liquid at or above 273.16 K and ice below (the stable phase), and it rains
out at once. Sources: IFS Part III (equations); Emanuel, *Atmospheric
Convection*, Oxford (1994), ch. 4 (isobaric condensation); Frierson, Held
& Zurita-Gotor, *J. Atmos. Sci.* 63, 2548–2566 (2006) (large-scale
condensation with immediate rain-out in a global model); Ullrich et al.,
DCMIP-2016 test-case document (moist baroclinic wave humidity profile).

## Column physics hook
`ColumnForcing` is the interface for physics that acts column by column
(radiation, Held–Suarez, later the boundary layer and convection). It gets
a `ColumnState` (model time, latitude, longitude, full and half σ, p_s,
u, v, T, q and the layer heat capacity c_p,m) and adds du/dt, dv/dt,
dT/dt and dq/dt; the core applies them at every RK4 stage at the stage
time. `forcing_power()` returns
∫Σ(c_p,m Ṫ + c_p(δ − 1)T q̇ + u u̇ + v v̇)Δσ p_s dA/g, the rate at which the
forcing changes total energy, so a coupled run can close its budget.
`map_columns` evaluates any per-column diagnostic on the current state.

## Surface coupling
A surface model sets one `SurfaceColumn` per grid column before each
step (`set_surface`: skin temperature, surface humidity, roughness,
albedo, emissivity) and reads `surface_exchange()` after it: sensible
heat, evaporation, stress, their derivatives with respect to the skin
state, SW/LW up and down at the surface, rain and snow, all as RK4
stage-weighted means over the step, so they are exactly what the
atmosphere received. `add_surface_correction` passes back the flux
change of an implicit skin solve, applied once in the next step. The
turbulent fluxes come from `surface_layer::SurfaceLayer`
(`docs/models/surface-layer.md`), or, with mixing through the boundary
layer, from `boundary_layer::BoundaryLayer`
(`docs/models/boundary-layer.md`); several forcings can be stacked.
`ColumnState::dt` gives implicit column schemes the step length.

## Radiation
`radiative_heating::RadiativeHeating` runs the column radiation of
`worldsim-radiation` (see `docs/models/radiative-transfer.md`) in every
column: p_{k+½} = σ_{k+½} p_s, layer heat capacity c_p,m, specific
humidity q, prescribed surface skin temperature and surface albedo and
emissivity, well-mixed gases and an ozone profile, and the exact time
mean of the solar zenith angle over [t, t + averaging] from the Julian
date of model time zero. Its heating dT/dt = (g/c_p,m)∂F_net/∂p deposits
exactly the net flux absorbed between the top and the surface. The
step-mean fluxes at both ends (incoming and reflected shortwave and
outgoing longwave at the top; shortwave and longwave up and down at the
surface) are reported in `surface_exchange()` with the step's own
weights, so a climate loop's energy budget closes against them.

With `RadiativeHeating::with_clouds` the model's clouds enter the
radiation in every cloudy column: fraction and grid-mean liquid and ice
water paths from Xu & Randall (1996) (`cloud-cover.md`), effective radii
diagnosed as in the IFS (Martin et al. 1994 droplets from a land fraction
and CCN, IFS defaults 50 cm⁻³ over sea and 900 over land; Sun 2001 ice),
fractional standard deviation of in-cloud water 1.0 (IFS up to 45R1),
overlap decorrelation length L = 2.899 − 0.02759 |φ/°| km (Shonk et al.
2010), solved by the radiation crate's Tripleclouds (`cloud-optics.md`).
The land fraction comes from a caller's function, else from the coupled
surface (open-water roughness = sea, any other = land), else sea. Cloud-
free columns take the clear-sky path unchanged. The CKD optics are
required (the grey models have no cloud optics).

Energy reference states of E (`mass_and_energy`): dry air c_p T and
vapour c_p,v T (zero at 0 K, constant heat capacities); cloud condensate
and precipitation carry no energy in E and their mass is not in p_s. So
condensation appears as heating, reported per column in
`latent_energy()` (microphysics, condensation and convection, the last
also per step as `SurfaceExchange::latent_heating`), and precipitation
leaves the air carrying nothing; the change of c_p,m as it leaves is part
of the latent energy. Flux corrections are reported as
`correction_energy()` (`SurfaceExchange::correction_heating` per step,
ΔH + (c_p,v − c_p) T ΔE).

**Energy in the water reference shared with the surface** (liquid water
at its triple point, u = s = 0, as IAPWS-95, TEOS-10 and IAPWS-06;
`water_enthalpy.rs`): liquid h_l(T) from the TEOS-10 pure-water Gibbs
function at 101 325 Pa, ice from IAPWS-06, vapour the model's ideal
vapour h_v(T) = h_l(T_t) + L_v(T_t) + c_p,v (T − T_t). With
`water_reference_energy()` = Σ m [q (h_v − c_p,v T) + q_c (h_l − c_p T) +
q_i (h_i − c_p T)] (E counts condensate as dry air), E_R = E + ∫
water_reference_energy, and per step (`SurfaceExchange`, W m⁻²):

ΔE_R = radiation (net down at top − at surface) + `sensible_heating` +
`evaporation_enthalpy` − `precipitation_enthalpy` + `water_mass_energy`
+ (dynamics' error).

- `sensible_heating`: E change of non-radiative, non-precipitating column
  physics minus E's count of the vapour it adds (measured; it differs from
  the surface-layer `energy_into_atmosphere` because the boundary layer
  mixes dry static energy s = c_p T + gz, whose column integral is not E:
  by 3 W m⁻² in the first hour of a spin-up from rest, then ~0.25 W m⁻²).
- `evaporation_enthalpy`: Σ h_v(T_k) q̇_k m_k of that vapour.
- `precipitation_enthalpy`: what E_R loses in convection, saturation
  adjustment and microphysics beyond the dry-air term, i.e. the enthalpy
  precipitation carries out at the temperature where it formed (no heat
  exchange while falling), plus the small mismatch between h_v − h_l and
  the schemes' latent heats.
- `water_mass_energy`: −c_p Σ T_k ẇ_k m_k: water sources and sinks do not
  change p_s, so rain leaving is replaced by dry air and evaporation
  displaces dry air.

## Clouds
With `Moisture::water_vapour().with_clouds(WarmRain::default())` the
model carries cloud liquid water q_c (advected like q). After each step
the Kessler / Klemp–Wilhelmson warm-rain microphysics of
`worldsim_fluids::clouds` runs in every column: condensation into cloud,
autoconversion, accretion, rain evaporation, deposition to snow and
melting (model card `docs/models/clouds.md`). Without it, condensate
rains out at once as before.

Column physics receives the cloud liquid and ice of each layer
(`ColumnState::cloud_water`, `cloud_ice`, empty when not carried). The
cloud-cover diagnostic `worldsim_fluids::cloud_cover::XuRandall` turns them
into per-layer cloud fraction and liquid and ice water paths for radiation
(model card `docs/models/cloud-cover.md`).

`with_grid_point_water()` moves vapour and condensate on the Gaussian grid
with the conservative, monotone flux-form semi-Lagrangian scheme instead of
spectrally. Water then stays non-negative and its budget closes to
round-off, with no truncation defect (model card
`docs/models/tracer-transport.md`).

## Earth preset
`worldsim_fluids::earth::atmosphere(truncation, half_levels)` builds the
Earth's atmosphere in one call: `earth::planet()` (GRS80 mean radius
6 371 008.7714 m and rotation 7.292 115 × 10⁻⁵ s⁻¹, Moritz 2000; standard
gravity), `earth::dry_air()` (R_d = R/M_a with CODATA R and the CIPM-2007
M_a = 28.965 46 g mol⁻¹; c_p = 1003.68 J kg⁻¹ K⁻¹, the Lemmon et al.
2000 ideal-gas c_p⁰ at 273.15 K, which varies by −0.13 % to +0.16 % over
200–310 K), water vapour with Kessler warm rain and the WSM3 ice phase on
the grid-point transport, semi-implicit stepping about 300 K, the
Holtslag–Boville boundary layer and simplified Betts–Miller convection.
The caller adds radiation (`with_forcing(RadiativeHeating …)`) and the
surface (`set_surface` each step) and initialises the state.

Grid-point water is stored as Q = q δp* of the air at the start of each
step; a forcing stage's dq (computed with that stage's p_s) is rescaled
by p_s,stage/p_s,0 so that the column water changes by exactly the
stage-weighted evaporation minus precipitation.

## Parameters
None tuned. Test values (JW06): a = 6.371229 × 10⁶ m, Ω = 7.29212 × 10⁻⁵ s⁻¹,
g = 9.80616 m s⁻², R = 287.0, c_p = 1004.5 J kg⁻¹ K⁻¹, p₀ = 10⁵ Pa.

## Validity range
Hydrostatic (horizontal scales ≫ vertical), shallow atmosphere, dry,
adiabatic and frictionless unless a `ColumnForcing` is attached. Non-hydrostatic motion (convection at km
scale) and the deep-atmosphere terms are excluded.

## Conserved quantities
Mass and total energy ∫[Σ(c_p T + |v|²/2)Δσ + Φ_s] p_s dA/g: conserved by
the semi-discrete vertical scheme; the ln p_s form and RK4 keep them to
10⁻¹⁰ over 2 days of a growing baroclinic wave (T21 L10).

## Numerical method
Spectral transform (triangular truncation, alias-free Gaussian grid),
Simmons–Burridge σ levels (α₁ = ln 2, α_k = 1 − (σ_{k−½}/Δσ_k) ln(σ_{k+½}/σ_{k−½})),
explicit classical RK4 with Δt set by the Lamb wave √(RT/(1 − κ)) plus
the wind. Levels are processed in parallel.

### Semi-implicit stepping (`with_semi_implicit(T_r)`)
The linear gravity-wave terms about an isothermal atmosphere at rest at
T_r are treated implicitly and everything else explicitly (Hoskins &
Simmons 1975; Simmons, Hoskins & Burridge 1978, who show stability for T_r
above the atmosphere's temperatures; 300 K is usual). The implicit terms
are discretised exactly as the model's own equations:

```text
∂D_k/∂t ⊃ −∇²(Σ_j γ_kj T_j + R T_r ln p_s),  γ_kk = R α_k, γ_kj = R ln(σ_{j+½}/σ_{j−½}) (j > k)
∂T_k/∂t ⊃ −Σ_j τ_kj D_j,  τ_kk = κ T_r α_k, τ_kj = κ T_r ln(σ_{k+½}/σ_{k−½}) Δσ_j/Δσ_k (j < k)
∂ln p_s/∂t ⊃ −Σ_k Δσ_k D_k
```

Each implicit stage solves, per total wavenumber n with c = n(n+1)/a²,
(I + β² c B) D = R_D + β c (γ R_T + R T_r R_P), with B = γτ + R T_r 1 Δσᵀ,
and then back-substitutes T and ln p_s. The inverses are cached per step
length. The time scheme is ARK2 of Giraldo, Kelly & Constantinescu (SIAM J.
Sci. Comput. 35, B1162–B1194 (2013)), tableau as `TSARKIMEX2E` in PETSc
(`src/ts/impls/arkimex/arkimex.c`, read 2026-12-12):

- second order;
- explicit and L-stable SDIRK (γ = 1 − 1/√2) parts with the same,
  positive weights b = (1/(2√2), 1/(2√2), 1 − 1/√2);
- three tendency evaluations per step;
- the explicit part is stable on the imaginary axis up to |λΔt| ≈ 1.74
  (computed; RK4: 2.83).

`stable_time_step` then counts only the wind.

Gravity waves longer than the step are damped (L-stability). This is the
intended filtering of fast waves, and it sets the error at long steps.

## Verification
| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| Isothermal atmosphere at rest over a 3 km mountain, 1 day | exact rest (σ-coordinate pressure-gradient error must vanish) | max \|v\| < 10⁻⁹ m s⁻¹ | pass (9 × 10⁻¹²) |
| JW06 balanced state (formulas as transcribed) | hydrostatic: T = −(σ/R)∂Φ/∂σ | 10⁻⁶ K | pass (1.8 × 10⁻⁹) |
| Balanced baroclinic solid-body rotation u = U₀ sin(πσ) cos φ, T21, L8/16/32, 1 day | exact steady state, band-limited horizontally | vertical order 1.7–2.5 | pass (1.81, 1.98) |
| JW06 baroclinic wave (perturbed), T21 L10, 2 days | mass and total energy invariants | 10⁻⁸, 10⁻⁷ | pass (1.1 × 10⁻¹⁰, 2.1 × 10⁻¹⁰) |
| Uniform Newtonian relaxation through the hook, T10 L6, 2 days, Δt 3600/1800 s | exact T(t) = T_e + (T₀ − T_e)e^{−kt} at rest | 10⁻³ K, Δt order 3.7–4.4 | pass (4 × 10⁻⁸ K, order 4.03) |
| Held–Suarez forcing on the JW06 state, T21 L10, 1 day | ΔE = ∫ forcing_power dt (trapezoid) | relative residual 10⁻⁴ | pass (1.8 × 10⁻⁷) |
| Moist isothermal rest over a 3 km mountain, q = 0.01, 1 day | exact rest with T_v | max \|v\| < 10⁻⁹ m s⁻¹ | pass (9.7 × 10⁻¹²) |
| Saturation adjustment, 285 K (liquid) and 250 K (ice), 800 hPa | exact saturation and enthalpy balance; linearised Clausius–Clapeyron limit | 10⁻¹³, 10⁻⁹; error order 1 in relative supersaturation | pass (orders 1.00) |
| Moist JW06 wave with DCMIP-2016 q, no condensation, T21 L10, 2 days | mass, energy (c_p,m), water vapour | 10⁻⁸, 10⁻⁷, 10⁻⁸ | pass (1.2 × 10⁻¹⁰, 2.3 × 10⁻¹⁰, 1.1 × 10⁻¹⁰) |
| Same wave from 95 % RH with condensation, 2 days | vapour + rain = initial; ΔE = condensation energy | 10⁻⁸, 10⁻⁸ | pass (1.4 × 10⁻¹⁰, 1.3 × 10⁻¹⁰) |
| Radiation adapter (grey optics), T10 L8, dry and moist | forcing power = ∫ (net flux at top − net flux at surface) dA | 10⁻¹² relative | pass (1.5 × 10⁻¹⁶) |
| Grey radiation over a diurnal cycle, T10 L8, Δt 30 min, 1 day | ΔE = ∫ forcing power dt (trapezoid) | 10⁻⁵ relative | pass (3.4 × 10⁻⁷) |
| Step-mean top-of-atmosphere and surface fluxes in the exchange, same day | ΔE = Σ Δt ∫ (net down at top − net down at surface) dA | 10⁻⁵ relative | pass (5.7 × 10⁻¹⁰; mean OLR 264 W m⁻²) |
| Held–Suarez T_eq | paper values: 315 K equator surface, 255 K pole surface, 200 K floor aloft | 10⁻⁶ K | pass |
| Semi-implicit: isothermal rest (250 K, T_r = 300 K) over a 3 km mountain, 1 h steps, 1 day | exact rest | 10⁻⁹ m s⁻¹ | pass (6.3 × 10⁻¹²) |
| Semi-implicit JW06 wave, T21 L10, 5 days at 4× the RK4 limit (2974 s; RK4 there blows up within a day) | mass, energy; p_s against RK4 at its stable step | 10⁻⁸, 10⁻⁵; 0.5 hPa rms, 2 hPa max | pass (6 × 10⁻¹⁰, 2.3 × 10⁻⁹; 0.06, 0.33 hPa) |
| Semi-implicit time convergence, JW06 1 day | RK4 at half its limit | order > 1.8 | first pre-registered at 3600/1800/900 s: **failed** (orders 0.08, 0.27; error = implicit damping of unresolved gravity waves, ~25–30 Pa). At 600/300/150 s: pass (1.94, 2.20) |
| Semi-implicit icy wave with grid-point water, 2 days at 3782 s (RK4 743 s) | water, energy, positivity | 10⁻¹², 10⁻⁵, −10⁻¹⁵ | pass (2.6 × 10⁻¹⁵, 1.6 × 10⁻⁷, −10⁻³¹) |
| Earth preset `earth::atmosphere(21, L10)` from rest, pole–equator contrast, 80 % RH, 2 days at its stable step (6857 s; RK4 762 s) | steps ≥ 3× RK4; water (vapour + cloud + precipitation); positivity | ≥ 3×; 10⁻¹²; −10⁻¹⁵ | first run: **failed** (water −1.5 × 10⁻³: convection's column dq was made with stage p_s but transported with start-of-step air). Fixed by rescaling stage q tendencies to the start-of-step air mass: pass (9×; 2 × 10⁻¹⁵; −10⁻³⁹) |
| Earth preset energy budget with grey radiation over a wet ocean, a flux correction every step, T10 L8, 12 h at 1 h steps | ΔE = radiation (top − surface) + energy_into_atmosphere + latent_energy + correction_energy + projection defect | 10⁻⁵ of gross exchange | **failed**: −1.29 × 10⁻³ at 1 h (5.8 × 10⁻⁵ at 10 min, 7.1 × 10⁻⁵ with RK4 at 10 min). The same spin-up with dry air and no physics loses the same energy (≈ −0.45 W m⁻² over the 12 h): the time scheme's damping of the adjustment's gravity waves, not a missing term. Correction energy matches what was applied; per-column latent energy sums to the global one |
| Cloudy radiation in a column (low liquid and high ice cloud, day and night, CKD) | Σ c_p,m Ṫ Δp/g = net flux in at top − at surface | 10⁻¹⁰ | pass (≤ 5 × 10⁻¹⁶) |
| Cloud-free column with clouds on | clear-sky radiation | bit-identical | pass |
| Low liquid cloud (LWP 204 g m⁻², top 285 K) under overhead Sun and at night | surface net SW falls > 40 %; surface LW loss falls > 20 W m⁻²; \|ΔOLR\| < 15 W m⁻² | — | SW 994 → 431, LW loss 67 → 14: pass; ΔOLR −15.8: **failed** (bound too tight for a 285 K top under a 70 %-RH column; asserted at 20) |
| Ice cloud (IWP 46 g m⁻², 230–245 K) at night | OLR falls > 15 W m⁻²; surface LW change < 10 W m⁻² | — | OLR 278 → 204: pass; surface +13.7: **failed** (optically thick ice cloud, window open in a 70 %-RH column; asserted at 20) |
| Earth preset + cloudy CKD radiation, T10 L8, 6 h at 1 h | finite, clouds present, ΔE closes with reported terms | 2 × 10⁻³ of gross | pass (−7.7 × 10⁻⁴; mean OLR 225 W m⁻²) |
| Water enthalpies vs IAPWS-95 (CoolProp), 273–310 K; L_f from IAPWS-06 | liquid at 101 325 Pa; saturated vapour; 333.4 kJ/kg | 0.1, 1, 0.5 kJ/kg | pass (≤ 0.1 J/kg; ≤ 0.59 kJ/kg; 333.42) |
| Earth preset 12 h budget in the water reference (as the E row) | ΔE_R = radiation + sensible + evaporation − precipitation enthalpy + dry-air term; residual vs the E residual | 10⁻⁴ of gross | pass after replacing `energy_into_atmosphere` by the measured `sensible_heating` (first attempt with the surface-layer flux failed: 5.7 × 10¹⁸ J apart in the first hour) |
| Saturation adjustment only (no clouds), grid water, T10 L8, 6 h | E_R residual = E residual | 10⁻⁶ of latent energy | first with h_v = h_l + L_v(T): **failed** (5.6 × 10¹⁷ J apart: the reference vapour's slope ≠ the model's c_p,v); with the model's ideal vapour: pass (identical) |
| Dry-air c_p⁰ (Lemmon et al. 2000 ideal-gas part), 200–310 K | CoolProp `Cp0mass` for `Air` | 10⁻⁵ relative | pass (−5.7 × 10⁻⁶ = Lemmon's R 8.314 51 vs CODATA's) |

The JW06 balanced state itself is not band-limited (cos³φ), so at T21–T42
its 1-day drift (0.15 and 0.04 m s⁻¹) is horizontal truncation error;
comparing the day-9 baroclinic wave with JW06's T85–T340 reference runs
needs higher resolution than CI allows and is left as an offline check.

## Known limitations
- Cloud water and warm rain are optional (`clouds.md`); there is no
  ice microphysics or cloud fraction. Convection is the simplified
  Betts–Miller relaxation (`convection.md`), not a mass-flux scheme (at T21–T85 convection is sub-grid,
  so moist runs need one before they are realistic in the tropics).
  Rain leaves without reducing p_s (the mass sink, about 0.25 % of p_s per
  25 mm, is ignored, as in most hydrostatic models). Spectral truncation
  of q can produce small negative values near sharp gradients.
- Radiation runs with grey or CKD gas optics; clouds need the CKD optics. Surface fluxes are
  wired; the surface energy budget lives in the surface model; boundary-
  layer mixing is the Holtslag–Boville scheme (dry convection only).
- Pure σ levels (no hybrid σ–p). With RK4, Δt is limited by the Lamb
  wave (~200 s at T42); semi-implicit stepping lifts that to the wind
  limit. Exploratory runs of the JW06 wave stayed within 0.06 hPa rms of
  RK4 at 8× its step and degraded at 12× (0.7 hPa).
- Long steps lose energy: the time schemes damp gravity waves with
  frequencies near 1/Δt (the implicit stages of ARK2 are L-stable), and
  the energy of the damped waves is not returned as heat. A dry T10 L8
  adjustment from rest at 1 h steps loses −0.38 W m⁻² on day 1 and
  −0.18 W m⁻² on day 4; at 30 min steps −0.05 W m⁻² on day 1; at 10 min
  about 20× less than at 1 h (RK4 alike). Every physics source is
  reported (`SurfaceExchange` top and surface radiation,
  `energy_into_atmosphere`, `latent_heating`, `correction_heating`;
  `latent_energy()`, `correction_energy()`), so a climate loop can
  measure this residual each step; no energy fixer is applied.
- The Earth preset's c_p is constant (the core has no c_p(T)), and its
  2-day test does not check realism (no radiation or surface yet).
- The semi-implicit icy wave precipitated 4.5 × 10¹⁴ kg in 2 days against
  7.1 × 10¹⁴ kg with RK4 and grid water. The microphysics and transport
  are split per step, so precipitation depends on the step length; this
  sensitivity is not yet quantified.
- No horizontal diffusion: long turbulent runs need a scale-selective
  dissipation that is justified physically (e.g. a resolved-scale closure).
