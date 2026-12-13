# world-sim

A world-simulation engine built from real physics, chemistry and mathematics.
It will become a game later; first it has to be right.

Every value carries an SI unit, every constant has a published source, every
model is a documented equation with a stated range of validity, and nothing is
merged until it passes verification against analytic solutions and reference
data. See the [architecture and roadmap proposal](https://claude.ai/artifact/5onjUaYq2hQbdMfinJg19f).

## Status

**M0 Foundations** (this milestone)

| Crate | What it does |
| --- | --- |
| `worldsim-units` | SI quantities with compile-time dimensional analysis, built on [`uom`](https://docs.rs/uom). Adding metres to seconds is a compile error. |
| `worldsim-constants` | All 355 CODATA 2022 recommended values, generated at build time from the NIST data file, with uncertainties. The seven SI defining constants, exact derived constants at full `f64` precision, and typed versions of the common ones. |

**M1 Integrators and verification harness**

| Crate | What it does |
| --- | --- |
| `worldsim-integrate` | Störmer–Verlet (order 2, symplectic), Yoshida 4 (order 4, symplectic), classical RK4, and adaptive Dormand–Prince 5(4) with error control. Each declares its order, symplecticity and reversibility. |
| `worldsim-verify` | Observed convergence order and drift analysis of conserved quantities. |
| `worldsim-mechanics` | Harmonic oscillator and Kepler two-body models with exact solutions. Model cards in `docs/models/`. |

M1 gate: observed order matches declared order for every method; Verlet energy
error stays bounded over 10⁶ steps while RK4 measurably drifts; Kepler
angular momentum conserved to 10⁻¹¹ over 1000 orbits; Verlet is
time-reversible; adaptive DOPRI converges with tolerance; runs are bitwise
deterministic.

**M2a N-body gravity** (`worldsim-mechanics::nbody`)

Newtonian gravity for any number of point masses, with an optional general
relativity (1PN) term from the Sun. Validated against NASA JPL's DE441
ephemeris over one year from 2026-01-01: with relativity and Earth and Moon
modelled separately, every planet lands within 0.7 km of JPL's position
(Earth 0.32 km); the Moon within 13.6 km (Earth's oblateness and tides are not
modelled yet). Without relativity, Mercury is off by 49 km, as theory predicts.
Model card: `docs/models/nbody-gravity.md`.

**M3 Thermodynamics (water)**

| Crate | What it does |
| --- | --- |
| `worldsim-thermo` | Helmholtz fundamental equations of state (the real-gas foundation), IAPWS-95 for water (all equilibrium properties, (T, p) states, vapour–liquid saturation, two-phase mixtures), and the ideal-gas law. Model cards `docs/models/iapws95-water.md`, `docs/models/ideal-gas.md`. |

M3 gate: every value of the IAPWS-95 verification Tables 6, 7 and 8 is
reproduced to all nine printed digits; 265 states from 255 K to 1273 K and
100 Pa to 1 GPa agree with CoolProp to 10⁻¹⁰; analytic derivatives converge
against finite differences at order 2; the first law closes around a cycle
at order 4; Clausius–Clapeyron, Mayer and the virial limit hold.

**M5 Fluids (compressible flow)**

| Crate | What it does |
| --- | --- |
| `worldsim-fluids` | Conservative finite-volume solver for the compressible Euler and Navier–Stokes equations: HLLC fluxes, MUSCL reconstruction, SSP-RK3, Newtonian viscosity and Fourier conduction, with pluggable equation of state, transport and source terms. Exact Riemann solver as reference. Model card: `docs/models/compressible-flow.md`. |

Fluids gate: Sod and Toro shock tubes converge to the exact Riemann solution;
isentropic vortex at second order; Becker's exact viscous shock at second
order; Taylor–Green viscous decay; lid-driven cavity within 0.004 U of Ghia
et al. (1982); mass, momentum and energy conserved to 10⁻¹³.

Slow flows (`worldsim_fluids::boussinesq`): 3-D incompressible Navier–Stokes
with Boussinesq buoyancy and planetary rotation (f- or β-plane), the model for water and air
well below the speed of sound. Exact 3-D Beltrami flow and Ekman spiral at
second order; a nonlinear Rossby wave on a β-plane at second order;
inertial oscillations with the exact period; Taylor–Green
vortex at second order; Ghia cavity within 0.004 U;
Rayleigh–Bénard onset at Ra 1708.1 (theory 1707.76); heated-cavity Nusselt
numbers within 0.2 % of de Vahl Davis (1983). Model card:
`docs/models/boussinesq-flow.md`. Sub-grid turbulence for large-eddy
simulation: Smagorinsky–Lilly with C_s from the Kolmogorov constant
(`docs/models/les-smagorinsky.md`). Ocean mode: salinity as a second
tracer and in-situ TEOS-10 density (internal waves at depth follow the
TEOS-10 buoyancy frequency at second order).

Planet scale (`worldsim_fluids::sphere`): shallow water on the rotating
sphere by the spectral transform method. Williamson et al. (1992) case 2 held
to 10⁻¹⁴ even for flow across the poles; the Rossby–Haurwitz wave is exact for
the barotropic vorticity equation (fourth order in Δt). Model card:
`docs/models/shallow-water-sphere.md`. Global 3-D dry atmosphere: hydrostatic
primitive equations in σ coordinates (spectral, Simmons–Burridge vertical):
rest over mountains exact, balanced baroclinic flow at second order in the
vertical, mass and energy conserved to 10⁻¹⁰ (`docs/models/primitive-equations.md`).

Rivers and floods (`worldsim_fluids::shallow_water`): planar Saint-Venant
equations over real terrain with the well-balanced hydrostatic
reconstruction (Audusse et al. 2004), wetting and drying, Manning friction,
and inflow-discharge, stage and normal-depth boundaries. A lake at rest over
a bed with islands stays at rest to 10⁻¹⁶ m; Ritter and Stoker dam breaks,
Thacker's oscillating paraboloids and flow over a bump (with a hydraulic jump
placed within 0.35 cells) match the SWASHES exact solutions; uniform flow
settles to Manning's normal depth within 10⁻⁸. The UCO laboratory flume
dam breaks (Zenodo 10527310) are matched within 4–5 % of the initial depth
in six of seven experiments. Rain on a plane follows the kinematic-wave
hydrograph within 0.13 %. Optional Elder (κ/6 u* h) eddy viscosity for
depth-scale turbulence; pier wakes shed vortices below a wake stability
number of 0.1–0.2, as in shallow-water laboratory wakes. Model card:
`docs/models/shallow-water-planar.md`.

Rain soaking into soil (`worldsim_coupling::surface_runoff`): the surface
flow over one Richards soil column per cell, with infiltration-excess
runoff and run-on and a closed water ledger. Model card:
`docs/models/surface-runoff-infiltration.md`.

**M3b Ice and phase changes** (`worldsim-thermo::ice`, `::phase`)

Ice Ih from IAPWS-06 (official check table to the last printed digit), the
IAPWS R14-08 melting curves of ices Ih, III, V, VI, VII and the sublimation
curve, and phase equilibria by equal Gibbs energy between ice and IAPWS-95
water. The melting point at 1 atm comes out at 273.152519 K with 333.4 kJ/kg
of latent heat; the Gibbs route and R14-08 agree within 0.5 mK. A (p, h)
equilibrium covers ice, melting, liquid, boiling and steam; a (ρ, u)
equilibrium gives flow solvers the state from their conserved variables.
Model cards `docs/models/ice-ih.md`, `docs/models/water-phases.md`.

**M3c Seawater (TEOS-10)** (`worldsim-thermo::seawater`)

The international seawater standard: the IAPWS-08 Gibbs function with the
IAPWS-09 pure-water part, every property from it (density, heat capacity,
sound speed, expansion and contraction coefficients, chemical potentials),
Conservative Temperature, the freezing point of seawater against ice Ih,
and the 75-term density of Roquet et al. (2015) with buoyancy for ocean
models. Passes the official GSW check values for all 19 functions on three
ocean casts (worst error 0.9 % of the allowance), reproduces the IAPWS-08
and SR7-09 tables to every printed digit, and agrees with IAPWS-95 at zero
salinity to 6e-8 in density. Model card `docs/models/seawater-teos10.md`.

Water transport (`worldsim-thermo::transport`): viscosity (IAPWS R12-08)
and thermal conductivity (IAPWS R15-11) with their critical enhancements,
reproducing every check value of both releases, ice Ih conductivity, and
seawater conductivity (IAPWS G10-15, every check value) and viscosity.
Model card `docs/models/water-transport.md`.

Moist air (`worldsim-thermo::humid_air`): saturation vapour pressure over
water (including supercooled) and ice, latent heats, the enhancement factor
from virial theory, and saturation specific humidity, as fast kernels for
the atmosphere. Checked against exact IAPWS-95/IAPWS-06 equilibria and
ASHRAE RP-1485 (enhancement factor within 1.5e-4 at 1 atm). Model card
`docs/models/humid-air.md`.

Freeze/thaw in flow cells (`worldsim-thermo::sea_ice`): the equilibrium of
water or seawater with ice Ih from (pressure, bulk enthalpy, bulk salinity):
temperature, brine fraction and brine salinity, with analytic derivatives
for implicit solvers. Matches the official GSW frazil check values to
2e-12 K and agrees with IAPWS-95 for pure water to 1.3e-5 K. Model card
`docs/models/sea-ice-equilibrium.md`.

**Radiation, part 1** (`worldsim-radiation`)

Sunlight and heat radiation in an atmospheric column: Planck emission from the
CODATA constants (Stefan–Boltzmann and both Wien constants reproduced),
Rayleigh scattering of air (Bodhaine et al. 1999 Table 3 to its printed
digits), the Sun's position and time-averaged insolation (2024 equinoxes and
solstices within the hour, perihelion and aphelion distances), the U.S.
Standard Atmosphere 1976, a longwave solver with exact angular convergence,
and a two-stream shortwave solver with the adding method (closed forms match
direct numerical solution to 10⁻¹⁰). The column driver gives heating rates
that close the energy budget to rounding, the interface for the atmosphere
core. Gas absorption from HITRAN comes next. Model card
`docs/models/radiative-transfer.md`.

Gas absorption, line by line (`worldsim_radiation::{hitran, lineshape, lbl}`):
HITRAN line parameters with TIPS-2025 partition sums, a Faddeeva/Voigt
function within 2·10⁻¹⁴ of 40-digit mpmath (and accurate to the far line
wings), and cross sections that match the HITRAN reference code HAPI to its
own Voigt accuracy. Model card `docs/models/gas-absorption.md`.

Line-by-line longwave reference (`worldsim_radiation::{multigrid, lbl_longwave,
ckdmip}`): HITRAN2024 lines plus MT_CKD 4.3 continua on the CKDMIP spectral
grid. Layer optical depths equal AER's LBLRTM (built from source, same lines)
to 10⁻³; on the 50 CKDMIP benchmark columns the outgoing longwave flux is
within 0.7 W m⁻² rms of CKDMIP's LBLRTM fluxes and greenhouse forcing within
0.03–0.12 W m⁻².

Fast gas optics (`worldsim_radiation::{ckd_model, afgl}`): ECMWF's ecCKD 1.0
longwave k-distribution (32 g-points, Apache-2.0), on the column interface.
It reproduces the line-by-line fluxes to 0.14 W m⁻² rms in OLR and heating
rates to 0.2 K/day, and holds on 50 independent profiles. U.S. Standard
Atmosphere: OLR 259.2 W m⁻², CO₂ doubling forcing 2.74 W m⁻² at the top
and 5.22 at the tropopause (line by line: 259.6, 2.79, 5.19). Sunlight uses
the ecCKD 1.4 shortwave model (gas absorption and Rayleigh scattering):
against CKDMIP's line-by-line shortwave fluxes on 100 profiles and five sun
angles, reflected sunlight agrees to 0.35 W m⁻² rms and heating rates to
0.1 K/day, including the 50 profiles it was not trained on. Model card
`docs/models/ckd-gas-optics.md`.

Clouds (`worldsim_radiation::{cloud_optics, tripleclouds}`,
`ColumnRadiation::compute_all_sky`): ECMWF ecRad's cloud scheme, ported.
Liquid droplets (Mie theory) and ice crystals (Baum 2014 habit mixture)
are averaged onto the same 32 g-points, and the Tripleclouds solver
handles partial cloud cover, cloud overlap with height
(exponential–random) and patchy cloud water, with longwave scattering. A
low stratocumulus deck reflects 209 W m⁻² more sunlight at μ₀ = 0.5, and
cirrus cuts the outgoing longwave by 51 W m⁻²; thick cloud radiates as a
black body. Model card `docs/models/cloud-optics.md`.

Aerosols (`worldsim_radiation::aerosol_optics`): the 13 aerosol types of
ECMWF's forecast model (sea salt, dust, organics, black carbon, sulfate)
with their optical properties averaged onto the same g-points. The whole
scheme (gases, clouds, aerosols, solver) reproduces ECMWF's own ecRad
output on its 32-column pole-to-pole test case to 0.0001 W m⁻² at every
level. Model card `docs/models/aerosol-optics.md`.

RFMIP (the radiation benchmark of CMIP6): on its 100 sites and 18
greenhouse-gas and warming experiments, global-mean clear-sky fluxes are
within 0.6 W m⁻² of AER's line-by-line LBLRTM at the top of the
atmosphere, and the forcing of each experiment within 0.3 W m⁻² (4×CO₂:
0.03 W m⁻²).

Next: **M2b** rigid-body rotation (Euler's equations), and water follow-ups:
an ice-aware (ρ, u) equilibrium for freezing flow cells.

## Build and test

```sh
cargo test --workspace
```

The M0 gate, all checked in CI:

- The vendored NIST file matches its pinned SHA-256, or the build fails.
- A second, independent parser reads the NIST file and every generated value,
  uncertainty and unit matches it digit for digit.
- The SI defining constants are exact and equal the table.
- Exact constants NIST prints truncated (ħ, R, F, σ, K_J, R_K, c₂, Φ₀) are
  computed from the defining constants and agree with every printed digit.
- Physical consistency: μ₀ = 2αh/(e²c), ε₀ = 1/(μ₀c²), R∞ = α²mₑc/2h,
  a₀ = ħ/(αmₑc), E_h = α²mₑc², and others hold within 3× the propagated
  standard uncertainty.
- Unit errors fail to compile (`compile_fail` doctests).

## Layout

```
crates/units       SI quantity types
crates/constants   CODATA 2022 table, defining and derived constants
crates/integrate   ODE integrators with declared properties
crates/verify      convergence-order and drift analysis
crates/mechanics   oscillator and Kepler models with exact solutions
crates/thermo      equations of state: IAPWS-95 water, ideal gas
crates/fluids      compressible Euler / Navier–Stokes finite-volume solver
crates/coupling    operator splitting, interface exchange, phase change
  data/            vendored NIST listing (see data/README.md)
tools/             reference-data generators (test oracles, not dependencies)
docs/              engineering rules, model-card template, determinism notes
```

**M6a Solids and materials (linear part)**

| Crate | What it does |
| --- | --- |
| `worldsim-solids` | Hooke's law for isotropic and crystal (cubic, trigonal, hexagonal, orthorhombic) solids, Voigt–Reuss–Hill averages and Christoffel wave speeds; finite elements (Q4/Q9, plane strain, plane stress, axisymmetric) for thermoelastic statics, transient heat conduction, explicit elastic waves and frictionless contact; measured data for quartz, calcite, forsterite, halite and Lac du Bonnet granite with sources. Model card: `docs/models/linear-elasticity.md`. |

M6a gate: patch tests exact; Lamé, Kirsch, Timoshenko cantilever and the
thermally loaded cylinder converge at the theoretical orders; Hertz
indentation of granite matches theory to 0.2 % in force; standing P and S
waves converge at O(h²) to the right speeds; insulated conduction conserves
heat to 10⁻¹³; the forsterite polycrystal average reproduces the published
aggregate moduli.

**M6b Plasticity** (`worldsim-solids::plasticity`, `fem::plastic`)

Von Mises (J2) with isotropic and kinematic hardening, Drucker–Prager and
Mohr–Coulomb (associated or not) by implicit return mapping with consistent
tangents, and an incremental Newton finite-element solver with B̄ elements.
Gate: J2 simple shear exact; tangents match finite differences; triaxial
strengths equal the Mohr–Coulomb envelope; the thick cylinder collapses at
Hill's pressure within 0.1 %; the strip footing converges to Prandtl's limit
(J2 extrapolates to 0.2 %; Mohr–Coulomb within 5 % on the finest mesh).
Model card: `docs/models/plasticity.md`.

**M6c Fracture and finite strain** (`fem::fracture`, `fem::hyperelastic`)

Domain J-integral and mode I stress intensity for cracks in elastic
bodies, measured fracture toughness of six rocks (Backers 2004), and a
compressible neo-Hookean solid for large deformations (total Lagrangian,
Newton). Gate: K of a centre crack matches the handbook to 0.2 % on three
paths and equals the energy release rate from crack extension; finite
stretch, shear and 60° rotation are reproduced exactly; Newton converges
quadratically; manufactured solutions converge at O(h²) (Q4) and O(h³) (Q9).
Model cards: `docs/models/fracture.md`, `docs/models/finite-strain.md`.

**M7a Coupling** (`worldsim-coupling`)

| Crate | What it does |
| --- | --- |
| `worldsim-coupling` | How the physics modules advance together: operator splitting (Lie, Strang, 4th-order triple jump), conservation ledgers, conjugate heat transfer between bodies (monolithic, staggered and iterated Dirichlet–Neumann with exact energy hand-over), and melting/freezing by an enthalpy method on the real IAPWS-06/IAPWS-95 water equations of state. Model cards: `docs/models/operator-splitting.md`, `docs/models/conjugate-heat-transfer.md`, `docs/models/stefan-melting.md`. |

M7a gate: splitting orders 1, 2 and 4 observed on non-commuting operators;
ice on quartz bedrock converges at O(h²) to the exact contact solution and
every coupling scheme conserves energy to 10⁻¹⁴; the staggered interface
scheme is stable or unstable exactly as Giles's analysis predicts (growth
factor within 3 %); ice melted from below by a 4 °C plate matches the
Neumann solution (in mass coordinates, exact despite the 9 % density
change) to 0.3 % in melt, converging at first order.

**M7b Thermal stress** (`worldsim-coupling::thermoelastic`)

Transient conduction feeding quasi-static thermoelastic stress on the
`worldsim-solids` finite elements, with the dropped strain-heating and
inertia terms checked to be negligible. Gate: a fused-silica rod quenched
from 200 °C converges at O(h²) to the Timoshenko–Goodier/Bessel-series
stresses (1e-5 of αEΔT/(1−ν) on the finest grid). Model card:
`docs/models/thermal-shock.md`.

**M7c Fluid–solid heat exchange** (`worldsim-coupling::fluid_solid`)

A Boussinesq fluid coupled to a conducting solid wall through their shared
surface, with the interface heat handed over exactly (the fluid now reports
per-face wall heat from its own Runge–Kutta fluxes and accepts a per-face
wall temperature). Gate: the Kaminski & Prakash air cavity with a thick
conducting wall, Ra 7.1×10²–7.1×10⁴ and wall/fluid conductivity 1–10,
matches the published mean Nusselt numbers within 0.3 % after grid
extrapolation, converging at second order; energy conserved to 1e-14.
Model card: `docs/models/conjugate-convection.md`.

**Gas transport** (`worldsim-chemistry::transport`)

Mixture-averaged viscosity, thermal conductivity and diffusion
coefficients from Chapman–Enskog kinetic theory with the Monchick–Mason
Stockmayer collision integrals and the GRI-Mech 3.0 transport data (the
first half of reacting flow). Gate: matches Cantera 3.2 on 13 species,
91 diffusion pairs and burned/unburned mixtures within 0.5 %, and measured
reference correlations for N2, O2, Ar, H2, CO2, CH4 within 6–8 %. Model
card: `docs/models/gas-transport.md`.

**M7d Laminar premixed flame** (`worldsim-coupling::flame`)

A freely propagating one-dimensional flame: GRI-Mech 3.0 kinetics and
thermochemistry, mixture-averaged transport and low-Mach ideal-gas flow
solved together, with the burning velocity as the eigenvalue (damped
Newton with time-stepping fallback, adaptive grid). Gate: stoichiometric
hydrogen/air at 300 K and 1 atm burns at 2.342 m/s against Cantera
FreeFlame's 2.332 m/s on the same data and grid criteria (0.45 %, the gap
shrinking with refinement); elements conserved through the flame to 1e-13.
Model card: `docs/models/premixed-flame.md`.

**M7e Surface energy balance** (`worldsim-coupling::surface`)

The ground and the sea under the atmosphere: a land skin on a soil
heat-conduction column and a TEOS-10 seawater slab ocean, each solving its
energy balance (sunlight, long-wave, sensible and latent heat, storage)
implicitly against the fluxes the atmosphere hands it, and returning the
corrections so energy and water balance exactly on both sides. Evaporation
over the sea uses the TEOS-10 activity of water in seawater (0.9815 at
35 g/kg, matching GSW to 1e-16). Gates: the land skin follows the exact
periodic surface-energy-balance solution on a semi-infinite soil at first
order in time; a 50 m slab follows its exact annual cycle within 0.35 %;
salt, water and heat budgets close to round-off. Model card:
`docs/models/surface-energy-balance.md`.

**M7f Sea ice** (`worldsim-coupling::sea_ice`)

Ice on the slab ocean: when the mixed layer reaches its TEOS-10 freezing
point it freezes (frazil, then growth at the base), the ice conducts heat
to a surface energy balance, melts at the surface and base, and drains
back to the ocean, raising and lowering the ocean's salinity as it goes.
Gates: growth under a −20 °C surface matches the Stefan solution within
0.03 %; a two-year seasonal cycle freezes 2 m of ice and melts it out
with salt conserved bit for bit and energy and water to round-off. Model
card: `docs/models/sea-ice.md`.

**Climate loop** (`worldsim-coupling::climate`)

The Earth atmosphere (the weather work's preset) running over the planet's
surface: oceans with sea ice and land on frozen, wet ground with snow,
stepped together. The planet's water (air, clouds, oceans, ice, snow, soil
and runoff) stays balanced to 10⁻¹³ of everything that moved over a day.
Model card `docs/models/climate-loop.md`.

**Present-day Earth** (`worldsim-coupling::earth`, `examples/earth_climate.rs`)

The planet as it is: continents and ice sheets from the Natural Earth map
(28.9 % land, 2.7 % glaciated), CO₂, CH₄, N₂O and a zonal ozone
climatology from the RFMIP present-day experiment, ecCKD radiation with
clouds, land on loam ground with CLM5 soil albedo, ice sheets under snow,
a 50 m slab ocean with sea ice. The example runs it for any number of
days and writes daily global diagnostics and zonal means.

**Atmosphere–surface coupling** (`worldsim-coupling::atmosphere_surface`)

Land, ocean and sea ice under the global atmosphere: each step the
atmosphere sees every column's skin, computes radiation and boundary-layer
fluxes, and the surface answers with its implicit energy balance and the
corrections that make the exchange exact. Gate: in a coupled aquaplanet
the water the ocean loses equals the water the atmosphere gains to
3e-10; air viscosity from kinetic theory within 1.1 % of CoolProp.

**M7g Snow** (`worldsim-coupling::snow`)

A layered snowpack on land and on sea ice, solved together with the soil
or ice underneath: new snow whose
density depends on air temperature and wind (Crocus), conduction through
snow from Sturm et al. (1997), melt and refreezing from the IAPWS water–ice
equilibrium, liquid water held in the pores and draining as runoff,
settling under its own weight (Crocus viscosity, integrated exactly),
sunlight absorbed with depth in three bands, and wet-snow grain growth
(Brun 1989) that darkens it. Gates: settling within 1e-6 of an independent
integration, steady conduction, refreezing and melt rates exact to 1e-6 K
and 1e-9, and a full snow season on soil closing energy to 3e-11 W m⁻² and
water exactly. Model card `docs/models/snow.md`.

**Soil types** (`worldsim-coupling::soil`)

A region's soil from its sand, clay and organic content: porosity, water
retention and hydraulic conductivity (Cosby et al. 1984, Clapp & Hornberger
1978, with peat mixed in by percolation theory), and thermal conductivity
and heat capacity with water or ice in the pores (Johansen/Farouki, de
Vries), all as in CLM5 with the engine's IAPWS water and ice. The dry
conductivity is within 21 % of measurements on three soils. Model card
`docs/models/soil-properties.md`.

**Soil water** (`worldsim-coupling::soil_water`)

Water moving down and up through the soil by the Richards equation in
mixed form (Celia et al. 1990): rain and melt soak in, the excess runs off
when the ground cannot take it, evaporation slows as the surface dries, and
water drains at the base or rises from a water table. The water balance
closes to round-off. Steady profiles match the closed form at second order,
and the Celia et al. infiltration benchmark matches an independent SciPy
solution to 1.4 mm of head. Model card `docs/models/soil-water.md`.

**Frozen ground** (`worldsim-coupling::ground`)

Soil water and soil heat together, with pore water freezing and thawing
over the range of temperatures its pores allow (Dall'Amico et al. 2011,
"freezing = drying" with the Clapeyron equation and IAPWS water and ice).
Frozen ground sheds rain, a freezing front draws water up from below, and
moving water carries its heat. A thaw front matches the Neumann solution to
0.24 %; a year of freezing, thawing and rain conserves water to 10⁻¹⁵ m and
energy to 3×10⁻⁶ J m⁻². Model card `docs/models/frozen-ground.md`.

The land surface can now stand on this ground (`LandColumn::with_ground`):
rain and snowmelt soak in or run off, evaporation draws on the soil water
and slows as the top dries (Kelvin equation for the surface humidity), and
frozen ground sheds rain. Water and heat budgets close across air, snow
and soil. Model card `docs/models/surface-energy-balance.md`, "Land over
ground".
