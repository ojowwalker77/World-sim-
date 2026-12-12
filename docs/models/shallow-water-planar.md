# Model card: planar shallow water (rivers, floods, dam breaks)

## Summary
Depth-averaged free-surface flow over real terrain on a regular Cartesian
grid (`worldsim_fluids::shallow_water::ShallowWater`): rivers, floodplains,
dam breaks, wetting and drying shorelines, hydraulic jumps and standing
waves behind obstacles. It gives the water depth h(x, y, t), the velocity
(u, v) and the bed elevation z_b(x, y), which the renderer and later the
hydrology coupling read.

## Governing equations
Saint-Venant (shallow-water) equations with bed slope and Manning friction
(de Saint-Venant 1871; Vreugdenhil 1994, ch. 2; Toro 2001, ch. 3):
```
∂h/∂t  + ∂(hu)/∂x + ∂(hv)/∂y                           = 0
∂(hu)/∂t + ∂(hu² + g h²/2)/∂x + ∂(huv)/∂y = −g h ∂z_b/∂x − g n² u |u| / h^{1/3}
∂(hv)/∂t + ∂(huv)/∂x + ∂(hv² + g h²/2)/∂y = −g h ∂z_b/∂y − g n² v |u| / h^{1/3}
```
with |u| = √(u² + v²). The friction term is −g h S_f with the
Gauckler–Manning–Strickler friction slope S_f = n² u|u| / h^{4/3}
(Manning 1891; Chow 1959, §5-6).

| Symbol | Meaning | SI unit |
| --- | --- | --- |
| h | water depth, h ≥ 0 | m |
| u, v | depth-averaged velocity along x, y | m s⁻¹ |
| z_b | bed elevation | m |
| η = z_b + h | water-surface elevation | m |
| g | gravitational acceleration (input, no default) | m s⁻² |
| n | Manning roughness coefficient | s m⁻¹ᐟ³ |

`n` has the fractional unit s m⁻¹ᐟ³, which `uom` cannot express, so it is a
documented `f64`. The engine has no built-in value of g: callers pass it.

## Sources
- Hydrostatic reconstruction, well-balanced and positivity-preserving:
  Audusse, Bouchut, Bristeau, Klein & Perthame, *SIAM J. Sci. Comput.* 25(6),
  2050–2065 (2004), doi:10.1137/S1064827503431090 (first- and second-order
  schemes, §2.1–2.4, including the centred source term of the second-order
  scheme).
- Approximate Riemann solvers, wave-speed estimates, dry-bed speeds, HLLC
  for the shallow-water equations: Toro, *Shock-Capturing Methods for
  Free-Surface Shallow Flows*, Wiley (2001), ch. 5 and 10; Einfeldt,
  *SIAM J. Numer. Anal.* 25, 294–318 (1988) (HLLE speed bounds).
- Analytic benchmarks: Delestre, Lucas, Ksinant, Darboux, Laguerre, Vo,
  James & Cordier, "SWASHES: a compilation of shallow water analytic
  solutions for hydraulic and environmental studies", *Int. J. Numer. Meth.
  Fluids* 72, 269–300 (2013), doi:10.1002/fld.3741, read as arXiv:1110.0288v5
  (retrieved 2026-12-12): bumps §3.1 (from Goutal & Maurel 1997), Stoker
  §4.1.1, Ritter §4.1.2, Thacker 2-D §4.2.2.
  - Ritter, *Z. Ver. Dtsch. Ing.* 36, 947–954 (1892).
  - Stoker, *Water Waves*, Interscience (1957), pp. 333–341.
  - Thacker, *J. Fluid Mech.* 107, 499–508 (1981).
  - Goutal & Maurel, Proc. 2nd Workshop on Dam-Break Wave Simulation,
    EDF HE-43/97/016/B (1997).
- Manning's formula and normal depth: Chow, *Open-Channel Hydraulics*,
  McGraw-Hill (1959), §5-6 and ch. 6.
- Characteristic (Riemann-invariant) boundary conditions:
  Bristeau & Coussin, INRIA RR-4282 (2001); Toro (2001) §8.
- Implicit friction inside each Runge–Kutta stage: Xia, Liang, Ming & Hou,
  *Water Resour. Res.* 53, 3730–3759 (2017), doi:10.1002/2016WR020055,
  eqs. 35–39.
- Conveyance-weighted distribution of a total inflow over a boundary
  section, as HEC-RAS 2D does for its flow-hydrograph boundary (HEC-RAS 5.0
  2D Modeling User's Manual, USACE 2016; summarised for v5.0.3 by Pauls,
  Freese and Nichols, 2017, retrieved 2026-12-12). HEC-RAS sets the level
  from a normal-depth estimate; here the current depth of each boundary cell
  is used, with Manning conveyance per unit width K = h^{5/3}/n (Chow 1959).

## Parameters
| Symbol | Meaning | Value | Unit | Uncertainty | Source |
| --- | --- | --- | --- | --- | --- |
| g | gravity | caller input | m s⁻² | — | — |
| n | Manning roughness, per cell | caller input (e.g. 0.025–0.035 clean natural channel) | s m⁻¹ᐟ³ | ± ~20 % | Chow 1959 Table 5-6 |
| CFL | Courant number Δt (a_x/Δx + a_y/Δy) | 0.45 default, ≤ 0.5 | 1 | — | positivity of MUSCL-HR, Audusse et al. 2004 |
| h_dry | depth below which the velocity is set to zero | 10⁻⁶ m default | m | numerical | see below |

`h_dry` is a numerical cut-off, not a tuned physical coefficient. Below a
few millimetres (capillary length of water ≈ 2.7 mm) a sheet is no longer
governed by the shallow-water equations anyway; at 1 µm the cut only stops
velocities of vanishing films from dividing by zero. Mass is never removed
by it; the momentum of such films is set to zero.

## Validity range
Hydrostatic pressure (horizontal scales ≫ depth, weak vertical
acceleration), well-mixed vertical velocity profile, incompressible water of
uniform density. Bores and hydraulic jumps are captured as discontinuities
satisfying the Rankine–Hugoniot conditions (their internal structure is not
resolved). No Coriolis force (river and city scales), no wind stress, no
turbulent horizontal viscosity, no sediment transport. Steep fronts of
dispersive waves (undular bores) are not represented (would need Boussinesq
terms).

## Conserved quantities
- Water volume exactly (finite-volume form; closed basin drift at round-off,
  ≤ 10⁻¹² relative). Open boundaries: the change of volume equals the
  integrated boundary fluxes (ledger kept by the solver).
- Lake at rest (η = const, u = 0) over any bed, wet or partly dry, is
  preserved to round-off (well-balanced property of the hydrostatic
  reconstruction).
- h ≥ 0 at every step (positivity under the CFL limit).
- Momentum is conserved by the flux form except for bed slope, friction
  and the momentum of films thinner than h_dry.

## Numerical method
Cell-centred finite volumes on a uniform grid, two ghost layers.
- Reconstruction: MUSCL (van Leer 1979) with a slope limiter of h, u, v
  and η = h + z_b; the bed at faces is z = η − h (Audusse et al. 2004 §2.4).
  Default limiter: van Leer's harmonic limiter (minmod, MC and first order
  available). All keep face depths ≥ 0 because |slope| ≤ 2 min(|a|, |b|).
  Van Leer is the default because steady river flows settle to a residual
  about 10³ times smaller than with minmod: TVD limiters switch at extrema
  and shocks, so the steady residual stalls at a small limit cycle instead
  of machine zero (Venkatakrishnan, *AIAA J.* 33, 2333–2336, 1995). With
  van Leer at 400 cells the subcritical bump settles to a residual of
  8 × 10⁻⁶ and an L1 drift of 2 × 10⁻⁹ per 100 s; a hydraulic jump keeps
  flickering within its cell.
- Hydrostatic reconstruction at each face: z* = max(z_L, z_R),
  h*_{L,R} = max(0, h_{L,R} + z_{L,R} − z*), flux F(U*_L, U*_R) plus the
  correction g/2 (h² − h*²) on each side, plus the centred source
  g/2 (h_W + h_E)(z_W − z_E) in each cell.
- Numerical flux: HLLC (Toro 2001 §10.4) with Einfeldt (HLLE) wave-speed
  bounds and Toro's dry-bed speeds (u − 2c, u + 2c).
- Time: SSP-RK2 (Heun; Shu & Osher 1988) for the hyperbolic part,
  Δt = CFL / max(a_x/Δx + a_y/Δy), a = maximum face wave speed.
- Friction: backward Euler at the end of each Runge–Kutta stage (Xia et
  al. 2017). With h fixed, **q** = h**u** solves
  **q** = **q**\* − Δt γ |**q**| **q**, γ = g n² / h^{7/3}, which keeps the
  direction of **q**\* and has the closed form
  |**q**| = 2|**q**\*| / (1 + √(1 + 4 Δt γ |**q**\*|)). The update is
  unconditionally stable, never reverses the flow, and, unlike splitting,
  keeps the balance between gravity and friction inside every stage, so a
  thin sheet of water on a slope reaches the right Manning flow whatever
  Δt is. (A first version used Strang-split exact friction half steps; for
  rain on a plane it gave a 6 % hydrograph error that depended on Δt, the
  known splitting error of stiff friction.)
- While water accelerates down a slope the step also obeys
  g |∇η| Δt² / Δ ≤ CFL over wet neighbours, so water starting from rest
  cannot cross a cell in one step before its wave speed grows.
- Boundaries per side: wall (mirror), open (zero gradient), periodic,
  stage (water-surface elevation held in the ghost cells over their own
  bed, so a lake at that level stays at rest; normal velocity from the
  outgoing Riemann invariant u_n − 2c), discharge (prescribed total inflow,
  m³ s⁻¹) and normal depth (Manning rating q = h^{5/3} √S / n of the
  boundary cell, for rivers leaving the domain). For discharge and normal
  depth the mass flux through the boundary face is imposed exactly; the
  momentum flux comes from the Riemann solution with a ghost state (depth
  from the outgoing invariant for discharge). On every side except walls
  (mirror) and periodic sides the bed continues linearly into the ghost
  cells, so a uniform slope passes the boundary unchanged. A discharge is
  shared among wet boundary cells in
  proportion to their conveyance h^{5/3}/n (h^{5/3} if a cell is
  frictionless); if the whole section is dry, it enters through the
  lowest boundary cells.
- Lines are processed in parallel (rayon); each cell's result is assembled
  in a fixed order, so runs are bit-identical for any thread count.

## Verification
Tolerances were fixed before the comparisons were run. Benchmarks and
parameters from SWASHES (g = 9.81 m s⁻²). Results with the default van Leer
limiter and CFL 0.45; test file `crates/fluids/tests/shallow_water.rs`.

| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| Lake at rest, immersed and emerged bump (SWASHES 3.1.1–2), 3 limiters, 2000 steps | exact rest state | max |η − η₀| ≤ 10⁻¹² m on wet cells, |u|, |v| ≤ 10⁻¹² m s⁻¹ | pass (≤ 1.1 × 10⁻¹⁶ m, ≤ 3.6 × 10⁻¹⁵ m s⁻¹) |
| Lake at rest, 64² random bed, 1406 dry island cells, 2000 steps | exact rest state | same | pass (1.1 × 10⁻¹⁶ m, 1.8 × 10⁻¹⁵ m s⁻¹) |
| Thacker exact solutions | PDE residual by finite differences | ≤ 10⁻⁶ relative | pass (2.6 × 10⁻¹⁰) |
| Ritter dry dam break, h_l = 5 mm, t = 6 s | exact | L1(h) / L1(h_exact) ≤ 2 % at 800 cells; order ≥ 0.6 (200→800) | pass (0.10 %; 0.87) |
| Stoker wet dam break, h_l = 5 mm, h_r = 1 mm, t = 6 s | exact | L1 ≤ 1 % at 800 cells; order ≥ 0.7; bore within 2 Δx | pass (0.074 %; 1.03; 0.22 Δx) |
| Subcritical flow over a bump, q = 4.42 m² s⁻¹, h_out = 2 m | Bernoulli | L1 ≤ 10⁻³ at 400 cells, order ≥ 1.5 (100→400) | pass (6.3 × 10⁻⁶; 2.20) |
| same, cell discharge h u | q | see note 1 | L1 6.7 × 10⁻⁶ at 400 cells, decreasing at order 2.1 |
| Transcritical flow, no shock, q = 1.53 m² s⁻¹ | Bernoulli through critical depth | L1 ≤ 1 % at 400 cells; order ≥ 0.9 | pass (5.0 × 10⁻⁵; 2.01) |
| Transcritical flow with hydraulic jump, q = 0.18 m² s⁻¹, h_out = 0.33 m | Bernoulli + Rankine–Hugoniot | jump within 3 Δx at 400 cells; L1 ≤ 2 % | pass (0.35 Δx; 0.063 %) |
| Uniform flow on a slope with Manning friction (S = 10⁻³, n = 0.03, q = 1 m² s⁻¹), from still water at h_n/2 | normal depth (n q / √S)^{3/5} = 0.968886 m | ≤ 10⁻⁴ relative in the interior | pass (2.9 × 10⁻⁹; see note 2) |
| Thacker planar surface in a paraboloid (SWASHES 4.2.2), 1 period | exact, moving shoreline | L1 ≤ 5 % at 200²; order ≥ 0.7 (50→200) | pass (0.44 %; 1.52) |
| Thacker radially symmetric paraboloid (SWASHES 4.2.2), 1 period | exact | L1 ≤ 5 % at 200²; order ≥ 0.7 | pass (0.46 %; 1.63) |
| Closed-basin volume, Thacker planar, 3 periods | exact conservation | ≤ 10⁻¹² relative | pass (6.5 × 10⁻¹⁵) |
| Open-boundary volume ledger (filling transient) | ΔV = ∫ boundary fluxes | ≤ 10⁻¹² relative | pass (agrees to all printed digits) |
| Discharge boundary into a closed flume, 30 s | ΔV = Q t | ≤ 10⁻¹² relative | pass |
| River 60 m wide past three bridge piers, Q = 300 m³ s⁻¹, steady | continuity: section discharge = Q | ≤ 10⁻³ | pass (300.0000 m³ s⁻¹ both sections) |
| Positivity, every test | h ≥ 0 | always | pass |
| Circular dam break on a cone | x ↔ y symmetry; x mirror | bit-identical; ≤ 10⁻¹² m | pass (0 m) |
| Same steady run along x and along y | orientation independence | bit-identical | pass |
| Determinism: 1 thread vs 4 | same bits | bit-identical | pass |

Note 1 (deviation from the pre-registration). The card first required the
cell discharge h u of the subcritical case to be uniform to 10⁻⁶. That was
mis-specified: the finite-volume scheme makes the *face* fluxes uniform at
steady state, while a cell's h u differs from them by the truncation error
(largest at the kinks of the bump bed at x = 8 and 12 m, where it converges
at first order). The test now checks that the cell discharge error is
≤ 10⁻³ (L1) and decreases with refinement.

Note 2. The first implementation used zero-gradient bed ghosts and ghost
depths for discharge and normal-depth boundaries; the interior error was
1.5 × 10⁻³, coming from O(Δt) boundary mismatches that propagated up the
backwater curve (decay length ~h/S ≈ 1 km). With linear bed extrapolation
and exactly imposed boundary mass fluxes the interior error was 8 × 10⁻⁶,
falling as Δt² (8.1, 2.0, 0.5 × 10⁻⁶ for CFL 0.45, 0.225, 0.1125), a
time-splitting error of the Strang friction. With friction implicit inside
each Runge–Kutta stage it is 2.9 × 10⁻⁹.

## Rain and exchange with the ground
Rain at rate R(x, y) (m s⁻¹ of water depth) is a mass source in the
continuity equation, ∂h/∂t + ∇·(h**u**) = R, with no momentum source: rain
falls vertically and brings no horizontal momentum (so it slows the water
it lands on). It is added to the mass tendency inside each Runge–Kutta
stage. While it rains the step also obeys Δt √(g R_max Δt) Σ 1/Δ ≤ CFL, so
the gravity waves of water just rained onto dry ground stay resolved.
`add_water` exchanges depth with the ground (infiltration, exfiltration)
between steps: removal is limited to the water present and takes its own
momentum along; additions carry none. Both enter the volume ledger.

Verification, pre-registered: rain R = 50 mm h⁻¹ falling from t = 0 on a
dry impervious plane, L = 100 m, slope S = 0.01, Manning n = 0.03, open
outlet, Δx = 1 m. The kinematic-wave solution (Woolhiser & Liggett,
*Water Resour. Res.* 3(3), 753–771, 1967; solution by characteristics as in
the WEPP technical documentation, USDA-ARS 1995, ch. 4, eqs. 4.4.1–4.4.10,
retrieved 2026-12-12): with q = α h^{5/3}, α = √S/n, the outlet depth is
R t until the equilibrium time t_e = (L/(α R^{2/3}))^{3/5} = 673 s, then
steady at discharge R L. The kinematic number k = S L/(h_n F_n²) ≈ 450, so
the full equations should differ from it by well under 1 % (Woolhiser &
Liggett: kinematic flow holds for k ≳ 10–20). Tolerances: outlet discharge
averaged over 10 s windows from 0 to 1500 s, relative L1 error ≤ 3 %;
discharge at 1500 s within 0.5 % of R L; volume ledger (stored = rain −
outflow) closes to 10⁻¹² relative.
Test file `crates/fluids/tests/shallow_water_rain.rs`.

| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| Rain on an impervious plane, rising hydrograph | kinematic wave (Woolhiser & Liggett 1967) | L1 ≤ 3 %; equilibrium ≤ 0.5 %; ledger 10⁻¹² | pass (0.125 %; 0.000 %; 1.5 × 10⁻¹⁵) |
| `add_water`: removal limited to the water present, momentum, ledger | exact | exact | pass |

## Laboratory validation: dam break over a Gaussian obstacle (UCO flume)
Measured free-surface profiles from the University of Córdoba flume
(Cantero-Chinchilla & Castro-Orgaz, Zenodo doi:10.5281/zenodo.10527310,
CC BY 4.0; *Sci. Data* 11, 313, 2024, doi:10.1038/s41597-024-03135-0).
A 15 m flume, 0.405 m wide, residual bed slope 0.0015, a Gaussian hump
z = 0.209 exp(−½((x − 6.56)/0.254)²) m, a cantilever end section beyond
x = 9.634 m (paper eq. 1, L = 15 m), and a rapid-release sluice gate at
x = 9.275 m. The bed equations reproduce the published bed points to 2.7 mm.
Profiles digitised from video every 1 s (pixel 1.3 mm), extracted to
`crates/fluids/tests/data/uco_dam_break.csv` by
`tools/fluids/fetch_uco_dam_break.py`.

Set-up, fixed before any comparison: 1-D (one cell across), Δx = 1 cm;
Manning n = 0.01 s m⁻¹ᐟ³ for the whole flume, the value the dataset's
authors recommend for model validation; still water at the depths of
Table 3 at t = 0 (upstream level from the depth at x = 8.962 m, downstream
from x = 9.731 m, a flat surface in each reach), gate removed instantly at
t = 0 (it opens in 0.16 s); closed inlet wall at x = 0; outlet open (free
overfall) for experiments 1–3 (tailgate fully open), wall for 5–8 (tailgate
closed). Experiment 4 is left out: its initial level upstream of the
obstacle is not given. Only t = 1 … 5 s is compared: the inlet tank (wider
than the flume, not modelled) reflects the rarefaction back into the
measured windows only after that (≥ 5.2 s for the deepest reservoir).

Pre-registered tolerances: for each experiment, the mean over t = 1 … 5 s
of the RMS free-surface error, divided by the initial upstream depth h₀, is
≤ 5 %, and no single snapshot exceeds 10 %. The model's own discretisation
error must be negligible: halving Δx (2 cm → 1 cm) changes that score by
< 0.5 % of h₀.

| Experiment | h₀ upstream, downstream | Outlet | mean RMS / h₀ | worst snapshot | Status |
| --- | --- | --- | --- | --- | --- |
| 1 | 0.650 m, dry | open | 3.96 % | 4.84 % | pass |
| 2 | 0.531 m, dry | open | 3.54 % | 4.53 % | pass |
| 3 | 0.435 m, dry | open | 4.19 % | 5.38 % | pass |
| 5 | 0.295 m, dry | wall | 6.31 % | 10.22 % | **fail** |
| 6 | 0.301 m, 0.116 m | wall | 3.77 % | 4.49 % | pass |
| 7 | 0.313 m, 0.189 m | wall | 4.30 % | 5.54 % | pass |
| 8 | 0.306 m, 0.241 m | wall | 3.72 % | 5.00 % | pass |

Gravity: standard gravity 9.80665 m s⁻² (the flume's local g is not
reported). The 2 cm and 1 cm runs differ by ≤ 0.05 % of h₀ in every
experiment, so the scores are model error, not discretisation error.

Experiment 5 fails. Up to 2 s it scores 3.0 % and 2.5 %. At about 3 s the
surge running over the dry bed hits the closed tailgate and splashes up the
wall: at x = 14.89 m the measured surface is 0.30 m against 0.09 m in the
model. A jet climbing a wall is a non-hydrostatic impact that the
shallow-water equations cannot represent. The bore reflected from the wall
then runs about 0.3 m ahead of the model's at 4 s, which keeps the error at
9.0 % and 6.9 % for 4 s and 5 s. Leaving out the last 0.5 m before the wall
(a post-hoc check, not part of the criteria) brings 3 s down to 2.6 %, but
not 4 s and 5 s. Experiments 6–8 hit the same wall with water already
downstream, and pass: the bore stays a bore. The test keeps experiment 5 as
a regression guard on its recorded result.

A second, smaller source of error in every case: the Table 3 starting
depths disagree with the dataset's own still-water profile far upstream
(x < 4 m at t = 1 s) by −3.7, +1.9, −3.6, −4.9, −0.8, −3.7 and −2.5 mm for
experiments 1, 2, 3, 5, 6, 7 and 8. The pre-registered set-up uses Table 3
as written.

## Known limitations
- One laboratory benchmark (UCO flume, 1-D). Still missing: 2-D laboratory
  cases (Soares-Frazão & Zech 2007, dam break past an isolated building;
  Soares-Frazão & Zech 2008, idealised city) and field data (Malpasset 1959).
- A surge hitting a wall over a dry bed splashes up it; the shallow-water
  equations miss this (UCO experiment 5).
- No turbulence closure: eddies shed behind bridge piers come only from
  numerical viscosity, so their size and frequency are not physical. Standing
  waves, hydraulic jumps and bow waves at piers come from the equations and
  are physical within the shallow-water assumptions.
- Hydrostatic: no dispersive (Boussinesq/Serre) waves; wind ripples are not
  represented and must come from elsewhere.
- Rain is a source here; infiltration comes from the soil-water model
  through `add_water` (coupling crate). No evaporation from open water yet.
- Explicit time stepping: Δt ∝ Δx / √(gh), so very deep water on fine grids
  is expensive.
