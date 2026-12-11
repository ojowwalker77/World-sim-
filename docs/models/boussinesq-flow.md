# Model card: incompressible Boussinesq flow

## Summary
Incompressible Navier–Stokes equations with Oberbeck–Boussinesq buoyancy,
heat transport and planetary rotation, in 3-D (`worldsim_fluids::boussinesq`).
Directions with a single periodic cell reduce it exactly to 2-D planes or
1-D columns.
It is the low-Mach-number model for slow flows of water and air (ocean
circulation, convection, the lower atmosphere at small scales), where the
compressible solver (`compressible-flow.md`) is both inaccurate (HLLC
dissipation ∝ 1/Ma) and slow (time step set by the sound speed).

## Governing equations
```
∇·u = 0
∂u/∂t + ∇·(u⊗u) + 2Ω×u = −∇p'/ρ₀ + ν∇²u + gβ(T − T₀) ẑ + F
∂T/∂t + ∇·(uT)  = κ∇²T
```
| Symbol | Meaning | SI unit |
| --- | --- | --- |
| u = (u, v, w) | velocity, z vertical (up) | m s⁻¹ |
| Ω | angular velocity of the frame (planet: Ω_E (0, cos φ, sin φ) at latitude φ) | rad s⁻¹ |
| F | constant body force per unit mass (e.g. large-scale pressure gradient) | m s⁻² |
| p' | pressure deviation from hydrostatic reference | Pa |
| ρ₀, T₀ | reference density and temperature | kg m⁻³, K |
| ν | kinematic viscosity | m² s⁻¹ |
| κ | thermal diffusivity | m² s⁻¹ |
| β | thermal expansion coefficient −(1/ρ)(∂ρ/∂T)_p | K⁻¹ |
| g | gravitational acceleration (along −z) | m s⁻² |

Dimensionless groups: Ra = gβΔT L³/(νκ), Pr = ν/κ, Re = UL/ν, Rossby
Ro = U/(fL) and Ekman E = ν/(fL²) with f = 2Ω·ẑ. The centrifugal
acceleration is absorbed into effective gravity (Vallis 2017, §2.1).

β-plane (optional): with x east and y north, the vertical Coriolis parameter
varies linearly in y, f(y) = f₀ + β (y − y_ref), the first-order expansion
of f = 2Ω sin φ about latitude φ₀ with f₀ = 2Ω sin φ₀ and
β = 2Ω cos φ₀ / a (a: planet radius; Earth at 45°: β ≈ 1.6 × 10⁻¹¹ m⁻¹ s⁻¹).
The horizontal component of Ω stays constant, as is standard. It requires
walls in y. Validity: north–south extent L ≪ a, so that βL ≪ f₀ away
from the equator (Vallis 2017, §2.3.2).

Salinity and equation of state (optional): Absolute Salinity S_A (mass
fraction) is carried as a second active tracer, ∂S/∂t + ∇·(uS) = κ_S∇²S,
with impermeable, salt-tight walls. The buoyancy term gβ(T − T₀) ẑ is then
replaced by b ẑ with b = −g(ρ − ρ_ref)/ρ_ref from a pluggable equation of
state (`BuoyancyModel`):
- `LinearEquationOfState`: b = g[α(T − T₀) − β_S(S − S₀)] (Vallis 2017,
  §1.6.1; Gill 1982, §3.7), coefficients of the real fluid at the reference
  state (e.g. TEOS-10 α^Θ, β^Θ).
- `Teos10Seawater`: in-situ TEOS-10 density from the 75-term expression
  (Roquet et al. 2015, via `worldsim_thermo::seawater`, model card
  `seawater-teos10.md`) with T read as Conservative Temperature and the
  Boussinesq hydrostatic reference pressure p = p_atm + ρ_ref g (z_surface − z)
  (Griffies, *Fundamentals of Ocean Climate Models*, Princeton (2004)). It
  keeps thermobaricity and cabbeling.

## Sources
- Oberbeck, *Ann. Phys.* 243, 271–292 (1879); Boussinesq, *Théorie
  analytique de la chaleur*, vol. 2 (1903). Validity analysis: Spiegel &
  Veronis, *Astrophys. J.* 131, 442–447 (1960), doi:10.1086/146849; Gray &
  Giorgini, *Int. J. Heat Mass Transfer* 19, 545–551 (1976),
  doi:10.1016/0017-9310(76)90168-X.
- Staggered (MAC) grid: Harlow & Welch, *Phys. Fluids* 8, 2182–2189 (1965),
  doi:10.1063/1.1761178.
- Rotating-frame equations, Ekman layer, inertial oscillations: Vallis,
  *Atmospheric and Oceanic Fluid Dynamics*, 2nd ed., CUP (2017), §§2.1–2.2,
  5.7; Ekman, *Ark. Mat. Astron. Fys.* 2(11), 1–52 (1905).
- Energy-neutral Coriolis averaging on the C grid: Arakawa & Lamb,
  *Methods Comput. Phys.* 17, 173–265 (1977),
  doi:10.1016/B978-0-12-460817-7.50009-4.
- β-plane and Rossby waves: Rossby et al., *J. Mar. Res.* 2, 38–55 (1939);
  Pedlosky, *Geophysical Fluid Dynamics*, 2nd ed., Springer (1987), §§3.17–3.18;
  Vallis (2017) §§2.3.2, 6.4. Energy-conserving C-grid Coriolis with
  variable f: Sadourny, *J. Atmos. Sci.* 32, 680–689 (1975).
- ABC (Beltrami) flow: Dombre et al., *J. Fluid Mech.* 167, 353–391 (1986),
  doi:10.1017/S0022112086002859.
- Conservative central differences: Morinishi, Lund, Vasilyev & Moin,
  *J. Comput. Phys.* 143, 90–124 (1998), doi:10.1006/jcph.1998.5962.
- Projection method: Chorin, *Math. Comp.* 22, 745–762 (1968),
  doi:10.1090/S0025-5718-1968-0242392-2. Runge–Kutta with stage projection:
  Sanderse & Koren, *J. Comput. Phys.* 231, 3041–3063 (2012),
  doi:10.1016/j.jcp.2011.11.028.
- SSP-RK3: Shu & Osher, *J. Comput. Phys.* 77, 439–471 (1988); stability
  regions: Gottlieb, Shu & Tadmor, *SIAM Rev.* 43, 89–112 (2001).
- Direct Poisson solver by DCT/Fourier diagonalisation: Schumann & Sweet,
  *J. Comput. Phys.* 20, 171–182 (1976), doi:10.1016/0021-9991(76)90062-2;
  Strang, *SIAM Rev.* 41, 135–147 (1999), doi:10.1137/S0036144598336745.
- DCT-II computed with one complex FFT of length n: Makhoul, *IEEE Trans.
  ASSP* 28, 27–34 (1980), doi:10.1109/TASSP.1980.1163351. FFTs by RustFFT
  (scalar planner, so results are bit-reproducible across machines).

## Parameters
| Symbol | Meaning | Value | Unit | Source |
| --- | --- | --- | --- | --- |
| ν, κ, β | fluid properties at T₀ | caller | m² s⁻¹, m² s⁻¹, K⁻¹ | caller cites (for water: IAPWS via `worldsim-thermo` once coupled) |
| g | gravity | caller (standard gravity from `worldsim-constants`) | m s⁻² | |
| CFL | Courant number | 0.5 default | 1 | numerical |

No tuned coefficients.

## Validity range
- Boussinesq: β ΔT ≪ 1 (density changes of a few per cent at most), flow
  speeds ≪ sound speed (Ma ≲ 0.1), vertical extent much smaller than the
  density scale height (for air, H ≈ 8 km, so the model fits layers of
  hundreds of metres, not the whole troposphere; deep atmospheric
  convection needs the anelastic or compressible equations), negligible
  viscous heating and pressure work (Gray & Giorgini 1976).
- Properties ν, κ, β are constant at the reference state.
- Laminar or fully resolved flow; no turbulence model. Planetary-scale
  ocean and atmosphere flows are not resolved at molecular viscosity:
  a sub-grid model is a separate, future model card.
- Rotation: full Coriolis vector (no traditional approximation), constant
  Ω (f-plane); the β effect (Ω varying with latitude) and spherical
  geometry are not modelled yet.

## Conserved quantities
- ∇·u = 0 to rounding after every stage (measured < 10⁻¹¹ s⁻¹).
- Momentum (periodic, no rotation) and heat (periodic or adiabatic walls):
  exact to rounding.
- The discrete Coriolis force does no work: with rotation the kinetic
  energy loss is still only the Δt³ time-integration damping (measured
  ratio 7.98 per Δt halving).
- Kinetic energy without viscosity: conserved by the spatial scheme; the
  only loss is SSP-RK3's (ωΔt)⁴/24 damping per step (measured 1.3·10⁻⁶ over
  two time units at CFL 0.4, falling as Δt³).

## Numerical method
Staggered MAC grid in 3-D, second-order central differences in divergence form,
SSP-RK3 in time with an exact projection after each stage (fast
DCT/FFT diagonalisation of the discrete Laplacian, O(n³ log n) per solve;
about 0.12 s for a 128³ grid on 4 cores).
Coriolis terms use four-point averages of the other components (C grid);
with a β-plane, the u equation averages the product f v over the four
neighbouring v faces and the v equation multiplies the averaged u by f at
its own face, which keeps the Coriolis force energy-neutral.
Walls: no-slip (optionally moving) or free-slip, isothermal or adiabatic;
or periodic. An isothermal wall can take a temperature per face
(`set_wall_temperature`, how a coupled solid hands over its surface
temperature), and every wall reports the heat that crossed each face during
the last step (`wall_heat`), from the same fluxes the update used: the
SSP-RK3 step is u⁰ + Δt(L⁰ + L¹ + 4L²)/6, so the wall heat is that
combination of the stage fluxes (κ + ν_t/Pr_t)(T_ghost − T_inner)/Δx, and
the change of ∫T dV equals the sum over the walls to round-off. Time step:
Δt = CFL / max(Σ_d |u_d|/Δx_d + |2Ω| (largest over the domain), 2 max(ν, κ) Σ_d Δx_d⁻²).
Central differencing of advection is non-dissipative: the cell Péclet and
Reynolds numbers must stay order one or the solution oscillates, so the
grid must resolve the boundary layers.

## Verification
| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| Projection removes divergence (periodic, walls, mixed) | exact | 10⁻¹² | pass |
| Poisson solver inverts the discrete Laplacian | exact | 10⁻¹² rel. | pass |
| Inviscid periodic flow: momentum, heat, energy | exact / Δt³ | 10⁻¹², 10⁻¹³, < 10⁻⁴ and ratio > 6 per halving | pass (ratio 7.96) |
| ABC Beltrami flow, 3-D, 8³–32³ | exact e^{−νt} decay | order 1.85–2.3 | pass (1.89, 1.97) |
| Inertial oscillation, one period | u = U cos ft, v = −U sin ft | order 2.8–3.3 in Δt | pass (2.98, 3.00) |
| Ekman spiral, no-slip bottom, free-slip lid at 5δ | exact finite-depth Ekman solution (checked against the classical spiral) | order 1.8–2.3 | pass (1.89, 1.95) |
| Rotation does no work (3-D, inviscid) | energy-neutral Coriolis | KE loss ∝ Δt³ (ratio > 6.5) | pass (7.98) |
| Nonlinear Rossby wave on a β-plane, free-slip channel, 32×16–128×64, half a period | exact ψ = A sin(ly) cos(kx − ωt), ω = −βk/(k²+l²), flow speed = phase speed | order 1.85–2.3, fine-grid error < 2 % of A | pass (1.99, 2.00; 0.44 %) |
| β-plane Coriolis does no work (3-D, inviscid, walls in y) | energy-neutral Coriolis | KE loss ∝ Δt³ (ratio > 6.5) | pass (7.91) |
| Internal gravity wave, salt-stratified, linear EOS (TEOS-10 α, β at the surface), 16×8–64×32, ¾ period | exact standing mode, ω = N k/√(k²+m²), N² = gβ_S dS/dz | order 1.8–2.3, fine grid < 2.5 % of W | pass (1.98, 2.00; 1.8 %) |
| Internal gravity wave 500 m deep, Θ-stratified, full TEOS-10 density | ω from N² = g α^Θ(p) dΘ/dz with in-situ α (surface α would miss by ~14 %) | order 1.7–2.4, fine grid < 2.5 % | pass (2.02, 2.20; 1.5 %) |
| Density-compensated Θ and S_A layers | rest is exact | KE < 10⁻²⁸ | pass |
| Salt conservation, closed box with diffusion; linear EOS with β_S = 0 vs built-in law | exact; same flow up to rounding | 10⁻¹³; 10⁻¹⁰ relative | pass |
| TEOS-10 buoyancy vs `worldsim_thermo::seawater::buoyancy` | same formula | 10⁻¹⁵ | pass |
| Taylor–Green vortex, 16²–64² | Taylor & Green (1937) exact | order 1.9–2.2 | pass (1.97, 1.99) |
| Lid-driven cavity Re 100, 64² | Ghia, Ghia & Shin (1982) Table I | 0.005 U | pass (0.0038) |
| Rayleigh–Bénard onset, rigid plates | Ra_c = 1707.762 (Reid & Harris 1958; Chandrasekhar 1961) | each grid 1 %, extrapolated 0.3 % | pass (1693.0, 1699.6 → 1708.1) |
| Wall heat closes ∫T dV budget (non-uniform wall profile, with and without LES) | discrete identity | 10⁻¹⁴ relative per step | pass (2.9e-15, 2.6e-15) |
| Uniform per-face wall temperature = `Thermal::Fixed` | bitwise | exact | pass |
| Heated square cavity, Pr 0.71, Ra 10³/10⁴/10⁵ | de Vahl Davis (1983), Nu 1.118/2.243/4.519 | fine grid 3 %, extrapolated 0.5 % | pass (1.1176, 2.2392, 4.5112) |

## Known limitations
- Cartesian box: f-plane or β-plane. Planet-scale flow needs spherical
  geometry (latitude–longitude or cubed-sphere grids), not yet built.
- Constant transport properties (ν, κ, κ_S). Salt-tight walls only: no
  surface fluxes (evaporation, precipitation, sea-ice brine) yet. The
  TEOS-10 EOS is evaluated without range checks on the hot path (fit valid
  0–42 g/kg, −5–40 °C, 0–100 MPa).
- Uniform grids only: the fast Poisson solver needs constant spacing per
  direction (stretched grids would need multigrid).
- Explicit diffusion: viscous-dominated flows on fine grids take many steps.
