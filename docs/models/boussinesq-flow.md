# Model card: incompressible Boussinesq flow

## Summary
Incompressible Navier–Stokes equations with Oberbeck–Boussinesq buoyancy
and heat transport, in a vertical 2-D plane (`worldsim_fluids::boussinesq`).
It is the low-Mach-number model for slow flows of water and air (ocean
circulation, convection, the lower atmosphere at small scales), where the
compressible solver (`compressible-flow.md`) is both inaccurate (HLLC
dissipation ∝ 1/Ma) and slow (time step set by the sound speed).

## Governing equations
```
∇·u = 0
∂u/∂t + ∇·(u⊗u) = −∇p'/ρ₀ + ν∇²u + gβ(T − T₀) ẑ
∂T/∂t + ∇·(uT)  = κ∇²T
```
| Symbol | Meaning | SI unit |
| --- | --- | --- |
| u = (u, w) | velocity, z vertical (up) | m s⁻¹ |
| p' | pressure deviation from hydrostatic reference | Pa |
| ρ₀, T₀ | reference density and temperature | kg m⁻³, K |
| ν | kinematic viscosity | m² s⁻¹ |
| κ | thermal diffusivity | m² s⁻¹ |
| β | thermal expansion coefficient −(1/ρ)(∂ρ/∂T)_p | K⁻¹ |
| g | gravitational acceleration (along −z) | m s⁻² |

Dimensionless groups: Ra = gβΔT L³/(νκ), Pr = ν/κ, Re = UL/ν.

## Sources
- Oberbeck, *Ann. Phys.* 243, 271–292 (1879); Boussinesq, *Théorie
  analytique de la chaleur*, vol. 2 (1903). Validity analysis: Spiegel &
  Veronis, *Astrophys. J.* 131, 442–447 (1960), doi:10.1086/146849; Gray &
  Giorgini, *Int. J. Heat Mass Transfer* 19, 545–551 (1976),
  doi:10.1016/0017-9310(76)90168-X.
- Staggered (MAC) grid: Harlow & Welch, *Phys. Fluids* 8, 2182–2189 (1965),
  doi:10.1063/1.1761178.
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
- Laminar or fully resolved flow; no turbulence model.
- 2-D vertical plane; no rotation (Coriolis) yet.

## Conserved quantities
- ∇·u = 0 to rounding after every stage (measured < 10⁻¹¹ s⁻¹).
- Momentum (periodic) and heat (periodic or adiabatic walls): exact to
  rounding.
- Kinetic energy without viscosity: conserved by the spatial scheme; the
  only loss is SSP-RK3's (ωΔt)⁴/24 damping per step (measured 1.3·10⁻⁶ over
  two time units at CFL 0.4, falling as Δt³).

## Numerical method
Staggered MAC grid, second-order central differences in divergence form,
SSP-RK3 in time with an exact projection after each stage (dense
DCT/Fourier diagonalisation of the discrete Laplacian, O(n³) per solve).
Walls: no-slip with tangential velocity, isothermal or adiabatic; or
periodic. Time step:
Δt = CFL · min(1/max(|u|/Δx + |w|/Δz), 1/(2 max(ν, κ)(Δx⁻² + Δz⁻²))).
Central differencing of advection is non-dissipative: the cell Péclet and
Reynolds numbers must stay order one or the solution oscillates, so the
grid must resolve the boundary layers.

## Verification
| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| Projection removes divergence (periodic, walls, mixed) | exact | 10⁻¹² | pass |
| Poisson solver inverts the discrete Laplacian | exact | 10⁻¹² rel. | pass |
| Inviscid periodic flow: momentum, heat, energy | exact / Δt³ | 10⁻¹², 10⁻¹³, < 10⁻⁴ and ratio > 6 per halving | pass (ratio 7.96) |
| Taylor–Green vortex, 16²–64² | Taylor & Green (1937) exact | order 1.9–2.2 | pass (1.97, 1.99) |
| Lid-driven cavity Re 100, 64² | Ghia, Ghia & Shin (1982) Table I | 0.005 U | pass (0.0038) |
| Rayleigh–Bénard onset, rigid plates | Ra_c = 1707.762 (Reid & Harris 1958; Chandrasekhar 1961) | each grid 1 %, extrapolated 0.3 % | pass (1693.0, 1699.6 → 1708.1) |
| Heated square cavity, Pr 0.71, Ra 10³/10⁴/10⁵ | de Vahl Davis (1983), Nu 1.118/2.243/4.519 | fine grid 3 %, extrapolated 0.5 % | pass (1.1176, 2.2392, 4.5112) |

## Known limitations
- 2-D only; 3-D with rotation (f-plane or β-plane Coriolis) is the next
  step towards ocean and atmosphere dynamics.
- Constant properties; the equation of state is linearised in T only (no
  salinity yet; seawater needs TEOS-10).
- Uniform grids; the dense-transform Poisson solver is O(n³) and will be
  replaced by FFT or multigrid for large grids.
- Explicit diffusion: viscous-dominated flows on fine grids take many steps.
