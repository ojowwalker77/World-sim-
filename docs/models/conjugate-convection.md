# Model card: conjugate natural convection (fluid next to a conducting wall)

## Summary
Heat exchange between a buoyancy-driven fluid (`worldsim_fluids::boussinesq`)
and a solid wall that conducts heat (`worldsim_coupling::conduction2d`),
coupled through their shared surface by `worldsim_coupling::fluid_solid`.
First case: the square air cavity with one thick conducting vertical wall
of Kaminski & Prakash (1986).

## Governing equations
Fluid (Oberbeck–Boussinesq, see `boussinesq-flow.md`):

```
∇·u = 0
∂u/∂t + (u·∇)u = −∇p/ρ₀ + ν∇²u + g β (T − T₀) ẑ
∂T/∂t + u·∇T = κ ∇²T
```

Solid: ρ_s c_s ∂T/∂t = ∇·(k_s ∇T) (Carslaw & Jaeger 1959, §1.6).

Interface Γ: no slip, continuity of temperature and of normal heat flux,

```
T_f = T_s,      k_f ∂T_f/∂n = k_s ∂T_s/∂n      on Γ,
```

with k_f = ρ₀ c_p κ. Symbols: u velocity (m s⁻¹), p pressure (Pa), T
temperature (K), ν kinematic viscosity and κ thermal diffusivity (m² s⁻¹),
β expansion coefficient (K⁻¹), g gravity (m s⁻²), k conductivities
(W m⁻¹ K⁻¹), ρ c heat capacity per volume (J m⁻³ K⁻¹).

Benchmark geometry (Kaminski & Prakash 1986, as restated by Belazizia et al.
2015, §2, Eq. 20 and Fig. 1): fluid square of side L; a solid wall of
thickness D = 0.2 L on its left; the outer face of the wall at T_h, the
fluid's right wall at T_c, top and bottom of fluid and wall adiabatic.
Groups: Ra = g β (T_h − T_c) L³/(ν κ), Pr = ν/κ, Kr = k_s/k_f. Mean Nusselt
number Nu = Q/(k_f (T_h − T_c)) per unit depth, Q the heat crossing the
cavity (Belazizia Eq. 21–24: the interface and cold-wall values are equal
at steady state).

The fluid is the square of side L, not the square minus the wall: with pure
conduction the two layers in series would give Nu = 1/(1 + D/Kr) = 0.833,
0.962, 0.980 for Kr = 1, 5, 10, and the tabulated low-Ra values (0.87, 1.02,
1.04, slightly above by weak convection) fit only this reading; a fluid
width of 0.8 L would give conduction values ≥ 1.04.

## Sources
- D. A. Kaminski, C. Prakash, "Conjugate natural convection in a square
  enclosure: effect of conduction in one of the vertical walls",
  Int. J. Heat Mass Transfer 29(12), 1979–1988 (1986). Not read directly
  (publisher site unreachable); its setup and results are taken from the
  two papers below, which reproduce them.
- H. Saleh, I. Hashim, "Conjugate heat transfer in Rayleigh–Bénard
  convection in a square enclosure", Sci. World J. 2014, 786102,
  doi:10.1155/2014/786102, https://pmc.ncbi.nlm.nih.gov/articles/PMC4058157/
  (read 2026-12-11). Table 1: mean Nu for Ra = 7.1×10², 7.1×10³, 7.1×10⁴ and
  Kr = 1, 5, 10 from K&P [7], Hriberšek & Kuhn 2000 [18] and Wansophark et
  al. 2005 [19].
- A. Belazizia, S. Abboudi, S. Benissaad, "Conjugate natural convection in
  a square enclosure under horizontal magnetic field effect", Mechanics &
  Industry 16, 409 (2015), doi:10.1051/meca/2015011,
  https://pdfs.semanticscholar.org/607b/4003971f4cec8657e6a2e3baace1210f20f0.pdf
  (read 2026-12-11). Table 1 "Comparison of Nu with Kaminski solution [1],
  D = 0.2"; boundary conditions Eq. 20; Nu definition Eq. 21.
- S. V. Patankar, *Numerical Heat Transfer and Fluid Flow*, Hemisphere
  1980, §4.2-3 (harmonic-mean interface conductance).

Prandtl number: the benchmark Ra values 7.1×10ⁿ are Gr = 10ⁿ⁺¹ times
Pr = 0.71 (air). Neither restating paper prints Pr for the K&P case, so
Pr = 0.71 is inferred from Saleh & Hashim's Ra values. At fixed Ra the mean
Nu of this cavity changes by far less than the tolerances below between
Pr 0.7 and 0.71.

## Parameters
| Symbol | Meaning | Value | Unit | Uncertainty | Source |
| --- | --- | --- | --- | --- | --- |
| D/L | wall thickness | 0.2 | – | exact | Belazizia et al. Table 1 |
| Pr | Prandtl number | 0.71 | – | inferred, see above | Saleh & Hashim Table 1 |
| Ra | Rayleigh number | 7.1×10², 7.1×10³, 7.1×10⁴ | – | exact | Saleh & Hashim Table 1 |
| Kr | k_s/k_f | 1, 5, 10 | – | exact | Saleh & Hashim Table 1 |

The test realises the groups in SI with L = 1 m, ΔT = 1 K, κ = 1 m² s⁻¹,
ρ c_p = 1 J m⁻³ K⁻¹, ν = Pr κ, g = 1 m s⁻², β = Ra Pr K⁻¹; the solid's heat
capacity (taken equal to the fluid's) does not enter the steady state.

## Validity range
Inherits the Boussinesq limits (β ΔT ≪ 1, low Mach number, constant ν, κ)
and laminar flow; the benchmark is steady. The coupler needs a 2-D fluid
(one periodic cell along y) and matching interface grids.

## Conserved quantities
Energy, exactly: the fluid reports the heat through every wall face from
the same fluxes its Runge–Kutta update used (SSP-RK3 weights 1/6, 1/6,
2/3), and the solid receives exactly the opposite heat at the interface.
Checked: Δ(fluid + solid heat) = heat through the outer boundaries to
1e-13 of the inventory over 300 steps; fluid alone to 1e-14 per step,
with and without the Smagorinsky model.

## Numerical method
- Fluid: MAC grid, SSP-RK3, projection (`boussinesq-flow.md`). New:
  per-face wall temperature (`set_wall_temperature`) and per-face wall heat
  readout (`wall_heat`).
- Solid: cell-centred finite volumes, forward Euler sub-cycled under the
  exact positivity bound.
- Interface: T_w = (G_f T_f + G_s T_s)/(G_f + G_s), G = k/(Δ/2), from the
  cells either side at the start of each step; the fluid steps with T_w as
  its wall temperature; the solid gets the fluid's interface heat. First
  order in time at the interface (one-step lag), conservative, and its
  steady state is exactly that of the monolithic finite-volume scheme.

## Verification
Tolerances were fixed before comparing with the reference values. (The
draft card named 40²/80² grids for the gate; the CI gate uses 20²/40² to
keep the run near one minute, with the same tolerances, and the 80² run is
an `--ignored` test.)

| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| fluid wall heat = Δ ∫T dV (non-uniform wall, with/without LES) | discrete identity | 1e-14 relative per step | pass (2.9e-15, 2.6e-15) |
| coupled energy budget, 300 steps | discrete identity | 1e-13 relative | pass (1.2e-14) |
| interface heat = solid's interface heat, every step | discrete identity | 1e-15 relative | pass |
| interface heat = cold-wall heat at steady state | Belazizia Eq. 23–24 | 1e-5 | pass |
| Ra 7.1×10², Kr 1/5/10 | K&P via Saleh & Hashim: 0.870/1.020/1.040 | 40²: 2 %, extrapolated 20²/40²: 1 % | pass (0.8683/1.0195/1.0423; 0.8679/1.0188/1.0416) |
| Ra 7.1×10³, Kr 1/5/10 | Hriberšek & Kuhn via Saleh & Hashim: 1.350/1.830/1.920 | same | pass (1.3527/1.8385/1.9258; 1.3482/1.8296/1.9159) |
| Ra 7.1×10⁴, Kr 1/5/10 | K&P via Saleh & Hashim: 2.080/3.420/3.720 | same | pass (2.1027/3.4722/3.7846; 2.0866/3.4223/3.7241) |
| Ra 7.1×10⁴ on 20²/40²/80² (ignored test) | observed order; 80² vs K&P | order 1.8–2.2, 1 % | pass (orders 1.88/1.91/1.93; 2.0895/3.4324/3.7369) |

The 80² values agree with Saleh & Hashim's own (2.089/3.424/3.725, 120²
MAC grid) to 0.1 %.

## Known limitations
- 2-D only; one solid block per fluid wall; matching interface grids.
- Explicit solid (sub-cycled): a stiff, highly conducting solid costs many
  sub-steps. An implicit solid and a partitioned solver for unequal time
  steps are the next steps.
- Constant properties on both sides; no radiation across the cavity.
- K&P's paper itself was not read; its setup is taken from two later
  papers that reproduce its numbers.
