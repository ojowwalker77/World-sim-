# Model card: compressible flow (Euler and Navier–Stokes)

## Summary
Conservative finite-volume solver for the compressible Euler and
Navier–Stokes equations of a single-phase fluid on a uniform Cartesian grid
(1-D, 2-D or 3-D), crate `worldsim-fluids`. It is the fluids part of
milestone M5; the thermodynamic closure, transport properties and source
terms are interfaces so that thermodynamics (M3) and chemistry (M4) plug in
later.

## Governing equations
Conservation of mass, momentum and total energy in a fixed control volume:

```
∂ρ/∂t  + ∇·(ρu)                    = 0
∂(ρu)/∂t + ∇·(ρu⊗u + pI − τ)       = ρ g  (+ other sources)
∂E/∂t  + ∇·((E + p)u − τ·u + q)    = ρ u·g (+ other sources)
E = ρe + ½ρ|u|²
τ = μ (∇u + ∇uᵀ − ⅔ (∇·u) I)        Newtonian fluid, Stokes' hypothesis
q = −k ∇T                           Fourier's law
p = p(ρ, e), T = T(ρ, p)            equation of state (trait EquationOfState)
μ = μ(T), k = k(T)                  transport (trait Transport)
```

| Symbol | Meaning | SI unit |
| --- | --- | --- |
| ρ | mass density | kg m⁻³ |
| u | velocity | m s⁻¹ |
| p | static pressure | Pa |
| e | specific internal energy | J kg⁻¹ |
| E | total energy density | J m⁻³ |
| T | temperature | K |
| μ | dynamic (shear) viscosity | Pa s |
| k | thermal conductivity | W m⁻¹ K⁻¹ |
| g | gravitational acceleration | m s⁻² |

Equations of state shipped: calorically perfect ideal gas, p = (γ − 1)ρe,
p = ρR_sT, R_s = R/M with R the CODATA 2022 molar gas constant.
Transport shipped: constant μ with constant Prandtl number, and Sutherland's
law (parameters supplied by the caller from a cited fit).

## Sources
- Navier–Stokes–Fourier equations, Stokes' hypothesis: Batchelor, *An
  Introduction to Fluid Dynamics*, CUP (1967), §§3.3–3.4; White, *Viscous
  Fluid Flow*, 3rd ed., McGraw-Hill (2006), ch. 2.
- Ideal gas thermodynamics: Anderson, *Modern Compressible Flow*, 3rd ed.,
  McGraw-Hill (2003), §§1.4, 7.5, 16.7.
- Finite volumes, Godunov's method, MUSCL, exact and HLLC Riemann solvers:
  Toro, *Riemann Solvers and Numerical Methods for Fluid Dynamics*, 3rd ed.,
  Springer (2009), chs. 4, 6, 10, 13, 14. doi:10.1007/b79761.
- HLLC: Toro, Spruce & Speares, *Shock Waves* 4, 25–34 (1994),
  doi:10.1007/BF01414629.
- Wave-speed bounds: Einfeldt, *SIAM J. Numer. Anal.* 25, 294–318 (1988),
  doi:10.1137/0725021; Batten, Clarke, Lambert & Causon, *SIAM J. Sci.
  Comput.* 18, 1553–1570 (1997), doi:10.1137/S1064827593260140.
- MUSCL: van Leer, *J. Comput. Phys.* 32, 101–136 (1979),
  doi:10.1016/0021-9991(79)90145-1. Limiters and TVD region: Sweby, *SIAM J.
  Numer. Anal.* 21, 995–1011 (1984), doi:10.1137/0721062.
- SSP-RK3: Shu & Osher, *J. Comput. Phys.* 77, 439–471 (1988),
  doi:10.1016/0021-9991(88)90177-5; Gottlieb, Shu & Tadmor, *SIAM Rev.* 43,
  89–112 (2001), doi:10.1137/S003614450036757X.
- Viscous flux discretisation: Blazek, *Computational Fluid Dynamics:
  Principles and Applications*, 3rd ed., Elsevier (2015), §4.4.
- Sutherland's law: Sutherland, *Phil. Mag.* S5, 36, 507–531 (1893),
  doi:10.1080/14786449308620508.

Verification references are listed with each test below.

## Parameters
| Symbol | Meaning | Value | Unit | Source |
| --- | --- | --- | --- | --- |
| R | molar gas constant | CODATA 2022 | J mol⁻¹ K⁻¹ | `worldsim-constants` |
| γ, M | ratio of specific heats, molar mass | caller | 1, kg mol⁻¹ | caller cites |
| μ, Pr or Sutherland μ_ref, T_ref, S | transport | caller | Pa s, K | caller cites |
| CFL | Courant number | 0.4 default | 1 | numerical, Toro §16.2 |

The solver has no tuned coefficients. The only numerical choices are the
limiter (minmod, van Leer, MC or first order) and the Courant number.

## Validity range
- Continuum: Knudsen number Kn = λ/L ≪ 1 (roughly < 0.01). Inside shock
  waves stronger than about Mach 2 the Navier–Stokes shock thickness is a
  few mean free paths and the continuum description is only approximate
  (Bird, *Molecular Gas Dynamics*, 1994); the inviscid jump conditions stay
  exact.
- Single phase, single component, local thermodynamic equilibrium.
- Ideal-gas closure: dilute gas (Z ≈ 1) with constant heat capacities. For
  air this means roughly 200–600 K and moderate pressure; outside, plug in
  a real equation of state.
- Laminar or directly resolved flow. No turbulence model: turbulence is
  only correct when the grid resolves the Kolmogorov scale (DNS).
- Low Mach number (Ma < 0.1): correct but inefficient (explicit acoustic
  time step) and HLLC adds numerical dissipation that scales with the sound
  speed (Guillard & Viozat, *Comput. Fluids* 28, 63–86 (1999),
  doi:10.1016/S0045-7930(98)00017-6). Resolve the flow accordingly.
- If a stage produces ρ ≤ 0 or p ≤ 0 the step returns `NonPhysicalState`
  instead of continuing.

## Conserved quantities
Mass, momentum and total energy are changed only by boundary fluxes and
source terms; in a periodic box they are constant to rounding (observed
< 10⁻¹³ relative over 400 steps of a discontinuous 2-D problem). Closed
boxes with slip walls conserve mass and energy to the same level.

## Numerical method
- Cell averages on a uniform Cartesian grid, two ghost layers.
- MUSCL reconstruction of primitive variables (ρ, u, v, w, p) with a TVD
  limiter; faces whose reconstructed ρ or p would be non-positive fall back
  to first order there.
- HLLC flux with Einfeldt wave speeds (EOS-independent).
- Viscous fluxes: second-order central differences at faces.
- Unsplit method of lines with SSP-RK3 (third order in time, second order
  in space overall).
- Time step: Δt = CFL · min(1/Σ_d (|u_d|+c)/Δx_d, 1/Σ_d 2ν/Δx_d²),
  ν = max(4μ/3, k/c_v)/ρ.
- Face fluxes of each grid line are computed in parallel and summed
  serially; results are bit-identical across thread counts.

## Verification
| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| Exact Riemann solver star states | Toro (2009) Table 4.3 (Sod); Klingenberg, Schmidt & Waagan, arXiv:0711.4141 eq. 2.4 | 2·10⁻⁵ / 3·10⁻⁶ rel. | pass |
| Exact solver jump conditions, Riemann invariants, 123 problem | Rankine–Hugoniot; Toro §§3.1.3, 4.4 | 10⁻¹² | pass |
| HLLC consistency and exact stationary contact | Toro §10.4 | 10⁻¹² | pass |
| Sod shock tube, 100–800 cells | exact Riemann solution | L1 order 0.6–1.3 per variable (observed 0.76–1.15) | pass |
| Toro tests 2–5 (near vacuum, 10⁵ pressure ratio, shock collision) | exact Riemann solution | runs, L1 converges | pass |
| Same tube along x, y, z | symmetry | bit-identical | pass |
| Isentropic vortex, 32²–128² | translated exact solution (Shu 1998; Yee et al. 1999) | L1 order 1.8–2.5 (observed 2.2–2.35) | pass |
| Periodic box totals, 400 steps | exact conservation | 10⁻¹³ rel. | pass |
| Slip-wall box mass and energy | exact conservation | 10⁻¹³ rel. | pass |
| Uniform gravity free fall | P = P₀ + Mgt, ΔE = ½Mg²t² | 10⁻¹² rel. | pass |
| Becker viscous shock, Pr = ¾, Mach 2 | Becker (1922) exact profile | L1 order 1.8–2.4 (observed 1.84, 1.92) | pass |
| 2-D Taylor–Green decay, Re = 100, Ma 0.3 | Taylor & Green (1937), KE ∝ e^{−4νt} | 1 % at 64² and error ratio > 4 from 32² (observed 15 % → 0.38 %) | pass |
| Lid-driven cavity, Re = 100, 48², Ma 0.1 | Ghia, Ghia & Shin (1982), Table I | max abs u/U error 0.01 (observed 0.0037; 0.0146 at 32²) | pass |

## Known limitations
- Uniform Cartesian grids only; no mesh refinement or curved walls yet.
- Explicit time stepping: low-Mach and highly viscous flows take many steps.
- Low-Mach accuracy: HLLC dissipation scales with the sound speed, so at
  fixed resolution the error grows like 1/Ma. Measured on the Taylor–Green
  energy decay at 64²: 0.38 % (Ma 0.3), 5.3 % (Ma 0.1), 16 % (Ma 0.03); at
  Ma 0.1 it converges as 38 % → 5.3 % → 0.46 % on 32², 64², 128². A
  published low-Mach correction (for example Thornber et al., *J. Comput.
  Phys.* 227, 4873–4894 (2008)) or an implicit/preconditioned scheme is the
  path for nearly incompressible flows such as weather and oceans.
- Walls are adiabatic; isothermal walls are not implemented yet.
- `Outflow` is zero-gradient extrapolation, which reflects part of
  obliquely incident waves; there are no characteristic non-reflecting
  boundaries yet.
- Real-fluid closure: `worldsim-thermo` (M3) provides IAPWS-95 water in
  (T, ρ) form. Plugging it in needs an `EquationOfState` adapter on top of
  the (ρ, e) flash planned in M3; no change to the solver is required.
- No turbulence model, multiphase flow, species transport or reactions yet;
  species and heat release will enter through `SourceTerm` and an extended
  state when M4 chemistry lands.
- The 3-D Taylor–Green transition benchmark (Brachet et al. 1983) needs
  ≥ 256³ cells and is not part of the test suite.
