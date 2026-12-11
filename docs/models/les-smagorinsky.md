# Model card: Smagorinsky–Lilly sub-grid turbulence (LES)

## Summary
Eddy-viscosity closure for large-eddy simulation in the Boussinesq solver
(`worldsim_fluids::boussinesq::Smagorinsky`, `Boussinesq::with_smagorinsky`).
It represents the momentum and heat carried by eddies smaller than the grid,
so that atmosphere and ocean flows at real Reynolds numbers (10⁸ and more),
which no grid can resolve down to the Kolmogorov scale, can be simulated.

## Governing equations
The filtered Boussinesq equations (see `boussinesq-flow.md`) gain the
divergence of the sub-grid stress and heat flux:
```
∂u_i/∂t + … = … + ∂_j (2 ν_t S_ij)
∂T/∂t   + … = … + ∂_j (κ_t ∂_j T)
S_ij = ½ (∂_j u_i + ∂_i u_j),  |S| = (2 S_ij S_ij)^½
ν_t = (C_s Δ)² |S|,  κ_t = ν_t / Pr_t
C_s = (1/π) (3 C_K / 2)^(−3/4)            (Lilly 1967)
Δ = (Δx Δy Δz)^(1/3)  over active directions (Deardorff 1970)
```
| Symbol | Meaning | SI unit |
| --- | --- | --- |
| S_ij | resolved strain-rate tensor | s⁻¹ |
| ν_t, κ_t | eddy viscosity, eddy diffusivity | m² s⁻¹ |
| Δ | filter width | m |
| C_s | Smagorinsky coefficient | 1 |
| C_K | three-dimensional Kolmogorov constant, E(k) = C_K ε^{2/3} k^{−5/3} | 1 |
| Pr_t | turbulent Prandtl number | 1 |

The isotropic part of the sub-grid stress is absorbed into the pressure.

## Sources
- Smagorinsky, *Mon. Weather Rev.* 91, 99–164 (1963),
  doi:10.1175/1520-0493(1963)091<0099:GCEWTP>2.3.CO;2 (the model, built
  for general circulation of the atmosphere).
- Lilly, *Proc. IBM Sci. Comput. Symp. Environ. Sci.*, 195–210 (1967): C_s from the inertial-range spectrum with a sharp
  cutoff at k_c = π/Δ, by requiring the model to drain the cascade rate ε.
  Textbook derivation: Pope, *Turbulent Flows*, CUP (2000), §13.4.3.
- Deardorff, *J. Fluid Mech.* 41, 453–480 (1970),
  doi:10.1017/S0022112070000691 (Δ on anisotropic grids).
- Kolmogorov constant: Sreenivasan, *Phys. Fluids* 7, 2778–2784 (1995),
  doi:10.1063/1.868656, mean of all experiments for the one-dimensional
  constant C₁ = 0.53, standard deviation 0.055 (Fig. 3); isotropy relation
  C_K = (55/18) C₁ ≈ 1.62: Yeung & Zhou, *Phys. Rev. E* 56, 1746–1752
  (1997) (read as NASA CR-97-206251, ICASE Report 97-64, retrieved
  2026-12-11).
- Turbulent Prandtl number: Kays, *J. Heat Transfer* 116, 284–295 (1994)
  (≈ 0.85 near walls); the caller chooses it.

## Parameters
| Symbol | Meaning | Value | Unit | Uncertainty | Source |
| --- | --- | --- | --- | --- | --- |
| C_K | Kolmogorov constant (3-D) | 1.62 = (55/18)·0.53 | 1 | ±0.17 (from σ of C₁) | Sreenivasan 1995; Yeung & Zhou 1997 |
| C_s | Lilly coefficient for C_K = 1.62 | 0.164 | 1 | 0.155–0.174 | Lilly 1967 |
| Pr_t | turbulent Prandtl number | caller's choice | 1 | flow-dependent | Kays 1994 |

## Validity range
Lilly's derivation assumes the grid cutoff lies in an isotropic inertial
range: Δ must be much smaller than the energy-containing eddies and much
larger than the Kolmogorov scale. The model is purely dissipative (no
backscatter) and does not vanish in laminar shear or at walls, so it is
too dissipative in transitional flow and in wall layers that are not
resolved (Pope 2000, §13.4). Outside this range the engine still runs the
same equations; the results are then a coarse model, not a prediction.

## Conserved quantities
Momentum and heat exactly (flux form; 10⁻¹² relative in tests). The
sub-grid energy production −Σ 2ν_t S_ij S_ij is non-positive at the
discrete level, so with ν = κ = 0 kinetic energy and temperature variance
decrease every step.

## Numerical method
ν_t at cell centres from |S|, with the normal strains at centres and the
squared shear strains averaged from the four surrounding cell edges; the
stress divergence in flux form on the MAC grid, with ν_t averaged to the
edges; κ_t averaged to faces. Ghost values of ν_t: periodic copy or zero
normal gradient at walls. The diffusive time-step limit uses
max(ν, κ) + max ν_t / min(1, Pr_t) over the current field.

## Verification
| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| Lilly coefficient | C_s = (1/π)(3C_K/2)^{−3/4}, inverse gives C_K | exact, 10⁻¹⁴ | pass (0.164) |
| Model dissipation of the Taylor–Green field, fixed Δ, 16²–64², three plane orientations | continuous model: dE/dt / E = −(C_sΔ)² 512/(9π²) | order 1.8–2.4, fine grid < 0.5 % | pass (2.02, 2.01; 0.12 %) |
| Periodic 3-D inviscid LES, 200 steps | flux form, dissipative closure | momentum 10⁻¹², heat 10⁻¹³, energy and T variance fall every step | pass |
| Plane Couette flow between no-slip walls | exact linear profile, uniform ν_t | 10⁻¹² | pass |
| Decaying grid turbulence (Comte-Bellot & Corrsin 1971) | measured spectra at tU₀/M = 42, 98, 171 | pre-registered: resolved energy within 10 % at 98 and 171 | **pending** (data file not reachable from the build environment) |

## Known limitations
- Constant C_s: no dynamic procedure (Germano et al. 1991) and no wall
  damping, so wall-bounded flows need resolved wall layers or a wall
  model.
- The validation against laboratory turbulence (Comte-Bellot & Corrsin
  1971) is pending the data file (AGARD AR-345 database, case HOM00).
- No stratification correction to ν_t (e.g. Lilly 1962 Richardson-number
  factor), which stably stratified atmosphere and ocean flows will need.
