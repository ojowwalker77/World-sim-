# Model card: heat conduction driving thermal stress (thermal shock)

## Summary
Transient heat conduction feeding quasi-static thermoelastic stress on the
same finite-element mesh (`worldsim_coupling::thermoelastic`, using the
`worldsim-solids` heat and elasticity solvers unchanged). First case: a
long fused-silica rod at 200 °C quenched in iced water.

## Governing equations
Coupled linear thermoelasticity (Duhamel–Neumann):

```
∇·σ = ρ ü,     σ = C:ε − (3λ+2μ) α ΔT I
ρ c ∂T/∂t = ∇·(k∇T) − (3λ+2μ) α T₀ ∂(tr ε)/∂t
```

The engine solves the *uncoupled, quasi-static* limit: conduction alone
for T, then ∇·σ = 0 with ΔT = T − T_ref at the time of interest. The two
dropped terms are bounded, and the bounds are checked in the test:

| Dropped term | Measure | Value in the case | Required |
| --- | --- | --- | --- |
| strain-rate heating | δ = Eα²T₀(1+ν)/((1−2ν)(1−ν)ρc) | 1.4e-5 | < 1e-4 |
| inertia | κ/(L c_P) (transit / diffusion time) | ~1e-8 | < 1e-6 |

Reference solution (solid cylinder radius b, surface temperature lowered
by ΔT₀ at t = 0, no axial strain):

```
ΔT(r,t) = ΔT₀ [ (2/b) Σ exp(−κ αₙ² t) J₀(r αₙ)/(αₙ J₁(b αₙ)) − 1 ],   J₀(b αₙ) = 0
σ_r = αE/(1−ν) [ (1/b²)∫₀ᵇ ΔT r dr − (1/r²)∫₀ʳ ΔT r dr ]
σ_θ = αE/(1−ν) [ (1/b²)∫₀ᵇ ΔT r dr + (1/r²)∫₀ʳ ΔT r dr − ΔT ]
σ_z = ν(σ_r + σ_θ) − αE ΔT
```

with ∫₀ʳ J₀(αs) s ds = r J₁(αr)/α, so the stresses are exact series too.

## Sources
- B. A. Boley, J. H. Weiner, *Theory of Thermal Stresses*, Wiley (1960),
  ch. 1–2 (coupled equations, coupling parameter, quasi-static and
  uncoupled limits).
- S. P. Timoshenko, J. N. Goodier, *Theory of Elasticity*, 3rd ed.,
  McGraw-Hill (1970), ch. 13 (long circular cylinder); formulas as given by
  A. Bertarelli, "Beam-induced damage mechanisms and their calculation",
  arXiv:1608.03056, §2.3.4, eqs. 8a, 8b, 9 (read 2026-12-11).
- H. S. Carslaw, J. C. Jaeger, *Conduction of Heat in Solids*, 2nd ed.,
  Oxford (1959), ch. VII (solid cylinder, constant surface temperature).
- Bessel functions: Abramowitz & Stegun (1964) eqs. 9.1.27, 9.1.46 (Miller
  backward recurrence), 9.5.12 (McMahon zeros); checked against SciPy 1.18.1.
- Material: Corning, "HPFS 7979, 7980, 8655 Fused Silica, Optical Materials
  Product Information", November 2025,
  <https://www.corning.com/media/worldwide/csm/documents/HPFS_Product_Brochure_All_Grades_2025_11.pdf>
  (read 2026-12-11).

## Parameters
| Symbol | Meaning | Value | Unit | Source |
| --- | --- | --- | --- | --- |
| ρ | density | 2200 | kg m⁻³ | Corning 2025 (25 °C) |
| E | Young's modulus | 73 | GPa | same |
| ν | Poisson's ratio | 0.16 | 1 | same |
| c | specific heat | 770 | J kg⁻¹ K⁻¹ | same |
| k | thermal conductivity | 1.38 | W m⁻¹ K⁻¹ | same |
| α | mean expansion 0–200 °C (ASTM E-228) | 0.57e-6 | K⁻¹ | same |
| σ_t | tensile strength | 54 | MPa | same |

Properties are held constant over 0–200 °C (the 25 °C values; α is the
0–200 °C mean). Their temperature dependence is not modelled.

## Validity range
Small strains, linear isotropic elasticity, δ ≪ 1 and quasi-static loading
(both checked numerically). Stress-free reference state at T_ref. No
cracking: the model reports the stress; fracture is decided elsewhere
(`fracture.md`).

## Conserved quantities
Heat: the solids conduction solver conserves ∫ρcT dV in insulated bodies
to round-off (its own test). Elastic equilibrium is solved exactly per
evaluation (no time integration in the mechanics).

## Numerical method
Axisymmetric Q9 elements graded towards the surface (self-similar
grading); Crank–Nicolson conduction started from the exact solution at
t₀ = 1 s (smooth data, so the design order shows); w = 0 on the end faces
(plane strain), u_r = 0 on the axis. The elastic solve uses the nodal
temperatures of the same mesh, interpolated by the element shape
functions.

## Verification
Pre-registered tolerances.

| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| Bessel J₀, J₁ at 1–150; zeros 1–5 and 40 | SciPy 1.18.1 | 1e-15 abs; 1e-14 rel | pass |
| Series limits: axis unchanged early, surface at bath, uniform late, σ_r(b) = 0, σ_r = σ_θ on the axis, hoop tension at surface | exact properties | 1e-9 K / 1e-6 relative | pass |
| Rod quench 200 °C → 0 °C, stresses along the radius at 20 s, 4 grids (16–128 elements, Δt ∝ h) | Timoshenko–Goodier + Bessel series | order 2 ± 0.3; finest < 2e-5 of αEΔT/(1−ν); surface hoop < 1e-4 relative; temperature < 1e-4 K | pass (orders 1.74, 1.88, 1.94; finest 1.0e-5) |
| Peak surface hoop stress over the quench | αEΔT/(1−ν) = 9.9 MPa at t → 0⁺ | 2 % at 1 ms; never exceeded | pass |
| Coupling parameter and inertia ratio | uncoupled quasi-static theory | δ < 1e-4, ratio < 1e-6 | pass |

Result: the quenched rod's surface reaches at most 9.9 MPa of tension,
below the 54 MPa tensile strength. The rod survives, and it would take a
quench of about 1090 K to reach the strength (upper bound, since the peak
is instantaneous at the surface).

## Known limitations
- One-way coupling: temperature-dependent properties, strain heating and
  dynamic (inertial) thermal shock are not included; each is checked to be
  negligible here but would matter for laser or impact heating.
- No rock with a complete sourced thermal set yet (Lac du Bonnet granite
  lacks α, k, c_p in the materials database), hence fused silica.
