# Model card: finite-strain elasticity (compressible neo-Hookean)

## Summary
Large-deformation elasticity for solids that undergo finite strains and
rotations, crate `worldsim-solids`, module `fem::hyperelastic`: a
compressible neo-Hookean strain energy and a total Lagrangian plane-strain
finite-element solver with Newton iteration. Milestone M6c.

## Governing equations
| Symbol | Meaning | SI unit |
| --- | --- | --- |
| X, x = X + u | reference, current position | m |
| F = ∂x/∂X, J = det F, C = FᵀF | deformation gradient, volume ratio, right Cauchy–Green | 1 |
| μ, λ | Lamé constants (small-strain limit) | Pa |
| W | strain energy per unit reference volume | J m⁻³ |
| P, σ = J⁻¹PFᵀ | first Piola–Kirchhoff, Cauchy stress | Pa |
| b₀, t₀ | body force per reference volume, traction per reference area | N m⁻³, Pa |

```
W(F) = μ/2 (tr C − 3) − μ ln J + λ/2 (ln J)²
P    = μ (F − F⁻ᵀ) + λ ln J F⁻ᵀ
A_iJkL = ∂P_iJ/∂F_kL = μ δ_ik δ_JL + λ F⁻¹_Ji F⁻¹_Lk + (μ − λ ln J) F⁻¹_Li F⁻¹_Jk
Equilibrium (reference)   Div P + b₀ = 0,  P N = t₀ on Γ_t,  u = ū on Γ_u
```

## Sources
- Ciarlet, *Mathematical Elasticity, Vol. I*, North-Holland (1988), §4.10
  (compressible neo-Hookean-type stored energies, polyconvexity, W → ∞ as
  J → 0).
- Bonet & Wood, *Nonlinear Continuum Mechanics for Finite Element
  Analysis*, 2nd ed., Cambridge University Press (2008), §6.4.3
  (compressible neo-Hookean: W, P, elasticity tensor) and ch. 8–9 (total
  Lagrangian discretisation, Newton–Raphson).
- Holzapfel, *Nonlinear Solid Mechanics*, Wiley (2000), §6.5.
- Roache, *Verification and Validation in Computational Science and
  Engineering*, Hermosa (1998): method of manufactured solutions.

## Parameters
μ and λ are the small-strain Lamé constants, so any isotropic material in
the database supplies them (`NeoHookean::from_isotropic`). Whether the
neo-Hookean form is accurate at large strain is material specific: it is
a good model for elastomers up to moderate stretch and for any isotropic
solid at small strain with large rotation. Rocks and minerals fail or
yield (see the plasticity and fracture cards) long before strains where
the choice of hyperelastic form matters; for them this module mainly
adds geometric nonlinearity (large rotation, buckling-free bending).

## Validity range
- Isotropic, isothermal, rate-independent, no damage; plane strain.
- Dead loads (follower pressure not included).
- The tangent solver requires a positive-definite stiffness, so it stops
  at instabilities (buckling, limit points); no arc-length control yet.
- No volumetric-locking treatment: nearly incompressible materials
  (λ ≫ μ) need mixed elements (future).

## Conserved quantities
Static, conservative: P derives from W exactly (checked by finite
differences), the tangent is symmetric (A_iJkL = A_kLiJ), and the weak
form is the stationarity of the potential energy.

## Numerical method
- Lagrange quadrilaterals of any order, (p + 1)² Gauss points.
- Newton–Raphson on the exact tangent with a linearised predictor that
  carries prescribed-displacement increments through the converged
  tangent; skyline LDLᵀ solver; load stepping by a load factor.
- Convergence: relative residual 10⁻¹¹ (default).

## Verification
| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| P = ∂W/∂F and A = ∂P/∂F, general F | central differences | 10⁻⁷ rel. | pass |
| Tangent major symmetry | A_iJkL = A_kLiJ | 10⁻¹² | pass |
| Rigid rotation; objectivity of σ under 63° rotation | σ(RF) = Rσ(F)Rᵀ, P(R) = 0 | 10⁻¹⁰ | pass |
| Tangent at F = I | linear isotropic C | 10⁻¹⁴ | pass |
| Plane-strain stretch λ₁ = 1.5, free lateral face, distorted Q4/Q9 | closed-form λ₂, P₁₁ | 10⁻¹⁰ (nodes), 10⁻⁹ (reaction) | pass |
| Newton convergence in that test | quadratic | exponent > 1.7, ≤ 8 iterations | pass |
| 60° rotation + stretch + shear patch, distorted Q4/Q9 | exact homogeneous map | 10⁻¹⁰ | pass |
| Load 10⁻⁶ μ on a 4:1 cantilever, Q9 | linear FE solution | 10⁻⁴ rel. | pass (1.1 × 10⁻⁵) |
| Manufactured solution, ∣∇u∣ ≈ 0.3, distorted meshes | L² order 2 (Q4), 3 (Q9) | ±0.25 | pass (Q4 1.99, 1.99, 2.00; Q9 3.03, 3.02, 3.01) |

History: the first run of the Q9 manufactured-solution study started at
2 × 2 elements and gave a pre-asymptotic first order of 2.73; the study
now uses 4 to 32 elements per side, as Q4 does. The small-load test first
failed to converge to the default 10⁻¹¹ residual: P = μF + (λ ln J − μ)F⁻ᵀ
cancels terms of size μ, so at a load of 10⁻⁶ μ round-off limits the
relative residual to about 10⁻¹⁰. That test uses 10⁻⁸.

## Known limitations
- Plane strain only; no axisymmetric or 3-D elements yet.
- No incompressible or anisotropic hyperelastic models (Mooney–Rivlin,
  Ogden, fibre-reinforced), no finite-strain plasticity.
- No arc-length or dynamic continuation through instabilities.
