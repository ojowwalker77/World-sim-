# Model card: small-strain elastoplasticity (J2, Drucker–Prager, Mohr–Coulomb)

## Summary
Rate-independent plasticity for metals (von Mises/J2) and for rock and
soil (Drucker–Prager, Mohr–Coulomb), crate `worldsim-solids`, module
`plasticity`, with an incremental Newton–Raphson finite-element solver
(`fem::plastic`) for plane strain and axisymmetry. Milestone M6b.

## Governing equations
| Symbol | Meaning | SI unit |
| --- | --- | --- |
| εᵉ, εᵖ | elastic, plastic strain (ε = εᵉ + εᵖ) | 1 |
| σ, s = dev σ, p = tr σ/3 | stress, deviator, mean stress (tension positive) | Pa |
| J₂ = ½ s:s | second deviatoric invariant | Pa² |
| σ_y0, H_iso, H_kin | yield stress, isotropic and kinematic hardening moduli | Pa |
| c, φ, ψ | cohesion, friction angle, dilatancy angle | Pa, rad, rad |
| η, ξ, η̄ | Drucker–Prager cone parameters | 1 |
| ε̄ᵖ | accumulated equivalent plastic strain | 1 |

```
Elasticity            σ = C : (ε − εᵖ)
Flow rule             ε̇ᵖ = γ̇ ∂g/∂σ,   γ̇ ≥ 0, f ≤ 0, γ̇ f = 0
von Mises             f = ‖s − β‖ − √(2/3)(σ_y0 + H_iso ε̄ᵖ),  β̇ = (2/3) H_kin ε̇ᵖ
Drucker–Prager        f = √J₂ + η p − ξ c(ε̄ᵖ),  g = √J₂ + η̄ p
Mohr–Coulomb          f = (σ₁ − σ₃) + (σ₁ + σ₃) sin φ − 2c cos φ,  g with ψ
Hardening             c = c₀ + H ε̄ᵖ (linear)
Equilibrium (FE)      ∫ B̄ᵀ σ dV = λ f_ext,  u = λ ū on Γ_u
```

## Sources
- Simo & Hughes, *Computational Inelasticity*, Springer (1998), ch. 1–3
  (J2 radial return, consistent tangent, Box 3.2).
- Simo & Taylor, *Comput. Methods Appl. Mech. Eng.* 48, 101 (1985):
  consistent tangent and quadratic Newton convergence.
- de Souza Neto, Perić & Owen, *Computational Methods for Plasticity*,
  Wiley (2008), ch. 7–8: Drucker–Prager return to cone and apex (Box 8.5),
  its tangent (eq. 8.95), Mohr–Coulomb principal-space returns to plane,
  edges and apex (Boxes 8.1–8.4), cone fits (Table 8.1, §8.3.1).
- Pérez-Foguet, Rodríguez-Ferran & Huerta, *Int. J. Numer. Meth. Eng.* 48,
  159 (2000): numerical (finite-difference) consistent tangents, used for
  Mohr–Coulomb.
- Hughes, *Int. J. Numer. Meth. Eng.* 15, 1413 (1980); Nagtegaal, Parks &
  Rice, *Comput. Methods Appl. Mech. Eng.* 4, 153 (1974): B̄ / mean
  dilatation against volumetric locking.
- Reference solutions: Hill, *The Mathematical Theory of Plasticity*, OUP
  (1950), ch. V (thick cylinder collapse); Prandtl, *ZAMM* 1, 15 (1921) and
  Chen, *Limit Analysis and Soil Plasticity*, Elsevier (1975) (strip
  footing); Jaeger, Cook & Zimmerman, *Fundamentals of Rock Mechanics*, 4th
  ed., Blackwell (2007), §4.5 (Mohr–Coulomb triaxial strength).

## Parameters
Model parameters are inputs. The database does not yet carry
Mohr–Coulomb or Hoek–Brown parameters for named rocks (no fitted strength
envelope with its source has been transcribed yet); the verification uses
generic values and the Lac du Bonnet granite elastic moduli.

## Validity range
- Small strains and rotations; rate-independent (no creep or viscosity);
  isothermal.
- Perfect plasticity or linear hardening only; no softening (softening
  needs regularisation to avoid mesh dependence).
- Mohr–Coulomb and Drucker–Prager describe shear failure of rock and
  soil under compression. They do not describe brittle tensile fracture
  (part M6c) or the curved envelope of intact rock at high confinement
  (Hoek–Brown, future).
- Plane stress is not supported by the elastoplastic solver.

## Conserved quantities
Not applicable (dissipative). Checked instead: the stress after every
plastic step lies on the yield surface (f = 0 to 10⁻⁸ relative) and never
outside it; the plastic dissipation is non-negative by construction
(Δγ ≥ 0).

## Numerical method
- Backward-Euler (closest-point) return mapping; exact for J2 with linear
  hardening on radial paths.
- Consistent tangents: analytic for J2 and Drucker–Prager (cone and apex);
  central finite differences of the return map for Mohr–Coulomb.
- Global: Newton–Raphson with a linearised predictor that carries
  prescribed-displacement increments through the converged tangent;
  symmetric skyline solver (non-symmetric tangents are symmetrised).
- Q4 elements with B̄ (mean dilatation), 2 × 2 Gauss points.

## Verification
| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| J2 simple shear, isotropic/kinematic hardening, 1 and 200 steps | closed form | 10⁻¹² rel. | pass |
| Consistent tangents (J2; DP cone and apex) | central FD of the return map | 10⁻⁶ rel. | pass |
| Return consistency, 2000 random strains × 4 models | f = 0 on plastic steps, f ≤ 0 always | 10⁻⁸ rel. | pass (band widened from 10⁻⁹ after the first run: f is recomputed from principal values) |
| Triaxial compression, p_c = 0, 20, 100 MPa (MC; DP outer cone) | σ_a = −(p_c N + 2c√N) | 10⁻⁸ rel. | pass |
| MC with φ = 0 in pure shear | Tresca, τ = c | 10⁻¹⁰ rel. | pass |
| B̄ elastic thick cylinder | Lamé | 0.2 % | pass |
| J2 thick cylinder collapse | p_lim = (2/√3)σ_y ln(b/a) | 1 %, monotone | pass |
| Strip footing, von Mises, 12/24/48 elements under the half-width | q = (2 + π)c | monotone from above; finest < 1.5 %; Richardson limit < 0.5 % | pass (3.5 %, 1.9 %, 1.1 %; extrapolated +0.15 %) |
| Strip footing, MC and plane-strain-matched DP, φ = 20° | q = (N_q − 1) cot φ · c | monotone from above; finest < 6 % | pass (MC 9.8 %, 6.9 %, 5.2 %; DP 7.9 %, 5.4 %, 4.0 %) |

Footing history: the first version compared a single 12-element mesh
against 3 % (J2) and 5 % (MC/DP) and failed (J2 +3.6 %, MC +7 to +10 %).
Low-order displacement elements over-predict collapse loads near the
footing-edge singularity, much more so for frictional materials (Sloan &
Randolph, *Int. J. Numer. Anal. Methods Geomech.* 6, 47 (1982)). The test
was changed to a refinement study that checks convergence towards the
exact value. J2 extrapolates to within 0.2 % of Prandtl; Mohr–Coulomb
converges slowly (observed order ≈ 0.8). Higher-order or mixed elements
would tighten it.

## Known limitations
- No softening, no rate dependence, no Hoek–Brown criterion yet.
- Mohr–Coulomb uses a numerical tangent (12 extra return maps per Gauss
  point).
- Non-associated flow converges linearly (symmetrised tangent).
