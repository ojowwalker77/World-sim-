# Model card: linear harmonic oscillator

## Summary
A point mass on an ideal linear spring in one dimension. Used as the first
verification benchmark for every integrator.

## Governing equations
H(q, p) = p²/(2m) + k q²/2, with q the displacement (m), p the momentum
(kg m s⁻¹), m the mass (kg) and k the spring stiffness (N m⁻¹).
Equations of motion: q' = p/m, p' = −k q (Hooke's law).

Exact solution, ω = √(k/m):
q(t) = q₀ cos ωt + p₀/(mω) sin ωt,  p(t) = p₀ cos ωt − mωq₀ sin ωt.

## Sources
- Goldstein, Poole & Safko, *Classical Mechanics*, 3rd ed., Addison-Wesley (2002), §8.6.

## Parameters
| Symbol | Meaning | Unit | Source |
| --- | --- | --- | --- |
| m | mass | kg | caller |
| k | stiffness | N m⁻¹ | caller |

## Validity range
Hooke's law holds for small deformations of an elastic spring (below its
proportional limit). Real springs are not modelled yet; this is an ideal
system for verification.

## Conserved quantities
Energy H. Symplectic integrators keep the energy error bounded, O((ωh)²) for
Störmer–Verlet, with no secular drift.

## Numerical method
Any `worldsim-integrate` method via `SeparableHamiltonian`.

## Verification
| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| Observed order of Verlet, Yoshida 4, RK4, DOPRI 5 | exact solution | ±0.15 of declared order | pass |
| Verlet energy over 10⁶ steps, ωh = 0.1 | backward error analysis | max 10⁻², no trend | pass |
| RK4 energy drifts detectably | amplification factor 1 − (ωh)⁶/144 | decay > 1 % | pass |
| DOPRI forward then backward | identity | 10⁻⁹ | pass |

## Known limitations
One dimension, no damping, no driving force.
