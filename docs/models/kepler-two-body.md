# Model card: Newtonian two-body problem (Kepler)

## Summary
Two point masses interacting only through Newtonian gravity, in relative
coordinates. The benchmark for long-run orbital accuracy and the first piece
of the gravitation domain (M2).

## Governing equations
Reduced mass μ_r = m₁m₂/(m₁+m₂), k = G m₁ m₂, r the relative position (m),
p = μ_r ṙ (kg m s⁻¹):

H(r, p) = |p|²/(2μ_r) − k/|r|,  ṙ = p/μ_r,  ṗ = −k r/|r|³.

Invariants: energy H, angular momentum L = r × p, Laplace–Runge–Lenz vector
A = p × L − μ_r k r̂ (fixes the orientation and eccentricity e = |A|/(μ_r k)).

Exact bound solution: semi-major axis a = −k/(2H), mean motion
n = √(G(m₁+m₂)/a³), Kepler's equation M = E − e sin E solved by Newton's
method, then r = a(cos E − e) P̂ + a√(1−e²) sin E Q̂.

## Sources
- Goldstein, Poole & Safko, *Classical Mechanics*, 3rd ed. (2002), §§3.7–3.9.
- Murray & Dermott, *Solar System Dynamics*, Cambridge University Press (1999), ch. 2.
- G = 6.674 30(15) × 10⁻¹¹ m³ kg⁻¹ s⁻² from CODATA 2022 (`worldsim-constants`).

## Parameters
| Symbol | Meaning | Value | Unit | Uncertainty | Source |
| --- | --- | --- | --- | --- | --- |
| G | Newtonian constant of gravitation | 6.674 30 × 10⁻¹¹ | m³ kg⁻¹ s⁻² | 2.2 × 10⁻⁵ relative | CODATA 2022 |
| m₁, m₂ | masses | caller | kg | caller | caller |

## Validity range
Newtonian gravity between point masses (or spherically symmetric bodies) that
do not collide. Not valid where general-relativistic effects matter
(e.g. Mercury's perihelion precession, ~43″ per century) or for extended,
tidally deformed bodies. Only bound orbits (H < 0) have an exact solution here.

## Conserved quantities
Energy (bounded error with symplectic methods), angular momentum (conserved
to rounding by Störmer–Verlet and Yoshida, as a quadratic invariant).

## Numerical method
Störmer–Verlet or Yoshida 4 for long runs; Dormand–Prince 5(4) for
error-controlled accuracy.

## Verification
| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| Kepler's equation solved | M = E − e sin E | 10⁻¹³ rad | pass |
| Observed order, Verlet and Yoshida, e = 0.5 | exact solution | ±0.15 / ±0.25 | pass |
| 1000 orbits, Yoshida 4, 1000 steps/orbit | energy, L | energy 10⁻⁷ no trend; L 10⁻¹¹ | pass |
| Verlet time reversibility | identity | 10⁻⁹ relative | pass |
| DOPRI rtol 10⁻¹², 10 orbits | exact solution | 10⁻⁸ of a (measured 2 × 10⁻⁹) | pass |
| DOPRI error falls with tolerance | exact solution | > 30× per 100× tolerance | pass |
| Bitwise determinism | repeat run | identical bits | pass |

## Known limitations
Two bodies only; the N-body problem arrives in M2. Hyperbolic and parabolic
orbits integrate fine but have no exact-solution check yet.
