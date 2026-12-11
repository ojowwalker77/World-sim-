# Model card: torque-free rigid body

## Summary
Rotation of a rigid body with no external torque: angular momentum and
orientation. The basis for spinning bodies (planets, debris, tools, vehicles)
once torques are added.

## Governing equations
Principal-axis body frame, angular momentum L (body components), principal
moments I₁, I₂, I₃ (kg m²), ω = (L₁/I₁, L₂/I₂, L₃/I₃):

- Euler's equations: dL/dt = L × ω.
- Orientation R (body → space): dR/dt = R ω̂.
- Kinetic energy H = Σ Lₖ²/(2Iₖ).

Invariants: H, |L|, and the space-frame angular momentum R L.

## Sources
- Landau & Lifshitz, *Mechanics*, 3rd ed. (1976), §§35–37 (Euler's
  equations; general solution in Jacobi elliptic functions, eq. 37.10).
- Goldstein, Poole & Safko, *Classical Mechanics*, 3rd ed. (2002), §5.6
  (symmetric top).
- Dullweber, Leimkuhler & McLachlan, "Symplectic splitting methods for rigid
  body molecular dynamics", J. Chem. Phys. 107 (1997) 5840.
- Abramowitz & Stegun, *Handbook of Mathematical Functions* (1964), §16.4
  (AGM computation of sn, cn, dn) and Table 17.1 (K(m)).

## Parameters
| Symbol | Meaning | Unit | Source |
| --- | --- | --- | --- |
| I₁, I₂, I₃ | principal moments of inertia | kg m² | caller; must satisfy Iᵢ ≤ Iⱼ + Iₖ |

## Validity range
Perfectly rigid bodies (no deformation, no internal dissipation) with no
external torque. Real bodies with internal friction relax to rotation about
the axis of largest moment; that is not modelled.

## Conserved quantities
Splitting integrator: |L| and orthogonality of R preserved exactly per
sub-flow (rounding only); energy error bounded, no drift.

## Numerical method
Symmetric splitting H₁(h/2) H₂(h/2) H₃(h) H₂(h/2) H₁(h/2), each sub-flow an
exact rotation about a principal axis. Order 2, symplectic, reversible.

## Verification
| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| Jacobi sn, cn, dn identities, derivative, sn(K) = 1 | A&S 16, 17.1 | 10⁻¹⁴ / 10⁻⁸ | pass |
| Symmetric top, observed order | exact precession | 2 ± 0.15 | pass |
| Asymmetric body: elliptic solution satisfies Euler's equations | finite differences | 10⁻⁷ | pass |
| Asymmetric body, observed order | Landau & Lifshitz 37.10 | 2 ± 0.15 | pass |
| 10⁶ steps: |L|, orthogonality, space-frame L | invariants | 10⁻¹¹ / 10⁻¹¹ / 10⁻¹⁰ | pass |
| 10⁶ steps: energy | bounded, no trend | < 10⁻³ | pass |
| Intermediate-axis (Dzhanibekov) flip, orientation | independent DOPRI solution of dR/dt = R ω̂ | 10⁻⁵ after 30 s, flip occurs | pass |
| Unphysical inertia rejected | triangle inequality | panic | pass |

## Known limitations
No torques, no coupling to translation or gravity gradients yet.
