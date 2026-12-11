# Model card: operator splitting

## Summary
Advances a coupled evolution made of several physics, each with its own
solver, by composing the solvers' sub-steps in a documented order
(`worldsim_coupling::splitting`). It is how fluids, chemistry, phase change,
heat conduction and mechanics will advance together in one world step.

## Governing equations
A coupled system dy/dt = A₁(y) + … + Aₙ(y) with sub-flows φᵢ(h), the
solution operators of dy/dt = Aᵢ(y) over a step h.

| Scheme | Composition over one step h | Global order |
| --- | --- | --- |
| Lie–Trotter | φₙ(h) ∘ … ∘ φ₁(h) | 1 |
| Strang | φ₁(h/2) ∘ … ∘ φₙ₋₁(h/2) ∘ φₙ(h) ∘ φₙ₋₁(h/2) ∘ … ∘ φ₁(h/2) | 2 |
| Triple jump | S(w₁h) ∘ S(w₀h) ∘ S(w₁h), S = Strang, w₁ = 1/(2 − 2^{1/3}), w₀ = 1 − 2w₁ | 4 |

The leading Lie error is (h²/2)[A, B] per step (Baker–Campbell–Hausdorff);
symmetric composition cancels all even-order local terms, so Strang is
second order. The splitting error adds to each sub-solver's own error, so
the composite order is min(splitting order, sub-solver orders).

## Sources
- H. F. Trotter, *Proc. Amer. Math. Soc.* 10 (1959) 545–551.
- G. Strang, *SIAM J. Numer. Anal.* 5 (1968) 506–517.
- H. Yoshida, *Phys. Lett. A* 150 (1990) 262–268; M. Suzuki, *Phys. Lett. A*
  146 (1990) 319–323 (triple-jump coefficients).
- Q. Sheng, *IMA J. Numer. Anal.* 9 (1989) 199–212; D. Goldman, T. J. Kaper,
  *SIAM J. Numer. Anal.* 33 (1996) 349–367: any splitting of order > 2 with
  real coefficients has a negative step in every operator.
- R. I. McLachlan, G. R. W. Quispel, "Splitting methods", *Acta Numerica* 11
  (2002) 341–434; W. Hundsdorfer, J. G. Verwer, *Numerical Solution of
  Time-Dependent Advection–Diffusion–Reaction Equations*, Springer (2003),
  ch. IV.

## Parameters
None: the coefficients are exact numbers given above.

## Validity range
- Lie and Strang: any sub-flows, including dissipative ones (diffusion,
  stiff reaction, phase change).
- Triple jump: only reversible sub-flows (Hamiltonian dynamics, advection,
  oscillation), because w₀ < 0 runs every sub-flow backwards in time.
  Running diffusion or reaction backwards is ill-posed. `SplittingInfo::
  backward_substeps` flags this so a scheduler can refuse it.
- Stiff splitting: when one operator is much faster than the others,
  Strang's order can drop for the slow components (order reduction;
  Hundsdorfer & Verwer 2003, §IV.3). The coupled tests that matter (for
  example reacting flow) measure the observed order and do not assume it.

## Conserved quantities
Splitting conserves what every sub-flow conserves: if each φᵢ conserves Q
exactly, so does any composition. For quantities that cross between
operators, see `conjugate-heat-transfer.md` and the `Budget` ledger.

## Numerical method
`Splitting::step(&mut [&mut dyn SubFlow<S>], state, t, h)`. Non-autonomous
sub-flows get the start time of each sub-step (Strang: the second half
steps start at t + h/2).

## Verification
| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| Lie order on rotation + anisotropic decay (non-commuting 2×2) | exact matrix exponential | observed order 1 ± 0.05 | pass |
| Strang order, 2 and 3 operators | exact matrix exponential | 2 ± 0.05 | pass |
| Triple-jump order, rotation + shear | exact matrix exponential | 4 ± 0.1 | pass |
| Commuting operators | exact | error < 1e-14 for every scheme | pass |
| Call order and sub-step times of Strang | definition | exact | pass |

## Known limitations
- No adaptive step or error estimate for the splitting error yet (an
  embedded Lie/Strang pair could provide one).
- No scheduler yet that maps world modules to sub-flows and chooses the
  scheme; the coupled cases call `step` directly.
