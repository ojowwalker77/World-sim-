# Engineering rules

These rules apply to every change. They exist so that "realistic" is
something a test can check.

1. **No bare physical numbers.** Physical values are `worldsim-units`
   quantities. A raw `f64` is allowed only for dimensionless numbers or
   inside a numerical kernel that documents its units.
2. **Every constant and parameter has a source.** Fundamental constants come
   from `worldsim-constants`. Material and model parameters cite a paper,
   standard or reference database (NIST, IAPWS, JANAF, ...) with a version.
3. **Research before code.** A new model starts with a model card
   (`docs/model-card-template.md`): governing equations, source, validity
   range, conserved quantities, and the tests that will prove it.
4. **No gameplay fudge factors.** If a model is too expensive, use a coarser
   model that is still physically valid in that regime, and say so in the
   model card. Never tune a coefficient to make something look right.
5. **Verified before merged.** Each model ships with: analytic-solution tests,
   a convergence-order test, long-run invariant tests, and comparison with
   reference data where it exists.
6. **Deterministic.** Same inputs and seed give the same bits on the same
   build. See `determinism.md`.
