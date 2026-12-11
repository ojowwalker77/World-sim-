# world-sim

A world-simulation engine built from real physics, chemistry and mathematics.
It will become a game later; first it has to be right.

Every value carries an SI unit, every constant has a published source, every
model is a documented equation with a stated range of validity, and nothing is
merged until it passes verification against analytic solutions and reference
data. See the [architecture and roadmap proposal](https://claude.ai/artifact/5onjUaYq2hQbdMfinJg19f).

## Status

**M0 Foundations** (this milestone)

| Crate | What it does |
| --- | --- |
| `worldsim-units` | SI quantities with compile-time dimensional analysis, built on [`uom`](https://docs.rs/uom). Adding metres to seconds is a compile error. |
| `worldsim-constants` | All 355 CODATA 2022 recommended values, generated at build time from the NIST data file, with uncertainties. The seven SI defining constants, exact derived constants at full `f64` precision, and typed versions of the common ones. |

Next: **M1** integrators (Störmer–Verlet, Yoshida 4, RK4, Dormand–Prince 5(4))
and the verification harness.

## Build and test

```sh
cargo test --workspace
```

The M0 gate, all checked in CI:

- The vendored NIST file matches its pinned SHA-256, or the build fails.
- A second, independent parser reads the NIST file and every generated value,
  uncertainty and unit matches it digit for digit.
- The SI defining constants are exact and equal the table.
- Exact constants NIST prints truncated (ħ, R, F, σ, K_J, R_K, c₂, Φ₀) are
  computed from the defining constants and agree with every printed digit.
- Physical consistency: μ₀ = 2αh/(e²c), ε₀ = 1/(μ₀c²), R∞ = α²mₑc/2h,
  a₀ = ħ/(αmₑc), E_h = α²mₑc², and others hold within 3× the propagated
  standard uncertainty.
- Unit errors fail to compile (`compile_fail` doctests).

## Layout

```
crates/units       SI quantity types
crates/constants   CODATA 2022 table, defining and derived constants
  data/            vendored NIST listing (see data/README.md)
docs/              engineering rules, model-card template, determinism notes
```
