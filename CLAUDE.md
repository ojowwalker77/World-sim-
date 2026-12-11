# world-sim: rules for Claude

Read `docs/engineering-rules.md` first. In short:

- This is a simulation engine, not a game yet. Only real, documented physics,
  chemistry and mathematics. No gameplay approximations or tuned fudge factors.
- Before modelling anything new, research the real science and write a model
  card with sources (`docs/model-card-template.md`).
- Physical values use `worldsim-units` types; constants come from
  `worldsim-constants` (CODATA 2022), never typed by hand.
- Every model needs verification tests: analytic solutions, convergence order,
  conservation over long runs, and reference data.
- Run `cargo fmt --all`, `cargo clippy --workspace --all-targets -- -D warnings`
  and `cargo test --workspace` before pushing.
