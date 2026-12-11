# Determinism

Goal: the same inputs and seed produce bit-identical results on the same
build, and results that agree to documented tolerances across platforms.

What we do:

- Rust never reorders floating-point arithmetic or contracts `a * b + c`
  into a fused multiply-add unless asked, so basic arithmetic is IEEE 754
  deterministic. We do not use `mul_add` implicitly; where FMA is used, it is
  explicit and the same on every target.
- Transcendental functions (`sin`, `exp`, `powf`, ...) come from the
  platform's libm and can differ in the last bit between platforms. M1 will
  decide whether to switch to a portable implementation (for example the
  `libm` crate) for cross-platform bit identity.
- Parallel reductions use a fixed reduction order, never "whichever thread
  finishes first".
- Every random number generator takes an explicit seed; there is no global
  RNG.
- CI runs on Linux and macOS.

Reference: Rapier's notes on cross-platform determinism,
<https://www.rapier.rs/docs/user_guides/rust/determinism>.
