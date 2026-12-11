# Model card: N-body gravity (Newtonian, optional 1PN solar term)

## Summary
Point masses under mutual Newtonian gravity, optionally with the first
post-Newtonian (general relativity) correction from the Sun. This is the
gravitation domain of the engine and is validated against NASA JPL's
planetary ephemeris.

## Governing equations
Newton: r̈ᵢ = −Σ_{j≠i} GMⱼ (rᵢ − rⱼ)/|rᵢ − rⱼ|³.

Optional 1PN Schwarzschild term from the central body (harmonic gauge),
with r, v relative to that body:
a_GR = GM/(c² r³) · [(4GM/r − v²) r + 4(r·v) v].

Invariants (Newtonian): total energy, linear momentum, angular momentum.

## Sources
- Newton's law of universal gravitation; Murray & Dermott, *Solar System Dynamics* (1999), ch. 6.
- GM values: JPL DE440, Park et al., Astron. J. 161:105 (2021), as listed at
  <https://ssd.jpl.nasa.gov/astro_par.html> (retrieved 2026-12-11).
- 1PN term: Benítez & Gallardo, Celest. Mech. Dyn. Astron. 101 (2008) 289,
  arXiv:0709.1160; C. M. Will, *Theory and Experiment in Gravitational Physics* (2018).
- c: SI defining constant (`worldsim-constants`).
- Reference trajectories: JPL Horizons (DE441), see `crates/mechanics/data/README.md`.

## Parameters (DE440 GM, km³ s⁻²)
| Body | GM |
| --- | --- |
| Sun | 132 712 440 041.279 419 |
| Mercury | 22 031.868 551 |
| Venus | 324 858.592 000 |
| Earth + Moon | 398 600.435 507 + 4 902.800 118 |
| Mars system | 42 828.375 816 |
| Jupiter system | 126 712 764.100 000 |
| Saturn system | 37 940 584.841 800 |
| Uranus system | 5 794 556.400 000 |
| Neptune system | 6 836 527.100 580 |
| Pluto system | 975.500 000 |

## Validity range
Point masses or spherically symmetric bodies, speeds ≪ c, no collisions or
close encounters below the bodies' radii. Neglected in the Solar System
model: asteroid and Kuiper-belt masses, the Sun's oblateness (J₂), tides,
Earth–Moon separation inside the EMB, and 1PN terms from bodies other than
the Sun.

## Conserved quantities
Newtonian: energy, linear and angular momentum. Symplectic integration keeps
the energy error bounded; momentum and angular momentum are conserved to
rounding by the pairwise-symmetric force sum.

## Numerical method
Newtonian: Yoshida 4 (fixed step). With the 1PN term (velocity-dependent):
Dormand–Prince 5(4).

## Verification and validation
Tolerances below were set before the first comparison run, from the size of
the neglected physics.

| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| Integrator convergence: h = 0.05 d vs 0.025 d vs adaptive | self | < 1 km all bodies | pass |
| Energy, momentum, angular momentum over 1 year | Newtonian invariants | 10⁻¹⁰ / 10⁻¹³ / 10⁻¹² relative | pass |
| Newtonian, 1 year from 2026-01-01 TDB | JPL Horizons (DE441) | Mercury < 10⁻⁵ r; others < 10⁻⁶ r | pass (worst: Venus 97 km = 9 × 10⁻⁷ r) |
| With solar 1PN term | JPL Horizons (DE441) | Mercury error < 0.1 × Newtonian error | pass (49 km → 0.28 km) |
| With solar 1PN term, Earth and Moon as separate bodies | JPL Horizons (DE441) | every body < 20 km after 1 year | pass (Earth 0.32 km, Moon 13.6 km, all others < 0.7 km) |

Expected size of the dominant residual: without GR, Mercury's mean motion
differs by δn/n ≈ 3GM☉/(c²a) ≈ 8 × 10⁻⁸, about 10² km of along-track error
after one year.

First comparison (2026-12-11) showed the Earth–Moon barycenter residual grew
from 44 km to 105 km when the 1PN term was added, while Mercury fell from
49 km to 0.3 km. Hypothesis: the EMB is not a point mass; the Sun's tidal
force on the Earth–Moon pair accelerates the barycenter (≈ GM☉ d²/r⁴ times a
mass-ratio factor ≈ 5 × 10⁻¹⁰ m s⁻²). The last row tests this by modelling
Earth and Moon separately; its tolerance was set before that run. Result:
Earth's residual fell to 0.32 km, confirming the hypothesis. The remaining
Moon residual (13.6 km) is consistent with unmodelled Earth oblateness (J₂)
and tides acting on the lunar orbit, the next physics to add for the
Earth–Moon system.

## Known limitations
No asteroids, no solar J₂, Earth and Moon not separated, no light-time or
aberration (positions are geometric, barycentric, ICRF).
