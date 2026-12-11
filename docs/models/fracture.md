# Model card: linear elastic fracture mechanics (J-integral, K_I)

## Summary
Energy release rate and mode I stress intensity of a crack in a linear
elastic body, evaluated from a finite-element solution with the
equivalent domain integral. Crate `worldsim-solids`, module
`fem::fracture`, plus handbook K solutions in `analytic` and measured rock
fracture toughness in `materials`. Milestone M6c.

## Governing equations
| Symbol | Meaning | SI unit |
| --- | --- | --- |
| J | Rice's J-integral | J m⁻² |
| G | energy release rate per unit crack advance | J m⁻² |
| K_I | mode I stress intensity factor | Pa m^½ |
| K_Ic | fracture toughness (critical K_I) | Pa m^½ |
| E′ | E (plane stress) or E/(1 − ν²) (plane strain) | Pa |
| q | weight function, 1 at the tip, 0 on the domain edge | 1 |

```
J = ∫_Γ (W n₁ − σ_ij n_j ∂u_i/∂x₁) ds                (Rice 1968)
J = ∫_A (σ_ij ∂u_i/∂x₁ − W δ_1j) ∂q/∂x_j dA           (domain form)
G = J = K_I² / E′                                     (Irwin 1957, mode I)
Fracture when K_I ≥ K_Ic;  infinite plate: σ_f = K_Ic / √(πa)   (Griffith–Irwin)
Centre crack, strip of width 2b:  K_I = σ √(πa) F(a/b),
F = [1 − 0.025 (a/b)² + 0.06 (a/b)⁴] √sec(πa/2b)      (Tada, ±0.1 %)
```

## Sources
- Rice, *J. Appl. Mech.* 35, 379 (1968): path-independent J, J = G.
- Irwin, *J. Appl. Mech.* 24, 361 (1957): G = K²/E′.
- Griffith, *Phil. Trans. R. Soc. A* 221, 163 (1921).
- Li, Shih & Needleman, *Eng. Fract. Mech.* 21, 405 (1985); Shih, Moran &
  Nakamura, *Int. J. Fract.* 30, 79 (1986): equivalent domain integral.
- Tada, Paris & Irwin, *The Stress Analysis of Cracks Handbook*, 3rd ed.,
  ASME (2000), Part II (centre crack in a strip; after Feddersen 1966 and
  Isida 1965).
- Backers, *Fracture Toughness Determination and Micromechanics of Rock
  Under Mode I and Mode II Loading*, dissertation, Universität Potsdam
  (2004), Tab. 4-2 p. 24 and Sec. 4.2.2 p. 25
  (https://publishup.uni-potsdam.de/files/210/backers.pdf): K_Ic of six
  rocks by the ISRM Chevron Bend method.

## Parameters
`materials::fracture_toughness_backers_2004()`: Äspö diorite 3.83, Aue
granite 1.60, Mizunami granite 2.38, Carrara marble 2.44, Flechtingen
sandstone 1.15, Rüdersdorf limestone 1.12 MPa m^½ (4 to 6 specimens each,
with the "±" as printed; the thesis does not say whether it is a
standard deviation). These are the non-linearity corrected values
(K_cIC, ISRM 1988 plasticity factor p). For the sandstone the thesis
gives uncorrected 0.66 ± 0.03 and corrected 1.15 ± 0.05 MPa m^½.
Lac du Bonnet granite has no K_Ic yet: none of the sources read for it
(Eberhardt et al. 1999, Szczepanik et al. 2003, Everitt 2001) reports one.

## Validity range
- Linear elastic, small strain, plane strain or plane stress, mode I.
- Straight crack along +x₁ at the tip; traction-free crack faces; no
  body force or thermal strain inside the J domain.
- Small-scale yielding: the process zone must be small next to the crack
  and the ligament. Rock K_Ic depends on specimen size, loading rate,
  water content, temperature and confining pressure; the tabulated values
  are for ambient laboratory conditions with no confinement.
- No crack growth simulation yet (no cohesive zones or phase field).

## Conserved quantities
Not a time-dependent model. Checked instead: J is path independent
(several domains), and J equals the energy release rate obtained from
the strain energy of two crack lengths.

## Numerical method
- Plateau weight q (1 for r ≤ r_in, linear to 0 at r_out) interpolated
  from nodal values; Gauss quadrature of the domain form over all
  elements touching the annulus.
- Meshes geometrically graded towards the tip (smallest element h₀,
  ratio 1.25). Standard Q4 and Q9 elements, no quarter-point singular
  elements.
- K_I = √(E′ J). For a symmetric half model the full J is twice the
  modelled one.

## Verification
| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| Centre crack, a/b = 0.2, Q9, h₀ = a/64, three domains | Tada F(a/b) | 0.2 %; path spread 0.2 % | pass (−0.15 %, −0.06 %, −0.06 %) |
| Same, tip refinement h₀ = a/16, a/32, a/64, Q4 and Q9 | Tada | monotone; finest < 1 %; Q9 error ratio > 1.6 per halving | pass |
| Virtual crack extension G = 2 dU/da (fixed load, ±4h₀) | J of the same model | 0.5 % | pass |
| K_Ic table | Backers 2004 summary, p. XIII (rounded values) | ±0.05 MPa m^½ | pass |

History: the first version asked both Q4 and Q9 to match Tada within
0.5 % on one mesh. Q4 came out −0.8 % (path spread 0.3 %). A refinement
study showed Q4 converging slowly (−0.73 %, −0.48 %, −0.35 % for
h₀ = a/32, a/64, a/128 on the middle domain), as expected for
low-order elements at a r^−½ singularity, while Q9 halves its error per
refinement (−0.12 %, −0.056 %, −0.023 % on the same meshes). The handbook check now uses Q9
at 0.2 %, and Q4 is covered by the convergence test.

## Known limitations
- Mode I only (no interaction integral for K_II, K_III).
- No crack propagation, cohesive zone or phase-field fracture yet.
- No temperature or pressure dependence of K_Ic.
