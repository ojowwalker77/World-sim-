# Model card: linear thermoelastic solids, heat conduction in solids, elastic waves and contact

## Summary
Small-strain mechanics of solids and the material data to drive it, crate
`worldsim-solids` (milestone M6a, the first part of solid mechanics and
materials). It provides Hooke's law for isotropic and anisotropic crystals,
polycrystal averages and elastic wave speeds; a finite-element solver for
thermoelastic statics, transient heat conduction, explicit elastodynamics and
frictionless contact in plane strain, plane stress and axisymmetry; closed-form
reference solutions; and a database of measured mineral and rock properties.
Plasticity (J2, Drucker–Prager, Mohr–Coulomb), fracture and finite strain
follow in later parts.

## Governing equations
| Symbol | Meaning | SI unit |
| --- | --- | --- |
| u | displacement | m |
| ε = ½(∇u + ∇uᵀ) | small strain | 1 |
| σ | Cauchy stress | Pa |
| C | elastic stiffness tensor (Voigt C_IJ) | Pa |
| K, G, E, ν, λ | bulk, shear, Young's moduli, Poisson's ratio, Lamé λ | Pa, –|
| α | linear thermal expansion coefficient | K⁻¹ |
| T, ΔT | temperature and its change from the stress-free state | K |
| k | thermal conductivity | W m⁻¹ K⁻¹ |
| ρ, c_p | density, specific heat capacity | kg m⁻³, J kg⁻¹ K⁻¹ |
| b, t̄ | body force density, surface traction | N m⁻³, Pa |

```
Equilibrium (static)     ∇·σ + b = 0
Equation of motion       ρ ü = ∇·σ + b
Duhamel–Neumann          σ = C : (ε − α ΔT I)
Isotropic C              σ = λ tr(ε) I + 2G ε,  K = λ + 2G/3
Heat equation            ρ c_p ∂T/∂t = ∇·(k ∇T) + s
Newton cooling           −k ∂T/∂n = h (T − T∞)
Christoffel              det(C_ijkl n_j n_l − ρ v² δ_ik) = 0
Voigt / Reuss bounds     9K_V = ΣC_ii(1..3) + 2ΣC_ij(i<j≤3), 1/K_R = ΣS_ii + 2ΣS_ij, …
Hill estimate            K_H = (K_V + K_R)/2, G_H = (G_V + G_R)/2
Signorini contact        g ≥ 0, p ≥ 0, p g = 0 (frictionless)
```

2-D reductions: plane strain (ε₃₃ = 0), plane stress (σ₃₃ = 0) and
axisymmetry (coordinates r, z; hoop strain u_r/r). Plane problems are per
metre of thickness; axisymmetric ones integrate the full 2π ring.

## Sources
- Elasticity: Landau & Lifshitz, *Theory of Elasticity*, 3rd ed. (1986);
  Timoshenko & Goodier, *Theory of Elasticity*, 3rd ed., McGraw-Hill (1970);
  Barber, *Elasticity*, 3rd ed., Springer (2010).
- Crystal stiffness forms, Voigt notation, Bond rotation, Christoffel
  equation: Nye, *Physical Properties of Crystals*, OUP (1957); Auld,
  *Acoustic Fields and Waves in Solids*, Vol. 1, 2nd ed., Krieger (1990).
- Stability: Born & Huang, *Dynamical Theory of Crystal Lattices*, OUP (1954).
- Polycrystal averages: Voigt (1928); Reuss, *ZAMM* 9, 49 (1929); Hill,
  *Proc. Phys. Soc. A* 65, 349 (1952).
- Thermoelasticity: Boley & Weiner, *Theory of Thermal Stresses*, Wiley
  (1960); hollow cylinder: Timoshenko & Goodier §150.
- Heat conduction: Carslaw & Jaeger, *Conduction of Heat in Solids*, 2nd ed.,
  OUP (1959).
- Finite elements: Hughes, *The Finite Element Method*, Dover (2000);
  Zienkiewicz, Taylor & Zhu, *The Finite Element Method: Its Basis and
  Fundamentals*, 7th ed. (2013); Strang & Fix (1973) for convergence rates;
  Bathe, *Finite Element Procedures*, 2nd ed. (2014), §8.2.3 for the skyline
  solver; George & Liu (1981) for reverse Cuthill–McKee.
- Explicit dynamics: Hughes (2000) §9.1.3; Belytschko, Liu, Moran &
  Elkhodary, *Nonlinear Finite Elements for Continua and Structures*, 2nd
  ed., Wiley (2014), §6.2.
- Contact: Hertz, *J. reine angew. Math.* 92, 156 (1882); Johnson, *Contact
  Mechanics*, CUP (1985), §4.2; Kikuchi & Oden, *Contact Problems in
  Elasticity*, SIAM (1988); Wriggers, *Computational Contact Mechanics*, 2nd
  ed., Springer (2006).
- Reference solutions: Lamé (1852); Kirsch, *Z. VDI* 42, 797 (1898);
  Timoshenko cantilever as used by Augarde & Deeks, *Finite Elem. Anal. Des.*
  44, 595 (2008). Each was re-checked symbolically (equilibrium,
  compatibility, Hooke's law, boundary conditions) by
  `tools/oracles/solids_analytic_check.py` (SymPy).
- Material data: see `crates/solids/data/README.md` (every value, its
  source, and how it was read).

## Parameters
Material parameters are in `worldsim_solids::materials`, each with its
source. Summary:

| Material | Data | Source |
| --- | --- | --- |
| α-quartz | C11 86.76, C12 6.868, C13 11.85, C14 −18.02, C33 105.46, C44 58.14 GPa; ρ 2644.67 kg m⁻³ (30 °C, mean of 17 crystals) | Ogi et al., *J. Appl. Phys.* 100, 053511 (2006) |
| α-quartz | α∥c 7.43e-6, α⊥c 13.55e-6 K⁻¹ (20 °C) | Kosinski, Gualtieri & Ballato (1992), via Sutter & Yavaş (2017) |
| α-quartz | k∥c 10.19, k⊥c 6.12 W m⁻¹ K⁻¹ (24.36, 14.62 mcal cm⁻¹ s⁻¹ K⁻¹) | Birch & Clark (1940), via Robertson, USGS OFR 88-441 (1988) |
| α-quartz | cell a 4.9137, c 5.4047 Å, Z 3 (298 K); M 60.084 g mol⁻¹ | Kihara (1990); Robie & Hemingway (1995) |
| calcite | C11 149.4, C12 57.9, C13 53.5, C14 −20.0, C33 85.2, C44 34.1 GPa | Chen et al., *Am. Mineral.* 86, 1525 (2001) |
| calcite | ρ 2712 kg m⁻³ (theoretical); α∥c 23.58e-6, α⊥c −5.22e-6 K⁻¹ (20–100 °C) | Diment & Pratt, USGS OFR 88-690 (1988); Rosenholtz & Smith, *Am. Mineral.* 34, 846 (1949) |
| forsterite | C11 328.4, C22 199.8, C33 235.3, C44 65.15, C55 81.20, C66 80.88, C12 63.9, C13 68.8, C23 73.8 GPa; ρ 3222 kg m⁻³ | da Silva et al., *GRL* 24, 1963 (1997) Table 1 (experimental column); Duffy & Anderson, *JGR* 94, 1895 (1989) |
| halite | C11 49.34, C12 12.93, C44 12.78 GPa (adiabatic, 25 °C); ρ 2162 kg m⁻³ | Chang (1965), RPI / NASA NTRS 19650013595 |
| Lac du Bonnet granite (130 m) | ρ 2620 ± 10 kg m⁻³; E 66.5 ± 3.0 GPa; ν 0.31 ± 0.04; V_P 4885 ± 190, V_S 3030 ± 115 m s⁻¹; σ_ci 81.5 ± 3.7, σ_cd 156.0 ± 13.2 MPa | Eberhardt, Stead & Stimpson, *Can. Geotech. J.* 36, 239 (1999) |
| Lac du Bonnet granite | UCS 206.9 MPa (n = 20) | Szczepanik et al., ISRM 2003 |

## Validity range
- Small strain (|ε| ≲ 10⁻³) and small rotation; linear elastic response.
  Rocks are linear only below the crack-initiation stress σ_ci (for Lac du
  Bonnet granite about 40 % of UCS); above it, microcracking makes the
  response non-linear. Plasticity and fracture (later parts) cover that.
- Material constants are room-temperature, ambient-pressure values; no
  temperature or pressure dependence yet. Static and dynamic moduli of
  cracked rock differ, so both are stored.
- Heat conduction: constant, isotropic k, ρ, c_p.
- The finite-element models are isotropic. Anisotropic stiffness is used for
  wave speeds and aggregate moduli.
- Contact: frictionless, small sliding, node-to-rigid-surface.

## Conserved quantities
- Insulated heat conduction conserves ∫ρc_pT dV to round-off (conduction
  matrix rows sum to zero). Verified to 10⁻¹³ relative over 2000 steps.
- Explicit elastodynamics (velocity-Verlet) is symplectic: the energy
  oscillates with bounded error and has no secular drift. Verified over
  20 000 steps at half the critical time step.
- Statics: global equilibrium (reactions balance applied loads) to
  round-off.

## Numerical method
- Isoparametric Q4 (bilinear) and Q9 (biquadratic Lagrange) quadrilaterals,
  full Gauss integration, on structured mapped meshes (curved boundaries
  represented isoparametrically).
- Direct solution: skyline LDLᵀ with reverse Cuthill–McKee ordering;
  deterministic.
- Optimal convergence for smooth solutions: displacement L2 error O(h^{p+1}),
  energy-norm error O(h^p).
- Heat: consistent capacity, θ-method (Crank–Nicolson second order,
  backward Euler first order), unconditionally stable for θ ≥ ½.
- Dynamics: row-sum lumped mass, central difference, stable for
  Δt ≤ 2/ω_max (ω_max by power iteration).
- Contact: active-set iteration on the Signorini conditions.
- Known element limitation: fully integrated Q4 locks in bending; use Q9.

## Verification
Tolerances below were set before the comparison unless the status says
otherwise. "Order ≥ p − s" means every observed order between successive
refinements.

| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| Patch test, Q4/Q9, plane strain/stress/axisymmetric, distorted mesh | exact linear field | 10⁻¹⁴ m | pass |
| Lamé cylinder, plane strain and stress | Lamé (1852) | L2 order p+1 ± 0.2, energy order p ± 0.15 | pass |
| Axisymmetric cylinder with ε_z = 0 | Lamé plane strain | u to 2·10⁻⁶ rel.; centroid stresses to 0.5 % of p_a | pass (stress band widened from 10⁻⁴ after first run: point stresses are O(h²)) |
| Kirsch plate, plane stress, log-graded mesh | Kirsch (1898) | orders as above; SCF 3 within 3 % (Q4), 0.5 % (Q9) | pass (first runs on uniform radial meshes were pre-asymptotic; switched to log grading and finer Q9 meshes) |
| Timoshenko cantilever | exact plane-stress solution | Q9: L2 order ≥ 2.8, energy ≥ 1.85, tip deflection 0.1 %; Q4 locks but converges | pass (Q9 L2 order is 3.7: the exact solution is nearly polynomial, so a lower bound is used) |
| Thermal stress, hollow cylinder | Timoshenko & Goodier §150 | point-stress order ≥ 1.7, error < 0.2 % of αEΔT | pass (orders 1.8–1.9, pre-asymptotic) |
| Heat: slab decay, time | e^{−κπ²t/L²} sin(πx/L) | CN order ≥ 1.9, BE order 0.9–1.3 | pass |
| Heat: slab decay, space | same | Q4 order ≥ 1.85, Q9 ≥ 2.8 | pass |
| Heat: Newton cooling | linear exact solution | 10⁻⁹ K | pass |
| Heat: insulated body | conservation | 10⁻¹³ rel. | pass |
| Heat → thermal stress chain | log profile + §150 | T to 2·10⁻⁴ ΔT_a, σ to 0.5 % αEΔT | pass |
| Standing P and S waves | ω = πc/L | order ≥ 1.85, error < 2·10⁻⁴ at 64 elements | pass |
| Dynamics energy, 20 000 steps | bounded | max 2 %, secular < 10⁻³ | pass |
| Hertz indentation of granite (axisymmetric, 400a domain) | Johnson §4.2 | force 2 %, contact edge within one element | pass (force ratio 1.0016, edge at a) |
| Cubic wave speeds along [100], [110], [111] (halite) | closed forms | 10⁻¹² | pass |
| Axial speeds of quartz (c) and forsterite (a) | closed forms | 10⁻¹² | pass |
| Forsterite VRH aggregate | K 128.6, G 81.1 GPa (da Silva et al. 1997) | 0.5 % | pass (K 0.05 %, G 0.23 %; band set after a first 0.15 GPa band failed for G) |
| Quartz X-ray vs measured density | Kihara cell + N_A vs Ogi et al. | 0.3 % | pass |
| Lac du Bonnet V_P/V_S | ratio printed in source (1.61) | 0.005 | pass |

## Known limitations
- Thermal data gaps: heat capacities, and conductivities for calcite,
  forsterite, halite and the granite are not yet in the database (the
  sources reached were OCR scans whose tables could not be read reliably).
  Robie & Hemingway (1995) tables should be transcribed from the original.
- Forsterite density is the olivine trend of Duffy & Anderson (1989) at
  X_Fe = 0, not a direct measurement on the crystal used for the constants.
- No temperature or pressure dependence of moduli, conductivity or
  expansion.
- Contact is frictionless and against rigid obstacles only.
- Meshes are structured, single-block. Multi-block meshes come with the
  fracture work.
