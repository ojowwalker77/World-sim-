# Model card: mixture-averaged gas transport

## Summary
Viscosity, thermal conductivity and diffusion coefficients of ideal-gas
mixtures from the Chapman–Enskog kinetic theory of dilute gases
(`worldsim_chemistry::transport`, collision integrals in
`worldsim_chemistry::collision`). Needed by every flow that carries
chemistry: flames, reacting boundary layers, atmospheric chemistry.

## Governing equations
Pure species k (molecular mass m_k = W_k/N_A, Lennard-Jones diameter σ_k
and well depth ε_k, dipole μ_k), TRANSPORT manual equation numbers:

```
η_k  = (5/16) √(π m_k k_B T) / (π σ_k² Ω(2,2)*(T*_k, δ*_k))                (1)
D_jk = (3/16) √(2π (k_B T)³ / m_jk) / (p π σ_jk² Ω(1,1)*(T*_jk, δ*_jk))     (3)
T*_jk = k_B T/ε_jk,  δ*_jk = μ_j μ_k / (2 (4πε₀) ε_jk σ_jk³),  m_jk = m_j m_k/(m_j + m_k)
σ_jk = (σ_j + σ_k)/2,  ε_jk = √(ε_j ε_k)                                   (5)–(6)
polar p – non-polar n pair: ξ = 1 + ¼ α*_n μ*_p² √(ε_p/ε_n),
  α*_n = α_n/σ_n³, μ*_p = μ_p/√(4πε₀ ε_p σ_p³),  ε_np = ξ² ε_jk, σ_np = σ_jk ξ^(−1/6)   (8)–(13)
λ_k  = (η_k/W_k) R (f_trans·3/2 + f_rot c_rot + f_vib c_vib)              (16)
  f_vib = ρD_kk/η_k,  A = 5/2 − f_vib,  B = Z_rot(T) + (2/π)(5/3 c_rot + f_vib)
  f_rot = f_vib (1 + 2A/(πB)),  f_trans = 5/2 (1 − (2/π)(A/B) c_rot/(3/2))
  c_rot = 0, 1, 3/2 (atom, linear, non-linear), c_vib = c_p/R − 5/2 − c_rot
  Z_rot(T) = Z_rot(298 K) F(298 K)/F(T),  F = 1 + π^{3/2}/√T* (1/2 + 1/T*) + (π²/4 + 2)/T*
```

Mixture (mole fractions X, mass fractions Y, molar masses W):

```
η    = Σ_k X_k η_k / Σ_j X_j Φ_kj,  Φ_kj = [1 + (η_k/η_j)^½ (W_j/W_k)^¼]² / (√8 (1 + W_k/W_j)^½)   (48)–(49)
λ    = ½ [Σ X_k λ_k + 1/Σ (X_k/λ_k)]                                     (50)
D_km = (1 − Y_k) / Σ_{j≠k} X_j/D_jk                                       (43)
```

Units: SI (Pa s, W m⁻¹ K⁻¹, m² s⁻¹); internally ε in J, σ in m, μ in C m,
α in m³.

## Sources
- J. O. Hirschfelder, C. F. Curtiss, R. B. Bird, *Molecular Theory of
  Gases and Liquids*, Wiley 1954 (Chapman–Enskog first approximations).
- R. J. Kee et al., CHEMKIN Collection Release 3.6, *TRANSPORT: a software
  package for the evaluation of gas-phase, multicomponent transport
  properties*, Reaction Design, TRA-036-1, Sept. 2000, §2.1–2.5 (based on
  Sandia report SAND86-8246), read at
  <https://academicweb.nd.edu/~powers/ame.60636/transport.pdf> on
  2026-12-11. Equations (1)–(50) above.
- Cantera 3.2.0 source (`src/transport/GasTransport.cpp`, `MixTransport.cpp`,
  `MMCollisionInt.cpp`, BSD-3-Clause), for the exact forms of B and of
  Parker's F(T) (which the manual text did not render legibly; Cantera
  cites Kee, Coltrin & Glarborg, *Chemically Reacting Flow*, 2003,
  Eq. 12.112) and for the transcription of the collision-integral table.
- L. Monchick, E. A. Mason, J. Chem. Phys. 35, 1676 (1961): Ω(2,2)* and
  A* = Ω(2,2)*/Ω(1,1)* of the Stockmayer potential (table via Cantera).
- P. D. Neufeld, A. R. Janzen, R. A. Aziz, J. Chem. Phys. 57, 1100 (1972):
  independent Lennard-Jones fit used to check the δ* = 0 column
  (coefficients as transcribed by Binous & Bellagi, Wolfram Cloud notebook
  "Accurate approximation of collision integrals using Neufeld's empirical
  equations", read 2026-12-11).
- GRI-Mech 3.0 transport data (`crates/chemistry/data/transport30.dat`,
  see the data README).

## Parameters
Per species, from GRI-Mech 3.0 `transport.dat`: geometry, ε/k_B (K), σ (Å),
μ (debye = 10⁻²¹/c C m), α (Å³), Z_rot(298 K). Constants: k_B, N_A, c
(exact SI), ε₀ (CODATA 2022), R = N_A k_B.

## Validity range
Dilute gas (binary collisions; p up to ~10 atm), 300–3000 K, spherical
Lennard-Jones/Stockmayer molecules. Collision-integral table 0.1 ≤ T* ≤ 100,
0 ≤ δ* ≤ 2.5 (outside: quadratic extrapolation of the last rows). Thermal
diffusion (Soret) and second-order Chapman–Enskog corrections are not
included (as in Cantera's default mixture-averaged model).

## Conserved quantities
None by itself (algebraic property model). D_jk = D_kj exactly. A flow
solver using D_km must add the usual correction velocity so that the mass
fluxes sum to zero.

## Numerical method
Direct evaluation at each temperature (no fitted polynomials). Collision
integrals: least-squares degree-6 polynomial in δ* through each table row
(the tabulated value when δ* = 0), quadratic interpolation in ln T* through
three neighbouring rows, as in CHEMKIN and Cantera. Trace species are
floored at X = 10⁻²⁰ in the mixture rules.

## Verification
Tolerances: the implementation check against Cantera was fixed before the
comparison; the tolerances against measured-data correlations were set
after a first look at the comparison (a statement of model quality, not a
pass/fail gate on the code).

| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| δ* = 0 collision integrals | Neufeld et al. 1972 fit | 0.25 % (T* ≤ 25), 0.5 % (≤ 100) | pass (≤ 0.2 %, 0.45 % at T* = 100) |
| Vendored transport file | SHA-256 pin; length and FNV-1a vs served file | exact | pass |
| Pure η_k, 13 species, 300–3000 K | Cantera 3.2 (same data) | 0.5 % | pass (worst 0.14 %) |
| Pure-gas λ, 13 species, 300–3000 K | Cantera 3.2 | 1 % | pass (worst 0.46 %) |
| D_jk, 91 pairs, 300–3000 K | Cantera 3.2 | 0.5 % | pass (worst 0.13 %) |
| Mixtures: H2/air 300, 1000, 2000 K; burned H2/air and CH4/air | Cantera 3.2: η, λ, all 53 D_km | 0.5 %, 1 %, 0.5 % | pass (≤ 0.02 %, 0.15 %, 0.05 %) |
| N2, O2, Ar, H2, CO2, CH4 at 1 atm, 300–1000 K | reference correlations via CoolProp 8.1 | η 6 %, λ 8 % | pass (worst H2 at 1000 K: η −5.1 %, λ −7.1 %) |

## Known limitations
- Steam: thermal conductivity 20–37 % above the IAPWS reference
  correlation at 400–1000 K (viscosity within 5 %). The CHEMKIN treatment
  of polar molecules is the cause; water-dominated systems should use the
  IAPWS transport correlations instead.
- Hydrogen above ~800 K: 4–7 % low, from the Lennard-Jones parameters.
- No thermal diffusion (Soret), which matters for light species (H, H2) in
  lean hydrogen flames; no multicomponent (Stefan–Maxwell) diffusion.
