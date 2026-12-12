# Model card: boundary-layer mixing (Holtslag–Boville nonlocal K-profile)

## Summary
Vertical turbulent mixing of heat, moisture and momentum in the
atmospheric boundary layer and the free atmosphere for the global
atmosphere core (`worldsim_fluids::boundary_layer::BoundaryLayer`, a
`ColumnForcing`), with the Monin–Obukhov surface fluxes of
`surface_layer` as its lower boundary condition.

## Governing equations
```text
∂X/∂t = −(1/ρ) ∂(ρ w'X')/∂z,     w'X' = −K (∂X/∂z − γ_X)          (HB93 3.8)
z < h:  K_h = κ w_t z (1 − z/h)²,  K_m = κ w_m z (1 − z/h)²       (3.9)
h:      Ri_cr = (g/θ_s)(θ_v(h) − θ_s) h / |V(h)|²,  Ri_cr = 0.5     (3.11)
        θ_s = θ_v(z_s) + b (w'θ_v')₀ / w_m (unstable), z_s = 10 m   (3.12)
stable/neutral (A1–A5): w_t = w_m = u*/φ_h, φ_h = 1 + 5z/L (0 ≤ z/L ≤ 1),
                        5 + z/L (z/L > 1); L = −u*³ θ_v/(κ g (w'θ_v')₀)
unstable, z < 0.1h (A6–A8): w_m = u*/φ_m, w_t = u*/φ_h,
        φ_m = (1 − 15z/L)^{−1/3}, φ_h = (1 − 15z/L)^{−1/2}, γ = 0
unstable, z ≥ 0.1h (A10–A13): w_m = (u*³ + c₁ w*³)^{1/3}, w_t = w_m/Pr,
        Pr = φ_h/φ_m + a κ (z/h)(w*/w_m) at z = 0.1h,
        γ_X = a w* (w'X')₀ / (w_m² h)   (heat and moisture, not momentum)
        w* = ((g/θ_v)(w'θ_v')₀ h)^{1/3}
free atmosphere (3.2–3.7, 2.11): K = l² |∂V/∂z| F(Ri), 1/l = 1/(κz) + 1/λ,
        λ = 300 m (z ≤ 1 km), 30 + 270 exp(1 − z/1000 m) above,
        F = (1 − 18 Ri)^{1/2} (Ri < 0), 1/(1 + 10 Ri (1 + 8 Ri)) (Ri ≥ 0),
        Ri = N²/S²
```
Inside the boundary layer max(K-profile, local K) is used. Heat is mixed
as s = c_p,m T + g z (θ_v here is (T + gz/c_p,m)(1 + (1/ε − 1)q)), moisture
as q, momentum as u, v. The kinetic energy the mixing and the surface
stress remove is returned as heat, −(u u̇ + v v̇)/c_p,m.

## Sources
- A. A. M. Holtslag, B. A. Boville, "Local versus nonlocal boundary-layer
  diffusion in a global climate model", *J. Climate* 6, 1825–1842 (1993),
  copy at ftp.soest.hawaii.edu/kelvin/OCN665/OCN665_full/papers/
  holtslag_boville_JC1993_show.pdf (OCR text read 2026-12-12, including
  appendices A and B). Constants as printed: Ri_cr = 0.5, b = 8.5,
  a = 7.2 (from d = 10, Troen & Mahrt 1986, a = 0.85² d), c₁ = 0.6,
  λ as above, F as above.
- I. Troen, L. Mahrt, *Bound.-Layer Meteor.* 37, 129–148 (1986): origin of
  the nonlocal profile.
- H. Tennekes, *J. Atmos. Sci.* 30, 558–567 (1973): entrainment flux ratio
  ≈ 0.2 used in the growth check.

## Parameters
| Symbol | Meaning | Value | Unit | Uncertainty | Source |
| --- | --- | --- | --- | --- | --- |
| Ri_cr | critical bulk Richardson number | 0.5 | 1 | 0.25–0.5 used in models; resolution-dependent | HB93 |
| b | thermal excess constant | 8.5 | 1 | from d = 10 | HB93 A |
| a | countergradient / Prandtl constant | 7.2 | 1 | from d = 10 | HB93 A |
| c₁ | outer-layer velocity scale constant | 0.6 | 1 | — | HB93 A |
| z_s | height of the reference θ_v | 10 | m | — | HB93 3.12 |
| λ | asymptotic mixing length | 300 (≤ 1 km) | m | — | HB93 3.6 |

## Validity range
Hydrostatic grid-scale columns with the lowest level in the surface layer
(tens of metres) and the boundary layer resolved by several levels, as in
HB93's GCM. Dry convection only: moist (cloudy) boundary layers and
shallow cumulus need the cloud and convection schemes.

## Conserved quantities
In each column, Σ m ΔX equals the surface flux times Δt for s, q, u and v
(top flux zero); total energy changes only by the surface sensible heat
plus the enthalpy of the evaporated vapour (verified to 10⁻⁹).

## Numerical method
Backward-Euler (implicit) diffusion over the model step, tridiagonal
solve per variable; countergradient and surface fluxes explicit (HB93
appendix B). The scheme returns (X(t + Δt) − X(t))/Δt as its tendency at
every RK4 stage.

## Verification
| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| Tridiagonal solver | residual | 10⁻¹⁴ | pass |
| Column conservation, moist, sheared, heated | Σ m ΔX = surface flux for energy, water, momentum | 10⁻⁹ | pass |
| Neutral K profile, no shear, inversion at 1.5 km | K = κ u* z (1 − z/h)² | 10⁻⁹ | pass (h = 1591 m) |
| Free-convection velocity scale | HB93: w_m → 0.85 w* | 0.01 | pass (0.843) |
| Convective growth into Γ = 5 K km⁻¹, skin +8 K, 85-m levels | encroachment with entrainment h ∈ [0.9√(2Q/Γ), 1.1√(2.8Q/Γ)] (pre-registered) | band | 2 h: **outside** (899 m vs ≤ 844 m); 4 h, 6 h: pass (1154, 1356 m) |
| Coupled global moist run, T10 L12, 2 h | ΔE, ΔW = Δt ∫ exchange | 10⁻⁵, 10⁻⁶ | pass (4.8 × 10⁻⁶, 4.7 × 10⁻⁸) |

## Known limitations
- Early convective growth overshoots the encroachment-with-entrainment
  estimate by 17 % at 2 h at 85-m resolution (the diagnosed h includes the
  entrainment zone and the thermal excess); within 7 % from 4 h on.
- The diagnosed h depends on vertical resolution and on the height of the
  lowest level, as HB93 note; very fine grids near the ground put a
  superadiabatic surface layer into θ_v(z_s).
- The surface-layer gustiness still uses a fixed z_i = 600 m rather than
  the diagnosed h.
- No cloud-top or moist-convective mixing; total-energy accounting at T10
  shows a 5 × 10⁻⁶ spectral-projection residual from the large, cancelling
  kinetic-energy-to-heat conversion.
