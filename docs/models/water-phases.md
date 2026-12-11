# Model card: phases of water (melting, sublimation, boiling)

## Summary
Which phase of water is stable, where the phase boundaries are, and the
equilibrium state after heat is added or removed. Crate `worldsim-thermo`,
modules `phase` (ice and fluid) and `fluid` (`equilibrium_rho_u`). This is
what lets lakes freeze, snow sublimate and kettles boil with the right
latent heats and at the right temperatures.

## Governing equations
- Phase equilibrium between phases A and B at (T, p): T, p and the specific
  Gibbs energy are equal, g_A(T, p) = g_B(T, p) (Gibbs 1876; e.g. Callen,
  *Thermodynamics*, 2nd ed., Wiley 1985, ch. 9). Ice Ih uses IAPWS-06, fluid
  water IAPWS-95; both share one reference state, so the equality is exact
  between the two formulations.
- Stable phase at (T, p): the phase of lowest g.
- Clausius–Clapeyron along any two-phase curve: dp/dT = Δh/(TΔv).
- Lever rule in two-phase states: z = (1 − x)z_A + xz_B for specific v, u,
  h, s, with x the mass fraction of phase B.
- IAPWS R14-08 correlations (independent of the Gibbs route):
  p_m/p_t = 1 + Σ aᵢ(1 − θ^{bᵢ}) (ice Ih), p_m/p* = 1 − a(1 − θᵇ) (III, V, VI),
  ln(p_m/p*) = Σ … (VII), ln(p_sub/p_t) = θ⁻¹ Σ aᵢθ^{bᵢ} (sublimation).

## Sources
- IAPWS R14-08(2011), *Revised Release on the Pressure along the Melting and
  Sublimation Curves of Ordinary Water Substance*,
  https://www.iapws.org/relguide/MeltSub.html; W. Wagner, T. Riethmann,
  R. Feistel, A. H. Harvey, *J. Phys. Chem. Ref. Data* 40, 043103 (2011),
  doi:10.1063/1.3657937.
- IAPWS R10-06(2009) (ice Ih), IAPWS R6-95(2018) (fluid): see
  `ice-ih.md`, `iapws95-water.md`.

**Coefficient provenance.** R14-08 coefficients were read from the `iapws`
Python package 1.5.5 and checked against CoolProp 8.1.0's melting-line
table. CoolProp has a typo there (ice VI reference pressure 623.4 MPa
instead of 632.4 MPa); the continuity test at the V–VI–liquid triple point
confirms 632.4 MPa, and the R14-08 check values in the test suite pass.

## Parameters
| Symbol | Meaning | Value | Unit | Source |
| --- | --- | --- | --- | --- |
| (T, p) Ih–III–L | triple point | 251.165, 208.566 × 10⁶ | K, Pa | R14-08 |
| (T, p) III–V–L | triple point | 256.164, 350.1 × 10⁶ | K, Pa | R14-08 |
| (T, p) V–VI–L | triple point | 273.31, 632.4 × 10⁶ | K, Pa | R14-08 |
| (T, p) VI–VII–L | triple point | 355, 2216 × 10⁶ | K, Pa | R14-08 |
| aᵢ, bᵢ, … | curve coefficients | see `phase.rs` | 1 | R14-08 |

## Validity range
- Ice Ih–liquid by equal g: 611.657 Pa ≤ p ≤ 208.566 MPa.
- Ice Ih–vapour by equal g: 251.165 K ≤ T ≤ 273.16 K (the overlap with the
  IAPWS-95 range used here; about 85–612 Pa).
- R14-08 curves: sublimation 50–273.16 K; melting Ih 251.165–273.16 K,
  III to 256.164 K, V to 273.31 K, VI to 355 K, VII to 715 K (≈ 20 GPa).
- `stable_phase(T, p)`: ice Ih vs fluid by lowest g; above 208.566 MPa and
  below the R14-08 melting curve returns `UnsupportedIcePhase` (no property
  model for high-pressure ices). Solid–solid transitions (Ih→II/III near
  200 MPa) are not modelled. Below 251.165 K, vapour (p < p_sub) returns
  `OutsideValidity`.
- `equilibrium_ph(p, h)`: p from ≈ 85 Pa to 100 GPa; ice, ice + liquid,
  ice + vapour, liquid, liquid + vapour, vapour, supercritical.
- `HelmholtzFluid::equilibrium_rho_u(ρ, u)`: fluid states from the triple
  point to 5000 K, including inside the vapour dome; returns `SolidPhase`
  when u is below the triple-point value at that density.

## Conserved quantities
The flashes conserve the input exactly: every (p, h) and (ρ, u) result
reproduces h or u (tested to 10⁻⁹ relative and 10⁻⁶ J kg⁻¹).

## Numerical method
All solvers are bracketed: Newton with exact derivatives (∂Δg/∂T = Δs,
∂Δg/∂p = Δv, ∂h/∂T = c_p, ∂u/∂T = c_v) inside a bracket that always
shrinks, falling back to Illinois false position and bisection. Liquid and
vapour branches near the triple point include slightly metastable states
(stretched liquid, supersaturated vapour), found by walking along the
branch and stopping at the spinodal. Vapour–liquid saturation stops when
Newton steps stop shrinking at rounding level (the liquid side is very
stiff at low temperature).

## Verification
| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| p_m at 260, 254, 265, 320, 550 K (Ih, III, V, VI, VII); p_sub at 230 K | R14-08 Table 3 | 6 digits | pass |
| Curves meet at the four triple points; Ih and sublimation reach p_t | R14-08 | 2 × 10⁻³ rel | pass |
| Melting T by equal g vs R14-08, p_t to 208.566 MPa | independent routes | 1 mK (measured ≤ 0.5 mK) | pass |
| Sublimation p by equal g vs R14-08, 251–273 K | independent routes | 10⁻⁴ (measured ≤ 4.4 × 10⁻⁵) | pass |
| Melting slope = Δh/(TΔv) < 0 | Clausius–Clapeyron | 10⁻⁶ rel | pass |
| Stable phase map (13 states incl. pressure melting, ice VI) | thermodynamics | exact | pass |
| Heating ice to steam at 1 atm: T never falls, plateaus at 273.152519 K and T_b, h round trip | identity | 10⁻⁹ | pass |
| Sublimation below p_t; L_s ≈ 2.835 MJ kg⁻¹ | thermodynamics | 0.01 MJ kg⁻¹ | pass |
| Cold enthalpy at 500 MPa refused (ice V) | R14-08 | — | pass |
| (ρ, u) round trip: liquid, vapour, supercritical, three two-phase states | identity | 10⁻⁸ in T | pass |

## Known limitations
- High-pressure ices: phase boundaries only (no properties, no solid–solid
  boundaries).
- No ice in the (ρ, u) flash: a flow cell that would freeze returns
  `SolidPhase`; coupling a freezing cell needs the (p, h) route or a
  dedicated ice + fluid (ρ, u) flash.
- No kinetics: these are equilibrium states. Supercooling, nucleation and
  finite-rate melting are separate (kinetic) models.
- Seawater (salt lowers the freezing point) is TEOS-10 and not included.
