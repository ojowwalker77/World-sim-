# Model card: frozen ground (soil water, heat and pore ice)

## Summary
A column of ground that holds water, ice and heat
(`worldsim_coupling::ground::Ground`): water infiltrates, drains and is
drawn toward a freezing front; pore water freezes and thaws over a range of
temperatures set by the soil's pore sizes; heat is conducted, stored and
carried by moving water. This is the body under a land surface; the next
step puts it under `LandColumn` and the atmosphere.

## Governing equations
Dall'Amico et al. (2011), with ice at air pressure ("freezing = drying"):

```
Clapeyron, linearised about T_m (their eqs. 11, 13, 15):  ψ_T = L_f (T − T_m)/(g T_m)
total water Θ = θ(ψ_w0) on the unfrozen retention curve (eq. 22)
ice present when ψ_T < ψ_w0, i.e. T < T* = T_m + g T_m ψ_w0/L_f (eq. 17)
liquid θ_w = θ(ψ_T) (eq. 23), ice Θ − θ_w (eq. 24)

water:   ∂Θ/∂t = −∂q/∂d − S,        q = K(θ_w)(1 − ∂ψ_l/∂d)
         ψ_l = ψ_w0 unfrozen, ψ_T frozen (plus any pressure above air entry)
energy:  ∂U/∂t = −∂G/∂d − ∂(ρ_w q h_w)/∂d − ρ_w S h_w,    G = −λ ∂T/∂d
         U = c_s(1 − θ_s)(T − T_m) + ρ_w θ_w h_w(T) + ρ_w (Θ − θ_w) h_i(T)
```

ψ heads (m), θ volume fractions, T (K), d depth (m), q downward Darcy flux
(m s⁻¹), S sink (s⁻¹), U energy per volume (J m⁻³), h_w, h_i specific
enthalpies of liquid and ice (J kg⁻¹), λ Johansen/Farouki conductivity
(`soil-properties.md`) with the actual liquid and ice fractions.

The coefficient L_f/(g T_m) is used for all states: Dall'Amico's eq. 19 has
L_f/(g T*) with T* ≥ T_m − O(1 K); the two differ by (T_m − T*)/T_m, below
0.5 % for heads above −600 m, and both come from the same linearisation of
ln(T/T_m) (their eq. 13).

## Sources
- Dall'Amico, M., Endrizzi, S., Gruber, S. & Rigon, R. (2011), "A robust
  and energy-conserving model of freezing variably-saturated soil", The
  Cryosphere 5:469–484, doi:10.5194/tc-5-469-2011 (read from
  https://tc.copernicus.org/articles/5/469/2011/tc-5-469-2011.pdf):
  eqs. 2–4, 6–11, 13, 15, 17, 19–24; Sect. 7.1 (Neumann test).
- Liquid enthalpy: TEOS-10 Gibbs function of pure water (S_A = 0) at or
  above T_m; ice: IAPWS-06; T_m = TEOS-10 freezing temperature of pure
  water at 101 325 Pa; L_f = h_w(T_m) − h_i(T_m); ρ_w = liquid density at
  T_m; g = standard gravity (`worldsim-constants`).
- Soil water: `soil-water.md`. Thermal properties: `soil-properties.md`.
- Neumann solution: `analytic::NeumannMelting` (Carslaw & Jaeger 1959).

## Parameters
None beyond the soil's (`soil-properties.md`) and the IAPWS/TEOS-10 water
properties.

## Validity range
Rigid soil; ice at atmospheric pressure. Pore-ice volume counted at liquid
density (the 9 % expansion on freezing is not in the pore budget), so no
frost heave or ice lenses. Supercooled pore liquid (T < T_m) uses the heat
capacity at T_m (TEOS-10 is not used below the melting point). IAPWS-06 ice
from 150 K.

## Conserved quantities
Water and energy, exactly (to the solvers' tolerances): the water step is
the mixed-form Richards solver; the heat step is an implicit balance of
cell energies including the enthalpy of the water that crossed each face.

## Numerical method
Lie splitting per step: (1) water, with the cells' ice and liquid heads
fixed by the start-of-step temperatures; (2) heat at the new water
contents: backward Euler in the cell energies U_i, Newton with a
tridiagonal Jacobian using dT/dU from a safeguarded scalar inversion of
the monotone U(T) per cell; conductivities lagged at the start of the step;
moving water carries upwind liquid enthalpy; infiltrating water arrives at
a given temperature. First order in time. Water faces take the harmonic
mean of the two cells' conductivities (half cells in series, so ice-filled
cells pass only what their liquid can); the surface face under a ponding
or drying limit takes the integral mean of K over the top half cell
(`soil-water.md`), so a drying surface still draws water from below. The
step splits into `begin` (water half), `heat_into` (heat taken through
the surface for a trial surface temperature) and `finish`, so a land skin
can solve its energy balance against the ground before committing.

## Verification
Tolerances fixed before running the comparisons.

| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| Thaw of saturated frozen ground, sharp freezing curve | Neumann two-phase solution with the soil's thawed and frozen properties at mid-range temperatures | front within 1 % at 10 days | pass: 0.2640 vs 0.2634 m (+0.24 %) |
| Liquid content in frozen soil | θ(L_f(T − T_m)/(g T_m)) | 10⁻¹² relative | pass (loam at −0.5, −2, −10 K: liquid 0.174, 0.139, 0.107) |
| Unfrozen ground | water solver on its own | heads identical (10⁻¹⁵ m) | pass |
| Year of freezing, thawing, rain and drainage (loam) | exact balances | water ≤ 10⁻¹² m; energy ≤ 10⁻³ J m⁻² | pass: 1.7×10⁻¹⁵ m; 3.0×10⁻⁶ J m⁻² of ΔE = −1.75×10⁸ J m⁻² (ice to 0.34, 733 mm of 2400 mm rain ran off) |
| Cryosuction | liquid drawn up toward a freezing front in a closed column (Dall'Amico Sect. 7.2, Hansson et al. 2004) | water in the frozen top increases | pass: top 0.2 m 61.4 → 69.9 mm in 30 days |
| Frozen ground infiltrates less | same rain on frozen vs thawed loam | less infiltration, more runoff | pass: 6 h of 20 mm/h: 103.7 mm in thawed, 0.01 mm in frozen |

The first runs found two numerical faults, fixed before these results:
the water solver's Jacobian was singular for a saturated block sealed by
ice (fixed by giving saturated pores the compressive storage of water,
`soil-water.md`), and Newton cycled at the kinks of the hydraulic functions
(fixed by backtracking). Storing the cell energies rather than the
temperatures took the energy imbalance from 2×10⁻³ to 3×10⁻⁶ J m⁻².

## Known limitations
- No frost heave, ice lenses, or excess ground ice; pore-ice volume at
  liquid density.
- No ice impedance factor: Dall'Amico et al. and Hansson et al. (2004)
  multiply K by an empirical 10^(−ω θ_i/(θ_s − θ_r)) (ω ≈ 7) fitted to one
  laboratory column; the engine keeps only the physical reduction through
  the liquid content.
- No vapour transport, no salt (freezing point of pure water), no
  hysteresis.
- Splitting error of first order between water and heat.
