# Model card: thermodynamic sea ice on a slab ocean

## Summary
An ice column that freezes out of a seawater mixed layer, conducts heat
to its surface, melts at its surface and base, and drains melt water back
to the ocean (`worldsim_coupling::sea_ice::SeaIceSlab`). It replaces the
open slab of `surface-energy-balance.md` wherever water can freeze, with
the same interface to the atmosphere ([`SurfaceForcing`] in,
[`SurfaceExchange`] out), and conserves energy, water and salt exactly.

## Governing equations
State: slab mass M, salt M S_A and enthalpy M h (TEOS-10 specific
enthalpy at the sea surface); ice cells of mass μᵢ and enthalpy μᵢ hᵢ in
mass coordinates m (as in `stefan-melting.md`). Ice is pure H₂O.

Ice interior (isobaric, mass coordinates):

```
∂h/∂t = ∂/∂m (ρ k ∂T/∂m),   T, w_l = equilibrium(S = 0, h, p)        (worldsim_thermo::sea_ice)
k = φ k_w(T) + (1 − φ) k_Ih(T),   φ = w_l v_w/(w_l v_w + (1 − w_l) v_Ih)
```

with k_Ih = 612/T W m⁻¹ K⁻¹ (Carnahan et al. 2021), k_w from IAPWS R15-11
(via `seawater_thermal_conductivity_si` at S = 0), v from IAPWS-06 and
IAPWS-09.

Surface (massless skin, T_s at most the melting point of ice T_m(p)):

```
(1 − α_i) SW↓ + ε (LW↓ − σ T_s⁴) − H(T_s) − L_s E(T_s) = G₀ (T_s − T₁)
T_s = T_m and the whole net flux enters the top cell, if the balance needs T_s > T_m
```

Base: at the slab's freezing temperature T_b = T_f(S_A, p) (TEOS-10).
Freezing slab water (enthalpy h) into ice at T_b, or melting the bottom
cell (enthalpy h_N) into the slab:

```
ṁ_base (h − h_Ih(T_b)) = F_up − F_o,   F_up = G_N (T_b − T_N)
```

Ocean–ice heat exchange F_o: the slab is assumed to mix fast against the
ice, so while ice is present it gives up at once all heat above its
freezing enthalpy and stays at its freezing point. In open water the slab
follows its surface energy balance; when it cools below its freezing
enthalpy, the deficit freezes water (frazil), which consolidates into the
first ice cell. Each freeze or melt solves for the mass m that leaves the
slab exactly at h_f(S_A′) with S_A′ = salt/(M ∓ m), so the slab's salinity
rises as ice forms and falls as it melts.

Liquid water inside the ice drains to the slab each step with its
enthalpy (no melt ponds, no refreezing in the ice). Snow falling on ice
builds a snowpack (`snow.md`) whose layers are solved in the same implicit
column on top of the ice cells; the short-wave that passes through the
snow heats the top ice cell, rain on snow joins the pack, and the pack's
runoff drains to the slab. When the ice melts away the snow on it goes to
the slab. Rain on bare ice and precipitation on open water go to the slab
(snow melting with L_f there); evaporation the snow cannot supply, and
evaporation from bare ice or water, leave the slab. Every transfer of mass
carries its own specific enthalpy.

## Sources
- Enthalpy method in mass coordinates: `stefan-melting.md` (Voller &
  Cross 1981; Alexiades & Solomon 1993).
- Equilibrium and enthalpies: `sea-ice-equilibrium.md` (TEOS-10, IAPWS-06,
  IAPWS-09; McDougall et al. 2014 for melting into seawater).
- Conductivity mixing by volume fraction: D. W. Rees Jones, "Thermodynamic
  growth of sea ice: assessing the role of salinity using a quasi-static
  modelling framework", arXiv:2409.17696v2, eq. 2.2a (read 2026-12-12);
  the same paper's Stefan condition at the ice–ocean interface (eq. 2.11)
  and its Stefan similarity solution for pure ice (eq. 3.2).
- Ice conductivity: Carnahan et al. 2021 (as in `water-transport.md`).
- Analytic reference: Neumann's solution (Carslaw & Jaeger 1959, ch. XI),
  `worldsim_coupling::analytic::NeumannMelting`.

## Parameters
| Symbol | Meaning | Value | Unit | Uncertainty | Source |
| --- | --- | --- | --- | --- | --- |
| α_i, α_o, ε | ice and ocean albedo, emissivity | inputs (defaults 0.6, 0.06, 0.97) | – | – | caller |
| μ₀ | target ice cell mass | input (default 50) | kg m⁻² | numerical | – |
| Q | heat flux into the slab from below | input | W m⁻² | – | caller |

No tuned constants: every property comes from the IAPWS/TEOS-10
formulations and the conductivity correlations above.

## Validity range
Sea-surface pressure; slab salinities 0–42 g/kg; ice 50–273.15 K. Thin
cells and very thick ice are both handled (the solver is implicit).

## Conserved quantities
- Salt: all of it stays in the slab; constant bit for bit.
- Water: slab + ice mass changes by exactly Δt (P + S − E).
- Energy: the enthalpy of slab + ice changes by exactly the net surface
  flux, the Q flux and the enthalpy of the fresh water exchanged; the
  storage reported each step is measured from that change, and the skin
  balance closes against it to the Newton tolerance (~1e-9 W m⁻²).

## Numerical method
Backward Euler for ice conduction and skin together: Newton on (T_s, h₁ …
h_N) with a tridiagonal Jacobian, conductances frozen at the start of the
step, steps limited to 10 K and 20 kJ/kg per iteration (the h–T relation
has a corner at the melting point), converged when every cell's heat-rate
residual, or the update's change to it, is below 1e-9 W m⁻². Unconditionally stable. Base freezing and melting:
secant iteration on the mass, with energy assigned by the exact transfer
(so conservation does not depend on the iteration's last digits). Cells
split above twice the target mass and merge below a hundredth of it, by
extensive sums.

## Verification
Tolerances fixed before the comparison runs.

| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| Ice grown on water at its melting point from a surface held at −20 °C, k = 2.2 W m⁻¹ K⁻¹, 20 days | Neumann (Stefan) solution, c_p of ice at the mean temperature | ice mass 1 % | pass (+0.026 %) |
| Two-year seasonal cycle, 30 m slab at 34 g/kg, ice forms (frazil) and melts out | exact budgets | salt bit for bit; water 1e-9; skin balance vs measured storage 1e-6 W m⁻² | pass (4.5e-9 W m⁻² with snow falling as rain: 1.93 m winter ice, 117 ice-free days in year 2; 2.0e-9 W m⁻² with snow cover: 0.32 m ice under up to 0.68 m of snow, 126 ice-free days) |
| Same cycle with the snow as snow vs as rain | snow insulates: less winter ice | snowy < bare | pass (0.32 m vs 1.93 m) |
| 1.8 t m⁻² of ice under 90 kg m⁻² of snow, surface held at −30 °C, 60 days | base growth ṁ (h_f − h_Ih(T_b)) = ΔT / (Σ D/k_Sturm + Σ D/k_ice) | 1e-3 relative (quasi-steady: the ice keeps thickening) | pass (8.8558 vs 8.8584 W m⁻², 2.9e-4) |
| Slab under ice | at the TEOS-10 freezing point | 1e-6 K | pass |
| Same two-year cycles: heat ledger | ΔH = Σ storage Δt + `water_enthalpy()` (Q = 0) | 1e-12 of Σ \|storage\| Δt + \|H₀\| | pass (−3.8e-7 and 7.7e-7 J m⁻² of ~6e9) |

## Known limitations
- Ice holds no salt (real first-year ice holds about 4–10 g/kg in brine
  pockets). The TEOS-10 brine of saline ice exceeds 120 g/kg, the limit of
  the seawater Gibbs function, below about −7 °C, so saline ice needs a
  brine model beyond TEOS-10 first. Fresh ice slightly overestimates
  conductivity and latent heat near the melting point.
- No melt ponds, shortwave penetration into bare ice, leads or partial ice
  cover (a column is all ice or all water), or ice motion.
- No flooding of snow-loaded ice: when the snow weighs more than the ice's
  freeboard can carry, sea water should soak the base of the snow and
  freeze into snow-ice. It does not, so heavy snow on thin ice (as in the
  snowy seasonal test) over-insulates.
- The slab under ice is at its freezing point (fast ice–ocean exchange);
  there is no turbulent ocean–ice heat-transfer coefficient.
- First order in time.
