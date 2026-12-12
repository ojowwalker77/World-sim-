# Model card: soil properties from texture

## Summary
Thermal and hydraulic properties of a soil from its sand and clay content
and organic matter fraction (`worldsim_coupling::soil::SoilTexture`), so a
region's soil type sets how its ground stores and conducts heat and, in the
next step, how water moves through it. `SoilTexture::material` gives the
`ConductionMaterial` that a `LandColumn` layer uses.

## Governing equations
Mineral soil (sand, clay in %; CLM5 eqs. 7.91, 7.93, 7.96, 7.99 from
Cosby et al. 1984):

```
θ_sat = 0.489 − 0.00126 %sand
B     = 2.91 + 0.159 %clay
ψ_sat = −10 × 10^(1.88 − 0.0131 %sand)  mm
k_sat = 0.0070556 × 10^(−0.884 + 0.0153 %sand)  mm s⁻¹
ψ(θ) = ψ_sat (θ/θ_sat)^(−B),   k(θ) = k_sat (θ/θ_sat)^(2B+3)   (Clapp & Hornberger 1978)
```

Organic matter fraction f_om mixes linearly in θ_sat, B, ψ_sat with
θ_sat,om = max(0.93 − 0.1 z/0.5, 0.83), B_om = min(2.7 + 9.3 z/0.5, 12),
|ψ_sat,om| = min(10.3 − 0.2 z/0.5, 10.1) mm; k_sat through percolation
theory (eqs. 7.97–7.100): f_perc = N (f_om − 0.5)^0.139 f_om above
f_om = 0.5, N = 0.5^(−0.139); the rest in series,
k_uncon = f_uncon [(1 − f_om)/k_min + (f_om − f_perc)/k_om]⁻¹,
k_sat = f_uncon k_uncon + f_perc k_om, k_om = max(0.28 − 0.2799 z/0.5, k_min) mm s⁻¹.

Thermal (eqs. 6.78–6.92; Farouki 1981, Johansen, de Vries 1963):

```
λ = K_e λ_sat + (1 − K_e) λ_dry          (S_r > 1e-7; λ_dry otherwise)
λ_sat = λ_s^(1−θ_sat) λ_w^(θ_sat f_l) λ_i^(θ_sat (1−f_l)),   f_l = θ_liq/(θ_liq + θ_ice)
λ_s = (1 − f_om)(8.80 %sand + 2.92 %clay)/(%sand + %clay) + f_om 0.25
λ_dry = (1 − f_om)(0.135 ρ_d + 64.7)/(2700 − 0.947 ρ_d) + f_om 0.05,   ρ_d = 2700 (1 − θ_sat,min)
K_e = max(0, log₁₀ S_r + 1) unfrozen,  S_r frozen,   S_r = (θ_liq + θ_ice)/θ_sat
c = c_s (1 − θ_sat) + θ_liq ρ_w c_w + θ_ice ρ_i c_i
c_s = (1 − f_om)(2.128 %sand + 2.385 %clay)/(%sand + %clay) × 10⁶ + f_om 2.5 × 10⁶  J m⁻³ K⁻¹
```

λ_w from IAPWS R15-11, λ_i = 612/T (Carnahan et al. 2021), ρ and c of
water and ice from IAPWS-95/09 and IAPWS-06 (the engine's, not CLM's
constants 0.57, 2.29 W m⁻¹ K⁻¹).

## Sources
- D. Lawrence et al., CLM5.0 Technical Note, chapters "Soil and Snow
  Temperatures" (§ Soil and Snow Thermal Properties) and "Hydrology"
  (§ Hydraulic Properties), read from the CTSM repository source
  `doc/source/tech_note/*/CLM50_Tech_Note_*.rst` (github.com/ESCOMP/CTSM,
  master, 2026-12-12); cross-checked against `SoilStateInitTimeConstMod.F90`
  and `SoilTemperatureMod.F90` (log₁₀ in K_e; bulk density from the mineral
  porosity; k_sat percolation terms).
- Cited there: Cosby, Hornberger, Clapp & Ginn, Water Resour. Res. 20,
  682–690 (1984); Clapp & Hornberger, Water Resour. Res. 14, 601–604 (1978);
  Farouki, Cold Regions Sci. Tech. 5, 67–75 (1981); de Vries (1963) in
  van Wijk (ed.), Physics of the Plant Environment; Lawrence & Slater,
  Clim. Dyn. 30 (2008), doi:10.1007/s00382-007-0278-1. These were not read
  directly.
- Measured dry conductivities: Xiong et al., "A new model to predict soil
  thermal conductivity", Sci. Rep. 13:10684 (2023),
  doi:10.1038/s41598-023-37413-5, Table 1 and text (TEMPOS TR-3 needle,
  20 °C), read at https://pmc.ncbi.nlm.nih.gov/articles/PMC10314946/.

## Parameters
All in the equations above; organic matter values at depth z as given.

## Validity range
Mineral soils within the Cosby regressions' data (sand 0–100 %, clay
0–60 % or so), organic fractions 0–1, unfrozen or frozen water. Bedrock is
not a soil: use a `ConductionMaterial` directly.

## Verification
Tolerances set before the tests ran, except the dry-conductivity row
(chosen after a hand check of one soil; see the note).

| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| Loam (40 % sand, 20 % clay): θ_sat, B, ψ_sat, k_sat; ψ, k power laws | CLM eqs. evaluated independently | 1e-14 | pass (0.4386, 6.090, −0.2270 m, 3.772e-6 m/s) |
| Peat (f_om = 1) and f_om = 0.3 series k_sat | CLM organic values and eq. 7.98 | 1e-14 | pass |
| λ(dry), λ(saturated), monotonic in water, frozen > unfrozen, saturated heat capacity | eqs. 6.78–6.90 with IAPWS water | 1e-14 | pass for sand, loam, clay |
| Dry λ of three measured soils (sand ρ_d 1650, sandy loam 1320, silty clay loam 1330 kg m⁻³) | Xiong et al. 2023: 0.21, 0.19, 0.17 W m⁻¹ K⁻¹ | 25 % | pass (+20.6 %, −11.9 %, −0.3 %) |

Note: the 25 % band reflects the known scatter of Johansen's dry relation;
it was picked after checking the sand by hand, so it is not a blind
pre-registration.

## Known limitations
- Regressions, not mechanistic: Cosby's relations scatter by a factor of
  several in k_sat for a given texture.
- No measured saturated or partly saturated conductivities were reachable
  to check λ_sat and K_e (Tarnawski et al. 2015, Lu et al. 2007 are
  paywalled); only the dry relation is checked against data.
- Quartz content is not used (CLM's λ_s from sand and clay instead of
  Johansen's quartz-based λ_s).
- Gravel, salinity and soil freezing-point depression are not modelled.
