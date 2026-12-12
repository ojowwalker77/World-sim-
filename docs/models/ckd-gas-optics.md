# Model card: correlated k-distribution gas optics (ecCKD format)

## Summary
Fast longwave gas optics for the column heating-rate interface
(`worldsim_radiation::ckd_model`): layer optical depths and Planck sources
for 32 g points (k terms) covering 0–3260 cm⁻¹, from the ecCKD 1.0
"climate" model (ECMWF, Hogan & Matricardi 2022), which is fitted to the
CKDMIP line-by-line spectra. One column of 54 layers costs 32 spectral
points instead of the 7.2 million of the line-by-line reference
(`lbl_longwave`), against which it is verified.

## Governing equations
- Layer amount of air (moles per unit area): N = Δp/(g M), with Δp the
  layer's pressure thickness (Pa), g the gravitational acceleration
  (m s⁻²) and M = 28.970 g mol⁻¹ (the CKDMIP/ecCKD convention the model
  was fitted with).
- Optical depth of g point i: τᵢ = N Σ_gas f_gas kᵢ,gas(p, T[, x]), with
  k the molar absorption coefficient (m² mol⁻¹) and
  - f = 1 for the composite background (O₂, N₂ and the reference amounts of
    CH₄ and N₂O),
  - f = x for linear gases (O₃, CO₂, CFC-11, CFC-12),
  - f = x − x_ref for CH₄ (x_ref = 1921 ppb) and N₂O (332 ppb),
  - f = x with k also a function of ln x for H₂O (12 values,
    1.6·10⁻⁷ to 0.05);
  x is the mole fraction (mol mol⁻¹). Negative sums are set to zero.
- Look-up: p is the mean of the layer's half-level pressures; k is linear
  in ln p (53 values, 0.69 Pa to 1100 hPa), linear in T on a grid of 6
  temperatures offset per pressure (20 K apart, following a reference
  profile), linear in ln x for H₂O. Indices are clamped to the table
  (constant extrapolation), as in ecRad.
- Planck flux per g point Bᵢ(T) (W m⁻², into a hemisphere): linear
  interpolation in a 1 K table from 120 K, linear extrapolation above it
  and linear to zero below it. In the column interface the radiance is
  Bᵢ/π.
- Water vapour from specific humidity q (kg kg⁻¹): x = q M/M_H₂O (ecRad's
  mass-to-volume mixing ratio conversion), M_H₂O from HITRAN's isotopologue
  masses and natural abundances (18.0153 g mol⁻¹).
- Transfer: the existing longwave solver (`longwave`), no scattering,
  Planck source linear in optical depth; fluxes are summed over g points.

## Sources
- Hogan, R. J., and M. Matricardi, 2022: A tool for generating fast
  k-distribution gas-optics models for weather and climate applications.
  J. Adv. Model. Earth Syst., 14, e2022MS003033, doi:10.1029/2022MS003033.
- Model file: ecRad `data/ecckd-1.0_lw_climate_fsck-32b_ckd-definition.nc`
  (github.com/ecmwf-ifs/ecrad, commit 646ee28, Apache License 2.0; licence
  and notice vendored in `crates/radiation/data/ecckd/`), converted to text
  by `tools/radiation/gen_ecckd.py` (SHA-256 of the source in the header).
- Algorithm: ecRad `radiation/radiation_ecckd.F90`
  (`calc_optical_depth_ckd_model`, `calc_planck_function`) and
  `radiation_ecckd_gas.F90`, same commit; the 1.66 diffusivity of the
  ecCKD training from ecCKD `src/ecckd/constants.h` (github.com/ecmwf-ifs/ecckd).
- Training and evaluation data: CKDMIP, Hogan & Matricardi, Geosci. Model
  Dev. 13, 6501 (2020), doi:10.5194/gmd-13-6501-2020. The ECMWF ecCKD page
  (confluence.ecmwf.int/x/XwU0Dw, read 2026-12-12) states the climate
  models were trained on the 50 Evaluation-1 profiles and evaluated on the
  independent Evaluation-2 profiles.

## Parameters
| Symbol | Meaning | Value | Unit | Uncertainty | Source |
| --- | --- | --- | --- | --- | --- |
| M | molar mass of air for layer amounts | 28.970 | g mol⁻¹ | convention | CKDMIP |
| G | g points | 32 | 1 | — | ecCKD 1.0 lw climate |
| k | molar absorption coefficients | table | m² mol⁻¹ | fitted, see verification | ecCKD 1.0 |
| x_ref(CH₄), x_ref(N₂O) | reference mole fractions | 1921, 332 | ppb | defined | ecCKD 1.0 |

## Validity range
- Earth-like atmospheres: pressures 0.7 Pa to 1100 hPa and temperatures
  within the table (100 K span per pressure, 20 K steps), H₂O up to 5 %, CO₂ 180–2240
  ppm, CH₄ 350–3500 ppb, N₂O 190–540 ppb (the CKDMIP training ranges).
  Outside the table the coefficients are held at the edge value, which is
  not physical: results there are extrapolations.
- Clear sky, no scattering by gases in the longwave.

## Conserved quantities
None of its own; energy conservation of the column heating rates is that of
the solver and the flux-divergence form (`docs/models/radiative-transfer.md`).

## Numerical method
Table look-up with tri-/quadrilinear interpolation as above; 32 solver
calls per column.

## Verification
| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| Table shape, gases, dependence codes | the netCDF file | exact | pass |
| Table nodes reproduced; midpoints linear | the table | 10⁻¹² | pass |
| τ ∝ amount; per-point call = all-points call | exact | 10⁻¹⁴ | pass |
| Σ Bᵢ(T) = πB integrated over 0–3260 cm⁻¹ | Planck's law, CODATA 2022 | 10⁻³ | pass |
| M_H₂O from HITRAN isotopologues | 18.0153 g mol⁻¹ | 2·10⁻⁷ | pass |

## Known limitations
- The model inherits the spectroscopy of its training data (LBLRTM 12.8, AER
  line file 3.6, MT_CKD 3.2), not that of our line-by-line reference
  (HITRAN2024, MT_CKD 4.3); refitting it to our reference with the ecCKD
  tool is possible and would make the two consistent.
- No CFC amounts in the column interface yet (zero).
- Shortwave gas optics are not yet included.
