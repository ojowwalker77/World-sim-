# Model card: correlated k-distribution gas optics (ecCKD format)

## Summary
Fast longwave gas optics for the column heating-rate interface
(`worldsim_radiation::ckd_model`): layer optical depths and Planck sources
for 32 g points (k terms) covering 0–3260 cm⁻¹, from the ecCKD 1.0
"climate" model (ECMWF, Hogan & Matricardi 2022), which is fitted to the
CKDMIP line-by-line spectra. One column of 54 layers costs 32 spectral
points instead of the 7.2 million of the line-by-line reference
(`lbl_longwave`), against which it is verified.

Shortwave: the ecCKD 1.4 "climate rgb" model (32 g points, 250–50 000
cm⁻¹ in five bands, the ecRad default) gives gas absorption and Rayleigh
scattering optical depths and the solar flux in each g point
(`CkdModel::sw_climate`, `CkdShortwave`), verified against CKDMIP's
line-by-line shortwave fluxes.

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
- Shortwave: the same absorption look-up (composite, H₂O, O₃, CO₂, CH₄,
  N₂O); Rayleigh optical depth τ_R,i = N k_R,i with a molar scattering
  coefficient k_R,i per g point (m² mol⁻¹); total τ = τ_abs + τ_R,
  single-scattering albedo ω = τ_R/τ, asymmetry 0 (ecRad
  `radiation_ecckd_interface`). The top-of-atmosphere flux normal to the
  beam in g point i is the column's solar flux times Sᵢ/ΣS, with Sᵢ the
  model's solar flux per g point (ΣS = 1361 W m⁻²). Transfer: the existing
  two-stream solver (`shortwave`, PIFM coefficients, adding method).

## Sources
- RFMIP-IRF: R. Pincus, P. M. Forster & B. Stevens, Geosci. Model Dev. 9,
  3447 (2016), doi:10.5194/gmd-9-3447-2016; conditions UColorado-RFMIP-1-2
  (CC BY-SA 4.0); benchmark AER LBLRTM-12-8 rad-irf r1i1p1f1 on CMIP6 ESGF
  (version 20190514; CC BY-NC-SA 4.0, only profile-weighted means vendored);
  `tools/radiation/gen_rfmip.py`.
- Hogan, R. J., and M. Matricardi, 2022: A tool for generating fast
  k-distribution gas-optics models for weather and climate applications.
  J. Adv. Model. Earth Syst., 14, e2022MS003033, doi:10.1029/2022MS003033.
- Model file: ecRad `data/ecckd-1.0_lw_climate_fsck-32b_ckd-definition.nc`
  (github.com/ecmwf-ifs/ecrad, commit 646ee28, Apache License 2.0; licence
  and notice vendored in `crates/radiation/data/ecckd/`), converted to text
  by `tools/radiation/gen_ecckd.py` (SHA-256 of the source in the header).
- Shortwave model file: ecRad
  `data/ecckd-1.4_sw_climate_rgb-32b_ckd-definition.nc`, same commit and
  licence, same converter.
- CKDMIP shortwave protocol (PIFM two-stream, surface albedo 0.15,
  TSI 1361 W m⁻², μ₀ = 0.1–0.9): CKDMIP documentation and
  `work/sw/run_sw_lbl_evaluation.sh` (github.com/rjhogan/ckdmip); the
  reference fluxes `ckdmip_<set>_sw_fluxes_<scenario>.h5` from
  aux.ecmwf.int/ecpds/home/ckdmip/sw_fluxes/, vendored as text by
  `tools/radiation/gen_ckdmip_sw.py` (SHA-256 of every file in the header).
- Algorithm: ecRad `radiation/radiation_ecckd.F90`
  (`calc_optical_depth_ckd_model`, `calc_planck_function`) and
  `radiation_ecckd_gas.F90`, same commit; the 1.66 diffusivity of the
  ecCKD training from ecCKD `src/ecckd/constants.h` (github.com/ecmwf-ifs/ecckd).
- U.S. Standard Atmosphere 1976 with AFGL constituents: Anderson et al.,
  AFGL-TR-86-0110 (1986), vendored from LBLRTM's tables (`afgl`).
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
- Clear sky, no scattering by gases in the longwave; Rayleigh scattering
  in the shortwave.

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
| Column interface (`CkdLongwave`): optical depths and half-level sources; fluxes through `ColumnRadiation` | the direct calculation | 10⁻¹² (τ), exact (B); 0.5 W m⁻² (solver's layer-temperature source; measured 0.24) | pass |
| Present-day fluxes, 50 Evaluation-1 profiles, one angle (diffusivity 1.66) | CKDMIP LBLRTM single-angle fluxes (training set) | OLR rms 0.3, max 1.0; surface down rms 0.8, max 2.5 W m⁻²; heating rms 0.4 (p ≥ 100 hPa), 0.15 K d⁻¹ (0.02–100 hPa) | pass (OLR rms 0.14, max 0.45; surface rms 0.42, max 1.28; 0.22 and 0.062 K d⁻¹) |
| Forcing, 50 profiles: CO₂ 280→560 and 180→2240 ppm, CH₄ 350→3500 ppb, N₂O 190→540 ppb, CFC-11, CFC-12 present-day | CKDMIP LBLRTM single-angle | TOA rms 0.15, 0.4, 0.15, 0.06, 0.01, 0.01 W m⁻²; surface rms 0.5, 0.5, 0.15, 0.1, 0.02, 0.02 | pass (TOA 0.074, 0.21, 0.074, 0.027, 0.004, 0.003) |
| Downward fluxes, 50 independent Evaluation-2 profiles, 4 Gauss angles, present / CO₂ 560, 2240 / CH₄ 3500 | CKDMIP LBLRTM 4-angle downward fluxes | surface rms 1.2, max 4; all levels rms 0.6, max 12 W m⁻² | pass (present: 0.77, 2.6; 0.37, 9.0) |
| Shortwave: solar flux per g point sums to 1361 W m⁻²; solar-weighted Rayleigh optical depth of 1013 hPa of air | CKDMIP TSI; Bodhaine et al. 1999 (0.36 at 400 nm, 0.016 at 1 µm) | 10⁻³ W m⁻²; between 0.05 and 0.15 | pass |
| Shortwave column interface (`CkdShortwave` through `ColumnRadiation`), 3 profiles × 3 μ₀ | the direct calculation | 10⁻⁷ of 1361 W m⁻² (renormalised solar fractions) | pass |
| Shortwave present-day fluxes, 50 Evaluation-1 profiles × 5 μ₀ | CKDMIP LBLRTM shortwave fluxes (training set) | TOA up rms 0.6, max 1.5; surface down rms 0.8, max 3.5; heating rms 0.1 (p ≥ 100 hPa), 0.16 K d⁻¹ | pass (TOA up −0.30 mean, 0.35 rms, 0.98 max; surface down 0.26 rms, 0.75 max; 0.056 and 0.096 K d⁻¹) |
| Same, 50 independent Evaluation-2 profiles | CKDMIP LBLRTM shortwave fluxes | as above | pass (TOA up 0.30 rms, 0.73 max; surface down 0.47 rms, 2.3 max; 0.063 and 0.109 K d⁻¹) |
| Shortwave forcing, CO₂ 280→560 and 180→2240 ppm, CH₄ 350→3500 ppb, N₂O 190→540 ppb, both sets | CKDMIP LBLRTM | rms ≈ 2× measured | pass (TOA rms 0.018, 0.075, 0.071, 0.009; surface absorbed 0.067, 0.166, 0.221, 0.034 W m⁻²) |
| U.S. Standard 1976 (AFGL, CO₂ 330 ppm): OLR, surface down, 2×CO₂ forcing at top, 11 km and surface | our line-by-line reference (`lbl_longwave`, one angle) | 1.0, 1.5; 0.15, 0.15, 0.4 W m⁻² | pass (OLR 259.62 vs 259.22; forcing 2.79 vs 2.74, 5.19 vs 5.22, 2.65 vs 2.85) |
| Present-day fluxes, 50 Evaluation-1 profiles, one angle, no CFCs | our line-by-line reference (`worldsim_lw_fluxes.txt`, HITRAN2024 + MT_CKD 4.3) | OLR rms 1.0, max 2.5; surface down rms 3, max 6, \|mean\| 1.5 W m⁻²; heating rms 0.4, 0.12 K d⁻¹ | pass (OLR +0.42 mean, 0.75 rms; surface +0.72, 2.0 rms; 0.23 and 0.072 K d⁻¹; the spectroscopy difference to CKDMIP dominates) |
| **RFMIP-IRF** (Pincus et al. 2016): 100 sites × 18 experiments (present day, pre-industrial, 0.5–8×CO₂, PI CH₄/N₂O/O₃/halocarbons, +4 K, +4 K constant RH, "future", LGM), profile-weighted global means; LW 3 Gauss angles, SW PIFM two-stream; gases H₂O, O₃, CO₂, CH₄, N₂O, CFC-11-eq, CFC-12 | AER LBLRTM v12.8 (CMIP6 RFMIP, forcing index 1, all 40 gases) | fluxes: OLR 0.6, TOA SW up 0.05, surface LW down 1.5, surface SW down 0.6 W m⁻²; forcing vs present day: 0.3, 0.03, 0.7, 0.2 | pass (fluxes max 0.54, 0.03, 1.30, 0.50; forcing max 0.28, 0.019, 0.68, 0.17, the largest in the +4 K experiment; 4×CO₂ TOA forcing error −0.03, 8×CO₂ −0.20) |

The largest Evaluation-2 errors (9 W m⁻² in the downward flux at two
half levels) sit below layers where the water-vapour mole fraction jumps
by two to three orders of magnitude, where the correlated-k assumption
(the same spectral ordering in every layer) is weakest.

For context, the 2×CO₂ forcings above are instantaneous and clear-sky for
one profile. The often-quoted 3.7 W m⁻² (Myhre et al., Geophys. Res. Lett.
25, 2715 (1998): ΔF = 5.35 ln(C/C₀)) is a global, all-sky,
stratosphere-adjusted value and is not directly comparable.

## Known limitations
- The model inherits the spectroscopy of its training data (LBLRTM 12.8, AER
  line file 3.6, MT_CKD 3.2), not that of our line-by-line reference
  (HITRAN2024, MT_CKD 4.3); refitting it to our reference with the ecCKD
  tool is possible and would make the two consistent.
- No CFC amounts in the column interface yet (zero).
- The shortwave model's solar spectrum is CKDMIP's (scaled to 1361
  W m⁻²), fixed inside the g points; our TSIS-1 HSRS (`solar`) is not yet
  used to reweight it, and solar-cycle variability is not included.
- Clouds and aerosols: see `cloud-optics.md` and `aerosol-optics.md`.
- HFC-134a-equivalent is not represented separately (RFMIP's `hfc134aeq`,
  0.26 ppb present day); the CFC-11-equivalent carries the other minor
  halocarbons as in CKDMIP.
