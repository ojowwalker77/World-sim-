# Model card: aerosol optics (IFS cycle 50R1, ecRad general aerosol optics)

## Summary
Absorption and scattering of sunlight and thermal radiation by the 13
aerosol classes of the ECMWF IFS (sea salt ×3, desert dust ×3, organic
matter, black carbon, sulfate, background organics, stratospheric sulfate),
averaged onto the ecCKD g-points (`worldsim_radiation::aerosol_optics`) and
used by `ColumnRadiation::compute_tripleclouds`. Input: mass mixing ratio
per class and layer.

## Governing equations
Per species, wavenumber ν_j and (hydrophilic) relative-humidity bin r:
mass extinction k_e (m² kg⁻¹), single-scattering albedo ω, asymmetry g,
computed with Mie theory by ECMWF's ecaerrad 1.20 from the size
distributions and refractive indices of each species' source. Onto g-point
i with ecRad's `calc_mapping` matrix M (solar- or Planck-weighted ecCKD
g-point fractions, see `cloud-optics.md`):
k̄_e = Σ_j M_ij k_e,j, ω̄ = Σ M_ij k_e,j ω_j / k̄_e,
ḡ = Σ M_ij k_e,j ω_j g_j / (k̄_e ω̄).
Layer τ = Σ_classes k̄_e m Δp/g. Longwave: absorption only,
τ(1 − ω) (the IFS has no longwave aerosol scattering). Shortwave: the
aerosol sum is delta-Eddington scaled (f = g²) and added to the gas and
Rayleigh optics: τ = τ_gas + τ_a′, ω = (ω_R τ_R + ω_a′τ_a′)/τ,
g = ω_a′τ_a′g_a′/(ω τ). Hydrophilic species use the RH bin whose lower
bound is the largest below RH = q/q_s, q_s = min(1, 0.622 e_s/p),
e_s = 611 exp(17.269 (T − 273.16)/(T − 35.86)) Pa (Tetens 1930 in Murray's
1967 form; ecRad's formula, used so the bins are those of the IFS), at the
layer's midpoint pressure and mean half-level temperature.

## Sources
- A. Bozzo, A. Benedetti, J. Flemming, Z. Kipling & S. Rémy, "An aerosol
  climatology for global models based on the tropospheric aerosol scheme
  in the Integrated Forecasting System of ECMWF", Geosci. Model Dev. 13,
  1007 (2020), doi:10.5194/gmd-13-1007-2020.
- ecRad (github.com/ecmwf-ifs/ecrad, commit 646ee28, Apache-2.0):
  `data/aerosol_ifs_50R1.nc` (ecaerrad 1.20, settings IFS_CY50R1, created
  2025-03-07; sha256 in the vendored file's header),
  `radiation/radiation_aerosol_optics.F90`,
  `radiation_aerosol_optics_data.F90` (`calc_rh_index`),
  `radiation_thermodynamics.F90` (saturation), class map from
  `test/ifs/configCY50R1_ecckd.nam`.
- Optical models named in the table: OPAC (M. Hess, P. Koepke & I. Schult,
  Bull. Am. Meteorol. Soc. 79, 831 (1998)) for sea salt, organics and
  black carbon; GACP (Lacis et al.) ammonium sulfate; S. Woodward,
  J. Geophys. Res. 106, 18155 (2001) dust; K. F. Palmer & D. Williams,
  Appl. Opt. 14, 208 (1975) stratospheric sulfuric acid.
- R. J. Hogan & A. Bozzo, J. Adv. Model. Earth Syst. 10, 1990 (2018).

## Parameters
| Symbol | Meaning | Value | Unit | Uncertainty | Source |
| --- | --- | --- | --- | --- | --- |
| — | relative-humidity bin lower bounds | 0, .1, .2, .3, .4, .5, .6, .7, .8, .85, .9, .95 | – | – | aerosol_ifs_50R1.nc |
| — | IFS class → optical model | −1 −2 −3 7 8 9 −4 10 11 11 −5 10 20 | – | – | configCY50R1_ecckd.nam |

## Validity range
Optical properties are for the IFS's assumed size distributions per class;
aerosol mass mixing ratios outside the climatological range are still
handled linearly. RH above 95 % uses the 95–100 % bin.

## Conserved quantities
Energy: aerosols enter the same solver; heating closes the budget as for
clouds.

## Numerical method
Precomputed per-g-point tables (one-time spectral averaging); per layer a
sum over classes.

## Verification
| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| Table parses; ω ∈ [0,1], g ∈ [−1,1], k_e ≥ 0 | definition | – | pass |
| Spectrally constant properties preserved by averaging | definition | 1e-12 | pass |
| Sea salt swells (k_e at 96 % RH > 3× at 30 %), black carbon ω < 0.4, sulfate ω > 0.99 at 0.55 µm, fine dust k_e > coarse | known aerosol physics | – | pass |
| RH bins; e_s(20 °C) = 2339 Pa | IAPWS 2339 Pa | 5 Pa | pass |
| **Full scheme vs ecRad on its IFS meridian case** (32 columns, 137 levels, clouds + 13 aerosol classes, ecCKD + Tripleclouds): all-sky and clear-sky LW up/down, SW up/down/direct at every half level | `ecrad_meridian_ecckd_tc_out_REFERENCE.nc` | 1e-3 W m⁻² | pass (max 6.9e-5 W m⁻², the float32 rounding of the reference) |
| Without aerosols the meridian fluxes depart from the reference | surface SW up to 41 W m⁻², LW 3.3 | > 10 / > 0.5 | pass |
| Heavy dust layer through the column: dims surface SW (−196 W m⁻²), heats the layer, raises surface LW | sign | – | pass |

## Known limitations
- Aerosol amounts are inputs: there is no aerosol transport, sources or
  chemistry yet; the IFS uses a climatology (CAMS) or prognostic aerosol.
- No aerosol–cloud interaction (droplet number uses fixed CCN, see
  `cloud-optics.md`).
- The saturation formula is ecRad's Tetens form, kept so the RH bins
  match the IFS; against Murphy & Koop (Q. J. R. Meteorol. Soc. 131, 1539
  (2005)) for liquid water it is 0.1–0.2 % low between 0 and 40 °C,
  0.7 % at −20 °C and 2.6 % at −40 °C, which only matters where RH sits
  on a bin edge.
