# Model card: cloud optics and the Tripleclouds solver (ecRad scheme)

## Summary
Radiative effect of clouds on the column interface
(`ColumnRadiation::compute_all_sky`): liquid and ice optical properties per
ecCKD g-point from ECMWF ecRad's "general cloud optics" scattering tables
(`worldsim_radiation::cloud_optics`), and ecRad's Tripleclouds two-stream
solver with exponential–random overlap and horizontal inhomogeneity
(`worldsim_radiation::tripleclouds`), for both the longwave (with cloud
scattering) and the shortwave. Inputs per layer: cloud fraction, grid-box
mean liquid and ice water paths (kg m⁻²), effective radii (m); per column:
fractional standard deviation of water content and overlap decorrelation
length. Cloud fraction and water paths come from the atmosphere
(`docs/models/cloud-cover.md`).

## Governing equations
**Cloud optics.** Bulk single-scattering tables on a wavenumber grid ν_j
and effective-radius grid r_e give mass extinction k_e (m² kg⁻¹), single
scattering albedo ω and asymmetry g. Liquid: Mie theory for gamma size
distributions (shape 2); ice: Baum et al. (2014) general habit mixture.
Linear interpolation in r_e, clamped to the table. Each table property is
mapped to g-point i by the matrix M_ij of ecRad's
`radiation_spectral_definition::calc_mapping` (per-g-point branch): the
fraction of g-point i in each ecCKD spectral interval (`gpoint_fraction`),
weighted by the solar spectral irradiance (shortwave) or the Planck
function at 273.15 K (longwave), integrated piecewise linearly over ν.
Before averaging the properties are delta-Eddington scaled
(f = g², τ' = (1 − ωf)τ, ω' = ω(1 − f)/(1 − ωf), g' = (g − f)/(1 − f));
extinction is averaged directly ("thin averaging"); ω is averaged by the
thick-layer rule of Edwards & Slingo (1996, eqs. 17–19): the reflectance of
an infinitely thick layer R∞ = (1 − s)/(1 + s), s = √((1 − ω)/(1 − ωg)), is
averaged and ω recovered as ω = 4R∞/((1 + R∞)² − g(1 − R∞)²) (ecRad's
default for both liquid and ice); the scaling is then reverted. In-cloud water path W/max(c, 10⁻⁶); τ = k_e W. Liquid and
ice combine as τ = τ_l + τ_i, ω = (τ_l ω_l + τ_i ω_i)/τ, g weighted by
scattering optical depth, then delta-Eddington scaled again
(ecRad `delta_eddington_extensive`). Gas optics are not delta-scaled.

**Inhomogeneity (Tripleclouds).** Each layer is split into clear sky
(1 − c) and two cloudy regions representing a gamma distribution of
in-cloud optical depth with fractional standard deviation F (ecRad
`calc_region_properties`): the thinner region has area
c·clamp(0.5 + 0.4(F − 1.5)/2.225, 0.5, 0.9) and optical-depth scaling
s₂ = 0.025 + 0.975 exp(−F(1 + F/2 (1 + F/2))); the thicker region's scaling
conserves the in-cloud mean optical depth.

**Overlap.** Exponential–random (Hogan & Illingworth 2000): adjacent
layers overlap with α = exp(−Δz/L), Δz = ½ (R_d/g) T_{k+1/2}
ln(p_{k+3/2}/p_{k−1/2}) between layer midpoints (top layer uses its own
thickness); inhomogeneities decorrelate with α^{1/0.5}. Shonk et al.
(2010) give L = 2.899 − 0.02759 |φ| km. Region-to-region transfer matrices
U, V of Shonk & Hogan (2008); total cover 1 − Π V₀₀.

**Two-stream.** Longwave: γ₁ = D − Dω(1+g)/2, γ₂ = Dω(1−g)/2, D = 1.66,
Planck source linear in optical depth between half levels; non-scattering
layers use the analytic transmission and linear source. Shortwave:
Meador & Weaver (1980) coefficients with the PIFM of Zdunkowski et al.
(1980), direct beam at μ₀, adding through the regions. Net flux
F = F↑ − F↓; heating dT/dt = (g/c_p) ∂F/∂p.

## Sources
- R. J. Hogan & A. Bozzo, "A flexible and efficient radiation scheme for
  the ECMWF model", J. Adv. Model. Earth Syst. 10, 1990 (2018),
  doi:10.1029/2018MS001364. ecRad source and tables:
  github.com/ecmwf-ifs/ecrad commit 646ee28 (Apache-2.0), files
  `radiation/radiation_tripleclouds_{lw,sw}.F90`,
  `radiation_cloud_optics.F90`, `radiation_general_cloud_optics_data.F90`,
  `radiation_spectral_definition.F90`, `radiation_two_stream.F90`,
  `radiation_overlap.F90`, `radiation_regions.F90`,
  `data/mie_droplet_scattering.nc`,
  `data/baum-general-habit-mixture_ice_scattering.nc` (retrieved
  2026-12-12; text conversions by `tools/radiation/gen_cloud_scattering.py`,
  sha256 recorded in the data headers).
- J. K. P. Shonk & R. J. Hogan, "Tripleclouds", J. Climate 21, 2352 (2008),
  doi:10.1175/2007JCLI1940.1.
- J. K. P. Shonk, R. J. Hogan, J. M. Edwards & G. G. Mace, Q. J. R.
  Meteorol. Soc. 136, 1191 (2010), doi:10.1002/qj.647 (decorrelation
  length).
- R. J. Hogan & A. J. Illingworth, Q. J. R. Meteorol. Soc. 126, 2903
  (2000), doi:10.1002/qj.49712656914 (exponential–random overlap).
- B. A. Baum, P. Yang, A. J. Heymsfield et al., J. Appl. Meteorol.
  Climatol. 53, 1006 (2014) (ice general habit mixture).
- J. M. Edwards & A. Slingo, Q. J. R. Meteorol. Soc. 122, 689 (1996)
  (thick averaging).
- J. H. Joseph, W. J. Wiscombe & J. A. Weinman, J. Atmos. Sci. 33, 2452
  (1976) (delta-Eddington).
- W. E. Meador & W. R. Weaver, J. Atmos. Sci. 37, 630 (1980);
  W. Zdunkowski, R. M. Welch & G. Korb, Beitr. Phys. Atmos. 53, 147 (1980).
- Q. Fu, P. Yang & W. B. Sun, J. Atmos. Sci. 54, 2799 (1997) (longwave
  two-stream with scattering, γ₁, γ₂ above).
- R. J. Hogan & M. Matricardi, J. Adv. Model. Earth Syst. 14 (2022),
  doi:10.1029/2022MS003033 (ecCKD g-point spectral definition).

## Parameters
| Symbol | Meaning | Value | Unit | Uncertainty | Source |
| --- | --- | --- | --- | --- | --- |
| D | longwave diffusivity | 1.66 | – | standard | Elsasser; ecRad |
| c_min | cloud-fraction threshold | 10⁻⁶ | – | – | ecRad default |
| — | inhomogeneity decorrelation scaling | 0.5 | – | – | ecRad default |
| — | minimum Gamma optical-depth scaling | 0.025 | – | – | ecRad |
| T_map | Planck weighting temperature (LW mapping) | 273.15 | K | – | ecRad |
| L | overlap decorrelation length | caller | m | ~±1 km | Shonk et al. 2010 |

## Validity range
Liquid r_e 1–50 µm, ice r_e within the Baum table (values outside are
clamped to the table edge). One-dimensional (plane-parallel) radiative
transfer: no 3D cloud-side effects (ecRad's SPARTACUS is not ported).
Tables are for spherical droplets and the Baum habit mixture only.

## Conserved quantities
Energy: column-integrated heating equals the net flux convergence to
rounding (test). Region optical depths conserve the in-cloud mean.
Overlap matrices conserve area (columns sum to one).

## Numerical method
Per g-point two-stream, adding through three regions per layer
(Tripleclouds). In clear layers the regions are merged, so with
scattering clear sky (Rayleigh) Tripleclouds is not exactly the
independent-column average; without clear-sky scattering it is.

## Verification
| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| Liquid extinction in geometric-optics limit, 0.55 µm | 3/(2ρ_w r_e) | 10 % | pass |
| Delta-Eddington revert round trip | identity | 1e-12 | pass |
| g-point mapping rows normalised, inside the band | definition | 1e-12 | pass |
| Constant spectral properties preserved by the mapping | definition | 1e-12 | pass |
| Region optical depths conserve the mean | definition | 1e-12 | pass |
| Overlap cover for α = 1, 0, 0.4 | analytic max/random/exp | 1e-12 | pass |
| Cloudless = clear-sky solver | same equations | 1e-10 | pass |
| Maximum overlap = 2-column average (no clear scattering) | ICA | 1e-9 | pass |
| Overcast SW = adding method | adding | 1e-9 | pass |
| Random overlap, no scattering = 4-column average | ICA | 1e-9 | pass |
| Isothermal non-scattering: F↑ = πB | analytic | 1e-9 | pass |
| Cloudless all-sky column = clear column interface | SW same equations; LW scheme difference | SW 1e-6, LW 1.5 W m⁻² | pass (LW 0.43/0.83) |
| Thick overcast liquid at 800 hPa radiates σT⁴ | black body | 3 % | pass (0.1 %, 0.9 %) |
| Low stratocumulus (100 g m⁻², 900 hPa), US Std, μ₀ 0.5 | sign/size: SW CRE < −150, 0 < LW CRE < 30 | — | pass (−209, +20) |
| Cirrus (20 g m⁻², 250 hPa) | LW CRE > 30 | — | pass (+51; SW −58) |
| Random vs maximum overlap of adjacent half-covered layers | more reflection | > 10 W m⁻² | pass (281 vs 238) |
| Inhomogeneity lowers albedo (FSD 1.5 vs 0.1) | plane-parallel albedo bias | sign | pass |
| Column heating closes the energy budget | flux divergence | 1e-9 rel | pass |

## Known limitations
- No direct line-by-line or ecRad output comparison of cloudy fluxes yet:
  the ecRad `test/ifs/ecrad_meridian` reference includes 13 aerosol
  species, so it needs the aerosol optics port first (next step).
- Effective radii must be supplied; the IFS diagnoses (Martin et al. 1994
  liquid, Sun & Rikus 1999 / Sun 2001 ice) are not yet ported.
- No 3D effects (SPARTACUS), no snow/rain optics, no aerosol–cloud
  interaction.
- The clear-sky longwave of `compute_all_sky` (diffusivity, linear source)
  differs from `compute` (angular quadrature, layer source) by < 1 W m⁻².
