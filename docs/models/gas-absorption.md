# Model card: gas absorption, continuum and solar spectrum

## Summary
Absorption of radiation by atmospheric gases computed line by line from
spectroscopic line parameters in the HITRAN conventions
(`worldsim_radiation::{hitran, lineshape, lbl}`). This is the reference
calculation: fast gas optics (a k-distribution) are built from it and
verified against it. Part 2a provided the line-by-line machinery. Part 2b
adds the MT_CKD 4.3 water-vapour continuum (`continuum`), the TSIS-1
solar reference spectrum (`solar_spectrum`) and the tooling that fetches
HITRAN2024 line lists with recorded hashes. Part 2c adds the other
continua of MT_CKD 4.3 (`continua`): CO₂, collision-induced O₂ and N₂
bands, the O₂ Herzberg and far-UV continua and the O₃ Chappuis,
Hartley–Huggins and Hartley bands. Part 3a adds the line-by-line
longwave reference for a column (`lbl_longwave`), the multigrid line
summation that makes it affordable (`multigrid`) and the CKDMIP benchmark
(`ckdmip`, `data/ckdmip`).

## Governing equations
Cross section per molecule of a gas, at wavenumber ν:
σ(ν) = Σᵢ Sᵢ(T) g_V(ν − ν*ᵢ; α_D,i, γ_L,i)

- Line intensity:
  S(T) = S(T_ref) · Q(T_ref)/Q(T) · e^{−c₂E″/T}/e^{−c₂E″/T_ref} · (1 − e^{−c₂ν/T})/(1 − e^{−c₂ν/T_ref}),
  with T_ref = 296 K.
- Lorentz half width: γ_L = (T_ref/T)^{n_air} [γ_air (p − p_s) + γ_self p_s].
- Line centre: ν* = ν + δ_air (p − p_s).
- Doppler half width: α_D = (ν/c) √(2RT ln 2 / M).
- Voigt profile: g_V(Δ) = √(ln2/π)/α_D · Re w(z), with
  z = √(ln2)(Δ + iγ_L)/α_D and w the Faddeeva function.
- Wings: each line is evaluated within ±25 cm⁻¹ of its centre. For water
  vapour the profile value at 25 cm⁻¹ is subtracted inside the cut (the
  "pedestal"), the convention that defines the MT_CKD continuum.
- Column reference (`lbl_longwave`, LBLRTM's conventions, `oprop.f90`
  `CONVF4`/`RADFN`): every gas cut at 25 cm⁻¹ with the Lorentz pedestal
  L(25 cm⁻¹) subtracted, CO₂ with (2 − Δ²/c²)L(c), which matches value and
  slope at the cut; the Van Vleck–Huber form
  k(ν) = N S(T) R(ν,T)/R(ν*,T) [g(ν − ν*) + g(ν + ν*)] (the mirror term
  only reaches ν ≥ 0 for ν* < 25 cm⁻¹), so the line-centre intensity is
  exactly S(T); plus the continua. Layer amounts N = x Δp N_A/(g₀ M) with
  CKDMIP's M = 28.970 g mol⁻¹.
- Longwave transfer (no scattering): for each Gauss–Legendre angle μ,
  I_out = I_in e^{−τ/μ} + B_exit(1 − f) + B_entry(f − e^{−τ/μ}),
  f = (1 − e^{−τ/μ})/(τ/μ), the Planck source linear in τ between the
  half-level temperatures; F = Σ 2π wᵢ μᵢ Iᵢ.

| Symbol | Meaning | SI unit |
| --- | --- | --- |
| ν, ν* | line position, pressure-shifted position | m⁻¹ |
| S | line intensity per molecule of the gas (natural isotopic mix) | m |
| E″ | lower-state energy | m⁻¹ |
| γ_air, γ_self, δ_air | broadening and shift coefficients at 296 K | m⁻¹ Pa⁻¹ |
| n_air | temperature exponent of γ | 1 |
| Q | total internal partition sum | 1 |
| p, p_s | total pressure, partial pressure of the absorber | Pa |
| M | molar mass of the isotopologue | kg mol⁻¹ |
| σ | absorption cross section | m² |

Water-vapour continuum (MT_CKD 4.3), cross section per water molecule at
mole fraction x = p_w/p:
- σ_self = C_s(ν) (T_ref/T)^{n(ν)} x (p/p_ref)(T_ref/T) R(ν, T)
- σ_foreign = C_f(ν) (1 − x) (p/p_ref)(T_ref/T) R(ν, T)
- R(ν, T) = ν tanh(c₂ν/2T), the radiation term.
- C_s, C_f, n are tabulated every 10 cm⁻¹ (−20 to 20 000 cm⁻¹); σ is formed
  on the nodes and interpolated with LBLRTM's four-point `XINT` (cubic
  Hermite with central-difference slopes), as MT_CKD's own code does.

Other continua (`continua`), optical depth along a path with column
amounts W (molecules cm⁻²), ρ/ρ₀ = (p/1013 hPa)(296 K/T), amagat
a = (p/1013 hPa)(273 K/T), x_i = W_i/W_total and "N₂" = everything not
H₂O or O₂ (LBLRTM's convention):
- CO₂: τ = f(ν) χ(ν) (T/246 K)^{n(ν)} W_CO₂ 10⁻²⁰ ρ/ρ₀ R; χ on 2000–2998
  cm⁻¹, n on the 2386–2434 cm⁻¹ band head.
- O₃ Chappuis: τ = [X + (Y + Z ΔT) ΔT]/ν · W_O₃ 10⁻²⁰ R, ΔT = T − 273.15 K;
  Hartley–Huggins: S₀/ν (1 + c₁ΔT + c₂ΔT²) W_O₃ 10⁻²⁰ R; Hartley (≥ 40 800
  cm⁻¹): S/ν W_O₃ R.
- O₂: fundamental (1340–1850) 10²⁰/L · x(ν) e^{θ(ν)(1/296 − 1/T)}/ν ·
  W_O₂ 10⁻²⁰ a R; 1.27 µm: S/ν (W_O₂/L) a (x_O₂/0.446 + 0.3x_N₂/0.446 +
  x_H₂O) R; 1.06 µm: two damped Lorentzians (9375, 9439 cm⁻¹) ·
  x_O₂/0.209 · W_O₂ 10⁻²⁰ ρ/ρ₀ R; A band: S/ν (W_O₂/L) a R; visible:
  S/ν · x_O₂ W_O₂ 10⁻²⁰ a R / [L 10⁻²⁰ (55·273/296)² 89.5]; Herzberg:
  H(ν)(1 + 0.83 (p/1013 hPa)(273.16 K/T))/ν · W_O₂ 10⁻²⁰ R; far UV: S/ν
  W_O₂ 10⁻²⁰ R. L = 2.68675·10¹⁹ cm⁻³ (the Loschmidt value the tables are
  normalised with).
- N₂: rotational C₂₉₆(C₂₂₀/C₂₉₆)^{(T−296)/(220−296)} (x_N₂ + f_O₂ x_O₂ +
  x_H₂O) (W_N₂/L) a R; fundamental with 272/228 K interpolation, O₂
  efficiency 1.294 − 0.4545 T/296 and H₂O efficiency (9/7)a(ν); first
  overtone S/ν (W_N₂/L) a R.
- All bands are formed on their table nodes (with R) and interpolated by
  `XINT`; nodes outside a table are zero.

Solar spectrum: E(λ), mean spectral irradiance at 1 au in 1-nm bins from
115 nm to 200 µm; band integrals take E constant within each bin, so any
partition of the spectrum, in λ or ν, sums exactly to the total.

## Sources
- HITRAN definitions and units, hitran.org/docs/definitions-and-units
  (read 2026-12-11); Rothman et al., JQSRT 60, 665 (1998).
- `.par` record layout and isotopologue table: HAPI 1.3.0.0 (hitran-api,
  MIT licence; Kochanov et al., JQSRT 177, 15 (2016)).
- Partition sums: TIPS-2025, Gamache et al., JQSRT 345, 109568 (2025),
  doi:10.1016/j.jqsrt.2025.109568, as distributed in HAPI 1.3.0.0
  (vendored to `crates/radiation/data/hitran_isotopologues.txt` by
  `tools/radiation/gen_hitran_metadata.py`). Lagrange interpolation as in
  the TIPS code.
- Faddeeva function: Weideman, SIAM J. Numer. Anal. 31, 1497 (1994);
  Laplace continued fraction for the wings, Gautschi, SIAM J. Numer. Anal.
  7, 187 (1970).
- Line wing convention: Clough, Kneizys & Davies, Atmos. Res. 23, 229
  (1989); Mlawer et al., Phil. Trans. R. Soc. A 370, 2520 (2012).
- Water-vapour continuum: MT_CKD 4.3, Mlawer et al., Phil. Trans. R. Soc. A
  370, 2520 (2012), doi:10.1098/rsta.2011.0295; data file
  `absco-ref_wv-mt-ckd.nc` and code from github.com/AER-RC/MT_CKD (commit
  679f0a4, 2024-05-08) and AER-RC/LBLRTM (`mt_ckd_h2o_module.f90`, commit
  a85ac73). Copyright AER Inc., redistributable for research with its
  notice (kept in the vendored file).
- Other continua: LBLRTM `contnm.f90` (AER-RC/LBLRTM commit a85ac73,
  SHA-256 6fbf59aa…), the code of MT_CKD 4.3, with the band references
  listed in `continua.rs` and in its own `CNTNM.OPTDPT` header (Thibault
  et al. 1997; Maté et al. 1999; Lafferty et al. 1996; Greenblatt et al.
  1990; Lu et al. 2010; Shapiro & Gush 1966; Borysow & Frommhold 1986;
  Boissoles et al. 2003). Tables read from the compiled COMMON blocks by
  `tools/radiation/dump_contnm.f90`, not re-typed.
- Solar spectrum: TSIS-1 HSRS, Coddington et al., Geophys. Res. Lett. 48,
  e2020GL091709 (2021), doi:10.1029/2020GL091709; version 2 and the
  full-spectrum extension, Coddington et al., Earth Space Sci. 10,
  e2022EA002637 (2023), doi:10.1029/2022EA002637; LASP LISIRD dataset
  `tsis1_hsrs_binned_fs` (read 2026-12-11).
- Line lists: HITRAN2024, Gordon et al., JQSRT 109807 (2026),
  doi:10.1016/j.jqsrt.2026.109807, fetched by
  `tools/radiation/fetch_hitran.py`; hashes in
  `crates/radiation/data/hitran/MANIFEST.txt`.
- Column benchmark: CKDMIP, Hogan & Matricardi, Geosci. Model Dev. 13,
  6501 (2020), doi:10.5194/gmd-13-6501-2020; Evaluation-1 profiles and
  LBLRTM fluxes from aux.ecmwf.int/ecpds/home/ckdmip (vendored by
  `tools/radiation/gen_ckdmip.py` with SHA-256 of every file). The
  4-angle flux files were written by CKDMIP software 0.8 (their
  `history`), whose n-stream solver had an upwelling bug fixed in 1.1
  (CHANGELOG of github.com/rjhogan/ckdmip, commit b33c96b, read
  2026-12-12; flux code `src/longwave_fluxes.F90`).
- Independent line-by-line check: AER LBLRTM v12.17 (github.com/AER-RC/LBLRTM,
  commit a85ac73) and LNFL v3.2 (AER-RC/LNFL, commit e79c278), Clough et
  al., JQSRT 91, 233 (2005), built from source and run by
  `tools/radiation/gen_lblrtm_layer_reference.py`.
- Window continuum change since MT_CKD 3.2: Mlawer et al., "A more
  transparent infrared window", J. Geophys. Res. Atmos. 129, e2024JD041366
  (2024), doi:10.1029/2024JD041366.
- Constants: CODATA 2022 via `worldsim-constants`.

## Parameters
| Symbol | Meaning | Value | Unit | Uncertainty | Source |
| --- | --- | --- | --- | --- | --- |
| T_ref | HITRAN reference temperature | 296 | K | defined | HITRAN |
| p_ref | HITRAN reference pressure | 101 325 | Pa | defined | HITRAN |
| — | wing cut-off | 25 | cm⁻¹ | convention | Clough et al. 1989 |
| Q(T) | partition sums, 1–1500 K on a 10 K grid | table | 1 | ≲ 10⁻³ (TIPS-2025) | Gamache et al. 2025 |
| p_ref, T_ref (MT_CKD) | continuum reference state | 1013 hPa, 296 K | — | defined | MT_CKD 4.3 file |
| C_s, C_f, n | continuum coefficients, 2003 nodes | table | cm² molecule⁻¹ (cm⁻¹)⁻¹ | see Mlawer et al. 2012 | MT_CKD 4.3 |
| E(λ) | solar spectral irradiance, 199 885 bins | table | W m⁻² nm⁻¹ | 0.3 % (460–2365 nm), 1.3 % elsewhere | TSIS-1 HSRS v2 |

## Validity range
- Temperatures 1 K to 1500 K (O₃: to 1000 K), any pressure where the
  Voigt profile holds. Line mixing, speed dependence and Dicke narrowing are
  not included. These matter for the CO₂ band wings and some H₂O lines at
  the 1 % level; the CO₂ wing treatment comes with the continuum in part 2b.
- Natural terrestrial isotopic abundances (HITRAN's S already includes
  them).

## Conserved quantities
The integral of a line's cross section over wavenumber is its intensity,
apart from the profile area beyond the cut-off.

## Numerical method
- Faddeeva function: Weideman's 36-term rational expansion with
  coefficients from a discrete cosine sum, computed once. In the line wings
  (|x| ≥ 6, y ≤ 1) the split w = e^{−z²} + (2i/√π)D(z) is used, with
  the Dawson part from a 40-level continued fraction. There Re w is tiny
  next to |w|, and this keeps it at full relative precision.
- Cross sections: direct summation over lines on a caller-supplied
  ascending grid, with each line's range found by binary search.
- Faddeeva function for |z| ≥ 10 (far wings, and the whole of a strongly
  pressure-broadened line): the asymptotic series, 2–9 terms by |z|, with
  e^{−z²} added only near the real axis (y < 1) where it is not negligible.
- Column reference: multigrid summation (`multigrid`). Level k has spacing
  4ᵏh₀; a line is evaluated exactly on level k within 64 spacings of its
  centre, and level k stores the difference from the cubic interpolation of
  the line's own samples on level k + 1, so after interpolating down, level
  0 is exact within 64 h₁ of every line and a cubic interpolation of smooth
  far wings elsewhere. Each line stops at the first level whose radius
  reaches the cut-off or beyond which less than its share of the budget of
  area lies (rigorous Lorentz + Gauss tail bound). Cost per line and layer:
  ~128 Voigt evaluations per level, about 4–7 levels.
- h₀ per layer and 5 cm⁻¹ block: the largest power-of-two multiple of the
  output spacing below a quarter of the narrowest Voigt half width near the
  block (LBLRTM's `SAMPLE = 4`) and 0.02 cm⁻¹; level 0 is interpolated
  (four-point Lagrange) to the output grid, which is CKDMIP's: 0.0002 cm⁻¹
  below 1300, 0.001 to 1700, 0.005 to 3260 cm⁻¹ (7.2 million points).
- Weak lines: per gas and layer, the weakest are dropped while the sum of
  N S φ (φ = largest R(ν)/R(ν*) within the cut) stays below half the
  layer's share of 0.002 cm⁻¹; the other half bounds the cut wings. The
  dropped ∫τ dν per gas over the column is at most 0.002 cm⁻¹ (flux error
  ≲ 2πB·0.002 cm⁻¹ ≈ 0.006 W m⁻²).
- Optical depths are kept in four groups (H₂O+O₃+O₂+N₂, CO₂, CH₄, N₂O)
  so that concentration scenarios are scale factors, as in CKDMIP; this
  neglects the change of self-broadening with the scaled gas (x ≤ 0.2 %).

## Verification
| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| Faddeeva w(z), 1992 points, x ∈ ±[10⁻⁶, 10⁴], y ∈ [0, 10³] | mpmath 1.4.1, 40 digits | 2·10⁻¹⁴ in |w|; Re w 10⁻¹⁴ abs, 2·10⁻⁹ rel where y ≥ 10⁻⁵ or |x| ≥ 6 | pass |
| Voigt normalisation; Gaussian and Lorentz limits; far-wing expansion | analytic | 10⁻⁹–10⁻¹¹ | pass |
| Doppler width two ways | identity | 10⁻¹⁴ | pass |
| TIPS-2025 Q(T), 10 isotopologues × off-grid T | HAPI `partitionSum` | 10⁻¹³ | pass |
| Isotopologue masses and abundance sums | atomic masses; Σ = 1 | 10⁻⁵; 10⁻⁶ | pass |
| `.par` parsing, SI conversion, error reporting | hand values | exact | pass |
| S(T) scaling | formula | 10⁻¹³ | pass |
| Cross sections, 7 lines, 4 states (1 atm to 1 hPa, self-broadening) | HAPI 1.3.0.0 with CODATA constants | 4·10⁻⁵ local + 10⁻⁶ peak | pass |
| ∫σ dν = S (inside the cut-off) | exact | 10⁻⁶ | pass |
| Pedestal subtraction: constant offset, continuous at the cut | exact | 10⁻¹² | pass |
| MT_CKD self and foreign σ, 5646 points, 6 states (1013–10 hPa, 200–305 K, x = 5·10⁻⁶–0.04), 5–19 975 cm⁻¹ and a 0.25 cm⁻¹ window | AER's Fortran `mt_ckd_h2o_absco` (built from source, double precision) | 3·10⁻⁶; up to 10⁻⁴ where the Fortran's radiation-term branches apply | pass |
| MT_CKD node values, interpolation weights (exact for quadratics), radiation-term limits, density scaling | analytic | 10⁻¹³–10⁻¹⁵ | pass |
| CO₂, O₃, O₂, N₂ continua, 4 states (1050–50 hPa, 215–310 K), 1–87 000 cm⁻¹ incl. 0.05 cm⁻¹ windows, each absorber alone | LBLRTM `CONTNM` (JRAD=1) built from source (`tools/radiation/contnm_driver.f90`) | 3·10⁻⁶ or the Fortran's radiation-term approximations; worst 0.91 of tolerance | pass |
| `Selection::ALL` = sum of absorbers; CO₂, O₃ linear and O₂–O₂ quadratic in amount | exact | 10⁻¹³ | pass |
| HSRS integral 202–2730 nm | 1324.94 W m⁻², TSIS-1 SIM/CSIM (Coddington et al. 2021 §4.1) | 0.2 % | pass (+0.06 %) |
| HSRS total, 115 nm–200 µm | TSI 1360.8 ± 0.5 W m⁻² (TIM, Kopp & Lean 2011) | 0.3 % | pass (1361.49, +0.05 %) |
| Band integrals partition the total; E_ν = E_λ λ² | exact | 10⁻¹³, 10⁻⁶ | pass |
| Layer optical depths, column 0, layers 3/20/35/53, 11 windows of 10 cm⁻¹ (500–3000 cm⁻¹), same HITRAN2024 lines and MT_CKD 4.3 | LBLRTM v12.17 built from source (`tools/radiation/gen_lblrtm_layer_reference.py`) | mean τ 2·10⁻³ rel, mean transmittance 3·10⁻⁴ | pass (1.1·10⁻³, 1.9·10⁻⁴) |
| Longwave fluxes, 50 CKDMIP Evaluation-1 columns, present day (CFC effect removed) | CKDMIP LBLRTM fluxes: 1-angle (1.66) for upward, 4-angle and 1-angle for downward | OLR rms 1.0, max 2.5; upward rms 1.0, max 3; surface down \|mean\| 1.5, rms 3, max 6; downward all levels rms 1.2, max 15 W m⁻² | pass (OLR −0.43 mean, 0.73 rms, 1.9 max; upward 0.70 rms; surface down −0.75 mean, 2.1 rms, 4.9 max; downward 0.79 rms, 11.7 max) |
| Heating rates, same columns | as above | rms 0.2 K/day (≥ 100 hPa), 0.08 K/day (0.02–100 hPa) | pass (0.12, 0.047) |
| Forcing, CO₂ 280→560 and 180→2240 ppm, CH₄ 350→3500 ppb, N₂O 190→540 ppb, TOA and surface | as above | rms ≈ 2× measured | pass (TOA 0.030/0.118/0.017/0.009, surface 0.070/0.254/0.028/0.014 W m⁻²) |

The HAPI tolerance is set by HAPI's own Voigt routine, which is 2.4·10⁻⁵
from mpmath near line centres for these parameters. HAPI's built-in second
radiation constant (1.4388028 cm K) is 1.8·10⁻⁵ above CODATA. The oracle
script swaps it, and HAPI's pre-2018 Doppler constants, for CODATA values.

The Fortran radiation term uses c₂ = 1.4387752 cm K (CODATA 1998) and
switches to series/limit forms for c₂ν/T ≤ 0.01 (all ν ≤ 0) and > 10; we use
ν tanh(c₂ν/2T) with CODATA 2022 throughout, so the comparison tolerance is
the size of those approximations at each point.

`CONTNM` leaves the 1.06 µm O₂ band's node grid and output range, and
the Herzberg band's lower output edge, to whatever band it computed
before (`O2INF2` and `O2HERZ` do not set them), so above 10 000 cm⁻¹ that
band depends on which other continua are on. We use the documented
ranges (9100–11 000 and ≥ 36 000 cm⁻¹) on fixed node grids and compare
with the Fortran where its state is the intended one (9100–10 000 cm⁻¹,
CO₂ computed first). `CONTNM` also starts each band's output one output
step above the band edge; those points are skipped.

### Column fluxes against CKDMIP
The CKDMIP line-by-line fluxes (Hogan & Matricardi, GMD 13, 6501 (2020))
were computed with LBLRTM, AER line file 3.6 and MT_CKD 3.2. The
CKDMIP 4-angle flux files (software 0.8/0.9) carry an n-stream upwelling
bug, fixed in CKDMIP 1.1 ("Fixed bug in n-stream longwave solver in
upwelling"): their upward fluxes are shifted by one layer. We therefore
compare upward fluxes and heating rates with the single-angle files
(diffusivity 1.66, a separate routine) and our own single-angle run, and
downward fluxes with both. With the 4-angle upward fluxes the OLR
appears ~2 W m⁻² off; with the single-angle files it agrees to −0.4.

The remaining differences are spectroscopic, not numerical: the same
layer optical depths agree with LBLRTM 12.17 to 10⁻³ on identical lines
(table above). The surface downward flux is ~0.7 W m⁻² lower than CKDMIP
in the mean; we attribute it to the water-vapour continuum update from
MT_CKD 3.2 to 4.3 (Mlawer et al. 2024, JGR e2024JD041366, describe the
4.x revisions and their effect on downwelling longwave flux) plus the
line-list change. A few isolated downward-flux differences of 5–12
W m⁻² (columns 9, 17, 19, near the surface) occur at single half-levels
where the water vapour mole fraction jumps tenfold between adjacent
layers; they appear against both reference files, so they come from the
layer treatment (CKDMIP's LBLRTM layer-mean optical depths and its
linear-in-τ source versus ours), not from the angular quadrature.

## Known limitations
- MT_CKD 4.3 was fitted with AER's line file (v3.8.1, HITRAN-based); used
  with HITRAN2024 lines the line/continuum split is slightly inconsistent.
  This is the standard practice of LBL codes and is within the continuum's
  own uncertainty, but it is a known approximation.
- The MT_CKD CO₂ continuum is the complement of LBLRTM's CO₂ lines, which
  carry first-order line coupling (Lamouroux et al. 2015) from AER's line
  file; HITRAN2024 `.par` records do not, so CO₂ Q-branches (667, 720,
  791 cm⁻¹) lack line mixing here. Its flux effect is within the CKDMIP
  comparison above (CO₂ forcing errors ≤ 0.12 W m⁻² at TOA).
- MT_CKD is defined to 20 000 cm⁻¹ (500 nm); the continuum is zero beyond.
- The HSRS represents solar minimum (December 2019); solar-cycle
  variability (~0.1 % in total, several % in the UV) is not included.
- Voigt profile only (no line mixing, speed dependence, Dicke narrowing).
- Direct summation is O(lines × grid points in their wings). It is fast
  enough for the reference calculations; the fast k-distribution handles
  the per-step cost.
