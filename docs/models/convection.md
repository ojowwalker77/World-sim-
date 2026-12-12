# Model card: moist convection (simplified Betts–Miller)

## Summary
Sub-grid moist convection for the global atmosphere core: the
simplified Betts–Miller (SBM) quasi-equilibrium relaxation of Frierson
(2007). Module `worldsim_fluids::convection` (`BettsMiller`), a
`ColumnForcing` of `primitive::PrimitiveEquations`. Its precipitation is
reported in `SurfaceExchange::rain` (`snow` when the lowest level is below
273.16 K) and accumulated in `PrimitiveEquations::precipitation`.

## Governing equations
Lift the lowest-level air. It follows its dry adiabat
T = T₀(p/p₀)^κ to the lifting condensation level, solved exactly:
q_s(T_LCL, p_LCL) = q₀. Above that it follows the pseudo-adiabat
```text
dT/d ln p = (κ T + L r_s/c_p) / (1 + L² r_s/(c_p R_v T²)),   r_s = q_s/(1 − q_s)
```
Buoyancy uses T_v = T(1 + (1/ε − 1)q), with q₀ below the LCL and q_s
above. CAPE = Σ R_d (T_v,p − T_v,e) Δln p over the buoyant levels. The
convecting layer runs from the surface to the last buoyant level above
the level of free convection. Where CAPE > 0 (Frierson 2007, eqs. 1–6):
```text
∂T/∂t = −(T − T_ref)/τ,   ∂q/∂t = −(q − q_ref)/τ,   T_ref = T_parcel,   q_ref = RH q_s(T_ref)
P_q = −Σ ∂q/∂t Δp/g,      P_T = Σ (c_p,m/L) ∂T/∂t Δp/g
```
- **Deep** (P_q > 0, P_T > 0): add one constant c to ∂T/∂t over the layer,
  so that Σ (c_p,m ∂T/∂t + L ∂q/∂t) Δp = 0. This is F07 eq. 5–6, with
  c_p,m and L_v(T) per level. Precipitation is P_q.
- **Shallow** (P_T > 0, P_q ≤ 0), the "shallower" scheme of F07 eqs.
  7–9: drop levels from the top until the rest precipitate P_q ≥ 0, keep
  the fraction of the last dropped level that makes P_q = 0, then apply
  the same enthalpy shift over the remaining layer. There is no
  precipitation.
- **Otherwise** there is no convection.

| Symbol | Meaning | SI unit |
| --- | --- | --- |
| τ | relaxation time | s |
| RH | reference relative humidity of the parcel profile | 1 |
| P_q, P_T | precipitation implied by the q and T relaxations | kg m⁻² s⁻¹ |
| L | latent heat of vaporisation L_v(T) (IAPWS) | J kg⁻¹ |

## Sources
- D. M. W. Frierson, *J. Atmos. Sci.* 64, 1959–1976 (2007), §2, eqs.
  1–9: the scheme, the "shallower" shallow-convection option (the control
  run's), τ = 2 h and RH_SBM = 0.7 (control). Read 2026-12-12 at
  math.nyu.edu/~gerber/pages/climod/files/frierson-JAS-convection_scheme_circulation_impact-2007.pdf.
  The extracted text lost most symbols, so the equations were
  reconstructed from the prose and checked against the code below.
- The reference Fortran `dargan_bettsmiller_mod.F90` (MITgcm `atm_phys`,
  Frierson's code as modified there), read 2026-12-12 at
  saramago.mit.edu/lxr/source/darwin3/pkg/atm_phys/dargan_bettsmiller_mod.F90:
  parcel from the lowest level, the RK2 pseudo-adiabat in ln p, CAPE and
  the zero-buoyancy level, the case logic, and q_ref from the parcel
  saturation (do_envsat = false).
- A. K. Betts, *Q. J. R. Meteorol. Soc.* 112, 677–691 (1986);
  A. K. Betts, M. J. Miller, *Q. J. R. Meteorol. Soc.* 112, 693–709
  (1986): the original relaxation scheme.
- Saturation (liquid, supercooled below 273.16 K) and L_v(T):
  `worldsim_thermo::humid_air`.

## Parameters
| Symbol | Meaning | Value | Unit | Uncertainty | Source |
| --- | --- | --- | --- | --- | --- |
| τ | relaxation time | 7200 | s | a closure parameter, not a measured constant | F07 control |
| RH | reference relative humidity | 0.7 | 1 | 0.7 (F07) vs 0.8 (code default) | F07 control |

## Differences from the reference code
- The LCL is solved exactly by bisection, not read from a 127-entry
  table.
- The pseudo-adiabat is integrated with RK4 in steps of 0.0025 in ln p
  (the step crossing 273.16 K, where the liquid saturation formula has a
  slope kink, in 20 sub-steps), not one RK2 step per layer. It uses L_v(T), not a constant L.
- Buoyancy uses T_v (F07: "virtual pseudoadiabat"). The code's default
  is do_virtual = false.
- The deep branch always shifts T_ref (F07 eq. 6). The code instead
  scales q when P_q > P_T, unless do_bm_shift is set.
- A parcel that stays buoyant up to the model top uses the top level as
  its last buoyant level. The code would index level 0 there.
- The enthalpy constraint uses c_p,m and L_v(T) per level, matching the
  model's energy.

## Validity range
Large-scale models with grid spacing much larger than convective cells:
a quasi-equilibrium closure. There are no convective momentum transport,
no downdrafts or mesoscale organisation, and no convective cloud water
(the condensate leaves as precipitation at once). Shallow convection
only redistributes heat and moisture.

## Conserved quantities
In every column, exactly: water. Precipitation equals −Σ ∂q/∂t Δp/g,
and shallow convection conserves column water. Moist enthalpy
Σ (c_p,m ∂T/∂t + L ∂q/∂t) Δp = 0 holds in both branches.

## Numerical method
Evaluated as a `ColumnForcing` at every RK4 stage. The precipitation of
a step is the RK4-stage-weighted mean, as for all column-physics
exchange.

## Verification
Tolerances set before the runs, except where noted.

| Test | Reference | Tolerance | Status |
| --- | --- | --- | --- |
| Pseudo-adiabat, 1000 hPa at 280/290/300 K to 850–200 hPa | MetPy 1.7.1 `moist_lapse` | 0.5 K pre-registered, **failed (0.526 K)**; 0.7 K set after the run | pass at 0.7 K |
| Pseudo-adiabat path independence | one leg vs two legs | 10⁻⁶ K | first failed (1.5 × 10⁻⁵ K with 0.005 steps: slope kink of the liquid saturation at 273.16 K); passes after sub-stepping the crossing step and 0.0025 steps |
| LCL, 300 K, q = 0.015, 1000 hPa | exact saturation; MetPy `lcl` (909.189 hPa, 291.978 K) | 10⁻¹⁰; 1 hPa, 0.3 K | pass (908.57 hPa, 291.89 K) |
| Deep convection, tropical sounding | Σ(c_p,m dT + L dq)Δp = 0; rain = −Σ dq Δp/g; no tendency above the top | 10⁻¹²; 10⁻¹³ | pass (CAPE 1354 J/kg, 72 mm/day initial rate) |
| Shallow convection, moist surface layer under a dry troposphere | rain 0; Σ dq Δp = 0; enthalpy | 10⁻¹⁵; 10⁻¹⁴; 10⁻¹² | pass (5 active levels) |
| Isothermal column | no convection | exact | pass |
| Global T21 L10 moist run with convection and condensation, 6 h | vapour + precipitation conserved | 10⁻⁷ | pass (2.2 × 10⁻⁸) |

The pseudo-adiabat bound: MetPy holds L constant (2.50084 × 10⁶ J/kg);
the engine uses L_v(T). An independent SciPy integration with MetPy's
saturation formula reproduces MetPy to 0.03 K with constant L. With
L = 2.50084 × 10⁶ − 2370 (T − 273.15) it moves by −0.65 K (300 K start)
and +0.27 K (280 K start) at 300 hPa, the size and sign of the engine's
differences. The bound was raised to 0.7 K after that run.

## Known limitations
- The simplest closure: one relaxation time and one humidity. It is not
  a mass-flux scheme (no plumes, entrainment or downdrafts). A mass-flux
  scheme (Zhang–McFarlane or Tiedtke) is a follow-up; ZM95's equations
  were not legible in the available copy.
- Convective condensate does not feed the cloud water of `clouds.md`,
  and convective rain does not evaporate below cloud base.
- The parcel uses liquid saturation and L_v at all temperatures (no
  ice-phase latent heat of fusion in the ascent).
- The parcel always starts at the lowest model level.
