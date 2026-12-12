#!/usr/bin/env python3
"""Reference water-vapour continuum from AER's own MT_CKD 4.3 Fortran.

Oracle for worldsim_radiation::continuum. Build MT_CKD 4.3 (github.com/
AER-RC/MT_CKD, commit 679f0a4, with its LBLRTM submodule at a85ac73 and
aer_rt_utils at 13f3a75) in double precision with gfortran
(build/make_cntnm linuxGNUdbl), then link tools/radiation/mt_ckd_driver.f90,
which calls the library routine mt_ckd_h2o_absco, against its objects:

    O=MT_CKD/build/cntnm_v4.3_linux_gnu_dbl.obj
    gfortran -fdefault-integer-8 -fdefault-real-8 -fdefault-double-8 \
      -std=legacy -I MT_CKD/build tools/radiation/mt_ckd_driver.f90 \
      $O/mt_ckd_h2o_module.o $O/read_module.o $O/phys_consts.o \
      $O/lblparams.o $O/planet_earth.o -lnetcdff -lnetcdf -o mt_ckd_driver

Run from a directory holding absco-ref_wv-mt-ckd.nc:
    python3 tools/radiation/gen_mt_ckd_reference.py ./mt_ckd_driver

Writes crates/radiation/tests/data/mt_ckd_reference.txt: per case a header
"case p_hPa T_K vmr_h2o" and rows "nu_cm-1 self_cm2 foreign_cm2" (the
cross sections per water molecule including the radiation term).
"""

import os
import subprocess
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
OUT = os.path.join(ROOT, "crates", "radiation", "tests", "data", "mt_ckd_reference.txt")
CASES = [
    (1013.0, 296.0, 0.01),
    (1013.0, 305.0, 0.04),
    (850.0, 280.0, 0.012),
    (500.0, 250.0, 0.002),
    (200.0, 220.0, 5e-5),
    (10.0, 200.0, 5e-6),
]
# (v1, v2, dv): a coarse sweep of the whole range and a fine window.
GRIDS = [(5.0, 19975.0, 37.0), (1000.0, 1100.0, 0.25)]

exe = sys.argv[1]
stdin = "".join(
    f"{p} {t} {x} {v1} {v2} {dv}\n" for (p, t, x) in CASES for (v1, v2, dv) in GRIDS
)
res = subprocess.run([exe], input=stdin, capture_output=True, text=True, check=True)
out = [
    "# MT_CKD 4.3 water vapour continuum from AER's Fortran (mt_ckd_h2o_absco,",
    "# radflag true, standard foreign); tools/radiation/gen_mt_ckd_reference.py.",
    "# Cross sections per water molecule, cm2, including the radiation term.",
]
k = 0
for line in res.stdout.splitlines():
    f = line.split()
    if f[0] == "#":
        p, t, x = CASES[k // len(GRIDS)]
        out.append(f"case {p!r} {t!r} {x!r}")
        k += 1
        continue
    nu, s, fo = (float(v) for v in f)
    if s == 0.0 and fo == 0.0:
        continue  # outside the interpolation range of this call
    out.append(f"{nu:.6f} {s:.12e} {fo:.12e}")
with open(OUT, "w") as fh:
    fh.write("\n".join(out) + "\n")
print(f"wrote {OUT}: {len(out)} lines")
