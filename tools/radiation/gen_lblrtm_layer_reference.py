#!/usr/bin/env python3
"""Layer optical depths from AER's LBLRTM for crates/radiation/tests/ckdmip.rs.

Independent check of `lbl_longwave::optical_depths`: AER's own line-by-line
code, run on the same HITRAN2024 lines and the same MT_CKD 4.3 water vapour
continuum, for four layers of CKDMIP Evaluation-1 column 0 and eleven 10 cm-1
windows. Writes crates/radiation/data/ckdmip/lblrtm_layer_optical_depths.txt.

Setup (what was used for the vendored file):

  git clone https://github.com/AER-RC/LBLRTM  (v12.17, commit a85ac73)
  git clone https://github.com/AER-RC/LNFL    (commit e79c278, builds v3.2)
  git clone https://github.com/AER-RC/aer_rt_utils (submodule of both)
  Build: `make -f make_lblrtm linuxGNUdbl` in LBLRTM/build (needs
  libnetcdff-dev) and `make -f make_lnfl linuxGNUsgl` in lnfl/build (LNFL
  refuses double precision); gfortran >= 10 needs -fallow-argument-mismatch
  added to the FCFLAG of makefile.common.

  TAPE1 for LNFL: the vendored data/hitran/*.par.xz lines below 3400 cm-1,
  merged and sorted by wavenumber, without the isotopologues LNFL cannot
  index (CO2 '0', 'A', 'B'; H2O 7). LNFL TAPE5:

      $ HITRAN2024 LW lines for LBLRTM comparison
           0.000  3400.000
      11110110000000000000010000000000000000000000000    F160 NOCPL
      %%%%%

  LNFL skips 35 699 lines with vibrational-state formats LBLRTM does not
  handle (mostly weak N2O bands; listed in its `lines_vib_excep`); in the
  windows used here they change the mean optical depth by < 1e-6 relative.
  absco-ref_wv-mt-ckd.nc (MT_CKD 4.3) must be in the run directory.

Usage: gen_lblrtm_layer_reference.py LBLRTM_EXE RUN_DIR(with TAPE3) OUT
"""
import hashlib
import os
import struct
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "../../crates/radiation/data/ckdmip")
G0 = 9.80665  # m s-2, standard gravity (CODATA conventional value)
N_A = 6.02214076e23  # mol-1 (exact, SI 2019)
M_AIR = 0.028970  # kg mol-1, CKDMIP
COLUMN = 0
LAYERS = [3, 20, 35, 53]
WINDOWS = [100, 300, 500, 660, 820, 990, 1300, 1500, 2300, 2500, 3000]


def step_of(v1):
    """CKDMIP output spacing, cm-1."""
    return 0.0002 if v1 < 1300 else (0.001 if v1 < 1700 else 0.005)


def profile_layers():
    cols, cur = [], None
    for line in open(os.path.join(DATA, "evaluation1_profiles.txt")):
        f = line.split()
        if not f or f[0].startswith("#"):
            continue
        if f[0] == "column":
            cur = {"ph": [], "lay": []}
            cols.append(cur)
        elif f[0] == "half":
            cur["ph"].append(float(f[1]))
        else:
            cur["lay"].append([float(x) for x in f[1:]])
    c = cols[COLUMN]
    out = []
    for k in LAYERS:
        p, t, h2o, o3, co2, ch4, n2o, o2 = c["lay"][k][:8]
        dp = c["ph"][k + 1] - c["ph"][k]
        tot = dp / (G0 * M_AIR) * N_A * 1e-4  # molecules cm-2
        out.append(dict(k=k, p=p, t=t, tot=tot, h2o=h2o, co2=co2, o3=o3, n2o=n2o, ch4=ch4, o2=o2))
    return out


def tape5(l, v1, v2):
    # Record 1.2: HIRAC=1 (Voigt), LBLF4=1 (25 cm-1 bound at all pressures),
    # CNTNM=5 (all continua, no Rayleigh extinction), optical depth only.
    r12 = "".join("%5d" % x for x in [1, 1, 5, 0, 0, 0, 0, 0, 0, 0]) + "    0" + "%5d%5d%5d" % (0, 0, 0) + " %4d %4d" % (0, 0)
    # Record 1.3: no line rejection (DPTMIN tiny, DPTFAC 0).
    r13 = "".join("%10.3E" % x for x in [v1, v2, 4.0, 0.0, 0.04, 36.0, 1e-30, 0.0]) + "    0"
    w = {g: l[g] * l["tot"] for g in ["h2o", "co2", "o3", "n2o", "ch4", "o2"]}
    wk = [w["h2o"], w["co2"], w["o3"], w["n2o"], 0.0, w["ch4"], w["o2"]]
    wbroad = l["tot"] - sum(wk)
    r21 = " 1%3d%5d%10.2f" % (1, 7, 1.0)
    r211 = "%15.7E%10.4f%10.4f%3s%2d" % (l["p"] / 100.0, l["t"], 0.0, "", 0)
    r212 = "".join("%15.7E" % x for x in wk + [wbroad])
    return "\n".join(["$ worldsim layer check", r12, r13, r21, r211, r212, "%"]) + "\n"


def records(fn):
    b = open(fn, "rb").read()
    i, out = 0, []
    while i < len(b):
        n = struct.unpack("<i", b[i:i + 4])[0]
        out.append(b[i + 4:i + 4 + n])
        i += 8 + n
    return out


def run(exe, rundir, l, v1, v2):
    open(os.path.join(rundir, "TAPE5"), "w").write(tape5(l, v1, v2))
    for f in ["TAPE10", "TAPE12", "TAPE6"]:
        p = os.path.join(rundir, f)
        if os.path.exists(p):
            os.remove(p)
    subprocess.run([exe], cwd=rundir, capture_output=True, check=True)
    r = records(os.path.join(rundir, "TAPE10"))
    nu, tau, i = [], [], 1
    # Double-precision build: panel header (V1, V2, DV, NLIM), then NLIM reals.
    while i + 1 < len(r) and len(r[i]) == 32:
        p1, _, dv, n = struct.unpack("<3dq", r[i])
        if n <= 0:
            break
        nu.append(p1 + dv * np.arange(n))
        tau.append(np.frombuffer(r[i + 1], "<f8"))
        i += 2
    return np.concatenate(nu), np.concatenate(tau)


def main():
    exe, rundir, out = sys.argv[1:4]
    nc = open(os.path.join(rundir, "absco-ref_wv-mt-ckd.nc"), "rb").read()
    tape3 = open(os.path.join(rundir, "TAPE3"), "rb").read()
    layers = profile_layers()
    rows = []
    for v1 in WINDOWS:
        step = step_of(v1)
        n = int(round(10.0 / step))
        x = v1 + (np.arange(n) + 0.5) * step
        for l in layers:
            nu, tau = run(exe, rundir, l, float(v1), float(v1 + 10))
            t = np.interp(x, nu, tau)
            rows.append("window %d %g %d %.9e %.9e" % (v1, step, l["k"], t.mean(), np.exp(-t).mean()))
            print(rows[-1], flush=True)
    with open(out, "w") as f:
        f.write("# Layer optical depths from AER LBLRTM v12.17 (double precision, gfortran)\n")
        f.write("# on the vendored HITRAN2024 lines (TAPE3 by LNFL v3.2, sha256 %s)\n" % hashlib.sha256(tape3).hexdigest())
        f.write("# with MT_CKD 4.3 water vapour (absco-ref_wv-mt-ckd.nc sha256 %s)\n" % hashlib.sha256(nc).hexdigest())
        f.write("# and LBLRTM's CO2/O3/O2/N2 continua, no Rayleigh (ICNTNM=5). CKDMIP Evaluation-1\n")
        f.write("# column %d; N2 only as a broadener. Generated by tools/radiation/gen_lblrtm_layer_reference.py.\n" % COLUMN)
        f.write("# 'window v1[cm-1] step[cm-1] layer mean_tau mean_exp(-tau)': means over the n = 10/step\n")
        f.write("# points v1 + (j + 1/2) step (LBLRTM's grid interpolated linearly).\n")
        f.write("\n".join(rows) + "\n")


if __name__ == "__main__":
    main()
