#!/usr/bin/env python3
"""Reference non-water continua from LBLRTM's own CONTNM (MT_CKD 4.3).

Oracle for worldsim_radiation::continua. Build tools/radiation/
contnm_driver.f90 against the MT_CKD 4.3 objects as described in
gen_lblrtm_continua.py, then, from a directory holding
absco-ref_wv-mt-ckd.nc:
    python3 tools/radiation/gen_continua_reference.py ./contnm_driver

Each absorber is run in its own process with only its continuum switched
on (the CO2 switch stays on with zero CO2 for the O2 run, so that O2INF2
inherits CO2's node grid; see the module documentation). Writes
crates/radiation/tests/data/continua_reference.txt: per case a header
"case SPECIES p_hPa T_K w_h2o w_co2 w_o3 w_o2 w_total dv" (amounts in
molecules cm-2, dv the output step in cm-1) and rows "nu_cm-1
optical_depth", every THIN-th output point (all of the fine windows'
every third).
"""

import os
import subprocess
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
OUT = os.path.join(ROOT, "crates", "radiation", "tests", "data", "continua_reference.txt")

# p (hPa), T (K), total (molecules cm-2), x_h2o, x_o3.
STATES = [
    (1013.0, 296.0, 2e23, 0.01, 5e-8),
    (1050.0, 310.0, 2e23, 0.04, 3e-8),
    (500.0, 250.0, 1e23, 0.001, 1e-7),
    (50.0, 215.0, 1e22, 5e-6, 5e-6),
]
X_CO2, X_O2 = 4.2e-4, 0.2095
THIN = 9
RUNS = {
    "co2": ([(1.0, 5000.0, 1.0), (5000.0, 10000.0, 1.0), (2380.0, 2440.0, 0.05)], (1, 0, 0, 0)),
    "n2": ([(1.0, 400.0, 0.1), (1990.0, 2910.0, 0.25), (4330.0, 4920.0, 0.25)], (0, 0, 0, 1)),
    "o2": ([(1330.0, 1860.0, 0.25), (7530.0, 8510.0, 0.25), (9100.0, 10000.0, 0.25),
            (12955.0, 13230.0, 0.1), (15130.0, 29880.0, 5.0), (36000.0, 41000.0, 1.0),
            (56700.0, 87000.0, 10.0)], (1, 0, 1, 0)),
    "o3": ([(8900.0, 24700.0, 5.0), (27300.0, 40795.0, 5.0), (40800.0, 54100.0, 5.0),
            (30000.0, 30100.0, 0.05)], (0, 1, 0, 0)),
}

exe = sys.argv[1]
out = [
    "# Non-water continua of MT_CKD 4.3 from LBLRTM's CONTNM (JRAD=1);",
    "# tools/radiation/gen_continua_reference.py. Optical depth of the path.",
]
for species, (grids, flags) in RUNS.items():
    lines, heads = [], []
    for (p, t, wtot, xh, xo3) in STATES:
        w = [xh * wtot, X_CO2 * wtot if species == "co2" else 0.0, xo3 * wtot, 0, 0, 0, X_O2 * wtot]
        wbroad = wtot - sum(w)
        for (v1, v2, dv) in grids:
            lines.append(" ".join(repr(float(x)) for x in [p, t, *w, wbroad, *flags, v1, v2, dv]))
            heads.append((f"case {species} {p!r} {t!r} {w[0]!r} {w[1]!r} {w[2]!r} {w[6]!r} {wtot!r} {dv!r}", dv))
    res = subprocess.run([exe], input="\n".join(lines) + "\n", capture_output=True, text=True, check=True)
    k = 0
    for line in res.stdout.splitlines():
        f = line.split()
        if f[0] == "#":
            out.append(heads[k][0])
            thin = 3 if heads[k][1] < 0.5 else THIN
            k += 1
            row = 0
            continue
        row += 1
        if (row - 1) % thin:
            continue
        nu, tau = float(f[0]), float(f[1])
        out.append(f"{nu:.4f} {tau:.12e}")
with open(OUT, "w") as fh:
    fh.write("\n".join(out) + "\n")
print(f"wrote {OUT}: {len(out)} lines")
