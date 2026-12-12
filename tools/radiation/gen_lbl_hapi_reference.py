#!/usr/bin/env python3
"""HAPI oracle for the worldsim-radiation line-by-line code.

Writes a small synthetic HITRAN .par file (line parameters of realistic
magnitude for H2O, CO2, O3 and CH4 isotopologues; not real transitions) to
crates/radiation/tests/data/synthetic_lines.par, then computes Voigt
absorption cross sections for it with HAPI 1.3.0.0 (hitran-api, MIT;
Kochanov et al., JQSRT 177, 15 (2016)) and writes them to
crates/radiation/tests/data/lbl_hapi_reference.txt.

HAPI is used only as an independent oracle of the algorithm. Two of its
built-in constants predate CODATA 2018: the second radiation constant in
EnvironmentDependency_Intensity (1.4388028 cm K, 1.8e-5 above CODATA
1.438776877) and the Boltzmann/speed-of-light/molecular-mass constants in
the Doppler width. This script swaps both for CODATA 2022 values so the
comparison tests the algorithm, not the constants.

Usage (repository root, hitran-api 1.3.0.0 and numpy installed):
    python3 tools/radiation/gen_lbl_hapi_reference.py
"""

import json
import os
import tempfile

import numpy as np
import hapi

assert hapi.HAPI_VERSION == "1.3.0.0"
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
DATA = os.path.join(ROOT, "crates", "radiation", "tests", "data")

# CODATA 2022 (exact SI defining constants).
H = 6.62607015e-34
C = 299792458.0
K = 1.380649e-23
NA = 6.02214076e23
C2_CM = H * C / K * 100.0  # cm K


def intensity_codata(sw, t, tref, qt, qref, elower, nu):
    ch = np.exp(-C2_CM * elower / t) * (1 - np.exp(-C2_CM * nu / t))
    zn = np.exp(-C2_CM * elower / tref) * (1 - np.exp(-C2_CM * nu / tref))
    return sw * qref / qt * ch / zn


def gamma_d_codata(dummy, TRANS, CALC_INFO=None):
    trans = TRANS
    m = hapi_module.molecularMass(trans["molec_id"], trans["local_iso_id"]) * 1e-3 / NA  # kg
    return np.sqrt(2 * K * trans["T"] * np.log(2) / m) / C * trans["nu"]


# `import hapi` re-exports hapi.hapi; patch the module the functions live in.
import hapi.hapi as hapi_module

hapi_module.EnvironmentDependency_Intensity = intensity_codata
hapi_module.calculate_parameter_GammaD = gamma_d_codata
# (Both are looked up by global name at call time, so rebinding suffices.)


def fmt_f(x, w, d):
    s = f"{x:{w + 1}.{d}f}" if abs(x) < 1 else f"{x:{w}.{d}f}"
    s = s.replace("0.", ".", 1) if abs(x) < 1 else s
    assert len(s.strip()) <= w, (x, s)
    return s.rjust(w)


# (M, I, nu cm-1, S, A, gamma_air, gamma_self, E'', n_air, delta_air)
LINES = [
    (1, 1, 1000.005, 3.2e-22, 1.0e-1, 0.0950, 0.450, 200.0, 0.75, -0.0100),
    (1, 1, 1003.215, 1.1e-20, 2.0, 0.0820, 0.390, 1500.0, 0.70, -0.0080),
    (1, 2, 1001.505, 4.0e-23, 0.5, 0.0900, 0.420, 400.0, 0.72, -0.0050),
    (2, 1, 1002.105, 2.7e-21, 0.8, 0.0720, 0.095, 50.0, 0.74, -0.0020),
    (2, 2, 999.855, 1.3e-22, 0.6, 0.0710, 0.093, 900.0, 0.73, -0.0030),
    (3, 1, 1004.035, 5.5e-21, 1.5, 0.0750, 0.100, 300.0, 0.76, -0.0010),
    (6, 1, 998.395, 8.0e-21, 3.0, 0.0600, 0.080, 104.0, 0.70, -0.0040),
]


def record(m, i, nu, s, a, ga, gs, e, n, d):
    r = f"{m:2d}{i:1d}{nu:12.6f}{s:10.3E}{a:10.3E}"
    r += fmt_f(ga, 5, 4) + fmt_f(gs, 5, 3) + f"{e:10.4f}" + fmt_f(n, 4, 2) + fmt_f(d, 8, 6)
    r += " " * 60 + "000000" + " " * 12 + " " + f"{1.0:7.1f}{1.0:7.1f}"
    assert len(r) == 160, len(r)
    return r


par = "\n".join(record(*l) for l in LINES) + "\n"
with open(os.path.join(DATA, "synthetic_lines.par"), "w") as f:
    f.write(par)

tmp = tempfile.mkdtemp()
with open(os.path.join(tmp, "synth.data"), "w") as f:
    f.write(par)
header = json.loads(json.dumps(hapi.HITRAN_DEFAULT_HEADER))
header["table_name"] = "synth"
header["number_of_rows"] = len(LINES)
with open(os.path.join(tmp, "synth.header"), "w") as f:
    json.dump(header, f)
hapi.db_begin(tmp)

grid = np.round(np.arange(970.0, 1035.0, 0.02), 10)
CASES = [
    # (T K, p atm, self fraction, molecules)
    (296.0, 1.0, 0.0),
    (220.0, 0.1, 0.0),
    (260.0, 0.5, 0.02),
    (300.0, 1e-3, 0.0),
]
out = ["# T_K p_atm x_self then grid_cm-1 sigma_cm2 rows; HAPI " + hapi.HAPI_VERSION + " with CODATA constants"]
comps = [(m, i) for (m, i, *_) in LINES]
comps = sorted(set(comps))
for t, p, x in CASES:
    dil = {"air": 1.0 - x, "self": x} if x > 0 else {"air": 1.0}
    nu, xs = hapi.absorptionCoefficient_Voigt(
        Components=comps, SourceTables="synth", WavenumberGrid=grid,
        Environment={"T": t, "p": p}, Diluent=dil, WavenumberWing=25.0,
        WavenumberWingHW=0.0, HITRAN_units=True)
    out.append(f"case {t!r} {p!r} {x!r} {len(nu)}")
    out.extend(f"{a:.2f} {b:.12e}" for a, b in zip(nu, xs))
with open(os.path.join(DATA, "lbl_hapi_reference.txt"), "w") as f:
    f.write("\n".join(out) + "\n")
print("done")
