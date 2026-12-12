#!/usr/bin/env python3
"""Reference values of the Faddeeva function w(z) = exp(-z^2) erfc(-iz)
computed with mpmath at 40 significant digits, for the worldsim-radiation
line-shape tests. Writes crates/radiation/tests/data/faddeeva_mpmath.txt
with lines "x y Re(w) Im(w)".

Usage (from the repository root, with mpmath installed):
    python3 tools/radiation/gen_faddeeva_reference.py
"""

import os
import mpmath as mp

mp.mp.dps = 40
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
OUT = os.path.join(ROOT, "crates", "radiation", "tests", "data", "faddeeva_mpmath.txt")

xs = [0.0] + [s * 10 ** (e / 4) for e in range(-24, 17) for s in (1, -1)]
ys = [0.0] + [10 ** (e / 2) for e in range(-16, 7)]
rows = []
for x in xs:
    for y in ys:
        z = mp.mpc(x, y)
        w = mp.exp(-z * z) * mp.erfc(-1j * z)
        rows.append(f"{x!r} {y!r} {mp.nstr(w.real, 20)} {mp.nstr(w.imag, 20)}")
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with open(OUT, "w") as f:
    f.write("# x y Re(w) Im(w); mpmath " + mp.__version__ + " at 40 digits\n")
    f.write("\n".join(rows) + "\n")
print(len(rows), "rows ->", OUT)
