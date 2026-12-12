"""Oracle values for crates/render/tests/optics.rs.

pip install iapws==1.5.5; python3 tools/oracles/render_optics.py
Prints IAPWS-95 densities of liquid water at 1 atm and the IAPWS R9-97
refractive index at 400, 589.3 and 700 nm.
"""

from iapws import IAPWS95
from iapws._iapws import _Refractive

for T in (283.15, 293.15, 298.15):
    w = IAPWS95(T=T, P=0.101325)
    print(T, repr(w.rho), [round(_Refractive(w.rho, T, l), 10) for l in (0.4, 0.5893, 0.7)])
