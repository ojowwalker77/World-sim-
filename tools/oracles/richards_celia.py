"""Independent reference for the Celia et al. (1990) infiltration problem.

Haverkamp et al. (1977) sand, parameters as in SimPEG's
`HaverkampParams().celia1990` (simpeg 0.23.0, flow/richards/empirical.py):
theta_r 0.075, theta_s 0.287, alpha 1.611e6 cm^beta, beta 3.96,
K_s 9.44e-3 cm/s, A 1.175e6 cm^gamma, gamma 4.74. Column 40 cm, initial
head -61.5 cm, head -20.7 cm at the top and -61.5 cm at the bottom,
t = 360 s (SimPEG examples/20-published/plot_richards_celia1990.py).

Method of lines on the head form C(h) dh/dt = div(K grad(h - d)) with
SciPy's stiff BDF integrator at tight tolerance: a different time
integrator and formulation from the engine's backward-Euler mixed form,
so agreement is a real check. Prints the head (cm) at depths 0.5, 1.5,
... 39.5 cm from a fine grid, by linear interpolation.

Usage: python3 tools/oracles/richards_celia.py [cells]
"""

import sys

import numpy as np
from scipy.integrate import solve_ivp

TR, TS, AL, BE = 0.075, 0.287, 1.611e6, 3.96
KS, A, GA = 9.44e-3, 1.175e6, 4.74
L, H0, HTOP, HBOT, T = 40.0, -61.5, -20.7, -61.5, 360.0


def theta_c(h):
    x = np.abs(h)
    xb = x**BE
    den = AL + xb
    return TR + AL * (TS - TR) / den, AL * (TS - TR) * BE * xb / (x * den * den)


def k(h):
    return KS * A / (A + np.abs(h) ** GA)


def main():
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 800
    dz = L / n
    d = (np.arange(n) + 0.5) * dz

    def rhs(_t, h):
        kc = k(h)
        q = np.empty(n + 1)  # downward flux at faces
        q[0] = 0.5 * (kc[0] + k(HTOP)) * (1.0 - (h[0] - HTOP) / (0.5 * dz))
        kf = 0.5 * (kc[:-1] + kc[1:])
        q[1:-1] = kf * (1.0 - (h[1:] - h[:-1]) / dz)
        q[-1] = 0.5 * (kc[-1] + k(HBOT)) * (1.0 - (HBOT - h[-1]) / (0.5 * dz))
        _, c = theta_c(h)
        return (q[:-1] - q[1:]) / dz / c

    sol = solve_ivp(rhs, (0.0, T), np.full(n, H0), method="BDF", rtol=1e-10, atol=1e-10)
    h = sol.y[:, -1]
    out = np.interp(np.arange(40) + 0.5, d, h)
    print(", ".join(f"{v:.6f}" for v in out))


if __name__ == "__main__":
    main()
