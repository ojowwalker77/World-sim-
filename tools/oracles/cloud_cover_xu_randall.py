# Independent transcription of the UFS sgscloud_radpre.F90 Xu-Randall branch
# (non-convective), used as oracle for points where its clamps are inactive.
import math
def ufs(rh, l, qsat):
    rh = max(0.0, min(1.0, rh))
    onemrh = max(1e-10, 1.0 - rh)
    tem1 = min(max((onemrh*qsat)**0.49, 1e-4), 1.0)
    tem1 = 100.0/tem1
    value = max(min(tem1*l, 50.0), 0.0)   # clwt threshold omitted (not in XR96)
    return max(math.sqrt(math.sqrt(rh))*(1.0-math.exp(-value)), 0.0)
pts = [(0.9,1e-4,0.01),(0.5,1e-5,0.02),(0.99,1e-5,0.004),(0.7,5e-4,0.015),
       (0.95,2e-6,3e-4),(0.3,1e-6,0.01),(0.999,1e-4,0.02),(0.8,1e-3,1e-3)]
for r,l,q in pts:
    print(f"    ({r!r}, {l!r}, {q!r}, {ufs(r,l,q)!r}),")
