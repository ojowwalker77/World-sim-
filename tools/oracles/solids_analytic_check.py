"""Symbolic checks of the closed-form elasticity solutions used as references
in crates/solids/src/analytic.rs (SymPy). Each block verifies Hooke's law,
equilibrium and boundary conditions; every printed residual must be 0.

Run: python3 -m pip install sympy && python3 tools/oracles/solids_analytic_check.py
"""
from sympy import *
x,y,r,th,E,nu,P,L,D,S,a,b,G,al,Ta = symbols('x y r theta E nu P L D S a b G alpha T_a', real=True)
# Timoshenko cantilever, plane stress
I=D**3/12
ux = -P*y/(6*E*I)*((6*L-3*x)*x + (2+nu)*(y**2-D**2/4))
uy = P/(6*E*I)*(3*nu*y**2*(L-x) + (4+5*nu)*D**2*x/4 + (3*L-x)*x**2)
sxx = -P*(L-x)*y/I; syy=0; txy = P/(2*I)*(D**2/4-y**2)
Gs = E/(2*(1+nu))
print('cant exx', simplify(diff(ux,x) - (sxx-nu*syy)/E))
print('cant eyy', simplify(diff(uy,y) - (syy-nu*sxx)/E))
print('cant gxy', simplify(diff(ux,y)+diff(uy,x) - txy/Gs))
print('cant eq', simplify(diff(sxx,x)+diff(txy,y)), simplify(diff(txy,x)+diff(syy,y)))
print('tip shear resultant', simplify(integrate(txy,(y,-D/2,D/2))))
print('u at x=0', simplify(ux.subs(x,0)), simplify(uy.subs(x,0)))
# Kirsch, plane strain/stress with kappa
k=symbols('kappa')
srr = S/2*(1-a**2/r**2) + S/2*(1-4*a**2/r**2+3*a**4/r**4)*cos(2*th)
stt = S/2*(1+a**2/r**2) - S/2*(1+3*a**4/r**4)*cos(2*th)
srt = -S/2*(1+2*a**2/r**2-3*a**4/r**4)*sin(2*th)
ur = S/(8*G*r)*((k-1)*r**2 + 2*a**2 + (2*r**2 + 2*(k+1)*a**2 - 2*a**4/r**2)*cos(2*th))
ut = -S/(8*G*r)*(2*r**2 + 2*(k-1)*a**2 + 2*a**4/r**2)*sin(2*th)
err = diff(ur,r); ett = ur/r + diff(ut,th)/r; ert = diff(ur,th)/r + diff(ut,r) - ut/r
# plane strain: kappa=3-4nu, eps = ((1+nu)/E)[ (1-nu) s - nu s_other ], with E=2G(1+nu)
Ep = 2*G*(1+nu)
ps = {k: 3-4*nu}
print('kirsch err', simplify((err - (1+nu)/Ep*((1-nu)*srr - nu*stt)).subs(ps)))
print('kirsch ett', simplify((ett - (1+nu)/Ep*((1-nu)*stt - nu*srr)).subs(ps)))
print('kirsch ert', simplify(ert - srt/G))
pss = {k: (3-nu)/(1+nu)}
print('kirsch plane stress err', simplify((err - (srr - nu*stt)/Ep).subs(pss)))
print('kirsch ps ett', simplify((ett - (stt - nu*srr)/Ep).subs(pss)))
print('eq r', simplify(diff(srr,r)+diff(srt,th)/r+(srr-stt)/r))
print('hole free', simplify(srr.subs(r,a)), simplify(srt.subs(r,a)))
# thermal cylinder plane strain eps_z=0, T = Ta ln(b/r)/ln(b/a)
T = Ta*log(b/r)/log(b/a)
lam = E*nu/((1+nu)*(1-2*nu)); mu=E/(2*(1+nu)); K=E/(3*(1-2*nu))
C1,C2 = symbols('C1 C2')
Iint = integrate(T*r,(r,a,r))
u = (1+nu)/(1-nu)*al*Iint/r + C1*r + C2/r
er_ = diff(u,r); et_ = u/r
sr = lam*(er_+et_) + 2*mu*er_ - 3*K*al*T
st = lam*(er_+et_) + 2*mu*et_ - 3*K*al*T
print('eq thermal', simplify(diff(sr,r)+(sr-st)/r))
sol = solve([sr.subs(r,a), sr.subs(r,b)],[C1,C2])
srs = simplify(sr.subs(sol)); sts=simplify(st.subs(sol))
# compare to Timoshenko-Goodier form
pre = al*E*Ta/(2*(1-nu)*log(b/a))
tg_r = pre*(-log(b/r) - a**2/(b**2-a**2)*(1-b**2/r**2)*log(b/a))
tg_t = pre*(1-log(b/r) - a**2/(b**2-a**2)*(1+b**2/r**2)*log(b/a))
vals={a:1,b:2.5,E:70,nu:0.27,al:1e-5,Ta:100}
for rv in [1,1.3,1.9,2.5]:
  print('TG', rv, N((srs-tg_r).subs(vals).subs(r,rv)), N((sts-tg_t).subs(vals).subs(r,rv)), N(tg_t.subs(vals).subs(r,rv)))
