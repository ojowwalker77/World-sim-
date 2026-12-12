# 1-D monotone PPM (Colella & Woodward 1984) advection of the Williamson
# cosine bell: reference error for tests/tracer_transport.rs.
import numpy as np
N=128; x=(np.arange(N)+0.0)*2*np.pi/N
def bell(x0):
    r=np.abs(((x-x0+np.pi)%(2*np.pi))-np.pi); rb=1/3
    return np.where(r<rb,0.5*(1+np.cos(np.pi*r/rb)),0)
def ppm(f):
    e=np.concatenate([f[-2:],f,f[:2]])
    dm=np.zeros_like(e)
    for c in range(1,len(e)-1):
        l,m,r=e[c-1],e[c],e[c+1]
        if (r-m)*(m-l)>0:
            d=0.5*(r-l); dm[c]=np.sign(d)*min(abs(d),2*abs(m-l),2*abs(r-m))
    edge=lambda c:0.5*(e[c]+e[c+1])-(dm[c+1]-dm[c])/6
    L=[];R=[];Q=[]
    for i in range(N):
        c=i+2;a=e[c];l=edge(c-1);r=edge(c)
        if (r-a)*(a-l)<=0: l=r=a
        else:
            da=r-l;xx=da*(a-0.5*(l+r))
            if xx>da*da/6: l=3*a-2*r
            elif -da*da/6>xx: r=3*a-2*l
        L.append(l);R.append(r);Q.append(6*(a-0.5*(l+r)))
    return np.array(L),np.array(R),np.array(Q)
C=0.2222; f=bell(np.pi)
steps=int(round(N/C)); 
for s in range(steps):
    L,R,Q=ppm(f); y=C
    fl=y*(R-0.5*y*((R-L)-(1-2*y/3)*Q))
    f=f-(fl-np.roll(fl,1))
ex=bell(np.pi+steps*C*2*np.pi/N)
print(steps, np.sqrt(np.sum((f-ex)**2)/np.sum(ex**2)), f.max())
