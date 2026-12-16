# SPDX-License-Identifier: Apache-2.0
"""Short-distance radial closure and reciprocal triplet alternatives."""
from shell_law import *
from state_capped import _g_shells
from scipy.special import j1,gamma
from functools import lru_cache

def local(k,delta):
    n,r,_,L=box(k)
    q=sr.wave(n)
    t=tau50*(r/50)**1.5
    p=1+r/20
    a=r/(4*np.sqrt(t))
    h=np.array([len(v) for v in _g_shells(1.,8)])
    z,w=sr.leggauss(120)
    def integral(lo,hi,m):
        x=(z+1)*(hi-lo)/2+lo
        def d(b):return (2*b/np.sqrt(np.pi)*np.exp(-(b*x)**2)-erf(b*x)/x)/x
        W=p*t/r*(d(a)-d(a/np.sqrt(p)))
        B=-(h*q*delta)@j1(q[:,None]*x)
        G=1 if not m else -np.expm1(-(x*np.sqrt(gamma(1+2/m)))**m)
        return -2*1e6/r**2*(hi-lo)/2*w@(x*W*B*G)
    return {str(i):integral(int(i==0),min(4,L/(2*r)),i) for i in (0,2,4,6,8,12)}

def triplet(k,delta):
    n,r,up,L=box(k)
    t=tau50*(r/50)**1.5
    mult=1+r/20
    z=2*np.pi*r/L
    g=np.vstack(_g_shells(2*np.pi,8))
    u=np.repeat(n*delta,[len(j) for j in _g_shells(1.,8)])
    def S(v):
        q=z*np.linalg.norm(v,axis=-1)
        def ideal(count):
            if count==0:return 0.
            a=sr._closed_shell(count,2*np.pi)
            b=np.vstack([a,-a,[[0.,0.]]])
            e,m=np.unique((b[None]-b[:,None]).reshape(-1,2),axis=0,return_counts=True)
            occ=np.zeros((65,65))
            occ[tuple(e.astype(int).T)]=m
            return occ[tuple(np.moveaxis(v.astype(int)%65,-1,0))]
        s=1-(ideal(up)+ideal(n-up))/n
        return s/np.sqrt(1+8*r/np.maximum(q,1e-10)**3*s**2)
    j=int(np.ceil(9/(2*np.sqrt(t)/r*z)))
    h=np.array([(a,b) for a in range(-j,j+1) for b in range(-j,j+1) if a or b])
    q=z*np.linalg.norm(h,axis=1)
    a=2*np.sqrt(t)*q/r
    W=-2*mult*t/(r*q)*(erfc(a*np.sqrt(mult))-erfc(a))
    H=-2*mult*t/(r*q)*erfc(a)*np.exp(-q*q/4)
    # Finite sum using inversion symmetry. Equal-mode contribution uses rho(0)=N.
    G=(g@h.T)*(z/r)**2
    cov=S(g)[:,None]*S(h)[None]*S(g[:,None]-h[None])/n
    cov+=(g[:,None]==h).all(-1)*S(g)[:,None]
    return -1e6/n*(u@(G*cov))@np.column_stack([W,H/3])

if __name__=='__main__':
    for name in ['29','37','blind','29s','29x','37s','37x','42','37pol']:
        k=cases[name][1]
        b=norm_change(name)*(-1 if name=='blind' else 1)
        print(name,np.array(list(local(k,b).values())).round(2),triplet(k,b).round(2))
