# python3 reflog.py CELL COEF OUT.npz : 32 configurations with log psi from code other than state.py: magnitude from the C++ kernels, sign from a plain numpy version
import sys,os; sys.path.insert(0,'/home/user/dense'); pass
import numpy as np,dense,eg
cell,cf,out=sys.argv[1:4]; g=dense.gas(cell); s=dict(np.load(cf)); X=dense.warm(g,s,32,77,.15,8); dense.use(g,s); m=g.measure(X); l=g.energy(m,s['c'])[1]
P=dict(np.load(f'/home/user/inst/final-{cell}.npz')); n,nu,L,rs=g.n,g.n//2,g.L,g.rs
W=np.array([.65,1,1.6,2.5,4,6.5])*4*np.pi**2*n/26; M=sorted([(a*a+b*b,a,b) for a in range(-9,10) for b in range(-9,10)]); low=sorted({e for e,_,_ in M})[1:9]; shells=[(np.array([a,b]),low.index(e),e**.5) for e,a,b in M if 0<e<=low[-1]]; GG=np.array([q[0] for q in shells]); SH=np.array([q[1] for q in shells]); NG=np.array([q[2] for q in shells])
occ=[2*np.pi/L*np.array([a,b]) for _,a,b in M[:nu]]
def sign(x):
    r=x.reshape(n,2); y=r.copy(); up=np.arange(n)<nu
    for i in range(n):
        V=np.zeros((12,2))
        for j in range(n):
            if i==j: continue
            t=int(up[i]!=up[j]); d=r[i]-r[j]; d=d-L*np.round(d/L); z=np.hypot(*d)/(L/2)
            if z<1: y[i]+=(z-1)**3*sum(c*z**k for k,c in enumerate(P['eta'][t]))*d
            y[i]+=rs*(P['wave'][t,SH]/NG*np.sin(2*np.pi/L*(GG@d)))@GG
            f=d/L
            F=f[:,None]+np.array([-1,0,1]); ga=np.exp(-W[:,None,None]*F**2); ex=ga.sum(2); fx=(F*ga).sum(2); V[t::2]+=L/rs*np.column_stack([fx[:,0]*ex[:,1],fx[:,1]*ex[:,0]])
        y[i]+=rs*P['bound']@(V/np.sqrt(1+(V*V).sum(1,keepdims=True)/4))
    q=1.; ld=0.
    for h in (y[:nu],y[nu:]):   # real orbitals: 1, cos and sin of each +-k pair, in the order of state.py
        H=[k for k in occ if k[0]>1e-9 or (abs(k[0])<1e-9 and k[1]>1e-9)]; A=np.column_stack([np.ones(nu)]+[np.cos(h@k) for k in H]+[np.sin(h@k) for k in H]); sg,a=np.linalg.slogdet(A); q*=sg
    return q
sg=np.array([sign(x) for x in X]); np.savez(out,x=X,logpsi=l+1j*np.pi*(sg<0)); print(cell,'negative',(sg<0).sum(),'of',len(sg))
