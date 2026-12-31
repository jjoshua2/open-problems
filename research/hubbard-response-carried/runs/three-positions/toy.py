import numpy as np, subprocess
g=np.random.default_rng(1); n=48; x=np.arange(n); psi=np.exp(-((x-20)/4.)**2)*np.cos(x*.9)+0.02*g.normal(size=n); H=np.zeros((n,n))
for d,v in ((0,.3),(1,-1.),(2,.35),(3,-.2)):
    for s in (d,-d): H[x,(x+s)%n]+=v/2
cp=lambda b: np.roll(psi,-b)        # psi_b(x) = psi(x+b)
sh=[0,1,-1,2,-2]; A=np.empty((1280,128,5,2)); X=g.choice(n,size=(1280,128),p=psi**2/(psi**2).sum())
for k,b in enumerate(sh): f=cp(b); A[...,k,0]=f[X]/psi[X]; A[...,k,1]=(H@f/f)[X]
np.savez('/tmp/toy.npz',A=A); E=lambda f:f@H@f/(f@f); print('parent',E(psi))
for w in ([1,1],[1,2**.5,1],[1,1,1],[1,2,1]): f=sum(q*cp(b) for b,q in enumerate(w)); print(w,'exact gain',E(f)-E(psi))
