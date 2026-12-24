"""does the two-stage sampler stick near zeros of psi0? both variants from the same warm chains, small cell: floor.py state sweeps"""
import sys,time,ctypes,numpy as np,pbf,fast,hubbf as H
st,d=pbf.load(sys.argv[1]); n=int(sys.argv[2]); R=fast.Resp(st,(.4,),1); L=st.geo.L; c,c0=d['coef'],float(d['c0']); nc=128; x=d['x'][np.arange(nc)%len(d['x'])].copy(); r=H.seeds(nc,9)
import loc
def lps(X): f,_,_,l0=loc.Resp.feat(R,X,h=False); return l0,c0+f.astype(float)@c
R.run(c,c0,x,r,burn=20,eloc=False); l0,P=lps(x); fl=np.median(l0)-1; print('median log psi0',np.median(l0),'spread',l0.std())
for nm,a in (('old',-1e300),('floor',fl),('old',-1e300),('floor',fl)):
    fast.lib.setfloor(ctypes.c_double(a)); R.run(c,c0,x,r,burn=20,eloc=False); t=time.time(); oc,e,l,i=R.run32(c,c0,x,r,ns=n,thin=1); m=e.mean(0)/L; X=oc.reshape(-1,L); q=np.random.default_rng(0).choice(len(X),2000,False); l0,P=lps(X[q]); print(f"{nm:6s} E {m.mean():.6f} +- {m.std(ddof=1)/nc**.5:.6f} tau {m.var(ddof=1)*n/(e.var()/L**2):.2f} acc {i[0]:.3f} {time.time()-t:.0f}s share with |factor|>4, >10: {(abs(P)>4).mean():.4f} {(abs(P)>10).mean():.4f}",flush=True)
