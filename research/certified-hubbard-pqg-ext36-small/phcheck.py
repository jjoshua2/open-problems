"""Independent PH covariance check on explicit spin-balanced Slater mixtures.
Tests signs and momentum indexing without using solver or certificate data.
"""
import numpy as np
from exact_finite import orig
from phsym import rows

def check(L):
 lat=orig.Lattice(L);lat.orbits();V=lat.V;a=np.arange(V);Q=int(lat.f(L//2,L//2));partner=lat.sub[Q,a]
 rng=np.random.default_rng(88+L);C=np.linalg.qr(rng.normal(size=(V,V//2)))[0];P=C@C.T
 n=np.zeros(V);W=np.zeros((V,V,V))
 # spin-up/down same orbitals, hence invariant under spin flips; PH partner projector follows exact CAR.
 for g in lat.ops:
  T=P[g[:,None],g[None,:]];H=np.eye(V)-T[partner[:,None],partner[None,:]].T
  for u in (T,H):
   n+=np.diag(u)/16
   for K in a:
    b=lat.sub[K,a]
    W[K]+=u*u[b[:,None],b[None,:]]/16
 wsum=np.bincount(lat.idx.ravel(),W.ravel(),lat.m);wcnt=np.bincount(lat.idx.ravel(),minlength=lat.m);v=wsum/wcnt
 nn=np.bincount(lat.nidx,n,lat.nn)/np.bincount(lat.nidx,minlength=lat.nn)
 # ensure orbit averaging reproduces actual moment values
 assert np.max(abs(v[lat.idx]-W))<1e-12
 z=np.r_[v,nn];ph=rows(lat);res=max(abs(x@z-rhs) for x,rhs in ph)
 assert res<1e-12
 print('L',L,'all',len(ph),'PH rows hold on explicit closed-shell Slater/PH mixture; max residual',res)
for L in (4,6,8):check(L)
