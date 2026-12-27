"""W, the local energy and the sampled energy of the second-order state against all configurations of a 4 x 4 Shastry-Sutherland cell with a random f"""
import numpy as np, itertools, pair, cells, second, time
# exact check, 4x4 SS, random f: W, and local energy, against brute force
L,M,b,J=cells.cell('sq-4x4-0.55'); N=16; r=np.random.default_rng(0); c=pair.Cell(N,b,J,r.standard_normal((N,N)))
ups=list(itertools.combinations(range(N),8)); ix={u:k for k,u in enumerate(ups)}; X=-np.ones((len(ups),N),int)
for k,u in enumerate(ups): X[k,list(u)]=1
from math import prod
# fermion-ordered amplitude via probe (log, sign relative: order of up slots) -> use det directly with site-order sign
psi=np.array([np.linalg.det(c.f[np.ix_(np.nonzero(x>0)[0],np.nonzero(x<0)[0])])*(-1)**sum(np.nonzero(x>0)[0]) for x in X])
H=lambda p: sum(j*np.where(X[:,a]==X[:,d],p/4,-p/4+.5*np.array([0 if X[k,a]==X[k,d] else p[ix[tuple(sorted(set(u)^{a,d}))]] for k,u in enumerate(ups)])) for (a,d),j in zip(b,J))
h=H(psi); E=h/psi; W=H(h)/psi-E*E
S=r.integers(0,len(ups),200); T=second.table2(c,second.near(c,-1),X[S]); print('E',abs(T[:,-1,0]/E[S]-1).max(),'W',np.median(abs(T[:,-1,2]/W[S]-1)),abs(T[:,-1,2]/W[S]-1).max())
tw=[.2,-6.,float(np.median(T[:,-1,1]))*1.5,.02,1.,.1,0.,5.]; e,_=second.energy(c,T,X[S],tw)
R=np.array([0.]*len(ups)); 
al=second.table2(c,second.near(c,-1),X)[:,-1]; l,g=second.logF(al,*tw); P=psi*np.exp(l)*g; EP=H(P)/P; print('Psi',np.median(abs(e/EP[S]-1)),abs(e/EP[S]-1).max())
ex=(P@H(P))/(P@P); x,o,a,xs=second.run2(c,second.near(c,-1),c.start(64,1),tw,1,100,600,2); print('exact',ex,'sampled',pair.mean_se(o[...,4]),a.mean())
