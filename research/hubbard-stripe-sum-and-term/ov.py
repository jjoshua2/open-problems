import sys, time, numpy as np
from sym import Sym
S=Sym(sys.argv[1]); nc=128; t=time.time(); X=S.sample(nc,12,4,2,int(sys.argv[2])); x=X.reshape(-1,S.L); print('geo',S.d['geo'],S.d['anti'],'sampled',time.time()-t,flush=True)
l0,s0,_=S.psi(x,eloc=False); print('ncl',S.R.ncl,time.time()-t,flush=True)
for dy in range(S.g.ly):
    q,sg=S.apply(S.perm(0,dy),0,x); l,s,_=S.psi(q,eloc=False); v=sg*s*s0*np.exp(l-l0); print(dy,'%.4f +- %.4f  mean v2>.01: %.3f'%(v.mean(),v.reshape(4,nc).mean(0).std()/nc**.5,(v*v>.01).mean()),flush=True)
t=time.time(); f,h,e,l,s=S.R.feat(x[:32]); print('feat 32',time.time()-t); t=time.time(); S.st.evaluate(x[:64]); print('E0 64',time.time()-t)
