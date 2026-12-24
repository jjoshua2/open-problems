import numpy as np, heg, time, sys
n=int(sys.argv[1]); rs=float(sys.argv[2]); g=heg.Gas(n,rs); r=np.random.default_rng(1); z=np.load('/home/claude/w/p66_10.npz'); th=g.carry(z,66,10.)
print('nf',g.nf,'free',len(th),'ew',)
th[g.lab=='T']=r.normal(size=36)*1e-1/ g.Lc**2; th[g.lab=='ps']=.01*r.normal(size=g.ns); th[g.lab=='bc']=.02*g.rs*r.normal(size=g.ns)*g.L**1/g.n*.5; th[g.lab=='bs']=.02*g.rs*r.normal(size=g.ns)*g.L/g.n*.5; g.set(th)
X=g.start(4,3); x=X[0]; l,gr=g.grad(x); h=1e-4*rs
i=r.choice(3*n,12); fd=[]
for a in i:
    y=x.copy(); y[a]+=h; p=g.grad(y)[0]; y[a]-=2*h; fd.append((p-g.grad(y)[0])/2/h)
print('grad err',np.abs(np.array(fd)-gr[i]).max(),np.abs(gr).max())
lap=0
for a in range(3*n):
    y=x.copy(); y[a]+=h; p=g.grad(y)[1][a]; y[a]-=2*h; lap+=(p-g.grad(y)[1][a])/2/h
m=g.measure(X[:1]); o=(-2*n*1e-6*m['Kl'][0])-gr@gr; print('lap',lap,o)
# features
O=m['O'][0]; e=[]
for a in range(len(th)):
    d=1e-6*max(1e-2,abs(th[a])) ; q=th.copy(); q[a]+=d; g.set(q); p=g.grad(x)[0]; q[a]-=2*d; g.set(q); e.append((p-g.grad(x)[0])/2/d-O[a])
print('feat rel err',np.max(np.abs(e)/(1+np.abs(O))))
g.set(th*(g.lab!='T'))
for W,lab in ((64,'noT'),):
    X=g.start(W,5); t=time.time(); g.measure(X); a=time.time()-t; t=time.time(); g.hmc(X,2,5,.05*rs,1); b=time.time()-t; print(lab,'measure ms/cfg',a/W*1e3,'grad ms',b/W/11*1e3)
g.set(th); t=time.time(); g.hmc(X,2,5,.05*rs,1); print('with T grad ms',(time.time()-t)/W/11*1e3)
import jax; jax.config.update('jax_enable_x64',True); sys.path.insert(0,'/home/claude/ext-verifier')
from qrec_verify import continuum as C
A=np.eye(3)*g.L; ew=C.Ewald.build(A).energy_fn(n); print('Ewald',[float(ew(x)) for x in X[:2]],g.measure(X[:2])['V']*n/1e6)

import ctypes; X=g.start(4,9); lp=g.grad(X[0])[0]
Y=X.copy(); la=np.zeros(4); a=np.zeros(4); heg.lib.metro(4,heg.P(Y),heg.P(la),5,heg.D(.05*rs),1,ctypes.c_uint64(3),heg.P(a)); print('metro log psi parity',max(abs(la[i]-g.grad(Y[i])[0]) for i in range(4)),a)
