"""cmpg.py blocks A.npz B.npz ...: energies of B... minus A on shared walkers of A (reweighted), per electron in uHa; jackknife over 32 walker groups"""
import sys,json,numpy as np
from vmc import *
nb=int(sys.argv[1]);ps=[]
for f in sys.argv[2:]:
    z=np.load(f,allow_pickle=True);p={k[2:]:z[k] for k in z.files if k.startswith('p_')};keys=[str(k) for k in z['keys']];ps.append(unflat(z['avg'],p,keys))
    if len(ps)==1: c=make_cfg(**json.loads(str(z['cfg'])));mc=float(z['mc']);x=z['x']
R=Runner(c,keys);key=jax.random.PRNGKey(99)
E=[[] for _ in ps];W=[[] for _ in ps]
for i in range(nb+3):
    key,k=jax.random.split(key);x,ac=R.sample(ps[0],x,k,mc,40 if i<3 else 20)
    if i<3: continue
    l0=np.asarray(R.lp(ps[0],R.sh(x))).ravel()
    for j,p in enumerate(ps):
        E[j].append(R.energy(p,x));W[j].append(2*(np.asarray(R.lp(p,R.sh(x))).ravel()-l0))
E=np.array(E);W=np.array(W);W=np.exp(W-np.median(W,(1,2),keepdims=True));m=np.all(abs(E-np.median(E))<bad_(c),0);E=np.where(m,E,0);W=W*m
g=np.arange(E.shape[2])%32
def f(sel): return np.array([(W[j][:,sel]*E[j][:,sel]).sum()/W[j][:,sel].sum() for j in range(len(ps))])
a=f(g>=0);J=np.array([f(g!=q) for q in range(32)]);d=lambda u:(u-u[...,:1])/c.n*1e6
for j,n in enumerate(sys.argv[2:]): print(n,'%.1f +- %.1f'%(d(a)[j],np.sqrt(31/32*((d(J)[:,j]-d(J)[:,j].mean())**2).sum())),'eff %.2f'%(W[j].sum()**2/(W[j]**2).sum()/m.sum()),flush=True)
