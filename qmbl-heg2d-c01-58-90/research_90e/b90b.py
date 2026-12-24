import sys, time, resource
sys.path.insert(0, "/workspace/c01_58_90")
import numpy as np, jax, jax.numpy as jnp
from common import *
import energy_defs
n=90
la, cell, ew, fn, params = baseline(n)
L=float(cell.A[0,0])
Fs={tg: energy_defs.make_F(n, tg) for tg in ['frozen_half','stack']}
lp={'base': jax.jit(jax.vmap(lambda x: la(x)[0]))}
for tg,F in Fs.items(): lp[tg]=jax.jit(jax.vmap(lambda x, F=F: la(x)[0] + F(x)))
S=np.load('walk90_all_base/samples.npz'); X=S['X']; LP=S['lp']
print('stored last block lp', np.round(LP[-1],1))
idx=np.argsort(LP[-1])
sel=[idx[-1], idx[-3], idx[len(idx)//2], idx[1], idx[0]]
for c in sel:
    x=X[-1,c]
    print('chain',c, {tg: round(float(f(jnp.asarray(x[None]))[0]),2) for tg,f in lp.items()}, flush=True)
# nearest neighbour stats
def nn(x):
    P=x.reshape(n,2); d=P[:,None]-P[None]; d=d-L*np.round(d/L); r=np.sqrt((d**2).sum(-1)); np.fill_diagonal(r,1e9)
    return np.sort(r.min(1))
for c in sel: print('nn', c, np.round(nn(X[-1,c])[::10],1), 'R-scale', round(L/np.sqrt(n),1))
# what is typical: scan last blocks mean
for b in range(0,27,3): print(b, round(float(LP[b].mean()),1), round(float(np.median(LP[b])),1))
print('rss', resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)
