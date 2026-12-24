import sys; sys.path.insert(0,'.')
import numpy as np, crys64 as c, jax, jax.numpy as jnp
from scipy.optimize import linear_sum_assignment
C=c.Cell(125.)
z=np.load('vmc/start_A90.npz'); X=z['x']; E=z['E']; LP=z['LP']
P=c.unflatten(c.flatten(dict(np.load('starts/A90.npz'))))
loc=jax.jit(jax.vmap(c.make_local(C),(None,0)))
lps=np.asarray(c.logpsi_batch(C,P,jnp.asarray(X)))
Eo=np.concatenate([np.asarray(loc(P,jnp.asarray(X[i:i+6]))[0]) for i in range(0,len(X),6)])*1e6/64
print('last-draw saved E', np.round(np.sort(E[:,-1]),1)); print('recomputed', np.round(np.sort(Eo),1))
print('lp: saved', np.round(np.sort(LP[:,-1]),2)); print('lp recomp', np.round(np.sort(lps),2))
Ai=C.Ainv; A=C.A
def disp(x):
  D=x[:,None,:]-C.sites[None]; f=D@Ai; D=D-np.round(f)@A; cost=(D**2).sum(-1); ri,ci=linear_sum_assignment(cost); return np.sqrt(cost[ri,ci]).mean()
for i in range(24): print(i, round(Eo[i],1), round(lps[i],2), 'disp %.1f'%disp(X[i].reshape(64,3)))
for sig in [0.02,0.05,0.1,0.15,0.25]:
  xs=C.sites[None]+sig*125*np.random.default_rng(3).normal(size=(6,64,3))
  Es=np.asarray(loc(P,jnp.asarray(xs.reshape(6,192)))[0]); print('sig',sig,'E',np.round(Es*1e6/64,1), 'disp', np.round([disp(q) for q in xs],1))
Es=np.asarray(loc(P,jnp.asarray(C.sites.reshape(1,192)))[0]); print('exact sites', Es*1e6/64, float(c.logpsi_one(C,P,jnp.asarray(C.sites.reshape(192)))[0]))
