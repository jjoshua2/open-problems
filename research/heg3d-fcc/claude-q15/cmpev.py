# python cmpev.py CELL NU:ND RS : 20 configurations with log|psi| and kinetic energy from our C++ kernels, for `verify.py compare-evaluators`.
# 8 are samples of each of the two full runs, 4 have half the electrons squeezed into a clump, to reach the cap of the three-electron term.
# The kernels compute no sign (the moves and the local energy don't need one), so the phase is copied from the packaged state and is not a check.
import sys,json,numpy as np,jax; jax.config.update('jax_enable_x64',True); sys.path[:0]=['pkg']
import export,heg; from heg import lib,P
import jax.numpy as jnp
sys.path.insert(0,'/home/claude/ext-verifier')
c,u,rs=sys.argv[1],tuple(int(v) for v in sys.argv[2].split(':')),float(sys.argv[3]); d=sys.argv[3]; g,th,_=export.load(f'runs/h{c}_{d}.npz',u,rs); n=g.n; par=export.params(g,th); X=[]
r=np.random.default_rng(1229)
for k in (1,2): z=np.load(f'runs/v_{c}_{d}_s{k}.json.ck.npz')['s_c']; z=z.reshape(-1,3*n); X.append(z[r.choice(len(z),8,replace=False)])
Y=X[0][:4].reshape(4,n,3).copy()
for i,q in enumerate((.75,.55,.45,.35)): j=r.permutation(n)[:n//2]; m=Y[i,j].mean(0); Y[i,j]=m+(Y[i,j]-m)*q
X=np.ascontiguousarray(np.concatenate(X+[Y.reshape(4,-1)])); o=np.zeros((len(X),4)); F=np.zeros((len(X),g.nf)); lib.measure(len(X),P(X),P(o),P(F))
import state; I=export.inst(u if len(u)>1 else u,rs); f=state.build(I); par={k:jnp.asarray(v) for k,v in par.items()}; sg,l=[np.asarray(v) for v in jax.jit(lambda x:f(par,x))(jnp.asarray(X))]
np.savez(f'cmp/{c}_{d}.npz',x=X,logpsi=o[:,3]+1j*np.pi*(sg<0),kinetic=-.5*(o[:,1]+o[:,2])); print('own log|psi| against state', np.abs(o[:,3]-l).max(), 'log psi of the clumps relative to samples', (o[16:,3]-o[:16,3].mean()).round(1))
