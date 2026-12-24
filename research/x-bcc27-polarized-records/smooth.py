import sys, numpy as np, jax, jax.numpy as jnp
import bcc27 as b
rs=30.; C=b.Cell(rs)
z=np.load('packaged/bcc27_rs30_it14.npz'); P={k:jnp.asarray(z[k],float) for k in z.files if k!='rs'}
print('dnn',C.dnn,'RC',C.RC,'L',C.L)
# WS boundary distances along random directions: min over lattice vectors of |d - T|/2... boundary point x with |x| = |x - T|
latt=np.array([i*C.A[0]+j*C.A[1]+k*C.A[2] for i in (-1,0,1) for j in (-1,0,1) for k in (-1,0,1)])
rng=np.random.default_rng(1); dirs=rng.normal(size=(20000,3)); dirs/=np.linalg.norm(dirs,axis=1)[:,None]
best=np.full(len(dirs),np.inf)
for T in latt:
    if np.linalg.norm(T)<1e-9: continue
    t=(T@T)/(2*dirs@T); t=np.where(t>0,t,np.inf); best=np.minimum(best,t)
print('WS radius min %.4f max %.4f'%(best.min(),best.max()))
print('pair cutoff length L/2', C.L/2)
# scan psi of it14 along cell diagonal for one electron
lp=jax.jit(lambda x: b.logpsi(C,P,x))
x0=rng.random((27,3))@C.A
d=C.A.sum(0); ts=np.linspace(0,1,4001)
vals=[]
for t in ts:
    x=x0.copy(); x[0]=x0[0]+t*d; vals.append(complex(lp(jnp.asarray(x))))
vals=np.array(vals); la=vals.real
diff=np.abs(np.diff(la)); k=np.argsort(diff)[-8:]
for i in sorted(k): print('t %.4f jump %.2e'%(ts[i],diff[i]))
