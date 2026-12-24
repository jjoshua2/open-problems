import numpy as np, jax, jax.numpy as jnp
import bcc27 as b
rs=30.; C=b.Cell(rs)
z=np.load('packaged/bcc27_rs30_it14.npz'); P={k:jnp.asarray(z[k],float) for k in z.files if k!='rs'}
lpv=jax.jit(jax.vmap(lambda x: b.logpsi(C,P,x)))
rng=np.random.default_rng(1); x0=rng.random((27,3))@C.A
d=C.A.sum(0)
def scan(t0,t1,n):
    ts=np.linspace(t0,t1,n); X=[]
    for t in ts:
        x=x0.copy(); x[0]=x0[0]+t*d; X.append(x)
    return ts, np.asarray(lpv(jnp.asarray(X)))
ts,v=scan(0,1,4001)
for c in [0.4461,0.6857,0.6967]:
    i=np.argmin(abs(ts-c))
    print('around',c)
    for k in range(i-6,i+7): print('  t %.5f log|psi| %.4f phase %.4f'%(ts[k],v[k].real,v[k].imag))
