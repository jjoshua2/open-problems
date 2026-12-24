import numpy as np, jax, jax.numpy as jnp
import bcc27 as b
rs=30.; C=b.Cell(rs)
z=np.load('packaged/bcc27_rs30_it14.npz'); P={k:jnp.asarray(z[k],float) for k in z.files if k!='rs'}
lp=jax.jit(jax.vmap(lambda x: b.logpsi(C,P,x)))
rng=np.random.default_rng(1); x0=rng.random((27,3))@C.A
d=C.A.sum(0)
def scan(t0,t1,n=2001):
    ts=np.linspace(t0,t1,n); X=[]
    for t in ts:
        x=x0.copy(); x[0]=x0[0]+t*d; X.append(x)
    v=np.asarray(lp(jnp.asarray(X))); return ts, v
for c in [0.0669, 0.8106]:
    for w in [2e-3, 2e-4, 2e-5]:
        ts,v=scan(c-w,c+w,401)
        print('c',c,'w',w)
        for i in range(0,401,40): print('  t %.6f log|psi| %.5f phase %.5f'%(ts[i],v[i].real,v[i].imag))
