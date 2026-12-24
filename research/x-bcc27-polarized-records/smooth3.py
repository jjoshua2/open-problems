import numpy as np, jax, jax.numpy as jnp
import bcc27 as b
rs=30.; C=b.Cell(rs)
z=np.load('packaged/bcc27_rs30_it14.npz'); P={k:jnp.asarray(z[k],float) for k in z.files if k!='rs'}
lpv=jax.jit(jax.vmap(lambda x: b.logpsi(C,P,x)))
lps=jax.jit(lambda x: b.logpsi(C,P,x))
rng=np.random.default_rng(1); x0=rng.random((27,3))@C.A
d=C.A.sum(0); ts=np.linspace(0,1,4001); X=[]
for t in ts:
    x=x0.copy(); x[0]=x0[0]+t*d; X.append(x)
X=np.array(X)
v=np.asarray(lpv(jnp.asarray(X)))
s=np.array([complex(lps(jnp.asarray(x))) for x in X[::20]])
diff=np.abs(np.diff(v.real)); k=np.argsort(diff)[-6:]
print('batched largest steps', sorted([(round(ts[i],4), round(diff[i],3)) for i in k]))
ds=np.abs(np.diff(s.real)); ks=np.argsort(ds)[-6:]
print('single largest steps (every 20th)', sorted([(round(ts[20*i],4), round(ds[i],3)) for i in ks]))
print('max |batched - single|', np.abs(v[::20]-s).max())
# compare with unoptimized
