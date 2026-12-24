import numpy as np, jax, jax.numpy as jnp, bcc27 as b
rs=30.; C=b.Cell(rs); P=b.init(C)
rng=np.random.default_rng(5); x=(rng.random((27,3))@C.A).reshape(-1)
f=lambda z: b.logpsi(C,P,z.reshape(27,3)).real
fb=jax.jit(f)
g=np.asarray(jax.grad(f)(jnp.asarray(x)))
# fd laplacian of log
for h in [1e-3,1e-4]:
    lap=0.
    for j in range(81):
        e=np.zeros(81); e[j]=h
        lap += float(fb(jnp.asarray(x+e)))+float(fb(jnp.asarray(x-e)))-2*float(fb(jnp.asarray(x)))
    lap/=h*h
    print(h,'fd lap',lap,'T', -0.5*(lap+(g*g).sum())*C.K)
# our laplacian via loop
loc=b.make_local(C)
E,lp=loc(P,jnp.asarray(x))
V=1e6/27*float(C.vfun(jnp.asarray(x*rs)))
print('ours T', complex(E)-V, 'grad2', (g*g).sum())
# hessian trace
H=jax.hessian(f)(jnp.asarray(x)); print('hess lap', np.trace(np.asarray(H)), 'T', -0.5*(np.trace(np.asarray(H))+(g*g).sum())*C.K)
