import numpy as np, jax, jax.numpy as jnp, bcc27 as b
C = b.Cell(30.); P = b.init(C)
rng = np.random.default_rng(3); x = rng.random((27,3)) @ C.A
dirn = np.array([0.3,-0.5,0.81]); dirn/=np.linalg.norm(dirn)
xa=x.copy(); xa[1]=x[0]+1e-4*dirn
def pair(xx):
    f = (xx[:, None] - xx[None]) @ C.Ainv
    d = (jnp.sin(2 * np.pi * f) / (2 * np.pi)) @ C.A
    tau = (d ** 2).sum(-1); R = jnp.sqrt(tau + 1e-300)
    return .5*(b.cusp_pair(C,P,R)*C.off).sum(), R
v, R = pair(jnp.asarray(xa))
R = np.asarray(R)
idx = np.dstack(np.unravel_index(np.argsort(R.ravel()), R.shape))[0]
print([ (i,j,R[i,j]) for i,j in idx[:8]])
D = np.linalg.norm(xa[:,None]-xa[None],axis=-1); print('euclid 0-1', D[0,1], 'min nonzero', np.sort(D.ravel())[27:32])
# gradient wrt coordinates of the pair term
g = jax.grad(lambda xx: pair(xx)[0])(jnp.asarray(xa)); print(g[1], dirn, g[1]@dirn)
