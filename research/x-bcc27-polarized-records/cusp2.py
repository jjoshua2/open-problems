import numpy as np, jax, jax.numpy as jnp, bcc27 as b
C = b.Cell(30.); P = b.init(C)
rng = np.random.default_rng(3); x = rng.random((27,3)) @ C.A
dirn = np.array([0.3,-0.5,0.81]); dirn/=np.linalg.norm(dirn)
xa=x.copy(); xa[1]=x[0]+1e-4*dirn
g = jax.grad(lambda xx: b.logU(C, P, xx))(jnp.asarray(xa))
print('grad1 . dir', float(g[1]@dirn), 'grad0 . dir', float(g[0]@dirn))
# components
def parts(xx):
    f = (xx[:, None] - xx[None]) @ C.Ainv
    d = (jnp.sin(2 * np.pi * f) / (2 * np.pi)) @ C.A
    tau = (d ** 2).sum(-1); R = jnp.sqrt(tau + 1e-300)
    u = (jnp.exp(-tau[..., None] / b.PW ** 2) * P["u"]).sum(-1) + b.cusp_pair(C, P, R)
    ph = xx @ C.sh.T; co, si = jnp.cos(ph), jnp.sin(ph); S0 = co.sum(0)**2 + si.sum(0)**2 - b.N
    return .5 * (u * C.off).sum(), S0 @ P["p"][C.shi], b.three_body(C, P, xx, S0), .5*(b.cusp_pair(C,P,R)*C.off).sum()
for i,nm in enumerate(['pair','k','three','cusp']):
    gg = jax.grad(lambda xx: parts(xx)[i])(jnp.asarray(xa))
    print(nm, float(gg[1]@dirn))
print(C.off[0,:3], P['cusp'])
