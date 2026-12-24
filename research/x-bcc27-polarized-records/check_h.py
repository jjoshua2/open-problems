import sys, numpy as np, jax, jax.numpy as jnp
import bcc27 as b
rs = float(sys.argv[1]) if len(sys.argv) > 1 else 30.
C = b.Cell(rs)
rng = np.random.default_rng(0)
X = rng.random((6, 27, 3)) @ C.A
vf = jax.jit(jax.vmap(C.vfun))
Vv = np.asarray(vf(jnp.asarray((X * rs).reshape(6, -1))))
# bare Slater
def lp(z):
    s, l = b.fluid_det(C, z.reshape(27, 3)); return l + jnp.log(s.astype(jnp.complex128))
def ke(z):
    f = lambda q: lp(q)
    g = jax.grad(lambda q: f(q).real)(z) + 1j * jax.grad(lambda q: f(q).imag)(z)
    H = jax.hessian(lambda q: f(q).real)(z) + 1j * jax.hessian(lambda q: f(q).imag)(z)
    return -0.5 * (jnp.trace(H) + (g * g).sum())
T = np.array([complex(ke(jnp.asarray(x.reshape(-1)))) for x in X]) / rs**2   # Ha total
Tref = 0.5 * (C.kocc / rs ** 2 * 0 + (C.kocc)**2).sum() / rs**2
for i in range(6):
    E = T[i] + Vv[i]
    print(i, 'T', T[i], 'Tref', Tref, 'V', Vv[i], 'E/e uHa', E / 27 * 1e6)
print('max |T-Tref|', np.abs(T - Tref).max(), 'spread E', np.ptp([ (T[i]+Vv[i]).real for i in range(6)]))
