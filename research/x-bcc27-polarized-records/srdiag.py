import os, sys, numpy as np, jax, jax.numpy as jnp
import bcc27 as b
from jax.flatten_util import ravel_pytree
C = b.Cell(30.); P0 = b.init(C)
flat0, unravel = ravel_pytree({k: jnp.asarray(v, float) for k, v in P0.items()})
names = []
z = np.load('sr/t30.npz', allow_pickle=True); th = jnp.asarray(z['th'])
loc = b.make_local(C)
lp_one = lambda th, x: b.logpsi(C, unravel(th), x.reshape(27, 3)).real
E_b = jax.jit(jax.vmap(lambda th, x: loc(unravel(th), x)[0].real, (None, 0)))
O_b = jax.jit(jax.vmap(lambda th, x: jax.grad(lambda t: lp_one(t, x))(th), (None, 0)))
rng = np.random.default_rng(0)
x = jnp.asarray((rng.random((128, 27, 3)) @ C.A).reshape(128, 81))
LP = jax.jit(jax.vmap(lambda x: lp_one(th, x)))
key = jax.random.key(1); l = LP(x)
def sweep(x, l, key):
    for j in range(27):
        key, k1, k2 = jax.random.split(key, 3)
        prop = x.reshape(-1, 27, 3).at[:, j].add(0.12 * C.L * jax.random.normal(k1, (128, 3)))
        f = prop @ jnp.asarray(C.Ainv); prop = ((f - jnp.floor(f)) @ jnp.asarray(C.A)).reshape(-1, 81)
        l2 = LP(prop); u = jnp.log(jax.random.uniform(k2, (128,))) < 2 * (l2 - l)
        x = jnp.where(u[:, None], prop, x); l = jnp.where(u, l2, l)
    return x, l, key
sweep = jax.jit(sweep)
for i in range(40): x, l, key = sweep(x, l, key)
E = np.asarray(E_b(th, x)); O = np.asarray(O_b(th, x))
print('E', E.mean(), E.std())
Oc = O - O.mean(0); S = Oc.T @ Oc / len(O)
w, V = np.linalg.eigh(S)
print('eig S', np.array2string(w[::-1], precision=2, max_line_width=200))
sd = np.sqrt(np.diag(S)); print('std O per param', np.array2string(sd, precision=2, max_line_width=250))
ec = E - E.mean(); f = (Oc * ec[:, None]).mean(0)
print('force', np.array2string(f, precision=1, max_line_width=250))
