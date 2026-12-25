"""The derivative rule of state.py against plain automatic differentiation.  python check.py instance.json params.npz configs.npz [number of configurations]"""
import json, sys, jax, jax.numpy as jnp, numpy as np, state
q = json.load(open(sys.argv[1])); P = dict(np.load(sys.argv[2])); z = np.load(sys.argv[3]); m = int(sys.argv[4]) if len(sys.argv) > 4 else 4; x = jnp.asarray(z["x"][:m])
def slopes(f):
    one = lambda y: f(P, y[None])[1][0]; grad = jax.grad(one); e = jnp.eye(x.shape[1]); return jax.jit(lambda x: jax.lax.map(lambda y: (one(y), grad(y), jax.lax.map(lambda e: jax.jvp(grad, (y,), (e,))[1] @ e, e).sum()), x))(x)
(v, g, h), (v0, g0, h0) = slopes(state.build(q)), slopes(state.build(q, rule=False)); print("ln psi against the engine %.1e" % np.ptp(np.array(v) - z["logpsi"].real[:m]))
print("derivative rule against plain automatic differentiation: gradient %.1e of %.1e, Laplacian %.1e of %.1e" % tuple(np.abs(np.array(a)).max() for a in (g - g0, g0, h - h0, h0)))
