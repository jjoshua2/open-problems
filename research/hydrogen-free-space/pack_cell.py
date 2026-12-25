"""State file for one instance: the shared parameters, everything they give there that does not depend on the electrons,
and the constants of the deviation form, with the average hidden units on a few samples as references.
usage: pack_cell.py SHARED.npz CKPT.pkl N R OUT.npz"""
import sys, pickle, jax; jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp, numpy as np, state
src, ck, n, R, out = sys.argv[1:]; p = state.load_params(src); g = state.geometry(p, jnp.asarray(state.chain(int(n), float(R)))); D = p["ec"]["w"].shape[1]
s = pickle.load(open(ck, "rb")); x = jnp.asarray(s["x"][[round(float(r), 4) for r in s["R"]].index(float(R))][:128], jnp.float64)
zero = dict(u0=jnp.zeros(D), v0=[jnp.zeros(D)]*len(p["lay"]), a0=[jnp.zeros((int(n), D))]*len(p["lay"]), l0=jnp.zeros(D))
rec = jax.vmap(lambda y: state.logpsi_dev(p, g, state.dev_constants(p, g["c"], zero), y, probe=True))(x)          # plain pre-activations
mean = lambda v, k: jnp.asarray(np.asarray(v).mean(k)); L = len(p["lay"])
r = dict(u0=mean(rec[0], (0, 1)), a0=[mean(rec[1+2*i], 0) for i in range(L)], v0=[mean(rec[2+2*i], (0, 1)) for i in range(L)], l0=mean(rec[-1], (0, 1)))
o = dict(np.load(src))
def put(k, v):
    if isinstance(v, dict): [put(f"{k}/{a}", b) for a, b in v.items()]
    elif isinstance(v, list): [put(f"{k}/{i}", b) for i, b in enumerate(v)]
    else: o[k] = np.asarray(v)
put("geo", g); put("dev", state.dev_constants(p, g["c"], r)); np.savez(out, **o)
