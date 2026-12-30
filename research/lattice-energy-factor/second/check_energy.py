"""python check_energy.py cell run.npz [count]     local energies from the JAX state (all bonds exchanged one by one) against those the sampler stored for its last configurations"""
import sys, numpy as np, hosts
import jax; jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp, state
c, *_ = hosts.cell(sys.argv[1]); z = np.load(sys.argv[2]); n = int(sys.argv[3]) if len(sys.argv) > 3 else 6; p = {k: jnp.asarray(v) for k, v in np.load(f"{hosts.here}/entry/{sys.argv[1]}/state.npz").items()}; f = jax.jit(state.build({"n_sites": c.N}))
for k in np.linspace(0, len(z["x"]) - 1, n).astype(int):
    x = z["x"][k].astype(np.int8); X = np.repeat(x[None], len(c.bi) + 1, 0); i = np.arange(len(c.bi)); X[i, c.bi], X[i, c.bj] = x[c.bj], x[c.bi]; X = np.concatenate([X, np.repeat(x[None], -len(X) % 48, 0)])
    l = np.concatenate([np.asarray(f(p, jnp.asarray(y))) for y in np.split(X, len(X) // 48)])[:len(c.bi) + 1]; r = np.exp(l[:-1] - l[-1]).real; d = x[c.bi] != x[c.bj]; e = np.where(d, -.25, .25) * c.J; g = e.sum(); e = [g + s * (.5 * c.J * r)[d].sum() for s in (1, -1)]
    print(k, "sampler %.8f  JAX %.8f or, with the other sign rule, %.8f" % (z["o"][k, -1, 4] / c.N, *(v / c.N for v in e)), flush=True)
