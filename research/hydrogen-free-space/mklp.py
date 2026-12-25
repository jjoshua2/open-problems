"""Reference log psi for op_verify.py logpsi-check, from the separate forward-Laplacian code in lap.py plus the state's constant.
usage: mklp.py CKPT.pkl STATE.npz R OUT.npz"""
import pickle, sys, jax; jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp, numpy as np, lap, state
ck, st, R, out = sys.argv[1:]; s = pickle.load(open(ck, "rb")); i = [round(float(r), 4) for r in s["R"]].index(float(R)); n = s["n"]
p = state.load_params(st); x = jnp.asarray(s["x"][i][:16], jnp.float64); g = state.geometry(p, jnp.asarray(state.chain(n, float(R))))
sg, a = state.build(dict(n_sites=n, model="Hchain", params=dict(R=float(R))))(p, x); b = lap.value_grad_lap({k: v for k, v in p.items() if k not in ("ref", "geo", "dev")}, g, x)[0]
c = float(np.mean(a-b)); print("R", R, "constant", c, "spread of the difference between the two codes", float(np.ptp(a-b)))
np.savez(out, x=np.asarray(x), logpsi=np.asarray(b)+c+1j*np.where(np.asarray(sg) > 0, 0, np.pi))
