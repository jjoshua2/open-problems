"""State file for one instance: the shared parameters plus everything they give there that does not depend on the electrons.
usage: pack_cell.py SHARED.npz N R OUT.npz"""
import sys, jax; jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp, numpy as np, state
src, n, R, out = sys.argv[1:]; g = state.geometry(state.load_params(src), jnp.asarray(state.chain(int(n), float(R))))
np.savez(out, **dict(np.load(src)), **{"geo/"+k: np.asarray(v) for k, v in g.items()})
