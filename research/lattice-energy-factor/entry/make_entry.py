"""python make_entry.py host.npz dress.json outdir     writes state.npz (JAX), state.bin (C++), 16 configurations with their log psi for logpsi-check, and compares the two codes"""
import ctypes, json, os, sys, numpy as np
here = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [here, os.path.dirname(here)]
import jax; jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp, dress, state
c, x, name = dress.load(sys.argv[1]); r = json.load(open(sys.argv[2])); out = sys.argv[3]; os.makedirs(out, exist_ok=True); b = np.stack([c.bi, c.bj], 1).astype(np.int64); p = dict(f=c.f, bonds=b, t=np.array(r["t"]), m=np.array(r["m"]), q=np.array(r["q"])); p = {k: jnp.asarray(v) for k, v in p.items()}; np.savez(out + "/state.npz", **p)
np.concatenate([[c.N, len(b), r["t"], r["m"], r["q"]], c.f.ravel(), b.ravel()]).astype(np.float64).tofile(out + "/state.bin")
x = np.concatenate([x[:8], c.start(8, 9)]).astype(np.int8); l = np.asarray(state.build({"n_sites": c.N})(p, jnp.asarray(x))); np.savez(out + "/configs.npz", x=x, logpsi=l)
L = ctypes.CDLL(here + "/libstate.so"); L.qmbl_init((out + "/state.bin").encode()); re, im = np.empty(16), np.empty(16); P = lambda a: a.ctypes.data_as(ctypes.c_void_p); L.logpsi(P(np.ascontiguousarray(x)), 16, c.N, P(re), P(im)); print(name, "JAX against C++:", abs(re - l.real).max(), abs(np.exp(1j * im) - np.exp(1j * l.imag)).max())
