"""Weights for state.py from the research files, and a comparison with the C++ engine.  python export.py dressed.npz out.npz instance.json configs.npz

configs.npz holds 64 configurations with the ENGINE's log psi, for op_verify.py logpsi-check."""
import json, os, sys, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../research/dress-3d")); import fn3, state, jax, jax.numpy as jnp
z = np.load(sys.argv[1]); inst = json.load(open(sys.argv[3])); C = state.Cell(inst); g = fn3.Gas(C.N, C.rs); ref = {k: z["ref_" + k] for k in fn3.KEYS}; P = {k: z[k] for k in fn3.KEYS}; D = z["D"]; assert D[0] == 0 and all(np.array_equal(P[k], ref[k]) for k in ("h", "orb", "flow")) and not any(np.any(q[k]) for q in (P, ref) for k in ("fg", "fs", "f0"))
out = {k: P[k] for k in ("u", "p", "ps", "fv", "ft", "h", "orb", "flow")}; out.update({"inner_" + k: ref[k] for k in ("u", "p", "ps", "fv", "ft")}, D=D[1:], T=z["T"], vc=g.Ci.vc, v0=np.float64(g.Ci.v0)); np.savez(sys.argv[2], **out)
x = np.random.default_rng(4).choice(z["x"], 64, replace=False); o = g.ev(P, x); A = g.factor(ref, D, x, 1)[0]; f = jax.jit(state.build(inst)); s, l = f(out, jnp.asarray(x.reshape(64, -1) * C.rs)); print("log difference from the engine", np.abs(np.asarray(l) - (o["val"] - z["T"] * A)).max(), "signs agree", bool((np.asarray(s) == o["sign"]).all()), "numbers", sum(np.size(v) for k, v in out.items() if k not in ("vc", "v0"))); np.savez(sys.argv[4], x=x.reshape(64, -1) * C.rs, logpsi=o["val"] - z["T"] * A + 1j * np.pi * (o["sign"] < 0))
import time; X = jnp.asarray(np.repeat(x.reshape(64, -1) * C.rs, 32, 0)); f(out, X)[1].block_until_ready(); t = time.time(); f(out, X)[1].block_until_ready(); print("us per log psi", (time.time() - t) / len(X) * 1e6)
