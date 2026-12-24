"""The verifier's kinetic_paths gate on an entry file loaded the official way (exported), 256 samples, with the error bar expected
for the full budget. usage: gate.py R CKPT ENERGIES.json,..."""
import os, sys, pickle; os.environ.pop("QMBL_ISOLATE", None); os.environ.setdefault("QMBL_CHILD_SANDBOX", "0"); sys.path.insert(0, "/home/user/qv")
import op_verify as OV, jax; jax.config.update("jax_enable_x64", True)
import json, jax.numpy as jnp, numpy as np
from qrec_verify import external as EX, molecule as MOL
if __name__ == "__main__":
    import wf, swap
    R, ck, en = sys.argv[1:4]; n = pickle.load(open(ck, "rb"))["n"]; inst = OV.load_instance(f"/home/user/qv/instances/Hchain/chain_{n}_O_R{R}_none.json"); mol = MOL.molecule_of(inst)
    s = pickle.load(open(ck, "rb")); i = [round(float(r), 4) for r in s["R"]].index(float(R)); p = jax.tree.map(lambda v: jnp.asarray(v, jnp.float32), s["p"]); at = jnp.asarray(wf.chain(n, float(R)), jnp.float32); g = wf.geometry(p, at)
    x = jnp.concatenate([jnp.asarray(s["x"][i], jnp.float32)]*2)[:256]; f = jax.vmap(lambda y: wf.logpsi(p, g, y)[1])
    def body(k, c): x, lp = c; q = jax.random.fold_in(jax.random.PRNGKey(3), k); x, lp, _ = swap.step(f, n, float(R), x, lp, q, .13, k % 2 == 1); return x, lp
    x, _ = jax.jit(lambda x: jax.lax.fori_loop(0, 600, body, (x, f(x))))(x)
    m = {k: v for F in en.split(",") for k, v in json.load(open(F)).items()}[str(float(R))]; sig = (m["var"]*n*1.8/2**20)**.5
    x = np.asarray(x, float)+1e-7*np.random.default_rng(1).normal(size=x.shape)   # full-precision positions, like the official sampler's
    st = EX.load_state("jax:/home/user/hc/state.py:build", f"cells/chain_{n}_R{R}.npz", inst)
    r = MOL.kinetic_paths_gate(st.model, st.variables, mol, x, ("revrev", "fdpsi"), sigma=sig, chunk=8); st.close()
    print("N", n, "R", R, "pass", r["pass"], r["detail"], flush=True); json.dump(r, open(f"W/gate{n}_{R}.json", "w"), default=float)
