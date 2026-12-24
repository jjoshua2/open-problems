"""Per-sample finite-difference gap on many fresh samples (in process: same bits as the exported state). usage: gap3.py R CKPT STATE.py n seed"""
import sys, pickle, pathlib, importlib.util; sys.path.insert(0, "/home/user/qv")
import jax; jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp, numpy as np, wf, swap, lap
from qrec_verify.molecule import kinetic_parts_batched
R, ck, sf, m, seed = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]); C = sys.argv[6]
sp = importlib.util.spec_from_file_location("st", sf); st = importlib.util.module_from_spec(sp); sp.loader.exec_module(st)
s = pickle.load(open(ck, "rb")); i = [round(float(r), 4) for r in s["R"]].index(float(R)); p = jax.tree.map(lambda v: jnp.asarray(v, jnp.float32), s["p"]); g = wf.geometry(p, jnp.asarray(wf.chain(30, float(R)), jnp.float32))
x = jnp.concatenate([jnp.asarray(s["x"][i], jnp.float32)]*8)[:m]; f = jax.vmap(lambda y: wf.logpsi(p, g, y)[1])
def body(k, c): x, lp = c; q = jax.random.fold_in(jax.random.PRNGKey(seed), k); x, lp, _ = swap.step(f, 30, float(R), x, lp, q, .13, k % 2 == 1); return x, lp
x, _ = jax.jit(lambda x: jax.lax.fori_loop(0, 300, body, (x, f(x))))(x); x = np.asarray(x, float); x = x+1e-7*np.random.default_rng(seed).normal(size=x.shape)   # single-precision positions would be special points for rounding
q = st.load_params(f"{C}/chain_30_R{R}.npz"); ap = st.build(dict(n_sites=30, model="Hchain", params=dict(R=float(R))))
def lp(y): sg, l = ap(q, y); return l+jnp.where(sg < 0, 1j*jnp.pi, 0)
fd = jax.jit(kinetic_parts_batched(lp, 90, "fdpsi")); q2 = {k: v for k, v in q.items() if k not in ("ref", "geo", "dev")}; g2 = {k: q["geo"][k] for k in ("R", "c", "L")}; D, T = [], []
for a in range(0, m, 32): y = jnp.asarray(x[a:a+32]); _, gr, l = lap.value_grad_lap(q2, g2, y); t = np.asarray(-.5*(l+jnp.sum(gr*gr, -1))); T.append(t); D.append(np.asarray(jnp.real(fd(y)[0]))-t)
D, T = np.concatenate(D), np.concatenate(T); print(sf, "R", R, "seed", seed, "n", m, "mean %.1e +- %.1e median %.1e sd %.1e, robust sd %.1e, largest %.1e" % (D.mean(), D.std()/m**.5, np.median(D), D.std(), 1.48*np.median(abs(D-np.median(D))), abs(D).max()), flush=True)
