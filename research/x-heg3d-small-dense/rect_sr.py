"""Checkpointed stochastic reconfiguration for rect_sjb (rect-3x3x2, 18+18). Saves params, walkers and history every round; resumes from out.npz.
python rect_sr.py in.npz out.npz rs rounds [chains] [draws]
env: SEED DAMP(0.05) CAP(0.05 step norm in S-metric) CHUNK(16) BURN THIN MORE=1"""
import os, sys, time, json
import numpy as np
import jax, jax.numpy as jnp
from jax.flatten_util import ravel_pytree
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
sys.path.insert(0, '/workspace/hubbard/verifier')
from qrec_verify import continuum as ct
import rect_sjb as R

inp, out, rs, rounds = sys.argv[1], sys.argv[2], float(sys.argv[3]), int(sys.argv[4])
chains = int(sys.argv[5]) if len(sys.argv) > 5 else 64
draws = int(sys.argv[6]) if len(sys.argv) > 6 else 4
seed0 = int(os.environ.get("SEED", 1)); damp = float(os.environ.get("DAMP", 0.05)); cap = float(os.environ.get("CAP", 0.05))
CH = int(os.environ.get("CHUNK", 16)); burn = int(os.environ.get("BURN", 3)); thin = int(os.environ.get("THIN", 3))
C = R.Rect(rs)
KEYS = list(R.init(C).keys())
cell = ct.make_cell(3, 'rect-3x3x2', 18, 18, rs)
Vf = ct.Ewald.build(cell.A).energy_fn(36)

more = os.environ.get("MORE") == "1" and os.path.exists(out)
z = np.load(out if more else inp)
C.pick = [int(i) for i in z["pick"]] if "pick" in z.files else C.pick
P0 = {k: jnp.asarray(z[k], float) for k in KEYS}
flat0, unravel = ravel_pytree(P0)
FREE = os.environ.get("FREE", "u p h b f0 fq").split()
names = []
for (pth, leaf) in jax.tree_util.tree_flatten_with_path(P0)[0]:
    names += [pth[0].key] * int(np.size(leaf))
names = np.array(names)
mask = np.array([n in FREE for n in names], float)

def lp_one(th, x):
    return R.logabs_phase(C, unravel(th), x)[0]
def e_one(th, x):
    P = unravel(th)
    def lpc(zz):
        a, b = R.logabs_phase(C, P, zz.reshape(C.N, 3)); return a + 1j * b
    if os.environ.get("LAP", "0") == "1":
        ke = ct.kinetic_fn(lpc, 3 * C.N, 'fwdlap')(x.reshape(-1)).real
    else:
        y = x.reshape(C.N, 3)
        ga = jax.grad(lambda w: R.logabs_phase(C, P, w)[0])(y)
        gb = jax.grad(lambda w: R.logabs_phase(C, P, w)[1])(y)
        ke = 0.5 * (jnp.sum(ga * ga) + jnp.sum(gb * gb))
    return (ke + Vf(x.reshape(-1))) / C.N
LP = jax.jit(jax.vmap(lp_one, (None, 0)))
EB = jax.jit(jax.vmap(e_one, (None, 0)))
OB = jax.jit(jax.vmap(jax.grad(lp_one), (None, 0)))
def chunked(f, th, X):
    return np.concatenate([np.asarray(f(th, X[i:i + CH])) for i in range(0, len(X), CH)])

Ls = jnp.asarray(C.Ls)
def sweep(th, x, l, key, step):
    acc = 0.0
    for j in range(C.N):
        key, k1, k2 = jax.random.split(key, 3)
        prop = x.at[:, j, :].add(step * jax.random.normal(k1, (x.shape[0], 3))) % Ls
        l2 = LP(th, prop)
        u = jnp.log(jax.random.uniform(k2, (x.shape[0],))) < 2 * (l2 - l)
        x = jnp.where(u[:, None, None], prop, x); l = jnp.where(u, l2, l); acc = acc + u.mean()
    return x, l, key, acc / C.N
sweep = jax.jit(sweep)

if more and "th" in z.files:
    th = jnp.asarray(z["th"]); done = int(z["rounds"]); hist = list(z["hist"]); x = jnp.asarray(z["x"]); step = float(z["step"])
else:
    th = flat0; done = 0; hist = []
    x = jnp.asarray(np.random.default_rng(seed0).random((chains, C.N, 3)) * C.Ls); step = 0.4 * rs
    if more and "x" in z.files and len(z["x"]) == chains: x = jnp.asarray(z["x"])
key = jax.random.PRNGKey(seed0 + 17 * done)
l = LP(th, x)
for _ in range(40 if not more else 5):
    x, l, key, a = sweep(th, x, l, key, step)
    a = float(a)
    if a > 0.6: step *= 1.2
    elif a < 0.35: step *= 0.8
t0 = time.time()
for it in range(done, done + rounds):
    for _ in range(burn): x, l, key, a = sweep(th, x, l, key, step)
    xs = []
    for d in range(draws):
        for _ in range(thin): x, l, key, a = sweep(th, x, l, key, step)
        xs.append(np.asarray(x))
    X = jnp.asarray(np.concatenate(xs))
    E = chunked(EB, th, X); O = chunked(OB, th, X)
    n = len(E)
    md = np.median(E); s = 1.4826 * np.median(np.abs(E - md)) + 1e-12; ec = np.clip(E, md - 5 * s, md + 5 * s)
    Oc = O - O.mean(0)
    S = Oc.T @ Oc / n; f = Oc.T @ (ec - ec.mean()) / n
    dg = np.diag(S).copy(); dg[dg <= 0] = 1
    A = S + damp * np.diag(dg) + 1e-10 * np.eye(len(S))
    A = np.where(mask[:, None] * mask[None, :] > 0, A, np.eye(len(S)))
    ff = f * mask
    dt = -np.linalg.solve(A, ff) * mask * float(os.environ.get("ESCALE", 1.0))
    q = float(np.sqrt(max(dt @ S @ dt, 0)))
    if q > cap: dt *= cap / q
    # line search by reweighting
    lp0 = np.asarray(LP(th, X)); best = (0.0, float(E.mean()))
    se = float(E.reshape(chains, -1).mean(1).std(ddof=1) / np.sqrt(chains))
    trials = []
    for al in [float(v) for v in os.environ.get("LSCALES", "1.0 0.5 0.25 0.125").split()]:
        th2 = th + al * jnp.asarray(dt)
        E2 = chunked(EB, th2, X); lp2 = np.asarray(LP(th2, X))
        lw = 2 * (lp2 - lp0); lw -= lw.max(); w = np.exp(lw); w = np.where(np.isfinite(w), w, 0)
        ess = w.sum() ** 2 / (len(w) * (w * w).sum() + 1e-300)
        Er = float((w * E2).sum() / w.sum()) if np.isfinite(E2).all() else np.inf
        trials.append((al, round(Er * 1e6, 1), round(float(ess), 3)))
        if ess > 0.5 and Er < best[1] - 0.25 * se:
            best = (al, Er); break
    th = th + best[0] * jnp.asarray(dt)
    l = LP(th, x)
    for _ in range(6): x, l, key, a = sweep(th, x, l, key, step)
    cm = E.reshape(chains, -1).mean(1)
    hist.append((float(E.mean()), float(cm.std(ddof=1) / np.sqrt(chains)), float(E.std()), q, best[0]))
    Pd = unravel(th)
    np.savez(out, th=np.asarray(th), rounds=it + 1, hist=np.array(hist), x=np.asarray(x), step=step, pick=np.array(C.pick), **{k: np.asarray(v) for k, v in Pd.items()})
    print(f"round {it+1} E {E.mean()*1e6:.1f} +- {cm.std(ddof=1)/np.sqrt(chains)*1e6:.1f} uHa/e sd {E.std()*1e6:.0f} q {q:.3f} rate {best[0]} acc {float(a):.2f} ls {trials} [{time.time()-t0:.0f}s]", flush=True)
