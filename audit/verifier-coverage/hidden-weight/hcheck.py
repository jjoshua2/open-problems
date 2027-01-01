"""hcheck.py DIR ENTRY PARAMS INSTANCE [chains sweeps keep seeds]: the compression check of draft #55 on a hydrogen state, without energies.
Samples: Metropolis with one-electron moves of many widths and swaps of an up and a down electron, from the verifier's start positions."""
import os, sys, json, time, importlib
d, params, key = sys.argv[1:4]; nc, sweeps, keep, seeds = (int(v) for v in (sys.argv[4:] + [256, 400, 32, 40][len(sys.argv) - 4:])[:4])
sys.path[:0] = [os.environ["VERIFIER"], d]; os.chdir(d)
import numpy as np, jax, jax.numpy as jnp; jax.config.update("jax_enable_x64", True)
from qrec_verify import instance as I, continuum as CT, molecule as MOL
import state
m_ = __import__("re").fullmatch(r"Hchain/chain_(\d+)_O_R([\d.]+)_none", key)
inst = json.loads(json.dumps(I.load("Hchain/chain_10_O_R2_none")).replace("chain_10_O_R2_none", key.split("/")[1])); N = int(m_[1])
inst.update(n_sites=N, rows=[]); inst["params"].update(R=float(m_[2])); inst["params"].update({k: N // 2 for k in ("N_up", "N_dn") if k in inst["params"]})
for k_ in ("n_electrons", "N"):
    if k_ in inst: inst[k_] = N
mol = MOL.molecule_of(inst); n = mol.n
if hasattr(state, "load_params"): p = state.load_params(params)
else: p = {k: v for k, v in np.load(params).items()}
p = jax.tree_util.tree_map(jnp.asarray, p); f = state.build(inst)
def lp0(x):
    out = f(p, x); return jnp.real(out[1] if isinstance(out, tuple) else out)
rng = np.random.default_rng(7); R = np.asarray(mol.atoms); sep = np.min([np.linalg.norm(R[i] - R[j]) for i in range(len(R)) for j in range(i)])
# one electron at each proton, spins alternating or drawn
x = np.empty((nc, n, 3))
for c in range(nc):
    s = np.arange(n) if c % 2 == 0 else (np.arange(n) + 1) % n
    s = np.concatenate([s[0::2], s[1::2]]); x[c] = R[s] + rng.normal(size=(n, 3)) * 0.6
x = jnp.asarray(x.reshape(nc, -1)); nu = mol.n_up
def body(c, k):
    x, l, a = c; ks = jax.random.split(k, 7)
    swap = jax.random.uniform(ks[0], (nc,)) < 0.1
    e, i, j = jax.random.randint(ks[1], (nc,), 0, n), jax.random.randint(ks[2], (nc,), 0, nu), jax.random.randint(ks[3], (nc,), nu, n)
    w = 2.0 ** jax.random.uniform(ks[4], (nc, 1), minval=-3.0, maxval=1.0); r = x.reshape(nc, n, 3); q = jnp.arange(nc)
    one = r.at[q, e].add(w * jax.random.normal(ks[5], (nc, 3))); two = r.at[q, i].set(r[q, j]).at[q, j].set(r[q, i])
    y = jnp.where(swap[:, None, None], two, one).reshape(nc, -1); m = lp0(y); ok = jnp.log(jax.random.uniform(ks[6], (nc,))) < 2 * (m - l)
    return (jnp.where(ok[:, None], y, x), jnp.where(ok, m, l), a + jnp.mean(ok)), None
@jax.jit
def sweep(k, x, l):
    (x, l, a), _ = jax.lax.scan(body, (x, l, 0.0), jax.random.split(k, 2 * n)); return x, l, a / (2 * n)
key_ = jax.random.PRNGKey(3); l = lp0(x); got, t = [], time.time()
for s in range(sweeps):
    key_, k = jax.random.split(key_); x, l, a = sweep(k, x, l)
    if s >= sweeps // 2 and (s - sweeps // 2) % max(1, (sweeps // 2) // keep) == 0 and len(got) < keep: got.append(np.asarray(x))
X = np.stack(got, 1); lp = jax.jit(lp0)
def gate(fn, seed, X=X): return CT.compression_gate(fn, X, n, 3, centre=R.mean(0), seed=seed, anchors=R, n_up=nu)
g = [gate(lp, s) for s in range(seeds)]
R_ = jnp.asarray(R)
up = jnp.arange(n) < nu
def well(q, kind):
    def g(z):
        r = z.reshape(len(z), n, 3); d2 = jnp.sum((r - R_[q]) ** 2, -1)
        if kind == "both": e = 80 * jnp.sum(jnp.exp(-(d2[:, :nu, None] + d2[:, None, nu:]) / 1e-10), (1, 2))
        elif kind == "meet": e = 80 * jnp.sum(jnp.exp(-jnp.sum((r[:, :nu, None] - r[:, None, nu:]) ** 2, -1) / 1e-10), (1, 2))
        else: e = 60 * jnp.sum(jnp.where(up == (kind == "up"), jnp.exp(-d2 / 1e-10), 0.0), 1)
        return lp0(z) + e
    return jax.jit(g)
control = {f"{k} {q}": gate(well(q, k), 1)["pass"] for q, k in ((n - 1, "up"), (n // 2, "down"), (0, "both"), (0, "meet"))}
print(json.dumps(dict(row=key, params=os.path.basename(params), chains=nc, samples=X.shape[0] * X.shape[1], acceptance=round(float(a), 2), passes=sum(q["pass"] for q in g), seeds=seeds,
      largest_B=round(max(q["value"] for q in g), 2), maps=g[0]["detail"].split(" over ")[1].split(" maps")[0], spoiled_state_passes=control, seconds=round(time.time() - t), fails=[q["detail"][-200:] for q in g if not q["pass"]][:2])), flush=True)
