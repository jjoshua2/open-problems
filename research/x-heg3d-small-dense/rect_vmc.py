"""Metropolis VMC for rect_sjb states. usage: python rect_vmc.py ckpt.npz rs seed chains draws [start] [out.json]
start: uniform | crowd:0.3 | crowd:0.15. Energies in Ha per electron. Reports laplacian and gradient kinetic estimators."""
import os, sys, json, time
import numpy as np
import jax, jax.numpy as jnp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, '/workspace/hubbard/verifier')
from qrec_verify import continuum as ct
import rect_sjb as R

ck, rs, seed, chains, draws = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
start = sys.argv[6] if len(sys.argv) > 6 else "uniform"
C = R.Rect(rs)
z = np.load(ck); P = {k: jnp.asarray(z[k]) for k in R.init(C)}
if "pick" in z.files: C.pick = [int(i) for i in z["pick"]]
cell = ct.make_cell(3, 'rect-3x3x2', 18, 18, rs)
Vf = ct.Ewald.build(cell.A).energy_fn(36)
def lp(x):  # x (chains, N, 3)
    return jax.vmap(lambda y: R.logabs_phase(C, P, y)[0])(x)
def lpc(y):
    a, b = R.logabs_phase(C, P, y); return a + 1j * b
LAP = os.environ.get('LAP', '1') == '1'
ke_lap = ct.kinetic_fn(lambda z: lpc(z.reshape(36, 3)), 108, 'fwdlap') if LAP else None
def one(y):
    a, b = R.logabs_phase(C, P, y)
    return a, b
def egrad(y):
    ga = jax.grad(lambda w: R.logabs_phase(C, P, w)[0])(y)
    gb = jax.grad(lambda w: R.logabs_phase(C, P, w)[1])(y)
    return 0.5 * (jnp.sum(ga * ga) + jnp.sum(gb * gb))
def eloc(y):
    tg = (egrad(y) + Vf(y.reshape(-1))) / 36
    tl = (ke_lap(y.reshape(-1)).real + Vf(y.reshape(-1))) / 36 if LAP else tg
    return tl, tg
lpj = jax.jit(lp); CH = int(os.environ.get('CHUNK', 4))
_el = jax.jit(jax.vmap(eloc))
def elocj(xx):
    o = [_el(xx[i:i+CH]) for i in range(0, len(xx), CH)]
    return jnp.concatenate([a for a, b in o]), jnp.concatenate([b for a, b in o])
burn = int(os.environ.get("BURN", 80)); thin = int(os.environ.get("THIN", 4)); step = float(os.environ.get("STEP", 0.5 * rs))
rng = np.random.default_rng(seed)
if start.startswith("crowd"):
    s = float(start.split(":")[1]); c = rng.random((chains, 1, 3)) * C.Ls
    x = (c + s * C.Ls * (rng.random((chains, C.N, 3)) - .5)) % C.Ls
else:
    x = rng.random((chains, C.N, 3)) * C.Ls
x = jnp.asarray(x); l = lpj(x)
key = jax.random.PRNGKey(seed)
@jax.jit
def sweep(x, l, key, step):
    acc = 0.0
    for j in range(C.N):
        key, k1, k2 = jax.random.split(key, 3)
        prop = x.at[:, j, :].add(step * jax.random.normal(k1, (x.shape[0], 3))) % C.Ls
        l2 = lpj(prop)
        u = jnp.log(jax.random.uniform(k2, (x.shape[0],))) < 2 * (l2 - l)
        x = jnp.where(u[:, None, None], prop, x); l = jnp.where(u, l2, l); acc = acc + u.mean()
    return x, l, key, acc / C.N
t0 = time.time(); accs = []
for it in range(burn):
    x, l, key, a = sweep(x, l, key, step); accs.append(float(a))
    if it < 30 and it % 5 == 4:
        m = np.mean(accs[-5:]); step *= 1.2 if m > 0.55 else (0.8 if m < 0.35 else 1.0)
Es, Eg, Ls = [], [], []
for d in range(draws):
    for _ in range(thin):
        x, l, key, a = sweep(x, l, key, step); accs.append(float(a))
    e1, e2 = elocj(x); Es.append(np.asarray(e1)); Eg.append(np.asarray(e2)); Ls.append(np.asarray(l))
E = np.array(Es); Eg = np.array(Eg); L = np.array(Ls)
def stat(A):
    ch = A.mean(0); return float(A.mean()), float(ch.std(ddof=1) / np.sqrt(len(ch)))
def rhat(A):
    n = A.shape[0] // 2
    a, b = A[:n], A[n:2 * n]
    m = np.concatenate([a, b]).mean()
    W = 0.5 * (a.var(0, ddof=1).mean() + b.var(0, ddof=1).mean())
    B = n * 0.5 * ((a.mean(0) - m) ** 2 + (b.mean(0) - m) ** 2).mean() * 2 / 1  # between-chain variance of split halves? use split chains
    return None
# split R-hat over chains
def split_rhat(A):
    n, m = A.shape; h = n // 2
    S = np.concatenate([A[:h], A[h:2 * h]], 1)  # (h, 2m)
    cm = S.mean(0); W = S.var(0, ddof=1).mean(); B = h * cm.var(ddof=1)
    return float(np.sqrt(((h - 1) / h * W + B / h) / W))
em, se = stat(E); gm, gse = stat(Eg)
out = dict(ckpt=os.path.basename(ck), rs=rs, seed=seed, start=start, samples=int(E.size), E_lap=em, se=se, E_grad=gm, se_grad=gse,
           sd=float(E.std()), rhat_E=split_rhat(E), rhat_logpsi=split_rhat(L), acc=float(np.mean(accs[-20:])), step=step, secs=time.time() - t0)
print(json.dumps(out), flush=True)
if len(sys.argv) > 7: json.dump(out, open(sys.argv[7], "w"), indent=1)
np.save(os.path.splitext(sys.argv[7])[0] + "_E.npy", E) if len(sys.argv) > 7 else None
