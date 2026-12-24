"""Compression audit for a 3D electron-gas state: official gate + deeper squeezes + trap test + uniform starts.
Usage: caudit.py <instance.json> <state.py> <params.npz> <seed> <out.json>"""
import sys, json, math, importlib.util, time
sys.path.insert(0, '/home/claude/verifier')
import jax, jax.numpy as jnp, numpy as np
jax.config.update('jax_enable_x64', True)
from qrec_verify import continuum as C
inst = json.load(open(sys.argv[1])); seed = int(sys.argv[4]); out = sys.argv[5]
sp = importlib.util.spec_from_file_location('st', sys.argv[2]); st = importlib.util.module_from_spec(sp); sp.loader.exec_module(st)
P = {k: jnp.asarray(v) for k, v in np.load(sys.argv[3]).items()}
f = st.build(inst)
cell = C.cell_from_instance(inst); n, d = cell.n, cell.dim; A = np.asarray(cell.A); Ai = np.linalg.inv(A)
as_l = lambda x: C.as_logpsi(f(P, x))
lp = jax.jit(as_l); la_ = lambda x: jnp.real(as_l(x))
el = jax.jit(C.local_energy_fn(lambda v, x: f(v, x), P, cell, C.Ewald.build(cell.A))) if False else None
def L(x):
    x = np.asarray(x).reshape(len(x), -1)
    return np.concatenate([np.asarray(jnp.real(lp(jnp.asarray(x[i:i+512])))) for i in range(0, len(x), 512)])
@jax.jit
def run(key, x, la, step):
    def body(c, k):
        x, la = c; a, b = jax.random.split(k)
        y = C._wrap_positions(x + step*jax.random.normal(a, x.shape), jnp.asarray(A), jnp.asarray(Ai), n, d)
        lb = la_(y); acc = jnp.log(jax.random.uniform(b, la.shape)) < 2*(lb-la)
        return (jnp.where(acc[:, None], y, x), jnp.where(acc, lb, la)), acc
    (x, la), acc = jax.lax.scan(body, (x, la), jax.random.split(key, 50)); return x, la, acc.mean()
def walk(x, step, nm, key, tune):
    x = jnp.asarray(x); la = la_(x)
    for i in range(nm//50):
        key, k = jax.random.split(key); x, la, a = run(k, x, la, step)
        if tune: step *= float(np.exp(float(a)-.5))
    return np.asarray(x), step, float(a), key
t0 = time.time(); rng = np.random.default_rng([seed, 1]); key = jax.random.PRNGKey(seed)
sc = float(np.mean(np.linalg.norm(A, axis=1)))/n**(1/d)
nc = 64
uni = (rng.random((nc, n, d)) @ A).reshape(nc, -1)
x, step, acc, key = walk(uni, .3*sc/2, 1600, key, True)
keep = []
for _ in range(16):
    x, _, acc, key = walk(x, step, 50, key, False); keep.append(x)
X = np.stack(keep, 1); res = {'params': sys.argv[3], 'seed': seed, 'chains': nc, 'step': step, 'acc': acc, 'burn_s': time.time()-t0}
g = C.compression_gate(lp, X, n, d, cell=cell, seed=seed); res['official_gate'] = g
fl = X.reshape(-1, n, d); base = L(fl); fr = fl@Ai; fr -= np.floor(fr)
def B(y, lj): return 2*(L(y)-base)+lj
scan = {}
for c in (.99,.95,.9,.85,.8,.7,.6,.5,.4,.3,.25,.2,.17,.14,.12,.1,.08,.05,.03):
    b = B((.5+c*(fr-.5))@A, n*d*math.log(c)); scan[c] = [float(b.max()), float(b.mean()), float((b>0).mean())]
res['uniform_scan_max_mean_fracpos'] = scan
def clus(idx, c):                       # squeeze a subset towards its first electron, nearest images
    y = fl.copy()
    for i in idx[1:]:
        dl = fr[:, i]-fr[:, idx[0]]; dl -= np.round(dl); y[:, i] = fl[:, idx[0]] + c*(dl@A)
    return y
sub = {}
for m in (2, 3, 4, 5, 7, 10):
    for c in (.7, .4, .2, .1, .05):
        tops = []
        for _ in range(3):
            idx = rng.choice(n, m, replace=False); tops.append(float(B(clus(idx, c), (m-1)*d*math.log(c)).max()))
        sub[f'{m}@{c}'] = max(tops)
for nm, idx in (('up', range(7)), ('dn', range(7, 14))):
    for c in (.7, .4, .2, .1): sub[f'{nm}@{c}'] = float(B(clus(list(idx), c), 6*d*math.log(c)).max())
res['cluster_max_B'] = sub
# trap test
tr = {}
for c in (.5, .14, .08):
    y0 = ((.5+c*(fr[::16][:32]-.5))@A).reshape(32, -1); l0 = L(y0)
    y, _, a, key = walk(y0, step*c*.7, 400, key, False); y, _, a, key = walk(y, step*.3, 1000, key, False); y, _, a, key = walk(y, step, 1000, key, False)
    l1 = L(y); lo = float(np.quantile(base, .001))-10
    tr[c] = {'start_logpsi_med': float(np.median(l0)), 'end_med': float(np.median(l1)), 'end_min': float(l1.min()), 'end_max': float(l1.max()), 'typical_med': float(np.median(base)), 'typical_max': float(base.max()), 'not_returned': int(((l1 < lo)|(l1 > base.max()+5)).sum()), 'acc': a}
res['trap'] = tr
u = rng.random((4096, n, d)); lu = L(u@A); ust = {}
for c in (.95, .85, .7, .5): 
    b = 2*(L((.5+c*(u-.5))@A)-lu)+n*d*math.log(c); ust[c] = [int((b>0).sum()), float(b.max())]
res['uniform_start_npos_max'] = ust; res['uniform_logpsi_max'] = float(lu.max()); res['wall_s'] = time.time()-t0
json.dump(res, open(out, 'w'), indent=1, default=float); print(json.dumps(res, default=float))
