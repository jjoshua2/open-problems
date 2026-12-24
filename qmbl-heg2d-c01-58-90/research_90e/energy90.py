"""90e local energies on baseline-walk samples, strided across workers.
Parent kinetic: T_lap by central FD of log|psi| (h=1e-3) and T_grad = 1/2|grad log|psi||^2.
Layer correction exact (dT = -1/2 (lap F + 2 grad0.grad F + |grad F|^2)); for the gradient estimator
the layer adds +1/2 (2 grad0.grad F + |grad F|^2).
usage: energy90.py walk_samples.npz out_prefix worker nworkers tags [max_samples]"""
import sys, os, time, json
sys.path.insert(0, '/workspace/c01_58_90')
import numpy as np, jax, jax.numpy as jnp
from common import baseline
import energy_defs

n = 90
sf = sys.argv[1]; out = sys.argv[2]; wid = int(sys.argv[3]); nw = int(sys.argv[4]); tags = sys.argv[5].split(',')
maxs = int(sys.argv[6]) if len(sys.argv) > 6 else 10**9
la, cell, ew, fn, params = baseline(n)
f0 = lambda X: la(X)[0]
g0 = jax.jit(jax.grad(f0)); fb = jax.jit(jax.vmap(f0))
D = n * 2; I = jnp.eye(D); chunk = 6
def lap_fd(x, h=1e-3):
    f00 = f0(x)
    def body(k, acc):
        Ek = jax.lax.dynamic_slice(I, (k * chunk, 0), (chunk, D))
        vp = fb(x[None] + h * Ek); vm = fb(x[None] - h * Ek)
        return acc + jnp.sum(vp + vm - 2 * f00)
    return jax.lax.fori_loop(0, D // chunk, body, 0.0) / h ** 2
lap_fd = jax.jit(lap_fd)
pe = jax.jit(ew.energy_fn(n))
def derivs(F):
    g = jax.grad(F)
    def lap(x):
        def hd(i):
            e = jnp.zeros_like(x).at[i].set(1.0)
            return jax.jvp(g, (x,), (e,))[1][i]
        return jnp.sum(jax.lax.map(hd, jnp.arange(x.size)))
    return jax.jit(g), jax.jit(lap), jax.jit(F)
Fd = {t: derivs(energy_defs.make_F(n, t)) for t in tags}
S = np.load(sf); Xs = S['X']; nb, nch = Xs.shape[:2]
# order: round-robin over blocks so partial results cover all blocks
flat = [(b, c) for c in range(nch) for b in range(nb)]
mine = [bc for i, bc in enumerate(flat) if i % nw == wid]
done = set()
for w in range(nw):
    p = f'{out}.w{w}.jsonl'
    if os.path.exists(p):
        for line in open(p):
            try: r = json.loads(line); done.add((r['b'], r['c']))
            except Exception: pass
myout = f'{out}.w{wid}.jsonl'
cnt = 0
for b, c in mine:
    if (b, c) in done: continue
    if cnt >= maxs: break
    x = jnp.asarray(Xs[b, c]); t = time.time()
    g = g0(x); lf = float(lap_fd(x)); V = float(pe(x)); gg0 = float(g @ g)
    T0 = -0.5 * (lf + gg0); Tg0 = 0.5 * gg0
    r = dict(b=b, c=c, lp0=float(f0(x)), E0=(T0 + V) / n * 1e6, T0=T0 / n * 1e6, Tg0=Tg0 / n * 1e6, V=V / n * 1e6)
    for t_, (gg, ll, ff) in Fd.items():
        gF = gg(x); lF = float(ll(x)); ggF = float(g @ gF); gFF = float(gF @ gF)
        dT = -0.5 * (lF + 2 * ggF + gFF)
        dTg = 0.5 * (2 * ggF + gFF)
        r['F_' + t_] = float(ff(x)); r['E_' + t_] = (T0 + dT + V) / n * 1e6
        r['Eg_' + t_] = (Tg0 + dTg + V) / n * 1e6
        r['dT_' + t_] = dT / n * 1e6
    r['Eg0'] = (Tg0 + V) / n * 1e6
    r['sec'] = time.time() - t
    with open(myout, 'a') as fh: fh.write(json.dumps(r) + '\n')
    cnt += 1
    print(wid, b, c, 'E0', round(r['E0'], 2), 'Eg0', round(r['Eg0'], 2), {t_: round(r['E_' + t_], 2) for t_ in Fd}, 'sec', round(r['sec'], 1), flush=True)
print('worker done', wid, flush=True)
