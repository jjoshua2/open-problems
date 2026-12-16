# Extra safeguard probes for capped states (Grok Bot, 16 Dec 2026). Read-only on states.
# (a) Codex HEG2D-hierarchy/shapes.py maps (stripe, half, quarter, two clusters, one spin sector), t in .5...06, at two centre shifts,
#     volume term counts only compressed coordinates;  (b) spread vs squeezed (c=.14) chains with local Metropolis plus a
#     uniform-box proposal (exact full ratio) every 'uni' sweeps-of-100.
import argparse, json, os, sys, time
import numpy as np
sys.path.insert(0, '/workspace/hubbard/verifier')
import jax
jax.config.update('jax_enable_x64', True)
import jax.numpy as jnp
from qrec_verify import external as EX, continuum as CT
ap = argparse.ArgumentParser()
ap.add_argument('--dir'); ap.add_argument('--spec'); ap.add_argument('--params'); ap.add_argument('--inst'); ap.add_argument('--out')
ap.add_argument('--chains', type=int, default=8); ap.add_argument('--burn', type=int, default=800); ap.add_argument('--run', type=int, default=2400)
ap.add_argument('--uni', type=int, default=3); ap.add_argument('--seed', type=int, default=20261216)
a = ap.parse_args()
inst = json.load(open(a.inst)); params = os.path.abspath(a.params); os.chdir(a.dir)
t0 = time.time()
def log(*s): print(f'[{time.time()-t0:7.1f}s]', *s, flush=True)
cell = CT.cell_from_instance(inst); n = cell.n; L = float(cell.A[0, 0]); nup = int(inst['params']['N_up'])
st = EX.load_state('jax:' + a.spec, params, inst)
lpc = CT.logpsi_fn(st.model, st.variables)
lp = jax.jit(lambda x: jnp.real(lpc(x)))
rng = np.random.default_rng(a.seed)
def lpb(X, bs=16):
    return np.concatenate([np.asarray(lp(jnp.asarray(X[i:i + bs]))) for i in range(0, len(X), bs)])
def m2f(x):
    B = x.shape[0]; return (abs(np.exp(2j * np.pi * x.reshape(B, n, 2) / L).mean(1)) ** 2).mean(1)
def chains(x, steps, adapt, h, uni):
    B = x.shape[0]; l = lpb(x)
    @jax.jit
    def seg(x, l, h, noise, logu):
        def step(c, z):
            x, l, k = c
            y = (x + z[0] * h[:, None]) % L
            ly = lp(y); ok = z[1] < 2 * (ly - l)
            return (jnp.where(ok[:, None], y, x), jnp.where(ok, ly, l), k + ok), None
        return jax.lax.scan(step, (x, l, jnp.zeros(B)), (noise, logu))[0]
    hist = []; uacc = np.zeros(B, int); utry = 0
    for i in range(steps // 100):
        x, l, k = seg(jnp.asarray(x), jnp.asarray(l), jnp.asarray(h), rng.normal(size=(100, B, 2 * n)), np.log(rng.random((100, B))))
        x = np.asarray(x); l = np.asarray(l); acc = np.asarray(k) / 100
        if i < adapt: h = h * np.exp(0.8 * (acc - 0.4))
        if uni and i % uni == 0:
            y = rng.random((B, 2 * n)) * L; ly = lpb(y); ok = np.log(rng.random(B)) < 2 * (ly - l)
            x = np.where(ok[:, None], y, x); l = np.where(ok, ly, l); uacc += ok; utry += 1
        hist.append(dict(m2=m2f(x).tolist(), logpsi=l.tolist(), acc=acc.tolist()))
    return x, l, h, hist, uacc, utry
out = dict(instance=inst.get('instance_id'), n=n, spec=a.spec, params=params)
# ordinary configs
x0 = rng.random((a.chains, 2 * n)) * L
x, l, h, hist0, _, _ = chains(x0, a.burn, a.burn // 100 - 2, np.full(a.chains, 0.02 * L), 0)
log('ordinary: acc', np.round(hist0[-1]['acc'], 2).tolist(), 'm2 max', round(max(hist0[-1]['m2']), 5), 'logpsi mean', round(float(l.mean()), 2))
# (a) shapes
f = x.reshape(a.chains, n, 2) / L
t = np.array([.5, .32, .22, .16, .12, .09, .06]); sel = np.arange(n); shapes = {}
for shift_i, shift in enumerate([np.zeros(2), rng.random(2)]):
    fs = (f + shift) % 1.0
    base = lpb((fs * L).reshape(a.chains, -1))
    for name, mask, axis in [('stripe', sel < n, 1), ('half', sel % 2 == 0, 2), ('quarter', sel % 4 == 0, 2), ('two', sel < n, 2), ('spin', sel < nup, 2), ('spin_dn', sel >= nup, 2), ('all', sel < n, 2)]:
        if name in ('spin', 'spin_dn') and (nup == n or nup == 0): continue
        cen = np.full((n, 2), .5)
        if name == 'two': cen[:, 0] = np.where(sel % 2 == 0, .25, .75)
        Z = []
        for tt in t:
            y = fs.copy(); y[:, mask, :axis] = ((fs - cen) * tt + cen)[:, mask, :axis]
            v = lpb((y * L).reshape(a.chains, -1))
            Z.append(2 * (v - base) + axis * mask.sum() * np.log(tt))
        Z = np.array(Z); shapes[f'{name}_s{shift_i}'] = dict(max=float(Z.max()), per_t_max=Z.max(1).tolist())
smax = max(v['max'] for v in shapes.values())
log('shapes max B per shape', {k: round(v['max'], 1) for k, v in shapes.items()}, '| overall max', round(smax, 2))
out['shapes'] = shapes; out['shapes_max'] = smax
# (b) spread vs squeezed chains with uniform proposals
xc = L / 2 + (x - L / 2) * 0.14
xx = np.vstack([x, xc]); hh = np.concatenate([h, h * 0.14])
xx, ll, hh, hist, uacc, utry = chains(xx, a.run, int(a.run * 2 / 3) // 100, hh, a.uni)
tail = hist[-8:]; C = a.chains
m2 = np.array([q['m2'] for q in tail]).mean(0); lg = np.array([q['logpsi'] for q in tail]).mean(0); ac = np.array([q['acc'] for q in tail]).mean(0)
first_m2_sq = np.array(hist[0]['m2'][C:])
out['chains'] = dict(spread=dict(m2=m2[:C].tolist(), logpsi=lg[:C].tolist(), acc=ac[:C].tolist(), uni_acc=uacc[:C].tolist()),
                     squeezed=dict(m2=m2[C:].tolist(), logpsi=lg[C:].tolist(), acc=ac[C:].tolist(), uni_acc=uacc[C:].tolist(), m2_after_first_100=first_m2_sq.tolist()), uni_tries=utry)
log('chains: spread m2', round(float(m2[:C].mean()), 5), 'logpsi', round(float(lg[:C].mean()), 2), 'uni acc', uacc[:C].tolist(),
    '| squeezed m2', np.round(m2[C:], 5).tolist(), 'logpsi', np.round(lg[C:], 1).tolist(), 'uni acc', uacc[C:].tolist(), 'of', utry,
    '| squeezed m2 after first 100', np.round(first_m2_sq, 3).tolist())
ok_shapes = smax < 0; ok_chains = bool(m2[C:].max() < 0.01 and abs(lg[C:].mean() - lg[:C].mean()) < 10)
out['pass'] = dict(shapes=bool(ok_shapes), chains=ok_chains, all=bool(ok_shapes and ok_chains))
out['seconds'] = time.time() - t0
json.dump(out, open(a.out, 'w'))
log('PASS' if out['pass']['all'] else 'FAIL', out['pass'])
