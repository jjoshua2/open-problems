"""python knots.py STATE.npz [seconds] [seed]: tight clusters of 13 to 64 electrons (starts.py's kind) with plain moves of each walker's own step, then moves that only go uphill: how high does log psi of the ones that hold together get, against ordinary positions?
Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""
import sys
sys.path.insert(0, '.')
from train import *
s, inst, p = load(sys.argv[1]); limit = float(sys.argv[2]) if len(sys.argv) > 2 else 600; E = Engine(inst, p, 'double'); n, rs, c = E.n, E.rs, E.cell; r = np.random.default_rng(int(sys.argv[3]) if len(sys.argv) > 3 else 9)
ref = E.run(p, s['x'][:512], 0)[0]; m0, sd = ref.mean(), ref.std(); sizes = [13, 20, 26, 32, 48, 64]; N = 48
m = np.array([sizes[i % 6] for i in range(N)]); f = np.array([(0.4, 0.25)[(i // 6) % 2] for i in range(N)]); X = np.resize(s['x'], (N, n * 3)).reshape(N, n, 3) / rs
for i in range(N):
    o = X[i, r.integers(n)].copy(); d, r2 = c.nearest(X[i] - o, np); j = np.argsort(r2)[: m[i]]; X[i, j] = o + d[j] * f[i] + r.normal(size=(m[i], 3)) * 0.02
x = X.reshape(N, -1) * rs; l = E.run(p, x, 0)[0]; step = np.full(N, 0.02 * rs); T0 = time.time()
def nb(x): d = c.nearest(x.reshape(N, n, 1, 3) / rs - x.reshape(N, 1, n, 3) / rs, np)[1]; return ((d < 1.0).sum(-1) - 1).max(1)
def show(t):
    b, e = nb(x), E.energy(p, x)[0] / n * 1e6; o = np.argsort(-b)[:14]
    print('%s t %.0f: ordinary spread %.1f; walkers more than 5 spreads low %d; most crowded (size, squeeze, neighbours, log psi - mean, energy, step/rs):' % (t, time.time() - T0, sd, (l < m0 - 5 * sd).sum()), [(int(m[k]), float(f[k]), int(b[k]), round(float(l[k] - m0)), round(float(e[k])), round(float(step[k] / rs), 4)) for k in o], flush=True)
def go(limit, up):
    global x, l, step; t, k = time.time(), 0
    while time.time() - t < limit:
        got = np.zeros(N)
        for _ in range(20):
            y = x + step[:, None] * r.normal(size=x.shape); ln = E.run(p, y, 0)[0]; ok = (ln > l) if up else np.log(r.uniform(size=N)) < 2 * (ln - l); x, l = np.where(ok[:, None], y, x), np.where(ok, ln, l); got += ok / 20
        step = np.clip(step * np.exp(1.0 * (got - (0.25 if up else 0.4))), 1e-5 * rs, 0.3 * rs); k += 20
        if k % 400 == 0: show(('uphill ' if up else 'plain ') + str(k))
    show(('uphill ' if up else 'plain ') + str(k)); np.savez('knots.npz', x=x, l=l, m=m, f=f, ref=ref)
show('start'); go(limit * 0.6, False); go(limit * 0.4, True)
import json
k = l < m0 - 5 * sd; json.dump(dict(walkers=N, held=int(k.sum()), best=float((l[k] - m0).max()) if k.any() else None, spread=float(sd), by_size={int(z): int((k & (m == z)).sum()) for z in sizes}), open('knots_%d.json' % rs, 'w'), indent=1)
