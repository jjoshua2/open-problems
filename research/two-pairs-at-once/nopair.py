"""python nopair.py TRAIN.npz WALKERS ROUNDS : energy of the state with and without its pair factor, everything else unchanged"""
import os, sys, json
HERE = '/home/user/open-problems/qmbl-heg2d-pair-motion'; sys.path[:0] = [HERE + '/train', HERE]
from vmc import *
from engine import Engine
s = dict(np.load(sys.argv[1], allow_pickle=True)); kw = json.loads(str(s['cfg'])); c = make_cfg(**kw)
p = {k[2:]: np.asarray(v, float) for k, v in s.items() if k.startswith('p_')}
p = unflat(s['avg'], p, [str(k) for k in s['keys']]); M, R = int(sys.argv[2]), int(sys.argv[3]); n = c.n; mc = float(s['mc']); cap2 = 25 * (5 / c.rs) ** 1.55
out = []
for name, q in (('with', p), ('without', {k: v * 0 if k in ('f0', 'f2', 'e0', 'e2', 'ex', 'cl', 'cq') else v for k, v in p.items()})):
    E = Engine(c, q); x = np.resize(s['x'], (M, s['x'].shape[1])); e = []
    x, _ = E.sample(q, x, mc, 40, cap2, 3, 0.0)
    for r in range(R):
        x, a = E.sample(q, x, mc, 12, cap2, 11 + r, 0.0); e.append(E.energy(q, x)[0])
    e = np.array(e); d = np.median(e); b = np.median(abs(e - d)); e = np.clip(e, d - 30 * b, d + 30 * b); m = e.mean(0); out.append((np.mean(e) / n * 1e6, m.std() / np.sqrt(M) / n * 1e6))
    print(name, '%.1f +- %.1f' % out[-1], flush=True)
print(sys.argv[1].split('/')[-2], n, c.rs, 'pair factor worth %.1f +- %.1f' % (out[1][0] - out[0][0], np.hypot(out[0][1], out[1][1])), flush=True)
