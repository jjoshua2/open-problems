"""how strongly the bracket 1 + x varies, and which of its two sums does it:  python spread.py WALKERS state.npz ...
weights 1/(1+x)^2 turn the walkers into samples of the state without x"""
import json, sys
import numpy as np
from vmc import *

n = int(sys.argv[1])
PAIR = ('f0', 'f2', 'e0', 'e2')
for f in sys.argv[2:]:
    z = np.load(f.split('@')[0], allow_pickle=True)
    c = make_cfg(**json.loads(str(z['cfg'])))
    pre = 'avg_' if '@avg' in f and 'avg_u' in z.files else 'p_'
    p = {k[len(pre):]: jnp.asarray(z[k]) for k in z.files if k.startswith(pre)}
    m = Model(c)
    zero = lambda ks: {**p, **{k: 0 * p[k] for k in ks if k in p}}
    q = [p, zero(PAIR + ('cl',)), zero(('cl',)), zero(PAIR)]
    go = jax.jit(jax.vmap(lambda x: tuple(m.logpsi(a, x) for a in q)))
    o = [go(jnp.asarray(z['x'][i:i + 256])) for i in range(0, n, 256)]
    s, l = (np.stack([np.concatenate([np.asarray(b[k][j]) for b in o]) for k in range(4)]) for j in (0, 1))
    B = (s * s[1] * np.exp(l - l[1])).astype(float)
    w = 1 / B[0] ** 2
    w[w > np.quantile(w, .998)] = np.quantile(w, .998)
    w /= w.sum()
    av = lambda a: (w * a).sum()
    m0 = av(B[0])
    out = [np.sqrt(av((b - av(b)) ** 2)) / m0 for b in (B[0], B[2], B[3])]
    print(f.split('/')[-1], c.n, 'rs', c.rs, 'mean bracket %.3f, relative spread: all %.3f pairs %.3f lifts %.3f' % (m0, *out), 'sign changed %.4f' % av(B[0] < 0), 'overlap^2 with the state without x %.3f' % (av(B[0]) ** 2 / av(B[0] ** 2)), flush=True)
