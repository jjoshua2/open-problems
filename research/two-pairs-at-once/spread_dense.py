"""python spread_dense.py STATE.npz N : relative spread of the pair factor q = 1 + x on psi^2 / q^2, own sampling"""
import os, sys, json
os.environ['XLA_FLAGS'] = '--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1'; os.environ['JAX_PLATFORMS'] = 'cpu'
HERE = '/home/user/open-problems/qmbl-heg2d-pair-motion'; sys.path[:0] = [HERE + '/train', HERE]
from vmc import *
from engine import Engine
import jax, state
s = dict(np.load(sys.argv[1], allow_pickle=True)); kw = json.loads(str(s['cfg'])); c = make_cfg(**kw)
p = {k[2:]: np.asarray(v, float) for k, v in s.items() if k.startswith('p_')}
keys = [str(k) for k in s['keys']] if 'keys' in s else None
if keys and 'avg' in s: p = unflat(s['avg'], p, keys)
E = Engine(c, p); M = int(sys.argv[2]); n = c.n
x = np.resize(s['x'], (max(M, 256), s['x'].shape[1])); mc = float(s['mc'])
x, a = E.sample(p, x, mc, 60 if n < 100 else 25, 25 * (5 / c.rs) ** 1.55, 7, 0.0)
x = x[:M]
f = state.build(dict(params=dict(N_up=c.nup, N_dn=n - c.nup, rs=c.rs)))
no = {k: v for k, v in p.items() if k not in ('f0', 'f2', 'e0', 'e2', 'ex', 'cl', 'cq')}
pm = {k: v for k, v in p.items() if k not in ('cl', 'cq')}
def ev(q):
    g = jax.jit(lambda y: f(q, y)); o = [g(jax.numpy.asarray(x[i : i + 8])) for i in range(0, len(x) // 8 * 8, 8)]
    return np.concatenate([np.asarray(a) for a, _ in o]), np.concatenate([np.asarray(b) for _, b in o])
A, N, P = ev(p), ev(no), ev(pm)
q = A[0] * N[0] * np.exp(A[1] - N[1]); qp = P[0] * N[0] * np.exp(P[1] - N[1]); y = q - qp; z = qp - 1
w = 1 / q**2; w /= w.sum(); m = w @ q
rel = lambda v: np.sqrt(max(0, w @ v**2 - (w @ v) ** 2)) / abs(m)
print(f'{sys.argv[1].split("/")[-1]:14s} n {n} rs {c.rs} samples {len(q)} acc {a:.2f} | mean q {m:7.3f} pair motion {w @ z:7.3f} lifts {w @ y:7.3f} | relative spread: all {rel(q):.3f}, pair motion {rel(z):.3f}, lifts {rel(y):.3f} | largest weight {w.max():.3f} | quartiles {np.percentile(q, 25):.3f} {np.percentile(q, 50):.3f} {np.percentile(q, 75):.3f}', flush=True)
