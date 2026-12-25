# mean and spread of the pair factor q = 1 + x on stored samples of psi^2
import os, sys, glob, json
os.environ['XLA_FLAGS'] = '--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1'
os.environ['JAX_PLATFORMS'] = 'cpu'
import jax, jax.numpy as jnp, numpy as np
jax.config.update('jax_enable_x64', True)
sys.path.insert(0, '/home/user/open-problems/qmbl-heg2d-pair-motion')
import state
D = '/home/user/qmbl-data/qmbl/data/HEG2D/'
F, inst, m = sys.argv[1], sys.argv[2], int(sys.argv[3])
p = dict(np.load(F + '/params.npz'))
p.pop('spin0', None)
f = state.build(json.load(open(D + inst + '.json')))
n = int(inst.split('_')[1])
fs = sorted(glob.glob(F + '/score1.json.blocks/smp_*.npz')) or sorted(glob.glob(F + '/score1.json.blocks/*.npz'))
xs = []
for g in fs[:: max(1, len(fs) // 16)]:
    z = np.load(g)
    k = 'x' if 'x' in z.files else [k for k in z.files if z[k].ndim == 2 and z[k].shape[1] == 2 * n][0]
    xs.append(z[k])
xs = np.concatenate(xs); xs = xs[:: max(1, len(xs) // m)][:m]
no = {k: v for k, v in p.items() if k not in ('f0', 'f2', 'e0', 'e2', 'ex', 'cl', 'cq')}
pm = {k: v for k, v in p.items() if k not in ('cl', 'cq')}
g = {w: jax.jit(lambda y, q=q: f(q, y)) for w, q in (('all', p), ('no', no), ('pm', pm))}
out = {w: [np.asarray(a) for a in zip(*[g[w](jnp.asarray(xs[i : i + 8])) for i in range(0, len(xs), 8)])] if 0 else None for w in g}
def ev(w):
    s, l = [], []
    for i in range(0, len(xs) // 8 * 8, 8):
        a, b = g[w](jnp.asarray(xs[i : i + 8])); s.append(np.asarray(a)); l.append(np.asarray(b))
    return np.concatenate(s), np.concatenate(l)
A, N, P = ev('all'), ev('no'), ev('pm')
q = A[0] * N[0] * np.exp(A[1] - N[1]); qp = P[0] * N[0] * np.exp(P[1] - N[1])
x, y = qp - 1, q - qp
w = 1 / q**2; w /= w.sum()  # from psi^2 to the state without the pair factor
av = lambda v: np.sum(w * v)
m0 = av(q)
rel = lambda v: np.sqrt(max(0, av(v * v) - av(v) ** 2)) / abs(m0)
np.savez(F.rstrip('/').split('/')[-1] + '_q.npz', q=q, pm=x, li=y, la0=N[1])
print(f'{F.split("/")[-1]:8s} {inst:24s} n {len(q):4d} | on psi0^2: mean q {m0:7.3f}, pair motion {av(x):7.3f}, lifts {av(y):7.3f} | relative spread: all {rel(q):.3f}, pair motion {rel(x):.3f}, lifts {rel(y):.3f} | largest weight {w.max():.3f} | bulk (quartiles of q on psi^2) {np.percentile(q,25):.3f} {np.percentile(q,50):.3f} {np.percentile(q,75):.3f}', flush=True)
