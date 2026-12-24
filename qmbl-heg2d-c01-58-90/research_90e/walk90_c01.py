"""C-01 90e rs=30 checkpointed all-electron Metropolis walk of baseline (PR #152) or baseline+layers.
usage: walk90_c01.py tag outdir start nchains seed [sweeps_per_block] [step]
 tag: base | frozen_half | frozen | stack | stack_half | stack_nocrowd
 start: cont (continue walk90_all_base final walkers) | uniform | compressed (triangular lattice squeezed by c=0.25 about centre)
        | crystal (triangular lattice, jitter 3 bohr)
Checkpoint every block: walkers, RNG state, sweep count, per-chain log|psi| (sampling state and baseline), samples.
Diagnostics per block: mean log|psi| of sampling state and baseline, min nn distance, cluster count (r<25 bohr)."""
import sys, os, time, pickle, resource
try: open('/proc/self/oom_score_adj', 'w').write('1000')
except Exception: pass
sys.path.insert(0, '/workspace/c01_58_90')
import numpy as np, jax, jax.numpy as jnp
from common import baseline
import energy_defs
n = 90
tag, out, start, nch, seed = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
blk = int(sys.argv[6]) if len(sys.argv) > 6 else 10
step = float(sys.argv[7]) if len(sys.argv) > 7 else 1.2
la, cell, ew, fn, params = baseline(n)
L = float(cell.A[0, 0])
lpb = jax.jit(jax.vmap(lambda x: la(x)[0]))
if tag == 'base':
    lps = lpb
else:
    F = energy_defs.make_F(n, tag)
    lps = jax.jit(jax.vmap(lambda x: la(x)[0] + F(x)))
os.makedirs(out, exist_ok=True)
ck = os.path.join(out, 'ckpt.pkl')

def lattice():
    nx, ny = 9, 10
    return np.array([[(i + 0.5 * (j % 2)) / nx, j / ny] for j in range(ny) for i in range(nx)]) * L

def init(rng):
    if start == 'cont':
        S = np.load('/workspace/c01_58_90/walk90_all_base/samples.npz')
        X = S['X'][-1].copy()
        if nch != len(X): X = X[:nch]
    elif start == 'uniform':
        X = rng.uniform(0, L, (nch, n * 2))
    elif start in ('compressed', 'crystal'):
        P0 = lattice(); c = 0.25 if start == 'compressed' else 1.0
        Xs = []
        for k in range(nch):
            P = P0.copy()
            if c != 1.0:
                ctr = np.array([L / 2, L / 2]); P = ctr + c * (P - ctr)
            else:
                P = P + rng.normal(0, 3.0, P.shape)
            P = P + rng.uniform(0, L, 2)
            Xs.append(P.ravel() % L)
        X = np.array(Xs)
    else:
        raise ValueError(start)
    return X

if os.path.exists(ck):
    st = pickle.load(open(ck, 'rb')); print('resume block', st['block'], 'sweeps', st['sweeps'], flush=True)
else:
    rng = np.random.default_rng(seed)
    X = init(rng)
    st = dict(rng=rng.bit_generator.state, X=X, lps=np.asarray(lps(jnp.asarray(X))), block=0, sweeps=0,
              samples=[], lp_s=[], lp_b=[], diag=[], step=step, tag=tag, start=start)
rng = np.random.default_rng(); rng.bit_generator.state = st['rng']

def diag(X):
    mnn, ncl = [], []
    for x in X:
        P = x.reshape(n, 2); d = P[:, None] - P[None]; d = d - L * np.round(d / L); r = np.sqrt((d ** 2).sum(-1))
        np.fill_diagonal(r, 1e9); mnn.append(r.min())
        # clusters: connected components with edges r < 25 bohr
        adj = r < 25.0; lab = -np.ones(n, int); k = 0
        for i in range(n):
            if lab[i] >= 0: continue
            stack = [i]; lab[i] = k
            while stack:
                j = stack.pop()
                for q in np.where(adj[j] & (lab < 0))[0]: lab[q] = k; stack.append(q)
            k += 1
        ncl.append(k)
    return dict(min_nn=float(np.min(mnn)), mean_min_nn=float(np.mean(mnn)), mean_clusters=float(np.mean(ncl)))

def save():
    st['rng'] = rng.bit_generator.state
    pickle.dump(st, open(ck + '.tmp', 'wb')); os.replace(ck + '.tmp', ck)

def sweep():
    X = st['X']; l0 = st['lps']; acc = 0
    for s in range(blk):
        prop = (X + rng.normal(0, st['step'], X.shape)) % L
        l1 = np.asarray(lps(jnp.asarray(prop)))
        a = np.log(rng.uniform(size=len(X))) < 2 * (l1 - l0)
        X = X.copy(); X[a] = prop[a]; l0 = l0.copy(); l0[a] = l1[a]; acc += a.sum()
    st['X'] = X; st['lps'] = l0; st['sweeps'] += blk
    return acc / (blk * len(X))

t0 = time.time()
MAXB = int(os.environ.get("MAXBLOCKS", "100000"))
while st['block'] < MAXB:
    a = sweep(); st['block'] += 1
    lb = np.asarray(lpb(jnp.asarray(st['X'])))
    dg = diag(st['X'])
    st['samples'].append(st['X'].copy()); st['lp_s'].append(np.array(st['lps'])); st['lp_b'].append(lb); st['diag'].append(dg)
    save()
    np.savez(os.path.join(out, 'samples.npz'), X=np.array(st['samples']), lp_s=np.array(st['lp_s']), lp_b=np.array(st['lp_b']))
    print('block', st['block'], 'sweeps', st['sweeps'], 'acc', round(a, 3), 'lps', round(float(np.mean(st['lps'])), 2),
          'lpb', round(float(np.mean(lb)), 2), 'lpb_min', round(float(lb.min()), 1), 'nn', round(dg['mean_min_nn'], 1),
          'minnn', round(dg['min_nn'], 1), 'ncl', round(dg['mean_clusters'], 1),
          'rss_mb', round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024), 'sec', round(time.time() - t0), flush=True)
