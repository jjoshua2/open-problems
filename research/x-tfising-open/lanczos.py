#!/usr/bin/env python3
"""Lanczos steps in the Krylov space span{psi, H psi, H^2 psi} of a trained positive TFIsing state, moments sampled from |psi|^2.
python lanczos.py STATE.npz SEED [--chains 256 --burn 512 --n 32 --gap 2 --order 2]
Moments <H^k> from |psi|^2 samples: <H^2> = mean E_loc^2 is not used; instead q(s) = (H^2 psi)(s)/psi(s), w(s) = (H^3 psi)(s)/psi(s),
<H^2> = mean q, <H^3> = mean E_loc q, <H^4> = mean q^2, <H^5> = mean q w.  Jackknife over chains for errors."""
import argparse, json, os, sys, time, math, itertools
os.environ.setdefault('OMP_NUM_THREADS', '1'); os.environ.setdefault('JAX_PLATFORMS', 'cpu')
ap = argparse.ArgumentParser(); ap.add_argument('state'); ap.add_argument('seed', type=int); ap.add_argument('--chains', type=int, default=256)
ap.add_argument('--burn', type=int, default=512); ap.add_argument('--n', type=int, default=32); ap.add_argument('--gap', type=int, default=2)
ap.add_argument('--order', type=int, default=1); ap.add_argument('--listed', type=float); ap.add_argument('--lsigma', type=float, default=0.0); ap.add_argument('--out')
a = ap.parse_args()
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import numpy as np, vmcc, jax, jax.numpy as jnp, scipy.linalg as sla
jax.config.update('jax_enable_x64', True)
z = np.load(a.state); L, h = int(z['L']), float(z['h']); per = 'per' in z and bool(z['per']); g = vmcc.Geo(L, int(z['K']), 10 ** 6, per=per); st = vmcc.State(g, vmcc.params(z, g))
N = g.N
if per:
    import state_p as SP; lp = SP.build({'boundary': 'P', 'n_sites': N}); P = SP.load_params(a.state)
else:
    import state as SO; lp = SO.build({'boundary': 'O', 'n_sites': N}); P = SO.load_params(a.state)
logpsi = jax.jit(lambda x: lp(P, x.astype(jnp.float64)))
def subsets(k):
    if k == 0: return np.zeros((1, 0), int)
    return np.array(list(itertools.combinations(range(N), k)), int)
S0, S1, S2 = subsets(0), subsets(1), subsets(2); S3 = subsets(3) if a.order >= 2 else None
def configs(x, S):
    Y = np.repeat(x[None], len(S), 0)
    for c in range(S.shape[1]): Y[np.arange(len(S)), S[:, c]] *= -1
    return Y
# index maps: for a set A and site i, A xor {i}
def xor_index(S, k):
    key = {tuple(sorted(t)): n for n, t in enumerate(map(tuple, S))}
    M = np.zeros((len(S), N), int)
    for n, t in enumerate(map(list, S)):
        for i in range(N):
            u = tuple(sorted(set(t) ^ {i})); M[n, i] = key[u]
    return M
key0 = 0
idx1_to = {}
D2 = {tuple(t): n for n, t in enumerate(map(tuple, S2))}
M1 = np.zeros((N, N), int)      # M1[i, j]: configuration s xor {i} xor {j}: j==i -> base (0); else double
for i in range(N):
    for j in range(N): M1[i, j] = 0 if i == j else D2[tuple(sorted((i, j)))]
if a.order >= 2:
    D3 = {tuple(t): n for n, t in enumerate(map(tuple, S3))}
    M2 = np.zeros((len(S2), N), int)   # double (i,j) xor {k}: -> triple, single or ...
    for n, t in enumerate(map(tuple, S2)):
        for k in range(N):
            u = tuple(sorted(set(t) ^ {k}))
            M2[n, k] = (u[0] if len(u) == 1 else (N + D3[u]))
zz_cache = {}
def diag_of(x, S):
    Y = configs(x, S); ed = g.ed
    return -np.sum(Y[:, ed[:, 0]] * Y[:, ed[:, 1]], 1)
DIAG1 = None
def per_sample(x):
    global DIAG1
    x = x.astype(np.int8)
    l0 = float(logpsi(jnp.asarray(x[None]))[0])
    C1 = configs(x, S1); l1 = np.asarray(logpsi(jnp.asarray(C1)))
    C2 = configs(x, S2); l2 = np.concatenate([np.asarray(logpsi(jnp.asarray(C2[c:c + 4096]))) for c in range(0, len(C2), 4096)])
    DIAG1 = diag_of(x, S1); DIAG2 = diag_of(x, S2); DIAG0 = diag_of(x, S0)
    r1 = np.exp(l1 - l0)                      # psi(s^i)/psi(s)
    e0 = DIAG0[0] - h * r1.sum()
    # E_loc at single flips i: neighbours are s^i^j, ratio psi(s^i^j)/psi(s^i)
    L1all = np.concatenate([[l0], l1, l2])     # 0 base, 1..N singles, N+1.. doubles
    e1 = np.empty(N)
    for i in range(N):
        nb = L1all[np.where(np.arange(N) == i, 0, 1 + N + M1[i])]
        e1[i] = DIAG1[i] - h * np.exp(nb - l1[i]).sum()
    q0 = DIAG0[0] * e0 - h * (r1 * e1).sum()
    if a.order < 2: return e0, q0, 0.0
    C3 = configs(x, S3); l3 = np.concatenate([np.asarray(logpsi(jnp.asarray(C3[c:c + 8192]))) for c in range(0, len(C3), 8192)])
    L2all = np.concatenate([l1, l3])           # index u[0] -> l1, N + triple -> l3
    DIAG3 = diag_of(x, S3)
    e2 = np.empty(len(S2))
    for n in range(len(S2)):
        e2[n] = DIAG2[n] - h * np.exp(L2all[M2[n]] - l2[n]).sum()
    # q at single flip i: diag(s^i) E(s^i) - h sum_j ratio psi(s^i^j)/psi(s^i) * E(s^i^j)
    Eall = np.concatenate([[e0], e2])          # 0 base, 1+double
    q1 = np.empty(N)
    for i in range(N):
        js = np.arange(N); idx = np.where(js == i, 0, 1 + M1[i])
        nb = L1all[np.where(js == i, 0, 1 + N + M1[i])]
        q1[i] = DIAG1[i] * e1[i] - h * (np.exp(nb - l1[i]) * Eall[idx]).sum()
    w0 = DIAG0[0] * q0 - h * (r1 * q1).sum()
    return e0, q0, w0
rng = np.random.default_rng(a.seed)
X = rng.choice(np.array([-1, 1], np.int8), (a.chains, N)); S = rng.integers(1, 2 ** 63, a.chains, dtype=np.uint64); t0 = time.time()
st.sweep(X, S, a.burn)
EE, QQ, WW = [], [], []; chk = 0.0
for k in range(a.n):
    st.sweep(X, S, a.gap); ek = st.eloc(X, h); row = [per_sample(X[c]) for c in range(a.chains)]
    e = np.array([r[0] for r in row]); chk = max(chk, float(np.abs(e - ek).max()))
    EE.append(e); QQ.append(np.array([r[1] for r in row])); WW.append(np.array([r[2] for r in row]))
    print(f'step {k+1} E {np.mean(EE):.6f} t {time.time()-t0:.0f}', flush=True)
EE, QQ, WW = np.array(EE), np.array(QQ), np.array(WW)
def krylov(e, q, w):
    E0 = e.mean(); H2 = q.mean(); H3 = (e * q).mean()
    A = H2 - E0 ** 2; b = H3 - 3 * E0 * H2 + 2 * E0 ** 3
    M = np.array([[E0, math.sqrt(A)], [math.sqrt(A), E0 + b / A]])
    ev, V = np.linalg.eigh(M); c1 = V[:, 0]
    res = dict(lanczos1=float(ev[0]), coef1=[float(c1[0]), float(c1[1] / math.sqrt(A))])   # psi' = c0 psi + c1 (H psi)
    if a.order >= 2:
        H4 = (q * q).mean(); H5 = (q * w).mean(); mom = [1.0, E0, H2, H3, H4, H5]
        Sm = np.array([[mom[i + j] for j in range(3)] for i in range(3)]); Hm = np.array([[mom[i + j + 1] for j in range(3)] for i in range(3)])
        ev, V = sla.eigh(Hm, Sm); res['lanczos2'] = float(ev[0]); res['coef2'] = [float(v) for v in V[:, 0]]   # psi' = c0 psi + c1 H psi + c2 H^2 psi
    res['H2'] = float(H2); res['H3'] = float(H3)
    return res
e, q, w = EE.ravel(), QQ.ravel(), WW.ravel()
out = dict(state=a.state, seed=a.seed, n=int(e.size), chains=a.chains, E=float(e.mean()), var=float(q.mean() - e.mean() ** 2), eloc_check_max=chk)
out.update(krylov(e, q, w))
ch = a.chains; jk = {k: [] for k in ('E', 'lanczos1', 'lanczos2')}
for c in range(ch):
    m = np.ones(ch, bool); m[c] = False
    rr = krylov(EE[:, m].ravel(), QQ[:, m].ravel(), WW[:, m].ravel()); jk['E'].append(EE[:, m].mean()); jk['lanczos1'].append(rr['lanczos1'])
    if a.order >= 2: jk['lanczos2'].append(rr['lanczos2'])
for k, v in jk.items():
    if v: v = np.array(v); out['sigma_' + k] = float(math.sqrt((ch - 1) / ch * ((v - v.mean()) ** 2).sum()))
out['wall_s'] = round(time.time() - t0)
if a.listed is not None:
    out['listed'] = a.listed
    for k in ('E', 'lanczos1', 'lanczos2'):
        if k in out: out['z_comb_' + k] = (out[k] - a.listed) / math.hypot(out['sigma_' + k], a.lsigma)
print(json.dumps(out), flush=True); a.out and json.dump(out, open(a.out, 'w'))
