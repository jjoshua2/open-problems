import sys, time, resource, numpy as np
sys.path.insert(0, '/workspace/hubbard/verifier-rs26')
sys.path.insert(0, '/workspace/x_heis_kse/work/research/x-heis-kagome-shuriken-ech/prior/second')
import pair
from qrec_verify import hamiltonians as H, instance as I
t0 = time.time()
lat = H.spin_lattice(I.load('Heisenberg/shuriken_24_P'))
bonds = [(int(i), int(j)) for i, j, *_ in lat['nn']]
N = 24
# our cluster builder
sys.path.insert(0, '/workspace/x_heis_kse/work/research/x-heis-kagome-shuriken-ech/prior')
import opt
Nc, ob, cells, nb = opt.cluster('shuriken', (2, 2))
vb = set(tuple(sorted(b)) for b in bonds); cb = set(tuple(sorted(b)) for b in ob)
print('N', Nc, 'verifier bonds', len(vb), 'ours', len(cb), 'equal', vb == cb, flush=True)
bits = np.arange(1 << N, dtype=np.int64)
pc = np.zeros(1 << N, np.int8)
for i in range(N): pc += ((bits >> i) & 1).astype(np.int8)
sel = np.nonzero(pc == N // 2)[0]
states = bits[sel]
index = np.full(1 << N, -1, np.int32); index[states] = np.arange(len(states))
D = len(states); print('dim', D, flush=True)
diag = np.zeros(D)
for i, j in bonds:
    same = ((states >> i) & 1) == ((states >> j) & 1)
    diag += np.where(same, 0.25, -0.25)
from scipy.sparse import coo_matrix
rows = [np.arange(D)]; cols = [np.arange(D)]; vals = [diag]
for i, j in bonds:
    anti = ((states >> i) & 1) != ((states >> j) & 1)
    src = np.nonzero(anti)[0]
    dst = index[states[src] ^ (1 << i) ^ (1 << j)]
    rows.append(src); cols.append(dst); vals.append(np.full(len(src), 0.5))
Hm = coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(D, D)).tocsr()
del rows, cols, vals, bits, pc
print('built', round(time.time()-t0, 1), flush=True)
rng = np.random.default_rng(3)
f = rng.standard_normal((N, N)); f = f + f.T
c = pair.Cell(N, bonds, 1., f)
X = c.start(40, 5)
def conf_index(x):
    m = 0
    for i in range(N):
        if x[i] > 0: m |= 1 << i
    return index[m]
def amps(fun):
    out = np.empty(D)
    for k, m in enumerate(states):
        x = np.array([1 if (m >> i) & 1 else -1 for i in range(N)], np.int32)
        out[k] = fun(x)
    return out
def amp(x):
    up = np.nonzero(x > 0)[0]; dn = np.nonzero(x < 0)[0]
    s, ld = np.linalg.slogdet(f[up][:, dn])
    return (-1) ** int(up.sum()) * s * np.exp(ld)
psi = amps(amp)
Hp = Hm @ psi
o, _, _ = c.probe(X, pair.HOST)
errs = [Hp[conf_index(x)] / psi[conf_index(x)] - oo[0] for x, oo in zip(X, o)]
print('max |E_L diff| host', np.max(np.abs(errs)), flush=True)
for name, tw in [('switched t=0.2', pair.factor(0.2, -10.0, 5.0, 2.)), ('lanczos t=0.2', pair.factor(0.2, -10.0, 1e-8, 2.))]:
    def dressed(x, tw=tw):
        oo, _, _ = c.probe(x[None], tw)
        return amp(x) * oo[0, 2]
    Ps = amps(dressed)
    HPs = Hm @ Ps
    o2, _, _ = c.probe(X, tw)
    e2 = [HPs[conf_index(x)] / Ps[conf_index(x)] - oo[3] for x, oo in zip(X, o2)]
    print(name, 'max |E_L diff| dressed', np.max(np.abs(e2)), 'F range', o2[:, 2].min(), o2[:, 2].max(), flush=True)
import scipy.sparse.linalg as sla
w = sla.eigsh(Hm, k=1, which='SA', tol=1e-10, v0=np.ones(D))[0][0]
print('exact GS total S.S', w, 'per site', w / N)
print('peak RSS MB', resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 'time', round(time.time()-t0, 1))
