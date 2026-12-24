"""O-07: response/order_check.py and response/distance.py diagnostics generalized to any 2D cell, size and twist.
Spin convention: first N/2 stored particles are up. Free reference = balanced plane-wave Slater determinant of the
same cell and twist (sites = the PM orbital momenta, cos/sin pairs)."""
import numpy as np
from itertools import combinations
pair = np.array(list(combinations(range(6), 2)))

def leave(v):
    a = v.reshape(len(v), -1).mean(1)
    return np.r_[a.mean(), (a.sum() - a) / (len(a) - 1)]
def err(a): return [float(a[0]), float(a[1:].std() * np.sqrt(len(a) - 2))]

SHIFTS = np.array([(i, j) for i in range(-3, 4) for j in range(-3, 4)])
def relative(x, L):
    v = x[:, :, None] - x[:, None, :]
    t = v @ np.linalg.inv(L)
    best = None; bd = None
    for s in SHIFTS:
        w = (t - s) @ L; d = (w * w).sum(-1)
        if best is None: best, bd = w, d
        else:
            m = d < bd; best = np.where(m[..., None], w, best); bd = np.where(m, d, bd)
    return best

def batch(x, L, sites, u_sites=None):
    n = x.shape[1]; u = n // 2
    z = np.exp(1j * (x @ sites.T))
    U = np.concatenate([z.real, z.imag], 2)
    B = np.stack([U @ np.linalg.inv(U[:, i * u:(i + 1) * u]) for i in range(2)], 1)
    dx = relative(x, L)
    r2 = (dx * dx).sum(-1)
    ids = np.argpartition(r2, 6, axis=2)[:, :, :7]
    r, j = np.indices(ids.shape[:2])
    ids = ids[ids != j[:, :, None]].reshape(*r.shape, 6)
    d = dx[r[:, :, None], j[:, :, None], ids]
    order = np.argsort(np.arctan2(d[:, :, :, 1], d[:, :, :, 0]), axis=2)
    q = np.take_along_axis(ids, order, axis=2)
    same = (q < u) == (j[:, :, None] < u)
    p = same.sum(2)
    rad = np.sqrt(np.take_along_axis(r2, q, axis=2).max(2))
    unit = (d[:, :, :, 0] + 1j * d[:, :, :, 1]) ** 2 / (d * d).sum(-1)
    dirs = np.take_along_axis(unit, order, axis=2); H = (dirs ** 3).mean(2)
    A = np.zeros_like(H); R = A.copy()
    out = np.zeros((len(x), 2, 3))
    for index, k in enumerate([2, 4]):
        t, i = np.where(p == k)
        a = np.argsort(same[t, i] if k == 4 else ~same[t, i], axis=1)
        h = np.take_along_axis(q[t, i], a, axis=1); sig = h[:, 0] // u
        M = B[t[:, None, None], sig[:, None, None], h[:, 2:, None], h[:, None, :2] % u]
        J = B[t[:, None, None], 1 - sig[:, None, None], h[:, :2, None], h[:, None, 2:] % u]
        def minors(V):
            m = np.concatenate([np.broadcast_to(np.eye(2), (len(V), 2, 2)), V], axis=1)
            b, c = m[:, pair[:, 0]], m[:, pair[:, 1]]
            return b[:, :, 0] * c[:, :, 1] - c[:, :, 0] * b[:, :, 1]
        w = (minors(M) * minors(-J.transpose(0, 2, 1))) ** 2
        w /= w.sum(1, keepdims=True)
        units = np.take_along_axis(dirs[t, i], a, axis=1)
        orient = (1 if k == 2 else -1) * .5 * (units[:, pair[:, 0]] + units[:, pair[:, 1]])
        A[t, i] = orient[:, 0]; R[t, i] = orient[:, 0] - (w * orient).sum(1)
        sameaxis = abs(a[:, pair[:, 0]] - a[:, pair[:, 1]]) == 3
        np.add.at(out[:, index], t, np.column_stack([np.ones(len(t)), sameaxis[:, 0], (w * sameaxis).sum(1)]))
    ok = (p == 2) | (p == 4); disjoint = r2 > (rad[:, :, None] + rad[:, None, :]) ** 2
    # global connected sixfold of all particles (hexatic bond order), split-half not used; raw and mean reported
    psi6 = np.zeros(len(x), complex)
    nb = np.argpartition(r2 + np.eye(n)[None] * 1e9, 6, axis=2)[:, :, :6]
    rr, jj = np.indices(nb.shape[:2])
    dd = dx[rr[:, :, None], jj[:, :, None], nb]
    psi6 = (((dd[:, :, :, 0] + 1j * dd[:, :, :, 1]) ** 6) / (np.abs(dd[:, :, :, 0] + 1j * dd[:, :, :, 1]) ** 6)).mean((1, 2))
    return dict(out=out, r2=r2, dis=disjoint, ok=ok, H=H, A=A, R=R, p=p, psi6=psi6)

def pairs_stats(b, lo, hi):
    far = b['dis'] & (b['r2'] > lo ** 2) & (b['r2'] <= hi ** 2)
    H = b['H']
    row = [far.sum((1, 2)), (H * far.sum(2)).sum(1).real, (H * far.sum(2)).sum(1).imag, (far * (H[:, :, None] * H[:, None, :].conj()).real).sum((1, 2))]
    far = far & b['ok'][:, :, None] & b['ok'][:, None, :]
    A, R = b['A'], b['R']
    def prod(a, c): return (far * (a[:, :, None] * c[:, None, :].conj()).real).sum((1, 2))
    a = (A * far.sum(2)).sum(1); q = (R * far.sum(2)).sum(1)
    return np.column_stack(row + [far.sum((1, 2)), a.real, a.imag, q.real, q.imag, prod(A, A), prod(R, A), prod(R, R)])

def local_stats(b):
    o = b['out']
    return o.reshape(len(o), 6)

def connected(v, kind):
    if kind == 'local':
        a, b, c, d, e, f = [leave(v[:, :, i]) for i in range(6)]
        return dict(excess2=(b - c) / a, excess4=(e - f) / d, gap=(e - f) / d - (b - c) / a)
    n, u, w, t, m, a, b, c, d, e, f, g = [leave(v[:, :, i]) for i in range(12)]
    with np.errstate(all='ignore'):
        return dict(hex=t / n - (u * u + w * w) / n ** 2, axis=e / m - (a * a + b * b) / m ** 2,
                    one=f / m - (a * c + b * d) / m ** 2, both=g / m - (c * c + d * d) / m ** 2,
                    pairs=m)
