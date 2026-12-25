"""kagome16 evaluated by my own code: configurations of 16 spins, mirror-even and mirror-odd combinations (about 6500 states each).
L is the matrix the author's check.py proposed in my rerun (saved by a hook; any L gives a valid floor, so its origin does not matter).
Even/odd combinations of a configuration and its mirror image diagonalise the average over the two cluster symmetries exactly.
usage: python3 evaluate16.py L.pkl [NAME]"""
import gc, math, pickle, sys, time
import numpy as np, scipy.linalg as sl, scipy.sparse as sp
import evaluate as ev

t0 = time.time()
say = lambda *a: print(f"  [{time.time() - t0:5.0f} s]", *a, flush=True)
Lfile, name = sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else "kagome16"
cert = ev.read(name)
if Lfile != "cert": cert["L"], = pickle.load(open(Lfile, "rb"))
P, c, T = cert["P"], cert["c"], cert["T"]; n, nA = len(P), len(P) - len(c)
ix = {p: i for i, p in enumerate(P)}; assert len(c) == 1 or name != "kagome16"
group = ev.symmetries(cert); assert len(group) == 2
mirror = next(g for g in group if g != tuple(range(n))); assert all(mirror[mirror[i]] == i for i in range(n))
say(name, "mirror", mirror, "c", c, "T", T)
As, cs = [ix[p] for p in P if p not in c], [ix[p] for p in c]
upA = (nA + 1) // 2


def reduced(up):
    """Rows: configurations of the sector; for each parity the sparse matrix from configurations to normalised even/odd combinations."""
    s = ev.Sector(n, up)
    m = np.zeros(len(s.conf), np.int64)
    for i, p in enumerate(mirror): m |= (s.conf >> i & 1) << p
    im = s.inv[m]; i = np.arange(len(im)); rep = np.minimum(i, im)
    out = []
    for sign in (1, -1):
        keep = np.nonzero((i <= im) & ((sign == 1) | (i != im)))[0]
        col = np.full(len(i), -1); col[keep] = np.arange(len(keep))
        ok = col[rep] >= 0
        v = np.where(i == im, 1., np.where(i == rep, 1., sign) / math.sqrt(2))
        out.append(sp.csr_matrix((v[ok], (i[ok], col[rep][ok])), shape=(len(i), len(keep))))
    return s, out


def add(B, proj, rows, block, x):
    """B += x * proj[rows]^T block proj[rows]"""
    p = proj[rows]
    use = np.unique(p.indices); p = p[:, use].tocsc()
    h = p.T @ block                                    # sparse times dense
    h = (p.T @ h.T).T
    B[np.ix_(use, use)] += x * h


def build(s, proj, ops):
    B = np.zeros((proj.shape[1],) * 2)
    i = np.arange(len(s.conf)); H = sp.csr_matrix((len(i), len(i)))
    for p, q, w in cert["bonds"]:
        a, b, x = ix[p], ix[q], -float(w) / T
        A, C = s.conf >> a & 1, s.conf >> b & 1; j = i[A != C]
        H = H + sp.csr_matrix((x * np.where(A == C, .25, -.25), (i, i)), H.shape) + sp.csr_matrix((np.full(len(j), .5 * x), (j, s.inv[s.conf[j] ^ (1 << a) ^ (1 << b)])), H.shape)
    B += (proj.T @ H @ proj).toarray()
    for sites, op, x in ops:
        k = len(sites)
        for b, (rows, m) in s.split(sites).items():
            up = s.up - bin(b).count("1"); j = ev.configs(k, up)[1][m]
            M = op(up)
            add(B, proj, rows, M[np.ix_(j, j)] if not (j == np.arange(len(j))).all() else M, x)
    return B


Lop = ev.Cached(cert["L"], nA)
ops = [([ix[p] for p in P if p not in c], Lop, 1.)]
for (R, Q), X in zip(cert["overlaps"], cert["X"]):
    x = ev.Cached(X, len(R)); ops += [([ix[p] for p in R], x, -1 / T), ([ix[p] for p in Q], x, 1 / T)]
spec = {}
ups = sorted({max(upA + b, n - upA - b) for b in range(len(c) + 1)})
for up in ups:
    s, pr = reduced(up)
    for sites, op, x in ops:                           # convert first, then drop the coupled states
        for b in range(1 << (n - len(sites))):
            u = up - bin(b).count("1")
            if 0 <= u <= len(sites): op(u)
        ev._cg.clear()
    say("operators converted for up =", up)
    for sign, proj in zip("+-", pr):
        B = build(s, proj, ops); a = float(np.abs(B - B.T).max()); say(f"block {sign}: {len(B)} states, asymmetry {a:.1e}")
        e, V = sl.eigh(B, overwrite_a=True, driver="evd", check_finite=False); del B; gc.collect()
        say(f"solved, top {e[-1]:.10f}")
        keep = e > e[-1] - 60                          # e^-60: far below double precision of the sum
        spec[up, sign] = (s, proj, e[keep], V[:, keep].copy()); del V; gc.collect()
    if up != ups[-1]:
        for _, op, _ in ops: op.m = {u: m for u, m in op.m.items() if 1}
top = max(e[-1] for _, _, e, _ in spec.values())
for _, op, _ in ops: op.m.clear()
gc.collect()
cA, _ = ev.configs(nA, upA); R = np.zeros((len(cA),) * 2)
base = np.zeros(len(cA), np.int64)
for k, a in enumerate(As): base |= (cA >> k & 1) << a
for b in range(1 << len(cs)):
    full = base.copy()
    for k, a in enumerate(cs): full |= (b >> k & 1) << a
    up = upA + bin(b).count("1")
    if (up, "+") not in spec: full = full ^ ((1 << n) - 1); up = n - up
    for sign in "+-":
        s, proj, e, V = spec[up, sign]
        f = proj[s.inv[full]] @ (V * np.exp((e - top) / 2)); R += f @ f.T
        del f
say("partial trace done"); spec.clear(); gc.collect()
Lm = ev.to_configs(cert["L"], nA, upA); ev._cg.clear()
l, U = sl.eigh(Lm, overwrite_a=True, driver="evd", check_finite=False); del Lm
say(f"L solved, {l[0]:.4f} to {l[-1]:.4f}")
d = (l[:, None] - l[None]) / 2
with np.errstate(invalid="ignore", divide="ignore"): ker = np.where(np.abs(d) < 1e-7, 1., d / np.sinh(d))
del d
Y = U.T @ (R @ U); del R, U; Y *= ker; del ker
g = np.exp(-l / 2); Y *= g[:, None]; Y *= g[None]; Y = (Y + Y.T) / 2
from scipy.sparse.linalg import eigsh
w = float(eigsh(Y, k=1, which="LA", tol=1e-12, return_eigenvectors=False)[0])
# certificate that nothing lies above w: Cholesky of (w (1 + 1e-9) - Y)
M = -Y; M[np.diag_indices(len(M))] += w * (1 + 1e-9); sl.cholesky(M, overwrite_a=True, check_finite=False)
say(f"{name}: floor by my own evaluation {-T * (math.log(w) + top):.10f}   (trace of Y e^L / Z not needed; lambda_max {w:.10f}, top {top:.10f})")
import resource; say("peak memory GB", resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6)
