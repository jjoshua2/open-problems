"""Referee's own evaluation of a stored sum-of-squares certificate of the 8 x 8 torus.

    python3 verify.py CERT.npz [small.txt]      CERT.npz from extract.py

1. X_ab(r): the real quadratic form  sum_ab,r X_ab(r) <O_a^T T_r O_b>  of every block, from z and the author's basis W (any choice of W is
   allowed, because only the form itself is tested below).
2. Positivity of the form, by its own Fourier transform at all 64 momenta: least eigenvalue of the symmetric part.
3. Expansion of all products with own algebra (expand.cpp): r = energy per site - forms - multipliers, coefficient by coefficient.
4. Sizes of the means from an own bound on <n>, and the floor r_0 - sum |r_m| size_m - (positivity) - (rounding)."""
import ctypes, json, os, sys, time
for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[k] = "1"
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
lib = ctypes.CDLL("/tmp/ising_ref/mine/expand.so")
ptr = lambda a: a.ctypes.data_as(ctypes.c_void_p)
D = ctypes.c_double


def split(ops):
    """P, M, N masks from the author's (hi, lo)."""
    ops = np.asarray(ops, dtype=np.uint64)
    hi, lo = ops[:, 0].copy(), ops[:, 1].copy()
    return hi & ~lo, hi & lo, lo & ~hi


def forms(d, z=None):
    """X[block][r][a][b], r = 8 x + y for the shift (x, y)."""
    out = []
    for b in range(4):
        n, kind, scale = len(d[f"ops{b}"]), int(d[f"kind{b}"]), d[f"scale{b}"]
        X = np.zeros((64, n, n))
        ks = d[f"sector_k{b}"]
        r = np.arange(64)
        for s, k in enumerate(ks):
            W, Z = d[f"W{b}_{s}"], (z or {}).get((b, s), d[f"z{b}_{s}"])
            kx, ky = divmod(int(k), 8)
            f = np.exp(2j * np.pi * ((r // 8) * kx + (r % 8) * ky) / 8) * float(d[f"weight{b}"][s])
            K = W.conj() @ ((Z + Z.T) / 2) @ W.T
            X += f.real[:, None, None] * K.real - f.imag[:, None, None] * K.imag
        X *= scale[None, :, None] * scale[None, None, :]
        out.append((kind, X))
    return out


def positivity(X):
    """Least eigenvalue of the form over all momenta, relative to operators as they are (|O| <= 1), and its trace."""
    r = np.arange(64)
    low, tr = 0.0, 0.0
    for q in range(64):
        qx, qy = divmod(q, 8)
        f = np.exp(2j * np.pi * ((r // 8) * qx + (r % 8) * qy) / 8)
        M = np.tensordot(f, X, axes=1)
        M = (M + M.conj().T) / 2
        w = np.linalg.eigvalsh(M)
        low, tr = min(low, w[0]), tr + w.sum()
    return low, tr


def share(h, small):
    """Own bound on the mean of n: <X> >= (e(h') - e(h)) / (h - h'), h' < h; e(h') >= 4x4 torus, e(h) <= open 4x4 cells side by side."""
    torus = {float(r["h"]): r["floor"] / 16 for r in small if r["ringW"] and r["ringP"] and r["W"] == r["P"] == 4}
    cell = {float(r["h"]): r["rayleigh"] / 16 + 1e-9 for r in small if not r["ringW"] and not r["ringP"] and r["W"] == r["P"] == 4}
    best = max(((e - cell[h]) / (h - f), f) for f, e in torus.items() if f < h - 0.04)
    return (1 - best[0]) / 2, best[1]


def sizes(keys, p):
    P, M, N = (keys[:, i] != 0 for i in range(3))
    out = np.ones(len(keys))
    for i in range(len(keys)):
        if P[i] or M[i]:
            if N[i]: out[i] = p / 2                 # both spaces inside "l on that site", orthogonal: sqrt(ab) <= (a + b) / 2 <= p / 2
            elif P[i] and M[i]: out[i] = min(p, .5) # each of the two spaces has an l on some site
            else: out[i] = min(p**.5, .5)           # one of the two spaces has
        elif N[i]: out[i] = p
    return out


def expand(d, X, h=None, lam=None, energy=True):
    h = float(d["h"]) if h is None else h
    lam = d["lam"] if lam is None else lam
    lib.clear_all()
    if energy: lib.add_energy(D(h), D(1.0))
    for b, (kind, x) in enumerate(X):
        P, M, N = split(d[f"ops{b}"])
        x = np.ascontiguousarray(x)
        lib.add_block(len(P), ptr(P), ptr(M), ptr(N), kind, D(h), ptr(x), D(-1.0))
    P, M, N = split(d["rest"])
    lam = np.ascontiguousarray(-lam)
    lib.add_rows(len(P), ptr(P), ptr(M), ptr(N), D(h), ptr(lam))
    n = lib.count_keys()
    keys, c, a, m = np.empty((n, 3), np.uint64), np.empty(n), np.empty(n), np.empty(n)
    lib.get_keys(ptr(keys), ptr(c), ptr(a), ptr(m))
    st = (ctypes.c_longlong * 3)(); lib.get_stats(st)
    return keys, c, a, m, list(st)


def test_algebra(rng, trials=3000):
    """Products of random strings on 5 sites against dense matrices; basis r = (1, 0), l = (0, 1) in the X basis."""
    r, l = np.array([[1.], [0]]), np.array([[0.], [1]])
    letter = [np.eye(2), l @ r.T, r @ l.T, l @ l.T]        # 1, +, -, n
    def dense(P, M, N):
        out = np.eye(1)
        for i in range(5):
            out = np.kron(out, letter[1 if P >> i & 1 else 2 if M >> i & 1 else 3 if N >> i & 1 else 0])
        return out
    worst = 0
    for _ in range(trials):
        w = rng.integers(0, 4, (2, 5))
        m = np.array([[sum(1 << i for i in range(5) if v[i] == q) for q in (1, 2, 3)] for v in w], dtype=np.uint64)
        out, c = np.empty((64, 3), np.uint64), np.empty(64)
        k = lib.product(ptr(m[0:1].copy()), ptr(m[1:2].copy()), ptr(out), ptr(c))
        S = sum((c[i] * dense(*map(int, out[i])) for i in range(k)), np.zeros((32, 32)))
        worst = max(worst, abs(S - dense(*map(int, m[0])) @ dense(*map(int, m[1]))).max())
    return worst


def test_names(rng, trials=300):
    """The name of a string is one of its own 1024 images, and all images have the same name."""
    G = []
    for x0 in range(8):
        for y0 in range(8):
            for f in (lambda x, y: (x, y), lambda x, y: (-x, y), lambda x, y: (x, -y), lambda x, y: (-x, -y),
                      lambda x, y: (y, x), lambda x, y: (-y, x), lambda x, y: (y, -x), lambda x, y: (-y, -x)):
                G.append([((f(s // 8, s % 8)[0] + x0) % 8) * 8 + (f(s // 8, s % 8)[1] + y0) % 8 for s in range(64)])
    for _ in range(trials):
        k = rng.integers(1, 8)
        sites = rng.choice(64, k, replace=False) if rng.random() < .5 else rng.choice([0, 1, 2, 8, 9, 10, 16, 17, 24], k, replace=False)
        w = rng.integers(0, 3, k)
        images = []
        for g in G:
            t = [sum(1 << g[s] for s, q in zip(sites, w) if q == j) for j in range(3)]
            images += [t, [t[1], t[0], t[2]]]
        images = np.array(images, dtype=np.uint64)
        out = np.empty_like(images)
        lib.canonical(len(images), ptr(images), ptr(out))
        assert (out == out[0]).all() and (images == out[0]).all(axis=1).any()
    return trials


if __name__ == "__main__":
    t0 = time.time()
    rng = np.random.default_rng(5)
    print("algebra against dense matrices, largest difference", test_algebra(rng), "; names", test_names(rng), "orbits ok", flush=True)
    d = dict(np.load(sys.argv[1], allow_pickle=False))
    small = [json.loads(l) for l in open("/tmp/ising_ref/mine/ed24.json")]
    h = float(d["h"])
    # the stored matrices are rounded to 2^-32: add what each one lacks to be positive (the diagonal term is a form like any other)
    z = {}
    for b in range(4):
        for i in range(len(d[f"sector_k{b}"])):
            q = d[f"z{b}_{i}"]
            z[b, i] = q + max(2e-12 - np.linalg.eigvalsh((q + q.T) / 2)[0], 0) * np.eye(len(q))
    X = forms(d, z)
    lows = [positivity(x) for _, x in X]
    print("h", h, "blocks (kind, n, least eigenvalue, trace)", [(k, x.shape[1], f"{l:.2e}", f"{t:.4f}") for (k, x), (l, t) in zip(X, lows)], f"{time.time()-t0:.0f}s", flush=True)
    keys, c, a, m, st = expand(d, X)
    print("terms", st[0], "odd ones dropped", st[1], "strings", len(keys), f"{time.time()-t0:.0f}s", flush=True)
    p, f = share(h, small)
    size = sizes(keys, p)
    zero = np.nonzero((keys == 0).all(axis=1))[0][0]
    rest = np.arange(len(keys)) != zero
    paid = (abs(c) * size)[rest].sum()
    # positivity: the form is (1/64) sum over 64 n vectors of norm <= 1 (kind 1: 2 |H - E| <= bound), so a least eigenvalue -e costs e n (times 2 x width of H)
    bad = sum(max(-l, 0) * x.shape[1] * (1 if k == 0 else 4 * 6 * (4 + h)) for (k, x), (l, _) in zip(X, lows))
    # long double sums of double products: a few units of 2^-53 on every term of X (phases, matrix products of size < 300)
    rounding = (a * size).sum() * 2.0**-53 * 400
    print(f"r0 {c[zero]:.10f}  paid {paid:.3e} (with size 1: {abs(c[rest]).sum():.3e})  positivity {bad:.1e}  rounding {rounding:.1e}  <n> <= {p:.5f} from h' = {f}")
    print(f"OWN FLOOR h={h}: {c[zero] - paid - bad - rounding:.10f}   with the author's sizes of 1: {c[zero] - abs(c[rest]).sum() - bad - rounding:.10f}   {time.time()-t0:.0f}s", flush=True)
    # comparison with the author's coefficients
    P, M, N = split(np.stack([d["author_masks"][:, 0], d["author_masks"][:, 2]], axis=1))
    mine = np.empty((len(P), 3), np.uint64)
    src = np.ascontiguousarray(np.stack([P, M, N], axis=1))
    lib.canonical(len(P), ptr(src), ptr(mine))
    where = {tuple(k): i for i, k in enumerate(keys.tolist())}
    idx = np.array([where.get(tuple(k), -1) for k in mine.tolist()])
    assert len(set(idx[idx >= 0].tolist())) == (idx >= 0).sum()
    missing = np.setdiff1d(np.arange(len(keys)), idx)
    print("strings of the author not in mine", (idx < 0).sum(), "with coefficients up to", abs(d["author_r"][idx < 0]).max() if (idx < 0).any() else 0,
          "; mine not in the author's", len(missing), "up to", abs(c[missing]).max() if len(missing) else 0)
    diff = abs(d["author_r"][idx >= 0] - c[idx[idx >= 0]])
    print("largest difference of a coefficient", diff.max(), " sum of differences", diff.sum(), " largest author size / mine", (d["author_most"][idx >= 0] / size[idx[idx >= 0]]).max(),
          " smallest", (d["author_most"][idx >= 0] / size[idx[idx >= 0]]).min())
    np.savez(sys.argv[1].replace("cert_", "own_"), keys=keys, c=c, size=size, zero=zero)
