"""Second implementation of the proof, written from the mathematics. Uses only the neutral files of export.py.

Site operators are matrices in the occupation basis (occupations 0..15). Products are multiplied as matrices and expanded in
1, E_ab (a, b <= 3, without E_11), Q = 1(n>3), R = nQ, B = bQ, B'. A product outside that span is `untracked`, and then the
certificate must be exactly zero there. Every pair of operators and every relative position on the torus is used (no orbits taken
from the author), every momentum of the zone is tested in complex arithmetic, sums are done in 80-bit numbers.

    python3 own.py L8_U16.8 ...
"""
import itertools, json, os, sys, time
os.environ["OPENBLAS_NUM_THREADS"] = os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
LD = np.longdouble
D, M = 16, 3
LETTERS = ["1"] + [f"E{a}{b}" for a in range(4) for b in range(4)] + ["Q", "R", "B", "Bd"]
CODE = {x: i for i, x in enumerate(LETTERS)}
ADJ = [CODE[{"B": "Bd", "Bd": "B"}.get(x, "E" + x[2] + x[1] if x[0] == "E" else x)] for x in LETTERS]
occ = np.arange(D)


def matrix(x):
    b = np.diag(np.sqrt(occ[1:].astype(LD)), 1)
    Q = np.diag((occ > M).astype(LD))
    if x == "1": return np.eye(D, dtype=LD)
    if x[0] == "E":
        m = np.zeros((D, D), dtype=LD); m[int(x[1]), int(x[2])] = 1
        return m
    return {"Q": Q, "R": np.diag(occ.astype(LD)) @ Q, "B": b @ Q, "Bd": Q @ b.T}[x]


def expand(m):
    """Matrix of a one-site operator -> {letter: coefficient}, or None if it is outside the span. Columns up to D-3 are looked at."""
    top = D - 3
    out = {}
    m = m[:, :top + 1]
    for q in range(-D + 1, D):
        f = np.array([m[n + q, n] if 0 <= n + q < D else 0 for n in range(top + 1)], dtype=LD)
        if not abs(f).max() > 0: continue
        low = [n for n in range(M + 1) if 0 <= n + q <= M]                      # E_(n+q, n)
        for n in low:
            if f[n] != 0: out[f"E{n+q}{n}"] = f[n]
        rest = [n for n in range(top + 1) if n not in low and 0 <= n + q]
        g = f[rest]
        if not abs(g).max(initial=0) > 1e-17: continue
        rest = np.array(rest)
        if q == 0:                                                               # alpha Q + beta R
            beta = (g[-1] - g[0]) / (rest[-1] - rest[0]); alpha = g[0] - beta * rest[0]
            alpha, beta = np.rint(2 * alpha) / 2, np.rint(2 * beta) / 2              # all such coefficients are multiples of 1/2
            if abs(alpha + beta * rest - g).max() > 1e-15: return None
            for x, c in (("Q", alpha), ("R", beta)):
                if c: out[x] = c
        elif q in (-1, 1):
            shape = np.sqrt((rest if q < 0 else rest + 1).astype(LD))
            c = np.rint(g[0] / shape[0])
            if c == 0 or abs(c * shape - g).max() > 1e-15: return None
            out["B" if q < 0 else "Bd"] = c
        else:
            return None
    if "E11" in out:                                                             # 1 = sum of all E_mm + Q
        c = out.pop("E11")
        for x, s in (("1", 1), ("E00", -1), ("E22", -1), ("E33", -1), ("Q", -1)):
            out[x] = out.get(x, 0) + s * c
            if out[x] == 0: del out[x]
    return out


MATS = [matrix(x) for x in LETTERS]
PAIR = {}
for a, b in itertools.product(range(len(LETTERS)), repeat=2):                    # expansion of (letter a)' (letter b)
    PAIR[a, b] = expand(MATS[a].T @ MATS[b])
POINT = [np.array(m) @ np.diag(s) for m in ([[1, 0], [0, 1]], [[0, 1], [1, 0]]) for s in itertools.product((1, -1), repeat=2)]
ADJ = np.array(ADJ)


def canon(pos, let, L, group=True):
    """One 60-bit number per monomial, equal for monomials equal up to translations (and point group and adjoint). pos (K,4,2), let (K,4)."""
    full = let > 0
    best = None
    first = full.argmax(1)
    for g in POINT if group else POINT[:1]:
        p = pos @ g.T
        for s in range(let.shape[1]):
            o = np.where(full[:, s, None], p[:, s], p[np.arange(len(p)), first])
            q = (p - o[:, None]) % L
            for l in (let, ADJ[let]) if group else (let,):
                c = np.where(full, ((q[..., 0] * 32 + q[..., 1]) * 32 + l), 0).astype(np.int64)
                c.sort(axis=1)
                code = c[:, 0] | c[:, 1] << 15 | c[:, 2] << 30 | c[:, 3] << 45
                best = code if best is None else np.minimum(best, code)
    return best


def decode(code):
    """Back to a list of (x, y, letter name)."""
    out = []
    for s in range(4):
        c = int(code) >> 15 * s & 32767
        if c: out.append((c >> 10, c >> 5 & 31, LETTERS[c & 31]))
    return out


def entries(ops, i, j, x, y, L):
    """Expansion of O_i(0)' O_j(x, y): returns (row, code up to translations, coefficient) and flags for untracked entries."""
    n = len(ops)
    pos, let = np.zeros((n, 2, 2), dtype=np.int64), np.zeros((n, 2), dtype=np.int64)
    for a, o in enumerate(ops):
        for s, (px, py, l) in enumerate(o):
            pos[a, s], let[a, s] = (px, py), CODE[l]
    K = len(i)
    pa, la, pb, lb = pos[i] % L, let[i], (pos[j] + np.stack([x, y], 1)[:, None]) % L, let[j].copy()
    left, right = np.zeros((K, 4), dtype=np.int64), np.zeros((K, 4), dtype=np.int64)
    left[:, :2], right[:, 2:] = la, lb
    for s, t in itertools.product(range(2), repeat=2):
        same = (la[:, s] > 0) & (lb[:, t] > 0) & (pa[:, s] == pb[:, t]).all(1)
        right[same, s] = lb[same, t]
        right[same, 2 + t] = 0
    P = np.concatenate([pa, pb], 1)
    combo = ((left * 32 + right) * np.array([1, 1 << 10, 1 << 20, 1 << 30])).sum(1)
    kinds, which = np.unique(combo, return_inverse=True)
    size, lets, coef, bad = [], [], [], np.zeros(len(kinds), dtype=bool)
    for q, k in enumerate(kinds):
        parts = [PAIR[int(k) >> 10 * s + 5 & 31, int(k) >> 10 * s & 31] for s in range(4)]
        if any(p is not None and not p for p in parts):  parts = [{}]            # one factor vanishes: the product is zero
        if any(p is None for p in parts): bad[q] = True; size.append(0); continue
        terms = list(itertools.product(*(p.items() for p in parts))) if len(parts) == 4 else []
        size.append(len(terms))
        for t in terms:
            lets.append([CODE[u] for u, _ in t]); coef.append(np.prod([c for _, c in t]))
    size = np.array(size); start = np.concatenate([[0], np.cumsum(size)])[:-1]
    lets, coef = np.array(lets, dtype=np.int64).reshape(-1, 4), np.array(coef, dtype=LD)
    cnt = size[which]
    row = np.repeat(np.arange(K), cnt)
    at = np.arange(cnt.sum()) - np.repeat(np.cumsum(cnt) - cnt, cnt) + np.repeat(start[which], cnt)
    return row, P[row], lets[at], coef[at], bad[which]


class Rest:
    """Collects sums per moment in 80-bit arithmetic."""
    def __init__(self, L): self.L, self.parts = L, []
    def add(self, pos, let, val):
        code = canon(pos, let, self.L, group=False)
        order = np.argsort(code, kind="stable"); code = code[order]
        start = np.nonzero(np.concatenate([[True], code[1:] != code[:-1]]))[0]
        v = val[order]
        self.parts.append((code[start], np.add.reduceat(v, start), np.add.reduceat(abs(v), start), order[start], pos, let))
        c, s, a, o, *_ = self.parts[-1]
        self.parts[-1] = (canon(pos[o], let[o], self.L), s, a)
    def total(self):
        code, val, size = (np.concatenate(z) for z in zip(*self.parts))
        order = np.argsort(code, kind="stable"); code = code[order]
        start = np.nonzero(np.concatenate([[True], code[1:] != code[:-1]]))[0]
        return code[start], np.add.reduceat(val[order], start), np.add.reduceat(size[order], start)


def commutator(X, U):
    """[H, X] as a list of (coefficient, {site: matrix}) for a product X = {site: letter}. H hops only on bonds that touch X."""
    b = np.diag(np.sqrt(occ[1:].astype(LD)), 1); bd = b.T; one = np.eye(D, dtype=LD)
    X = {p: matrix(l) for p, l in X.items()}
    bonds = {tuple(sorted((p, (p[0] + dx, p[1] + dy)))) for p in X for dx, dy in ((1, 0), (0, 1), (-1, 0), (0, -1))}
    out = []
    for p, q in bonds:
        for s, t in ((p, q), (q, p)):                                            # - b_s' b_t
            left, right = dict(X), dict(X)
            left[s], left[t] = bd @ X.get(s, one), b @ X.get(t, one)
            right[s], right[t] = X.get(s, one) @ bd, X.get(t, one) @ b
            out += [(LD(-1), left), (LD(1), right)]
    dd = np.diag((occ * (occ - 1) / 2).astype(LD))
    for p in X:
        left, right = dict(X), dict(X)
        left[p], right[p] = dd @ X[p], X[p] @ dd
        out += [(LD(U), left), (-LD(U), right)]
    return out


def add_product(rest, scale, factors):
    """Adds scale * product of one-site matrices, expanded."""
    parts = [(p, expand(m)) for p, m in factors.items()]
    assert all(e is not None for _, e in parts), "outside the span"
    for t in itertools.product(*(e.items() for _, e in parts)):
        pos, let = np.zeros((1, 4, 2), dtype=np.int64), np.zeros((1, 4), dtype=np.int64)
        used = [(p, u, c) for (p, _), (u, c) in zip(parts, t)]
        real = [(p, u) for p, u, _ in used if u != "1"]
        assert len(real) <= 4
        for s, (p, u) in enumerate(real): pos[0, s], let[0, s] = p, CODE[u]
        rest.add(pos, let, np.array([scale * np.prod([c for *_, c in used])], dtype=LD))


def positive(Z, corner, side, L):
    """Proves Z(k) >= 0 for every momentum: Z(k) = d + C C' + error with |error| < d. Returns the smallest margin d - |error| and eigenvalue."""
    n, N = len(Z), L * L
    turn = 2 * np.arctan2(LD(0), LD(-1)) * np.arange(L) / LD(L)
    c, s = np.cos(turn), np.sin(turn)
    r = np.array(list(itertools.product(range(L), repeat=2)))
    z = Z.reshape(n * n, N)
    use = np.nonzero(abs(z).max(0) > 0)[0]
    margin, least = np.inf, np.inf
    for k in itertools.product(range(L), repeat=2):
        ph = (r @ np.array(k)) % L
        G = (z[:, use] @ c[ph[use]]).reshape(n, n) + 1j * (z[:, use] @ s[ph[use]]).reshape(n, n)
        assert abs(G - G.conj().T).max() < 1e-15 * max(1, abs(z).max()) * 100
        extra = abs(G - G.conj().T).max() * n                                    # exact Z is Hermitian only if the table is; see `hermitian`
        G = (G + G.conj().T) / 2
        if side is not None and k == (0, 0):
            H = np.zeros((n + 1, n + 1), dtype=G.dtype); H[0, 0] = LD(corner); H[1:, 1:] = G
            H[0, 1:] = H[1:, 0] = side.astype(LD) * np.sqrt(LD(N))
            G = H
        w = np.linalg.eigvalsh(G.astype(complex))[0]
        least = min(least, w)
        d = 0.5 * w
        if w <= 0: return -np.inf, w
        C = np.linalg.cholesky(G.astype(complex) - d * np.eye(len(G))).astype(np.clongdouble)
        size = float(np.sqrt((abs(z).sum(1) ** 2).sum())) + (float(abs(corner)) + 2 * L * float(np.linalg.norm(side)) if side is not None else 0)
        err = float(np.linalg.norm((G - d * np.eye(len(G), dtype=LD) - C @ C.conj().T).astype(complex))) * 1.01
        err += 5.5e-20 * (4 * N + 100) * 2 * size + 5.5e-20 * 8 * (n + 5) * float((abs(C) ** 2).sum()) + float(extra)
        margin = min(margin, d - err)
    return margin, least


def price(code):
    """Bound of a moment by a combination of <E22>, <E33>, <R>, 1 (step 9 of the report, derived again)."""
    names = [l for *_, l in decode(code)]
    if "B" in names or "Bd" in names: return np.array([0, 0, 0, 1.0])
    if "R" in names: return np.array([0, 0, 1.0, 0])
    if "Q" in names: return np.array([0, 0, 0.25, 0])
    out = np.zeros(4)
    for side in ([int(x[1]) for x in names], [int(x[2]) for x in names]):
        out += 0.5 * np.array([0, 1, 0, 0] if 3 in side else [1, 0, 0, 0] if 2 in side else [1, 2, 1, 0] if 0 in side else [0, 0, 0, 1.0])
    return out


def bounded(code):
    """Step 4: is the moment at most 1? Unbounded letters: one R, or at most one B and one B'."""
    names = [l for *_, l in decode(code)]
    return (names.count("R"), names.count("B"), names.count("Bd")) in ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (0, 1, 1))


def load(cell):
    d = np.load(os.path.join(HERE, "data", cell + ".npz"), allow_pickle=False)
    info = json.loads(str(d["info"]))
    ops = [[[tuple(s) for s in o] for o in b] for b in info["blocks"]]
    return d, info, ops


def energy(rest, U, sign=1):
    b = np.diag(np.sqrt(occ[1:].astype(LD)), 1)
    add_product(rest, LD(-4) * sign, {(0, 0): b.T, (1, 0): b})                   # two bonds per site, h.c. has the same mean
    pot = np.where(occ > M, M * occ, occ * (occ - 1)) / 2                        # n(n-1) >= 3n above 3
    assert (occ * (occ - 1) >= 2 * pot).all()
    add_product(rest, LD(U) * sign, {(0, 0): np.diag(pot.astype(LD))})


def rest_of(cell, change=None):
    """All of E - (sum of squares) - (equalities) - (positive entries) as a combination of moments."""
    d, info, ops = load(cell)
    L, U = info["L"], info["U"]
    rest, stats = Rest(L), []
    energy(rest, U)
    for a, o in enumerate(ops):
        Z = d[f"Z{a}"].copy()
        if change: change(a, Z)
        i, j, x, y = np.nonzero(Z)
        for lo in range(0, len(i), 400000):
            cut = slice(lo, lo + 400000)
            row, pos, let, coef, bad = entries(o, i[cut], j[cut], x[cut], y[cut], L)
            assert not bad.any(), "certificate is not zero on an untracked product"
            rest.add(pos, let, -coef * Z[i[cut], j[cut], x[cut], y[cut]][row].astype(LD))
        stats.append(len(i))
        if info["one"] == a:                                                      # 2 sum_j side_j <O_j> + corner / N
            rest.add(np.zeros((1, 4, 2), dtype=np.int64), np.zeros((1, 4), dtype=np.int64), np.array([-LD(d["corner"][0]) / (L * L)]))
            for v, op in zip(d["side"], o):
                add_product(rest, -2 * LD(v), {(p, q): matrix(l) for p, q, l in op})
    for v, (a, i, j, x, y) in zip(d["tau"], d["tau_at"]):
        assert v >= 0
        row, pos, let, coef, bad = entries(ops[a], np.array([i]), np.array([j]), np.array([x]), np.array([y]), L)
        assert not bad.any()
        rest.add(pos, let, -coef * LD(v))
    for v, what in zip(d["lam"], info["lam_at"]):
        if what == "density":
            add_product(rest, -LD(v), {(0, 0): np.diag(occ.astype(LD))})
            rest.add(np.zeros((1, 4, 2), dtype=np.int64), np.zeros((1, 4), dtype=np.int64), np.array([LD(v)]))
        else:
            for c, f in commutator({(0, 0): what[0], tuple(what[1]): what[2]}, U): add_product(rest, -LD(v) * c, f)
    return (*rest.total(), d, info, ops, stats)


def floor(cell, change=None, test=True, log=print):
    start = time.time()
    code, r, size, d, info, ops, stats = rest_of(cell, change)
    L = info["L"]
    assert code[0] == 0 and all(bounded(c) for c in code)
    names = [decode(c) for c in code]
    single = [names.index([(0, 0, x)]) for x in ("E22", "E33", "R")]
    need = np.zeros(4)
    for m in np.nonzero(r < 0)[0]:
        if m and m not in single: need += float(-r[m]) * price(code[m])
    paid = need[3] + sum(max(need[q] - float(r[s]), 0) for q, s in enumerate(single))
    wrong = 5.5e-20 * 1e4 * float(size.sum())                                     # generous: fewer than 1e4 additions per moment and level
    margins = [positive(d[f"Z{a}"] if not change else (lambda Z: (change(a, Z), Z)[1])(d[f"Z{a}"].copy()),
                        d["corner"][0] if info["one"] == a else None, d["side"] if info["one"] == a else None, L) for a in range(len(ops))] if test else []
    ok = all(m > 0 for m, _ in margins)
    bound = float(r[0]) - 1.001 * paid - wrong - 1e-15 if ok else -np.inf
    log(f"{cell}: moments {len(code)}, nonzero entries {stats}, constant {float(r[0]):.12f}, paid {paid:.2e}, rounding {wrong:.1e}, "
        f"margins {' '.join(f'{m:.1e}' for m, _ in margins)}, least eigenvalues {' '.join(f'{e:.1e}' for _, e in margins)} -> E/N >= {bound:.10f}   {time.time()-start:.0f} s", flush=True)
    return bound, code, r


if __name__ == "__main__":
    for cell in sys.argv[1:]:
        floor(cell)
