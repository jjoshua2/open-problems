"""Referee's own evaluation of a certificate of ../certificates (nothing of the author's code is imported).

States of n sites are rows of digits, 0 empty, 1 up, 2 down, 3 both (c'_up c'_down |0>), and mean C_0 C_1 .. C_(n-1) |0>.
All Hamiltonian terms are products of c and c' applied mode by mode with their signs.  Only the reading of X (and of a stored L)
uses coupling paths; my path states are built from Clebsch-Gordan coefficients (Condon-Shortley).
    value = - T ln lambda_max(Y),  Y = D ln[e^L](tr_c e^M),  M = average over the symmetries of C of (mu N / |C| - K) / T + L.

usage: python3 refeval.py NAME [--L file.npz] [--iterate steps] [--from file.npz] [--noX] [--half]"""
import itertools, json, lzma, math, os, sys, time
from fractions import Fraction as Fr
import numpy as np
import scipy.sparse as sp

CERT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "certificates") + "/"
UPS, DNS = np.array([0, 1, 0, 1]), np.array([0, 0, 1, 1])
DT = float                                                                 # rounding.py sets np.longdouble
num = lambda x: DT(x.numerator) / DT(x.denominator)                        # of a Fraction
STEP = {3: ((0, 0), (1, -1), (1, 1)), 4: ((0, 0), (1, -1), (1, 1), (2, 0))}


# ---------- the file ----------
def path_list(n, b):
    """(N, 2S) -> coupling paths of n sites in the order of the file: sorted by the reversed path."""
    level = [((0, 0),)]
    for _ in range(n): level = [p + ((p[-1][0] + a, p[-1][1] + s),) for p in level for a, s in STEP[b] if p[-1][1] + s >= 0]
    out = {}
    for p in level: out.setdefault(p[-1], []).append(p)
    return {q: sorted(v, key=lambda p: tuple(reversed(p))) for q, v in sorted(out.items())}


def read(name):
    d = np.load(name if name.endswith(".npz") else CERT + name + ".npz")
    h = json.loads(str(d["head"]))
    t = lambda x: tuple(x)
    c = dict(model=h["model"], T=float(h["T"]), mu=float(h["mu"]), n0=h["n0"], P=[t(p) for p in h["cluster"]], c=[t(p) for p in h["center"]])
    c["b"] = 3 if h["model"][0] == "tj" else 4
    c["weights"] = [([t(p) for p in q], Fr(x)) for q, x in h["weights"]]
    c["overlaps"] = [([t(p) for p in R], [t(p) for p in Q]) for R, Q in h["overlaps"]]
    raw = lzma.decompress(d["data"].tobytes()); n = len(raw) // 2
    val = np.array([raw[i] | raw[n + i] << 8 for i in range(n)] if n < 10 else np.frombuffer(raw[:n], np.uint8).astype(int) + 256 * np.frombuffer(raw[n:], np.uint8).astype(int))
    val = np.where(val >= 32768, val - 65536, val); at = 0; c["X"] = []
    for (R, Q), s in zip(c["overlaps"], h["steps"]):
        X = {}
        for q, v in path_list(len(R), c["b"]).items():
            k = len(v); m = np.zeros((k, k))
            for i in range(k): m[i, :i + 1] = val[at:at + i + 1]; at += i + 1
            X[q] = (m + np.tril(m, -1).T) * s
        c["X"].append(X)
    assert at == n
    return c


# ---------- states ----------
class Conf:
    """Configurations of n sites with u up and d down electrons."""
    cache = {}

    def __new__(cls, n, b, u, d):
        if (n, b, u, d) not in cls.cache:
            s = super().__new__(cls); s.n, s.b = n, b
            all_ = cls.cache.setdefault((n, b), (np.arange(b ** n)[:, None] // b ** np.arange(n)[None] % b).astype(np.int8))
            s.D = all_[(UPS[all_].sum(1) == u) & (DNS[all_].sum(1) == d)]
            s.key = s.keys(s.D); cls.cache[n, b, u, d] = s
        return cls.cache[n, b, u, d]

    def keys(s, D): return D.astype(np.int64) @ s.b ** np.arange(s.n)            # increasing in s.D
    def find(s, D): return np.searchsorted(s.key, s.keys(D))


def states(n, b, highest=False):
    """(N, 2S) -> {2M: matrix (path, configuration)} of the states |path, M>; highest: only M = S on the last level."""
    prev = {(0, 0): {0: np.ones((1, 1), DT)}}; pl_prev = path_list(0, b)
    for m in range(1, n + 1):
        pl, cur = path_list(m, b), {}
        place = {q: {p: i for i, p in enumerate(v)} for q, v in pl_prev.items()}
        for (N, S), v in pl.items():
            cur[N, S] = {}
            for M in ([S] if highest and m == n else range(-S, S + 1, 2)):
                cf = Conf(m, b, (N + M) // 2, (N - M) // 2); B = np.zeros((len(v), len(cf.D)), DT)
                groups = {}
                for i, p in enumerate(v): groups.setdefault(p[-2], []).append((i, place[p[-2]][p[:-1]]))
                last = cf.D[:, -1]
                for (N1, S1), g in groups.items():
                    i, j = np.array(g).T
                    if N1 == N: parts = [(0, M, 1.)]
                    elif N1 == N - 2: parts = [(3, M, 1.)]
                    else:
                        x, y = np.sqrt(DT(max(S1 + M + 1, 0)) / DT(2 * S1 + 2)), np.sqrt(DT(max(S1 - M + 1, 0)) / DT(2 * S1 + 2))
                        parts = [(1, M - 1, x), (2, M + 1, y)] if S == S1 + 1 else [(1, M - 1, -y), (2, M + 1, x)]
                    for digit, M1, co in parts:
                        if abs(M1) > S1 or co == 0: continue
                        col = np.nonzero(last == digit)[0]
                        if not len(col): continue
                        old = Conf(m - 1, b, (N1 + M1) // 2, (N1 - M1) // 2)
                        B[np.ix_(i, col)] = co * prev[N1, S1][M1][np.ix_(j, old.find(cf.D[col, :-1]))] if m > 1 else co
                cur[N, S][M] = B
        prev, pl_prev = cur, pl
    return prev


# ---------- operators ----------
def act(D, ops):
    """Product of operators (site, spin 0 up / 1 down, create) applied to the rows of D, the last one first.  Returns rows that survive, new rows, signs."""
    occ = np.empty((len(D), 2 * D.shape[1]), np.int8); occ[:, 0::2], occ[:, 1::2] = UPS[D], DNS[D]
    keep, sign = np.arange(len(D)), np.ones(len(D))
    for site, spin, create in reversed(ops):
        m = 2 * site + spin
        ok = occ[:, m] == (0 if create else 1)
        occ, keep, sign = occ[ok], keep[ok], sign[ok]
        sign = sign * (1 - 2 * (occ[:, :m].sum(1) % 2)); occ[:, m] = 1 if create else 0
    return keep, occ[:, 0::2] + 2 * occ[:, 1::2], sign


def matrix(cf, terms):
    """Sparse matrix of a sum of (coefficient, product) between the configurations of cf.  Rows that leave the space (double occupancy in t-J) are dropped: P .. P."""
    I, J, V = [], [], []
    for co, ops in terms:
        k, new, s = act(cf.D, ops)
        ok = (new < cf.b).all(1); k, new, s = k[ok], new[ok], s[ok]
        I.append(cf.find(new)); J.append(k); V.append(co * s)
    n = len(cf.D)
    if not I: return sp.csr_matrix((n, n))
    return sp.csr_matrix((np.concatenate(V), (np.concatenate(I), np.concatenate(J))), (n, n))


def hopping(i, j, t): return [(-t, [(x, s, 1), (y, s, 0)]) for x, y in ((i, j), (j, i)) for s in (0, 1)]
def number(i, s): return [(i, s, 1), (i, s, 0)]


def exchange(i, j, J):
    """J (S_i.S_j - n_i n_j / 4)"""
    o = [(J / 2, [(x, 0, 1), (x, 1, 0), (y, 1, 1), (y, 0, 0)]) for x, y in ((i, j), (j, i))]
    for s in (0, 1):
        for r in (0, 1): o.append((J * ((.25 if s == r else -.25) - .25), number(i, s) + number(j, r)))
    return o


def energy_terms(c):
    """The operator K without the overlap terms."""
    ix = {p: i for i, p in enumerate(c["P"])}; kind, *par = c["model"]; par = [num(Fr(x)) for x in par]; o = []
    for sites, x in c["weights"]:
        x = num(x)
        if len(sites) == 1:
            if kind != "tj": o.append((x * par[0], number(ix[sites[0]], 0) + number(ix[sites[0]], 1)))
            continue
        i, j = ix[sites[0]], ix[sites[1]]; r2 = sum((a - b) ** 2 for a, b in zip(*sites))
        if kind == "tj": assert r2 == 1; o += [(x * w, q) for w, q in hopping(i, j, 1.) + exchange(i, j, par[0])]
        elif r2 == 1: o += [(x * w, q) for w, q in hopping(i, j, 1.)]
        else: assert r2 == 2 and len(sites[0]) == 2; o += [(x * w, q) for w, q in hopping(i, j, par[1])]
    return o


def order_sign(D, order):
    """Sign of C_0 C_1 .. = sign C_order[0] C_order[1] .."""
    odd = (UPS[D] + DNS[D]) % 2; s = np.zeros(len(D), int)
    for a in range(len(order)):
        for b in range(a + 1, len(order)):
            if order[a] > order[b]: s += odd[:, order[a]] * odd[:, order[b]]
    return 1. - 2 * (s % 2)


class Part:
    """Operator X (matrices per multiplet of k sites) as matrices per sector (u, d) of k sites."""
    def __init__(s, X, k, b):
        s.k, s.b, s.m = k, b, {}
        for (N, S), lv in s.states(k, b).items():
            for M, B in lv.items():
                key = (N + M) // 2, (N - M) // 2; y = B.T @ (X[N, S] @ B)
                s.m[key] = s.m[key] + y if key in s.m else y
    store = {}
    @classmethod
    def states(cls, k, b):
        if (k, b) not in cls.store: cls.store[k, b] = states(k, b)
        return cls.store[k, b]

    def apply(s, B, cf, pos, out, f):
        """out += f B X^(pos): rows of B are states over the configurations cf of n sites; X acts on the sites pos (in this order)."""
        n = cf.n; rest = [i for i in range(n) if i not in pos]; sg = order_sign(cf.D, list(pos) + rest)
        kr = cf.D[:, rest].astype(np.int64) @ s.b ** np.arange(len(rest)) if rest else np.zeros(len(cf.D), int)
        for r in np.unique(kr):
            i = np.nonzero(kr == r)[0]; part = cf.D[np.ix_(i, pos)]
            u, d = UPS[part[0]].sum(), DNS[part[0]].sum(); small = Conf(s.k, s.b, u, d)
            o = np.argsort(small.keys(part)); i = i[o]; assert len(i) == len(small.D)
            out[:, i] += f * ((B[:, i] * sg[i]) @ s.m[u, d]) * sg[i]


def lattice_maps(c):
    """Permutations of C (index -> index) by the operations of the square lattice (chain: reflections)."""
    P, d = c["P"], len(c["P"][0]); out = set()
    ops = [((1,),), ((-1,),)] if d == 1 else [((a, 0), (0, e)) for a in (1, -1) for e in (1, -1)] + [((0, a), (e, 0)) for a in (1, -1) for e in (1, -1)]
    for O in ops:
        im = [tuple(sum(O[i][j] * p[j] for j in range(d)) for i in range(d)) for p in P]
        for q in P:
            t = tuple(a - b for a, b in zip(q, im[0])); sh = [tuple(a + b for a, b in zip(x, t)) for x in im]
            if set(sh) == set(P): out.add(tuple(P.index(x) for x in sh))
    return sorted(out)


# ---------- the floor ----------
class Problem:
    def __init__(s, c, coef=None, log=print, float32=False):
        s.c, s.T, s.b, s.n = c, c["T"], c["b"], len(c["P"]); n, b, T = s.n, s.b, s.T; t0 = time.time(); s.log = log
        assert c["P"][-1:] == c["c"]
        ix = {p: i for i, p in enumerate(c["P"])}; s.maps = lattice_maps(c)
        parts = [(Part(X, len(R), b), [ix[p] for p in R], [ix[p] for p in Q]) for X, (R, Q) in zip(c["X"], c["overlaps"])]
        Part.store.clear()
        terms = energy_terms(c); s.M0, s.G = {}, {}; top = states(n, b, highest=True); s.pl, s.plA = path_list(n, b), path_list(n - 1, b)
        for (N, S), lv in top.items():
            B = lv[S]; cf = Conf(n, b, (N + S) // 2, (N - S) // 2)
            W = -(matrix(cf, terms).T @ B.T).T                                   # B (-K), K symmetric
            for a, (X, pos, posQ) in enumerate(parts):
                f = 1. if coef is None else coef[a]
                if f: X.apply(B, cf, pos, W, -f); X.apply(B, cf, posQ, W, f)
            m = W @ B.T; s.asym = max(getattr(s, "asym", 0.), float(abs(m - m.T).max()))
            m = (m + m.T) / 2 / DT(T) + DT(c["mu"]) * N / (n * DT(T)) * np.eye(len(m), dtype=DT)
            G = []
            for g in s.maps:
                if list(g) == list(range(n)): continue
                new = np.empty_like(cf.D); new[:, list(g)] = cf.D               # C_g(0) C_g(1) .. = sign C_0 C_1 .. for the moved digits
                sg = order_sign(new, list(g)); U = np.zeros_like(B); U[:, cf.find(new)] = B * sg
                G.append(B @ U.T)                                               # G[p, q] = <p| U_g |q>
            s.G[N, S] = G
            s.M0[N, S] = s.average(m, G); lv.clear()
        s.idx = {q: {} for q in s.pl}                                             # block of (N, S) made of paths through (N1, S1)
        placeA = {q: {p: i for i, p in enumerate(v)} for q, v in s.plA.items()}
        for q, v in s.pl.items():
            for i, p in enumerate(v): s.idx[q].setdefault(p[-2], []).append((placeA[p[-2]][p[:-1]], i))
            for q1, x in s.idx[q].items(): x.sort(); assert [a for a, _ in x] == list(range(len(s.plA[q1]))); s.idx[q][q1] = np.array([i for _, i in x])
        log(f"  set up: {len(s.maps)} symmetries, {len(s.M0)} multiplets, largest {max(map(len, s.pl.values()))}, asymmetry {s.asym:.1e} ({time.time() - t0:.0f} s)", flush=True)
        # basis of the subspaces even / odd under a group of order 2 (cheaper eigenvalue problems)
        s.split = {}
        for q, G in s.G.items():
            if len(G) == 1:
                e, U = np.linalg.eigh((G[0] + G[0].T) / 2); assert abs(abs(e) - 1).max() < 1e-10, "a mirror squares to one"
                s.split[q] = [U[:, e < 0], U[:, e > 0]]
            else: s.split[q] = [None]

    def average(s, m, G): return (m + sum(g @ m @ g.T for g in G)) / (1 + len(G)) if G else m

    def exponential(s, L):
        """tr_c e^(M - top) per multiplet of A, and top."""
        ev, top = {}, -np.inf
        for q, m0 in s.M0.items():
            a = np.zeros_like(m0)
            for q1, i in s.idx[q].items(): a[np.ix_(i, i)] = L[q1]
            m = m0 + s.average(a, s.G[q]); ev[q] = []
            for U in s.split[q]:
                if U is not None and not U.shape[1]: continue
                w, v = np.linalg.eigh(m if U is None else U.T @ m @ U)
                top = max(top, w[-1]); ev[q].append((w, v if U is None else U @ v))
        R = {q: np.zeros((len(v),) * 2) for q, v in s.plA.items()}
        for q in ev:
            for w, v in ev[q]:
                k = w > top - 80; f = v[:, k] * np.exp((w[k] - top) / 2)
                for q1, i in s.idx[q].items(): x = f[i]; R[q1] += (q[1] + 1) / (q1[1] + 1) * (x @ x.T)
        return R, top

    def floor(s, L, full=False):
        R, top = s.exponential(L); lam, each = 0., {}
        for q, r in R.items():
            l, V = np.linalg.eigh((L[q] + L[q].T) / 2); h = (l[:, None] - l[None]) / 2
            with np.errstate(over="ignore", invalid="ignore", divide="ignore"): ker = np.where(abs(h) < 1e-5, 1., h / np.sinh(h))
            ker = np.nan_to_num(ker) * np.exp(-(l[:, None] + l[None]) / 2)
            y = float(np.linalg.eigvalsh(ker * (V.T @ r @ V))[-1]); each[q] = y; lam = max(lam, y)
        v = -s.T * (math.log(lam) + top)
        return (v, R, top, each) if full else v


def primal(p, L):
    """The state sigma = e^M / Z: tr K sigma - mu n - T S(c|A), evaluated from K itself and the two entropies.  It must lie above the floor of the same L."""
    ev, top = [], -np.inf; blocks = {}
    for q, m0 in p.M0.items():
        a = np.zeros_like(m0)
        for q1, i in p.idx[q].items(): a[np.ix_(i, i)] = L[q1]
        w, v = np.linalg.eigh(m0 + p.average(a, p.G[q])); blocks[q] = w, v; top = max(top, w[-1])
    Z = sum((q[1] + 1) * np.exp(w - top).sum() for q, (w, v) in blocks.items()); E = SC = 0.; A = {q: np.zeros((len(v),) * 2) for q, v in p.plA.items()}
    for q, (w, v) in blocks.items():
        r = np.exp(w - top) / Z; s = (v * r) @ v.T; E += (q[1] + 1) * -p.T * float((p.M0[q] * s).sum()); k = r > 1e-300; SC -= (q[1] + 1) * float((r[k] * np.log(r[k])).sum())
        for q1, i in p.idx[q].items(): A[q1] += (q[1] + 1) / (q1[1] + 1) * s[np.ix_(i, i)]
    SA = -sum((q[1] + 1) * sum(x * math.log(x) for x in np.linalg.eigvalsh(a) if x > 1e-300) for q, a in A.items())
    return E - p.T * (SC - SA), E, SC - SA


def load_L(path): return {tuple(map(int, k.split("_"))): v.astype(float) for k, v in np.load(path).items()}


def iterate(p, L, steps, log=print, clip=1e-7, save=None, plain=.15, first=3, limit=20.):
    """L <- ln tr_c e^M(L): `first` plain steps, then Anderson mixing with weights rho_A^(1/4), the last part plain again.  Every L gives a valid floor; the best one is returned."""
    hist, best, keep, W, t0 = [], -np.inf, None, {}, time.time()
    for k in range(steps):
        v, R, top, each = p.floor(L, True)
        if v > best: best, keep = v, L
        z = sum((q[1] + 1) * np.trace(r) for q, r in R.items()); new = {}
        for q, r in R.items():                                              # weights below `clip` count as `clip`, in all sectors alike: such L are too large there, which costs nothing
            e, U = np.linalg.eigh(r / z); e = np.maximum(e, clip); new[q] = (U * np.log(e)) @ U.T
            if k < first + 3: W[q] = (q[1] + 1) ** .25 * (U * e ** .25) @ U.T
        F = {q: new[q] - L[q] for q in L}; vec = lambda D: np.concatenate([(W[q] @ D[q] @ W[q]).ravel() for q in sorted(D)])
        if k < first + 3: hist = [(x, y, vec(y)) for x, y, _ in hist]
        hist.append((L, F, vec(F))); hist = hist[-9:]; r = float(np.linalg.norm(hist[-1][2]))
        log(f"   step {k + 1:3d}  floor {v:.9f}  best {best:.9f}  residual {r:.2e}  ({time.time() - t0:.0f} s)", flush=True)
        G = np.array([[x[2] @ y[2] for x in hist] for y in hist]); G += 1e-10 * np.trace(G) / len(G) * np.eye(len(G))
        co = np.linalg.solve(G, np.ones(len(G))); co /= co.sum()
        if k < first or k >= (1 - plain) * steps: hist = hist[-1:]; co = np.ones(1)
        elif abs(co).max() > limit: hist = hist[-1:]; co = np.ones(1)
        L = {q: sum(x * (h[0][q] + h[1][q]) for x, h in zip(co, hist)) for q in L}
    if save: np.savez(save, **{f"{x}_{y}": m for (x, y), m in keep.items()})
    return best, keep


if __name__ == "__main__":
    a = sys.argv[1:]; name = a[0]; opt = lambda k: a[a.index(k) + 1] if k in a else None
    c = read(name); print(name, c["model"], "T", c["T"], "mu", c["mu"], "sites", len(c["P"]), flush=True)
    p = Problem(c, coef=[0.] * len(c["X"]) if "--noX" in a else None)
    if opt("--L"):
        v, R, top, each = p.floor(load_L(opt("--L")), True)
        print(f"{name}: with L from {opt('--L')}: {v:.10f}   floor at n0: {v + c['mu'] * c['n0']:.10f}", flush=True)
    if opt("--iterate"):
        L = load_L(opt("--from")) if opt("--from") else {q: np.zeros((len(v),) * 2) for q, v in p.plA.items()}
        v, L = iterate(p, L, int(opt("--iterate")), save=opt("--save"))
        print(f"{name}: with my own L: {v:.10f}   floor at n0: {v + c['mu'] * c['n0']:.10f}", flush=True)
