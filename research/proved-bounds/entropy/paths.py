"""Rotation-invariant operators on N spins 1/2 as one matrix per total spin S (stored as 2S), in the basis of coupling paths
(0, S_1, S_12, ...).  The exchange of two spins that are neighbours in the order is made of 2 x 2 blocks (Young's orthogonal form)."""
import ctypes, os, subprocess
import numpy as np

_here = os.path.dirname(os.path.abspath(__file__))
_so = os.path.join(_here, "build", "libwords.so")
if not os.path.exists(_so) or os.path.getmtime(_so) < os.path.getmtime(os.path.join(_here, "words.cpp")):
    os.makedirs(os.path.dirname(_so), exist_ok=True)
    subprocess.run(["g++", "-O3", "-march=native", "-shared", "-fPIC", os.path.join(_here, "words.cpp"), "-o", _so + ".new"], check=True)
    os.replace(_so + ".new", _so)
_lib = ctypes.CDLL(_so)
_ptr = lambda a: a.ctypes.data_as(ctypes.c_void_p)


class Paths:
    def __init__(s, N):
        s.N = N
        r = {0: [(0,)]}
        for _ in range(N):
            q = {}
            for S in sorted(r):
                for p in r[S]:
                    for d in (-1, 1):
                        if S + d >= 0: q.setdefault(S + d, []).append(p + (S + d,))
            r = q
        s.p = {S: sorted(v, key=lambda p: p[::-1]) for S, v in sorted(r.items())}      # equal last parts are neighbours
        s.dim = {S: len(v) for S, v in s.p.items()}
        s.at = {S: {p: i for i, p in enumerate(v)} for S, v in s.p.items()}
        s.steps, s.cuts, s.progs = {}, {}, {}

    def pairs(s, j, S):
        """Row pairs (upper path, lower path) mixed by the exchange of spins j, j+1, with d = 2 S_j + 1, and the paths it negates."""
        if (j, S) not in s.steps:
            up, lo, d, neg = [], [], [], []
            for a, p in enumerate(s.p[S]):
                if p[j] == p[j + 2] and p[j + 1] > p[j]:
                    if p[j] == 0: neg.append(a)
                    else: up.append(a); lo.append(s.at[S][p[:j + 1] + (p[j] - 1,) + p[j + 2:]]); d.append(p[j] + 1)
            s.steps[j, S] = np.array(up, np.int32), np.array(lo, np.int32), np.array(d, float), np.array(neg, np.int32)
        return s.steps[j, S]

    def program(s, word, S, dt):
        """The word (exchanges of neighbours, one after the other) as row operations.  An entry (j,) stands for the rotation from
        paths to singlet (upper place) and triplet of spins j, j+1; (j, 1) for its inverse."""
        key = (tuple(word), S, dt)
        if key not in s.progs:
            I, M, first = [], [], [0]
            for w in word:
                up, lo, d, neg = s.pairs(w if isinstance(w, int) else w[0], S)
                c, o = 1 / d, np.sqrt((d - 1) * (d + 1)) / d
                if isinstance(w, int):
                    m = np.stack([-c, o, o, c], 1)
                    I.append(np.stack([neg, neg], 1)); M.append(np.tile([-1., 0, 0, 0], (len(neg), 1)))
                else:
                    x, y = np.sqrt((1 + c) / 2), np.sqrt((1 - c) / 2)
                    m = np.stack([x, -y, y, x] if len(w) == 1 else [x, y, -y, x], 1)
                I.append(np.stack([up, lo], 1)); M.append(m)
                first.append(first[-1] + sum(len(i) for i in I[-(2 if isinstance(w, int) else 1):]))
            s.progs[key] = (np.array(first, np.int64), np.concatenate(I).astype(np.int32).ravel() if I else np.zeros(0, np.int32), np.concatenate(M).astype(dt).ravel() if M else np.zeros(0, dt))
        return s.progs[key]

    def turn(s, word, S, A, dt=None):
        """D A D^T for symmetric A, D the product of the word."""
        A = np.ascontiguousarray(A)
        if not len(word): return A.copy()
        first, i, m = s.program(word, S, A.dtype.type)
        out, tmp = np.empty_like(A), np.empty_like(A)
        (_lib.both32 if A.dtype == np.float32 else _lib.both64)(_ptr(A), _ptr(out), _ptr(tmp), ctypes.c_int64(len(A)), ctypes.c_int64(len(word)), _ptr(first), _ptr(i), _ptr(m))
        return out

    def cut(s, n):
        """The paths of S grouped by the spin q of the first n spins: S -> [(q, slice)]."""
        if n not in s.cuts:
            dim, o = paths(n).dim, {}
            for S, v in s.p.items():
                o[S], a = [], 0
                while a < len(v): k = dim[v[a][n]]; o[S].append((v[a][n], slice(a, a + k))); a += k
            s.cuts[n] = o
        return s.cuts[n]


_cache = {}
def paths(n):
    if n not in _cache: _cache[n] = Paths(n)
    return _cache[n]


def word(order):
    """Exchanges of neighbours that bring a list into the given order (order[k] = old place of the k-th entry)."""
    cur, w = list(range(len(order))), []
    for k, x in enumerate(order):
        i = cur.index(x)
        while i > k: cur[i - 1], cur[i] = cur[i], cur[i - 1]; w.append(i - 1); i -= 1
    return w


def lower(P, w, n, rho):
    """Marginal on the first n spins after the word w.  Normalised so that sum (2S+1) tr = 1 stays."""
    o = {q: np.zeros((k, k), next(iter(rho.values())).dtype) for q, k in paths(n).dim.items()}
    for S, r in rho.items():
        r = P.turn(w, S, r)
        for q, l in P.cut(n)[S]: o[q] += (S + 1) / (q + 1) * r[l, l]
    return o


def raise_(P, w, n, X, out, c=1.):
    """out += c times (X on the first n spins after the word w), in the original order."""
    back = [x if isinstance(x, int) else (x[0], 1) for x in w[::-1]]
    for S in out:
        a = np.zeros_like(out[S])
        for q, l in P.cut(n)[S]: a[l, l] = X[q]
        out[S] += c * P.turn(back, S, a)
