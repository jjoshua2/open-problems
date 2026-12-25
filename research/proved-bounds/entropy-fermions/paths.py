"""Even operators on N lattice sites that keep the electron number and are invariant under spin rotations, as one matrix per
multiplet (n electrons, spin S), in a basis of coupling paths: sites are added one after the other, and the path lists the
sector (n, 2S) after every site.  A site is empty, singly occupied (spin 1/2) or, in the Hubbard model, doubly occupied.
Basis vector: ordered products of creation operators, site 1 leftmost; a pair on a site is c'_up c'_down.
The exchange of two neighbouring sites in the order (c_j <-> c_j+1) consists of 1 x 1 and 2 x 2 blocks."""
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
STEPS = {"hubbard": ((0, 0), (1, -1), (1, 1), (2, 0)), "tj": ((0, 0), (1, -1), (1, 1))}      # what a site adds to (n, 2S)


class Paths:
    def __init__(s, N, kind):
        s.N, s.kind = N, kind
        r = {(0, 0): [((0, 0),)]}
        for _ in range(N):
            q = {}
            for (n, S), old in r.items():
                for dn, dS in STEPS[kind]:
                    if S + dS >= 0: q.setdefault((n + dn, S + dS), []).extend(p + ((n + dn, S + dS),) for p in old)
            r = q
        s.p = {S: sorted(v, key=lambda p: p[::-1]) for S, v in sorted(r.items())}      # equal last parts are neighbours
        s.dim = {S: len(v) for S, v in s.p.items()}
        s.at = {S: {p: i for i, p in enumerate(v)} for S, v in s.p.items()}
        s.steps, s.cuts, s.progs = {}, {}, {}

    def swap(s, j, S):
        """Blocks of the exchange of sites j, j+1 (counted from 0): pairs of rows with [[a, b], [b, -a]], and single rows with their signs."""
        if (j, S) not in s.steps:
            up, lo, ab, one, sign = [], [], [], [], []
            for i, p in enumerate(s.p[S]):
                (n0, x0), (n1, x1), (n2, x2) = p[j:j + 3]
                if n1 - n0 == n2 - n1:
                    if n1 - n0 != 1: one.append(i); sign.append(1.)                    # both empty, or both doubly occupied
                    elif x0 != x2: one.append(i); sign.append(-1.)                     # two spins along: triplet
                    elif x1 > x0:
                        if x0 == 0: one.append(i); sign.append(1.)                     # singlet
                        else:                                                          # minus the exchange of two spins 1/2
                            d = x0 + 1
                            up.append(i); lo.append(s.at[S][p[:j + 1] + ((n1, x0 - 1),) + p[j + 2:]]); ab.append((1 / d, -np.sqrt((d - 1) * (d + 1)) / d))
                elif n1 - n0 < n2 - n1:                                                # different occupations change places
                    dn, dx = n2 - n1, x2 - x1
                    up.append(i); lo.append(s.at[S][p[:j + 1] + ((n0 + dn, x0 + dx),) + p[j + 2:]]); ab.append((0., 1.))
            s.steps[j, S] = np.array(up, np.int32), np.array(lo, np.int32), np.array(ab, float).reshape(-1, 2), np.array(one, np.int32), np.array(sign)
        return s.steps[j, S]

    def program(s, word, S, dt):
        """The word (exchanges of neighbours, one after the other) as row operations.  An entry (j,) stands for the rotation that makes
        the exchange of j, j+1 diagonal (upper rows +1, lower rows -1); (j, 1) for its inverse."""
        key = (tuple(word), S, dt)
        if key not in s.progs:
            I, M, first = [], [], [0]
            for w in word:
                up, lo, ab, one, sign = s.swap(w if isinstance(w, int) else w[0], S)
                a, b = ab[:, 0], ab[:, 1]
                if isinstance(w, int):
                    I.append(np.stack([one, one], 1)[sign < 0]); M.append(np.tile([-1., 0, 0, 0], ((sign < 0).sum(), 1)))
                    I.append(np.stack([up, lo], 1)); M.append(np.stack([a, b, b, -a], 1))
                else:
                    x, y = np.sqrt((1 + a) / 2), np.sign(b) * np.sqrt((1 - a) / 2)
                    I.append(np.stack([up, lo], 1)); M.append(np.stack([x, y, -y, x] if len(w) == 1 else [x, -y, y, x], 1))
                first.append(first[-1] + sum(len(i) for i in I[-(2 if isinstance(w, int) else 1):]))
            s.progs[key] = (np.array(first, np.int64), np.concatenate(I).astype(np.int32).ravel() if I else np.zeros(0, np.int32), np.concatenate(M).astype(dt).ravel() if M else np.zeros(0, dt))
        return s.progs[key]

    def turn(s, word, S, A):
        """D A D^T for symmetric A, D the product of the word."""
        A = np.ascontiguousarray(A)
        if not len(word): return A.copy()
        first, i, m = s.program(word, S, A.dtype.type)
        out, tmp = np.empty_like(A), np.empty_like(A)
        (_lib.both32 if A.dtype == np.float32 else _lib.both64)(_ptr(A), _ptr(out), _ptr(tmp), ctypes.c_int64(len(A)), ctypes.c_int64(len(word)), _ptr(first), _ptr(i), _ptr(m))
        return out

    def odd(s, pairs, S):
        """For rows after the rotations (j,) of the pairs: 1 where the product of their exchanges is -1."""
        o = np.zeros(s.dim[S], int)
        for (j,) in pairs:
            up, lo, ab, one, sign = s.swap(j, S)
            o[lo] += 1; o[one[sign < 0]] += 1
        return o % 2

    def cut(s, n):
        """The paths of S grouped by the sector q of the first n sites: S -> [(q, slice)]."""
        if n not in s.cuts:
            dim, o = paths(n, s.kind).dim, {}
            for S, v in s.p.items():
                o[S], a = [], 0
                while a < len(v): k = dim[v[a][n]]; o[S].append((v[a][n], slice(a, a + k))); a += k
            s.cuts[n] = o
        return s.cuts[n]


_cache = {}
def paths(n, kind):
    if (n, kind) not in _cache: _cache[n, kind] = Paths(n, kind)
    return _cache[n, kind]


def word(order):
    """Exchanges of neighbours that bring a list into the given order (order[k] = old place of the k-th entry)."""
    cur, w = list(range(len(order))), []
    for k, x in enumerate(order):
        i = cur.index(x)
        while i > k: cur[i - 1], cur[i] = cur[i], cur[i - 1]; w.append(i - 1); i -= 1
    return w


def lower(P, w, n, rho):
    """Marginal on the first n sites after the word w.  Normalised so that sum (2S+1) tr = 1 stays."""
    o = {q: np.zeros((k, k), next(iter(rho.values())).dtype) for q, k in paths(n, P.kind).dim.items()}
    for S, r in rho.items():
        r = P.turn(w, S, r)
        for q, l in P.cut(n)[S]: o[q] += (S[1] + 1) / (q[1] + 1) * r[l, l]
    return o


def raise_(P, w, n, X, out, c=1.):
    """out += c times (X on the first n sites after the word w), in the original order."""
    back = [x if isinstance(x, int) else (x[0], 1) for x in w[::-1]]
    for S in out:
        a = np.zeros_like(out[S])
        for q, l in P.cut(n)[S]: a[l, l] = X[q]
        out[S] += c * P.turn(back, S, a)


def site_operator(kind, f):
    """Operator on one site with values f[n] on n electrons."""
    return {q: np.array([[float(f[q[0]])]]) for q in paths(1, kind).dim}


def hopping(kind):
    """sum over spins of c'_1 c_2 + c'_2 c_1 on two sites."""
    P, o = paths(2, kind), {}
    for q, v in P.p.items():
        m = np.zeros((len(v),) * 2)
        occ = {tuple((b[0] - a[0]) for a, b in zip(p, p[1:])): i for i, p in enumerate(v)}
        def put(a, b, x):
            if a in occ and b in occ: m[occ[a], occ[b]] = m[occ[b], occ[a]] = x
        if q == (1, 1): put((0, 1), (1, 0), 1.)
        if q == (2, 0): put((2, 0), (1, 1), np.sqrt(2)); put((0, 2), (1, 1), np.sqrt(2))
        if q == (3, 1): put((1, 2), (2, 1), -1.)
        o[q] = m
    return o


def spin_spin(kind):
    """S_1 . S_2 on two sites."""
    P, o = paths(2, kind), {}
    for q, v in P.p.items():
        o[q] = np.diag([({0: -.75, 2: .25}[q[1]] if p[1][0] == 1 and p[2][0] == 2 else 0.) for p in v])
    return o


def density_density(kind):
    """n_1 n_2 on two sites."""
    return {q: np.diag([float(p[1][0] * (p[2][0] - p[1][0])) for p in v]) for q, v in paths(2, kind).p.items()}
