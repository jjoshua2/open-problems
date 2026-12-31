"""Independent evaluation of a certificate: floor = -T ln lambda_max(Y) in the space of spin configurations (Sz sectors), floating point.

Nothing of the author's code is used.  From the certificate: cluster sites, c, bond weights, overlaps (R, Q), X, T and (optionally) L.
  M = average over the cluster's symmetries of  -K/T + L (on A),   K = sum w S.S + sum X(R) - X(Q)
  R = tr_c e^M,   Y_ij = R_ij (l_i - l_j)/(e^l_i - e^l_j) in the eigenbasis of L,   E0/N >= -T ln lambda_max(Y).
Everything is rotation invariant, so the sector of A with Sz = 0 or 1/2 contains every multiplet of A once; tr_c needs the sectors
of the whole cluster with Sz(A) + Sz(c) (negative ones by spin flip).
The matrices X and L are stored in the basis of coupling paths; the conversion is by explicit Clebsch-Gordan states built here.
The cluster's symmetries come from the automorphisms of the periodic cell found in cells.py.
usage: python3 evaluate.py NAME [--L file.npy|zero|iterate N] [--drop j] [--flip j] [--scale j x]"""
import itertools, json, lzma, math, sys, time
import numpy as np
import scipy.linalg as sl
from fractions import Fraction as F
CERT = "/tmp/entropy_breaker_copy/certificates/"


# ---------- spin states ----------
def path_list(k):
    """2S -> list of coupling paths (0, 2S_1, 2S_12, ...), sorted by the reversed path (the order used in the file)."""
    p = [(0,)]
    for _ in range(k): p = [x + (x[-1] + d,) for x in p for d in (1, -1) if x[-1] + d >= 0]
    o = {}
    for x in p: o.setdefault(x[-1], []).append(x)
    return {q: sorted(v, key=lambda x: x[::-1]) for q, v in sorted(o.items())}


_conf = {}
def configs(k, up):
    """Bit masks of k spins with `up` spins up, ascending, and the lookup table."""
    if (k, up) not in _conf:
        c = np.array([sum(1 << i for i in t) for t in itertools.combinations(range(k), up)], dtype=np.int64); c.sort()
        inv = np.full(1 << k, -1, np.int32); inv[c] = np.arange(len(c))
        _conf[k, up] = c, inv
    return _conf[k, up]


_cg = {}
def coupled(k, up):
    """dict path -> vector on configs(k, up): the states with Sz = up - k/2, spin 1, 2, ..., k coupled one after the other.
    With these (Condon-Shortley) phases exchanges of neighbours have positive off-diagonal elements (tested in selftest)."""
    if k == 0: return {(0,): np.ones(1)} if up == 0 else {}
    if (k, up) in _cg: return _cg[k, up]
    conf, _ = configs(k, up)
    top = conf >> (k - 1) & 1                          # the last spin
    low = conf & ((1 << (k - 1)) - 1)
    U, D = np.nonzero(top)[0], np.nonzero(top == 0)[0]
    out, m2 = {}, 2 * up - k                           # m2 = 2 Sz of the k spins
    A = coupled(k - 1, up - 1) if 0 <= up - 1 <= k - 1 else {}
    B = coupled(k - 1, up) if up <= k - 1 else {}
    iu = configs(k - 1, up - 1)[1][low[U]] if A else None
    idn = configs(k - 1, up)[1][low[D]] if B else None
    for p in set(A) | set(B):
        q = p[-1]                                      # 2 S of the first k - 1 spins
        for d in (1, -1):
            Q = q + d
            if Q < 0 or abs(m2) > Q: continue
            # <S m-1/2, 1/2 1/2 | S+1/2 m>^2 = (S + m + 1/2)/(2S+1),   <S m+1/2, 1/2 -1/2 | S+1/2 m>^2 = (S - m + 1/2)/(2S+1)
            x, y = (q + m2 + 1) / (2 * (q + 1)), (q - m2 + 1) / (2 * (q + 1))
            a, b = (math.sqrt(max(x, 0)), math.sqrt(max(y, 0))) if d == 1 else (-math.sqrt(max(y, 0)), math.sqrt(max(x, 0)))
            v = np.zeros(len(conf))
            if p in A: v[U] = a * A[p][iu]
            if p in B: v[D] = b * B[p][idn]
            out[p + (Q,)] = v
    _cg[k, up] = out
    return out


def to_configs(X, k, up):
    """The matrix on configs(k, up) of the operator with one matrix X[2S] per total spin."""
    st, pl = coupled(k, up), path_list(k)
    n = len(configs(k, up)[0]); out = np.zeros((n, n))
    for q in pl:
        if q < abs(2 * up - k): continue
        V = np.array([st[p] for p in pl[q]])
        out += V.T @ (X[q] @ V)
    return out


# ---------- certificate ----------
def read(name):
    d = np.load(CERT + name + ".npz", allow_pickle=False)
    h = json.loads(str(d["head"]))
    (P, c), = h["clusters"]
    P, c = [tuple(p) for p in P], [tuple(p) for p in c]
    raw = np.frombuffer(lzma.decompress(d["data"].tobytes()), np.uint8).astype(np.int64)
    n = len(raw) // 2
    val = raw[:n] + 256 * raw[n:]; val = np.where(val >= 32768, val - 65536, val).astype(float)
    X, a = [], 0

    def take(val, a, k, step):
        out = {}
        for q, v in path_list(k).items():
            m = len(v); t = m * (m + 1) // 2; low = np.zeros((m, m)); r, s = np.tril_indices(m)
            low[r, s] = val[a:a + t] * step; low[s, r] = val[a:a + t] * step; a += t
            out[q] = low
        return out, a
    for (_, _, R, Q), step in zip(h["overlaps"], h["steps"]): x, a = take(val, a, len(R), step); X.append(x)
    assert a == len(val)
    L = None
    if "L" in d:
        raw = np.frombuffer(lzma.decompress(d["L"].tobytes()), np.uint8).reshape(4, -1).astype(np.int64)
        v = raw[0] + (raw[1] << 8) + (raw[2] << 16) + (raw[3] << 24); v = np.where(v >= 2 ** 31, v - 2 ** 32, v).astype(float)
        L, a = take(v, 0, len(P) - len(c), 2.0 ** -16); assert a == len(v)
    T, = h["T"]
    return dict(name=name, lattice=h["lattice"], P=P, c=c, T=T, X=X, L=L, overlaps=[([tuple(p) for p in R], [tuple(p) for p in Q]) for _, _, R, Q in h["overlaps"]],
                bonds=[(tuple(p), tuple(q), F(x)) for p, q, x in h["weights"][0]])


def symmetries(cert):
    """Permutations of the cluster's sites that extend to automorphisms of the periodic cell (the smallest listed cell of the certificate)."""
    import cells
    kind = {"kagome": "kagome", "shuriken": "shuriken", "honeycomb": "honeycomb", "shastry": "shastry", "pyrochlore": "pyrochlore-cubic"}[cert["lattice"].split(":")[0]]
    case = min((c for c in cells.CASES if c[2] == kind), key=lambda c: abs(np.linalg.det(np.array(c[3], float))))
    S, seen, bonds, canon, G, d, conv = cells.benchmark(case[2], case[3])
    Gam = cells.group(S, seen, bonds, canon, G, d)
    at = [seen[tuple(canon([conv(p)])[0].tolist())] for p in cert["P"]]
    where = {s: i for i, s in enumerate(at)}
    out = {tuple(where[int(g[s])] for s in at) for g in Gam if {int(g[s]) for s in at} == set(at)}
    return sorted(out)


# ---------- operators on the cluster ----------
class Sector:
    """The configurations of n spins with `up` spins up."""

    def __init__(s, n, up): s.n, s.up, (s.conf, s.inv) = n, up, configs(n, up)

    def bond(s, M, a, b, x):
        """M += x S_a . S_b"""
        A, B = s.conf >> a & 1, s.conf >> b & 1
        i = np.arange(len(s.conf))
        M[i, i] += x * np.where(A == B, .25, -.25)
        j = i[A != B]
        M[j, s.inv[s.conf[j] ^ (1 << a) ^ (1 << b)]] += .5 * x

    def split(s, sites):
        """Configurations grouped by the spins outside `sites`: rest -> (rows, masks on `sites` in their order)."""
        m = np.zeros(len(s.conf), np.int64)
        for k, a in enumerate(sites): m |= (s.conf >> a & 1) << k
        rest = [i for i in range(s.n) if i not in sites]
        r = np.zeros(len(s.conf), np.int64)
        for k, a in enumerate(rest): r |= (s.conf >> a & 1) << k
        return {int(b): (np.nonzero(r == b)[0], m[r == b]) for b in np.unique(r)}

    def place(s, M, sites, op, x):
        """M += x op, op(up') = the matrix on configs(len(sites), up')."""
        k = len(sites)
        for b, (rows, m) in s.split(sites).items():
            up = s.up - bin(b).count("1")
            j = configs(k, up)[1][m]
            M[np.ix_(rows, rows)] += x * op(up)[np.ix_(j, j)]

    def permuted(s, M, perm):
        """U M U^T for the permutation i -> perm[i] of the sites."""
        c = np.zeros(len(s.conf), np.int64)
        for i, p in enumerate(perm): c |= (s.conf >> i & 1) << p
        j = s.inv[c]
        out = np.empty_like(M); out[np.ix_(j, j)] = M
        return out


class Cached:
    """op(up) for an operator stored per total spin."""
    def __init__(s, X, k): s.X, s.k, s.m = X, k, {}
    def __call__(s, up):
        if up not in s.m: s.m[up] = to_configs(s.X, s.k, up)
        return s.m[up]


def exponent(cert, up, group, L=None, coef=None):
    """M in the sector `up`.  coef: factors of the overlap terms.  L: Cached operator on the sites of A (in the order of P)."""
    P, c, T = cert["P"], cert["c"], cert["T"]
    ix = {p: i for i, p in enumerate(P)}; n = len(P)
    s = Sector(n, up); M = np.zeros((len(s.conf),) * 2)
    for p, q, w in cert["bonds"]: s.bond(M, ix[p], ix[q], -float(w) / T)
    for j, ((R, Q), X) in enumerate(zip(cert["overlaps"], cert["Xop"])):
        f = 1. if coef is None else coef[j]
        s.place(M, [ix[p] for p in R], X, -f / T); s.place(M, [ix[p] for p in Q], X, f / T)
    if L is not None: s.place(M, [ix[p] for p in P if p not in c], L, 1.)
    if len(group) > 1: M = sum(s.permuted(M, g) for g in group) / len(group)
    return s, M


def trace_c(cert, spec):
    """R = tr_c e^(M - top) in the middle sector of A.  spec: up -> (Sector, eigenvalues, eigenvectors) for up >= n/2."""
    P, c = cert["P"], cert["c"]; n, nA = len(P), len(P) - len(c)
    ix = {p: i for i, p in enumerate(P)}; cs = [ix[p] for p in c]; As = [ix[p] for p in P if p not in c]
    upA = (nA + 1) // 2; cA, _ = configs(nA, upA); R = np.zeros((len(cA),) * 2)
    top = max(e[-1] for _, e, _ in spec.values())
    base = np.zeros(len(cA), np.int64)
    for k, a in enumerate(As): base |= (cA >> k & 1) << a
    for b in range(1 << len(c)):
        full = base.copy()
        for k, a in enumerate(cs): full |= (b >> k & 1) << a
        up = upA + bin(b).count("1")
        if up not in spec: full = full ^ ((1 << n) - 1); up = n - up
        s, e, V = spec[up]
        f = V[s.inv[full]] * np.exp((e - top) / 2)
        R += f @ f.T
    return R, top


def spectra(cert, group, L, coef=None, log=None):
    n, nA = len(cert["P"]), len(cert["P"]) - len(cert["c"]); upA = (nA + 1) // 2
    ups = {upA + b for b in range(len(cert["c"]) + 1)}
    ups = {max(u, n - u) for u in ups}
    out = {}
    for u in sorted(ups):
        t = time.time(); s, M = exponent(cert, u, group, L, coef)
        asym = float(np.abs(M - M.T).max()) if len(M) < 4000 else 0.
        t1 = time.time(); e, V = sl.eigh(M, overwrite_a=True, driver="evd", check_finite=False); del M
        out[u] = (s, e, V)
        if log: log(f"     sector up = {u}: {len(e)} states, built in {t1 - t:.0f} s, solved in {time.time() - t1:.0f} s, top {e[-1]:.9f} asymmetry {asym:.1e}", flush=True)
    return out


def floor(cert, group, L, coef=None, log=None, want_R=False):
    """-T ln lambda_max(Y)"""
    R, top = trace_c(cert, spectra(cert, group, L, coef, log))
    nA = len(cert["P"]) - len(cert["c"])
    l, U = np.linalg.eigh(L((nA + 1) // 2))
    d = (l[:, None] - l[None]) / 2
    with np.errstate(invalid="ignore", divide="ignore"): ker = np.where(np.abs(d) < 1e-7, 1., d / np.sinh(d))
    Y = (U.T @ R @ U) * ker * np.exp(-(l[:, None] + l[None]) / 2)
    ev = np.linalg.eigvalsh((Y + Y.T) / 2)
    v = -cert["T"] * (math.log(ev[-1]) + top)
    return (v, R, top, ev) if want_R else v


def selftest():
    """Phases of the coupled states: exchange of neighbours j, j+1 has +sqrt(d^2-1)/d between the two paths that differ at j+1; orthonormality."""
    for k in range(2, 8):
        for up in range((k + 1) // 2, k + 1):
            st = coupled(k, up); pl = [p for v in path_list(k).values() for p in v if p in st]
            V = np.array([st[p] for p in pl]); assert np.allclose(V @ V.T, np.eye(len(V)), atol=1e-13) and len(V) == V.shape[1]
            conf, inv = configs(k, up)
            for j in range(k - 1):
                a, b = conf >> j & 1, conf >> (j + 1) & 1
                P = np.zeros((len(conf),) * 2); P[inv[np.where(a == b, conf, conf ^ (3 << j))], np.arange(len(conf))] = 1
                D = V @ P @ V.T
                for x, p in enumerate(pl):
                    for y, r in enumerate(pl):
                        if x < y and p[:j + 1] == r[:j + 1] and p[j + 2:] == r[j + 2:]:
                            assert D[x, y] > 0, (p, r, D[x, y]); assert abs(D[x, y] - math.sqrt(1 - 1 / (p[j] + 1) ** 2)) < 1e-12
                        elif x < y: assert abs(D[x, y]) < 1e-12
    return True


if __name__ == "__main__":
    selftest()
    name = sys.argv[1]; opt = sys.argv[2:]
    cert = read(name)
    cert["Xop"] = [Cached(X, len(R)) for X, (R, _) in zip(cert["X"], cert["overlaps"])]
    group = symmetries(cert)
    n, nA = len(cert["P"]), len(cert["P"]) - len(cert["c"])
    print(f"{name}: {n} sites, c {cert['c']}, T {cert['T']:.6f}, {len(group)} cluster symmetries, overlaps {[len(R) for R, _ in cert['overlaps']]}", flush=True)
    coef = [1.] * len(cert["X"])
    if "--drop" in opt: coef[int(opt[opt.index("--drop") + 1])] = 0.
    if "--flip" in opt: coef[int(opt[opt.index("--flip") + 1])] = -1.
    if "--scale" in opt: coef[int(opt[opt.index("--scale") + 1])] = float(opt[opt.index("--scale") + 2])
    L = Cached(cert["L"], nA)
    t = time.time()
    v = floor(cert, group, L, coef, print)
    print(f"{name}: floor by my own evaluation {v:.10f}   (coefficients {coef}; {time.time() - t:.0f} s)", flush=True)
