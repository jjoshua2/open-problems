"""Proof of a floor from a certificate; see REPORT.md for the theorem and the error budget.

usage: python3 check.py certificates/NAME.npz ...
Exact integers and fractions: geometry, bond weights, periodic cells.  Double precision with counted rounding errors: the bound on
the largest eigenvalue of Y.  The stored numbers (temperatures, operators X) and the matrices L found here may be anything:
they decide how good the floor is, never whether it holds."""
import json, lzma, math, sys, time
from fractions import Fraction as Fr
import numpy as np
import lattices
from paths import paths, word, lower, raise_

u = 2.0 ** -53
STEP = 8 * u                                            # error of one exchange (a 2 x 2 rotation of rows), relative to the Frobenius norm
ELEM = 1e-14                                            # allowance for exp and sqrt, relative (over 40 units in the last place)


def gam(n): return 1.01 * n * u                         # error constant of a sum of n products, in any order
def fro(x): return float(np.linalg.norm(x)) * (1 + 1e-9)


# ---------- geometry ----------
def embeds(lat, cell, sites):
    """True if the sites stay different on the periodic cell (rows: translations in units of lat.T) in every orientation."""
    D = lattices.det([list(r) for r in cell])
    n = len(cell)
    cof = [[(-1) ** (i + j) * (lattices.det([[cell[a][b] for b in range(n) if b != j] for a in range(n) if a != i]) if n > 1 else 1) for j in range(n)] for i in range(n)]
    diff = {lattices.sub(p, q) for p in sites for q in sites if p < q}
    for M, _ in lat.ops:
        for v in diff:
            c = lat.lat(lattices.mul(M, v))
            if c is not None and all(sum(x * y for x, y in zip(c, r)) % D == 0 for r in cof): return False
    return True


def geometry(cert):
    """Checks every statement about sites, and returns the lattice and the bond weights per cluster."""
    lat = lattices.get(cert["lattice"])
    need = {}
    for b in lat.basis:
        for q, J in lat.around(b): k = lat.class_key(b, q); need[k] = need.get(k, 0) + J / (2 * len(lat.basis))
    full = []                                           # A, c and the image of A, which must stay apart on a periodic cell
    for P, c in cert["clusters"]:
        assert len(set(P)) == len(P) and all(lat.cell(p) for p in P) and set(P[-len(c):]) == set(c)
        A = P[:-len(c)]
        good = [h for h in lat.reflections(c) if not set(lat.whole(A, h)) & set(A)]
        assert good, "no symmetry keeps c and moves A off itself"
        full.append([set(P) | set(lat.whole(A, h)) for h in good])
    for i, j, R, Q in cert["overlaps"]:
        assert set(R) <= set(cert["clusters"][i][0]) and set(Q) <= set(cert["clusters"][j][0]) and len(set(R)) == len(R)
        assert any(lat.lat(lattices.sub(Q[0], lat.act(op, R[0]))) is not None and lat.whole(R, (op, lattices.sub(Q[0], lat.act(op, R[0])))) == list(Q) for op in lat.ops), "not a symmetry of the lattice"
    total, H = {}, []
    for w in cert["weights"]:
        H.append([(tuple(p), tuple(q), Fr(x)) for p, q, x in w])
        for p, q, x in H[-1]: k = lat.class_key(p, q); assert k in need; total[k] = total.get(k, 0) + x
    assert total == need, "bond weights do not add up to the Hamiltonian"
    cells = []
    for cell in cert["cells"]:
        if all(any(embeds(lat, cell, f) for f in fs) for fs in full): cells.append((abs(lattices.det([list(r) for r in cell])) * len(lat.basis), cell))
        else: print("   cluster does not fit on the cell", cell)
    return lat, H, cells


# ---------- exponent ----------
class Exponent:
    """M = average over the symmetries of the cluster of (-K / T + L on A), one matrix per total spin, with a bound on the error."""

    def __init__(s, lat, P, c, T, bonds, terms):
        s.P, s.nA, s.T, s.R = P, len(P) - len(c), T, paths(len(P))
        ix = {p: i for i, p in enumerate(P)}
        front = lambda sites: word([ix[p] for p in sites] + [i for i, p in enumerate(P) if p not in sites])
        s.group = [word([ix[m[p]] for p in P]) for m in lat.maps(P, P, len(P))]
        M, s.err = {S: np.zeros((n, n)) for S, n in s.R.dim.items()}, dict.fromkeys(s.R.dim, 0.)
        SS = {0: np.array([[-.75]]), 2: np.array([[.25]])}
        for p, q, x in bonds: s.put(M, front([p, q]), 2, SS, -float(x) / T)
        for sites, X, sign in terms: s.put(M, front(sites), len(sites), X, -sign / T)
        s.K = s.average(M, s.err)

    def put(s, M, w, n, X, factor):
        back = w[::-1]
        for S in M:
            a = np.zeros_like(M[S])
            for q, l in s.R.cut(n)[S]: a[l, l] = X[q] * factor
            M[S] += s.R.turn(back, S, a)
            s.err[S] += (2 * len(w) * STEP * 1.01 + 5 * u) * fro(a) + u * fro(M[S])

    def average(s, M, err):
        out = {}
        for S, m in M.items():
            o = np.zeros_like(m)
            for w in s.group: o += s.R.turn(w, S, m)
            o /= len(s.group)
            err[S] += (2 * max(map(len, s.group)) * STEP * 1.01 + (len(s.group) + 3) * u) * fro(m)
            out[S] = (o + o.T) / 2
        return out

    def matrix(s, L, e_L=0.):
        """M for the operators L on the first nA spins, and the bound per S."""
        err = dict(s.err)
        A = {}
        for S, n in s.R.dim.items():
            a = np.zeros((n, n))
            for q, l in s.R.cut(s.nA)[S]: a[l, l] = L[q]
            A[S] = a
        A = s.average(A, err)
        for S in A:
            A[S] += s.K[S]
            err[S] += e_L + u * fro(A[S])
        return A, err


def polar(V, m=64):
    """Bound on |V - V'| in Frobenius norm, V' the orthogonal matrix nearest to V:  |s - 1| <= |s^2 - 1| for every singular value.
    V^T V is summed over groups of m rows, which keeps the error constant small."""
    G = np.zeros((V.shape[1],) * 2)
    for i in range(0, len(V), m): x = V[i:i + m]; G += x.T @ x
    e = gam(m + len(V) // m + 2) * fro(V) ** 2
    G[np.diag_indices(len(G))] -= 1
    return (fro(G) + e) * 1.01


def propose(cert, lat, H, its, log=None):
    """Matrices L for every cluster, from the search program.  Not part of the proof."""
    from search import Problem
    big = max(len(P) for P, _ in cert["clusters"]) > 14
    p = Problem(lat, cert["clusters"], dt=np.float32 if big else np.float64, log=None,
                overlaps=[(i, j, R, dict(zip(R, Q))) for i, j, R, Q in cert["overlaps"]], weights=[(i, a, b, float(x)) for i, h in enumerate(H) for a, b, x in h])
    p.start(1.)
    p.X = [{q: m.astype(p.dt) for q, m in x.items()} for x in cert["X"]]
    p.lt = [math.log(T) for T in cert["T"]]
    out = []
    for i, (P, c) in enumerate(cert["clusters"]):
        v = p.refine(i, its, clip=1e-6 if big else 1e-7, m=8 if big else 12, log=log)
        if log: log(f"      proposal for cluster {i}: {v:.7f}", flush=True)
        A = p.C[i].A                                    # its order of the sites, then ours
        w = word([A.index(q) for q in P[:-len(c)]])
        out.append({q: paths(len(A)).turn(w, q, x.astype(float)) for q, x in p.L[i].items()})
    return out


# ---------- the bound ----------
def largest(Y):
    """Upper bound on the largest eigenvalue of the symmetric Y: t - Y has a floating-point Cholesky factor (Rump's bound)."""
    n = len(Y)
    t = float(np.linalg.eigvalsh(Y)[-1])
    step = 1e-10 * abs(t) + 1e-300
    while True:
        M = -Y
        M[np.diag_indices(n)] += t + step
        try: np.linalg.cholesky(M)
        except np.linalg.LinAlgError: step *= 4; continue
        g = gam(n + 4)
        return (t + step + 1.02 * g / (1 - g) * float(np.trace(M)) + 4 * u * (abs(t) + float(np.abs(Y.diagonal()).max()))) * (1 + 4 * u)


def cluster_floor(E, L):
    """Upper bound on ln lambda_max(Y) + (error of M)."""
    eig = {q: np.linalg.eigh((x + x.T) / 2) for q, x in L.items()}
    o, e_L, Lh = {}, 0., {}
    for q, (l, V) in eig.items():                       # L' = V' diag(l) V'^T defines L exactly, V' the orthogonal matrix nearest to V
        o[q] = polar(V)
        Y = V * l
        x = Y @ V.T; Lh[q] = (x + x.T) / 2
        e_L = max(e_L, (gam(len(l) + 3) * fro(Y) * fro(V) + 2.01 * o[q] * float(np.abs(l).max())) * 1.01)
    A, err = E.matrix(Lh, e_L)
    e_M, top, F, dev = 0., -np.inf, {}, {}
    for S in A:                                         # M' = W' diag(m) W'^T is the exponent used from here on
        m, W = np.linalg.eigh(A[S])
        d, Y = polar(W), W * m
        e = fro(A[S] - Y @ W.T) + gam(len(m) + 4) * fro(Y) * fro(W) + 2 * u * fro(A[S]) + 2.01 * d * float(np.abs(m).max())
        e_M = max(e_M, 1.01 * (e + err[S])); top = max(top, float(m[-1]))
        F[S], dev[S] = (m, W), d
        A[S] = None
    P, delta = {}, 0.
    for S, (m, W) in F.items():
        f = W * np.exp((m - top) / 2)
        P[S] = f @ f.T
        delta = max(delta, 2.01 * dev[S] + (gam(len(m)) + 3 * ELEM) * fro(f) ** 2)
    R = lower(E.R, [], E.nA, P)
    k = len(E.P) - E.nA
    delta = 2 ** k * delta * 1.01 + 2 ** (2 * k + 3) * u * max(fro(p) for p in P.values())        # tr_c 1 = 2^k; rounding of the sums
    lam = 0.
    for q, (l, V) in eig.items():
        n = len(l)
        RV = R[q] @ V
        X = V.T @ RV
        e = (delta + 2.01 * o[q] * fro(R[q]) + 2.1 * gam(n + 2) * fro(V) * fro(R[q])) * 1.01      # two products with the almost orthogonal V
        d = np.abs(l[:, None] - l[None]) / 2
        s = np.where(d < 1e-3, 1., d)
        ker = np.where(d < 1e-3, 1 - d * d / 6 + 7 * d ** 4 / 360, s / np.sinh(s)) * np.exp(-(l[:, None] + l[None]) / 2)
        Y = X * ker; Y = (Y + Y.T) / 2
        rough = 1e-12 * fro(Y)                          # kernel entries are good to 1e-12: exponents below 200, 5 elementary operations
        Y[np.diag_indices(n)] += e * np.exp(-l) * (1 + 1e-12)
        lam = max(lam, largest(Y) + rough * 1.01)
    return math.log(lam) + top + e_M + 1e-13 * (abs(math.log(lam)) + abs(top) + 1), e_M, delta


def load(path):
    d = np.load(path, allow_pickle=False)
    c = json.loads(str(d["head"]))
    tup = lambda x: tuple(tup(y) for y in x) if isinstance(x, list) else x
    c["clusters"] = [([tup(p) for p in P], [tup(p) for p in q]) for P, q in c["clusters"]]
    c["overlaps"] = [(i, j, [tup(p) for p in R], [tup(p) for p in Q]) for i, j, R, Q in c["overlaps"]]
    X, raw, a = [], np.frombuffer(lzma.decompress(d["data"].tobytes()), np.uint8), 0
    n = len(raw) // 2
    val = (raw[:n].astype(np.int32) | (raw[n:].astype(np.int32) << 8)).astype(np.uint16).view(np.int16)
    for (i, j, R, Q), step in zip(c["overlaps"], c["steps"]):
        x = {}
        for q, k in paths(len(R)).dim.items():
            t = k * (k + 1) // 2
            m = np.zeros((k, k)); m[np.tril_indices(k)] = val[a:a + t] * float(step); a += t
            x[q] = m + np.tril(m, -1).T
        X.append(x)
    assert a == len(val)
    c["X"] = X
    if "L" in d:                                        # otherwise the search program is asked for L
        raw = np.frombuffer(lzma.decompress(d["L"].tobytes()), np.uint8).reshape(4, -1).astype(np.uint32)
        val, a, c["L"] = sum(raw[b] << 8 * b for b in range(4)).astype(np.uint32).view(np.int32), 0, {}
        for q, k in paths(len(c["clusters"][0][0]) - len(c["clusters"][0][1])).dim.items():
            m = np.zeros((k, k)); m[np.tril_indices(k)] = val[a:a + k * (k + 1) // 2] * 2. ** -16; a += k * (k + 1) // 2
            c["L"][q] = m + np.tril(m, -1).T
    return c


def check(path, log=print, its=40, verbose=False):
    t0 = time.time()
    cert = load(path)
    lat, H, cells = geometry(cert)
    floor = 0.
    Ls = [cert["L"]] if "L" in cert else propose(cert, lat, H, its, log if verbose else None)
    if verbose: log(f"   proposals after {time.time() - t0:.0f} s", flush=True)
    for i, (P, c) in enumerate(cert["clusters"]):
        T = float(cert["T"][i])
        assert T > 0
        terms = [(R, x, 1) for (a, b, R, Q), x in zip(cert["overlaps"], cert["X"]) if a == i] + [(Q, x, -1) for (a, b, R, Q), x in zip(cert["overlaps"], cert["X"]) if b == i]
        E = Exponent(lat, P, c, T, H[i], terms)
        v, e_M, delta = cluster_floor(E, Ls[i])
        floor -= T * v * (1 + (4 * u if v > 0 else -4 * u))
        if log: log(f"   cluster {i}: {len(P)} sites, T = {T:.5f}, contribution {-T * v:.8f}, error of the exponent {e_M:.1e}, of its exponential {delta:.1e}  ({time.time() - t0:.0f} s)", flush=True)
    floor -= 1e-12
    down = math.floor(floor * 1e7) / 1e7
    log(f"{path}: E0/N >= {down:.7f}  PROVED for the infinite lattice and the cells with {sorted(n for n, _ in cells)} sites  ({time.time() - t0:.0f} s)", flush=True)
    return down, cells


if __name__ == "__main__":
    for name in sys.argv[1:]: check(name, verbose="-v" in sys.argv) if name != "-v" else None
