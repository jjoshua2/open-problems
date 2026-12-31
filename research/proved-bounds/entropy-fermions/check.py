"""Proof of a floor from a certificate; see REPORT.md for the theorem and the error budget.

usage: python3 check.py certificates/NAME.npz ...
Exact integers and fractions: geometry, weights, periodic cells.  Double precision with counted rounding errors: the bound on
the largest eigenvalue of Y.  The stored numbers (temperature, chemical potential, operators X) and the matrix L found here may be
anything: they decide how good the floor is, never whether it holds."""
import json, lzma, math, sys, time
from fractions import Fraction as Fr
import numpy as np
import lattices, models
from paths import paths, word, lower, raise_

u = 2.0 ** -53
STEP = 8 * u                                            # error of one exchange (2 x 2 rotations of rows), relative to the Frobenius norm
ELEM = 1e-14                                            # allowance for exp and sqrt, relative (over 40 units in the last place)


def gam(n): return 1.01 * n * u                         # error constant of a sum of n products, in any order
def fro(x): return float(np.linalg.norm(x)) * (1 + 1e-9)


# ---------- geometry ----------
def embeds(lat, cell, sites):
    """True if the sites stay different on the periodic cell (rows: translations in units of lat.T) in every orientation."""
    D = lattices.det([list(r) for r in cell])
    cof = [[(-1) ** (i + j) * cell[1 - i][1 - j] for j in range(2)] for i in range(2)]
    diff = {lattices.sub(p, q) for p in sites for q in sites if p < q}
    for M, _ in lat.ops:
        for v in diff:
            c = lat.lat(lattices.mul(M, v))
            if c is not None and all(sum(x * y for x, y in zip(c, r)) % D == 0 for r in cof): return False
    return True


def geometry(cert, lat):
    """Checks every statement about sites; returns the weights and all sites that must stay apart on a cell (one list per symmetry i)."""
    P, c = cert["cluster"], cert["center"]
    assert len(set(P)) == len(P) and P[-len(c):] == c and all(lat.cell(p) for p in P)
    A = P[:-len(c)]
    good = [h for h in lat.reflections(c) if not set(lat.whole(A, h)) & set(A)]
    assert good, "no symmetry keeps c and moves A off itself"
    for R, Q in cert["overlaps"]:
        assert set(R) <= set(P) and set(Q) <= set(P) and len(set(R)) == len(R)
        assert any(lat.whole(R, (op, lattices.sub(Q[0], lat.act(op, R[0])))) == list(Q) for op in lat.ops), "not a symmetry of the lattice"
    need = {(): Fr(1)}                                  # one site term and the bonds of each class, per site
    for b in lat.basis:
        for q, J in lat.around(b): k = lat.class_key(b, q); need[k] = need.get(k, 0) + J / 2
    assert len(lat.basis) == 1
    total, H = {}, []
    for sites, x in cert["weights"]:
        sites, x = tuple(sites), Fr(x)
        assert set(sites) <= set(P) and len(set(sites)) == len(sites) <= 2
        k = lat.class_key(*sites) if len(sites) == 2 else ()
        total[k] = total.get(k, 0) + x; H.append((sites, k, x))
    assert total == need, "weights do not add up to the energy per site"
    return H, [set(P) | set(lat.whole(A, h)) for h in good]


# ---------- exponent ----------
class Exponent:
    """M = average over the symmetries of the cluster of ((mu n - K) / T + L on A), one matrix per sector, with a bound on the error."""

    def __init__(s, lat, model, P, c, T, mu, weights, terms):
        kind, site, bond = model
        s.P, s.nA, s.T, s.R, s.kind = P, len(P) - len(c), T, paths(len(P), kind), kind
        ix = {p: i for i, p in enumerate(P)}
        front = lambda sites: word([ix[p] for p in sites] + [i for i, p in enumerate(P) if p not in sites])
        s.group = [word([ix[m[p]] for p in P]) for m in lat.maps(P, P, len(P))]
        M, s.err = {S: np.zeros((n, n)) for S, n in s.R.dim.items()}, dict.fromkeys(s.R.dim, 0.)
        for sites, k, x in weights: s.put(M, front(sites), len(sites), bond[k] if k else site, -float(x) / T)
        for sites, X, sign in terms: s.put(M, front(sites), len(sites), X, -sign / T)
        for S, m in M.items():                          # sum of n over the sites divided by their number: S[0] / len(P)
            m[np.diag_indices(len(m))] += mu * S[0] / (len(P) * T)
            s.err[S] += 5 * u * (abs(mu) * S[0] / (len(P) * T) + fro(m))
        s.K = s.average(M, s.err)

    def put(s, M, w, n, X, factor):
        back = w[::-1]
        for S in M:
            a = np.zeros_like(M[S])
            for q, l in s.R.cut(n)[S]: a[l, l] = X[q] * factor     # X: exact, or good to 2 u (roots, sums of three terms)
            M[S] += s.R.turn(back, S, a)
            s.err[S] += (2 * len(w) * STEP * 1.01 + 8 * u) * fro(a) + u * fro(M[S])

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


def propose(cert, lat, model, its, log=None):
    """A matrix L from the search program.  Not part of the proof."""
    from search import Problem
    P, c = cert["cluster"], cert["center"]
    big = len(P) > (6 if model[0] == "hubbard" else 8)
    p = Problem(lat, model, 0., [(P, c)], dt=np.float32 if big else np.float64, log=None,
                overlaps=[(0, 0, R, dict(zip(R, Q))) for R, Q in cert["overlaps"]], weights=[(0, tuple(q), float(Fr(x))) for q, x in cert["weights"]])
    p.start(1., cert["mu"])
    p.X, p.lt = [{q: m.astype(p.dt) for q, m in x.items()} for x in cert["X"]], [math.log(cert["T"])]
    v = p.refine(0, cert.get("steps_L", 14) if big else its, clip=1e-6 if big else 1e-7, m=8 if big else 12, log=log, precision=np.float32 if big else None)
    if log: log(f"      proposal: {v:.7f}", flush=True)
    A = p.C[0].A                                        # its order of the sites, then ours
    w = word([A.index(q) for q in P[:-len(c)]])
    return {q: paths(len(A), model[0]).turn(w, q, x.astype(float)) for q, x in p.L[0].items()}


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
    k = {"hubbard": 4, "tj": 3}[E.kind] ** (len(E.P) - E.nA)                                       # tr_c 1
    delta = k * delta * 1.01 + k * (k + 6) * u * max(fro(p) for p in P.values())                 # rounding of the sums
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
    for k in ("cluster", "center"): c[k] = [tup(p) for p in c[k]]
    c["overlaps"] = [([tup(p) for p in R], [tup(p) for p in Q]) for R, Q in c["overlaps"]]
    c["weights"] = [([tup(p) for p in q], x) for q, x in c["weights"]]
    kind = "tj" if c["model"][0] == "tj" else "hubbard"
    raw, a = np.frombuffer(lzma.decompress(d["data"].tobytes()), np.uint8), 0
    n = len(raw) // 2
    val, c["X"] = (raw[:n].astype(np.int32) | (raw[n:].astype(np.int32) << 8)).astype(np.uint16).view(np.int16), []
    for (R, Q), step in zip(c["overlaps"], c["steps"]):
        x = {}
        for q, k in paths(len(R), kind).dim.items():
            t = k * (k + 1) // 2
            m = np.zeros((k, k)); m[np.tril_indices(k)] = val[a:a + t] * float(step); a += t
            x[q] = m + np.tril(m, -1).T
        c["X"].append(x)
    assert a == len(val)
    return c


def check(path, log=print, its=25, verbose=False, keep=None):
    """Proves E0/V >= value + mu n for every density n; returns (value rounded down, mu, sites that must stay apart, lattice)."""
    t0, cert = time.time(), load(path)
    kind, *par = cert["model"]
    lat, model = getattr(models, kind)(*(float(Fr(x)) for x in par))
    weights, apart = geometry(cert, lat)
    T, mu = float(cert["T"]), float(cert["mu"])
    assert T > 0
    L = propose(cert, lat, model, its, log if verbose else None)
    if keep: np.savez(keep, **{f"{N}_{d}": x for (N, d), x in L.items()})                # for occupation.py
    if verbose: log(f"   proposal after {time.time() - t0:.0f} s", flush=True)
    terms = [t for (R, Q), x in zip(cert["overlaps"], cert["X"]) for t in ((R, x, 1), (Q, x, -1))]
    E = Exponent(lat, model, cert["cluster"], cert["center"], T, mu, weights, terms)
    v, e_M, delta = cluster_floor(E, L)
    value = math.floor((-T * v - 1e-12 - 4 * u * abs(T * v)) * 1e7) / 1e7
    log(f"{path}: {kind} {par}: E0/V >= {value:.7f} + {mu:.7f} n  PROVED  (at n = {cert['n0']}: {value + mu * cert['n0']:.6f})   {len(cert['cluster'])} sites, "
        f"error of the exponent {e_M:.1e}, of its exponential {delta:.1e}  ({time.time() - t0:.0f} s)", flush=True)
    return value, mu, apart, lat


if __name__ == "__main__":
    for name in sys.argv[1:]: check(name, verbose="-v" in sys.argv) if name != "-v" else None
