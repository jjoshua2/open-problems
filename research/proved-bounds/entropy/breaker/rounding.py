"""Are the error bounds of check.py real bounds?  The exponent M and R = tr_c e^M' are computed again in 80-bit arithmetic (numpy longdouble)
with my own row operations and my own exponential (scaling, Taylor, squaring); the true errors of the double precision results are
compared with the bounds err, e_M and delta that check.py (run unchanged, from the copy) assigns to them.
usage: python3 rounding.py NAME ..."""
import sys, math
import numpy as np
sys.path.insert(0, "/tmp/entropy_breaker_copy")
import check, paths as author
import evaluate as ev
ld = np.longdouble
assert np.finfo(ld).eps < 2e-19


def rotate(word, k, S, A):
    """D A D^T in longdouble, D = product of exchanges of neighbours in the path basis of k spins, total spin S (2S)."""
    pl = ev.path_list(k)[S]; at = {p: i for i, p in enumerate(pl)}
    A = A.astype(ld).copy()
    for j in word:
        neg = [a for a, p in enumerate(pl) if p[j] == p[j + 2] and p[j] == 0]
        up = [a for a, p in enumerate(pl) if p[j] == p[j + 2] and p[j] > 0 and p[j + 1] > p[j]]
        lo = [at[pl[a][:j + 1] + (pl[a][j] - 1,) + pl[a][j + 2:]] for a in up]
        d = np.array([pl[a][j] + 1 for a in up], dtype=ld); c = 1 / d; o = np.sqrt((d - 1) * (d + 1)) / d
        for _ in range(2):                             # rows, then columns by transposing
            A[neg] = -A[neg]
            if up: x, y = A[up].copy(), A[lo].copy(); A[up] = -c[:, None] * x + o[:, None] * y; A[lo] = o[:, None] * x + c[:, None] * y
            A = A.T.copy()
    return A


def lift(k, n, X, S):
    """Block matrix of X (on the first n of k spins) in the path basis."""
    pl = ev.path_list(k)[S]; small = {q: {p: i for i, p in enumerate(v)} for q, v in ev.path_list(n).items()}
    q = np.array([p[n] for p in pl]); tail = [p[n:] for p in pl]; ix = np.array([small[p[n]][p[:n + 1]] for p in pl])
    A = np.zeros((len(pl),) * 2, ld); groups = {}
    for a, t in enumerate(tail): groups.setdefault(t, []).append(a)
    for t, r in groups.items(): A[np.ix_(r, r)] = X[t[0]][np.ix_(ix[r], ix[r])].astype(ld)
    return A


def expm(A):
    n = max(0, int(math.ceil(math.log2(float(np.abs(A).sum(1).max()) + 1e-30))) + 4); B = A / ld(2) ** n
    E = np.eye(len(A), dtype=ld); P = E.copy()
    for k in range(1, 16): P = P @ B / k; E = E + P
    for _ in range(n): E = E @ E; E = (E + E.T) / 2
    return E


for name in sys.argv[1:]:
    cert = check.load(f"/tmp/entropy_breaker_copy/certificates/{name}.npz"); lat, H, cells = check.geometry(cert)
    (P, c), = cert["clusters"]; T = float(cert["T"][0]); k, nA = len(P), len(P) - len(c)
    terms = [(R, x, 1) for (a, b, R, Q), x in zip(cert["overlaps"], cert["X"])] + [(Q, x, -1) for (a, b, R, Q), x in zip(cert["overlaps"], cert["X"])]
    E = check.Exponent(lat, P, c, T, H[0], terms)
    # what cluster_floor does, with its intermediate results kept
    grab = {}
    lower, matrix, largest = check.lower, E.matrix, check.largest
    def m2(L, e): r = matrix(L, e); grab["A"] = {S: x.copy() for S, x in r[0].items()}; grab["err"] = dict(r[1]); grab["L"] = L; grab["e_L"] = e; return r
    def l2(*a): r = lower(*a); grab["R"] = r; return r
    E.matrix, check.lower = m2, l2
    v, e_M, delta = check.cluster_floor(E, cert["L"]); check.lower = lower
    # 80-bit
    ix = {p: i for i, p in enumerate(P)}; front = lambda s: author.word([ix[p] for p in s] + [i for i, p in enumerate(P) if p not in s])
    SS = {0: np.array([[ld(-3) / 4]]), 2: np.array([[ld(1) / 4]])}
    worst, M = 0., {}
    for S in ev.path_list(k):
        A = lift(k, nA, cert["L"], S)
        for p, q, x in H[0]: A = A + rotate(front([p, q])[::-1], k, S, lift(k, 2, {s: m * (-(ld(x.numerator) / ld(x.denominator)) / ld(T)) for s, m in SS.items()}, S))
        for sites, X, sign in terms: A = A + rotate(front(sites)[::-1], k, S, lift(k, len(sites), {s: m.astype(ld) * (-sign / ld(T)) for s, m in X.items()}, S))
        A = sum(rotate(w, k, S, A) for w in E.group) / len(E.group); M[S] = A = (A + A.T) / 2
        true = float(np.sqrt(((A - grab["A"][S].astype(ld)) ** 2).sum())); worst = max(worst, true / grab["err"][S])
        if S == max(ev.path_list(k), key=lambda s: len(ev.path_list(k)[s])): print(f"{name}: largest block 2S = {S}, {len(A)} states: true error of the exponent {true:.2e} (Frobenius), bound {grab['err'][S]:.2e}")
    print(f"   exponent: largest (true error)/(bound) over all spins {worst:.4f}; e_M {e_M:.2e}, part from L {grab['e_L']:.2e}")
    top = max(float(np.linalg.eigvalsh(A.astype(float))[-1]) for A in M.values())
    R = {q: np.zeros((len(v_), len(v_)), ld) for q, v_ in ev.path_list(nA).items()}
    for S, A in M.items():
        X = expm(A - ld(top) * np.eye(len(A), dtype=ld)); pl = ev.path_list(k)[S]; g = {}
        for a, p in enumerate(pl): g.setdefault(p[nA:], []).append(a)
        for t, r in g.items(): R[t[0]] += ld(S + 1) / ld(t[0] + 1) * X[np.ix_(r, r)]          # rows in the order of the paths of A
    # check.py's R belongs to M' (its own exponent, within e_M) and its own `top`; compare after removing the known shift
    tc = max(float(np.linalg.eigh(x)[0][-1]) for x in grab["A"].values())
    diff = max(float(np.linalg.norm((R[q] * np.exp(ld(top) - ld(tc)) - grab["R"][q]).astype(float), 2)) for q in R)
    print(f"   R = tr_c e^M: true error {diff:.2e}, allowed by the bounds {delta + (math.exp(e_M) - 1) * 2 ** (k - nA):.2e} (delta {delta:.2e})")
    lam = -9e9
    for q, x in cert["L"].items():
        l, U = np.linalg.eigh(x); d = (l[:, None] - l[None]) / 2; d = np.where(np.abs(d) < 1e-7, 1e-7, d)
        Y = (U.T @ R[q].astype(float) @ U) * (d / np.sinh(d)) * np.exp(-(l[:, None] + l[None]) / 2); lam = max(lam, float(np.linalg.eigvalsh((Y + Y.T) / 2)[-1]))
    print(f"   floor: 80-bit exponent {-T * (math.log(lam) + top):.10f}, check.py before rounding down {-T * v:.10f}", flush=True)
