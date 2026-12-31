"""The certificate again in the occupation basis, sector by sector (N_up, N_down), also for clusters too large for fullspace.py (10 t-J or 8 Hubbard sites).
Nothing of paths.py enters except the list of coupling paths, which is needed to read X and L; exchanges, hopping, marginals and signs are written here
a second time.  The floor -T ln lambda_max(Y) + mu n must agree with check.py.

usage: python3 occupation.py certificates/tj04_box8.npz     (seconds; 10 t-J or 8 Hubbard sites: some minutes and 3 GB)
L is taken from build/NAME_L.npz if replay.py left it there, otherwise it is computed as in check.py."""
import json, math, os, sys, time
from fractions import Fraction as Fr
import numpy as np
import check, models
from paths import paths

UP, DN = np.array([0, 0, 1, 1]), np.array([0, 1, 0, 1])          # a site holds 0: nothing, 1: down, 2: up, 3: c'_up c'_down |0>


class Space:
    """States of n sites as rows of digits (first site first); |d> = C'_1(d_1) C'_2(d_2) .. |0>.  sectors: (N_up, N_down) -> numbers of the states."""

    def __init__(s, n, base):
        s.n, s.base = n, base
        s.digits = np.arange(base ** n)[:, None] // base ** np.arange(n - 1, -1, -1)[None] % base
        s.up, s.dn = UP[s.digits].sum(1), DN[s.digits].sum(1)
        s.sectors = {(a, b): np.nonzero((s.up == a) & (s.dn == b))[0] for a in range(n + 1) for b in range(n + 1) if a + b <= n or base == 4}
        s.place = np.zeros(base ** n, np.int64)                   # number of a state within its sector
        for st in s.sectors.values(): s.place[st] = np.arange(len(st))

    def number(s, digits): return digits @ (s.base ** np.arange(s.n - 1, -1, -1))


def multiplets(n, kind, base):
    """(N, 2S) -> for every M = S, S - 1, .., -S the matrix (coupling path, state of the sector N_up, N_down) of the states |path, M>."""
    old, rows, prev = Space(0, base), {((0, 0),): 0}, {(0, 0): [np.ones((1, 1))]}
    for m in range(1, n + 1):
        space, names, level = Space(m, base), paths(m, kind).p, {}
        for (N, d), plist in names.items():
            last = {}
            for r, p in enumerate(plist): last.setdefault(p[-2], []).append((r, rows[p[:-1]]))
            level[N, d] = []
            for i in range(d + 1):
                M, st = d - 2 * i, space.sectors[(N + d - 2 * i) // 2, (N - d + 2 * i) // 2]        # M stands for 2 M
                B = np.zeros((len(plist), len(st)))
                for (N1, d1), pairs in last.items():
                    r, from_ = np.array(pairs).T
                    a, b = math.sqrt(max(d1 + 1 + M, 0) / (2 * d1 + 2)), math.sqrt(max(d1 + 1 - M, 0) / (2 * d1 + 2))
                    if N1 == N: parts = [(0, M, 1.)]                                        # digit of the new site, 2 M of the others, coefficient
                    elif N1 == N - 2: parts = [(3, M, 1.)]
                    elif d == d1 + 1: parts = [(2, M - 1, a), (1, M + 1, b)]
                    else: parts = [(2, M - 1, -b), (1, M + 1, a)]
                    for digit, M1, x in parts:
                        if abs(M1) > d1: continue
                        col = np.nonzero(st % base == digit)[0]
                        B[np.ix_(r, col)] = x * prev[N1, d1][(d1 - M1) // 2][np.ix_(from_, old.place[st[col] // base])]
                level[N, d].append(B)
        old, prev, rows = space, level, {p: r for plist in names.values() for r, p in enumerate(plist)}
    return prev


def operator(X, space, vec):
    """The operator with path matrices X, one matrix per sector (N_up, N_down) of k sites."""
    out = {S: np.zeros((len(st),) * 2) for S, st in space.sectors.items()}
    for (N, d), level in vec.items():
        for i, b in enumerate(level): out[(N + d - 2 * i) // 2, (N - d + 2 * i) // 2] += b.T @ X[N, d] @ b
    return out


def carried(space, part, small, order, st):
    """Matrix over the states st of the operator that acts on the sites order[0], order[1], .. as small does on the k sites of the space part."""
    k, d = part.n, space.digits[st][:, order]
    odd, s = (UP[d] + DN[d]) % 2, np.ones(len(st))
    for a in range(space.n):
        for b in range(a + 1, space.n):
            if order[a] > order[b]: s = s * (1 - 2 * odd[:, a] * odd[:, b])
    a = d[:, :k] @ (space.base ** np.arange(k - 1, -1, -1))
    r = d[:, k:] @ (space.base ** np.arange(space.n - k - 1, -1, -1))
    out = np.zeros((len(st),) * 2)
    for x in np.unique(r):                                        # the other sites keep their state
        i = np.nonzero(r == x)[0]
        m = small[part.up[a[i[0]]], part.dn[a[i[0]]]]
        j = part.place[a[i]]; out[np.ix_(i, i)] = m[np.ix_(j, j)] * (s[i][:, None] * s[i][None])
    return out


def bond(space, i, j, t, J, st):
    """-t sum (c'_i c_j + c'_j c_i) + J (S_i.S_j - n_i n_j / 4) over the states st, from the action on every state."""
    i, j = min(i, j), max(i, j)
    d, out = space.digits[st], np.zeros((len(st),) * 2)
    between = (UP[d] + DN[d])[:, i + 1:j].sum(1)
    for spin, w in ((UP, 2), (DN, 1)):
        for x, y in ((i, j), (j, i)):                             # c'_x c_y
            a = np.nonzero((spin[d[:, y]] == 1) & (spin[d[:, x]] == 0))[0]
            new = d[a].copy(); new[:, y] -= w; new[:, x] += w
            good = new[:, x] < space.base; a, new = a[good], new[good]                       # no doubly occupied site in the t-J model
            mid = between[a] + (DN[d[a, i]] if w == 2 else UP[d[a, j]])                       # electrons between the two modes: up before down on every site
            out[space.place[space.number(new)], a] -= t * (-1.) ** mid
    if J:
        a = np.nonzero((d[:, i] != d[:, j]) & (d[:, i] > 0) & (d[:, j] > 0))[0]
        new = d[a].copy(); new[:, [i, j]] = new[:, [j, i]]
        out[a, a] -= J / 2; out[space.place[space.number(new)], a] += J / 2
    return out


def main(path):
    t0, cert = time.time(), check.load(path)
    kind, *par = cert["model"]; par = [float(Fr(x)) for x in par]
    lat, model = getattr(models, kind)(*par)
    base, P = 3 if kind == "tj" else 4, cert["cluster"]
    n, T, mu, ix = len(P), cert["T"], cert["mu"], {p: i for i, p in enumerate(P)}
    keep = os.path.join(os.path.dirname(os.path.abspath(__file__)), "build", os.path.basename(path)[:-4] + "_L.npz")
    if os.path.exists(keep) and os.path.getmtime(keep) > os.path.getmtime(path): L = {tuple(map(int, k.split("_"))): v for k, v in np.load(keep).items()}
    else: L = check.propose(cert, lat, model, 25)
    full = lambda sites: [ix[s] for s in sites] + [i for i in range(n) if P[i] not in sites]
    space, terms, spaces, vec = Space(n, base), [], {}, {}
    for k in {len(R) for R, _ in cert["overlaps"]} | {n - 1}: spaces[k], vec[k] = Space(k, base), multiplets(k, model[0], base)
    for (R, Q), X in zip(cert["overlaps"], cert["X"]):
        k = len(R); small = operator(X, spaces[k], vec[k]); terms += [(k, small, full(R), -1 / T), (k, small, full(Q), 1 / T)]
    A, big_L = spaces[n - 1], operator(L, spaces[n - 1], vec[n - 1]); terms.append((n - 1, big_L, list(range(n)), 1.))
    vec.clear()
    group = [[ix[m[p]] for p in P] for m in lat.maps(P, P, n)]
    eig, top = {}, -np.inf
    for S, st in space.sectors.items():
        if S[0] < S[1]: continue                                 # the image of (N_down, N_up) under a flip of all spins
        M = sum(f * carried(space, spaces[k], small, order, st) for k, small, order, f in terms)
        M[np.diag_indices(len(st))] += mu * sum(S) / (n * T)
        for sites, x in cert["weights"]:
            i, x = [ix[s] for s in sites], float(Fr(x))
            if len(i) == 1:
                if base == 4: M[np.diag_indices(len(st))] -= x * par[0] / T * (space.digits[st][:, i[0]] == 3)
            else: M -= x * bond(space, *i, 1. if lat.r2(*sites) == 1 else par[1], par[0] if kind == "tj" else 0., st) / T
        out = np.zeros_like(M)
        for g in group:                                          # V M V', V C'_j V' = C'_g(j)
            d = space.digits[st][:, g]
            odd, s = (UP[d] + DN[d]) % 2, np.ones(len(st))
            for a in range(n):
                for b in range(a + 1, n):
                    if g[a] > g[b]: s = s * (1 - 2 * odd[:, a] * odd[:, b])
            back = space.place[space.number(d)]
            out += M[np.ix_(back, back)] * (s[:, None] * s[None])
        w, v = np.linalg.eigh((out + out.T) / 2 / len(group))
        eig[S] = w, v; top = max(top, w[-1])
    marg = {S: np.zeros((len(st),) * 2) for S, st in A.sectors.items() if S[0] >= S[1]}
    for S, (w, v) in eig.items():
        f = v * np.exp((w - top) / 2); E, st = f @ f.T, space.sectors[S]
        for flip in (0, 1) if S[0] == S[1] + 1 else (0,):         # (a + 1, a) also gives (a, a + 1)
            dig, sign = space.digits[st], np.ones(len(st))
            if flip: sign = (-1.) ** (dig == 3).sum(1); dig = np.array([0, 2, 1, 3])[dig]
            for d in range(base):                                # the last site is traced out
                a = np.nonzero(dig[:, -1] == d)[0]
                q = S[flip] - UP[d], S[1 - flip] - DN[d]
                if q not in marg or not len(a): continue
                x = A.place[A.number(dig[a][:, :-1])]
                marg[q][np.ix_(x, x)] += E[np.ix_(a, a)] * (sign[a][:, None] * sign[a][None])
    lam = 0.
    for q in marg:
        l, V = np.linalg.eigh(big_L[q])
        d = l[:, None] - l[None]; near = abs(d) < 1e-7
        ker = np.where(near, np.exp(-l)[:, None], d / np.where(near, 1., np.exp(l)[:, None] - np.exp(l)[None]))
        Y = V.T @ marg[q] @ V * ker
        lam = max(lam, np.linalg.eigvalsh((Y + Y.T) / 2)[-1])
    print(f"{path}: occupation basis {-T * (math.log(lam) + top):.9f}, {len(group)} symmetries, {len(eig)} sectors, {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    store = os.path.join(os.path.dirname(os.path.abspath(check.__file__)), "certificates", "floors.json")
    store = json.load(open(store)) if os.path.exists(store) else {}
    for x in sys.argv[1:]:
        if not x.endswith(".npz"): continue
        main(x); name = os.path.basename(x)[:-4]
        if name in store: print(f"{x}: check.py (stored by replay.py) {store[name]:.7f}", flush=True)
        else: check.check(x)
