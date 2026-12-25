"""The theorem itself under attack: small periodic cells with exact ground states, and random certificates.

For a small cell (graph and automorphisms from cells.py) take a random site or bond c, a random automorphism i that keeps c, a random set A
with A and i(A) disjoint, random overlaps R -> h(R), random operators X, a random T, L random or improved by a few steps, X random or improved by
a few gradient steps.  Then for the exact ground state psi, for the first excited states and for random states of the cell:
  a   average over all automorphisms g of <psi| K_g |psi> = E(psi)/N
  b   S(c|A) >= 0 in the averaged marginal
  c   -T ln lambda_max(Y) <= tr K rho - T S(c|A) <= E(psi)/N.
The smallest distance in c is printed: a violation would be a counterexample, a small distance shows that the test is sharp.
usage: python3 random_test.py SECONDS SEED"""
import math, sys, time
import numpy as np
import scipy.sparse as sp, scipy.sparse.linalg as spl
import cells, evaluate as ev

CELLS = [("kagome", [[2, 0], [0, 2]], {"J": 1.}), ("kagome", [[2, 0], [0, 3]], {"J": 1.}), ("kagome", [[2, 1], [-1, 2]], {"J": 1.}), ("shuriken", [[2, 0], [0, 1]], {"J": 1.}),
         ("shastry", [[2, 0], [0, 2]], {"J": .7, "Jd": 1.}), ("shastry", [[2, 0], [0, 2]], {"J": .8, "Jd": 1.}), ("honeycomb", [[3, 0], [0, 3]], {"J": 1., "J2": .2}),
         ("honeycomb", [[2, 1], [-1, 3]], {"J": 1., "J2": 0.}), ("honeycomb", [[2, 2], [4, -2]], {"J": 1., "J2": 0.})]


def cell(kind, ext):
    try: S, seen, bonds, canon, G, d, conv = cells.benchmark(kind, ext)
    except AssertionError as e: return None
    return S, bonds, cells.group(S, seen, bonds, canon, G, d)


def states(N, bonds, J, rng):
    """(energy per site, state on all 2^N configurations as (configs, vector)) for low eigenstates in the lowest sector and one random state."""
    up = N // 2 if N % 2 == 0 else (N + 1) // 2
    conf, inv = ev.configs(N, up); i = np.arange(len(conf)); H = sp.csr_matrix((len(i),) * 2)
    for (a, b), k in bonds.items():
        x = J[k]
        if not x: continue
        A, B = conf >> a & 1, conf >> b & 1; j = i[A != B]
        H = H + sp.csr_matrix((x * np.where(A == B, .25, -.25), (i, i)), H.shape) + sp.csr_matrix((np.full(len(j), .5 * x), (inv[conf[j] ^ (1 << a) ^ (1 << b)], j)), H.shape)
    e, V = spl.eigsh(H, k=3, which="SA", tol=1e-11)
    out = [(e[k] / N, V[:, k]) for k in np.argsort(e)]
    v = rng.normal(size=len(i)); v /= np.linalg.norm(v); out.append((float(v @ (H @ v)) / N, v))
    return conf, out


def marginal(conf, v, sites):
    """Reduced density matrix (2^k) of a real state on the ordered sites."""
    m = np.zeros(len(conf), np.int64); r = np.zeros(len(conf), np.int64)
    for k, a in enumerate(sites): m |= (conf >> int(a) & 1) << k
    mask = sum(1 << int(a) for a in sites); rest = conf & ~mask
    _, r = np.unique(rest, return_inverse=True)
    M = np.zeros((1 << len(sites), r.max() + 1)); M[m, r] = v
    return M @ M.T


def ent(r): w = np.linalg.eigvalsh(r); w = w[w > 1e-14]; return float(-(w * np.log(w)).sum())


def full_op(X, k):
    """2^k matrix from matrices per total spin."""
    out = np.zeros((1 << k,) * 2)
    for up in range(k + 1): c = ev.configs(k, up)[0]; out[np.ix_(c, c)] = ev.to_configs(X, k, up)
    return out


def place(X, at, n):
    k = len(at); order = list(at) + [i for i in range(n) if i not in at]
    # bit j of the small index is site at[j]; axis 0 of the reshaped tensor is the highest bit
    big = np.kron(np.eye(1 << (n - k)), X).reshape((2,) * (2 * n))
    ax = [n - 1 - order.index(n - 1 - a) for a in range(n)]
    return big.transpose(ax + [n + a for a in ax]).reshape(1 << n, 1 << n)


SS = np.array([[.25, 0, 0, 0], [0, -.25, .5, 0], [0, .5, -.25, 0], [0, 0, 0, .25]])


def one(rng, S, bonds, Gam, J, conf, st, log):
    N = len(S)
    for _ in range(200):
        two = rng.random() < .4
        c = list(max(bonds, key=lambda _: rng.random())) if two else [int(rng.integers(N))]
        keep = [g for g in Gam if set(g[c].tolist()) == set(c)]
        i = keep[int(rng.integers(len(keep)))]
        A, bad = [], set(c) | {int(np.nonzero(i == s)[0][0]) for s in c}
        for s in sorted(range(N), key=lambda s: (sum(1 for a in A + c if (min(a, s), max(a, s)) in bonds) * -1, rng.random())):
            if len(A) >= int(rng.integers(3, 9 - len(c))): break
            if s in bad or s in c: continue
            T = A + [s]; im = {int(i[a]) for a in T}
            if im & set(T) or im & set(c): continue
            A.append(s)
        P = A + c
        if len(A) < 3: continue
        inside = [(a, b) for a, b in bonds if a in P and b in P]
        orb, need = {}, {}
        for e in bonds:
            if e in orb: continue
            o = {(min(int(a), int(b)), max(int(a), int(b))) for a, b in zip(Gam[:, e[0]], Gam[:, e[1]])}
            for f in o: orb[f] = len(need)
            need[len(need)] = J[bonds[e]] * len(o) / N
        have = {orb[e] for e in inside}
        if any(w and k not in have for k, w in need.items()): continue
        break
    else: return None
    n, nA, ix = len(P), len(A), {p: k for k, p in enumerate(P)}
    r = {e: rng.random() + .2 for e in inside}; tot = {}
    for e in inside: tot[orb[e]] = tot.get(orb[e], 0) + r[e]
    K = sum(need[orb[e]] * r[e] / tot[orb[e]] * place(SS, [ix[e[0]], ix[e[1]]], n) for e in inside)
    T = float(np.exp(rng.uniform(math.log(.02), math.log(.5))))
    sym = [g for g in Gam if set(g[P].tolist()) == set(P)]
    perms = {tuple(ix[int(g[p])] for p in P) for g in sym}
    ov = []
    for g in rng.permutation(Gam)[:40]:
        R = [p for p in P if int(g[p]) in ix]
        if 2 <= len(R) < n or (len(R) == n and rng.random() < .3):
            R = list(rng.permutation(R)); ov.append(([ix[int(p)] for p in R], [ix[int(g[p])] for p in R]))
        if len(ov) == 3: break

    def randX(k, a): return {q: (lambda m: a * (m + m.T))(rng.normal(size=(len(v),) * 2)) for q, v in ev.path_list(k).items()}
    X = [full_op(randX(len(R), rng.choice([0, .01, .05])), len(R)) for R, _ in ov]
    L = full_op(randX(nA, .2), nA)
    swap = lambda M: sum(place_perm(M, p, n) for p in perms) / len(perms)
    vals = []
    steps = int(rng.integers(0, 30)); up_x = rng.random() < .8

    def KX(): return K + sum(place(x, R, n) - place(x, Q, n) for x, (R, Q) in zip(X, ov))
    rho_list = None
    for k in range(steps + 1):
        Kx = KX(); M = swap(-Kx / T + np.kron(np.eye(1 << (n - nA)), L)); e, V = np.linalg.eigh(M); top = e[-1]
        rho = (V * np.exp(e - top)) @ V.T
        Ra = np.einsum("iaib->ab", rho.reshape(1 << (n - nA), 1 << nA, 1 << (n - nA), 1 << nA))
        l, U = np.linalg.eigh(L); d = (l[:, None] - l) / 2; d[np.abs(d) < 1e-8] = 1e-8
        Y = (U.T @ Ra @ U) * (d / np.sinh(d)) * np.exp(-(l[:, None] + l) / 2)
        fl = -T * (math.log(np.linalg.eigvalsh(Y)[-1]) + top)
        vals.append(fl)
        if k == steps: break
        w, U = np.linalg.eigh(Ra / np.trace(Ra)); L = (U * np.log(np.maximum(w, 1e-12))) @ U.T
        if up_x and k % 2:
            rn = rho / np.trace(rho)
            for j, (R, Q) in enumerate(ov):
                a, b = (reduce_(rn, s, n) for s in (R, Q))
                la, lb = (lambda m: (lambda w, u: (u * np.log(np.maximum(w, 1e-10))) @ u.T)(*np.linalg.eigh(m)))(a), (lambda m: (lambda w, u: (u * np.log(np.maximum(w, 1e-10))) @ u.T)(*np.linalg.eigh(m)))(b)
                X[j] = X[j] + .25 * T * (la - lb)
    res = []
    Kx = KX()
    for E, v in st:
        rho = sum(marginal(conf, v, g[P]) for g in Gam) / len(Gam)
        tr = float((Kx * rho).sum()); ra = np.einsum("iaib->ab", rho.reshape(1 << (n - nA), 1 << nA, 1 << (n - nA), 1 << nA))
        s = ent(rho) - ent(ra)
        res.append((tr - E, s, tr - T * s - fl, E - fl))
    return n, len(c), T, len(ov), steps, fl, res


def place_perm(M, p, n):
    """U M U^T, site i -> p[i]."""
    x = np.arange(1 << n); y = np.zeros(1 << n, np.int64)
    for i, q in enumerate(p): y |= (x >> i & 1) << q
    out = np.empty_like(M); out[np.ix_(y, y)] = M
    return out


def reduce_(rho, sites, n):
    x = np.arange(1 << n); m = np.zeros(1 << n, np.int64); r = np.zeros(1 << n, np.int64)
    for k, a in enumerate(sites): m |= (x >> a & 1) << k
    rest = [i for i in range(n) if i not in sites]
    for k, a in enumerate(rest): r |= (x >> a & 1) << k
    T = np.empty((1 << len(sites), 1 << len(rest)), np.int64); T[m, r] = x
    out = np.zeros((1 << len(sites),) * 2)
    for b in range(1 << len(rest)): out += rho[np.ix_(T[:, b], T[:, b])]
    return out


if __name__ == "__main__":
    sec, seed = float(sys.argv[1]), int(sys.argv[2]); rng = np.random.default_rng(seed); t0 = time.time()
    # test of place(): X on ordered sites, against products of single-spin operators
    a, b, c = (rng.normal(size=(2, 2)) for _ in range(3)); I = np.eye(2)
    assert np.allclose(place(np.kron(c, np.kron(b, a)), [2, 0, 3], 4), np.kron(c, np.kron(a, np.kron(I, b))))
    data = []
    for kind, ext, J in CELLS:
        x = cell(kind, ext)
        if x is None: print("   cell left out (a pair bonded through two images):", kind, ext); continue
        S, bonds, Gam = x
        if len(S) > 18: continue
        conf, st = states(len(S), bonds, J, rng); data.append((kind, ext, J, S, bonds, Gam, conf, st))
        print(f"   {kind} {ext} N {len(S)} automorphisms {len(Gam)} E0/N {st[0][0]:.9f}", flush=True)
    count, worst, tight, trmax, smin = 0, 9., 9., 0., 9.
    while time.time() - t0 < sec:
        kind, ext, J, S, bonds, Gam, conf, st = data[int(rng.integers(len(data)))]
        r = one(rng, S, bonds, Gam, J, conf, st, print)
        if r is None: continue
        n, nc, T, nov, steps, fl, res = r; count += 1
        trmax = max(trmax, max(abs(x[0]) for x in res)); smin = min(smin, min(x[1] for x in res))
        worst = min(worst, min(x[2] for x in res)); tight = min(tight, min(x[3] for x in res))
        if min(x[2] for x in res) < -1e-9 or min(x[1] for x in res) < -1e-9 or min(x[3] for x in res) < -1e-9: print("   VIOLATION", kind, ext, r, flush=True)
    print(f"{count} random certificates on {len(data)} cells, {len(data) and len(data[0][7])} states each: largest |tr K rho - E/N| {trmax:.1e}, smallest S(c|A) {smin:.4f}, "
          f"smallest (tr K rho - T S) - floor {worst:.6f}, smallest E/N - floor {tight:.6f}  ({time.time() - t0:.0f} s)")
