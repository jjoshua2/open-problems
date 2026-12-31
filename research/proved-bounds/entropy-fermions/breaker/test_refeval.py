"""refeval.py against explicit Jordan-Wigner matrices (Kronecker products, no configurations, no signs by hand) on 3 to 5 sites:
states (S^2, S_z, lowering), Hamiltonian terms, operators X carried to other sites, symmetries, and the whole floor with random L."""
import math, sys
import numpy as np
import refeval as r
from functools import reduce

rng = np.random.default_rng(5)
def jw(n):
    """c[site][spin] on 2n modes, order 0up 0down 1up .."""
    Z, a, I = np.diag([1., -1.]), np.array([[0, 1.], [0, 0]]), np.eye(2); m = 2 * n
    k = lambda l: reduce(np.kron, l)
    return [[k([Z] * (2 * i + s) + [a] + [I] * (m - 2 * i - s - 1)) for s in (0, 1)] for i in range(n)]
def places(n, b):
    """number in the Kronecker basis of every row of digits, for all rows in the order of integers sum d_i b^i"""
    D = np.arange(b ** n)[:, None] // b ** np.arange(n)[None] % b
    bits = np.empty((len(D), 2 * n), int); bits[:, 0::2], bits[:, 1::2] = r.UPS[D], r.DNS[D]
    return D, bits @ 2 ** np.arange(2 * n - 1, -1, -1)

for n, b in ((3, 4), (4, 4), (4, 3), (5, 3)):
    c = jw(n); D, at = places(n, b); P = np.ix_(at, at); dag = lambda x: x.T
    lv = r.states(n, b); full = {}
    keyof = lambda cf: D.shape[0] and cf.keys(cf.D)
    for q, m in lv.items():
        for M, B in m.items():
            x = np.zeros((len(B), len(D))); x[:, r.Conf(n, b, (q[0] + M) // 2, (q[0] - M) // 2).key] = B; full[q, M] = x
    all_ = np.concatenate(list(full.values())); err = abs(all_ @ all_.T - np.eye(len(D))).max()
    Sm = sum(dag(c[i][1]) @ c[i][0] for i in range(n))[P]; Sz = sum(dag(c[i][0]) @ c[i][0] - dag(c[i][1]) @ c[i][1] for i in range(n))[P] / 2
    S2 = Sm.T @ Sm + Sz @ Sz - Sz                                         # S+S- + Sz^2 - Sz, S+ = (S-)^T:  S^2 = S+ S- + Sz^2 - Sz
    for (q, M), x in full.items():
        s = q[1] / 2; err = max(err, abs(x @ S2 - s * (s + 1) * x).max(), abs(x @ Sz - M / 2 * x).max())
        if M > -q[1]: err = max(err, abs(x @ Sm.T - math.sqrt(s * (s + 1) - M / 2 * (M / 2 - 1)) * full[q, M - 2]).max())   # S-|M> = sqrt |M-1> (rows)
    # Hamiltonian terms
    i, j = 2, 0
    H = lambda i, j: -sum(dag(c[i][s]) @ c[j][s] + dag(c[j][s]) @ c[i][s] for s in (0, 1))
    Sp = lambda i: dag(c[i][0]) @ c[i][1]; Szi = lambda i: (dag(c[i][0]) @ c[i][0] - dag(c[i][1]) @ c[i][1]) / 2; N = lambda i: sum(dag(c[i][s]) @ c[i][s] for s in (0, 1))
    J = .37; X = H(i, j) + J * ((Sp(i) @ dag(Sp(j)) + dag(Sp(i)) @ Sp(j)) / 2 + Szi(i) @ Szi(j) - N(i) @ N(j) / 4) + 1.3 * dag(c[1][0]) @ c[1][0] @ dag(c[1][1]) @ c[1][1]
    X = X[P]; e2 = 0.
    for q, m in lv.items():
        for M in m:
            cf = r.Conf(n, b, (q[0] + M) // 2, (q[0] - M) // 2)
            y = r.matrix(cf, r.hopping(i, j, 1.) + r.exchange(i, j, J) + [(1.3, r.number(1, 0) + r.number(1, 1))]).toarray()
            e2 = max(e2, abs(y - X[np.ix_(cf.key, cf.key)]).max())
    # X on k sites carried to positions pos: products of invariant bilinears, projected for t-J
    k = n - 1; ck = jw(k); Dk, atk = places(k, b); Pk = np.ix_(atk, atk); word = [(rng.integers(k), rng.integers(k), rng.normal()) for _ in range(5)]
    def poly(c, pos, at, dim):
        proj = np.zeros(dim); proj[at] = 1; proj = np.diag(proj)          # P: no doubly occupied site
        A = proj
        for a, a2, w in word: A = proj @ (np.eye(dim) + w * sum(dag(c[pos[a]][s]) @ c[pos[a2]][s] for s in (0, 1))) @ A
        return A + A.T
    Xk = poly(ck, list(range(k)), atk, 4 ** k)[Pk]; blocks = {}
    for q, m in r.states(k, b).items(): B = m[q[1]]; cf = r.Conf(k, b, (q[0] + q[1]) // 2, (q[0] - q[1]) // 2); blocks[q] = B @ Xk[np.ix_(cf.key, cf.key)] @ B.T
    e3 = 0.
    for _ in range(4):
        pos = [int(x) for x in rng.permutation(n)[:k]]; big = poly(c, pos, at, 4 ** n)[P] if b == 4 else None
        if b == 3:                                                        # projector only on the sites pos: the last site is a spectator
            big = poly(c, pos, at, 4 ** n)[P]
        part = r.Part(blocks, k, b)
        for q, m in lv.items():
            for M, B in m.items():
                cf = r.Conf(n, b, (q[0] + M) // 2, (q[0] - M) // 2); W = np.zeros_like(B); part.apply(B, cf, pos, W, 1.)
                e3 = max(e3, abs(W - B @ big[np.ix_(cf.key, cf.key)]).max())
    print(f"{n} sites, {b} states: basis {err:.1e}, bond and site terms {e2:.1e}, carried operators {e3:.1e}", flush=True)

# the whole floor on the small certificates with a random L, all in explicit matrices of 3^5 or 4^5 states
for name in ("small/tj5", "small/U8_5", "small/tj_star", "small/U8_star"):
    cert = r.read(name); n, b = len(cert["P"]), cert["b"]; c = jw(n); D, at = places(n, b); ix = {p: i for i, p in enumerate(cert["P"])}
    prob = r.Problem(cert, log=lambda *a, **k: None); L = {q: rng.normal(size=(len(v),) * 2) for q, v in prob.plA.items()}; L = {q: (x + x.T) / 2 - .3 * q[0] for q, x in L.items()}
    kind, *par = cert["model"]; par = [float(r.Fr(x)) for x in par]; K = np.zeros((4 ** n,) * 2)
    H = lambda i, j: -sum(c[i][s].T @ c[j][s] + c[j][s].T @ c[i][s] for s in (0, 1)); Nn = lambda i: sum(c[i][s].T @ c[i][s] for s in (0, 1))
    Sp = lambda i: c[i][0].T @ c[i][1]; Szi = lambda i: (c[i][0].T @ c[i][0] - c[i][1].T @ c[i][1]) / 2
    for sites, w in cert["weights"]:
        i = [ix[s] for s in sites]; w = float(w)
        if len(i) == 1: K += 0 if kind == "tj" else w * par[0] * (c[i[0]][0].T @ c[i[0]][0] @ c[i[0]][1].T @ c[i[0]][1]); continue
        r2 = sum((x - y) ** 2 for x, y in zip(*sites))
        if kind == "tj": K += w * (H(*i) + par[0] * ((Sp(i[0]) @ Sp(i[1]).T + Sp(i[0]).T @ Sp(i[1])) / 2 + Szi(i[0]) @ Szi(i[1]) - Nn(i[0]) @ Nn(i[1]) / 4))
        else: K += w * H(*i) * (1. if r2 == 1 else par[1])
    tot = sum(Nn(i) for i in range(n)); M = (cert["mu"] * tot / n - K)[np.ix_(at, at)] / cert["T"]
    # operators on ordered sites as matrices over all digits: |digits on R in the order of R> (rest) -> signs from the Kronecker product order of a relabelled system
    def carry(X, k, pos):
        """explicit: isometry V from (digits on pos in this order, digits on the rest) to the states of C, V|a, r> = C_pos0(a0) C_pos1(a1) .. C_rest .. |0>"""
        rest = [i for i in range(n) if i not in pos]; order = list(pos) + rest; vac = np.zeros(4 ** n); vac[0] = 1; V = np.zeros((4 ** n, b ** n))
        for col, dg in enumerate(D):
            v = vac
            for p in range(n - 1, -1, -1):
                if dg[p] in (2, 3): v = c[order[p]][1].T @ v
                if dg[p] in (1, 3): v = c[order[p]][0].T @ v
            V[:, col] = v
        S = np.zeros((b ** k,) * 2)
        for q, m in r.states(k, b).items():
            for Mz, B in m.items(): cf = r.Conf(k, b, (q[0] + Mz) // 2, (q[0] - Mz) // 2); S[np.ix_(cf.key, cf.key)] += B.T @ X[q] @ B
        return (V @ np.kron(np.eye(b ** (n - k)), S) @ V.T)[np.ix_(at, at)]                # digit 0 runs fastest
    for X, (R, Q) in zip(cert["X"], cert["overlaps"]): M -= (carry(X, len(R), [ix[p] for p in R]) - carry(X, len(Q), [ix[p] for p in Q])) / cert["T"]
    M += carry(L, n - 1, list(range(n - 1)))
    avg = np.zeros_like(M)
    for g in prob.maps:                                                   # U_g C_0 C_1 .. |0> = C_g0 C_g1 .. |0>
        vac = np.zeros(4 ** n); vac[0] = 1; U = np.zeros((4 ** n, len(D)))
        for col, dg in enumerate(D):
            v = vac
            for p in range(n - 1, -1, -1):
                if dg[p] in (2, 3): v = c[g[p]][1].T @ v
                if dg[p] in (1, 3): v = c[g[p]][0].T @ v
            U[:, col] = v
        U = U[at]; avg += U @ M @ U.T
    M = avg / len(prob.maps); w, v = np.linalg.eigh(M); E = (v * np.exp(w - w[-1])) @ v.T
    RA = np.einsum("aibi->ab", E.reshape(b, b ** (n - 1), b, b ** (n - 1)).transpose(1, 0, 3, 2))   # the last site has the slowest digit
    LL = np.zeros((b ** (n - 1),) * 2)
    for q, m in r.states(n - 1, b).items():
        for Mz, B in m.items(): cf = r.Conf(n - 1, b, (q[0] + Mz) // 2, (q[0] - Mz) // 2); LL[np.ix_(cf.key, cf.key)] += B.T @ L[q] @ B
    l, V = np.linalg.eigh(LL); d = l[:, None] - l[None]; near = abs(d) < 1e-9
    ker = np.where(near, np.exp(-l)[:, None], d / np.where(near, 1, np.exp(l)[:, None] - np.exp(l)[None])); Y = ker * (V.T @ RA @ V)
    ref = -cert["T"] * (math.log(np.linalg.eigvalsh((Y + Y.T) / 2)[-1]) + w[-1])
    print(f"{name}: explicit matrices {ref:.12f}   refeval {prob.floor(L):.12f}   ({len(prob.maps)} symmetries)", flush=True)
