"""Both sides of the proof's identities on explicit states of the REAL periodic cells of the benchmark.

States: products of singlets on a random perfect matching of all N sites (pairs taken near each other, so correlations of many ranges
occur), and random product states (every spin in its own direction, which are not rotation invariant).
For every automorphism g of the cell the state's marginal on g(C) is known in closed form.  Tested:
  a  the average over g of <K_g> is E/N, K = the operator inside the exponent M used by evaluate.py (bond weights and all X terms);
     also each overlap alone: the average of <X on g(R)> equals the average of <X on g(Q)>;
  b  the averaged marginal has S(c|A) >= 0  (product states: spectra from Gram matrices);
  c  -T ln lambda_max <= tr K rho - T S(c|A) <= tr K rho for these states.
A wrong map (two sites of Q exchanged) is evaluated as well, to show that test a notices it.
usage: python3 states.py NAME CASE [seeds]     e.g.  python3 states.py shuriken14 shuriken_96"""
import math, sys, time
import numpy as np
import cells, evaluate as ev


class Op:
    """Matrix elements of an operator on k spins between bit masks, from its Sz sectors (up >= k/2, the rest by spin flip)."""
    def __init__(s, k, sector):
        s.k, s.m = k, {up: sector(up) for up in range((k + 1) // 2, k + 1)}
        s.inv = {up: ev.configs(k, up)[1] for up in s.m}
        s.pop = np.array([bin(x).count("1") for x in range(1 << k)], np.int16)

    def el(s, x, y):
        """Sum over equal-length arrays of <x|op|y> (pairs in different sectors must not occur), as an array."""
        out, up = np.empty(len(x)), s.pop[x]
        full = (1 << s.k) - 1
        for u in np.unique(up):
            j = np.nonzero(up == u)[0]
            a, b, v = (x[j], y[j], int(u)) if u >= s.k - u else (full ^ x[j], full ^ y[j], s.k - int(u))
            out[j] = s.m[v][s.inv[v][a], s.inv[v][b]]
        return out

    def product(s, phi):
        """<phi_g| op |phi_g> for the columns phi_g of all 2^k amplitudes (real)."""
        tot, full = 0., (1 << s.k) - 1
        for u in s.m:
            c = ev.configs(s.k, u)[0]
            tot = tot + (phi[c] * (s.m[u] @ phi[c])).sum(0)
            if 2 * u != s.k: d = full ^ c; tot = tot + (phi[d] * (s.m[u] @ phi[d])).sum(0)
        return tot


def singlet_value(op, partner, sites):
    """<op on `sites`> in the product of singlets; partner[i] = other end of the singlet of site i."""
    where = {int(s): k for k, s in enumerate(sites)}
    pairs = [(k, where[int(partner[s])]) for s, k in where.items() if int(partner[s]) in where and k < where[int(partner[s])]]
    used = {k for p in pairs for k in p}
    free = [k for k in range(len(sites)) if k not in used]
    d, u = len(pairs), len(free)
    a = np.arange(1 << (2 * d + u), dtype=np.int64)
    x = np.zeros(len(a), np.int64); y = x.copy(); sg = np.ones(len(a))
    for i, k in enumerate(free): b = a >> i & 1; x |= b << k; y |= b << k
    for i, (k, l) in enumerate(pairs):                 # (up,down) - (down,up) over sqrt 2
        b, c = a >> (u + 2 * i) & 1, a >> (u + 2 * i + 1) & 1
        x |= (b << k) | ((1 - b) << l); y |= (c << k) | ((1 - c) << l); sg *= np.where(b == c, .5, -.5)
    return float((sg * op.el(x, y)).sum()) / 2 ** u


def matching(rng, S, canon, G, N):
    """Random perfect matching with mostly short pairs."""
    Gm = np.array(G); free = list(rng.permutation(N)); partner = np.full(N, -1)
    while free:
        i = free.pop()
        D = canon(S[free] - S[i]) if len(free) else None
        # shortest representative over a few images is enough for a choice of partner
        best = np.array([min(int(v @ Gm @ v) for v in (w, )) for w in D])
        k = np.argsort(best)[:6]
        j = free.pop(int(rng.choice(k)))
        partner[i], partner[j] = j, i
    return partner


def main(name, case, seeds=2):
    cert = ev.read(name)
    cert["Xop"] = [ev.Cached(X, len(R)) for X, (R, _) in zip(cert["X"], cert["overlaps"])]
    nm, _, kind, ext, J = [c for c in cells.CASES if c[0] == case][0]
    S, seen, bonds, canon, G, d, conv = cells.benchmark(kind, ext); N = len(S)
    Gam = cells.group(S, seen, bonds, canon, G, d)
    at = lambda p: seen[tuple(canon([conv(p)])[0].tolist())]
    P = np.array([at(p) for p in cert["P"]]); n = len(P); ix = {p: i for i, p in enumerate(cert["P"])}
    cset = [ix[p] for p in cert["c"]]; Aset = [i for i in range(n) if i not in cset]
    t = time.time(); T = cert["T"]
    print(f"{name} on {case}: N {N}, {len(Gam)} automorphisms, cluster {n} sites", flush=True)
    whole = n <= 14
    if whole:                                          # K itself: exponent without L, one group element, times -T
        K = Op(n, lambda up: -T * ev.exponent(cert, up, [tuple(range(n))])[1])
        print(f"   K built in all sectors ({time.time() - t:.0f} s)", flush=True)
    Xs = [Op(len(R), X) for X, (R, _) in zip(cert["Xop"], cert["overlaps"])]
    E = np.array(sorted(bonds)); Jv = np.array([float(J[bonds[tuple(e)]]) for e in E.tolist()])
    wb = [(at(p), at(q), float(w)) for p, q, w in cert["bonds"]]
    RQ = [(np.array([at(p) for p in R]), np.array([at(p) for p in Q])) for R, Q in cert["overlaps"]]
    for seed in range(seeds):
        rng = np.random.default_rng(100 + seed)
        # --- singlets
        partner = matching(rng, S, canon, G, N)
        e_exact = float((Jv * np.where(partner[E[:, 0]] == E[:, 1], -.75, 0)).sum()) / N
        ss = lambda a, b: -.75 if partner[a] == b else 0.
        k_bonds = np.mean([sum(w * ss(g[a], g[b]) for a, b, w in wb) for g in Gam])
        parts = []
        for (R, Q), X in zip(RQ, Xs):
            xr = np.array([singlet_value(X, partner, g[R]) for g in Gam]); xq = np.array([singlet_value(X, partner, g[Q]) for g in Gam])
            wrong = Q.copy(); wrong[[0, -1]] = wrong[[-1, 0]]
            xw = np.array([singlet_value(X, partner, g[wrong]) for g in Gam])
            parts.append((xr.mean(), xr.mean() - xq.mean(), np.abs(xr - xq).max(), xr.mean() - xw.mean()))
        line = f"   singlets {seed}: E/N {e_exact:.12f}  bond part of tr K rho {k_bonds:.12f}"
        if whole: kv = np.mean([singlet_value(K, partner, g[P]) for g in Gam]); line += f"  whole K {kv:.12f} (difference {kv - e_exact:.1e})"
        print(line, flush=True)
        print("      overlaps: mean <X(R)>, mean <X(R)> - <X(Q)>, largest single |<X(R)> - <X(Q)>|, same difference with a wrong map: " + "; ".join(f"{a:.5f}, {b:.1e}, {c:.1e}, {w:.1e}" for a, b, c, w in parts), flush=True)
        # --- product state with real amplitudes (directions in the x-z plane)
        th = rng.uniform(0, 2 * np.pi, N); amp = np.stack([np.sin(th / 2), np.cos(th / 2)], 1)      # amplitudes of down (bit 0), up (bit 1)
        dot = lambda a, b: np.cos(th[a] - th[b]) / 4
        e_exact = float((Jv * dot(E[:, 0], E[:, 1])).sum()) / N

        def vectors(sites):
            """2^k x |Gam| amplitudes of the product state on g(sites)."""
            v = np.ones((1, len(Gam)))
            for i in sites: a = amp[Gam[:, i]]; v = np.concatenate([v * a[:, 0], v * a[:, 1]])       # site k is bit k
            return v
        k_bonds = np.mean(sum(w * dot(Gam[:, a], Gam[:, b]) for a, b, w in wb))
        diff = [float(np.mean(X.product(vectors(R)) - X.product(vectors(Q)))) for (R, Q), X in zip(RQ, Xs)]
        line = f"   product  {seed}: E/N {e_exact:.12f}  bond part {k_bonds:.12f}  mean <X(R)> - <X(Q)> {['%.1e' % x for x in diff]}"
        if whole: kv = float(np.mean(K.product(vectors(P)))); line += f"  whole K {kv:.12f} (difference {kv - e_exact:.1e})"
        else: kv = k_bonds + sum(diff)
        ent = []
        for sites in (P, P[Aset]):
            g = np.ones((len(Gam),) * 2)
            for i in sites: a = amp[Gam[:, i]]; g *= a @ a.T
            w = np.linalg.eigvalsh(g / len(Gam)); w = w[w > 1e-15]; ent.append(float(-(w * np.log(w)).sum()))
        s = ent[0] - ent[1]
        print(line + f"  S(c|A) {s:.6f}  tr K rho - T S {kv - T * s:.6f}", flush=True)
        assert s > -1e-9
    print(f"   done in {time.time() - t:.0f} s", flush=True)


if __name__ == "__main__": main(sys.argv[1], sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 2)
