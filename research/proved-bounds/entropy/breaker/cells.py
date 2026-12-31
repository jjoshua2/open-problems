"""Independent test of every geometric claim, on the periodic cells themselves (no lattice code of the author is used).

For every instance of the author's table the periodic graph (sites, bonds, couplings) is built from the benchmark's own definition
(verifier v1.9+: hamiltonians.frustrated_cluster / square_bonds / shastry_dimers; kagome-2r3x2r3-4x4: the leaderboard's cluster note).
All maps x -> O x + t that send the periodic site set to itself and keep EVERY bond with its coupling are found by trial: the group Gam.
Averaging a marginal over Gam is the author's average over the space group modulo the cell, but here everything is finite and explicit.
Read from the certificate: cluster sites (integers), c, overlaps, bond weights.  Tested on every cell:
  1  the cluster sites are distinct sites of the cell, and so are A, c, i(A) for some i in Gam with i(c) = c;
  2  for every overlap (R, Q) some h in Gam has h(R) = Q, site by site in the stored order;
  3  the bond weights: every weighted pair is a bond of the cell, every Gam-orbit of bonds has sum(weights) = J * |orbit| / N exactly;
  4  number of bonds of each kind per site.
usage: python3 cells.py"""
import itertools, json, sys
from fractions import Fraction as F
import numpy as np
CERT = "/tmp/entropy_breaker_copy/certificates/"

# ---- the lattices in integer coordinates that are the benchmark's fractional coordinates times a common factor ----
# name: (translations a_k as integer vectors, sites of the unit cell, Gram matrix of the coordinates)
HEXGRAM = ((2, 1), (1, 2))                       # coordinates along a1, a2 at 60 degrees
E2, E3 = ((1, 0), (0, 1)), ((1, 0, 0), (0, 1, 0), (0, 0, 1))


def benchmark(kind, ext):
    """(sites, bonds {pair: coupling class}, super-translations, Gram matrix, map from certificate coordinates) of a periodic cell."""
    if kind == "kagome":            # a1, a2 -> (2,0), (0,2); sites a1/2, a2/2, (a1+a2)/2
        a, base, G, nn, second = [(2, 0), (0, 2)], [(1, 0), (0, 1), (1, 1)], HEXGRAM, 2, None
        cert = lambda p: p
    elif kind == "honeycomb":       # a1 -> (3,0), a2 -> (0,3); sites (a1+a2)/3 = (1,1) and (2,2); nn distance |a|/sqrt 3
        a, base, G, nn, second = [(3, 0), (0, 3)], [(1, 1), (2, 2)], HEXGRAM, 6, 18
        # certificate: triangular lattice points u e1 + v e2 (60 degrees) with u - v = 1, 2 mod 3, nn distance 1.  Turn by -30 degrees and stretch
        # by sqrt 3: e1 -> (2,-1), e2 -> (1,1) (lengths^2 6 and 6, scalar product 3: again 60 degrees); u - v = 1, 2 mod 3 lands on the sites
        cert = lambda p: (2 * p[0] + p[1], p[1] - p[0])
    elif kind == "shuriken":        # cell of side 4 = benchmark's coordinates times 4
        a, base, G, nn, second = [(4, 0), (0, 4)], [(-1, -1), (-1, 1), (1, 1), (1, -1), (0, -2), (2, 0)], E2, 2, "square"
        cert = lambda p: p
    elif kind == "pyrochlore-cubic":  # cubic cell of side 8 in units where the offsets are (1,1,1) + 2 * (0,1,1) ...
        fcc = [(0, 0, 0), (0, 4, 4), (4, 0, 4), (4, 4, 0)]
        pyr = [(1, 1, 1), (1, 3, 3), (3, 1, 3), (3, 3, 1)]
        a, base, G, nn, second = [(8, 0, 0), (0, 8, 0), (0, 0, 8)], [tuple(x + y for x, y in zip(f, t)) for f in fcc for t in pyr], E3, 8, None
        cert = lambda p: tuple(2 * x + 1 for x in p)
    elif kind == "shastry":
        a, base, G, nn, second = [(2, 0), (0, 2)], [(0, 0), (1, 0), (0, 1), (1, 1)], E2, 1, "dimers"
        cert = lambda p: p
    d = len(a)
    sup = [tuple(sum(e * t[k] for e, t in zip(row, a)) for k in range(d)) for row in ext]     # rows of ext: combinations of a1, a2 (, a3)
    det = abs(round(np.linalg.det(np.array(ext, float))))
    inv = [[F(0)] * d for _ in range(d)]
    M = [[F(x) for x in r] + [F(int(i == j)) for j in range(d)] for i, r in enumerate(sup)]
    for i in range(d):                                # exact inverse
        piv = next(r for r in range(i, d) if M[r][i] != 0); M[i], M[piv] = M[piv], M[i]
        M[i] = [x / M[i][i] for x in M[i]]
        for r in range(d):
            if r != i: M[r] = [x - M[r][i] * y for x, y in zip(M[r], M[i])]
    inv = [r[d:] for r in M]
    den = np.lcm.reduce([x.denominator for r in inv for x in r])
    Iinv = np.array([[int(x * den) for x in r] for r in inv], dtype=np.int64)      # p = c . sup  ->  c = p . inv
    Sup = np.array(sup, dtype=np.int64)

    def canon(P):
        """Representative of each row of P modulo the super-translations (integers only)."""
        P = np.asarray(P, dtype=np.int64)
        c = np.floor_divide(P @ Iinv, den)
        return P - c @ Sup
    R = range(-40, 41) if d == 2 else range(0, max(e for r in ext for e in r))
    seen, sites = {}, []
    span = [range(-max(sum(abs(r[k]) for r in ext), 1), max(sum(abs(r[k]) for r in ext), 1) + 1) for k in range(d)] if d == 2 else [range(ext[k][k]) for k in range(d)]
    cells = np.array(list(itertools.product(*span)), dtype=np.int64) @ np.array(a, dtype=np.int64)
    for b in base:
        for p in {tuple(x) for x in canon(cells + np.array(b)).tolist()}:
            if p not in seen: seen[p] = len(sites); sites.append(p)
    assert len(sites) == det * len(base), (len(sites), det, len(base))
    S = np.array(sites, dtype=np.int64)
    Gm = np.array(G, dtype=np.int64)
    vec = [v for v in itertools.product(range(-6, 7), repeat=d)]
    norm = {v: int(np.array(v) @ Gm @ np.array(v)) // (1) for v in vec}
    bonds, count = {}, 0

    def add(i, j, cls):
        nonlocal count
        assert i != j
        k = (min(i, j), max(i, j))
        assert k not in bonds, "a pair is bonded through two images"
        bonds[k] = cls; count += 1

    def shell(n2, cls):
        half = [v for v in vec if norm[v] == n2 and v > tuple([0] * d)]
        for v in half:
            for i, p in enumerate(canon(S + np.array(v)).tolist()):
                j = seen.get(tuple(p))
                if j is not None: add(i, j, cls)
    factor = 1
    if kind == "shastry":
        shell(1, "J")
        for i, (x, y) in enumerate(sites):            # benchmark: (x,y)-(x+1,y+1) for x, y even; (x+1,y)-(x,y+1) for x, y odd
            if x % 2 == 0 and y % 2 == 0: add(i, seen[tuple(canon([(x + 1, y + 1)])[0].tolist())], "Jd")
            if x % 2 == 1 and y % 2 == 1: add(seen[tuple(canon([(x + 1, y)])[0].tolist())], seen[tuple(canon([(x, y + 1)])[0].tolist())], "Jd")
    elif kind == "shuriken":
        shell(2, "J")
        for c in {tuple(x) for x in canon(cells).tolist()}:            # the square A-B-C-D of each cell
            q = [seen[tuple(canon([(c[0] + b[0], c[1] + b[1])])[0].tolist())] for b in base[:4]]
            for s, t in ((0, 1), (1, 2), (2, 3), (0, 3)): add(q[s], q[t], "J")
    else:
        shell({"kagome": 2, "honeycomb": 6, "pyrochlore-cubic": 8}[kind], "J")
        if kind == "honeycomb": shell(18, "J2")
    return S, seen, bonds, canon, G, d, cert


def group(S, seen, bonds, canon, G, d):
    """All x -> O x + t (O an integer matrix that keeps G) that permute the sites of the cell and keep every bond with its class."""
    Gm = np.array(G)
    rows = [np.array(m).reshape(d, d) for m in itertools.product((-1, 0, 1), repeat=d * d)]
    Os = [O for O in rows if (O.T @ Gm @ O == Gm).all()]
    n, out = len(S), []
    E = np.array(sorted(bonds), dtype=np.int64)
    cls = np.array([hash(bonds[tuple(e)]) % (2 ** 31) for e in E.tolist()])
    key = np.sort(E[:, 0] * n + E[:, 1]); val = cls[np.argsort(E[:, 0] * n + E[:, 1])]
    probe = S[:1]
    for O in Os:
        OS = S @ O.T
        for t in S - OS[0]:
            im = canon(OS + t)
            idx = np.array([seen.get(tuple(p), -1) for p in im[:8].tolist()])
            if (idx < 0).any(): continue
            idx = np.array([seen.get(tuple(p), -1) for p in im.tolist()])
            if (idx < 0).any() or len(set(idx.tolist())) != n: continue
            a, b = idx[E[:, 0]], idx[E[:, 1]]
            k = np.minimum(a, b) * n + np.maximum(a, b)
            pos = np.searchsorted(key, k)
            if (pos >= len(key)).any() or (key[np.minimum(pos, len(key) - 1)] != k).any() or (val[pos] != cls).any(): continue
            out.append(idx)
    return np.array(out)


def test(name, cert_file, kind, ext, J):
    head = json.loads(str(np.load(CERT + cert_file, allow_pickle=False)["head"]))
    S, seen, bonds, canon, G, d, cert = benchmark(kind, ext)
    N = len(S)
    Gam = group(S, seen, bonds, canon, G, d)
    (P, c), = head["clusters"]
    at = lambda p: seen[tuple(canon([cert(tuple(p))])[0].tolist())]
    ix = {tuple(p): at(p) for p in P}
    assert len(set(ix.values())) == len(P), "cluster sites coincide"
    A = [ix[tuple(p)] for p in P if p not in c]; cc = {ix[tuple(p)] for p in c}
    assert [tuple(p) for p in P[-len(c):]] == [tuple(p) for p in c] or set(map(tuple, P[-len(c):])) == set(map(tuple, c))
    good = [g for g in Gam if {int(g[x]) for x in cc} == cc and not {int(g[x]) for x in A} & (set(A) | cc)]
    stab = [g for g in Gam if {int(g[x]) for x in ix.values()} == set(ix.values())]
    ov = []
    for i, j, R, Q in head["overlaps"]:
        r, q = np.array([ix[tuple(p)] for p in R]), np.array([ix[tuple(p)] for p in Q])
        ov.append(int((Gam[:, r] == q[None]).all(1).sum()))
    # bond classes
    par = {}
    def find(x):
        while par.setdefault(x, x) != x: x = par[x]
        return x
    keys = sorted(bonds)
    orbit = {}
    left = set(keys); norb = 0; orbs = []
    while left:
        e = next(iter(left))
        o = {(min(int(a), int(b)), max(int(a), int(b))) for a, b in zip(Gam[:, e[0]], Gam[:, e[1]])}
        assert o <= left; left -= o; orbs.append(o)
        for f in o: orbit[f] = len(orbs) - 1
    w = [F(0)] * len(orbs)
    for p, q, x in head["weights"][0]:
        a, b = ix[tuple(p)], ix[tuple(q)]; k = (min(a, b), max(a, b))
        assert k in bonds, ("weighted pair is not a bond", p, q)
        w[orbit[k]] += F(x)
    cls = [bonds[next(iter(o))] for o in orbs]
    want = [F(J[k]) * len(o) / N for k, o in zip(cls, orbs)]
    inside = sum(1 for a, b in bonds if a in set(ix.values()) and b in set(ix.values()))
    ok = w == want and good and all(ov)
    per = {k: F(sum(1 for v in bonds.values() if v == k), N) for k in J}
    print(f"{name:42s} N {N:5d} |Gam| {len(Gam):6d} bonds/site {({k: str(v) for k, v in per.items()})} cluster {len(P)} |A u c u iA| {len(set(A)|cc)+len(A)} "
          f"partners i {len(good)} cluster symmetries {len(stab)} overlap maps {ov} orbits {len(orbs)} weights ok {w == want} bonds in cluster {inside}/{len(head['weights'][0])} -> {'PASS' if ok else 'FAIL'}", flush=True)
    return ok


D = lambda *L: [list(r) for r in np.diag(L).tolist()]
K1, KS = {"J": F(1)}, lambda j: {"J": F(j), "Jd": F(1)}
CASES = [(f"kagome-{L}x{L}_{3*L*L}", "kagome16.npz", "kagome", D(L, L), K1) for L in (6, 8, 10, 12, 14, 16, 18, 20, 24, 28)]
CASES += [("kagome-2r3x2r3-4x4_576", "kagome16.npz", "kagome", [[8, 8], [16, -8]], K1)]
CASES += [(f"shuriken_{6*L*L}", "shuriken14.npz", "shuriken", D(L, L), K1) for L in (4, 6, 8)]
CASES += [("honeycomb-7x7_98", "honeycomb14b.npz", "honeycomb", D(7, 7), {"J": F(1), "J2": F(0)}), ("J1J2 honeycomb-7x7_98 0.2", "honeycomb14_J2.npz", "honeycomb", D(7, 7), {"J": F(1), "J2": F(1, 5)})]
CASES += [(f"shastry {L*L} J0.7", "shastry7_15.npz", "shastry", D(L // 2, L // 2), KS(F(7, 10))) for L in (12, 16)]
CASES += [(f"shastry {L*L} J0.8", "shastry8_15.npz", "shastry", D(L // 2, L // 2), KS(F(8, 10))) for L in (8, 10, 12, 14, 16, 18)]
CASES += [(f"pyrochlore-{L}x{L}x{L}_{16*L**3}", "pyrochlore13.npz", "pyrochlore-cubic", D(L, L, L), K1) for L in (2, 3, 4)]

if __name__ == "__main__":
    res = []
    for c in CASES:
        if len(sys.argv) > 1 and not any(a in c[0] for a in sys.argv[1:]): continue
        res.append((c[0], test(*c)))
    print("all pass" if all(r for _, r in res) else "FAILED: " + str([n for n, r in res if not r]))
