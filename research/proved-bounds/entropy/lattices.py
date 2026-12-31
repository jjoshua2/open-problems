"""Lattices as integer points: sites, translations, space group, couplings, periodic cells, and maps between clusters."""
from fractions import Fraction as Fr
from itertools import permutations, product


def det(M):
    if len(M) == 1: return M[0][0]
    return sum((-1) ** j * M[0][j] * det([r[:j] + r[j + 1:] for r in M[1:]]) for j in range(len(M)))


def mul(M, p): return tuple(sum(a * x for a, x in zip(r, p)) for r in M)
def add(p, q): return tuple(a + b for a, b in zip(p, q))
def sub(p, q): return tuple(a - b for a, b in zip(p, q))


class Lattice:
    """basis: sites of the unit cell; T: translations (rows); mats: candidate point operations (rows of M); couple(L, p, q): the
    coupling of two sites; reach: how far (in coordinates) bonds go.  ops: all (M, s) with x -> M x + s that keep every coupling."""

    def __init__(s, name, basis, T, mats, metric, couple, reach):
        s.name, s.basis, s.T, s.metric, s.couple = name, [tuple(b) for b in basis], [tuple(t) for t in T], metric, couple
        s.d, s.D = len(T), det([list(t) for t in T])
        d = s.d
        cof = lambda i, j: (-1) ** (i + j) * (det([[s.T[a][b] for b in range(d) if b != j] for a in range(d) if a != i]) if d > 1 else 1)
        s.cof = [[cof(i, j) for j in range(d)] for i in range(d)]          # c = coords with p = sum c_i T_i: c_i = sum_j p_j cof_ij / D
        near = s.sites(2)
        s.nb = [[(sub(q, b), Fr(couple(s, b, q))) for q in near if q != b and couple(s, b, q)] for b in s.basis]
        assert all(max(abs(x) for x in v) <= reach for n in s.nb for v, _ in n)
        s.ops = []
        for M in mats:
            for b in s.basis:                                             # shift that sends basis site 0 to basis site b
                op = (M, sub(b, mul(M, s.basis[0])))
                if all(s.cell(s.act(op, a)) for a in s.basis) and all(sorted((mul(M, v), J) for v, J in s.nb[i]) == sorted(s.nb[s.cell(s.act(op, a))[1]]) for i, a in enumerate(s.basis)):
                    s.ops.append(op)

    def act(s, op, p): return add(mul(op[0], p), op[1])

    def lat(s, v):
        """Coordinates of v in the translations, or None."""
        c = [sum(x * y for x, y in zip(v, r)) for r in s.cof]
        return None if any(x % s.D for x in c) else tuple(x // s.D for x in c)

    def cell(s, p):
        for i, b in enumerate(s.basis):
            c = s.lat(sub(p, b))
            if c is not None: return c, i
        return None

    def sites(s, R):
        out = []
        for c in product(range(-R, R + 1), repeat=s.d):
            t = tuple(sum(a * v[j] for a, v in zip(c, s.T)) for j in range(s.d))
            out += [add(b, t) for b in s.basis]
        return out

    def r2(s, p, q):
        v = sub(p, q)
        return sum(s.metric[i][j] * v[i] * v[j] for i in range(s.d) for j in range(s.d))

    def around(s, p):
        """Neighbours of p with their couplings."""
        return [(add(p, v), J) for v, J in s.nb[s.cell(p)[1]]]

    def bonds(s, P):
        S = set(P)
        return [(p, q, J) for p in P for q, J in s.around(p) if q in S and p < q]

    def maps(s, P, Q, least=2):
        """All space-group elements h with overlap: dictionaries p -> h(p) on the p in P with h(p) in Q."""
        out = {}
        Qs = set(Q)
        for op in s.ops:
            im = [s.act(op, p) for p in P]
            seen = set()
            for a in im:
                for q in Q:
                    t = sub(q, a)
                    if t in seen or s.lat(t) is None: continue
                    seen.add(t)
                    m = {p: add(x, t) for p, x in zip(P, im) if add(x, t) in Qs}
                    if len(m) >= least: out[frozenset(m.items())] = m
        return list(out.values())

    def whole(s, P, op_t):
        op, t = op_t
        return [add(s.act(op, p), t) for p in P]

    def reflections(s, c):
        """Space-group elements (as functions data) that keep the set c."""
        out = []
        c = list(c)
        for op in s.ops:
            a = s.act(op, c[0])
            for q in c:
                t = sub(q, a)
                if s.lat(t) is not None and {add(s.act(op, p), t) for p in c} == set(c): out.append((op, t))
        return out

    def class_key(s, p, q):
        """The class of an unordered pair of sites under the space group."""
        best = None
        for a, b in ((p, q), (q, p)):
            for op in s.ops:
                x, y = s.act(op, a), s.act(op, b)
                c, i = s.cell(x)
                k = (i, sub(y, x))
                if best is None or k < best: best = k
        return best


def signed(d):
    """All signed permutation matrices."""
    return [tuple(tuple(e[i] if p[i] == j else 0 for j in range(d)) for i in range(d)) for p in permutations(range(d)) for e in product((1, -1), repeat=d)]


def matgroup(gens):
    mm = lambda A, B: tuple(tuple(sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B))) for i in range(len(A)))
    G = {tuple(tuple(int(i == j) for j in range(len(gens[0]))) for i in range(len(gens[0])))}
    while True:
        N = G | {mm(g, h) for g in gens for h in G}
        if len(N) == len(G): return sorted(G)
        G = N


HEX = matgroup([((0, -1), (1, 1)), ((0, 1), (1, 0))])                    # axes at 60 degrees, x^2 + xy + y^2 (doubled below)
HEXM = ((2, 1), (1, 2))                                                   # twice the squared length
SQM = ((1, 0), (0, 1))


def chain(J2=0):
    J2 = Fr(J2)
    return Lattice("chain", [(0,)], [(1,)], [((1,),), ((-1,),)], ((1,),), lambda L, p, q: Fr(1) if L.r2(p, q) == 1 else J2 if L.r2(p, q) == 4 else 0, 2)


def triangular():
    return Lattice("triangular", [(0, 0)], [(1, 0), (0, 1)], HEX, HEXM, lambda L, p, q: Fr(1) if L.r2(p, q) == 2 else 0, 1)


def kagome():
    return Lattice("kagome", [(1, 0), (0, 1), (1, 1)], [(2, 0), (0, 2)], HEX, HEXM, lambda L, p, q: Fr(1) if L.r2(p, q) == 2 else 0, 1)


def honeycomb(J2=0):
    """The points of the triangular lattice with x - y = 1, 2 mod 3."""
    J2 = Fr(J2)
    return Lattice("honeycomb", [(1, 0), (0, 1)], [(1, 1), (2, -1)], HEX, HEXM, lambda L, p, q: Fr(1) if L.r2(p, q) == 2 else J2 if L.r2(p, q) == 6 else 0, 2)


def shuriken():
    """Unit cell of side 4: the square (+-1, +-1), and (0, -2), (2, 0)."""
    def couple(L, p, q):
        r = L.r2(p, q)
        if r == 2: return Fr(1)
        near = lambda x: (x + 1) // 4                                     # the square an odd coordinate belongs to
        return Fr(1) if r == 4 and p[0] % 2 and q[0] % 2 and all(near(a) == near(b) for a, b in zip(p, q)) else 0
    return Lattice("shuriken", [(-1, -1), (-1, 1), (1, 1), (1, -1), (0, -2), (2, 0)], [(4, 0), (0, 4)], signed(2), SQM, couple, 2)


def shastry(J):
    """J on the square bonds, 1 on the dimers (0,0)-(1,1) and (2,1)-(1,2), repeated by (2,0), (0,2)."""
    J = Fr(J)
    def couple(L, p, q):
        r = L.r2(p, q)
        if r == 1: return J
        if r == 2:
            a, b = sorted((p, q))
            if a[0] % 2 == 0 and a[1] % 2 == 0 and b == (a[0] + 1, a[1] + 1): return Fr(1)
            if a[0] % 2 == 1 and a[1] % 2 == 0 and b == (a[0] + 1, a[1] - 1): return Fr(1)
        return 0
    return Lattice("shastry", [(0, 0), (1, 0), (0, 1), (1, 1)], [(2, 0), (0, 2)], signed(2), SQM, couple, 1)


def pyrochlore():
    return Lattice("pyrochlore", [(0, 0, 0), (0, 1, 1), (1, 0, 1), (1, 1, 0)], [(0, 2, 2), (2, 0, 2), (2, 2, 0)], signed(3), ((1, 0, 0), (0, 1, 0), (0, 0, 1)),
                   lambda L, p, q: Fr(1) if L.r2(p, q) == 2 else 0, 1)


def get(name):
    """Lattice from a name such as kagome, shastry:7/10, honeycomb:1/5."""
    n, *a = name.split(":")
    return globals()[n](*map(Fr, a))


if __name__ == "__main__":
    for n in ("chain", "triangular", "kagome", "honeycomb:1/5", "shuriken", "shastry:7/10", "pyrochlore"):
        L = get(n)
        print(n, "sites", len(L.basis), "point operations", len(L.ops), "neighbours", [len(x) for x in L.nb], "classes", len({L.class_key(b, q) for b in L.basis for q, _ in L.around(b)}),
              "site symmetries", [len(L.reflections([b])) for b in L.basis])
