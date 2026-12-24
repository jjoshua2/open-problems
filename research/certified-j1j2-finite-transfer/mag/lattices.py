"""Lattices as exact integer coordinates: bonds, space-group elements, clusters, and their finite tori."""
from fractions import Fraction as Fr
from itertools import product


class Lattice:
    """basis: integer points of the cell; T1, T2: integer translations; ops: integer 2x2 matrices with integer
    shifts that map the lattice (and its couplings) to itself; bonds: {kind: (J, squared length test)}."""

    def __init__(s, name, basis, T, ops, coupling, metric):
        s.name, s.basis, s.T, s.ops, s.coupling, s.metric = name, basis, T, ops, coupling, metric
        s.det = T[0][0] * T[1][1] - T[0][1] * T[1][0]

    def cell(s, p):
        """(c1, c2, basis index) of point p, or None when p is not a site."""
        for b, q in enumerate(s.basis):
            x, y = p[0] - q[0], p[1] - q[1]
            c1, c2 = x * s.T[1][1] - y * s.T[1][0], -x * s.T[0][1] + y * s.T[0][0]
            if c1 % s.det == 0 and c2 % s.det == 0:
                return c1 // s.det, c2 // s.det, b
        return None

    def r2(s, p, q):
        x, y = p[0] - q[0], p[1] - q[1]
        a, b, c = s.metric
        return a * x * x + b * x * y + c * y * y

    def act(s, op, p):
        (a, b, c, d), (e, f) = op
        return a * p[0] + b * p[1] + e, c * p[0] + d * p[1] + f

    def orbit(s, pts):
        """Canonical form of a tuple of points (order matters) under the space group."""
        best = None
        for op in s.ops:
            q = [s.act(op, p) for p in pts]
            c1, c2, _ = s.cell(q[0])
            dx, dy = c1 * s.T[0][0] + c2 * s.T[1][0], c1 * s.T[0][1] + c2 * s.T[1][1]
            key = tuple((x - dx, y - dy) for x, y in q)
            if best is None or key < best:
                best = key
        return best

    def sites(s, R):
        out = []
        for i, j in product(range(-R, R + 1), repeat=2):
            for b in s.basis:
                out.append((b[0] + i * s.T[0][0] + j * s.T[1][0], b[1] + i * s.T[0][1] + j * s.T[1][1]))
        return out


D4 = [(1, 0, 0, 1), (0, -1, 1, 0), (-1, 0, 0, -1), (0, 1, -1, 0), (1, 0, 0, -1), (-1, 0, 0, 1), (0, 1, 1, 0), (0, -1, -1, 0)]


def symmetries(basis, T, mats, metric, couple, shifts):
    """All (matrix, shift) that map sites to sites and keep every coupling."""
    probe = Lattice("probe", basis, T, [], couple, metric)
    out = []
    near = probe.sites(2)
    for m in mats:
        for sh in shifts:
            op = (m, sh)
            if any(probe.cell(probe.act(op, b)) is None for b in basis):
                continue
            ok = True
            for b in basis:
                for q in near:
                    if q != b and couple(probe, b, q) != couple(probe, probe.act(op, b), probe.act(op, q)):
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                out.append(op)
    return out


def square(J2):
    couple = lambda L, p, q: Fr(1) if L.r2(p, q) == 1 else Fr(J2) if L.r2(p, q) == 2 else 0
    T = ((1, 0), (0, 1))
    return Lattice(f"square J2={J2}", [(0, 0)], T, [(m, (0, 0)) for m in D4], couple, (1, 0, 1))


def chain(J2):
    """A chain, written as uncoupled rows of the plane; its periodic cells are L x 1."""
    couple = lambda L, p, q: 0 if p[1] != q[1] else Fr(1) if L.r2(p, q) == 1 else Fr(J2) if L.r2(p, q) == 4 else 0
    return Lattice(f"chain J2={J2}", [(0, 0)], ((1, 0), (0, 1)), [((1, 0, 0, 1), (0, 0)), ((-1, 0, 0, 1), (0, 0))], couple, (1, 0, 1))


def shastry(J):
    """J on the square bonds, 1 on the dimers: (0,0)-(1,1) and (2,1)-(1,2), repeated by (2,0), (0,2)."""
    def couple(L, p, q):
        if L.r2(p, q) == 1:
            return Fr(J)
        if L.r2(p, q) == 2:
            a, b = sorted((p, q))
            if a[0] % 2 == 0 and a[1] % 2 == 0 and b == (a[0] + 1, a[1] + 1): return Fr(1)
            if a[0] % 2 == 1 and a[1] % 2 == 0 and b == (a[0] + 1, a[1] - 1): return Fr(1)
        return 0
    basis, T = [(0, 0), (1, 0), (0, 1), (1, 1)], ((2, 0), (0, 2))
    return Lattice(f"Shastry-Sutherland J={J}", basis, T, symmetries(basis, T, D4, (1, 0, 1), couple, list(product((0, 1), repeat=2))), couple, (1, 0, 1))


def shuriken():
    """Units of 1/4 cell: the square (+-1, +-1), and (0, -2), (2, 0)."""
    couple = lambda L, p, q: Fr(1) if L.r2(p, q) == 2 or (L.r2(p, q) == 4 and p[0] % 2 and q[0] % 2 and
        (p[0] // 4 if (p[0] % 4) == 1 else (p[0] + 1) // 4, (p[1] + 1) // 4) == (q[0] // 4 if (q[0] % 4) == 1 else (q[0] + 1) // 4, (q[1] + 1) // 4)) else 0
    basis, T = [(-1, -1), (-1, 1), (1, 1), (1, -1), (0, -2), (2, 0)], ((4, 0), (0, 4))
    return Lattice("shuriken", basis, T, symmetries(basis, T, D4, (1, 0, 1), couple, [(0, 0), (2, 2), (0, 2), (2, 0)]), couple, (1, 0, 1))


def kagome():
    """Lattice coordinates in units of a1/2, a2/2 (60 degrees): sites (1,0), (0,1), (1,1)."""
    couple = lambda L, p, q: Fr(1) if L.r2(p, q) == 1 else 0
    hexa = []
    m = (1, 0, 0, 1)
    rot = (0, -1, 1, 1)      # 60 degrees: a1 -> a2, a2 -> a2 - a1
    mul = lambda A, C: (A[0] * C[0] + A[1] * C[2], A[0] * C[1] + A[1] * C[3], A[2] * C[0] + A[3] * C[2], A[2] * C[1] + A[3] * C[3])
    for _ in range(6):
        hexa += [m, mul(m, (0, 1, 1, 0))]
        m = mul(rot, m)
    basis, T = [(1, 0), (0, 1), (1, 1)], ((2, 0), (0, 2))
    return Lattice("kagome", basis, T, symmetries(basis, T, hexa, (1, 1, 1), couple, [(0, 0)]), couple, (1, 1, 1))
