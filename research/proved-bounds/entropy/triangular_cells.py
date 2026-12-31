"""Which more triangular cells the floors of the thread on the triangular magnet cover (keys ENT16 and TRI19).  Integers only, seconds.

    python3 triangular_cells.py LOWER        LOWER: the folder research/triangular-bounds/lower of the branch claude/project-thread-qqz0nh

Site (x, y) = x a1 + y a2, neighbours +-(1,0), +-(0,1), +-(1,-1).

1. ENT16 (16 sites, entropy condition S(c|B) >= 0) holds on a torus if the 16 sites C and the image of B = C - c under the half turn about c stay different
   in each of the twelve orientations, and if the neighbours of a site are different sites.  The three large periodic cells of the benchmark are the tori with
   periods m (1, 1) and m (-1, 2) (its file hamiltonians.py, "3m2").
2. An open L x L rhombus: k x k copies tile the torus with periods (k L, 0) and (0, k L), k >= 2.  Take the ground state of the open cell on each copy, each
   with its spins turned by a rotation of its own, and average over the rotations: every bond between two copies then has mean zero.  So
   E(open) / L^2 >= (energy per site of the torus) >= floor.  The benchmark lists E(open) with exactly the bonds inside the rhombus.
3. The XC6 x 24 cylinder: 6 rows of 24 sites along a1, closed around by the period (-3, 6), open along a1.  Copies shifted by (24, 0) tile the torus with periods
   (24 k, 0) and (-3, 6).  ENT16 does not fit there: (3, 3), a turned copy of (-3, 6), joins two of its sites.  TRI19 (19 sites, no entropy condition) does.
   E0 of the cylinder is concave in J2, so the line between its floors at J2 = 0 and 1/8 is a floor at J2 = 0.12."""
import itertools
import json
import math
import os
import sys
from fractions import Fraction

STEPS = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]
SECOND = [(1, 1), (-1, 2), (-2, 1), (-1, -1), (1, -2), (2, -1)]
TURNS = [(a, b) for a in STEPS for b in STEPS if {(x * a[0] + y * b[0], x * a[1] + y * b[1]) for x, y in STEPS} == set(STEPS)]      # images of a1 and a2


def turned(g, p):
    (a, b), (x, y) = g, p
    return x * a[0] + y * b[0], x * a[1] + y * b[1]


def is_period(v, P, Q):
    """True if v is an integer combination of P and Q."""
    det = P[0] * Q[1] - P[1] * Q[0]
    return (v[0] * Q[1] - v[1] * Q[0]) % det == 0 and (P[0] * v[1] - P[1] * v[0]) % det == 0


def apart(sites, P, Q):
    """The sites stay different modulo the periods in all twelve orientations, and so do a site and its first and second neighbours."""
    diff = lambda s: {(p[0] - q[0], p[1] - q[1]) for p in s for q in s if p != q}
    assert len(TURNS) == 12
    return not any(is_period(turned(g, v), P, Q) for g in TURNS for v in diff(sites)) and not any(is_period(v, P, Q) for v in diff([(0, 0)] + STEPS + SECOND))


if __name__ == "__main__":
    lower = os.path.abspath(sys.argv[1])
    sys.path[:0] = [lower, os.path.join(lower, "entropy")]
    import floor                                        # their program: the cluster and its own test
    import prove
    os.chdir(os.path.join(lower, "entropy"))
    for name in ("c16_J2_0.npz", "c16_J2_0.125.npz"):
        floor.load(name)
        C, c = list(floor.SITES), floor.SITES[-1]
        both = C + [(2 * c[0] - x, 2 * c[1] - y) for x, y in C if (x, y) != c]
        assert floor.geometry_ok() and len(set(both)) == 31
        for m in (16, 20, 24):
            ok = apart(both, (m, m), (-m, 2 * m))
            print(f"{name}: torus of {3 * m * m} sites {ok}; the same by floor.py {floor.fits(3 * m * m)}")
            assert ok and floor.fits(3 * m * m)
        for L, k in itertools.product((10, 12, 14, 16), (2, 3)):
            assert apart(both, (k * L, 0), (0, k * L))
        print(f"{name}: tori of 2 x 2 and 3 x 3 open rhombi with 10, 12, 14 and 16 sites a side: all fit")
        print(f"{name}: torus of the XC6 x 24 cylinder: {apart(both, (48, 0), (-3, 6))}")
    points = {}
    for name in ("hexagon19_J2_0.json", "hexagon19_J2_0.125.json"):
        c = json.load(open(os.path.join(lower, name)))
        P, D, J2, bound = [tuple(p) for p in c["sites"]], c["D"], Fraction(c["J2"]), Fraction(c["bound"])
        terms = [(w, op) for w, *rep in c["weights"] for op in {tuple(sorted(tuple(sorted((g[a], g[b]))) for a, b in rep)) for g in prove.symmetries(P)}]
        for k in (2, 3):
            prove.cell = lambda n, k=k: ((24 * k, 0), (-3, 6))
            ok = apart(P, (24 * k, 0), (-3, 6)) and prove.fits(P, 144 * k) and prove.check(P, terms, D, 144 * k, int(J2 * D))
            print(f"{name}: {k} copies of the cylinder: the 19 sites stay apart and the average of the weights is the Hamiltonian: {ok}")
            assert ok
        points[J2] = bound
    x = Fraction(12, 100) / Fraction(1, 8)
    line = (1 - x) * points[Fraction(0)] + x * points[Fraction(1, 8)]
    print("XC6 x 24, J2 = 0.12: energy per site >=", line, "=", math.floor(line * 10 ** 7) / 1e7)
