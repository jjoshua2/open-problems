"""Periodic cells and operator sets for the magnets of this folder.

Each cell is given by a shape and lattice vectors. Tilted cells use vectors that are not the shortest ones:
translations by shape[i] * vectors[i] bring a site back to itself.
"""
import itertools
import numpy as np
from relax import Block, Tables, pairings, stationary, torus

HEX = np.array([[2, 1], [1, 2]])                       # twice the scalar product of the triangular lattice


def hexagonal(p, q):
    x, y = p[0] - q[0], p[1] - q[1]
    return x * x + x * y + y * y


def euclid(p, q):
    return sum((a - b)**2 for a, b in zip(p, q))


TILTED = ((1, 1), (0, 1))                              # shape (L, 3 L): the L sqrt(3) x L sqrt(3) cell


def triangular(shape, vectors=((1, 0), (0, 1))):
    """J1 (coupling 0) at distance 1 and J2 (coupling 1) at sqrt(3)."""
    return torus([(0, 0)], vectors, shape, lambda p, q: {1: 0, 3: 1}.get(hexagonal(p, q)), HEX)


def kagome(shape, vectors=((1, 0), (0, 1))):
    """Triangular lattice without the points whose two coordinates are even."""
    return torus([(1, 0), (0, 1), (1, 1)], 2 * np.array(vectors), shape, lambda p, q: {1: 0}.get(hexagonal(p, q)), HEX)


def honeycomb(shape, vectors=((1, 1), (-1, 2))):
    """Triangular lattice without the points with x = y modulo 3; J1 at distance 1, J2 at sqrt(3)."""
    return torus([(1, 0), (0, 1)], vectors, shape, lambda p, q: {1: 0, 3: 1}.get(hexagonal(p, q)), HEX)


def pyrochlore(shape, vectors=((2, 2, 0), (2, 0, 2), (0, 2, 2))):
    """Corner-sharing tetrahedra; bonds have squared length 2 in these coordinates."""
    return torus([(0, 0, 0), (1, 1, 0), (1, 0, 1), (0, 1, 1)], vectors, shape, lambda p, q: {2: 0}.get(euclid(p, q)))


def shastry(L):
    """J (coupling 0) on edges; dimers (coupling 1) on (0,0)-(1,1) and (1,0)-(0,1) + (0,1), repeated by 2."""
    def bond(p, q):
        if euclid(p, q) == 1:
            return 0
        a, b = sorted((p, q))
        if euclid(p, q) == 2 and a[0] % 2 == a[1] % 2 == 0 and b == (a[0] + 1, a[1] + 1):
            return 1
        if euclid(p, q) == 2 and a[0] % 2 == 1 and a[1] % 2 == 0 and b == (a[0] + 1, a[1] - 1):
            return 1
    assert L % 2 == 0
    return torus([(0, 0), (0, 1), (1, 0), (1, 1)], ((2, 0), (0, 2)), (L // 2, L // 2), bond)


def shuriken(shape):
    """Squares joined by corner-sharing triangles, 6 sites per cell, cell length 4; all bonds equal."""
    def bond(p, q):
        inside = lambda s: (s[0] // 4 if s[0] % 4 == 1 else (s[0] + 1) // 4, (s[1] + 1) // 4)
        if euclid(p, q) == 2 or (euclid(p, q) == 4 and p[0] % 2 and q[0] % 2 and inside(p) == inside(q)):
            return 0
    return torus([(-1, -1), (-1, 1), (1, 1), (1, -1), (0, -2), (2, 0)], ((4, 0), (0, 4)), shape, bond)


def clusters(lat, dist, n, far, bonds=None, need=1):
    """Classes under translations of n sites within squared distance `far`.

    bonds: couplings that connect sites; need: at least this many of the n sites hang together (1: any set)."""
    near = {a: [b for b in range(lat.n) if b != a and dist[a, b] <= far] for a in range(lat.nb)}
    link = [set() for _ in range(lat.n)]
    for a, b, j in lat.bonds:
        if bonds is None or j in bonds:
            link[a].add(b)
            link[b].add(a)

    def hangs(s):
        best, left = 0, set(s)
        while left:
            stack, size = [left.pop()], 0
            while stack:
                size += 1
                for z in link[stack.pop()] & left:
                    left.discard(z)
                    stack.append(z)
            best = max(best, size)
        return best
    out = set()
    for a in range(lat.nb):
        for rest in itertools.combinations(near[a], n - 1):
            s = (a,) + rest
            if all(dist[x, y] <= far for x, y in itertools.combinations(rest, 2)) and hangs(s) >= need:
                out.add(min(tuple(sorted(int(t[x]) for x in s)) for t in lat.trans))
    return sorted(out)


def two_dimers(lat, s):
    """Whether four sites are two whole dimers (bonds of coupling 1)."""
    return sum(1 for a, b, j in lat.bonds if j == 1 and a in s and b in s) == 2


def dimers_and_squares(lat, s):
    """Two whole dimers, or a square of the square lattice (each of the four sites has two bonds of coupling 0)."""
    ends = [x for a, b, j in lat.bonds if j == 0 and a in s and b in s for x in (a, b)]
    return two_dimers(lat, s) or all(ends.count(x) == 2 for x in s)


def operators(lat, pairs, triples, fours, quads=0, chiral=None, local=None, odd=None, fives=0, bonds=None, hang=2, keep=None, far=None, log=print):
    """Spin 1: sites, pairs, triples with a bond, groups of four. Spin 0: identity, pairs, chiralities and groups of
    four (quads). Spin 2: pairs. Ground-state conditions: pairs (local) and chiralities.

    All ranges are squared distances. hang: how many sites of a triple are connected; keep(lat, sites): which groups
    of four, by default the connected ones; far: range of the Gram entries, see Block.close."""
    d = lat.distances()
    chiral = triples if chiral is None else chiral
    ops = lambda kind, sets: [o for s in sets for o in pairings(kind, s)]
    group = lambda *a: clusters(lat, d, *a)
    single, two = [(0, (a,)) for a in range(lat.nb)], group(2, pairs)
    chi = ops(5, group(3, chiral, bonds, hang))
    pick = lambda r: [] if not r else group(4, r, bonds, 4) if keep is None else [s for s in group(4, r) if keep(lat, s)]
    four, four0 = pick(fours), pick(quads)
    blocks = [Block(lat, single + ops(1, two) + ops(2, group(3, triples, bonds, hang)) + ops(10, four)),
              Block(lat, [(3, ())] + ops(4, two) + chi + ops(9, four0)),
              Block(lat, ops(6, two)),
              Block(lat, ops(4, group(2, pairs if local is None else local)) + chi, 1)]
    log("blocks", [b.n for b in blocks], flush=True)
    return Tables(lat, blocks, stationary(lat, d, chiral if odd is None else odd, fives), far, log)
