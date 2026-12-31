"""Finite cells of the J1-J2 square lattice with open edges, as Cell objects for relax.py.

A cell has an abelian group that moves sites without fixed points (its "translations") and a point group:
- strip(W, P): W sites across with open edges, a ring of P sites along; translations along the ring;
- square(L): L x L sites, all four edges open, L even; the two mirrors play the part of translations.
Coupling 0 is J1 (nearest neighbours), coupling 1 is J2 (diagonals).
"""
import itertools
import numpy as np


class Cell:
    """shape: the abelian group Z_a x Z_b ..; nb: sites per element; site index = group element * nb + b."""

    def __init__(self, shape, points, bonds, symmetries, dist):
        self.shape = shape
        self.cells = list(itertools.product(*map(range, shape)))
        self.nc, self.points = len(self.cells), points
        self.n = len(points)
        self.nb = self.n // self.nc
        self.cell_index = {c: i for i, c in enumerate(self.cells)}
        self.trans = np.array([[self.site(np.add(c, d), b) for d in self.cells for b in range(self.nb)]
                               for c in self.cells], dtype=np.int32)
        self.bonds, self.dist = sorted(bonds), dist
        table = {b[:2]: b[2] for b in self.bonds}
        assert len(table) == len(self.bonds) and all(a < b for a, b in table)
        self.point = [np.array(p, dtype=np.int32) for p in symmetries]
        for p in list(self.trans) + self.point:
            assert sorted(p) == list(range(self.n))
            assert all(table[tuple(sorted((int(p[a]), int(p[b]))))] == j for a, b, j in self.bonds)
        self.group = np.array(sorted({tuple(t[p]) for t in self.trans for p in self.point}), dtype=np.int16)
        assert len(self.group) == self.nc * len(self.point)
        # symmetries that carry each site to the first site of its orbit
        first = self.group.min(axis=0)
        rows = [self.group[self.group[:, s] == first[s]] for s in range(self.n)]
        self.stab = max(map(len, rows))
        self.origin = np.array([np.concatenate([r] * self.stab)[:self.stab] for r in rows], dtype=np.int16)

    def site(self, cell, b):
        return self.cell_index[tuple(int(x) % l for x, l in zip(cell, self.shape))] * self.nb + b


def build(shape, points, maps, wrap):
    """points: coordinates in site order; maps: point symmetries on coordinates; wrap: periods (0 = open)."""
    def fold(p):
        return tuple(int(x) % w if w else int(x) for x, w in zip(p, wrap))
    index = {p: i for i, p in enumerate(points)}
    bonds = set()
    for a, (x, y) in enumerate(points):
        for dx, dy, j in ((1, 0, 0), (0, 1, 0), (1, 1, 1), (1, -1, 1)):
            b = index.get(fold((x + dx, y + dy)))
            if b is not None:
                bonds.add((min(a, b), max(a, b), j))
    d = np.abs(np.array(points)[:, None] - np.array(points)[None])
    for i, w in enumerate(wrap):
        if w:
            d[:, :, i] = np.minimum(d[:, :, i], w - d[:, :, i])
    return Cell(shape, points, bonds, [[index[fold(m(*p))] for p in points] for m in maps], (d**2).sum(axis=2))


def strip(W, P):
    assert P >= 4
    points = [(x, y) for y in range(P) for x in range(W)]
    maps = [lambda x, y: (x, y), lambda x, y: (x, -y), lambda x, y: (W - 1 - x, y), lambda x, y: (W - 1 - x, -y)]
    return build((P,), points, maps, (0, P))


def square(L):
    assert L % 2 == 0
    h = L // 2
    points = [(u if not g else L - 1 - u, v if not f else L - 1 - v) for g in (0, 1) for f in (0, 1)
              for u in range(h) for v in range(h)]
    return build((2, 2), points, [lambda x, y: (x, y), lambda x, y: (y, x)], (0, 0))
