"""Reflection positivity: positive matrices of operators and their mirror images on a square torus.

For J2 <= J1/2 the averaged ground state satisfies <theta(F) F> >= 0 for every operator F on the right half of the
torus (columns 0 .. L/2 - 1). theta is antilinear, keeps products and sends each spin S_a to -S_a', where a' is the
mirror image of a in the cut between the columns -1 and 0 (REPORT.md has the proof). For an operator O_i of n spins
with its phase as in words.cpp this means theta(O_i) = (-1)^n (O_i')^+, so each entry is a Gram entry with a sign,
and no new moment appears. The same holds for <theta(F) (H - E0) F> >= 0 and the ground-state block.
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.csgraph as graph

SPINS = {0: 1, 1: 2, 2: 3, 3: 0, 4: 2, 5: 3, 6: 2, 7: 3, 9: 4, 10: 4, 11: 4}


class Mirror:
    """One parity of the number of spins of one Gram block, in momentum along the cut.

    source: index of the Gram block; gather, sign: its entry behind <theta(O_a) T_y O_b> for shifts y along the cut."""

    def __init__(self, lat, block, source, odd):
        L = lat.shape[0]
        assert lat.nb == 1 and lat.shape == (L, L) and L % 2 == 0 and L >= 4
        self.lat, self.block, self.source, self.kind, self.total = lat, block, source, block.kind, L
        xy = np.array(lat.cells)
        at = lambda x, y: (x % L) * L + y % L                # cells are listed with the second coordinate running fastest
        assert all(at(x, y) == i for i, (x, y) in enumerate(lat.cells))
        flip = at(L - 1 - xy[:, 0], xy[:, 1])
        inner, along = at(L // 2 - 1 - xy[:, 0], xy[:, 1]), at(xy[:, 0], -xy[:, 1])
        self.members, where = [], {}                         # (operator, shift across the cut)
        for j, (t, s) in enumerate(block.ops):
            if SPINS[t] % 2 == odd:
                for x in range(L if s else 1):
                    if all(xy[lat.trans[at(x, 0)][a], 0] < L // 2 for a in s):
                        where[j, x] = len(self.members)
                        self.members.append((j, x))
        self.n = n = len(self.members)
        self.gather, self.sign = np.empty((n, n, L), np.int64), np.empty((n, n, L), np.int8)
        for a, (j, x) in enumerate(self.members):
            t, s = block.ops[j]
            j2, r2, z = block.image(flip[lat.trans[at(x, 0)]], t, s)
            z *= (-1)**SPINS[t]
            for b, (i, u) in enumerate(self.members):
                r = at(u - xy[r2, 0], np.arange(L) - xy[r2, 1])
                self.gather[a, b], self.sign[a, b] = block.gather[j2, i, r], z * block.sign[j2, i, r]
        self.scale_of = np.array([j for j, _ in self.members], int)

        def images(p):
            """p O_a = z T_y O_b as (b, y, z)."""
            out = []
            for j, x in self.members:
                t, s = block.ops[j]
                i, r, z = block.image(p[lat.trans[at(x, 0)]], t, s)
                out.append((where[i, xy[r, 0] if s else 0], xy[r, 1] if s else 0, z))
            return out
        waves = np.exp(2j * np.pi * np.outer(np.arange(L), np.arange(L // 2 + 1)) / L)
        self.k, self.star, self.real, phase = [], [], [], []
        up, across = images(along), images(inner)
        for q in range(L // 2 + 1):
            W, c = np.zeros((n, n), complex), 0
            for i, (j, y, z) in enumerate(up):
                f = z * waves[y, q]
                if j == i:
                    W[i, c] = np.sqrt(np.conj(f) + 0j)
                    c += 1
                elif j > i:
                    W[i, c], W[j, c] = 2**-.5, np.conj(f) * 2**-.5
                    W[i, c + 1], W[j, c + 1] = 1j * 2**-.5, -1j * np.conj(f) * 2**-.5
                    c += 2
            assert c == n
            X = np.zeros((n, n), complex)
            for i, (j, y, z) in enumerate(across):
                X[j, i] = z * np.conj(waves[y, q])
            X = W.conj().T @ X @ W                          # the mirror inside the half, a real involution
            assert abs(X.imag).max() < 1e-12 and abs(X @ X - np.eye(n)).max() < 1e-12
            X = np.where(abs(X.real) > 1e-12, X.real, 0)
            V, value = np.zeros((n, n)), np.zeros(n)
            _, label = graph.connected_components(sp.csr_matrix(X), directed=False)
            for part in range(label.max() + 1):
                idx = np.nonzero(label == part)[0]
                value[idx], V[np.ix_(idx, idx)] = np.linalg.eigh(X[np.ix_(idx, idx)])
            for s in (1, -1):
                if (value * s > 0).any():
                    self.k.append((q, s))
                    self.star.append(1.0 if q in (0, L // 2) else 2.0)
                    self.real.append(sp.csr_matrix(W @ V[:, value * s > 0]))
                    phase.append(waves[:, q])
        self.star, self.phase = np.array(self.star), np.array(phase).T
        assert abs(sum(s * W.shape[1] for s, W in zip(self.star, self.real)) - n * L) < 1e-9


def mirrors(P, choose=None):
    """The mirror blocks of every Gram block, for odd and even numbers of spins. choose: list of (block, odd) to keep."""
    return [Mirror(P.lat, b, i, odd) for i, b in enumerate(P.blocks) for odd in (1, 0)
            if any(SPINS[t] % 2 == odd for t, _ in b.ops) and (choose is None or (i, odd) in choose)]
