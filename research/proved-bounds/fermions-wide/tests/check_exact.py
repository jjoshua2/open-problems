"""Compares what the proof assumes with exact ground states of the tilted cell with 8 sites (10 sites also work, slowly).

    python3 tests/check_exact.py

For random Gram entries of every block, the ground-state blocks included, the mean of O_i' T_r O_j is computed directly
from the state and from the basis moments; the same for the equalities and the energy. Only products whose sites stay
distinct on the cell can be compared. Means are averaged over the eight images of an operator, as in the proof. Two cases
have antiperiodic signs in one direction, one has diagonal hopping.
"""
import itertools
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import relax
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
from relax import POINT, UP, DOWN, ann, cre, dagger, move, mul, shift

CELLS = {8: (((2, 2), (2, -2)), [(x, y) for y in range(2) for x in range(4)]), 10: (((3, 1), (-1, 3)), [(0, y) for y in range(10)])}


class Cell:
    """Exact ground state for `up` and `down` electrons; anti: c changes sign along the second period."""

    def __init__(self, N, up, down, t2, U, anti):
        self.sites, self.N = {}, N
        PERIODS, reps = CELLS[N]
        for m, n in itertools.product(range(-8, 9), repeat=2):
            for x, s in enumerate(reps):
                p = (s[0] + m * PERIODS[0][0] + n * PERIODS[1][0], s[1] + m * PERIODS[0][1] + n * PERIODS[1][1])
                self.sites[p] = x, -1 if anti and n % 2 else 1
        half = lambda k: [sum(1 << i for i in c) for c in itertools.combinations(range(N), k)]
        self.states = np.array([a | b << N for a in half(up) for b in half(down)])
        self.at = np.full(1 << 2 * N, -1)
        self.at[self.states] = np.arange(len(self.states))
        H = 0
        for a in reps:
            for part, f in ((relax.NEAR[::2], 1.0), (relax.DIAGONAL[:2], t2)):
                for e in part:
                    b = (a[0] + e[0], a[1] + e[1])
                    for s in (UP, DOWN):
                        w = self.matrix([cre(a, s), ann(b, s)])
                        H = H - f * (w + w.T)
            H = H + U * self.matrix([cre(a, UP), ann(a, UP), cre(a, DOWN), ann(a, DOWN)])
        e, v = np.linalg.eigh(H.toarray()) if H.shape[0] < 5000 else sla.eigsh(H, k=8, which="SA", tol=1e-12)
        ground = e < e.min() + 1e-8                  # the state is the average over all ground states
        assert not ground.all()
        self.energy, self.degeneracy, self.v = e.min() / N, ground.sum(), np.linalg.qr(v[:, ground])[0]

    def act(self, word):
        """States reached from each basis state and the signs; -1 where the word gives zero."""
        s, sign, alive = self.states.copy(), np.ones(len(self.states)), np.ones(len(self.states), bool)
        for x, y, spin, create in reversed(word):
            i, f = self.sites[x, y]
            bit = 1 << (i + self.N * spin)
            alive &= ((s & bit) != 0) != bool(create)
            sign *= f * (1 - 2 * (np.bitwise_count(s & (bit - 1)) & 1).astype(float))
            s = s ^ bit
        return np.where(alive, s, -1), sign

    def matrix(self, word):
        s, sign = self.act(word)
        ok = s >= 0
        return sp.csr_matrix((sign[ok], (self.at[s[ok]], np.nonzero(ok)[0])), shape=(len(s), len(s)))

    def mean(self, poly):
        """Average over the eight images; None if two sites of a word fall on the same site of the cell."""
        total = 0.0
        for g in POINT:
            sites = {o[:2] for _, u in poly for o in u}
            if len({self.sites[move(g, a)][0] for a in sites}) < len(sites):
                return None
            for a, u in poly:
                s, sign = self.act([(*move(g, o[:2]), *o[2:]) for o in u])
                ok = s >= 0
                total += a / 8 * (self.v[self.at[s[ok]]] * sign[ok, None] * self.v[ok]).sum() / self.degeneracy
        return total


def basis_moment(name):
    """A product of operators whose mean is the basis moment (see words.cpp)."""
    sites = [((dx, dy), c, a) for dx, dy, c, a in name[:32].reshape(8, 4).tolist() if c or a]
    pairs = (sum(c == 1 for _, c, _ in sites) + sum(a == 1 for _, _, a in sites)) // 2
    pattern, word, sign, at = relax.ballot(pairs)[name[32]], [], 1, 0
    for p, c, _ in sites:
        if c == 1:
            word.append(cre(p, UP if pattern >> at & 1 else DOWN)); at += 1
        elif c == 2:
            word += [cre(p, UP), cre(p, DOWN)]
    for p, _, a in sites:
        if a == 1:
            up = not pattern >> at & 1
            word.append(ann(p, UP if up else DOWN)); at += 1
            sign *= -1 if up else 1
        elif a == 2:
            word += [ann(p, UP), ann(p, DOWN)]
    return [(sign, word)]


def compare(N, up, down, t2, U, anti, samples=40):
    rng = np.random.default_rng(1)
    cell = Cell(N, up, down, t2, U, anti)
    q = dict(U=U, tp=t2, density=(up + down) / N, grid=8, odd=[4, 4, 4, 4, 4], even=[4, 4, 4, 3, 3], cubic=3, quartic=2, pairs=8, bond=1, still=3,
             wide=dict(screen=2, triple=6, five=2, full=2, triangle=[(1, 1, 2), (1, 2, 1), (1, 1, 4), (1, 4, 1)]))
    a, b = (0, 0), (1, 0)
    turn = cell.mean([(1, [cre(a, UP), ann(a, DOWN), cre(b, DOWN), ann(b, UP)])])
    axis = cell.mean([(0.5, [cre(a, UP), ann(a, UP), cre(b, s), ann(b, s)]) for s in (UP,)] + [(-0.5, [cre(a, UP), ann(a, UP), cre(b, DOWN), ann(b, DOWN)])])
    if abs(turn - 2 * axis) > 1e-8:
        print(f"{N} sites {up}+{down} t'={t2} U={U}: the ground state is not a singlet, so this comparison does not apply", flush=True)
        return cell
    P = relax.build(q, log=lambda *a, **k: None)
    names, y = P.words.names(), {0: 1.0}

    def moments(row):
        for m in row.indices:
            if m not in y:
                y[m] = cell.mean(basis_moment(names[m]))
        values = [y[m] for m in row.indices]
        return None if None in values else row.data @ np.array(values)

    worst, count, most = 0.0, 0, 0
    for b, A in zip(P.blocks, P.A):
        done = 0
        for e in rng.permutation(b.kept):
            i, j, r = b.rows[0][e], b.rows[1][e], tuple(b.rows[2][e])
            image = [(a, [(*shift([o[:2]], r)[0], *o[2:]) for o in u]) for a, u in b.polys[j]]
            if b.ground:
                parts = [(1.0, 0), (t2, 1), (U, 2)]
                direct = [(f / 2 * a, u) for f, part in parts if f for a, u in relax.normal(mul(dagger(b.polys[i]), relax.commutator(image, part)))
                          + relax.normal(mul(dagger(relax.commutator(b.polys[i], part)), image))]
            else:
                direct = mul(dagger(b.polys[i]), image)
            direct, table = cell.mean(direct), moments(P.A[P.blocks.index(b)][e])
            if direct is None or table is None:
                continue
            worst, done = max(worst, abs(direct - table)), done + 1
            most = max([most] + [sum(x == 1 for v in names[m][:32].reshape(8, 4) for x in v[2:]) for m in P.A[P.blocks.index(b)][e].indices])
            if done == samples // (4 if b.ground else 1):
                break
        count += done
    equal = [abs(v) for v in (moments(row) for row in P.B[rng.permutation(P.B.shape[0])[:200]]) if v is not None]
    print(f"{N} sites {up}+{down} t'={t2} U={U} {'antiperiodic' if anti else 'periodic'}: energy {cell.energy:.6f} ({cell.degeneracy} ground states), from moments "
          f"{moments(sp.csr_matrix(P.c)):.6f}; {count} entries with up to {most} unpaired spins differ by at most {worst:.1e}, {len(equal)} equalities by {max(equal):.1e}", flush=True)
    return cell


if __name__ == "__main__":
    for case in (8, 4, 4, 0.0, 8.0, False), (8, 3, 3, -0.2, 8.0, False), (8, 3, 3, 0.0, 4.0, True), (8, 2, 2, 0.0, 8.0, True):
        compare(*case)
