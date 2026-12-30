"""Compares the relaxation of one cell with exact ground states of small cells (all separations wrap around the cell).

    python3 tests/check_cell.py

For random Gram entries of every block, all kinds of equalities (stationarity, electron number) and the energy, the mean in the exact ground
state is computed directly and from the basis moments. Only singlet ground states can be compared."""
import itertools
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import check_exact as ce
import relax
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
from relax import DOWN, UP, ann, cre, dagger, move, mul, shift


class Torus(ce.Cell):
    def __init__(self, L, up, down, t2, U):
        self.N = N = L[0] * L[1]
        self.L, self.group = L, relax.POINT if L[0] == L[1] else relax.POINT[:4]
        reps = list(itertools.product(*map(range, L)))
        self.sites = {p: (((p[0] % L[0]) * L[1] + p[1] % L[1]), 1) for p in itertools.product(range(-20, 21), repeat=2)}
        half = lambda k: [sum(1 << i for i in c) for c in itertools.combinations(range(N), k)]
        self.states = np.array([a | b << N for a in half(up) for b in half(down)])
        self.at = np.full(1 << 2 * N, -1, np.int32)
        self.at[self.states] = np.arange(len(self.states))
        H = 0
        for a in reps:
            for part, f in ((relax.NEAR[::2], 1.0), (relax.DIAGONAL[:2], t2)):
                for e in part if f else ():
                    for s in (UP, DOWN):
                        w = self.matrix([cre(a, s), ann((a[0] + e[0], a[1] + e[1]), s)])
                        H = H - f * (w + w.T)
            H = H + U * self.matrix([cre(a, UP), ann(a, UP), cre(a, DOWN), ann(a, DOWN)])
        e, v = np.linalg.eigh(H.toarray()) if H.shape[0] < 5000 else sla.eigsh(H, k=8, which="SA", tol=1e-11)
        ground = e < e.min() + 1e-7
        self.energy, self.degeneracy, self.v = e.min() / N, ground.sum(), np.linalg.qr(v[:, ground])[0]

    def mean(self, poly):
        total = 0.0
        for g in self.group:
            for a, u in poly:
                s, sign = self.act([(*move(g, o[:2]), *o[2:]) for o in u])
                ok = s >= 0
                total += a / len(self.group) * (self.v[self.at[s[ok]]] * sign[ok, None] * self.v[ok]).sum() / self.degeneracy
        return total


def compare(L, up, down, t2, U, samples=60, seed=1):
    rng = np.random.default_rng(seed)
    cell = Torus(L, up, down, t2, U)
    a, b = (0, 0), (1, 0)
    turn = cell.mean([(1, [cre(a, UP), ann(a, DOWN), cre(b, DOWN), ann(b, UP)])])
    axis = cell.mean([(0.5, [cre(a, UP), ann(a, UP), cre(b, UP), ann(b, UP)]), (-0.5, [cre(a, UP), ann(a, UP), cre(b, DOWN), ann(b, DOWN)])])
    if abs(turn - 2 * axis) > 1e-7:
        return print(L, up, down, f"not a singlet (energy {cell.energy:.6f}, {cell.degeneracy} states)", flush=True)
    q = dict(U=U, tp=t2, density=(up + down) / cell.N, side=L, grid=9, odd=[9] * 5, even=[9] * 5, cubic=3, quartic=2, pairs=8, bond=1, still=3, numbers=True,
             wide=dict(screen=8, triple=6, five=5, full=2, triangle=[(1, 1, 2), (1, 2, 1), (1, 1, 4), (1, 4, 1), (2, 2, 4), (2, 4, 2), (1, 5, 2), (2, 5, 1)]))
    P = relax.build(q, log=lambda *a, **k: None, rows="all")
    names, y = P.words.names(), {0: 1.0}

    def moments(row):
        for m in row.indices:
            if m not in y:
                y[m] = cell.mean(ce.basis_moment(names[m]))
        return row.data @ np.array([y[m] for m in row.indices])

    worst, count = 0.0, 0
    for b, A in zip(P.blocks, P.A):
        for e in rng.permutation(b.kept)[:samples]:
            i, j, r = b.rows[0][e], b.rows[1][e], tuple(b.rows[2][e])
            image = [(a, [(*shift([o[:2]], r)[0], *o[2:]) for o in u]) for a, u in b.polys[j]]
            worst, count = max(worst, abs(cell.mean(mul(dagger(b.polys[i]), image)) - moments(A[e]))), count + 1
    some = np.unique(np.concatenate([rng.permutation(P.B.shape[0])[:4 * samples], np.arange(20)]))
    equal = max(abs(moments(P.B[e])) for e in some)
    print(f"{L} {up}+{down} t'={t2} U={U}: energy {cell.energy:.6f} ({cell.degeneracy} ground states), from moments {moments(sp.csr_matrix(P.c)):.6f}; "
          f"{count} entries differ by at most {worst:.1e}, {len(some)} of {P.B.shape[0]} equalities by {equal:.1e}", flush=True)


if __name__ == "__main__":
    for case in ((3, 3), 4, 4, 0.0, 8.0), ((3, 3), 5, 5, -0.2, 8.0), ((4, 3), 2, 2, 0.0, 8.0), ((4, 3), 3, 3, 0.3, 8.0), ((3, 4), 5, 5, 0.0, 6.0), ((3, 4), 2, 2, 0.0, 4.0):
        compare(*case)
