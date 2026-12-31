"""Checks a certificate and states the floors it proves, in double precision with every error bounded.

A certificate has real-space weights z of the kept Gram entries, multipliers lam of the equalities and centers of the
scalar operators. Let the state be a ground state of a cell with density n', averaged over translations, spin rotations
and complex conjugation, and let Z(k) = sum_r z_r e^(ikr). Then

    energy per site = sum tr Z G + lam_0 (n' - n) + r_0 + sum_(m>0) r_m y_m,     |y_m| <= 1,

where r is what is left of the energy after the Gram entries and equalities are written in moments. If Z(k) + d is
positive on the momenta of the cell, the first term is at least -d times the mean of sum_i O_i' O_i.
Z has the eight symmetries of the square, so the identity also holds for states and cells without them (README).
"""
import itertools
import numpy as np

EPS = 2.0**-53


def momenta(cell, odd):
    """Momenta (as fractions of a turn) of a cell, up to the eight symmetries of the square."""
    (a, b), anti = cell[:2], cell[2]
    out = set()
    for x, y in itertools.product(range(a), range(b)):
        k = [min(2 * x, 2 * a - 2 * x) / (2 * a), min(s := (2 * y + (odd and anti)) % (2 * b), 2 * b - s) / (2 * b)]
        out.add(tuple(sorted(k)))
    return out


def norm(p):
    """Norm of a polynomial, from its integer matrix on the states of its sites; raised by far more than the rounding error."""
    place = {o: i for i, o in enumerate(sorted({(x, y, s) for _, u in p for x, y, s, _ in u}))}
    size = 1 << len(place)
    M = np.zeros((size, size))
    for a, u in p:
        for start in range(size):
            state, sign = start, a
            for x, y, s, create in reversed(u):
                bit = 1 << place[x, y, s]
                if bool(state & bit) == bool(create):
                    break
                sign *= -1 if bin(state & (bit - 1)).count("1") % 2 else 1
                state ^= bit
            else:
                M[state, start] += sign
    return (np.linalg.eigvalsh(M.T @ M)[-1] * (1 + 1e-9))**0.5


class Certificate:
    """q, P, z, lam as given by certify.load. Every number except the rebuilt relaxation P is untrusted input."""

    def __init__(self, q, P, z, lam):
        self.q, self.P, self.z, self.lam = q, P, z, lam
        assert all(np.isfinite(x).all() for x in z) and np.isfinite(lam).all()
        weight = [b.count * x for b, x in zip(P.blocks, z)]
        r = P.c - P.moments(weight) - P.B.T @ lam
        terms = 20 + sum(np.diff(A.tocsc().indptr) for A in P.A) + np.diff(P.B.tocsc().indptr)
        size = sum(abs(A).T @ abs(x) for A, x in zip(P.A, weight)) + abs(P.B).T @ abs(lam) + abs(P.c)
        self.value = r[0] - 1.001 * (abs(r[1:]).sum() + 2 * EPS * (terms * size).sum()) - 1e-12
        # cost of adding one to the diagonal of every Z(k): at most this much per site
        self.cost = [1.001 * sum((abs(s) * norm(p) + abs(m))**2 for s, p, m in zip(b.scale, b.polys, b.middle)) + b.one for b in P.blocks]
        self.full = [b.lattice(x[:b.kept]) for b, x in zip(P.blocks, z)]
        self.known = {}

    def lift(self, a, k):
        """A number d for which Z(k) + d is positive, proved by a Cholesky factorization (block a)."""
        if (a, k) not in self.known:
            b, full, z = self.P.blocks[a], self.full[a], self.z[a]
            phase = np.exp(2j * np.pi * ((b.shifts @ np.array(k)) % 1.0))
            M = full @ phase
            assert len(phase) <= 600
            error = 1e-13 * np.linalg.norm(abs(full).sum(axis=2))   # up to 600 terms, phases good to 1e-14
            if b.one and k == (0.0, 0.0):
                row = z[b.kept + 1:]
                M = np.block([[np.array([[z[b.kept] * b.star[0]]]), row[None]], [row[:, None], M]])
            M = (M + M.conj().T) / 2
            n = len(M)
            error += 16 * (n + 4) * EPS * (abs(np.diag(M).real).sum() + n)
            d, first = 2 * error, True
            while True:
                try:
                    np.linalg.cholesky(M + (d - error) * np.eye(n))
                    break
                except np.linalg.LinAlgError:
                    d = max(-np.linalg.eigvalsh(M)[0], 0) + 2 * error if first else 2 * d + error
                    first = False
            self.known[a, k] = d
        return self.known[a, k]

    def floor(self, cell, density):
        """Proved energy per site of a cell (side, side, antiperiodic in the second direction)."""
        if self.q.get("side", 0):               # a certificate for one cell and one density
            assert cell == (self.q["side"], self.q["side"], False) and density == self.q["density"]
        else:
            assert min(cell[:2]) >= max(max(b.boxes) for b in self.P.blocks)
        lost = sum(c * max(self.lift(a, k) for k in momenta(cell, b.odd)) for a, (b, c) in enumerate(zip(self.P.blocks, self.cost)))
        return self.value + self.lam[0] * (density - self.q["density"]) - 1e-13 * abs(self.lam[0]) - 1.001 * lost, lost
