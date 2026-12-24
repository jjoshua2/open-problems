"""Compares every assumption of the relaxation with exact ground states, without any occupation cut-off.

- Products and commutators do not depend on the filling: 6 bosons on 4 x 4 sites test
  every kind of Gram entry (one random member of each orbit), the stationarity equalities, the tail inequality
  and the size of the moments. Weak or attractive U fills the levels above M.
- 9 bosons on 3 x 3 sites (one per site): floors found with the solver must lie below the exact energy,
  and the certificate must reproduce it with the exact moments."""
import itertools
import relax                    # sets the number of threads before numpy is loaded
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
import certify
import operators
import proof
from relax import STEPS
from solve import Solver


class Exact:
    def __init__(self, L, N, U):
        self.L, self.N, self.U = L, N, U
        self.site = {p: i for i, p in enumerate(itertools.product(range(L), repeat=2))}
        self.basis, self.cache = {}, {}
        E, v = sla.eigsh(self.hamiltonian(0), k=1, which="SA", tol=1e-13)
        self.E, self.psi = E[0], v[:, 0] * np.sign(v[:, 0].sum())

    def states(self, extra):
        """Occupations of all states with N + extra bosons."""
        if extra not in self.basis:
            total, n = self.N + extra, self.L**2
            bars = np.array(list(itertools.combinations(range(total + n - 1), n - 1)))
            occ = np.diff(np.concatenate([-np.ones((len(bars), 1), int), bars, np.full((len(bars), 1), total + n - 1)], axis=1), axis=1) - 1
            code = occ @ (14 ** np.arange(n))
            order = np.argsort(code)
            self.basis[extra] = occ[order], code[order]
        return self.basis[extra]

    def letter(self, A, l, s, extra):
        """Matrix of one site operator from the sector N + extra, and the change of the particle number."""
        if (l, s, extra) not in self.cache:
            occ, code = self.states(extra)
            n = occ[:, s]
            if 1 <= l <= A.d**2:
                a, b = divmod(l - 1, A.d)
                amp, step = (n == b) * 1.0, a - b
            else:
                step = {A.Q: 0, A.R: 0, A.B: -1, A.Bd: 1}[l]
                amp = 1.0 * {A.Q: n > A.M, A.R: n * (n > A.M), A.B: np.sqrt(n) * (n > A.M), A.Bd: np.sqrt(n + 1) * (n >= A.M)}[l]
            hit = np.nonzero(amp)[0]
            to = self.states(extra + step)[1]
            self.cache[l, s, extra] = sp.csr_matrix((amp[hit], (np.searchsorted(to, code[hit] + step * 14**s), hit)), shape=(len(to), len(n))), step
        return self.cache[l, s, extra]

    def apply(self, A, op, psi):
        """op psi and its particle number minus N. Lowering operators act first: that keeps the sectors small."""
        extra = 0
        change = lambda l: {A.Q: 0, A.R: 0, A.B: -1, A.Bd: 1}.get(l) if l > A.d**2 else (l - 1) // A.d - (l - 1) % A.d
        for (x, y), l in sorted(op, key=lambda o: change(o[1])):
            m, step = self.letter(A, l, self.site[x % self.L, y % self.L], extra)
            psi, extra = m @ psi, extra + step
        return psi, extra

    def hamiltonian(self, extra):
        occ, code = self.states(extra)
        L = self.L
        H = sp.diags((self.U / 2 * occ * (occ - 1)).sum(1)).tocsr()
        for (x, y), i in self.site.items():
            for d in STEPS[:2]:
                j = self.site[(x + d[0]) % L, (y + d[1]) % L]
                hit = occ[:, j] > 0
                to = np.searchsorted(code, code[hit] + 14**i - 14**j)
                hop = sp.csr_matrix((-np.sqrt((occ[hit, i] + 1) * occ[hit, j]), (to, np.nonzero(hit)[0])), shape=H.shape)
                H = H + hop + hop.T
        return H


def monomial(key):
    code = np.frombuffer(key.ljust(16, b"\0"), dtype=np.uint16)
    return tuple(((int(c >> 11), int(c >> 6) & 31), int(c) & 63) for c in code if c)


def compare(L, N, U, M, seed=0, **options):
    X = Exact(L, N, U)
    T = operators.build(L, M, log=lambda *a, **k: None, **options)
    A = T.A
    P = relax.Problem(T, U)
    assert proof.tails(A, T.keys)
    y = np.array([X.psi @ X.apply(A, monomial(k), X.psi)[0] for k in T.keys])
    wrong = np.zeros(2)
    rng = np.random.default_rng(seed)
    H = X.hamiltonian(0)
    for b, V in zip(P.blocks, P.values(y)):
        order = rng.permutation(len(b.i))
        pick = order[np.unique(b.orbit[order], return_index=True)[1]]            # a random member of each orbit
        need = {(int(b.i[f]), (0, 0)) for f in pick} | {(int(b.j[f]), tuple(map(int, b.r[f]))) for f in pick}
        vec = {(j, r): X.apply(A, [((p[0] + r[0], p[1] + r[1]), l) for p, l in b.ops[j]], X.psi)[0] for j, r in need}
        for o, f in enumerate(pick):
            left, right = vec[b.i[f], (0, 0)], vec[b.j[f], tuple(b.r[f])]
            direct = 2 * left @ (H @ right - X.E * right) if b.kind else left @ right
            wrong[b.kind] = max(wrong[b.kind], abs(direct - V[o]))
    occ = X.states(0)[0]
    p = X.psi**2
    hop = X.E - U / 2 * (p @ (occ * (occ - 1)).sum(1))
    tail = np.where(occ > M, M * occ, occ * (occ - 1))
    lower = P.c @ y * L * L - hop - U / 2 * (p @ tail.sum(1))
    equal = P.B @ y
    print(f"{L}x{L}, {N} bosons, U={U}, M={M}: {len(y)} moments, share above M {p @ (occ > M).mean(1):.1e}; largest errors: "
          f"Gram entries {wrong[0]:.1e}, commutator entries {wrong[1]:.1e}, density {abs(equal[0] - (N / L**2 - 1)):.1e}, "
          f"{len(equal) - 1} equalities {abs(equal[1:]).max(initial=0):.1e}, energy {abs(lower):.1e}; largest moment {abs(y).max():.3f}", flush=True)
    least = min(np.linalg.eigvalsh(z)[0] for b, g, v in zip(P.blocks, P.grids, P.values(y)) if not b.dropped for z in g.blocks(v))
    print(f"   least eigenvalue of the momentum blocks {least:.1e}, least entry that must be positive {(P.D @ y).min():.1e}", flush=True)
    assert least > -1e-9 and (P.D @ y).min() > -1e-12
    if N == L * L:            # the bounds used to pay small terms need one boson per site
        cheap = proof.prices(A, T.keys) @ np.append(y[[list(map(monomial, T.keys)).index((((0, 0), l),)) for l in (A.E(2, 2), A.E(3, 3), A.R)]], 1)
        print(f"   least margin of the bounds on the moments {(cheap - y).min():.1e}", flush=True)
        assert (cheap - y).min() > -1e-12
    assert max(wrong) < 1e-9 and abs(equal[0] - (N / L**2 - 1)) < 1e-9 and abs(equal[1:]).max(initial=0) < 1e-9 and abs(lower) < 1e-9
    assert abs(y).max() <= max(1, N / L**2) + 1e-9
    return X, T, y


def product_state(L, U, amplitudes, name="wide"):
    """The blocks of the real cells on a state without correlations that differs from site to site, averaged over
    the symmetries of the torus: they must be positive, with the right energy and density."""
    c = np.array(amplitudes) * np.random.default_rng(0).uniform(0.2, 1.8, (L, L, len(amplitudes)))
    c /= np.linalg.norm(c, axis=2, keepdims=True)
    n = np.arange(len(amplitudes))
    T = operators.build(L, log=lambda *a, **k: None, **certify.SETS[name])
    A = T.A
    P = relax.Problem(T, U, operators.guess(A, U))
    lower = np.sqrt(n[1:]) * c[..., :-1] * c[..., 1:]
    mean = np.ones((64, L, L))               # of every letter on every site; letter 0 is the identity
    mean[A.Q], mean[A.R] = (c**2)[..., A.d:].sum(2), (n * c**2)[..., A.d:].sum(2)
    mean[A.B] = mean[A.Bd] = lower[..., A.M:].sum(2)
    for i, j in itertools.product(range(A.d), repeat=2):
        mean[A.E(i, j)] = c[..., i] * c[..., j]
    code = np.array([np.frombuffer(k.ljust(16, b"\0"), dtype=np.uint16) for k in T.keys]).astype(int)
    code = code[:, code.any(0)]
    x, v, l = code >> 11, code >> 6 & 31, code & 63
    y = np.zeros(len(code))
    for p, q in ((x, v), (v, x)):
        for f, g in itertools.product((1, -1), repeat=2):
            for s, t in itertools.product(range(L), repeat=2):
                y += mean[l, (f * p + s) % L, (g * q + t) % L].prod(axis=1) / (8 * L * L)
    least = min(np.linalg.eigvalsh(z)[0] for z in sum(P.blocks_of(y), []))
    b = lower.sum(2)
    square = np.where(n > A.M, A.M * n, n * (n - 1))
    energy = (-2 * b * (np.roll(b, 1, 0) + np.roll(b, 1, 1)) + U / 2 * c**2 @ square).mean()
    print(f"uncorrelated state on {L}x{L}, U={U}: least eigenvalue of the blocks {least:.1e}, energy off by {abs(P.c @ y - energy):.1e}, "
          f"density equality off by {abs(P.B[0] @ y - ((c**2 @ n).mean() - 1))[0]:.1e}", flush=True)
    assert least > -1e-9 and abs(P.c @ y - energy) < 1e-9


if __name__ == "__main__":
    for L, U, name in ((8, 8.5, "wide"), (10, 16.0, "wide"), (12, 16.8, "wide"), (16, 16.8, "wide"), (20, 16.8, "bond")):
        product_state(L, U, [0.5, 1, 0.4, 0.3, 0.2, 0.1, 0.05], name)
    full = dict(dressed=2, two=1, three=1, pairs=2, density=1, double=1, still=1, wrap=True)
    compare(4, 6, 2.0, 2, dressed=1, pairs=1, double=1, still=0)
    compare(4, 6, 1.0, 3, ground=1, greach=2, **full)
    compare(4, 6, -1.0, 3, ground=1, greach=2, **full)
    for U, M in ((16.8, 3), (4.0, 3), (2.0, 3)):
        X, T, y = compare(3, 9, U, M, dressed=2, two=1, pairs=1, double=1, ground=0, wrap=True)
        guess = operators.guess(T.A, U)
        P = relax.Problem(T, U, guess)
        S = Solver(P, 1.0)
        S.run(200, every=200)
        S.change(0.1)
        S.run(400, every=400)
        _, zeta, lam, tau, _ = S.lifted(*S.polish(*S.result(), 100))
        low, _ = proof.prove(T, U, [z * f for z, f in zip(zeta, P.factor)], lam, tau[:P.sums.shape[0]] * P.sums_factor)
        # the certificate against the true moments: energy = positive parts + multipliers * equalities + rest
        blocks = [(z * m) @ v for z, m, v in zip(zeta, S.mult, P.values(y))]
        gap = P.c @ y - sum(blocks) - S.rest(zeta, lam, tau) @ y - lam @ (P.B @ y) - tau @ (P.D @ y)
        print(f"   proved floor {low:.6f} <= exact {X.E/X.N:.6f}; identity off by {abs(gap):.1e}; positive parts {np.round(blocks, 6)}", flush=True)
        assert low <= X.E / X.N and min(blocks) > -1e-9 and abs(gap) < 1e-9
