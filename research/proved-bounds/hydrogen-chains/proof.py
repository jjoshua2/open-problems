"""Floor from positive matrices for holes, particle-hole and three-body operators, with bounds on all rounding errors. Uses no table of model.py.

Operators (s, t spins; all sums over orbitals p, q, r, s run over ordered pairs):
    S_pq = (c_p,up c_q,dn - c_p,dn c_q,up) / sqrt 2      singlet pair, symmetric in p, q
    T_pq = (c_p,up c_q,dn + c_p,dn c_q,up) / sqrt 2, c_p,up c_q,up, c_p,dn c_q,dn      triplet pair, antisymmetric
    E_pq = sum_s c'_ps c_qs,   F_pq the three components of c' sigma c,   e_pqrs = sum_st c'_ps c'_rt c_st c_qs

    X    spin 1/2: the operators c_a,up and sum_s c'_as c_bs c_c,up of a list of orbital triples;  Y spin 3/2: c'_a,dn c_b,up c_c,up of another list

For positive matrices Z_s, Z_t (pairs p <= q or p < q; S_pp / sqrt 2 is the normalised operator), G, Gt (all pairs p, q), Zh, Zw

    H = sum Z_s S S' + sum Z_t T T' + sum G E' E / 2 + sum Gt F' F / 2 + sum Zh (X' X + X X') + sum Zw (Y' Y + Y Y')
        + const + sum g_pq E_pq + sum k[pq|rs] e_pqrs

for the averages over spin rotations. In X' X + X X' the products of six operators cancel (Erdahl's T2 condition; Zhao et al. 2004).
The sums with Z are >= 0. With N electrons sum_r e_pqrr = (N - 1) E_pq turns the rest into const + sum k'[pq|rs] e_pqrs, a two-body operator
c' c' K c c. In a state with N electrons it is at least N (N - 1) / 2 times the least eigenvalue of K on normalised pairs, singlet or triplet:
the density matrix of the pairs is positive and has the trace N (N - 1) / 2. No symmetry of the state is used, except that H and all
operators here are scalars under spin rotations, so that the state may be replaced by its average over rotations.
"""
import numpy as np
from algebra import TERMS

u = 2.0**-53


def gam(n):
    return 1.01 * n * u


class Sum:
    """An array of sums: value, sum of the sizes of the terms, and a bound on the number of terms of an entry."""

    def __init__(self, x):
        self.x, self.size, self.terms = np.array(x, dtype=float), abs(np.asarray(x, dtype=float)), 1

    def add(self, f, z, how, order=None):
        """Adds f times einsum(how, z), or z with its axes in the given order."""
        for a, b, c in ((self.x, f, z), (self.size, abs(f), abs(z))):
            a += b * (np.einsum(how, c) if order is None else c.transpose(order))
        self.terms += 1 if order else len(z)**(len(set(how.split("->")[0])) - self.x.ndim)          # orbitals summed over

    def put(self, index, v):
        """Adds the numbers v at the places `index` (a tuple of arrays; repeated places add up)."""
        if not self.x.ndim:
            self.x += v.sum(); self.size += abs(v).sum(); self.terms += len(v)
            return
        flat = np.ravel_multi_index(index, self.x.shape)
        n = self.x.size
        self.x += np.bincount(flat, v, n).reshape(self.x.shape)
        self.size += np.bincount(flat, abs(v), n).reshape(self.x.shape)
        self.terms += int(np.bincount(flat, minlength=n).max()) if len(flat) else 0


def ordered(Z, p, q, r, sign):
    """z with sum_ab Z_ab O_a X O_b' = sum_pqrs z[p,q,r,s] sum_st c_ps c_qt X c'_st c'_rs, where O_a = S_pq (p < q), S_pp / sqrt 2, or the three T_pq."""
    n = np.where(p == q, .5**.5, 1.0)
    V = Z * n[:, None] * n[None] * .25
    z = np.zeros((r * r, r * r))
    for a, f in ((p * r + q, 1.0), (q * r + p, sign)):                    # for p = q both orders are the same entry
        for b, g in ((p * r + q, 1.0), (q * r + p, sign)):
            z[np.ix_(a, b)] += f * g * V
    return z.reshape((r,) * 4)


def collect(N, e0, h, eri, Zs, Zt, G, Gt, Zh=None, Zw=None, half=None, more=None):
    """const and k' of the rest of H (Sum objects). half, more: the orbital triples (a, b, c) of the operators X and Y; X begins with every c_a."""
    r = len(h)
    i = np.arange(r)
    const, g, k = Sum(e0), Sum(h), Sum(eri / 2)
    for Z, (p, q), sign in ((Zs, np.triu_indices(r), 1), (Zt, np.triu_indices(r, 1), -1)):
        z = ordered(Z, p, q, r, sign)
        # sum_st c_ps c_qt c'_st c'_rs = 4 d_pr d_qs - 2 d_ps d_qr - 2 d_qs E_rp - 2 d_pr E_sq + d_ps E_rq + d_qr E_sp + e_sqrp
        const.add(-4, z, "pqpq->"); const.add(2, z, "pqqp->")
        g.add(2, z, "pqrq->rp"); g.add(2, z, "pqps->sq"); g.add(-1, z, "pqrp->rq"); g.add(-1, z, "pqqs->sp")
        k.add(-1, z, None, (3, 1, 2, 0))
    z = G.reshape((r,) * 4)                                               # E_pq' E_rs = e_qprs + d_pr E_qs
    g.add(-.5, z, "pqps->qs"); k.add(-.5, z, None, (1, 0, 2, 3))
    z = Gt.reshape((r,) * 4)                                              # sum over components F_pq' F_rs = 3 d_pr E_qs - e_qprs - 2 e_qsrp
    g.add(-1.5, z, "pqps->qs"); k.add(.5, z, None, (1, 0, 2, 3)); k.add(1, z, None, (1, 3, 2, 0))
    if Zh is not None:
        three_body(const, g, k, Zh, half, r)
        three_body(const, g, k, Zw, more, 0)
    k.x[:, :, i, i] += g.x[:, :, None] / (N - 1)
    k.size[:, :, i, i] += g.size[:, :, None] / (N - 1)
    k.terms += g.terms
    return const, k


def three_body(const, g, k, Z, triples, singles):
    """Subtracts sum_ab Z_ab (O_a' O_b + O_b O_a') from the rest of H. The operators are c_a,up for a < singles, then the triples."""
    r = len(g.x)
    kinds = [("c", 0, np.arange(singles)[:, None])] if singles else []
    kinds.append(("T" if singles else "W", singles, triples))
    for x, at, X in kinds:
        for y, to, Y in kinds:
            if (x, y) == ("T", "c"): continue                             # the transpose of ("c", "T"): counted there twice
            i, j = (t.ravel() for t in np.meshgrid(np.arange(len(X)), np.arange(len(Y)), indexing="ij"))
            z = Z[at:at + len(X), to:to + len(Y)].ravel() * (1 if x == y else 2)
            name = dict([(s, X[i, n]) for n, s in enumerate("abc"[:X.shape[1]])] + [(s, Y[j, n]) for n, s in enumerate("def"[:Y.shape[1]])])
            for f, same, moment in TERMS[x, y]:
                on = z != 0
                for s, t in same: on &= name[s] == name[t]
                target = const if not moment else g if len(moment) == 2 else k
                target.put(tuple(name[s][on] for s in moment), -f * z[on])


def pair_matrices(k):
    """sum k[pq|rs] e_pqrs = sum K c'_p c'_q c_s c_r with K[pq, rs] = k[pr|qs], on normalised singlet pairs and on triplet pairs."""
    r = len(k)
    K = k.transpose(0, 2, 1, 3).reshape(r * r, r * r)
    out = []
    for sign, (p, q) in ((1, np.triu_indices(r)), (-1, np.triu_indices(r, 1))):
        a, b = p * r + q, q * r + p
        M = K[np.ix_(a, a)] + K[np.ix_(b, b)] + sign * (K[np.ix_(a, b)] + K[np.ix_(b, a)])
        n = np.where(p == q, .5**.5, 1.0)                                 # for p = q the four terms are one and the same, S_pp = sqrt 2 (S_pp / sqrt 2)
        out.append(M * n[:, None] * n[None])
    return out


def estimate(N, e0, h, eri, *Z, half=None, more=None):
    """The floor without the rounding errors."""
    const, k = collect(N, e0, h, eri, *Z, half=half, more=more)
    return const.x + N * (N - 1) / 2 * min(np.linalg.eigvalsh((M + M.T) / 2)[0] for M in pair_matrices(k.x))


# ---------- with bounds for the rounding errors ----------

def positive(M):
    """True only if the symmetric matrix M of doubles is positive semidefinite (floating-point Cholesky factor of M - c; Rump 2006)."""
    n = len(M)
    c = 1.05 * gam(n + 4) * float(np.trace(M)) + 1e-300
    A = M.copy()
    A[np.diag_indices(n)] -= c
    try:
        np.linalg.cholesky(A)
    except np.linalg.LinAlgError:
        return False
    return True


def lifted(Z):
    """A positive matrix of doubles next to Z."""
    Z = (Z + Z.T) / 2
    d = max(-float(np.linalg.eigvalsh(Z)[0]), 0) + 1e-15 * float(np.trace(Z))
    while True:
        M = Z.copy()
        M[np.diag_indices(len(M))] += d
        if positive(M): return M
        d = 2 * d + 1e-16


def least(M):
    """Lower bound for the least eigenvalue of the symmetric matrix M of doubles."""
    n = len(M)
    t = float(np.linalg.eigvalsh(M)[0])
    step = 1e-13 * float(abs(M).max()) * n
    while True:
        A = M.copy()
        A[np.diag_indices(n)] -= t - step
        if positive(A): return t - step - 4 * u * (abs(t) + float(abs(M.diagonal()).max()))
        step *= 2


def floor(N, e0, h, eri, *Z, half=None, more=None):
    """Proved lower bound of the total energy for the given doubles e0, h, eri and any number matrices Z (they are lifted to positive ones first)."""
    r = len(h)
    const, k = collect(N, e0, h, eri, *(lifted(z) for z in Z), half=half, more=more)
    low = np.inf
    for M, size in zip(pair_matrices(k.x), pair_matrices_size(k.size)):
        M = (M + M.T) / 2
        low = min(low, least(M) - gam(k.terms + 80) * float(np.linalg.norm(size)) * 1.01)
    total = float(const.x) + N * (N - 1) / 2 * low
    return total - gam(const.terms + 80) * float(const.size) - 8 * u * (abs(float(const.x)) + abs(N * (N - 1) / 2 * low))


def allowance(N, r, d):
    """Bound for the change of the energy when E_nuc, every h_pq and every (pq|rs) change by at most d.

    |sum dh_pq <E_pq>| <= N |dh| <= N r d. In the two-body part K changes by at most 2 d per entry on normalised pairs, so its eigenvalues by at
    most 2 d r (r + 1) / 2."""
    return 1.01 * d * (1 + N * r + N * (N - 1) / 2 * r * (r + 1))


def pair_matrices_size(k):
    r = len(k)
    K = k.transpose(0, 2, 1, 3).reshape(r * r, r * r)
    out = []
    for p, q in (np.triu_indices(r), np.triu_indices(r, 1)):
        a, b = p * r + q, q * r + p
        out.append(K[np.ix_(a, a)] + K[np.ix_(b, b)] + K[np.ix_(a, b)] + K[np.ix_(b, a)])
    return out
