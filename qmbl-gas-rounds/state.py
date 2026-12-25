"""Electron gas in two or three dimensions, crystal or liquid, any periodic cell of the list: a pair function and determinants on coordinates that move in rounds.
Prepared by an AI system (Claude) for jjoshua2, not checked by a person.

    psi(x) = exp(U) det[ phi_j(X_i) ]   (one determinant for each spin)

x -> X in S rounds. In round s every electron i sums over the others, with short-ranged radial functions g_l of the present distances r and separations d,
    scalars h_l = sum_j g_l(r),   vectors v_l = sum_j g_l(r) d,   tensors Q_l = sum_j g_l(r) d d,
adds to U a pair function of the present distances and w_i = h.H.h + v.V.v + Q.W.Q, and moves by
    xi_i = sum_l (e_l + sum_m E_lm h_m) v_l + sum_lm B_lm Q_l v_m + sum_j sum_lm g_l(r_ij) (C_lm h_m(j) d_ij + A_lm v_m(j) + L_lm (v_m(j).d_ij) d_ij),
the last sum with what the partner j sees of its own neighbours.
`cs`, `bs`: the same waves with the spin density (charge times spin, spin times spin), for liquids with both spins.
w_i and xi_i are kept finite, so no arrangement of the electrons can run away. Round 0 also has the contact term and the longest density waves.

Orbitals phi_j are sums of waves cos(q y + phase). Crystal: one orbital for each class of waves that differ by reciprocal vectors of the lattice, so the lowest ones fill its first
Brillouin zone; the higher waves of a class have a share that depends on their energy alone (`t`). The lattice moves with the electrons, its place is read off the phases of its own density
waves, so the total momentum is zero. Liquid: single waves, which also take the electrons of a crystal that are more than its sites.
Order: Q, the strength of the density waves of the lattice (`order`: their wave vectors and signs for down spins) over the whole cell, is known to the state. A polynomial of Q is part of U at
the coordinates of every round (`f`), and every round moves the electrons along these waves by a polynomial of Q (`m`). A ramp (`ramp`: strength and limit for
every star) lets log psi climb with Q at the last coordinates as long as Q is below what the crystal has at rest: with it random starts freeze soon.
The numbers e, E, B, C, A, L of a round can depend on the order too (`D`: what they gain with y and y^2): y_i is the mean over the electrons around i of how well each fits the lattice that all
form together (`span`: how far around, 0: the whole cell, where y is Q), less its mean value and in units of `mid`.

Lifts (`cq`, liquids with both spins): psi is multiplied by 1 + sum over pairs of electrons of opposite spin that are lifted from occupied waves k, l to empty waves K, L = k + l - K,
the amplitude a law of the lift energy D = K^2 + L^2 - k^2 - l^2 and the transfer q = K - k: sum_bs cq_bs exp(-LIFT_B[b] D - LIFT_S[s] q^2) over the volume.
`pure` (closed shells, N_up = N_dn): a state of total spin 0. Pairs of equal spin are lifted by the same law, with exchange. Everything else must not know the spins: one kind of partners in the
sums (`u0` with one row), no waves of the spin density, the contact term and the second-order terms of opposite spins for all pairs.
What differs between equal and opposite spins then belongs to the total spin of a pair: with `tp` the 1 + ... of the lifts also gets sum over pairs B(r) (1 - P) / 2, r the first distance, P the exchange of
the last places of the two electrons in the determinants, over the determinants (-1 for two electrons of equal spin). Only pairs of total spin 1 feel B, sum_l tp_l times two contact terms and radial functions.
`equal`: only this of `pure`, for a state that keeps two kinds of partners: pairs of equal spin are lifted by the same law, with exchange. `tp` can be used there as well (closed shells, N_up = N_dn).

Second order (`P2`: kind of pair (0 alike, 1 opposite spins), row, function): with R = X_i - X_j at the last coordinates and g_l = exp(-r^2 / 2 WIDTH[l]^2) (1 - (r / far)^6)^3, `far`: end of these
functions, half the shortest period by default,
    W_ij = sum_l g_l (P2[0, l] + P2[1, l] R R)    joint motion of two electrons:   the bracket of the lifts gets 1/2 sum_(i != j) W_ij,ab (d_ia d_jb D) / D,
    S_i = sum_j sum_l g_l (P2[2, l] + P2[3, l] R R)    one electron twice:   exp(1/2 S_i,ab d_ia d_ib) on D, so each wave q of row i gets exp(-(q.S_i.q - its mean over the filled waves) / 2).
Without the other electrons of a pair only their relative motion can count, so S_i = -sum_j W_ij is where to start (rows 2, 3 = minus rows 0, 1).

build(instance) -> f(params, x) -> (sign, log|psi|), x: (batch, n * dim) in bohr. Lengths below in units of rs. `reach`: where the functions of the sums end
(by default half the shortest period, like the pair function), the same in cells of different size so that the numbers carry over."""

import functools
import itertools

import jax
import jax.numpy as jnp
import numpy as np

jax.config.update('jax_enable_x64', True)

# the periodic cell as a box with rectangular sides (ratios), the points that repeat inside it, and their number
BOX = {
    'sc': ([1, 1, 1], [[0, 0, 0]]),
    'bcc': ([1, 1, 1], [[0, 0, 0], [0.5, 0.5, 0.5]]),
    'fcc': ([1, 1, 1], [[0, 0, 0], [0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0]]),
    'square': ([1, 1], [[0, 0]]),
    'triangular': ([1, 3**0.5], [[0, 0], [0.5, 0.5]]),
}
STEP = 0.5  # distance between the radial functions
LIFT_B, LIFT_S, LIFT_TOP = (0.3, 0.6, 1.2), (0.0, 0.25, 1.0, 4.0), 8.0  # law of the lifts; the largest lift energy of one electron
WIDTH = (0.7, 1.1, 1.7)  # of the functions of the second-order terms
TOUCH = (1.5, 2.4)  # ranges of the contact terms of `tp`, over sqrt(rs)
WINDOWS = 3  # windows of the lattice sums: t^3 (1 - t)^m with t = 1 - (r / wide)^2


class Cell:
    """n electrons in the simulation cell of the instance: box sides, the points inside, reciprocal vectors by length (one of each pair k, -k)"""

    def __init__(s, lattice, n):
        if lattice.startswith('rect-'):
            side, points = [float(v) for v in lattice[5:].split('x')], [[0.0] * len(lattice[5:].split('x'))]
        else:
            side, points = BOX[lattice]
        s.dim, s.n = len(side), n
        vol = n * (4 * np.pi / 3 if s.dim == 3 else np.pi)  # of the periodic cell
        side = np.array(side, float)
        s.box = side * (len(points) * vol / side.prod()) ** (1 / s.dim)
        s.points = np.array(points) * s.box
        g = np.stack(np.meshgrid(*[np.arange(-14, 15)] * s.dim, indexing='ij'), -1).reshape(-1, s.dim)
        g = g[np.abs(np.exp(2j * np.pi * g @ np.array(points).T).sum(1)) > 1e-6]  # reciprocal vectors of the centred box
        k = 2 * np.pi * g / s.box
        k = k[[tuple(v) > (0,) * s.dim for v in g.tolist()]]
        k2 = np.round((k**2).sum(1), 8)
        o = np.lexsort((*k.T, k2))
        s.k, s.k2, s.shells = k[o], k2[o], np.unique(k2)
        r = np.stack(np.meshgrid(*[np.arange(-1, 2)] * s.dim, indexing='ij'), -1).reshape(-1, 1, s.dim) * s.box + s.points
        r = np.linalg.norm(r.reshape(-1, s.dim), axis=1)
        s.rc = r[r > 1e-9].min() / 2  # half the shortest period: range of the radial functions

    def nearest(s, d, xp=jnp):
        """shortest periodic copies of the separations d, and their squared lengths"""
        best = None
        for c in s.points:
            e = d - c
            e = e - s.box * xp.round(e / s.box)
            r2 = (e**2).sum(-1)
            best = (e, r2) if best is None else (xp.where((r2 < best[1])[..., None], e, best[0]), xp.minimum(r2, best[1]))
        return best


def filled(c, count):
    """plane waves of lowest energy for `count` electrons: k = 0 and one of each pair k, -k. In an open shell the pairs with the lowest screened exchange energy"""
    assert count % 2, 'an even number of plane waves has a momentum'
    m = (count - 1) // 2
    top = c.k2[m - 1] if m else 0.0
    full, some = c.k[: m][c.k2[: m] < top - 1e-6], c.k[abs(c.k2 - top) < 1e-6]
    more = m - len(full)
    if 0 < more < len(some):
        inner = np.concatenate([np.zeros((1, c.dim)), full, -full])
        V = lambda a, b: 1 / (((a[:, None] - b[None]) ** 2).sum(-1) + 0.5) ** ((c.dim - 1) / 2)
        one = V(some, inner).sum(1)
        two = V(some, some) + V(some, -some)
        best = max(itertools.combinations(range(len(some)), more), key=lambda i: round(one[list(i)].sum() + two[np.ix_(i, i)].sum() / 2, 9))
        some = some[list(best)]
    return np.concatenate([full, some])


@functools.lru_cache
def lift_table(lattice, nup, ndn, whole=False):
    """All lifts of one electron from an occupied wave k (0, +h, -h in the order of `filled`) to an empty wave K by an energy K^2 - k^2 up to LIFT_TOP, for each spin: h, K (one of each pair
    K, -K), then for each lift the positions a of K and i of k, the position q of K - k or k - K among the transfers Q (one of each pair too), s = +1 or -1, d the energy; and Q.
    whole: from every k to every K, so that two electrons can also exchange their empty waves"""
    c, out, Q = Cell(lattice, nup + ndn), [], []
    index = lambda k: np.round(k * c.box / (2 * np.pi)).astype(int)
    for m in (nup, ndn):
        h = filled(c, m)
        k, taken = np.concatenate([np.zeros((1, c.dim)), h, -h]), {tuple(g) for g in index(h).tolist()}
        K = c.k[c.k2 <= (h**2).sum(1).max(initial=0) + LIFT_TOP]
        K = K[[tuple(g) not in taken for g in index(K).tolist()]]
        d = (K**2).sum(1)[:, None] - (k**2).sum(1)
        a, i = np.nonzero((d <= LIFT_TOP) | whole)
        q = index(K[a] - k[i])
        s = np.array([1 if tuple(g) > (0,) * c.dim else -1 for g in q.tolist()])
        out.append(dict(h=h, K=K, a=a, i=i, s=s, d=d[a, i]))
        Q.append(q * s[:, None])
    q, j = np.unique(np.concatenate(Q), axis=0, return_inverse=True)
    for t, i in zip(out, np.split(j.ravel(), [len(Q[0])])):
        t['q'] = i
    return out, q * 2 * np.pi / c.box


def groups(q, count):
    """the lifts of each transfer: their positions (transfer, place), and 1 where there is one"""
    size = np.bincount(q, minlength=count)
    at = np.zeros((count, size.max()), int)
    on = np.arange(size.max()) < size[:, None]
    at[on] = np.argsort(q, kind='stable')
    return at, on.astype(float)


def bump(t):
    """cubic B-spline of unit spacing"""
    t = jnp.abs(t)
    return jnp.where(t < 1, 2 / 3 - t**2 + t**3 / 2, jnp.where(t < 2, (2 - t) ** 3 / 6, 0.0))


def radial(r, rc, count, first=0):
    """`count` smooth functions of the distance, centred at first * STEP and on, even at r = 0, zero from rc on; last axis"""
    t = r[..., None] / STEP
    k = first + jnp.arange(count)
    f = bump(t - k) + jnp.where(k > 0, bump(t + k), 0.0)
    return f * (jnp.clip(1 - (r[..., None] / rc) ** 2, 0, None) ** 3)


def contact(r, rc, rs, dim, same):
    """log psi of a pair close together: slope rs / 4 and rs / 2 in three dimensions, rs / 3 and rs in two, for equal and opposite spins"""
    slope = rs * jnp.where(same, 1 / 4 if dim == 3 else 1 / 3, 1 / 2 if dim == 3 else 1.0)
    size = jnp.where(same, 2.4, 1.5) / np.sqrt(rs)
    return -slope * size * jnp.exp(-r / size) * jnp.clip(1 - (r / rc) ** 2, 0, None) ** 3


def build(instance):
    q = instance['params']
    nup, n, rs = int(q['N_up']), int(q['N_up']) + int(q['N_dn']), float(q['rs'])
    c = Cell(instance['lattice'], n)
    same = np.asarray((np.arange(n)[:, None] < nup) == (np.arange(n) < nup))
    off = jnp.asarray(~np.eye(n, dtype=bool))
    eye = jnp.eye(c.dim)

    def split(a, channels):  # radial functions for partners of the same spin and of the other one
        return a if channels == 1 else jnp.concatenate([a * same[..., None], a * ~same[..., None]], -1)

    def order(p, s, z):  # the density waves of the lattice at the coordinates of a round: a factor and moves that depend on their strength
        G, star, D = p['order'][:, :-1], jax.nn.one_hot(p['star'].astype(int), p['f'].shape[1]), c.dim
        up = jnp.where(jnp.arange(n)[:, None] < nup, 1.0, p['order'][:, -1])
        C, S = up * jnp.cos(z @ G.T), up * jnp.sin(z @ G.T)
        A, B, count = C.mean(0), S.mean(0), star.sum(0)
        Q = ((A**2 + B**2) @ star / count)[:, None] ** jnp.arange(4)
        U = n * (p['f'][s] * Q[:, 1:]).sum()
        if s == len(p['m']):  # the last coordinates; the ramp: on the way from disorder to order log psi climbs steeply with the order, in the crystal at rest nothing changes
            if 'ramp' in p:
                U = U - n * (p['ramp'][:, 0] * jnp.clip(1 - Q[:, 1] / p['ramp'][:, 1], 0, None) ** 3).sum()
            return U, 0.0
        w = star @ ((p['m'][s] * Q[:, :3]).sum(1) / count) * D / (G**2).sum(1)
        return U, -(S * A - C * B) @ (G * w[:, None])

    def seen(p, stars, z, d, r2):  # the lattice as each electron sees it around itself: neighbours in windows of the distance, weighted with the waves of the lattice; and the way to its planes
        G, star = p['order'][:, :-1], jax.nn.one_hot(p['star'].astype(int), stars)
        up = jnp.where(jnp.arange(n)[:, None] < nup, 1.0, p['order'][:, -1])
        C, S, count = up * jnp.cos(z @ G.T), up * jnp.sin(z @ G.T), star.sum(0)
        t = jnp.where(off, jnp.clip(1 - r2 / p['wide'] ** 2, 0, None), 0.0)[..., None]
        win = t**3 * (1 - t) ** jnp.arange(WINDOWS)
        co, si = C[:, None] * C + S[:, None] * S, S[:, None] * C - C[:, None] * S
        q = jnp.einsum('ijm,ijk,kt->itm', win, co, star / count).reshape(n, -1)
        return q, -jnp.einsum('ijm,ijk,kt,ka->itma', win, si, star * c.dim / (count * (G**2).sum(1)[:, None]), G).reshape(n, -1, c.dim)

    def fits(p, z, r2):  # how well the electrons around each electron fit the lattice that all form together, weights (1 - (r / span)^2)^3; without a span the mean over the cell, Q
        G, last = p['order'], jax.nn.one_hot(p['star'].astype(int), p['f'].shape[1])[:, -1]  # the last star: waves of the charge
        up, a = jnp.where(jnp.arange(n)[:, None] < nup, 1.0, G[:, -1]), z @ G[:, :-1].T
        C, S = up * jnp.cos(a), up * jnp.sin(a)
        W = jnp.where(off & (p['span'] > 0), jnp.clip(1 - r2 / jnp.maximum(p['span'], 1e-9) ** 2, 0, None) ** 3, 1.0)
        return W @ ((C * C.mean(0) + S * S.mean(0)) @ last) / last.sum() / W.sum(1)

    def second(p, z):  # fields of the second-order terms: W (n, n, dim, dim) for pairs, S (n, dim, dim) for single electrons
        d, r2 = c.nearest(z[:, None] - z[None])
        g = jnp.where(off, jnp.clip(1 - (r2 / jnp.minimum(p.get('far', c.rc), c.rc) ** 2) ** 3, 0, None), 0.0)[..., None] ** 3 * jnp.exp(-r2[..., None] / (2 * jnp.array(WIDTH) ** 2))
        f = jnp.where(jnp.asarray(alike(p))[..., None], g @ p['P2'][0].T, g @ p['P2'][-1].T)[..., None, None]
        dd = d[..., None] * d[..., None, :]
        return f[:, :, 0] * eye + f[:, :, 1] * dd, (f[:, :, 2] * eye + f[:, :, 3] * dd).sum(1)

    def alike(p):  # pairs of equal spin; all pairs, if there is one determinant and one kind of partners; none for a state of total spin 0
        return same & ('pure' not in p) | ('joint' in p and len(p['u0']) == 1)

    def smear(S, q, low):  # factors (electron, *waves) of the waves q in the rows of electrons with the fields S; low: the filled waves
        return jnp.exp(-jnp.tensordot(S, q[..., None] * q[..., None, :] - low.T @ low / len(low), ((1, 2), (-2, -1))) / 2)

    def lifted(y, h, K, S=None):  # the determinant with the occupied wave k (columns: 0, +h, -h) replaced by the empty wave K (rows), over the determinant
        ph = y @ h.T
        M, up = jnp.concatenate([jnp.ones((len(y), 1)), jnp.cos(ph), jnp.sin(ph)], 1), jnp.exp(1j * (K @ y.T))
        if S is not None:
            low = jnp.concatenate([jnp.zeros((1, c.dim)), h, h])
            M, up = M * smear(S, low, low), up * smear(S, jnp.asarray(K), low).T
        inv = jnp.linalg.inv(M)
        a, b = jnp.split(inv[1:] / 2, 2)
        return up @ jnp.concatenate([inv[:1] + 0j, a - 1j * b, a + 1j * b]).T

    def lifts(p, z, S=None):  # exp(-b D) is a product over the two electrons, so the sum over the pairs is, for each transfer, a product of one sum of each spin
        equal = 'pure' in p or 'equal' in p
        t, Q = lift_table(instance['lattice'], nup, n - nup, equal)
        sums, x = [], 0.0
        for w, y, T in zip(t, (z[:nup], z[nup:]), (None, None) if S is None else (S[:nup], S[nup:])):
            r = lifted(y, w['h'], w['K'], T)[w['a'], w['i']]
            r = jnp.real(r) + 1j * w['s'] * jnp.imag(r)  # the inverted lift is the complex conjugate
            sums.append([jax.ops.segment_sum(jnp.exp(-b * w['d']) * r, w['q'], len(Q)) for b in LIFT_B])
            if equal:  # two lifts within one determinant, r_Kk r_Ll - r_Kl r_Lk: in the second product the transfer of the law is that of the exchanged electrons, half the sum of all four waves
                at, on = groups(w['q'], len(Q))
                mid = w['s'][:, None] * (w['K'][w['a']] + np.concatenate([np.zeros((1, c.dim)), w['h'], -w['h']])[w['i']]) / 2
                X = np.exp(-np.multiply.outer((Q**2).sum(1), LIFT_S))[:, None, None] - np.exp(-np.multiply.outer(((mid[at][:, :, None] + mid[at][:, None]) ** 2).sum(-1), LIFT_S))
                g = np.exp(-np.multiply.outer(w['d'][at], LIFT_B)) * on[..., None]
                M = jnp.einsum('bs,qib,qjb,qijs->qij', p['cq'], g, g, X) * len(c.points) / c.box.prod()
                x = x + sum(jnp.einsum('qi,qij,qj->', v, M, v) for v in (jnp.real(r)[at], jnp.imag(r)[at]))
        F = p['cq'] @ jnp.exp(-jnp.outer(jnp.array(LIFT_S), (Q**2).sum(1))) * 2 * len(c.points) / c.box.prod()
        return x + sum(jnp.sum(f * jnp.real(a * jnp.conj(b))) for f, a, b in zip(F, *sums))

    def triplets(p, x, up, down):  # pairs of total spin 1; up, down: rows of the two determinants, both with the same orbitals
        r2 = c.nearest(x[:, None] - x[None])[1]
        r = jnp.sqrt(jnp.where(off, r2, 1.0))
        near = jnp.exp(-r[..., None] * np.sqrt(rs) / np.array(TOUCH)) * jnp.clip(1 - (r[..., None] / c.rc) ** 2, 0, None) ** 3
        B = jnp.where(off, jnp.concatenate([near, radial(r, c.rc, p['tp'].size - len(TOUCH))], -1) @ p['tp'], 0.0)
        P = (down @ jnp.linalg.inv(up)).T * (up @ jnp.linalg.inv(down))
        return (B * same).sum() / 2 + (B[:nup, nup:] * (1 - P)).sum() / 2

    def single(p, x):
        x = x.reshape(n, c.dim) / rs
        z, U, rounds = x, 0.0, len(p['top'])
        for s in range(rounds):
            d, r2 = c.nearest(z[:, None] - z[None])
            r = jnp.sqrt(jnp.where(off, r2, 1.0))
            on = jnp.where(off & (r < c.rc), 1.0, 0.0)
            u = p[f'u{s}']
            U = U + ((on[..., None] * split(radial(r, c.rc, u.shape[1]), len(u))) @ u.ravel()).sum() / 2
            if s == 0:
                U = U + (on * contact(r, c.rc, rs, c.dim, jnp.asarray(alike(p)))).sum() / 2
            Uo, move = order(p, s, z) if 'f' in p and p['f'].size else (0.0, 0.0)
            U = U + Uo
            for m, (s2, w, b) in enumerate(zip(c.shells, p['c'], p['b'])) if s == 0 else ():  # density waves in U and in the first move
                k = c.k[c.k2 == s2]
                a = z @ k.T
                C, S = jnp.cos(a), jnp.sin(a)
                for sign, w, b in ((0, w, b), (1, p['cs'][:, m], p['bs'][:, m])) if 'cs' in p and p['cs'].size else ((0, w, b),):  # sign 1: with those of the spin density
                    if sign:
                        spin = jnp.where(jnp.arange(n)[:, None] < nup, 1.0, -1.0)
                        C0, S0, C1, S1 = C.sum(0), S.sum(0), (spin * C).sum(0), (spin * S).sum(0)
                        U = U + (2 * w[0] * (C0 * C1 + S0 * S1) + w[1] * (C1**2 + S1**2)).sum() / n
                        move = move + (b[0] * (S * (C1 + spin * C0) - C * (S1 + spin * S0)) + b[1] * spin * (S * C1 - C * S1)) @ k / n
                    else:
                        U = U + w * (C.sum(0) ** 2 + S.sum(0) ** 2).sum() / n
                        move = move + b / n * (S * C.sum(0) - C * S.sum(0)) @ k
            G, L, ch = p[f'e{s}'].size, p[f'B{s}'].shape[0], len(u)
            if G:
                g = on[..., None] * radial(r, p.get('reach', c.rc), G // ch, p['first'])
                gt = split(g[..., : L // ch], ch)
                g = split(g, ch)
                h = g.sum(1) - p[f'h{s}']
                v = jnp.einsum('ijl,ija->ila', g, d)
                Q = jnp.einsum('ijl,ija,ijb->ilab', gt, d, d)
                i, j = np.triu_indices(G)
                w = (h[:, i] * h[:, j]) @ p[f'H{s}'] + (v[:, i] * v[:, j]).sum(-1) @ p[f'V{s}']
                i, j = np.triu_indices(L)
                w = w + (Q[:, i] * Q[:, j]).sum((-1, -2)) @ p[f'W{s}']
                sizes = [p[f'{k}{s}'].shape for k in 'eEBCAL']
                numbers = jnp.concatenate([p[f'{k}{s}'].ravel() for k in 'eEBCAL'])[None]  # of the moves
                if f'D{s}' in p and p[f'D{s}'].size:  # they depend on the order around each electron
                    y = [(fits(p, z, r2) - p['mid'][s, 0]) / p['mid'][s, 1]]
                    for _ in p[f'D{s}'][1:]:  # its powers
                        y.append(y[-1] * y[0])
                    numbers = numbers + jnp.stack(y, 1) @ p[f'D{s}']
                numbers = jnp.split(jnp.broadcast_to(numbers, (n, numbers.shape[1])), np.cumsum([np.prod(k) for k in sizes])[:-1], 1)
                e1, E1, B1, C1, A1, L1 = (a.reshape(n, *k) for a, k in zip(numbers, sizes))
                xi = jnp.einsum('il,ila->ia', e1 + jnp.einsum('ilm,im->il', E1, h), v) + jnp.einsum('ilm,ilab,imb->ia', B1, Q, v)
                far = jnp.einsum('ijl,jl->ij', g, jnp.einsum('jlm,jm->jl', C1, h)) + jnp.einsum('ijl,jla,ija->ij', g, jnp.einsum('jlm,jma->jla', L1, v), d)
                xi = xi + jnp.einsum('ij,ija->ia', far, d) + jnp.einsum('ijl,jla->ia', g, jnp.einsum('jlm,jma->jla', A1, v))
                if f'J{s}' in p and p[f'J{s}'].size:
                    q, way = seen(p, p[f'q{s}'].size // WINDOWS, z, d, r2)
                    q = q - p[f'q{s}']
                    i, j = np.triu_indices(q.shape[1])
                    w = w + q @ p[f'J{s}'] + (q[:, i] * q[:, j]) @ p[f'N{s}'] + ((q @ p[f'O{s}']) * h).sum(1)
                    xi = xi + jnp.einsum('il,ila->ia', p[f'x{s}'] + jnp.concatenate([h, q], 1) @ p[f'X{s}'].T, way) + jnp.einsum('il,ila->ia', q @ p[f'Y{s}'].T, v)
                U = U + (w / jnp.sqrt(1 + (w / p['top'][s, 0]) ** 2)).sum()
                move = move + xi / jnp.sqrt(1 + (xi**2).sum(1, keepdims=True) / p['top'][s, 1] ** 2)
            z = z + move
        if 'f' in p and p['f'].size:
            U = U + order(p, rounds, z)[0]
        if 'lattice' in p:  # where the lattice sits
            a = x @ (2 * np.pi * jnp.linalg.inv(p['lattice']))
            m = jnp.where(jnp.arange(n)[:, None] < nup, 1.0, p['down'])
            z = z - jnp.arctan2((m * jnp.sin(a)).sum(0), (m * jnp.cos(a)).sum(0)) / (2 * np.pi) @ p['lattice']
        sign, val, rows, slopes = 1.0, U, [], []
        W, S = second(p, z) if 'P2' in p and p['P2'].size else (None, None)
        joint = 'joint' in p  # one determinant of all electrons: the rows of the up electrons from wave[0], those of the down electrons from wave[1], n orbitals each
        for i, (lo, hi) in enumerate([(0, nup), (nup, n)][: 1 + (nup < n)]):
            w = p['wave'][i][: n if joint else hi - lo]  # (orbital, wave, [q, phase, weight, energy above the orbital's lowest wave])
            mix = jnp.exp(-w[..., -1:] / jnp.array([6.0, 3.0, 1.5, 0.75])) @ jnp.append(p['t'], 1 - p['t'].sum())  # shares of the waves, 1 for the lowest
            q, share = w[..., : c.dim], (w[..., c.dim + 1] * mix)[:, None]
            a = z[lo:hi] @ jnp.moveaxis(q, -1, -2) + w[..., c.dim][:, None]
            if S is not None:
                share = share * jnp.moveaxis(smear(S[lo:hi], q, q[:, 0]), 0, 1)  # the first wave of an orbital is the lowest, a filled one
                slopes.append(-jnp.einsum('oiw,owa->aio', jnp.sin(a) * share, q))
            rows.append((jnp.cos(a) * share).sum(-1).T)  # (electron, orbital)
        if joint:
            rows, slopes = [jnp.concatenate(rows)], [jnp.concatenate(slopes, 1)] if slopes else []
        for M in rows:
            sg, la = jnp.linalg.slogdet(M)
            sign, val = sign * sg, val + la
        first, x, more = x, 1.0, 'cq' in p and p['cq'].size
        if S is not None:  # B[a, i, j] = sum_k (d_a phi_k)(i) inverse_kj, zero between the determinants; d_ia d_jb D / D = b_ia b_jb - B_a,ij B_b,ji
            B = jnp.concatenate([jnp.pad(D @ jnp.linalg.inv(M), ((0, 0), (0, 0), (lo, n - lo - len(M)))) for D, M, lo in zip(slopes, rows, (0, nup))], 1)
            b = jnp.einsum('aii->ai', B)
            x = x + (jnp.einsum('ijab,ai,bj->', W, b, b) - jnp.einsum('ijab,aij,bji->', W, B, B)) / 2
        if more:
            x = x + lifts(p, z, S)
        if 'tp' in p and p['tp'].size:
            x = x + triplets(p, first, *rows)
        if more or S is not None:
            sign, val = sign * jnp.sign(x), val + jnp.log(jnp.abs(x))
        return sign, val

    f = jax.vmap(single, (None, 0))
    return lambda params, x: f({k: jnp.asarray(v) for k, v in params.items()}, jnp.asarray(x))
