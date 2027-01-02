"""3D electron gas, 18 + 18 electrons, rect-3x3x2, rs = 5: a sum of three wave functions from three independent runs.
Prepared by an AI system (Claude) for jjoshua2, not checked by a person.

    psi = w_a exp(-o_a) psi_a + w_e exp(-o_e) psi_e + w_c exp(-o_c) psi_c

psi_a, psi_e: moved coordinates in rounds, open-shell singlet, lifted pairs (`_part_a`, `_part_e`). psi_c: backflow by plane waves, pair motion, lifted pairs (`_part_c`).
params: 'a.*', 'e.*', 'c.*' the numbers of each part, 'w' the weights, 'o' the logarithms of the norms.

build(instance) -> f(params, x) -> (sign, log|psi|), x: (batch, 108) in bohr."""
import jax
import jax.numpy as jnp
import numpy as np

jax.config.update('jax_enable_x64', True)


# ============================== part a ==============================
def _part_a():
    """Electron gas in two or three dimensions, crystal or liquid, any periodic cell of the list: a pair function and determinants on coordinates that move in rounds.
    Prepared by an AI system (Claude) for jjoshua2, not checked by a person.

        psi(x) = exp(U) det[ phi_j(X_i) ]   (one determinant for each spin)

    x -> X in S rounds. In round s every electron i sums over the others, with short-ranged radial functions g_l of the present distances r and separations d,
        scalars h_l = sum_j g_l(r),   vectors v_l = sum_j g_l(r) d,   tensors Q_l = sum_j g_l(r) d d,
    adds to U a pair function of the present distances and w_i = h.H.h + v.V.v + Q.W.Q, and moves by
        xi_i = sum_l (e_l + sum_m E_lm h_m) v_l + sum_lm B_lm Q_l v_m + sum_j sum_lm g_l(r_ij) (C_lm h_m(j) d_ij + A_lm v_m(j) + L_lm (v_m(j).d_ij) d_ij),
    the last sum with what the partner j sees of its own neighbours.
    w_i and xi_i are kept finite, so no arrangement of the electrons can run away. Round 0 also has the contact term and the longest density waves.

    Orbitals phi_j are sums of waves cos(q y + phase). Crystal: one orbital for each class of waves that differ by reciprocal vectors of the lattice, so the lowest ones fill its first
    Brillouin zone; the higher waves of a class have a share that depends on their energy alone (`t`). The lattice moves with the electrons, its place is read off the phases of its own density
    waves, so the total momentum is zero. Liquid: single waves, which also take the electrons of a crystal that are more than its sites.
    Order: Q, the strength of the density waves of the lattice (`order`: their wave vectors and signs for down spins) over the whole cell, is known to the state. A polynomial of Q is part of U at
    the coordinates of every round (`f`), and every round moves the electrons along these waves by a polynomial of Q (`m`). U can also have a pull (`pull`) for
    waves that are far weaker than in a crystal, which crystals hardly feel; with it random starts freeze soon.

    Lifts (`cq`, liquids with both spins): psi is multiplied by 1 + sum over pairs of electrons of opposite spin that are lifted from occupied waves k, l to empty waves K, L = k + l - K,
    the amplitude over the volume a law sum_abs cq_abs w_a(up lift) w_b(down lift) g_s(q) of the two lifts and the transfer q = K - k. Functions w of one lift k -> K with energy D = K^2 - k^2
    (`LIFTS`: t, p, g, v, own): exp(-t D) (D / 4)^p (k^2 / 4)^g, times k_v / 2 if v >= 0, without the lifts into the hole of an open shell if own = 0. Functions g (`shapes`): exp(-LIFT_S[s] q^2),
    the last four times 3 q_z^2 / q^2 - 1.

    build(instance) -> f(params, x) -> (sign, log|psi|), x: (batch, n * dim) in bohr. Lengths below in units of rs. `reach`: where the functions of the sums end
    (by default half the shortest period, like the pair function), the same in cells of different size so that the numbers carry over."""

    import functools
    import itertools
    import math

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
    FINE = 3  # the pair function in U has this many times finer steps
    LIFTS = [(t, 0, 0, -1, own) for own in (0, 1) for t in (0.3, 0.6, 1.2, 2.4)] + [(t, 1, 0, -1, own) for own in (0, 1) for t in (0.3, 0.6, 1.2, 2.4)] + [(t, 0, 0, a, 1) for t in (0.6, 2.4) for a in (0, 1, 2)] + [(t, 0, 1, -1, 1) for t in (0.6, 2.4)]
    LIFT_B, LIFT_S, LIFT_TOP = tuple(l[0] for l in LIFTS), (0.0, 0.25, 1.0, 4.0) * 2, 8.0  # law of the lifts; the largest lift energy of one electron
    HOLE_B = 4  # open shell: from this entry of LIFT_B on, the lifts of electrons into the hole count too
    FAR, FAR_FIRST, FAR_COUNT, FAR_ROUNDS = 3.0, 3, 3, 4  # the sums over neighbours have FAR_COUNT more functions for each kind of partner, centred from FAR_FIRST * STEP on, up to the distance FAR, over all periodic copies; in the first FAR_ROUNDS rounds, zero after them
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


    def open_shell(c, m, kind='d'):
        """holes of one electron pair in the highest shell of m + 1 plane waves: rows [ju, jd, sign, number of the weight], ju and jd positions in 0, cos h, sin h. The weights change sign between
        the x and y directions; 'd': even in z, a singlet; 'f': odd in z, a triplet; 's': all equal; '1': one determinant. Then inner shells of the same symmetry, each with a weight of its own"""
        h = filled(c, m + 1)
        f = np.round(h * c.box / (2 * np.pi)).astype(int)
        H, k2, rows, shells = len(h), np.round((h**2).sum(1), 6), [], np.unique(np.round((h**2).sum(1), 6))[::-1]
        count = -1
        for s in shells:
            new = []
            for i in np.nonzero(k2 == s)[0]:
                a = np.sign(abs(f[i, 0]) - abs(f[i, 1])) if kind in 'df' else 1
                if kind == 'f':
                    a = a * np.sign(f[i, 2])
                if a:
                    new += [[1 + i, 1 + i, a, count], [1 + H + i, 1 + H + i, a, count]] if kind != 'f' else [[1 + i, 1 + H + i, a, count], [1 + H + i, 1 + i, -a, count]]
            if new:
                rows += new
                count += 1
        return np.array(rows, float), count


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


    def shapes(Q):
        q2 = (Q**2).sum(1); f = np.exp(-np.outer(LIFT_S, q2)); f[4:] *= 3 * Q[:, 2]**2 / q2 - 1; return f


    @functools.lru_cache
    def lift_table(lattice, nup, ndn, hole=0):
        """All lifts of one electron from an occupied wave k (0, +h, -h in the order of `filled`) to an empty wave K by an energy K^2 - k^2 up to LIFT_TOP, for each spin: h, K (one of each pair
        K, -K), then for each lift the positions a of K and i of k, the position q of K - k or k - K among the transfers Q (one of each pair too), s = +1 or -1, d the energy; and Q"""
        c, out, Q = Cell(lattice, nup + ndn), [], []
        index = lambda k: np.round(k * c.box / (2 * np.pi)).astype(int)
        for m in (nup, ndn):
            h = filled(c, m + hole)
            k, top = np.concatenate([np.zeros((1, c.dim)), h, -h]), (h**2).sum(1).max(initial=0)
            shell = h[(h**2).sum(1) > top - 1e-6] if hole else h[:0]  # open shell: an electron can also be lifted into the hole
            taken, hollow = {tuple(g) for g in index(h).tolist()}, {tuple(g) for g in index(shell).tolist()}
            K = c.k[c.k2 <= top + LIFT_TOP]
            K = K[[tuple(g) not in taken or tuple(g) in hollow for g in index(K).tolist()]]
            d = (K**2).sum(1)[:, None] - (k**2).sum(1)
            a, i = np.nonzero((d <= LIFT_TOP) & (abs(K[:, None] - k).sum(-1) > 1e-6))
            q = index(K[a] - k[i])
            s = np.array([1 if tuple(g) > (0,) * c.dim else -1 for g in q.tolist()])
            own = np.array([tuple(g) in hollow for g in index(K).tolist()])[a]
            D_, e_, kk = d[a, i], (k**2).sum(1)[i], k[i] * s[:, None]; w = np.stack([np.exp(-t * D_) * (D_ / 4)**p * (e_ / 4)**g * (kk[:, v] / 2 if v >= 0 else 1.0) * np.where(own, o, 1.0) for t, p, g, v, o in LIFTS], 1)
            out.append(dict(h=h, K=K, a=a, i=i, s=s, d=d[a, i], w=w))
            Q.append(q * s[:, None])
        q, j = np.unique(np.concatenate(Q), axis=0, return_inverse=True)
        for t, i in zip(out, np.split(j.ravel(), [len(Q[0])])):
            t['q'] = i
        return out, q * 2 * np.pi / c.box


    def copies(c):
        """shifts by a period that can bring a partner within FAR when its nearest copy is taken off"""
        t = np.stack(np.meshgrid(*[np.arange(-1, 2) if b / 2 < FAR else np.zeros(1) for b in c.box], indexing='ij'), -1).reshape(-1, c.dim) * c.box
        assert len(c.points) == 1 and FAR <= c.box.min()
        return t


    def keep(*f):
        """the arrays f, unchanged. The product with the unit matrix makes the XLA compiler store them; without it, it computes them again for every use"""
        return tuple(jnp.tensordot(np.eye(len(f)), jnp.stack(f), 1))


    def cossin(x):
        """cos and sin by their power series at half the angle; the XLA compiler has no vector version of its own"""
        h = np.pi * (x / (2 * np.pi) - jnp.round(x / (2 * np.pi)))
        y = h * h
        c, s = 0.0, 0.0
        for k in range(11, -1, -1):
            c = c * y + (-1) ** k / math.factorial(2 * k)
            s = s * y + (-1) ** k / math.factorial(2 * k + 1)
        s = s * h
        return keep(1 - 2 * s * s, 2 * s * c)


    def bump(t):
        """cubic B-spline of unit spacing"""
        t = jnp.abs(t)
        return jnp.where(t < 1, 2 / 3 - t**2 + t**3 / 2, jnp.where(t < 2, (2 - t) ** 3 / 6, 0.0))


    def radial(r, rc, count, first=0, step=STEP):
        """`count` smooth functions of the distance, centred at first * step and on, even at r = 0, zero from rc on; last axis"""
        t = r[..., None] / step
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
            C, S = cossin(z @ G.T)
            C, S = up * C, up * S
            A, B, count = C.mean(0), S.mean(0), star.sum(0)
            Q = ((A**2 + B**2) @ star / count)[:, None] ** jnp.arange(4)
            U = n * (p['f'][s] * Q[:, 1:]).sum()
            if s == len(p['m']):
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

        def lifted(y, h, K):  # the determinant with the occupied wave k (columns: 0, +h, -h) replaced by the empty wave K (rows), over the determinant
            ph = y @ h.T
            inv = jnp.linalg.inv(jnp.concatenate([jnp.ones((len(y), 1)), jnp.cos(ph), jnp.sin(ph)], 1))
            a, b = jnp.split(inv[1:] / 2, 2)
            return jnp.exp(1j * (K @ y.T)) @ jnp.concatenate([inv[:1] + 0j, a - 1j * b, a + 1j * b]).T

        def lifts(p, z):  # exp(-b D) is a product over the two electrons, so the sum over the pairs is, for each transfer, a product of one sum of each spin
            t, Q = lift_table(instance['lattice'], nup, n - nup)
            sums = []
            for w, y in zip(t, (z[:nup], z[nup:])):
                r = lifted(y, w['h'], w['K'])[w['a'], w['i']]
                r = jnp.real(r) + 1j * w['s'] * jnp.imag(r)  # the inverted lift is the complex conjugate
                sums.append([jax.ops.segment_sum(b * r, w['q'], len(Q)) for b in w['w'].T])
            F = p['cq'] @ shapes(Q) * 2 * len(c.points) / c.box.prod()
            return sum(jnp.sum(f * jnp.real(a * jnp.conj(b))) for f, a, b in zip(F, *sums))

        def holed(p, z):
            """Open shell: each spin has one plane wave more than electrons. The state is a sum over the wave j that stays empty, sum_z w_z det_up(without ju_z) det_down(without jd_z) (`hole`: rows
            ju, jd, sign, number of its weight in `hw` or -1 for weight 1), and the lifts act on every member of the sum. c: the minors of the waves of one spin, over a common factor.
            The amplitude of a pair of lifts is a table for each transfer (`blocks`), so only products of small matrices are left"""
            t, Q = lift_table(instance['lattice'], nup, n - nup, 1)
            lift = 'cq' in p and p['cq'].size > 0
            w = p['hole'][:, 2] * jnp.append(p['hw'], 1.0)[p['hole'][:, 3].astype(int)]
            sign, val, C, Y = 1.0, 0.0, [], []
            for i, (T, y) in enumerate(zip(t, (z[:nup], z[nup:]))):
                m, H = len(y), len(T['h'])
                co, si = cossin(y @ T['K'].T)  # the waves of the open shell are among K
                ph = y @ T['h'].T
                hc, hs = cossin(ph)
                A = jnp.concatenate([jnp.ones((m, 1)), hc, hs], 1)
                A0 = jax.lax.stop_gradient(A)
                v = jnp.cos(1.7 * jnp.arange(m + 1) + 0.4)
                v = jnp.linalg.inv(jnp.concatenate([A0, v[None]]))[:, m]
                v = jax.lax.stop_gradient(v / jnp.linalg.norm(v))  # the direction the electrons leave free: any constant row gives the same state, this one the smallest numbers
                B = jnp.concatenate([A, v[None]])
                sg, la = jnp.linalg.slogdet(B)
                inv = jnp.linalg.inv(B)
                sign, val = sign * sg, val + la
                j = hole_rows[:, i]
                C.append(inv[j, m])
                if lift:
                    R, I = (inv[:, :m] @ f for f in (co, si))  # (row, K): the wave cos, sin K in terms of the waves of the determinant
                    # exp(-i k y) row of the inverse for wave 0, h, -h: (inv_c - i inv_s) / 2 and its complex conjugate
                    c0 = np.concatenate([[1.0], np.full(2 * H, 0.5)])[:, None]
                    g = np.concatenate([[0.0], np.ones(H), -np.ones(H)])[:, None]
                    rc = np.concatenate([[0], 1 + np.arange(H), 1 + np.arange(H)]); rs_ = np.concatenate([[0], 1 + H + np.arange(H), 1 + H + np.arange(H)])
                    Fr, Fi = c0 * R[rc] + c0 * g * I[rs_], c0 * I[rc] - c0 * g * R[rs_]
                    er, ei = c0[:, 0] * inv[rc, m], -(c0 * g)[:, 0] * inv[rs_, m]
                    a_, i_ = T['a'], T['i']
                    cj, Rj, Ij = inv[j, m], R[j].T[a_], I[j].T[a_]
                    xr = cj * Fr[i_, a_][:, None] - er[i_][:, None] * Rj + ei[i_][:, None] * Ij
                    xi = cj * Fi[i_, a_][:, None] - er[i_][:, None] * Ij - ei[i_][:, None] * Rj
                    xi = xi * T['s'][:, None]
                    pad = jnp.concatenate([jnp.stack([xr, xi]), jnp.zeros((2, 1, xr.shape[1]))], 1)
                    Y.append(pad[:, blocks[i]])  # (re/im, transfer, lift of this transfer, member)
            q = (w * C[0] * C[1]).sum()
            if lift:
                M = pair_table(p)
                q = q + (jnp.matmul(M[None], Y[1] * w) * Y[0]).sum()
            return sign * jnp.sign(q), val + jnp.log(jnp.abs(q))

        hole_rows = np.array([[6,6],[15,15],[7,7],[16,16],[8,8],[17,17],[9,9],[18,18],[1,1],[10,10],[2,2],[11,11]])
        _t, _Q = lift_table(instance['lattice'], nup, n - nup, 1)
        blocks = []
        for T in _t:
            r = [np.nonzero(T['q'] == q)[0] for q in range(len(_Q))]
            r_ = np.full((len(_Q), max(map(len, r))), len(T['q']))
            for q, v in enumerate(r):
                r_[q, : len(v)] = v
            blocks.append(r_)
        _w = [np.concatenate([T['w'], np.zeros((1, len(LIFTS)))])[b] for T, b in zip(_t, blocks)]  # (transfer, lift, function)
        _g = shapes(_Q)
        _iu = np.triu_indices(len(LIFT_B))

        def pair_table(p):
            S = jnp.zeros((len(_Q), len(LIFT_B), len(LIFT_B))).at[:, _iu[0], _iu[1]].set((p['cq'] @ _g).T)
            S = (S + jnp.swapaxes(S, 1, 2)) * (1 - 0.5 * np.eye(len(LIFT_B))) * 2 * len(c.points) / c.box.prod()
            S = S * 1.0
            return _w[0] @ (S @ jnp.swapaxes(jnp.asarray(_w[1]), 1, 2))

        def single(p, x):
            x = x.reshape(n, c.dim) / rs
            z, U, rounds = x, 0.0, len(p['top'])
            for s in range(rounds):
                d, r2 = c.nearest(z[:, None] - z[None])
                r = jnp.sqrt(jnp.where(off, r2, 1.0))
                on = jnp.where(off & (r < c.rc), 1.0, 0.0)
                u = p[f'u{s}']
                U = U + ((on[..., None] * split(radial(r, c.rc, u.shape[1], 0, STEP / FINE), len(u))) @ u.ravel()).sum() / 2
                if s == 0:
                    U = U + (on * contact(r, c.rc, rs, c.dim, jnp.asarray(same))).sum() / 2
                Uo, move = order(p, s, z) if 'f' in p and p['f'].size else (0.0, 0.0)
                U = U + Uo
                if s == 0:  # density waves in U and in the first move
                    shell = np.searchsorted(c.shells, c.k2)
                    k, shell = c.k[shell < len(p['c'])], shell[shell < len(p['c'])]
                    co, si = cossin(z @ k.T)
                    C, S = co.sum(0), si.sum(0)
                    U = U + (p['c'][shell] * (C**2 + S**2)).sum() / n
                    move = move + ((si * C - co * S) * p['b'][shell]) @ k / n
                G, L, ch = p[f'e{s}'].size, p[f'B{s}'].shape[0], len(u)
                if G:
                    T = copies(c) if s < FAR_ROUNDS else np.zeros((1, c.dim))
                    T = T[(T >= 0).all(1)]  # of the two shifts along an axis only the one against the separation leads within FAR
                    who = np.repeat(np.arange(n), len(T))  # the partners, once for every copy
                    way = (d[:, :, None] - T * jnp.where(d < 0, -1.0, 1.0)[:, :, None]).reshape(n, -1, c.dim)
                    there = off[:, who]
                    r = jnp.sqrt(jnp.where(there, (way**2).sum(-1), 1.0))
                    g = radial(r, p.get('reach', c.rc), G // ch - FAR_COUNT, p['first']) * (there & (r < p.get('reach', c.rc)))[..., None]
                    g = jnp.concatenate([g, radial(r, FAR, FAR_COUNT, FAR_FIRST) * (there & (r < FAR) & (s < FAR_ROUNDS))[..., None]], -1)
                    kin = same[:, who][..., None]
                    split_ = lambda a: a if ch == 1 else jnp.concatenate([a * kin, a * ~kin], -1)
                    gt = split_(g[..., : L // ch])
                    g = split_(g)
                    h = g.sum(1) - p[f'h{s}']
                    v = jnp.einsum('ijl,ija->ila', g, way)
                    Q = jnp.einsum('ijl,ija,ijb->ilab', gt, way, way)
                    i, j = np.triu_indices(G)
                    w = (h[:, i] * h[:, j]) @ p[f'H{s}'] + (v[:, i] * v[:, j]).sum(-1) @ p[f'V{s}']
                    i, j = np.triu_indices(L)
                    w = w + (Q[:, i] * Q[:, j]).sum((-1, -2)) @ p[f'W{s}']
                    xi = jnp.einsum('il,ila->ia', p[f'e{s}'] + h @ p[f'E{s}'].T, v) + jnp.einsum('lm,ilab,imb->ia', p[f'B{s}'], Q, v)
                    far = jnp.einsum('ijl,jl->ij', g, (h @ p[f'C{s}'].T)[who]) + jnp.einsum('ijl,jla,ija->ij', g, jnp.einsum('lm,jma->jla', p[f'L{s}'], v)[who], way)
                    xi = xi + jnp.einsum('ij,ija->ia', far, way) + jnp.einsum('ijl,jla->ia', g, jnp.einsum('lm,jma->jla', p[f'A{s}'], v)[who])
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
            if 'pull' in p:  # waves of the lattice (its first star) far weaker than in a crystal pull the electrons, so that random starts freeze soon
                a = x @ p['order'][:, :-1].T
                m = jnp.where(jnp.arange(n)[:, None] < nup, 1.0, p['order'][:, -1])
                q = ((m * jnp.cos(a)).sum(0) ** 2 + (m * jnp.sin(a)).sum(0) ** 2) / n**2
                U = U - p['pull'][0] * n * (jnp.clip(1 - q / p['pull'][1], 0, None) ** 3 * (p['star'] == 0)).sum() / (p['star'] == 0).sum()
            sign, val = 1.0, U
            if 'hole' in p and p['hole'].size:
                sign, val = holed(p, z)
                return sign, val + U
            for i, (lo, hi) in enumerate([(0, nup), (nup, n)][: 1 + (nup < n)]):
                w = p['wave'][i][: hi - lo]  # (orbital, wave, [q, phase, weight, energy above the orbital's lowest wave])
                mix = jnp.exp(-w[..., -1:] / jnp.array([6.0, 3.0, 1.5, 0.75])) @ jnp.append(p['t'], 1 - p['t'].sum())  # shares of the waves, 1 for the lowest
                sg, la = jnp.linalg.slogdet((jnp.cos(z[lo:hi] @ jnp.moveaxis(w[..., : c.dim], -1, -2) + w[..., c.dim][:, None]) * (w[..., c.dim + 1] * mix)[:, None]).sum(-1))
                sign, val = sign * sg, val + la
            if 'cq' in p and p['cq'].size:
                q = 1 + lifts(p, z)
                sign, val = sign * jnp.sign(q), val + jnp.log(jnp.abs(q))
            return sign, val

        def f(params, x):
            one = lambda y: single(params, y)
            return jax.lax.map(one, x) if isinstance(x.shape[0], int) and x.shape[0] > 1 and jax.default_backend() == 'cpu' else jax.vmap(one)(x)

        return lambda params, x: f({k: jnp.asarray(v) for k, v in params.items()}, jnp.asarray(x))

    return build


# ============================== part e ==============================
def _part_e():
    """Electron gas in two or three dimensions, crystal or liquid, any periodic cell of the list: a pair function and determinants on coordinates that move in rounds.
    Prepared by an AI system (Claude) for jjoshua2, not checked by a person.

        psi(x) = exp(U) det[ phi_j(X_i) ]   (one determinant for each spin)

    x -> X in S rounds. In round s every electron i sums over the others, with short-ranged radial functions g_l of the present distances r and separations d,
        scalars h_l = sum_j g_l(r),   vectors v_l = sum_j g_l(r) d,   tensors Q_l = sum_j g_l(r) d d,
    adds to U a pair function of the present distances and w_i = h.H.h + v.V.v + Q.W.Q, and moves by
        xi_i = sum_l (e_l + sum_m E_lm h_m) v_l + sum_lm B_lm Q_l v_m + sum_j sum_lm g_l(r_ij) (C_lm h_m(j) d_ij + A_lm v_m(j) + L_lm (v_m(j).d_ij) d_ij),
    the last sum with what the partner j sees of its own neighbours.
    w_i and xi_i are kept finite, so no arrangement of the electrons can run away. Round 0 also has the contact term and the longest density waves.

    Orbitals phi_j are sums of waves cos(q y + phase). Crystal: one orbital for each class of waves that differ by reciprocal vectors of the lattice, so the lowest ones fill its first
    Brillouin zone; the higher waves of a class have a share that depends on their energy alone (`t`). The lattice moves with the electrons, its place is read off the phases of its own density
    waves, so the total momentum is zero. Liquid: single waves, which also take the electrons of a crystal that are more than its sites.
    Order: Q, the strength of the density waves of the lattice (`order`: their wave vectors and signs for down spins) over the whole cell, is known to the state. A polynomial of Q is part of U at
    the coordinates of every round (`f`), and every round moves the electrons along these waves by a polynomial of Q (`m`). U can also have a pull (`pull`) for
    waves that are far weaker than in a crystal, which crystals hardly feel; with it random starts freeze soon.

    Lifts (`cq`, liquids with both spins): psi is multiplied by 1 + sum over pairs of electrons of opposite spin that are lifted from occupied waves k, l to empty waves K, L = k + l - K,
    only one hole of the open shell stays empty (`holed`), the amplitude a law of the lift energy D = K^2 + L^2 - k^2 - l^2 and the transfer q = K - k: sum_bs cq_bs exp(-LIFT_B[b] D - LIFT_S[s] q^2) over the volume.

    build(instance) -> f(params, x) -> (sign, log|psi|), x: (batch, n * dim) in bohr. Lengths below in units of rs. `reach`: where the functions of the sums end
    (by default half the shortest period, like the pair function), the same in cells of different size so that the numbers carry over."""

    import functools
    import itertools
    import math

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
    LIFTS = [(t, 0, 0, -1, 1) for t in (0.1, 0.3, 0.6, 1.2)]
    LIFT_B, LIFT_S, LIFT_TOP = (0.1, 0.3, 0.6, 1.2), (0.0, 0.1, 0.25, 1.0, 4.0), 13.0  # law of the lifts; the largest lift energy of one electron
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


    def shapes(Q):
        return np.exp(-np.outer(LIFT_S, (Q**2).sum(1)))


    @functools.lru_cache
    def lift_table(lattice, nup, ndn, hole=0):
        """All lifts of one electron from an occupied wave k (0, +h, -h in the order of `filled`) to an empty wave K by an energy K^2 - k^2 up to LIFT_TOP, for each spin: h, K (one of each pair
        K, -K), then for each lift the positions a of K and i of k, the position q of K - k or k - K among the transfers Q (one of each pair too), s = +1 or -1, d the energy; and Q"""
        c, out, Q = Cell(lattice, nup + ndn), [], []
        index = lambda k: np.round(k * c.box / (2 * np.pi)).astype(int)
        for m in (nup, ndn):
            h = filled(c, m + hole)
            k, top = np.concatenate([np.zeros((1, c.dim)), h, -h]), (h**2).sum(1).max(initial=0)
            shell = h[(h**2).sum(1) > top - 1e-6] if hole else h[:0]  # open shell: an electron can also be lifted into the hole
            taken, hollow = {tuple(g) for g in index(h).tolist()}, {tuple(g) for g in index(shell).tolist()}
            K = c.k[c.k2 <= top + LIFT_TOP]
            K = K[[tuple(g) not in taken or tuple(g) in hollow for g in index(K).tolist()]]
            d = (K**2).sum(1)[:, None] - (k**2).sum(1)
            a, i = np.nonzero((d <= LIFT_TOP) & (abs(K[:, None] - k).sum(-1) > 1e-6))
            q = index(K[a] - k[i])
            s = np.array([1 if tuple(g) > (0,) * c.dim else -1 for g in q.tolist()])
            own = np.array([tuple(g) in hollow for g in index(K).tolist()])[a]
            D_, e_, kk = d[a, i], (k**2).sum(1)[i], k[i] * s[:, None]; w = np.stack([np.exp(-t * D_) * (D_ / 4)**p * (e_ / 4)**g * (kk[:, v] / 2 if v >= 0 else 1.0) * np.where(own, o, 1.0) for t, p, g, v, o in LIFTS], 1)
            out.append(dict(h=h, K=K, a=a, i=i, s=s, d=d[a, i], w=w))
            Q.append(q * s[:, None])
        q, j = np.unique(np.concatenate(Q), axis=0, return_inverse=True)
        for t, i in zip(out, np.split(j.ravel(), [len(Q[0])])):
            t['q'] = i
        return out, q * 2 * np.pi / c.box


    def keep(*f):
        """the arrays f, unchanged. The product with the unit matrix makes the XLA compiler store them; without it, it computes them again for every use"""
        return tuple(jnp.tensordot(np.eye(len(f)), jnp.stack(f), 1))


    def cossin(x):
        """cos and sin by their power series at half the angle; the XLA compiler has no vector version of its own"""
        h = np.pi * (x / (2 * np.pi) - jnp.round(x / (2 * np.pi)))
        y = h * h
        c, s = 0.0, 0.0
        for k in range(11, -1, -1):
            c = c * y + (-1) ** k / math.factorial(2 * k)
            s = s * y + (-1) ** k / math.factorial(2 * k + 1)
        s = s * h
        return keep(1 - 2 * s * s, 2 * s * c)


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
            if s == len(p['m']):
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

        def holed(p, z):
            """Open shell: each spin has one plane wave more than electrons. The state is a sum over the wave j that stays empty, sum_z w_z det_up(without ju_z) det_down(without jd_z) (`hole`: rows
            ju, jd, sign, number of its weight in `hw` or -1 for weight 1), and the lifts act on every member of the sum. c: the minors of the waves of one spin, over a common factor.
            The amplitude of a pair of lifts is a table for each transfer (`blocks`), so only products of small matrices are left"""
            t, Q = lift_table(instance['lattice'], nup, n - nup, 1)
            lift = 'cq' in p and p['cq'].size > 0
            w = np.array([1.0, 1.0, -1.0, -1.0, 1.0, 1.0, -1.0, -1.0])
            sign, val, C, Y = 1.0, 0.0, [], []
            for i, (T, y) in enumerate(zip(t, (z[:nup], z[nup:]))):
                m, H = len(y), len(T['h'])
                co, si = cossin(y @ T['K'].T)  # the waves of the open shell are among K
                ph = y @ T['h'].T
                hc, hs = cossin(ph)
                A = jnp.concatenate([jnp.ones((m, 1)), hc, hs], 1)
                A0 = jax.lax.stop_gradient(A)
                v = jnp.cos(1.7 * jnp.arange(m + 1) + 0.4)
                v = jnp.linalg.inv(jnp.concatenate([A0, v[None]]))[:, m]
                v = jax.lax.stop_gradient(v / jnp.linalg.norm(v))  # the direction the electrons leave free: any constant row gives the same state, this one the smallest numbers
                B = jnp.concatenate([A, v[None]])
                sg, la = jnp.linalg.slogdet(B)
                inv = jnp.linalg.inv(B)
                sign, val = sign * sg, val + la
                j = hole_rows[:, i]
                C.append(inv[j, m])
                if lift:
                    R, I = (inv[:, :m] @ f for f in (co, si))  # (row, K): the wave cos, sin K in terms of the waves of the determinant
                    # exp(-i k y) row of the inverse for wave 0, h, -h: (inv_c - i inv_s) / 2 and its complex conjugate
                    c0 = np.concatenate([[1.0], np.full(2 * H, 0.5)])[:, None]
                    g = np.concatenate([[0.0], np.ones(H), -np.ones(H)])[:, None]
                    rc = np.concatenate([[0], 1 + np.arange(H), 1 + np.arange(H)]); rs_ = np.concatenate([[0], 1 + H + np.arange(H), 1 + H + np.arange(H)])
                    Fr, Fi = c0 * R[rc] + c0 * g * I[rs_], c0 * I[rc] - c0 * g * R[rs_]
                    er, ei = c0[:, 0] * inv[rc, m], -(c0 * g)[:, 0] * inv[rs_, m]
                    a_, i_ = T['a'], T['i']
                    cj, Rj, Ij = inv[j, m], R[j].T[a_], I[j].T[a_]
                    xr = cj * Fr[i_, a_][:, None] - er[i_][:, None] * Rj + ei[i_][:, None] * Ij
                    xi = cj * Fi[i_, a_][:, None] - er[i_][:, None] * Ij - ei[i_][:, None] * Rj
                    xi = xi * T['s'][:, None]
                    pad = jnp.concatenate([jnp.stack([xr, xi]), jnp.zeros((2, 1, xr.shape[1]))], 1)
                    Y.append(pad[:, blocks[i]])  # (re/im, transfer, lift of this transfer, member)
            q = (w * C[0] * C[1]).sum()
            if lift:
                M = pair_table(p)
                q = q + (jnp.matmul(M[None], Y[1] * w) * Y[0]).sum()
            return sign * jnp.sign(q), val + jnp.log(jnp.abs(q))

        hole_rows = np.array([[6,6],[15,15],[7,7],[16,16],[8,8],[17,17],[9,9],[18,18]])
        _t, _Q = lift_table(instance['lattice'], nup, n - nup, 1)
        blocks = []
        for T in _t:
            r = [np.nonzero(T['q'] == q)[0] for q in range(len(_Q))]
            r_ = np.full((len(_Q), max(map(len, r))), len(T['q']))
            for q, v in enumerate(r):
                r_[q, : len(v)] = v
            blocks.append(r_)
        _w = [np.concatenate([T['w'], np.zeros((1, len(LIFTS)))])[b] for T, b in zip(_t, blocks)]  # (transfer, lift, function)
        _g = shapes(_Q)
        _iu = np.triu_indices(len(LIFT_B))

        def pair_table(p):
            S = (p['cq'] @ _g).T[:, :, None] * np.eye(len(LIFT_B)) * 2 * len(c.points) / c.box.prod()
            return _w[0] @ (S @ jnp.swapaxes(jnp.asarray(_w[1]), 1, 2))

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
                    U = U + (on * contact(r, c.rc, rs, c.dim, jnp.asarray(same))).sum() / 2
                Uo, move = order(p, s, z) if 'f' in p and p['f'].size else (0.0, 0.0)
                U = U + Uo
                for spin, half in ((jnp.ones(n), 0), (jnp.where(jnp.arange(n) < nup, 1.0, -1.0), p['c'].shape[1] // 2)):  # waves of the density, then of the spin density, in U and in the first move
                    shell = np.searchsorted(c.shells, c.k2)
                    k, shell = c.k[shell < p['c'].shape[1] // 2], shell[shell < p['c'].shape[1] // 2] + half
                    co, si = cossin(z @ k.T)
                    co, si = spin[:, None] * co, spin[:, None] * si
                    C, S = co.sum(0), si.sum(0)
                    U = U + (p['c'][s, shell] * (C**2 + S**2)).sum() / n
                    move = move + ((si * C - co * S) * p['b'][s, shell]) @ k / n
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
                    xi = jnp.einsum('il,ila->ia', p[f'e{s}'] + h @ p[f'E{s}'].T, v) + jnp.einsum('lm,ilab,imb->ia', p[f'B{s}'], Q, v)
                    far = jnp.einsum('ijl,jl->ij', g, h @ p[f'C{s}'].T) + jnp.einsum('ijl,jla,ija->ij', g, jnp.einsum('lm,jma->jla', p[f'L{s}'], v), d)
                    xi = xi + jnp.einsum('ij,ija->ia', far, d) + jnp.einsum('ijl,jla->ia', g, jnp.einsum('lm,jma->jla', p[f'A{s}'], v))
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
            if 'pull' in p:  # waves of the lattice (its first star) far weaker than in a crystal pull the electrons, so that random starts freeze soon
                a = x @ p['order'][:, :-1].T
                m = jnp.where(jnp.arange(n)[:, None] < nup, 1.0, p['order'][:, -1])
                q = ((m * jnp.cos(a)).sum(0) ** 2 + (m * jnp.sin(a)).sum(0) ** 2) / n**2
                U = U - p['pull'][0] * n * (jnp.clip(1 - q / p['pull'][1], 0, None) ** 3 * (p['star'] == 0)).sum() / (p['star'] == 0).sum()
            sign, val = holed(p, z)
            return sign, val + U

        def f(params, x):
            one = lambda y: single(params, y)
            return jax.lax.map(one, x) if isinstance(x.shape[0], int) and x.shape[0] > 1 and jax.default_backend() == 'cpu' else jax.vmap(one)(x)

        return lambda params, x: f({k: jnp.asarray(v) for k, v in params.items()}, jnp.asarray(x))

    return build


# ============================== part c ==============================
def _part_c():
    # 3D electron gas, 18 + 18 electrons in the rect-3x3x2 box at Gamma: open-shell reference, backflow, correlated pair motion, lifts of pairs.
    # Prepared by an AI system (Claude).  Apache-2.0.
    #
    # Contract (QMBL verifier, --state jax:state.py:build): build(instance) returns apply_fn(params, x), x float64 of shape (batch, 108) in bohr,
    # the 18 spin-up electrons first; it returns (sign, log|psi|), both of shape (batch,).
    #
    # 18 electrons of one spin fill the 11 lowest plane waves and 7 of the next 8, so every spin has a hole in an open shell.  With A the matrix of the 19 waves at
    # the 18 electrons, n_k (the determinant without wave k, with its sign) is the null vector of A.  The reference is sum_kk' C_kk' n_k(up) n_k'(down): 8 terms
    # with holes h and -h and signs that turn with the shell.  On top of it (lengths in rs, r_ij = r_i - r_j, G: reciprocal vectors, g = G/|G|, N = 36):
    #   psi = exp(U) Q
    #   U   = contact terms (slopes 1/2 and 1/4 per bohr) + sum_pairs sum_G u cos G.r_ij / N + sum_i [V_i v V_i + A_i a A_i],  V_i^f = sum_j sum_G g sin G.r_ij / N, A with cos
    #         and the same with W^f = sum_j sum_G g g cos G.r_ij / N
    #   wave k of electron i: exp(i k.X_i - k.Z_i.k),  X_i = r_i + sum_j sum_G y g sin G.r_ij / N + sum_ff' (ba_ff' A^f + bw_ff' W^f) V^f' (backflow),  Z_i = sum_j sum_G s g g cos G.r_ij / N
    #   Q   = the reference after 1 + sum_pairs tau_ab(r_ij) d_a^i d_b^j + sum l_c / N (k -> K)_up (l -> L)_down,  tau = sum_G t g g cos G.r_ij / N,  K + L = k + l
    # and with P_i^t = sum_j r_ij f(r_ij), f = r exp(-r / .45) (1 - (r / radius)^2)^3, over like (t = 0) and unlike partners:  X_i += sum_t kb_t P_i^t,  U += sum_i P_i kv P_i
    # u, y, s, t: one number per star of G for like and for unlike spins; l: one per class of lifts related by symmetry.
    import functools
    import itertools
    import math

    import jax
    import jax.numpy as jnp
    import numpy as np

    n, N, E, no, nh, F = 18, 36, 108, 19, 9, .4
    KIN = lambda v: v[0]**2 + v[1]**2 + 2.25 * v[2]**2
    UP = lambda v: tuple(v) > (0, 0, 0)
    NEG = lambda v: tuple(-a for a in v)
    SYM = np.array([[0, 0, 0, 1, 1, 2], [0, 1, 2, 1, 2, 2]])
    AT6 = np.array([[0, 1, 2], [1, 3, 4], [2, 4, 5]])


    @functools.lru_cache
    def half(top):
        """one of each pair +-G up to |G|^2 = top (in units of (2 pi / Lx)^2), sorted into stars; the star of each"""
        m = int(top**.5) + 1; w = [v for v in itertools.product(range(-m, m + 1), repeat=3) if UP(v) and KIN(v) <= top + 1e-9]
        key = lambda v: (KIN(v), (abs(v[2]), max(abs(v[0]), abs(v[1])), min(abs(v[0]), abs(v[1])))); w.sort(key=lambda v: (key(v), v)); names = sorted({key(v) for v in w})
        at = {k: i for i, k in enumerate(names)}; return np.array(w, float), np.array([at[key(v)] for v in w])


    @functools.lru_cache
    def lifts(top):
        """lifts (k, l) -> (K, L) of an up and a down electron by at most top: waves used (5 closed, 4 open, then empty), legs (K, k), pairs of legs (up, down, conjugate, class), classes"""
        w = sorted(itertools.product(range(-6, 7), range(-6, 7), range(-5, 6)), key=lambda v: (KIN(v), v)); occ = w[:no]; closed = set(w[:11]); inside = set(occ); is_open = lambda v: v in inside and v not in closed
        aim = [v for v in w if v not in closed and KIN(v) <= 3.25 + top + 1e-9]; aims = set(aim); found = []; count = {}
        turns = [(p, e) for e in itertools.product((1, -1), repeat=3) for p in ((0, 1, 2), (1, 0, 2))]; turn = lambda v, t: tuple(t[1][c] * v[t[0][c]] for c in range(3))
        for k in occ:
            for l in occ:
                for K in aim:
                    L = tuple(a + b - c for a, b, c in zip(k, l, K))
                    if K == k or L == l or L not in aims or KIN(K) + KIN(L) - KIN(k) - KIN(l) > top + 1e-9 or all(map(is_open, (k, l, K, L))): continue
                    key = min(min(turn(a, t) + turn(b, t) + turn(c, t) + turn(d, t) for a, b, c, d in ((k, l, K, L), (l, k, L, K))) for t in turns); found.append((k, l, K, L, key)); count[key] = 1
        names = sorted(count, key=lambda c: (KIN(c[6:9]) + KIN(c[9:]) - KIN(c[:3]) - KIN(c[3:6]), c)); at = {c: i for i, c in enumerate(names)}; waves = [v for v in occ if UP(v)]; legs = {}; out = []
        for f in found:
            for v in f[2:4]:
                if (v if UP(v) else NEG(v)) not in waves: waves.append(v if UP(v) else NEG(v))
        leg = lambda K, k: legs.setdefault((waves.index(K), occ.index(k)), len(legs))
        for k, l, K, L, key in found:
            if UP(K): out.append((leg(K, k), leg(L, l) if UP(L) else leg(NEG(L), NEG(l)), 1. if UP(L) else -1., at[key]))
        return np.array(waves, float), occ, np.array(list(legs)), np.array(out), names


    def names(top): return lifts(top)[4]


    @functools.lru_cache
    def groups(count):
        """the first `count` classes of lifts sorted by transfer K - k: waves used; for each spin its legs (wave, two rows of the inverse and their factors); and for each transfer the legs of both spins, the class of every pair (count: none), and the sign of its imaginary part"""
        waves, occ, legs, table, classes = lifts(8.); table = table[table[:, 3] < count]; w = waves.astype(int); used = sorted(set(range(nh)) | {int(legs[int(i), 0]) for f in table for i in f[:2]}); sides = []; pairs = {}
        def transfer(i): f = tuple(w[legs[i, 0]] - np.array(occ[legs[i, 1]])); return max(f, NEG(f))
        order = []
        for a in (0, 1):
            o = sorted({int(f[a]) for f in table}, key=lambda i: (transfer(i), i)); order.append(o); K = np.array([used.index(legs[i, 0]) for i in o]); kk = [occ[legs[i, 1]] for i in o]; zero = np.array([not any(x) for x in kk]); sign = np.array([0. if not any(x) else 1. if UP(x) else -1. for x in kk])
            at = np.array([0 if not any(x) else [tuple(z) for z in w[:nh]].index(x if UP(x) else NEG(x)) for x in kk]); sides.append((K, np.where(zero, 0, 1 + at), 10 + at, np.where(zero, 1., .5), .5 * sign))
        blocks = []
        for f in sorted({transfer(i) for i in order[0]}):
            i, j = ([k for k, l in enumerate(o) if transfer(l) == f] for o in order); at = np.full((len(i), len(j)), count); sg = np.zeros(at.shape)
            for a, b, conj, c in table:
                if transfer(int(a)) == f: x, z = order[0].index(int(a)) - i[0], order[1].index(int(b)) - j[0]; at[x, z] = int(c); sg[x, z] = -conj
            blocks.append((slice(i[0], i[-1] + 1), slice(j[0], j[-1] + 1), at, sg))
        return waves[used], sides, blocks


    def keep(*f):
        """the arrays f, unchanged.  The product with the unit matrix makes the XLA compiler store them; without it, it computes them again for every use"""
        return tuple(jnp.tensordot(np.eye(len(f)), jnp.stack(f), 1))


    def cossin(x):
        """cos and sin by their power series at half the angle; the XLA compiler has no vector version of its own"""
        h = np.pi * (x / (2 * np.pi) - jnp.round(x / (2 * np.pi))); y = h * h; c, s = 0., 0.
        for k in range(11, -1, -1): c = c * y + (-1)**k / math.factorial(2 * k); s = s * y + (-1)**k / math.factorial(2 * k + 1)
        s = s * h; return 1 - 2 * s * s, 2 * s * c


    # triples (value, slopes along the coordinates on the last axis, Laplacian); (value, None, None) where only the value is asked for
    def each(x, f): return tuple(None if y is None else f(y) for y in x)                 # f: linear, acts on the leading axes
    def add(*x): return tuple(None if y[0] is None else sum(y[1:], y[0]) for y in zip(*x))


    def times(x, y):
        """product of the elements"""
        if x[1] is None: return x[0] * y[0], None, None
        return x[0] * y[0], x[1] * y[0][..., None] + x[0][..., None] * y[1], x[2] * y[0] + x[0] * y[2] + 2 * (x[1] * y[1]).sum(-1)


    def mul(x, y):
        """product of matrices"""
        if x[1] is None: return x[0] @ y[0], None, None
        return x[0] @ y[0], jnp.einsum("ije,jk->ike", x[1], y[0]) + jnp.tensordot(x[0], y[1], 1), x[2] @ y[0] + x[0] @ y[2] + 2 * jnp.einsum("ije,jke->ik", x[1], y[1])


    def build(instance, top=60., rule=True):                                             # rule=False: plain automatic differentiation, for tests
        p = instance["params"]
        if instance["model"] != "HEG3D" or instance["lattice"] != "rect-3x3x2" or (int(p["N_up"]), int(p["N_dn"])) != (n, n) or p.get("twist", "Gamma") != "Gamma": raise ValueError("this state is for 18 + 18 electrons in the rect-3x3x2 box at Gamma")
        rs = float(p["rs"]); edge = (4 * np.pi * N / 3 / 18)**(1 / 3); box = edge * np.array([3., 3., 2.]); radius = edge; b = 2 * np.pi / box; half_waves, stars = half(top)
        spin = np.repeat([0, 1], n); first, second = np.triu_indices(N, 1); same = spin[first] == spin[second]; twice = np.where(SYM[0] == SYM[1], 1., 2.); mine = (slice(0, n), slice(n, N)); eye = np.eye(n)
        guess = np.array([.05, .1, .1, .1, .1, .1, .3, .25, -.35, .2, .1, .1, .1, .1, .1, -.3, .35, .25, .28]); shell = np.array([6, 7, 8, 9, 15, 16, 17, 18])      # the open waves among (1, cos, sin)
        kinds = np.stack([(spin[:, None] == spin) * (1. - np.eye(N)), (spin[:, None] != spin) * 1.]); apart = eye[:, None, :] - eye[None, :, :]                                        # slope of r_i - r_j along electron k

        def core(q, r, full):
            """(sign, ln|psi|) and with full also the gradient and the Laplacian of ln|psi| (r in rs), by the chain rule carried forward: a triple is (value, slopes along the 108 coordinates on the last axis, Laplacian)"""
            nB, nS, nT, n3 = q["y"].shape[1], q["s"].shape[1], q["t"].shape[1], q["v"].shape[0] // 2; m = int((stars < max(q["u"].shape[1], nB)).sum()); G, st = half_waves[:m] * b, stars[:m]; G2 = (G**2).sum(1); g = G / np.sqrt(G2)[:, None]; gg = g[:, SYM[0]] * g[:, SYM[1]]
            every = lambda f: jnp.concatenate([f, jnp.zeros((2, 1))], 1)[:, np.minimum(st, f.shape[1])]; low = lambda k: int((st < k).sum())
            u, y, s, t = (every(q[k]) for k in "uyst"); c, d = keep(*cossin(r @ G.T)); A, B = (jnp.stack([f[a].sum(0) for a in mine]) for f in (c, d))
            co = jnp.stack([c * (A[spin] - c) + d * (B[spin] - d), c * A[1 - spin] + d * B[1 - spin]]); si = jnp.stack([d * (A[spin] - c) - c * (B[spin] - d), d * A[1 - spin] - c * B[1 - spin]])      # sums over like and unlike partners
            along = lambda f, w: (f[0] * w[0] + f[1] * w[1])

            def pair(x, w, odd):
                """of all pairs i, j of two groups x = (group, group): 2/N sum_G w_G cos (odd: sin) G.(r_i - r_j), w: (waves, components)"""
                k = w.shape[0]; ci, di, cj, dj = c[mine[x[0]], :k], d[mine[x[0]], :k], c[mine[x[1]], :k], d[mine[x[1]], :k]; big = lambda f: (f[:, None] * w.T[None]).reshape(-1, k)
                f = big(di) @ cj.T - big(ci) @ dj.T if odd else big(ci) @ cj.T + big(di) @ dj.T
                return 2 / N * f.reshape(n, -1, n).transpose(0, 2, 1)

            def everyone(w, odd):
                """the same for all 36 x 36 pairs, w: (like, unlike)"""
                f, h, k = pair((0, 0), w[0], odd), pair((1, 1), w[0], odd), pair((0, 1), w[1], odd); return jnp.concatenate([jnp.concatenate([f, k], 1), jnp.concatenate([(-1. if odd else 1.) * k.transpose(1, 0, 2), h], 1)])

            def spread(f, diagonal):
                """(i, j, component, direction) -> slopes of a sum over partners: f along r_j, minus the sum of f along r_i (plus the unit matrix)"""
                f = f * (1 - np.eye(N))[:, :, None, None]; f = f - np.eye(N)[:, :, None, None] * f.sum(1)[:, None]; f = f + np.eye(N)[:, :, None, None] * np.eye(3) if diagonal else f
                return f.transpose(0, 2, 1, 3).reshape(N, f.shape[2], E)

            # ---- pair functions, three-electron terms, coordinates after backflow
            U = (co * u[:, None]).sum() / N; X = r + 2 / N * along(si, y[:, None]) @ g; Z = 2 / N * along(co, s[:, None]) @ gg
            e = r[first] - r[second]; e = e - box * jnp.round(e / box); R = jnp.sqrt((e**2).sum(1)); w = 1 - (R / radius)**2; w = jnp.where(w > 0, w, 0.); size = -rs * np.where(same, .25, .5) * F * jnp.exp(-R / F); U = U + (size * w**3).sum()
            if full:
                h1 = -6 * R / radius**2 * w**2; h2 = -6 / radius**2 * w**2 + 24 * R**2 / radius**4 * w; f1 = size * (h1 - w**3 / F) / R; f2 = size * (w**3 / F**2 - 2 * h1 / F + h2); lap = 2 * (f2 + 2 * f1).sum(); f1 = f1[:, None] * e
                meet = np.zeros((N, len(first))); meet[first, np.arange(len(first))] = 1; meet[second, np.arange(len(first))] = -1; grad = meet @ f1 - 2 / N * along(si, u[:, None]) @ G; lap = lap - 2 / N * (along(co, u[:, None]) @ G2).sum(); grad = grad.reshape(-1)
                k = low(nB); X = X, spread(-everyone([(f[:k, None] * np.sqrt(G2[:k, None])) * gg[:k] for f in y], False)[..., AT6], True), -4 / N * along(si, y[:, None]) @ (g * G2[:, None])
                k = low(nS); f = (gg[:, :, None] * G[:, None])[:k].reshape(k, 18); Z = Z, spread(everyone([v[:k, None] * f for v in s], True).reshape(N, N, 6, 3), False), -4 / N * along(co, s[:, None]) @ (gg * G2[:, None])
            else: X, Z = (X, None, None), (Z, None, None)
            if n3:
                k = low(n3); one = (np.arange(n3)[:, None] == st[:k]) * 1.; size2 = np.array([G2[st == a][0] for a in range(n3)] * 2); A3 = 2 / N * jnp.concatenate([co[a, :, :k] @ one.T for a in (0, 1)], 1); V3 = 2 / N * jnp.concatenate([(si[a, :, :k] @ (one[:, :, None] * g[:k]).transpose(1, 0, 2).reshape(k, -1)).reshape(N, n3, 3) for a in (0, 1)], 1)
                VV, AA = jnp.einsum("fh,iha->ifa", q["v"], V3), A3 @ q["a"]; U = U + (V3 * VV).sum() + (A3 * AA).sum(); tensors = "w" in q
                if tensors: W3 = 2 / N * jnp.concatenate([(co[a, :, :k] @ (one[:, :, None] * gg[:k]).transpose(1, 0, 2).reshape(k, -1)).reshape(N, n3, 6) for a in (0, 1)], 1); WW = jnp.einsum("fh,ihc->ifc", q["w"], W3) * twice; U = U + (W3 * WW).sum()
                if full:
                    pick = one.T[:, :, None] * gg[:k, None] * np.sqrt(G2[:k])[:, None, None]; none = np.zeros((k, n3 * 6)); pick = pick.reshape(k, -1); f = everyone([np.concatenate([pick, none], 1), np.concatenate([none, pick], 1)], False).reshape(N, N, 2 * n3, 6)
                    dV = spread(-f[..., AT6].reshape(N, N, 6 * n3, 3), False)
                    pick = (one.T[:, :, None] * G[:k, None]).reshape(k, -1); none = np.zeros((k, n3 * 3)); dA = spread(everyone([np.concatenate([pick, none], 1), np.concatenate([none, pick], 1)], True).reshape(N, N, 2 * n3, 3), False)
                    grad = grad + 2 * VV.reshape(-1) @ dV.reshape(-1, E) + 2 * AA.reshape(-1) @ dA.reshape(-1, E); lap = lap - 4 * ((V3 * VV).sum(2) @ size2).sum() - 4 * ((A3 * AA) @ size2).sum()
                    if tensors:
                        pick = (one.T[:, :, None, None] * (gg[:k, :, None] * G[:k, None])[:, None]).reshape(k, -1); none = np.zeros((k, n3 * 18)); dW = spread(everyone([np.concatenate([pick, none], 1), np.concatenate([none, pick], 1)], True).reshape(N, N, 12 * n3, 3), False).reshape(N, 2 * n3, 6, E)
                        grad = grad + 2 * WW.reshape(-1) @ dW.reshape(-1, E); lap = lap - 4 * ((W3 * WW).sum(2) @ size2).sum(); x = (dW * np.sqrt(twice)[:, None]).transpose(1, 0, 2, 3).reshape(2 * n3, -1); lap = lap + 2 * ((x @ x.T) * q["w"]).sum()
                        Vt, At, Wt = (V3, dV.reshape(N, 2 * n3, 3, E), -2 * V3 * size2[:, None]), (A3, dA, -2 * A3 * size2), (W3, dW, -2 * W3 * size2[:, None])
                    dV, dA = dV.reshape(N, 2 * n3, 3 * E).transpose(1, 0, 2).reshape(2 * n3, -1), dA.transpose(1, 0, 2).reshape(2 * n3, -1); lap = lap + 2 * ((dV @ dV.T) * q["v"]).sum() + 2 * ((dA @ dA.T) * q["a"]).sum()

                if "kb" in q:                                                                # terms with a kink at zero distance: P_i^t = sum_j r_ij f(R), t: like, unlike; X_i += kb_t P_i^t, U += P_i kv P_i
                    e3 = r[:, None] - r[None]; e3 = e3 - box * jnp.round(e3 / box); R3 = jnp.sqrt((e3**2).sum(2) + np.eye(N)); w = 1 - (R3 / radius)**2; w = jnp.where(w > 0, w, 0.); a3 = .45; ex = jnp.exp(-R3 / a3); p0, p1, p2 = R3 * ex, ex * (1 - R3 / a3), ex / a3 * (R3 / a3 - 2)
                    f = p0 * w**3; P3 = (jnp.einsum("tij,ij,ija->ita", kinds, f, e3), None, None); kv = jnp.array([[q["kv"][0], .5 * q["kv"][1]], [.5 * q["kv"][1], q["kv"][2]]]); PP = jnp.einsum("tu,iua->ita", kv, P3[0]); U = U + (P3[0] * PP).sum()
                    if full:
                        h1 = -6 * R3 / radius**2 * w**2; h2 = -6 / radius**2 * w**2 + 24 * R3**2 / radius**4 * w; f1 = (p1 * w**3 + p0 * h1) / R3; f2 = p2 * w**3 + 2 * p1 * h1 + p0 * h2; J = e3[:, :, :, None] * e3[:, :, None] * f1[..., None, None] + f[..., None, None] * np.eye(3)
                        J = (kinds.transpose(1, 2, 0)[..., None, None] * J[:, :, None]).reshape(N, N, 6, 3); P3 = P3[0], spread(-J, False).reshape(N, 2, 3, E), 2 * jnp.einsum("tij,ij,ija->ita", kinds, f2 + 4 * f1, e3)
                        grad = grad + 2 * jnp.einsum("ita,itae->e", PP, P3[1]); lap = lap + 2 * (PP * P3[2]).sum() + 2 * jnp.einsum("itae,tu,iuae->", P3[1], kv, P3[1])
                    X = add(X, each(P3, lambda y: jnp.moveaxis(jnp.tensordot(y, q["kb"], (1, 0)), -1, -1)))

                if tensors:                                                                  # backflow that depends on the other neighbours: X_i += sum_ff' BA_ff' A_f V_f' + BW_ff' W_f V_f'
                    if not full: Vt, At, Wt = (V3, None, None), (A3, None, None), (W3, None, None)
                    mix = lambda x, f, axis: each(x, lambda y: jnp.moveaxis(jnp.tensordot(y, f, (1, axis)), -1, 1)); a_, c_ = mix(At, q["ba"], 0), mix(Vt, q["bw"], 1)
                    X = add(X, each(times(each(a_, lambda y: y[:, :, None]), Vt), lambda y: y.sum(1)), each(times(each(Wt, lambda y: y[:, :, AT6]), each(c_, lambda y: y[:, :, None])), lambda y: y.sum((1, 3))))

            # ---- waves at the new coordinates
            lift = "l" in q and q["l"].shape[0] > 0; waves, sides, blocks = groups(q["l"].shape[0]) if lift else (lifts(8.)[0][:nh], None, None); k = waves * b; k6 = k[:, SYM[0]] * k[:, SYM[1]] * twice; kc = np.concatenate([np.zeros((1, 3)), k[:nh], k[:nh]])
            turn, tilt = X[0] @ k.T, Z[0] @ k6.T; wc, ws = cossin(turn); e = jnp.exp(-tilt); wc, ws = keep(e * wc, e * ws); ln, sign, parts = (U, None, None), 1., []
            if full:
                da, db = jnp.einsum("ice,kc->ike", X[1], k), jnp.einsum("ice,kc->ike", Z[1], k6); la, lb = X[2] @ k.T, Z[2] @ k6.T; one = (db**2).sum(2) - (da**2).sum(2) - lb; two = la - 2 * (da * db).sum(2); C, S = wc[..., None], ws[..., None]
                wc, ws = (wc, -S * da - C * db, wc * one - ws * two), (ws, C * da - S * db, ws * one + wc * two); ln = U, grad, lap
            else: wc, ws = (wc, None, None), (ws, None, None)

            def like(x, h):
                """sum_b tau_ab(r_ij) h_ijb for pairs of like spin (group x): (i, a, j)"""
                t0, t1, t2 = taus[x]; H, dH, lH = h; mid = lambda v: v.transpose(0, 2, 1); v = mid((t0 * H[:, :, None]).sum(3))
                if not full: return v, None, None
                near = dH[..., 3 * n * x:3 * n * (x + 1)].reshape(dH.shape[:3] + (n, 3)); near = (near * apart[:, :, None, :, None]).sum(3); move = (t1 * H[:, :, None, :, None]).sum(3)
                dv = (t0[..., None] * dH[:, :, None]).sum(3); own_ = (move[:, :, :, None] * apart[:, :, None, :, None]).reshape(n, n, 3, 3 * n); pad = jnp.zeros((n, n, 3, 3 * n)); dv = dv + jnp.concatenate([own_, pad] if x == 0 else [pad, own_], 3)
                return v, dv.transpose(0, 2, 1, 3), mid((t2 * H[:, :, None]).sum(3) + (t0 * lH[:, :, None]).sum(3) + 2 * (t1 * near[:, :, None]).sum((3, 4)))

            # ---- each spin: determinant with one more row (the null vector itself), derivatives of its orbitals, the null vectors after pair motion and lifts
            k = low(nT); taus = []; f3 = (gg[:, :, None] * G[:, None])[:k].reshape(k, 18); off = (1 - eye)[:, :, None]
            for a in (0, 1):
                f = (pair((a, a), t[0][:k, None] * gg[:k], False) * off)[..., AT6]; taus.append((f, None, None) if not full else (f, -(pair((a, a), t[0][:k, None] * f3, True) * off).reshape(n, n, 6, 3)[:, :, AT6], -2 * (pair((a, a), (t[0][:k] * G2[:k])[:, None] * gg[:k], False) * off)[..., AT6]))
            for a in (0, 1):
                f, h = each(wc, lambda v: v[mine[a]]), each(ws, lambda v: v[mine[a]]); one, none = jnp.ones((n, 1)), jnp.zeros((n, 1)); M = jnp.concatenate([one, f[0][:, :nh], h[0][:, :nh]], 1); lu = jnp.concatenate([M, guess[None]]); sg, ld = jnp.linalg.slogdet(lu); B = jnp.linalg.inv(lu)
                v = B[:, n]; size = jnp.sqrt((v**2).sum()); v = v / size; B = B[:, :n] - v[:, None] * (v @ B[:, :n]); sign, value_ = sign * sg, ld + jnp.log(size)     # det [M; v] = |null vector| det [M; guess]
                Dk = lambda i: jnp.concatenate([jnp.zeros((n, 1) + h[i].shape[2:]), -h[i][:, :nh], f[i][:, :nh]], 1)
                if full:
                    e1 = jnp.zeros((n, 1, E)); dM = jnp.concatenate([e1, f[1][:, :nh], h[1][:, :nh]], 1); lM = jnp.concatenate([none, f[2][:, :nh], h[2][:, :nh]], 1); Bv = jnp.concatenate([B, v[:, None]], 1); W = jnp.einsum("ioe,oj->ije", dM, Bv); WW = jnp.einsum("ile,lje->ij", W[:, :n], W); LW = lM @ Bv
                    ln = ln[0] + value_, ln[1] + jnp.einsum("iie->e", W[:, :n]), ln[2] + jnp.trace(LW[:, :n]) - jnp.trace(WW[:, :n]); B = Bv, -jnp.tensordot(B, W, 1), -B @ (LW - 2 * WW)
                    D = tuple((x[:, None] * kc.T.reshape((1, 3, no) + (1,) * (x.ndim - 2))).reshape((3 * n,) + x.shape[1:]) for x in (Dk(0), Dk(1), Dk(2)))
                else: ln = ln[0] + value_, None, None; B = jnp.concatenate([B, v[:, None]], 1), None, None; x = Dk(0); D = (x[:, None] * kc.T[None]).reshape(3 * n, no), None, None
                v, vo, Bo = each(B, lambda x: x[:, n]), each(B, lambda x: x[shell, n]), each(B, lambda x: x[shell, :n]); H = mul(D, B); Hv = each(H, lambda x: x[:, n].reshape((n, 3) + x.shape[2:])); own = each(H, lambda x: x[np.arange(3 * n), np.arange(3 * n) // 3].reshape((n, 3) + x.shape[2:]))
                H = each(H, lambda x: x[:, :n].reshape((n, 3, n) + x.shape[2:])); tg = like(a, each(Hv, lambda x: x[None])); fi = each(like(a, each(own, lambda x: x[None])), lambda x: x.sum(2)); R = like(a, each(H, lambda x: jnp.moveaxis(x, 2, 0)))
                ai = add(each(times(H, tg), lambda x: x.sum((1, 2))), each(times(Hv, fi), lambda x: -x.sum(1))); bb = add(each(times(own, fi), lambda x: .5 * x.sum((0, 1))), each(times(H, R), lambda x: -.5 * x.sum((0, 1, 2))))
                null = add(vo, times(vo, each(bb, lambda x: x[None])), each(mul(Bo, each(ai, lambda x: x[:, None])), lambda x: x[:, 0])); Bt = each(Bo, lambda x: jnp.swapaxes(x, 0, 1)[:, None])
                one = add(times(each(own, lambda x: x[:, :, None]), each(vo, lambda x: x[None, None])), each(times(each(Hv, lambda x: x[:, :, None]), Bt), lambda x: -x)); one = each(one, lambda x: x.reshape((3 * n,) + x.shape[2:])); moved = None
                if lift:
                    K, r1, r2, h1, h2 = sides[a]; Bq = each(B, lambda x: x[:, :n]); Rc, Rs = mul(Bq, each(f, lambda x: x[:, 5:])), mul(Bq, each(h, lambda x: x[:, 5:])); K = K - 5; sc = lambda x, z: each(x, lambda y: y * z.reshape(z.shape + (1,) * (y.ndim - 1)))
                    Rr = add(sc(each(Rc, lambda x: x[r1, K]), h1), sc(each(Rs, lambda x: x[r2, K]), h2)); Ri = add(sc(each(Rs, lambda x: x[r1, K]), h1), sc(each(Rc, lambda x: x[r2, K]), -h2)); vr, vi = sc(each(v, lambda x: x[r1]), h1), sc(each(v, lambda x: x[r2]), -h2)
                    Oc, Os = (each(x, lambda x: jnp.swapaxes(x[shell], 0, 1)[K]) for x in (Rc, Rs)); wide = lambda x: each(x, lambda y: y[:, None]); V = each(vo, lambda x: x[None]); minus = lambda x: each(x, lambda y: -y)
                    moved = add(times(wide(Rr), V), minus(times(wide(vr), Oc)), times(wide(vi), Os)), add(times(wide(Ri), V), minus(times(wide(vr), Os)), minus(times(wide(vi), Oc)))
                parts.append((null, one, moved))

            # ---- both spins
            C = q["c"]; (n0, o0, m0), (n1, o1, m1) = parts; right = lambda x: each(x, lambda y: jnp.moveaxis(jnp.tensordot(y, C, (1, 1)), -1, 1)); n1 = each(n1, lambda y: jnp.tensordot(C, y, 1)); o1 = right(o1); k = low(nT)
            f = pair((0, 1), t[1][:k, None] * gg[:k], False)[..., AT6].transpose(0, 2, 1, 3).reshape(3 * n, 3 * n); T1 = f @ o1[0]; Q = n0[0] @ n1[0] + (o0[0] * T1).sum(); whole = lambda x, y: x.reshape(-1) @ y.reshape((x.size,) + y.shape[x.ndim:])
            if lift:
                m1 = right(m1[0]), right(m1[1]); numbers = jnp.concatenate([2 / N * q["l"], jnp.zeros(1)]); wr = [numbers[i] for _, _, i, _ in blocks]; wi = [x * j for x, (_, _, _, j) in zip(wr, blocks)]
                left = lambda i, x: jnp.concatenate([w_ @ x[j] for w_, (_, j, _, _) in zip((wr, wi)[i], blocks)]); F0 = [left(i, m1[i][0]) for i in (0, 1)]; Q = Q + (F0[0] * m0[0][0]).sum() + (F0[1] * m0[1][0]).sum()
            if not full: return sign * jnp.sign(Q), ln[0] + jnp.log(jnp.abs(Q))
            g1 = -pair((0, 1), t[1][:k, None] * f3, True).reshape(n, n, 6, 3)[:, :, AT6]; f2 = -2 * pair((0, 1), (t[1][:k] * G2[:k])[:, None] * gg[:k], False)[..., AT6].transpose(0, 2, 1, 3).reshape(3 * n, 3 * n)      # tau of unlike pairs: slope along r_i (i, j, a, b, c), Laplacian in r_i
            T0 = f.T @ o0[0]; o3 = o1[0].reshape(n, 3, 8); o2 = o0[0].reshape(n, 3, 8); inner = jnp.einsum("iap,jbp->ijab", o2, o3); f = keep(f)[0]
            dQ = n1[0] @ n0[1] + n0[0] @ n1[1] + whole(T1, o0[1]) + whole(T0, o1[1]); move = (inner[..., None] * g1).sum((2, 3)); dQ = dQ + jnp.concatenate([move.sum(1).reshape(-1), -move.sum(0).reshape(-1)])
            lQ = n1[0] @ n0[2] + n0[0] @ n1[2] + (T1 * o0[2]).sum() + (T0 * o1[2]).sum() + 2 * (n0[1] * n1[1]).sum() + 2 * (o0[1] * jnp.tensordot(f, o1[1], 1)).sum() + ((o0[0] @ o1[0].T) * f2).sum()
            near = lambda x, i: x.reshape(n, 3, 8, 2, n, 3)[:, :, :, i]                                                                 # slopes of the terms of one spin along electrons of one spin
            me = np.arange(n); own = lambda x, i: near(x, i)[me, :, :, me]; x = jnp.einsum("iapc,jbp->ijabc", own(o0[1], 0), o3) - jnp.einsum("iapjc,jbp->ijabc", near(o0[1], 1), o3) + jnp.einsum("iap,jbpic->ijabc", o2, near(o1[1], 0)) - jnp.einsum("iap,jbpc->ijabc", o2, own(o1[1], 1)); lQ = lQ + 2 * (x * g1).sum()
            if lift:
                for i, w_ in ((0, wr), (1, wi)):
                    F1 = jnp.concatenate([x.T @ m0[i][0][k] for x, (k, _, _, _) in zip(w_, blocks)]); dQ = dQ + whole(F0[i], m0[i][1]) + whole(F1, m1[i][1]); lQ = lQ + (F0[i] * m0[i][2]).sum() + (F1 * m1[i][2]).sum()
                    for x, (k, l, _, _) in zip(w_, blocks): lQ = lQ + 2 * (m0[i][1][k] * jnp.tensordot(x, m1[i][1][l], 1)).sum()
            dQ = dQ / Q; return ln[1] + dQ, ln[2] + lQ / Q - (dQ**2).sum()

        @jax.custom_jvp
        def psi(q, r): return core(q, r, False)

        @psi.defjvp
        def follow(primals, tangents):
            """first derivatives by the closed formulas; the second term is zero at r and gives the verifier's second derivatives the right sum, the Laplacian"""
            (q, r), dr = primals, tangents[1]; q0, r0 = jax.lax.stop_gradient(primals); grad, lap = core(q0, r0, True); sign, ln = psi(q, r)
            return (sign, ln), (jnp.zeros_like(sign), grad @ dr.reshape(-1) + ((r - r0) * dr).sum() / E * lap)

        def apply_fn(params, x):
            q = {k: jnp.asarray(v) for k, v in params.items()}

            def single(y): r = y.reshape(N, 3) / rs; return psi(jax.tree.map(lambda f: f + 0 * r[0, 0], q), r) if rule else core(q, r, False)
            one_by_one = isinstance(x.shape[0], int) and x.shape[0] > 1 and jax.default_backend() == "cpu"                                  # keeps a configuration in the processor cache
            return jax.lax.map(single, x) if one_by_one else jax.vmap(single)(x)

        apply_fn.core = core
        return apply_fn

    return build


def build(instance):
    parts = {k: make()(instance) for k, make in (('a', _part_a), ('e', _part_e), ('c', _part_c))}

    def single(p, x):
        s, l = [], []
        for i, (k, f) in enumerate(parts.items()):
            sg, la = f({n[2:]: v for n, v in p.items() if n[:2] == k + '.'}, x[None])
            s.append(sg[0] * p['w'][i])
            l.append(la[0] - p['o'][i])
        l = jnp.stack(l)
        top = jax.lax.stop_gradient(l.max())
        r = (jnp.stack(s) * jnp.exp(l - top)).sum()
        return jnp.sign(r), top + jnp.log(jnp.abs(r))

    def f(params, x):
        p, x = {k: jnp.asarray(v) for k, v in params.items()}, jnp.asarray(x)
        one = lambda y: single(p, y)
        return jax.lax.map(one, x) if isinstance(x.shape[0], int) and x.shape[0] > 1 and jax.default_backend() == 'cpu' else jax.vmap(one)(x)

    return f
